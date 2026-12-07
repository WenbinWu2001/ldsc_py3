"""Prepare interval queries once and construct chromosome query artifacts."""

from dataclasses import dataclass, replace
from contextlib import contextmanager
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

import logging
from .._runtime.progress import report_phase, advance

from .interval_projection import ChromosomeProjector
from .storage import ColumnStore
from .._runtime.scratch import FrameSpool, ScratchWorkspace
from .._core.regions import iter_bed_rows
from .._core.chromosomes import AUTOSOMES, normalize_chromosome
from .semantics import require_unique_annotation_names
from .query_outcomes import QueryAnnotationStatus, gene_query_statuses
from ..errors import LDSCInputError
from .._runtime.input_issues import input_issue
from .._runtime.preflight import InputGate


@dataclass
class BedQuerySource:
    """One BED source represented by chromosome interval spool descriptors.

    ``n_non_autosomal_lines`` is ``None`` unless the source was prepared
    with ``autosomes_only``; it then counts the valid lines on chromosomes
    X, Y, M or MT, which were skipped, and ``shards`` holds autosomes only.
    """

    query: str
    source: str
    shards: dict[str, FrameSpool]
    failure_reason: str = ''
    details: str | None = None
    n_non_autosomal_lines: int | None = None

    @property
    def n_intervals(self):
        return sum(spool.n_rows for spool in self.shards.values())


LOGGER = logging.getLogger('LDSC.annotation')

def bed_query_name(path) -> str:
    """Return the query annotation name of a BED file: its file name without the last suffix.

    ``genes.bed`` gives ``genes``; ``genes.bed.gz`` gives ``genes.bed``.
    """
    return Path(path).stem


@report_phase(LOGGER, 'validation/staging', 'BED interval content')
def prepare_bed_queries(paths, workspace, *, autosomes_only=False, chunk_rows=4096):
    """Parse each BED stream once, preserving header and line validation.

    Every line is validated. With ``autosomes_only``, as in ``ldscore``,
    whose query annotations cover autosomes 1-22 only, lines on other
    chromosomes are counted in ``BedQuerySource.n_non_autosomal_lines``
    instead of being spooled; those intervals overlap no reference SNP, so
    skipping them changes no LD score.
    """
    sources = []
    for ordinal, path in enumerate(map(Path, paths)):
        advance(0, object=f'{ordinal + 1}/{len(paths)} {path}')
        shards, chunk, outside = {}, [], 0
        def append(rows):
            advance(len(rows), object=str(path))
            frame = pd.DataFrame(rows, columns=['chrom', 'start', 'end'])
            for chrom, group in frame.groupby('chrom', sort=False):
                spool = shards.setdefault(chrom, FrameSpool(workspace.path / f'bed-{ordinal}' / chrom))
                spool.append(group.reset_index(drop=True))
        opener = gzip.open if path.suffix.lower() == '.gz' else open
        failure, details = '', None
        try:
            with opener(path, 'rt') as stream:
                for row in iter_bed_rows(stream, str(path)):
                    chrom = normalize_chromosome(row.chrom)
                    if autosomes_only and chrom not in AUTOSOMES:
                        outside += 1
                        continue
                    chunk.append((chrom, row.start, row.end))
                    if len(chunk) == chunk_rows:
                        append(chunk)
                        chunk = []
                if chunk:
                    append(chunk)
        except LDSCInputError as exc:
            failure, details = 'malformed_input', str(exc).replace(str(path), path.name)
        except (OSError, UnicodeError, EOFError) as exc:
            failure, details = 'unreadable_source', str(exc).replace(str(path), path.name)
        if failure:
            shards, outside = {}, 0
        sources.append(BedQuerySource(bed_query_name(path), path.name, shards, failure, details,
                                      outside if autosomes_only else None))
    return sources


_BED_FAILURE_ISSUES = {
    'malformed_input': ('invalid_required_input',
                        'Correct the listed line so each BED row has a chromosome and integer start/end with '
                        '0 <= start < end; leaving the file out instead removes that query from the outputs.'),
    'unreadable_source': ('unreadable_required_input',
                          'Check that the file is complete and readable from this node, for example that a '
                          'gzip file was fully copied; leaving it out instead removes that query from the outputs.'),
}


def require_readable_bed_sources(bed_sources, issues_path=None):
    """Stop annotate when any requested BED file could not be read or parsed.

    Every failed source is reported in one error before projection. A BED file
    without intervals is not a failure here; it stays a skipped
    ``empty_input`` query.
    """
    issues = []
    for source in bed_sources:
        if source.failure_reason:
            reason, repair = _BED_FAILURE_ISSUES[source.failure_reason]
            issues.append(input_issue('query BED', source.source, '', reason, source.details, repair=repair))
    InputGate('BED query content validation', issues_path, issues).finish()


def query_source_statuses(bed_sources=(), gene_batch=None):
    """Resolve ordered source statuses before materializing SNP annotations."""
    if gene_batch is not None:
        return gene_query_statuses(gene_batch)
    return tuple(QueryAnnotationStatus(source.query, source.source, 'bed', 'ok' if source.n_intervals else 'skipped', source.failure_reason or ('' if source.n_intervals else 'empty_input'), details=source.details or (None if source.n_intervals else _empty_bed_details(source)), n_non_autosomal_lines=source.n_non_autosomal_lines) for source in bed_sources)


def _empty_bed_details(source):
    """Explain an empty BED query, naming skipped lines outside autosomes 1-22 when there were any."""
    if not source.n_non_autosomal_lines:
        return 'BED source contains no intervals'
    return (f'BED source contains no intervals on autosomes 1-22; {source.n_non_autosomal_lines} line(s) '
            'on chromosomes outside autosomes 1-22 were skipped')


@dataclass(frozen=True)
class DeferredQueries:
    """BED or gene-list queries of an LD-score run, projected one query batch at a time.

    ``bed_sources`` are the parsed BED sources (empty for gene lists, whose
    selections the bundle's ``gene_list_batch`` holds) and ``padding_bp`` the
    interval padding. The direct LD-score producer holds this record; the
    bundle declares the queries' columns and statuses, but no shard holds
    their values until ``execution_query_bundle`` projects a batch.
    """

    bed_sources: tuple
    padding_bp: int


@contextmanager
def execution_query_bundle(bundle, deferred, columns, statuses, output_dir):
    """Borrow the fixed baseline SNP rows and own one query preparation batch.

    ``deferred`` (``DeferredQueries``) projects the batch's ``columns`` into
    the batch's own scratch workspace; ``None`` means the bundle's shards
    already hold every query column (prebuilt query annotations).
    """
    active = replace(bundle, query_columns=list(columns), query_statuses=statuses)
    with ScratchWorkspace(output_dir) as workspace:
        active = replace(active, workspace=workspace)
        if deferred is not None:
            active = build_query_shards(active, bed_sources=deferred.bed_sources, gene_batch=bundle.gene_list_batch,
                                        padding_bp=deferred.padding_bp, statuses=statuses, include_control=False)
        yield replace(active, query_statuses=statuses)


@report_phase(LOGGER, 'computation', 'annotation projection')
def build_query_shards(bundle, *, bed_sources=(), gene_batch=None, padding_bp=0, statuses=None, include_control=True,
                       gene_support=None):
    """Project one query at a time, retaining only per-query counts.

    Return a new bundle whose shards gain the projected query store; ``bundle``
    is unchanged and shares its owner. Zero-valued chromosome shards are
    retained for globally supported queries. Gene controls are appended to
    baseline columns and never enter query batches; ``include_control=False``
    leaves them out. This primitive does not apply reference-panel or
    LD-score variance checks. ``statuses`` supplies already resolved source
    statuses (an execution batch's), so they are not resolved again for every
    query of the run; only their ``ok`` and ``warning`` queries are projected.

    BED statuses record each projected query's SNP count. ``gene_support``
    replaces that finalization for a gene-list batch: its ``measure(chrom,
    projector, padding_bp)`` runs in the same pass over each chromosome's
    positions, and its ``finalize(bundle, totals)`` turns the per-query SNP
    totals into the returned bundle's statuses (``annotate`` uses this for
    annotation-row gene support).
    """
    if statuses is None:
        statuses = query_source_statuses(bed_sources, gene_batch)
    names = [item.query for item in statuses if item.status in {'ok', 'warning'}]
    control = include_control and gene_batch is not None and any(item['input_role'] == 'control' for item in gene_batch.declarations)
    baseline_names = [*bundle.baseline_columns, *(['gene_control'] if control else [])]
    require_unique_annotation_names(baseline_names, names)
    totals = dict.fromkeys(names, 0)
    shards = dict(bundle.shards)
    advance(0, total=len(bundle.chromosomes))
    for chrom in bundle.chromosomes:
        advance(0, object=f'chromosome {chrom}', force=True)
        shard = bundle.shard(chrom)
        metadata = shard.metadata(columns=['POS'])
        projector = ChromosomeProjector(metadata)
        store = ColumnStore.create(bundle.workspace.path / f'query-{chrom}.npy', shard.n_rows, [*(['gene_control'] if control else []), *names], dtype=bool)
        if gene_batch is not None:
            declarations = (item for item in gene_batch.declarations if item['query'] in store.columns)
            for declaration in declarations:
                selection = gene_batch.selection(declaration['input_role'], declaration['source_ordinal'])
                intervals = ((start, end) for c, start, end in selection.intervals if c == chrom)
                values = projector.project(intervals, padding_bp=padding_bp)
                store.write(0, values[:, None], columns=[selection.query])
                if selection.input_role == 'focal':
                    totals[selection.query] += int(values.sum())
            if gene_support is not None:
                gene_support.measure(chrom, projector, padding_bp)
        else:
            for source in bed_sources:
                if not source.n_intervals or source.query not in store.columns:
                    continue
                values = np.zeros(shard.n_rows, dtype=bool)
                if chrom in source.shards:
                    for intervals in source.shards[chrom].frames():
                        values |= projector.project(zip(intervals.start, intervals.end), padding_bp=padding_bp)
                store.write(0, values[:, None], columns=[source.query])
                totals[source.query] += int(values.sum())
        shards[chrom] = replace(shard, stores=(*shard.stores, store))
        advance(object=f'chromosome {chrom}')
        del metadata, projector
        values = intervals = selection = None
    bundle = replace(bundle, shards=shards, baseline_columns=baseline_names)
    if gene_support is not None:
        bundle = gene_support.finalize(bundle, totals)
    else:
        finalized = []
        for status in statuses:
            if status.status in {'ok', 'warning'}:
                # BED keeps its standalone semantics, including nonempty
                # inputs that happen not to overlap this baseline grid.
                if gene_batch is None:
                    status = status.updated(n_annotation_snps=float(totals[status.query]))
            elif status.reason == 'zero_annotation_snps':
                status = status.updated(n_annotation_snps=0.0)
            finalized.append(status)
        bundle = replace(bundle, query_statuses=tuple(finalized),
                         query_columns=[item.query for item in finalized if item.status in {'ok', 'warning'}])
    bundle.validate()
    return bundle
