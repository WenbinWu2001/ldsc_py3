"""Bounded discovery, positional alignment, and preparation of annotation files.

The first bounded pass classifies complete columns and stages only metadata.
After identity selection, a second input pass writes retained values directly
to packed-binary and dense-continuous NumPy stores beside Parquet metadata.
"""

from dataclasses import dataclass, field
from contextlib import ExitStack, closing
from itertools import zip_longest
from pathlib import Path
from time import perf_counter
import logging
import shutil

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .._runtime.progress import report_phase, advance, PhaseProgress

from .identity_cleanup import IdentityIndex, IdentityDropSpool
from .parsing import annotation_parse_error_message, normalize_annotation_chunk, validate_annotation_values
from .._core.chromosomes import AUTOSOMES
from .._runtime.input_issues import INPUT_ISSUE_COLUMNS, input_issue
from .bundle import AnnotationBundle
from .storage import AnnotationShard, ColumnStore
from .._runtime.scratch import FrameSpool
from .._core.snp_identity import identity_base_mode, is_allele_aware_mode
from .._core.row_alignment import assert_same_snp_rows
from .semantics import require_unique_annotation_names
from .._core.chromosomes import chrom_sort_key
from ..errors import LDSCInputError, LDSCUserError
from .preflight import ANNOTATION_INPUT_REPAIR, inspect_annotation_inputs

LOGGER = logging.getLogger("LDSC.annotation")


@dataclass
class PreparedAnnotationSources:
    """Complete source dataset described by paths and compact shared metadata."""

    shards: dict[str, AnnotationShard]
    baseline_columns: tuple[str, ...]
    query_columns: tuple[str, ...]
    drops: FrameSpool
    scope_chromosomes: tuple[str, ...] = ()
    input_chromosomes: tuple = ()
    snp_rows: dict = field(default_factory=dict)

    def bundle(self, workspace, config_snapshot, **fields):
        """Return these sources as an ``AnnotationBundle`` owned by ``workspace``.

        The bundle takes the shards, the baseline and query columns and the
        identity-cleanup drops; ``fields`` set its other attributes, such as
        ``source_summary`` or ``gene_list_batch``.
        """
        return AnnotationBundle(self.shards, list(self.baseline_columns), list(self.query_columns), workspace,
                                config_snapshot=config_snapshot, identity_drops=self.drops, **fields)


@dataclass
class ScannedSource:
    """One input file after its metadata scan: the staged metadata and its column facts."""

    path: Path
    spool: FrameSpool
    columns: tuple[str, ...]
    metadata_columns: tuple[str, ...]
    chromosomes: set[str]
    width: int
    binary_columns: tuple[str, ...]


def _chunk_size(width):
    return max(1, min(65536, (16 * 1024 * 1024) // (max(1, width) * 8)))


@report_phase(LOGGER, 'validation/staging', 'annotation classification and metadata', level=logging.DEBUG)
def _scan(path, directory, mode, chunk_rows, *, source_progress=None):
    advance(0, object=str(path), force=True)
    directory.mkdir(parents=True, exist_ok=True)
    spool = FrameSpool(directory / "metadata")
    chromosomes = set()
    quantitative = set()
    columns = metadata_columns = ()
    try:
        with pd.read_csv(path, sep=r"\s+", compression="infer", chunksize=chunk_rows) as reader:
            for chunk_index, chunk in enumerate(reader):
                advance(len(chunk), object=str(path))
                if source_progress is not None:
                    source_progress.advance(0)
                metadata, values = normalize_annotation_chunk(chunk, path, mode, log_ignored_metadata=chunk_index == 0,
                                                              value_dtype=None)
                if metadata.empty:
                    continue
                columns, metadata_columns = tuple(values.columns), tuple(metadata.columns)
                chromosomes.update(metadata["CHR"])
                spool.append(metadata)
                quantitative.update(values.columns[~values.isin((0, 1)).all(axis=0)])
                width = len(chunk.columns)
    except (pd.errors.ParserError, UnicodeDecodeError, ValueError) as exc:
        raise LDSCInputError(annotation_parse_error_message(path, details=str(exc))) from exc
    if not chromosomes:
        raise LDSCInputError(f"Annotation file '{path}' has no SNP rows. Supply a nonempty annotation SNP grid.")
    return ScannedSource(Path(path), spool, columns, metadata_columns, chromosomes, width,
                   tuple(name for name in columns if name not in quantitative))


def _layout(sources, label):
    single = [len(source.chromosomes) == 1 for source in sources]
    if any(single) and not all(single):
        raise LDSCInputError(f"Cannot mix whole-genome and chromosome-sharded {label} annotation files. Use one layout.")
    if not all(single):
        return None
    result = {}
    for source in sources:
        chrom = next(iter(source.chromosomes))
        if chrom in result:
            raise LDSCInputError(f"Multiple {label} annotation files describe chromosome {chrom}; supply one shard per chromosome.")
        result[chrom] = source
    return result


def shard_path(workspace, chrom, filename="metadata.parquet"):
    """Return one file of a chromosome's prepared annotation shard in the scratch workspace."""
    return workspace.path / f"chrom-{chrom}" / filename


def _metadata_chunks(source, chunk_rows):
    """Reblock metadata after discovering which sources describe aligned rows."""
    parts, size = [], 0
    for frame in source.spool.frames():
        start = 0
        while start < len(frame):
            stop = min(len(frame), start + chunk_rows - size)
            parts.append(frame.iloc[start:stop])
            size += stop - start
            start = stop
            if size == chunk_rows:
                yield pd.concat(parts, ignore_index=True)
                parts, size = [], 0
    if parts:
        yield pd.concat(parts, ignore_index=True)


_SHARED_GRID_GUIDANCE = (
    "Annotation files read together must list the same SNP rows in the same order, because they share one "
    "annotation SNP grid. A query built by `ldsc annotate --ref-snp-bim-sources` needs baseline annotations on that "
    "same BIM grid; otherwise build the query on the baseline's grid with `ldsc annotate --ref-snp-annot-sources` "
    "and pass the exported baseline files with it. Other causes & fixes: "
    "https://wenbinwu2001.github.io/ldsc_py3/user-guide/troubleshooting.html#ldscore-annotation-snp-rows-do-not-match-across-files"
)


def _aligned_metadata(sources, mode, chunk_rows):
    for chunks in zip_longest(*(_metadata_chunks(source, chunk_rows) for source in sources)):
        if any(chunk is None for chunk in chunks):
            raise LDSCInputError(f"Annotation SNP rows do not match across files: row count mismatch. {_SHARED_GRID_GUIDANCE}")
        reference = chunks[0]
        for source, current in zip(sources[1:], chunks[1:]):
            alignment_mode = mode
            if not all({"A1", "A2"}.issubset(frame.columns) for frame in (reference, current)):
                alignment_mode = identity_base_mode(mode)
            try:
                assert_same_snp_rows(reference, current, context=f"Annotation SNP rows do not match across files: {source.path}", snp_identifier=alignment_mode)
            except LDSCInputError as exc:
                raise LDSCInputError(f"{exc} {_SHARED_GRID_GUIDANCE}") from exc
            if {"A1", "A2"}.issubset(current.columns) and "A1" not in reference:
                reference[["A1", "A2"]] = current[["A1", "A2"]]
        yield reference


@report_phase(LOGGER, 'staging', 'retained annotation metadata')
def _select_rows(groups, group_rows, workspace, identity, drops, mode, *, input_counts=None):
    """Write final metadata and bounded row locators, counting retained rows."""
    selections, counts, writers = [], {}, {}
    with ExitStack() as stack:
        for ordinal, (group, chunk_rows) in enumerate(zip(groups, group_rows)):
            selection = FrameSpool(workspace.path / f"selection-{ordinal}")
            selections.append(selection)
            offset = 0
            for metadata in _aligned_metadata(group, mode, chunk_rows):
                advance(len(metadata), object=f'group {ordinal + 1}/{len(groups)}')
                if input_counts is not None:
                    for label, count in metadata["CHR"].value_counts().items():
                        input_counts[label] = input_counts.get(label, 0) + int(count)
                keep, dropped = identity.select(metadata)
                drops.append(dropped)
                retained = metadata.loc[keep]
                selection.append(pd.DataFrame({"row": np.flatnonzero(keep) + offset,
                                               "CHR": retained["CHR"].to_numpy()}))
                offset += len(metadata)
                for label, rows in retained.groupby("CHR", sort=False):
                    table = pa.Table.from_pandas(rows, preserve_index=False)
                    if label not in writers:
                        path = shard_path(workspace, label)
                        path.parent.mkdir()
                        writers[label] = stack.enter_context(pq.ParquetWriter(path, table.schema))
                    writers[label].write_table(table)
                    counts[label] = counts.get(label, 0) + len(rows)
    return selections, counts


def _snp_row_counts(input_counts, output_counts):
    """Count logical rows once, including each discarded duplicate occurrence."""
    by_chromosome = {
        chrom: {"input": count, "output": output_counts.get(chrom, 0),
                "dropped": count - output_counts.get(chrom, 0)}
        for chrom, count in sorted(input_counts.items(), key=lambda item: chrom_sort_key(item[0]))
    }
    return {**{key: sum(row[key] for row in by_chromosome.values())
               for key in ("input", "output", "dropped")}, "by_chromosome": by_chromosome}


@dataclass
class RetainedRows:
    """SNP rows kept by global identity cleanup, staged as per-chromosome metadata.

    ``selections`` hold one row-locator spool per source group, ``counts``
    the retained rows of each chromosome in the order they were first seen,
    ``drops`` the cleanup records, and ``snp_rows`` the input, output and
    dropped row counts.
    """

    selections: list[FrameSpool]
    counts: dict[str, int]
    drops: IdentityDropSpool
    snp_rows: dict


def stage_retained_rows(workspace, groups, group_rows, *, mode, identity_mode=None):
    """Run global SNP identity cleanup over aligned source groups.

    ``groups`` lists the row-aligned sources (``ScannedSource``) of each
    group and ``group_rows`` its chunk size. Rows are aligned across a
    group's files under ``mode`` and keyed for cleanup under
    ``identity_mode`` (default ``mode``). Each chromosome's retained
    metadata is written to ``shard_path(workspace, chrom)``; the temporary
    identity index is removed before returning ``RetainedRows``.
    """
    drops = IdentityDropSpool(workspace.path / "identity-drops")
    input_counts = {}
    index_path = workspace.path / "identity.sqlite"

    def metadata_chunks():
        for group, rows in zip(groups, group_rows):
            for metadata in _aligned_metadata(group, mode, rows):
                yield metadata, f'annotation group ({len(group)} files)'

    with IdentityIndex(index_path, identity_mode or mode) as identity:
        for metadata, label in metadata_chunks():
            advance(len(metadata), object=label)
            identity.add(metadata)
        if identity.has_repeated_keys():
            for metadata, label in metadata_chunks():
                advance(0, object=label)
                identity.add_repeated(metadata)
        selections, counts = _select_rows(groups, group_rows, workspace, identity, drops, mode,
                                         input_counts=input_counts)
    index_path.unlink(missing_ok=True)
    return RetainedRows(selections, counts, drops, _snp_row_counts(input_counts, counts))


@report_phase(LOGGER, 'staging', 'retained annotation values')
def _write_values(groups, selections, group_rows, counts, workspace, columns):
    """Reread input tiles directly into final stores using retained row locators."""
    quantitative = set()
    for group in groups:
        for source in group:
            quantitative.update(set(source.columns).difference(source.binary_columns))
    layouts = [(np.dtype(bool), "binary.npy", tuple(name for name in columns if name not in quantitative)),
               (np.dtype(np.float32), "continuous.npy", tuple(name for name in columns if name in quantitative))]
    stores = {chrom: {dtype: ColumnStore.create(shard_path(workspace, chrom, filename), count, names, dtype=dtype)
                      for dtype, filename, names in layouts if names} for chrom, count in counts.items()}
    for group, selection, chunk_rows in zip(groups, selections, group_rows):
        for source in group:
            offsets = dict.fromkeys(counts, 0)
            positions = {name: index for index, name in enumerate(source.columns)}
            selected_columns = [(dtype, [name for name in names if name in positions])
                                for dtype, _, names in layouts]
            selected_columns = [(dtype, names, [positions[name] for name in names])
                                for dtype, names in selected_columns if names]
            first = 0
            # Use the identity-selection tile width so each locator frame belongs
            # to exactly one input tile, even when earlier tiles retained no rows.
            # Closing the locator stream on failure too matters on NFS, where an open
            # scratch file keeps the workspace from being removed.
            with closing(selection.frames()) as locators, \
                    pd.read_csv(source.path, sep=r"\s+", compression="infer", usecols=list(source.columns),
                                chunksize=chunk_rows) as reader:
                retained = next(locators, None)
                for chunk in reader:
                    stop = first + len(chunk)
                    advance(len(chunk), object=str(source.path))
                    if retained is not None and retained["row"].iloc[0] < stop:
                        if retained["row"].iloc[0] < first or retained["row"].iloc[-1] >= stop:
                            raise LDSCInputError(f"Annotation rows changed between input passes: {source.path}. Keep source files unchanged during preparation.")
                        values = validate_annotation_values(chunk, source.columns, path=source.path).to_numpy()
                        for chrom, rows in retained.groupby("CHR", sort=False):
                            indices = rows["row"].to_numpy() - first
                            for dtype, names, positions in selected_columns:
                                stores[chrom][dtype].write(offsets[chrom], values[np.ix_(indices, positions)], columns=names)
                            offsets[chrom] += len(rows)
                        retained = next(locators, None)
                    first = stop
            if retained is not None or first != source.spool.n_rows:
                raise LDSCInputError(f"Annotation row count changed between input passes: {source.path}. Keep source files unchanged during preparation.")
            shutil.rmtree(source.spool.path.parent)
        if selection.n_rows:
            shutil.rmtree(selection.path)
    return {label: AnnotationShard(shard_path(workspace, label), tuple(stores[label].values()), counts[label])
            for label in sorted(stores, key=chrom_sort_key)}


@report_phase(LOGGER, 'preparation', 'annotation alignment and identity validation')
def prepare_annotation_sources(workspace, baseline_files, query_files, *, mode, chunk_rows=None, declared_chromosomes=None, input_issues=(), autosomes_only=False, header_widths=None):
    """Scan, validate, and stage aligned whole-genome or chromosome-sharded inputs.

    ``workspace`` owns every scratch file. Automatic chunk sizes target 16 MiB
    of parsed cells and at most 65,536 rows per independently scanned file.
    Metadata is reblocked using the combined width of each discovered aligned
    group; explicit ``chunk_rows`` controls both input passes and alignment. Identity
    passes inspect metadata. A second input pass writes final values using retained locators;
    no numeric staging copy is created. Binary eligibility spans every input
    chunk and chromosome and is determined before float32 narrowing.
    INFO records mark input reading, identity/shard preparation, storage column
    counts and value-file bytes, and successful completion; in allele-aware
    modes, one more names the files matched by the base mode because none
    has ``A1``/``A2``.
    """
    workspace.require_open()
    paths = [*baseline_files, *query_files]
    if not baseline_files and not input_issues:
        raise LDSCInputError(
            "Annotation preparation requires baseline annotation sources."
            " Supply --baseline-annot-sources containing at least one baseline annotation column "
            "for the requested SNP set."
        )
    if header_widths is None:
        declared_inputs = inspect_annotation_inputs(baseline=baseline_files, query=query_files,
            mode=mode, initial_issues=input_issues)
        header_widths = declared_inputs.widths
    started = perf_counter()
    LOGGER.info("Reading annotation inputs: baseline files=%d, query files=%d.", len(baseline_files), len(query_files))
    issues = list(input_issues)
    declared_chromosomes = declared_chromosomes or {}
    sources = []
    LOGGER.info("Annotation input metadata: files=%d; any supplied CM/MAF columns are ignored (the reference panel is authoritative).", len(paths))
    with PhaseProgress(LOGGER, "validation/staging", "annotation input files", len(paths)) as source_progress:
        for i, path in enumerate(paths):
            declared = declared_chromosomes.get(str(path), '')
            try:
                scan_rows = chunk_rows if chunk_rows is not None else _chunk_size(header_widths[str(path)])
                source = _scan(path, workspace.path / f"source-{i}", mode, scan_rows, source_progress=source_progress)
                if autosomes_only and not source.chromosomes.issubset(AUTOSOMES):
                    raise LDSCInputError(
                        f"Annotation file '{path}' contains chromosomes outside autosomes 1 through 22: "
                        f"{sorted(source.chromosomes.difference(AUTOSOMES))}. "
                        "Supply annotations for the autosomal chromosomes intended for this analysis."
                    )
                if declared and source.chromosomes != {declared}:
                    raise LDSCInputError(
                        f"Annotation file '{path}' selected by @ for chromosome {declared} "
                        f"contains chromosomes {sorted(source.chromosomes)}. "
                        "Restore the matching chromosome file or correct the path template; "
                        "renaming a file does not change its SNP coordinates."
                    )
                sources.append(source)
            except (OSError, EOFError, ValueError, UnicodeError, LDSCUserError) as exc:
                issues.append(input_issue('baseline' if i < len(baseline_files) else 'query', path, declared,
                                          'invalid_required_input', exc, repair=ANNOTATION_INPUT_REPAIR))
            source_progress.advance()
    if issues:
        error = LDSCInputError('Annotation input preflight failed: ' + '; '.join(f"{row['source']}: {row['details']}" for row in issues[:10]) + '. Complete diagnostics: diagnostics/input_issues.tsv. Other causes & fixes: https://wenbinwu2001.github.io/ldsc_py3/user-guide/troubleshooting.html#annotate-input-preflight')
        error.input_issues = pd.DataFrame(issues, columns=INPUT_ISSUE_COLUMNS)
        raise error
    baselines, queries = sources[:len(baseline_files)], sources[len(baseline_files):]
    baseline_layout = _layout(baselines, "baseline")
    query_layout = _layout(queries, "query") if queries else {}
    if baseline_layout is not None:
        if queries and (query_layout is None or set(query_layout) != set(baseline_layout)):
            raise LDSCInputError("Query annotation shards do not match baseline chromosome shards exactly. Supply matching shards.")
        groups = [[baseline_layout[c]] + ([query_layout[c]] if queries else []) for c in sorted(baseline_layout, key=chrom_sort_key)]
        baseline_columns = baselines[0].columns
        query_columns = queries[0].columns if queries else ()
        if any(s.columns != baseline_columns for s in baselines) or any(s.columns != query_columns for s in queries):
            raise LDSCInputError("Annotation columns differ across chromosomes. Make every chromosome shard use the same annotation header.")
    else:
        if queries and query_layout is not None:
            raise LDSCInputError(
                "Whole-genome baseline annotations require aligned whole-genome query inputs."
                " Supply whole-genome query tables with the same SNP rows and order as the baseline, "
                "or regenerate both baseline and query sources as matching chromosome files."
            )
        groups = [sources]
        baseline_columns = tuple(c for s in baselines for c in s.columns)
        query_columns = tuple(c for s in queries for c in s.columns)
    require_unique_annotation_names(baseline_columns, query_columns)
    columns = baseline_columns + query_columns
    group_rows = [chunk_rows if chunk_rows is not None else _chunk_size(sum(source.width for source in group)) for group in groups]
    effective_mode = mode
    if is_allele_aware_mode(mode) and not any("A1" in s.metadata_columns for s in sources):
        effective_mode = identity_base_mode(mode)
        names = [str(source.path) for source in sources]
        listed = ", ".join(names[:3]) + (f" and {len(names) - 3} more" if len(names) > 3 else "")
        LOGGER.info(f"No annotation file has A1/A2 columns, so annotation SNPs are matched by {effective_mode}, "
                    f"the base mode of {mode}, without checking alleles: {listed}.")
    LOGGER.info("Checking SNP identities and preparing chromosome annotations.")
    retained = stage_retained_rows(workspace, groups, group_rows, mode=mode, identity_mode=effective_mode)
    counts = retained.counts
    shards = _write_values(groups, retained.selections, group_rows, counts, workspace, columns)
    if not shards:
        error = LDSCInputError("annotate retained no annotation rows after SNP identity cleanup. Supply valid, unique SNP identities. Other causes & fixes: https://wenbinwu2001.github.io/ldsc_py3/user-guide/troubleshooting.html#annotate-no-annotation-snp-rows-remain")
        error.annotation_drops = retained.drops
        raise error
    scope = tuple(sorted(set().union(*(s.chromosomes for s in baselines)), key=chrom_sort_key))
    prepared = PreparedAnnotationSources(shards, baseline_columns, query_columns, retained.drops, scope,
        tuple((str(s.path), "baseline" if s in baselines else "query", tuple(s.chromosomes)) for s in sources),
        snp_rows=retained.snp_rows)
    binary_count = sum(len(store.columns) for store in next(iter(shards.values())).stores if store.bitorder)
    LOGGER.info("Annotation storage: binary=%d packed-bit columns, continuous=%d float32 columns; value files=%s bytes.",
                binary_count, len(columns) - binary_count,
                f"{sum(store.path.stat().st_size for shard in shards.values() for store in shard.stores):,}")
    LOGGER.info("Annotation preparation complete: chromosomes=%d, retained SNPs=%s, elapsed=%.2fs.",
                len(shards), f"{sum(counts.values()):,}", perf_counter() - started)
    return prepared
