"""Read genome-build evidence shared by the build check and build inspection.

``_genome.build_policy.GenomeBuildCheck`` resolves one workflow build, and
``_genome.build_inspection`` reports the build of a saved artifact. Both read
the same raw evidence: table chunks, leading ``# ldsc:`` comments of text
tables, the per-chromosome coordinate rows that can count as build evidence,
and the R2 matrix files of a directory. Each consumer keeps its own decision
and error handling.
"""

import bz2
import gzip
from itertools import groupby
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from .._core.chromosomes import chrom_sort_key
from .._core.columns import RESTRICTION_HG19_POS_SPEC, RESTRICTION_HG38_POS_SPEC, resolve_optional_column
from .._core.coordinates import normalize_chr_pos_frame
from .build_inference import packaged_candidate_positions

# Why a chromosome outside the packaged reference table, such as X, is not checked.
UNCOVERED_CHROMOSOME = "not covered by the packaged HM3 inference SNPs"

# R2 matrix file names. ``_refpanel.r2_format.r2_matrix_file_paths`` owns them, but
# this lower tier cannot import it; tests/refpanel/test_r2_matrix_chromosome.py
# checks that the two spellings agree.
R2_PARQUET_GLOB = "chr*_r2.parquet"


def chromosome_list(chromosomes) -> str:
    """Name canonical chromosome labels compactly, such as ``chr1-3, chr5, chrX``.

    Autosomes come first in numeric order, and runs of three or more
    consecutive autosomes collapse to a range; other chromosomes follow in the
    package order (X, Y, MT, M).
    """
    labels = set(chromosomes)
    autosomes = sorted(int(label) for label in labels if label.isdigit())
    names = []
    for _, run in groupby(enumerate(autosomes), key=lambda pair: pair[1] - pair[0]):
        run = [value for _, value in run]
        names.extend([f"chr{run[0]}-{run[-1]}"] if len(run) >= 3 else (f"chr{value}" for value in run))
    names.extend(f"chr{label}" for label in sorted(labels - {str(value) for value in autosomes}, key=chrom_sort_key))
    return ", ".join(names)


def r2_sidecar_path(path) -> Path | None:
    """Return the sidecar paired with an R2 Parquet file, or None for any other file name."""
    path = Path(path)
    if not path.name.endswith("_r2.parquet"):
        return None
    return path.with_name(path.name.removesuffix("_r2.parquet") + "_meta.tsv.gz")


def r2_members(root) -> dict[str, list[Path]]:
    """Return a directory's R2 Parquet files and those of its build children.

    Keys are ``""`` for files directly in ``root`` and ``"hg19"``/``"hg38"``
    for the build children; each value is sorted and may be empty. A child
    name selects an available branch; it does not declare the build.
    """
    root = Path(root)
    members = {"": sorted(root.glob(R2_PARQUET_GLOB))}
    members.update((build, sorted((root / build).glob(R2_PARQUET_GLOB))) for build in ("hg19", "hg38"))
    return members


def build_position_columns(columns, *, context) -> dict[str, str]:
    """Return a header's build-specific position column for hg19 and for hg38, when present."""
    found = {build: resolve_optional_column(columns, spec, context=context)
             for build, spec in (("hg19", RESTRICTION_HG19_POS_SPEC), ("hg38", RESTRICTION_HG38_POS_SPEC))}
    return {build: column for build, column in found.items() if column is not None}


def candidate_rows(frames, *, context) -> dict:
    """Keep each chromosome's coordinate rows that can count as build evidence.

    Every row of every frame is examined, so every chromosome is discovered
    and no part of a chromosome is skipped. A row is kept only at a position
    that a SNP of the packaged reference table takes, on the row's
    chromosome, under one of the four build and coordinate-basis hypotheses
    (``packaged_candidate_positions()``); repeated positions are kept once.
    Scoring the kept rows therefore gives the inference for the whole
    chromosome, while memory stays bounded by the packaged table: at most
    four positions per SNP of that table.

    Each frame needs ``CHR`` and ``POS`` columns; rows with unusable
    coordinates are dropped. Returns ``{chromosome: rows}`` in order of first
    appearance, with an empty frame for a chromosome none of whose rows is a
    candidate, and ``None`` for a chromosome the packaged table does not
    cover (such as X, Y or MT), which cannot provide build evidence. Reader
    and normalization errors propagate to the caller.
    """
    candidates = packaged_candidate_positions()
    found = {}
    for frame in frames:
        frame, _ = normalize_chr_pos_frame(
            frame.loc[:, ["CHR", "POS"]], context=str(context),
            coordinate_policy="drop", min_position=0, logger=None,
        )
        for chrom, group in frame.groupby("CHR", sort=False):
            kept = found.setdefault(chrom, set() if chrom in candidates else None)
            if kept is not None:
                positions = group["POS"].to_numpy(dtype="int64")
                kept.update(positions[np.isin(positions, candidates[chrom])].tolist())
    return {chrom: None if kept is None else pd.DataFrame({"CHR": chrom, "POS": np.array(sorted(kept), dtype="int64")})
            for chrom, kept in found.items()}


def table_frames(path, columns, parquet=False):
    """Yield ``columns`` of a Parquet or user-supplied text table in chunks."""
    if parquet:
        with pq.ParquetFile(path) as reader:
            for batch in reader.iter_batches(batch_size=50000, columns=columns):
                yield batch.to_pandas()
    else:
        with pd.read_csv(path, usecols=columns, chunksize=50000, **text_options(path)[0]) as reader:
            yield from reader


def text_options(path):
    """Recognize supported delimiters and leading artifact metadata comments.

    This reads user-supplied text tables: it sniffs the delimiter, skips any
    leading comment or blank line, and reads ``bz2`` files. Package-written
    identity-line tables, such as R2 matrix sidecars, are read with
    ``open_identity_table()``.
    """
    metadata = {}
    opener = gzip.open if str(path).endswith('.gz') else bz2.open if str(path).endswith('.bz2') else open
    with opener(path, 'rt', encoding='utf-8') as stream:
        for index, line in enumerate(stream):
            stripped = line.strip()
            if stripped.startswith('# ldsc:'):
                key, _, value = stripped[len('# ldsc:'):].partition('=')
                metadata[key] = value
            if not stripped or (stripped.startswith('#') and not stripped.upper().startswith('#CHROM')):
                continue
            separator = '\t' if '\t' in line else ',' if ',' in line else r'\s+'
            return {'sep': separator, 'skiprows': index}, metadata
    return {'sep': r'\s+'}, metadata
