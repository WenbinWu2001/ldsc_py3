"""Genome-build and coordinate-basis inference for ``chr_pos`` inputs.

Overview
--------
This module scores chromosome/position tables against a packaged HapMap3
reference subset to distinguish hg19 from hg38 and 0-based from 1-based
coordinates. Use :func:`resolve_chr_pos_table` when loading user-authored
``CHR``/``POS`` tables that may need coordinate normalization, and use
:func:`resolve_genome_build` when a workflow needs to turn a CLI/config hint
into a concrete runtime build.

Design Notes
------------
- Automatic inference is limited to ``chr_pos`` workflows.
- Returned coordinates are canonical 1-based positions.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import lru_cache
from importlib import resources

import numpy as np
import pandas as pd

from .._core.coordinates import CoordinateDropReport, CoordinatePolicy, normalize_chr_pos_frame
from .._core.snp_identity import identity_mode_family, normalize_snp_identifier_mode
from .._core.columns import normalize_genome_build
from ..errors import LDSCInputError, LDSCUsageError


AUTO_GENOME_BUILD = "auto"
# In a dense input (a full imputed GWAS or the 1000 Genomes EUR panel), about 1% of
# the informative positions are other variants that happen to sit one base below a
# SNP of the packaged reference table or at its other-build position. Measured
# support for the true hypothesis on such chromosomes was 98.0-99.8%, so 99%
# rejected correct inputs.
DOMINANCE_THRESHOLD = 0.98
MIN_INSPECTED_REFERENCE_SNPS = 200
REFERENCE_RESOURCE_PATH = "data/hm3_chr_pos_reference.tsv.gz"
_GENOME_BUILD_TROUBLESHOOTING = (
    "https://wenbinwu2001.github.io/ldsc_py3/user-guide/troubleshooting.html#common-genome-build-could-not-be-inferred"
)

_HYPOTHESIS_ORDER = (
    ("hg19_1based", "hg19", "1-based", "hg19_POS", 0),
    ("hg19_0based", "hg19", "0-based", "hg19_POS", -1),
    ("hg38_1based", "hg38", "1-based", "hg38_POS", 0),
    ("hg38_0based", "hg38", "0-based", "hg38_POS", -1),
)


@dataclass(frozen=True)
class ChrPosBuildInference:
    """Resolved build and coordinate-basis decision for one ``chr_pos`` table.

    Attributes
    ----------
    genome_build : {"hg19", "hg38"}
        Inferred genome build.
    coordinate_basis : {"1-based", "0-based"}
        Inferred coordinate basis of the input table before normalization.
    inspected_snp_count : int
        Number of uniquely informative reference SNPs used for scoring.
    match_counts : dict of str to int
        Counts for each tested hypothesis: ``hg19_1based``, ``hg19_0based``,
        ``hg38_1based``, and ``hg38_0based``.
    match_fractions : dict of str to float
        Fractions corresponding to ``match_counts`` over
        ``inspected_snp_count``.
    summary_message : str
        Human-readable message suitable for workflow logs.
    coordinate_report : CoordinateDropReport or None, optional
        Rows dropped by :func:`resolve_chr_pos_table` before inference because
        ``CHR`` or ``POS`` was invalid or missing. ``None`` when this object is
        produced by :func:`infer_chr_pos_build` directly.
    """

    genome_build: str
    coordinate_basis: str
    inspected_snp_count: int
    match_counts: dict[str, int]
    match_fractions: dict[str, float]
    summary_message: str
    coordinate_report: CoordinateDropReport | None = None


def is_auto_genome_build(genome_build: str | None) -> bool:
    """Return ``True`` when ``genome_build`` requests automatic inference."""
    return normalize_genome_build(genome_build) == AUTO_GENOME_BUILD


def validate_auto_genome_build_mode(snp_identifier: str, genome_build: str | None) -> None:
    """Reject ``genome_build='auto'`` outside coordinate-family modes."""
    if not is_auto_genome_build(genome_build):
        return
    if identity_mode_family(snp_identifier) != "chr_pos":
        raise LDSCUsageError(
            f"Cannot use genome_build='auto' with snp_identifier={snp_identifier!r}. "
            "Most likely an rsID-family workflow was configured with coordinate-build inference. "
            "Use genome_build=None for rsID-family workflows or switch to a chr_pos-family snp_identifier."
        )


def resolve_genome_build(
    hint: str | None,
    snp_identifier: str,
    sample_frame: pd.DataFrame | None,
    *,
    context: str,
    logger=None,
    reference_table: pd.DataFrame | None = None,
) -> str | None:
    """
    Resolve a genome-build hint to a concrete build or ``None``.

    This resolves one raw coordinate hint; workflow-wide declaration checking
    belongs to ``_genome.build_policy.GenomeBuildCheck``. After this call returns, the value is ``"hg19"``, ``"hg38"``, or ``None``; it is
    never ``"auto"``. Internal kernel components must not call
    :func:`infer_chr_pos_build` directly for build resolution.

    Parameters
    ----------
    hint : str or None
        Raw value from CLI or config. Accepted values are ``"auto"``,
        ``"hg19"``, ``"hg38"``, aliases accepted by
        :func:`normalize_genome_build`, or ``None``.
    snp_identifier : {"rsid", "rsid_allele_aware", "chr_pos", "chr_pos_allele_aware"}
        Already-normalized SNP identifier mode.
    sample_frame : pandas.DataFrame or None
        DataFrame with ``CHR`` and ``POS`` columns. Required when
        ``hint="auto"`` and a coordinate-family ``snp_identifier``; pass
        ``None`` in all other cases.
    context : str
        Human-readable data-source label used in log and error messages.
    logger : logging.Logger-like, optional
        Receives inference summary at INFO or WARNING level.
    reference_table : pandas.DataFrame, optional
        Optional reference table with ``CHR``, ``hg19_POS``, and ``hg38_POS``.
        If omitted, the packaged HapMap3 reference subset is used.

    Returns
    -------
    str or None
        ``"hg19"``, ``"hg38"``, or ``None``. Returns ``None`` when
        an rsID-family ``snp_identifier``, regardless of ``hint``.

    Raises
    ------
    ValueError
        If ``hint="auto"`` lacks a sample frame, or if the sample has
        insufficient overlap with the packaged HM3 reference.
    """
    snp_identifier = normalize_snp_identifier_mode(snp_identifier)
    hint = normalize_genome_build(hint)

    if identity_mode_family(snp_identifier) == "rsid":
        return None
    if hint != AUTO_GENOME_BUILD:
        return hint
    if sample_frame is None:
        raise LDSCUsageError(
            f"Could not infer genome build for {context}: no CHR/POS sample frame was provided. "
            "Most likely genome_build='auto' reached a workflow before any coordinate rows were available. "
            "Pass --genome-build hg19 or --genome-build hg38 explicitly."
        )

    inference = infer_chr_pos_build(
        sample_frame.loc[:, ["CHR", "POS"]],
        context=context,
        reference_table=reference_table,
    )

    msg = f"Inferred genome build for {context}: {inference.summary_message}"
    if logger is not None:
        if inference.coordinate_basis == "0-based":
            logger.warning(msg)
        else:
            logger.info(msg)
    return inference.genome_build


@lru_cache(maxsize=1)
def load_packaged_reference_table() -> pd.DataFrame:
    """Load the packaged HM3 reference subset used for auto inference."""
    resource = resources.files("ldsc").joinpath(REFERENCE_RESOURCE_PATH)
    with resources.as_file(resource) as path:
        df = pd.read_csv(path, sep="\t", compression="gzip")
    return df.loc[:, ["CHR", "hg19_POS", "hg38_POS"]].copy()


@lru_cache(maxsize=1)
def packaged_candidate_positions() -> dict[str, np.ndarray]:
    """Return the positions that can count as evidence in :func:`infer_chr_pos_build`.

    A SNP of the packaged reference table can appear in an input at four
    positions, one per hypothesis: its hg19 or hg38 position, or one base
    lower under 0-based coordinates. Scoring ignores input positions outside
    this set, so keeping only the input rows at these positions gives the
    same inference as scoring every row.

    Returns
    -------
    dict of str to numpy.ndarray
        Sorted unique int64 positions keyed by canonical chromosome label.
        Only chromosomes of the packaged table have a key. The cached arrays
        are shared; callers must not modify them.
    """
    reference = load_packaged_reference_table()
    positions = pd.DataFrame({
        "CHR": np.tile(reference["CHR"].astype(str).to_numpy(), len(_HYPOTHESIS_ORDER)),
        "POS": np.concatenate([reference[pos_column].to_numpy(dtype="int64") + offset
                               for *_rest, pos_column, offset in _HYPOTHESIS_ORDER]),
    })
    return {chrom: np.unique(group["POS"].to_numpy()) for chrom, group in positions.groupby("CHR", sort=False)}


def resolve_chr_pos_table(
    df: pd.DataFrame,
    *,
    context: str,
    reference_table: pd.DataFrame | None = None,
    logger=None,
    coordinate_policy: CoordinatePolicy | str = "drop",
) -> tuple[pd.DataFrame, ChrPosBuildInference]:
    """
    Infer and normalize the genome build for a ``CHR``/``POS`` table.

    The returned frame preserves the input columns while normalizing ``CHR`` to
    package-wide canonical labels. When the inferred basis is ``0-based``, the
    returned ``POS`` values are shifted to canonical 1-based coordinates.

    Parameters
    ----------
    df : pandas.DataFrame
        Input table with literal ``CHR`` and ``POS`` columns. ``CHR`` values may
        use package-supported chromosome spellings such as ``"chr1"`` or ``1``.
        ``POS`` values must be numeric after pandas conversion.
    context : str
        Label used in errors and log messages.
    reference_table : pandas.DataFrame, optional
        Optional reference table with ``CHR``, ``hg19_POS``, and ``hg38_POS``.
        If omitted, the packaged HapMap3 reference subset is used.
    logger : logging.Logger-like, optional
        Logger receiving the inference summary. A warning is emitted when
        0-based coordinates are converted; otherwise an info message is emitted.
    coordinate_policy : {"drop", "raise"}, optional
        Policy for invalid or missing coordinate rows. The package-wide default
        drops those rows with a warning report. Use ``"raise"`` where a strict
        file contract requires complete, valid coordinates.

    Returns
    -------
    normalized : pandas.DataFrame
        Copy of ``df`` with canonical ``CHR`` values and 1-based integer ``POS``
        values.
    inference : ChrPosBuildInference
        Build/basis decision and hypothesis support counts.

    Raises
    ------
    ValueError
        If ``df`` lacks ``CHR``/``POS`` columns, has insufficient overlap with
        the reference table, or cannot be assigned to one build/basis hypothesis
        with the required confidence.

    See Also
    --------
    infer_chr_pos_build : Infer the build and coordinate basis without
        returning a normalized copy of the input table.
    """
    if not {"CHR", "POS"}.issubset(df.columns):
        missing = [column for column in ("CHR", "POS") if column not in df.columns]
        raise LDSCInputError(
            f"Could not infer genome build for {context}: missing required column(s) {missing}. "
            "Most likely the input header was parsed incorrectly or the wrong columns were selected. "
            f"Provide CHR and POS columns before using genome_build='auto'. Other causes & fixes: {_GENOME_BUILD_TROUBLESHOOTING}"
        )

    reference = None if reference_table is None else reference_table.copy()
    normalized, coordinate_report = normalize_chr_pos_frame(
        df,
        context=context,
        coordinate_policy=coordinate_policy,
        logger=logger,
        min_position=0,
    )

    inference = infer_chr_pos_build(
        normalized.loc[:, ["CHR", "POS"]],
        context=context,
        reference_table=reference,
    )
    inference = replace(inference, coordinate_report=coordinate_report)
    if inference.coordinate_basis == "0-based":
        normalized["POS"] = normalized["POS"] + 1
    if logger is not None and inference.coordinate_basis == "0-based":
        logger.warning(inference.summary_message)
    elif logger is not None:
        logger.info(inference.summary_message)
    return normalized, inference


def infer_chr_pos_build(
    df: pd.DataFrame,
    *,
    context: str,
    reference_table: pd.DataFrame | None = None,
) -> ChrPosBuildInference:
    """
    Infer the genome build and coordinate basis of a ``CHR``/``POS`` table.

    The input ``CHR`` labels should already match the package canonical
    chromosome labels used by the reference table. For user-authored files where
    chromosome normalization or 0-based coordinate conversion is desired, call
    :func:`resolve_chr_pos_table` instead.

    Parameters
    ----------
    df : pandas.DataFrame
        Table with literal ``CHR`` and ``POS`` columns. Rows are deduplicated by
        ``(CHR, POS)`` before scoring, and negative positions are ignored.
    context : str
        Label used in error messages.
    reference_table : pandas.DataFrame, optional
        Optional reference table with ``CHR``, ``hg19_POS``, and ``hg38_POS``.
        If omitted, the packaged HapMap3 reference subset is used.

    Returns
    -------
    inference : ChrPosBuildInference
        Inferred build, coordinate basis, support counts, support fractions, and
        log-ready summary text.

    Raises
    ------
    ValueError
        If fewer than ``MIN_INSPECTED_REFERENCE_SNPS`` informative reference
        SNPs are observed, or if the best hypothesis does not meet
        ``DOMINANCE_THRESHOLD``. The error carries ``inspected_snp_count``, the
        number of informative matches; the threshold error also carries
        ``hypothesis_support``, the formatted support of every hypothesis, so a
        caller can report the outcome without parsing the message.

    See Also
    --------
    resolve_chr_pos_table : Infer the build and return a normalized 1-based
        coordinate table.
    """
    reference = load_packaged_reference_table() if reference_table is None else reference_table.copy()
    keys = _input_keys(df)
    hypothesis_sets = _build_hypothesis_sets(reference)
    match_counts = {name: 0 for name, *_rest in _HYPOTHESIS_ORDER}
    inspected = 0
    for key in keys:
        matched = [name for name, values in hypothesis_sets.items() if key in values]
        if len(matched) != 1:
            continue
        inspected += 1
        match_counts[matched[0]] += 1

    match_fractions = {
        name: (0.0 if inspected == 0 else match_counts[name] / inspected)
        for name, *_rest in _HYPOTHESIS_ORDER
    }
    if inspected < MIN_INSPECTED_REFERENCE_SNPS:
        error = LDSCInputError(
            f"Could not infer genome build for {context}: matched {inspected} informative HM3 reference SNPs, "
            f"but at least {MIN_INSPECTED_REFERENCE_SNPS} are required. "
            "Most likely the input has too few HapMap3-like CHR/POS rows or the coordinates use the wrong build. "
            f"Pass --genome-build hg19 or --genome-build hg38 explicitly. Other causes & fixes: {_GENOME_BUILD_TROUBLESHOOTING}"
        )
        error.inspected_snp_count = inspected
        raise error

    best_name, best_fraction = max(
        match_fractions.items(),
        key=lambda item: (item[1], match_counts[item[0]], item[0]),
    )
    if best_fraction < DOMINANCE_THRESHOLD:
        support = _format_hypothesis_support(inspected, match_counts, match_fractions)
        error = LDSCInputError(
            f"Could not infer genome build for {context}: best hypothesis {best_name} matched "
            f"{match_counts[best_name]}/{inspected} informative SNPs ({best_fraction:.1%}), "
            f"below the {DOMINANCE_THRESHOLD:.0%} confidence threshold. "
            f"Hypothesis support: {support}. "
            "Most likely the input mixes genome builds or coordinate bases, shown by substantial support for a second hypothesis; "
            "small support spread across the other hypotheses instead suggests chance coordinate coincidences in a dense input. "
            f"Pass --genome-build hg19 or --genome-build hg38 explicitly after confirming the source build. "
            f"Other causes & fixes: {_GENOME_BUILD_TROUBLESHOOTING}"
        )
        error.inspected_snp_count = inspected
        error.hypothesis_support = support
        raise error

    build, basis = _hypothesis_metadata(best_name)
    summary_message = _build_summary_message(build, basis, inspected, match_counts, match_fractions)
    return ChrPosBuildInference(
        genome_build=build,
        coordinate_basis=basis,
        inspected_snp_count=inspected,
        match_counts=match_counts,
        match_fractions=match_fractions,
        summary_message=summary_message,
    )


def _input_keys(df: pd.DataFrame) -> set[tuple[str, int]]:
    """Return the deduplicated, valid input keys used for scoring."""
    clean = df.loc[:, ["CHR", "POS"]].dropna().copy()
    clean["POS"] = pd.to_numeric(clean["POS"], errors="coerce")
    clean = clean.loc[clean["POS"].notna()].copy()
    clean["POS"] = clean["POS"].astype("int64")
    clean = clean.loc[clean["POS"] >= 0].drop_duplicates(subset=["CHR", "POS"])
    return {(str(chrom), int(pos)) for chrom, pos in clean.itertuples(index=False, name=None)}


def _build_hypothesis_sets(reference: pd.DataFrame) -> dict[str, set[tuple[str, int]]]:
    """Convert the packaged reference subset into hypothesis-specific key sets."""
    out: dict[str, set[tuple[str, int]]] = {}
    for name, _build, _basis, pos_column, offset in _HYPOTHESIS_ORDER:
        pos = pd.to_numeric(reference[pos_column], errors="raise").astype("int64") + offset
        valid = pos >= 0
        out[name] = {
            (str(chrom), int(position))
            for chrom, position in zip(reference.loc[valid, "CHR"], pos.loc[valid])
        }
    return out


def _hypothesis_metadata(name: str) -> tuple[str, str]:
    """Return ``(build, basis)`` for one hypothesis name."""
    for hypothesis_name, build, basis, _pos_column, _offset in _HYPOTHESIS_ORDER:
        if hypothesis_name == name:
            return build, basis
    raise KeyError(name)


def _build_summary_message(
    genome_build: str,
    coordinate_basis: str,
    inspected: int,
    match_counts: dict[str, int],
    match_fractions: dict[str, float],
) -> str:
    """Build the user-facing inference message emitted by workflows."""
    basis_note = "converted positions to canonical 1-based coordinates" if coordinate_basis == "0-based" else "positions already matched canonical 1-based coordinates"
    return (
        f"Auto-inferred genome build {genome_build} with {coordinate_basis} coordinates from "
        f"{inspected} reference SNPs; {basis_note}. "
        f"Hypothesis support: {_format_hypothesis_support(inspected, match_counts, match_fractions)}."
    )


def _format_hypothesis_support(
    inspected: int,
    match_counts: dict[str, int],
    match_fractions: dict[str, float],
) -> str:
    """Format matched counts and fractions for all four build/basis hypotheses."""
    return ", ".join(
        f"{build}/{basis}={match_counts[name]}/{inspected} ({match_fractions[name]:.1%})"
        for name, build, basis, _pos_column, _offset in _HYPOTHESIS_ORDER
    )
