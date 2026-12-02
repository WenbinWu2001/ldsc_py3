"""Behavioral tests for explicit legacy LD-score suite conversion."""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest

import ldsc
from ldsc.errors import LDSCInputError
from ldsc.config import GlobalConfig, RegressionConfig
from ldsc._regression.runner import RegressionRunner
from ldsc._sumstats.table import SumstatsTable
from tests.cli_parsing import parse_command
from tests.ldscore_helpers import edit_json


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="utf-8")


def _write_unpartitioned_suite(reference: Path, weights: Path, *, missing_m_chrom: int | None = None) -> None:
    for chrom in range(1, 23):
        _write_text(
            reference / f"{chrom}.l2.ldscore.gz",
            f"CHR SNP BP L2\n{chrom} rs{chrom} {chrom * 100} {1.0 + chrom / 100}\n",
        )
        _write_text(
            weights / f"weights.{chrom}.l2.ldscore.gz",
            f"CHR SNP BP L2\n{chrom} rs{chrom} {chrom * 100 + 1} {2.0 + chrom / 100}\n",
        )
        _write_text(reference / f"{chrom}.l2.M_5_50", "10\n")
        if chrom != missing_m_chrom:
            _write_text(reference / f"{chrom}.l2.M", "20\n")


def _write_partitioned_suite(reference: Path, weights: Path, frequencies: Path) -> None:
    for chrom in range(1, 23):
        _write_text(
            reference / f"baseline.{chrom}.l2.ldscore.gz",
            (
                "CHR SNP BP baseL2 annot\n"
                f"{chrom} rs{chrom}a {chrom * 100} 1.0 2.0\n"
                f"{chrom} rs{chrom}b {chrom * 100 + 10} 1.5 2.5\n"
            ),
        )
        _write_text(
            reference / f"baseline.{chrom}.annot.gz",
            (
                "CHR BP SNP CM base annot\n"
                f"{chrom} {chrom * 100} rs{chrom}a 0.0 1 0\n"
                f"{chrom} {chrom * 100 + 10} rs{chrom}b 0.1 1 1\n"
            ),
        )
        _write_text(reference / f"baseline.{chrom}.l2.M", "2 1\n")
        _write_text(reference / f"baseline.{chrom}.l2.M_5_50", "1 0\n")
        _write_text(
            weights / f"weights.{chrom}.l2.ldscore.gz",
            (
                "CHR SNP BP L2\n"
                f"{chrom} rs{chrom}a {chrom * 100} 3.0\n"
                f"{chrom} rs{chrom}b {chrom * 100 + 10} 4.0\n"
            ),
        )
        _write_text(
            frequencies / f"1000G.EUR.QC.{chrom}.frq.gz",
            f"CHR SNP A1 A2 MAF NCHROBS\n{chrom} rs{chrom}a A C 0.10 1000\n{chrom} rs{chrom}b A G 0.01 1000\n",
        )


def test_converter_is_public_and_cli_has_the_approved_minimal_arguments() -> None:
    assert callable(ldsc.convert_legacy_ldscores)

    args = parse_command(
        [
            "convert-legacy-ldscores",
            "--legacy-reference-dir",
            "reference",
            "--legacy-weight-dir",
            "weights",
            "--output-dir",
            "converted",
        ]
    )

    assert args.snp_identifier == "rsid"
    assert args.genome_build == "auto"
    assert not hasattr(args, "common_maf_min")


def test_unpartitioned_conversion_writes_reloadable_canonical_suite_with_nullable_all_count(
    tmp_path: Path,
) -> None:
    reference = tmp_path / "eur_w_ld_chr"
    weights = tmp_path / "weights_hm3_no_hla"
    output = tmp_path / "converted"
    _write_unpartitioned_suite(reference, weights, missing_m_chrom=22)
    output.mkdir()
    marker = output / "RUN_FAILED.txt"
    marker.write_text("earlier failed overwrite")
    with gzip.open(reference / "1.l2.ldscore.gz", "rt", encoding="utf-8") as handle:
        _write_text(reference / "1.l2.ldscore", handle.read())

    result = ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        output_dir=output,
    )

    assert result.profile == "unpartitioned"
    assert not marker.exists()
    assert result.n_rows == 22
    baseline = pd.read_parquet(output / "ldscore.baseline.parquet")
    assert baseline.columns.tolist() == ["CHR", "POS", "SNP", "regression_ld_scores", "base"]
    assert baseline["SNP"].tolist() == [f"rs{chrom}" for chrom in range(1, 23)]
    metadata = json.loads((output / "metadata.json").read_text(encoding="utf-8"))
    assert "ld_window" not in metadata  # legacy LD-score files do not record their window
    assert metadata["count_config"] == {
        "common_reference_snp_maf_min": 0.05,
        "common_reference_snp_maf_operator": ">",
        "common_reference_snp_semantics": "legacy_ldsc",
    }
    assert metadata["counts"] == [
        {
            "all_reference_snp_count": None,
            "column": "base",
            "common_reference_snp_count": 220.0,
            "group": "baseline",
        }
    ]
    assert metadata["legacy_ldscore_conversion"]["profile"] == "unpartitioned"
    assert metadata["legacy_ldscore_conversion"]["selected_prefixes"] == {
        "reference": "",
        "weight": "weights.",
    }
    assert metadata["legacy_ldscore_conversion"]["ignored_files"] == [str(reference / "1.l2.ldscore")]
    assert "source_sha256" not in metadata["legacy_ldscore_conversion"]
    assert str(reference / "1.l2.ldscore.gz") in metadata["legacy_ldscore_conversion"]["selected_files"]
    assert metadata["legacy_ldscore_conversion"]["intersection_counts"]["1"]["retained_rows"] == 1
    assert (output / "diagnostics" / "conversion_issues.tsv.gz").exists()
    assert (output / "diagnostics" / "convert-legacy-ldscores.log").exists()

    loaded = ldsc.load_ldscore_from_dir(str(output))
    assert loaded.baseline_columns == ["base"]
    assert loaded.count_records[0]["all_reference_snp_count"] is None
    issues = pd.read_csv(output / "diagnostics" / "conversion_issues.tsv.gz", sep="\t")
    assert "discarded_identical_plain_duplicate" in set(issues["reason"])


def test_unpartitioned_conversion_inner_joins_by_rsid_and_audits_coordinate_disagreement(tmp_path: Path) -> None:
    reference = tmp_path / "reference"
    weights = tmp_path / "weights"
    output = tmp_path / "converted"
    _write_unpartitioned_suite(reference, weights)
    # Replace chromosome 1 weight row with one shared and one weight-only rsID.
    _write_text(
        weights / "weights.1.l2.ldscore.gz",
        "CHR SNP BP L2\n1 rs1 999 3.0\n1 weight_only 1000 4.0\n",
    )

    ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        output_dir=output,
    )

    baseline = pd.read_parquet(output / "ldscore.baseline.parquet")
    assert baseline.loc[baseline["SNP"] == "rs1", "POS"].item() == 100
    issues = pd.read_csv(output / "diagnostics" / "conversion_issues.tsv.gz", sep="\t")
    assert {"coordinate_disagreement", "weight_only_rsid"}.issubset(set(issues["reason"]))


def test_converter_rejects_missing_required_common_count_shard(tmp_path: Path) -> None:
    reference = tmp_path / "reference"
    weights = tmp_path / "weights"
    _write_unpartitioned_suite(reference, weights)
    (reference / "22.l2.M_5_50").unlink()

    with pytest.raises(LDSCInputError, match=r"M_5_50.*chromosome 22"):
        ldsc.convert_legacy_ldscores(
            legacy_reference_dir=reference,
            legacy_weight_dir=weights,
            output_dir=tmp_path / "converted",
        )


@pytest.mark.parametrize("compression", ["", ".gz"])
def test_converter_explains_unsupported_weight_filenames(tmp_path: Path, compression: str) -> None:
    reference = tmp_path / "reference"
    weights = tmp_path / "weights"
    output = tmp_path / "converted"
    _write_unpartitioned_suite(reference, weights)
    unsupported_paths = []
    for chrom in range(1, 23):
        original = weights / f"weights.{chrom}.l2.ldscore.gz"
        with gzip.open(original, "rt", encoding="utf-8") as handle:
            content = handle.read()
        original.unlink()
        unsupported = weights / f"weights.{chrom}.w.l2.ldscore{compression}"
        _write_text(unsupported, content)
        unsupported_paths.append(unsupported)

    with pytest.raises(LDSCInputError, match=r"unsupported.*\.w\.l2\.ldscore") as caught:
        ldsc.convert_legacy_ldscores(
            legacy_reference_dir=reference,
            legacy_weight_dir=weights,
            output_dir=output,
        )

    assert "weights.1.l2.ldscore.gz" in str(caught.value)
    assert "separate input directory" in str(caught.value)
    assert "1.w.l2.ldscore.gz -> weights.1.l2.ldscore.gz" in str(caught.value)
    log_text = (output / "diagnostics" / "convert-legacy-ldscores.log").read_text()
    assert str(caught.value) in log_text
    issues = pd.read_csv(output / "diagnostics" / "conversion_issues.tsv.gz", sep="\t")
    filename_issues = issues.loc[issues["reason"] == "discarded_unsupported_weight_filename"]
    assert set(filename_issues["file"]) == {str(path) for path in unsupported_paths}
    assert set(filename_issues["source_role"]) == {"weight"}
    assert all(path.is_file() for path in unsupported_paths)
    assert not (output / "metadata.json").exists()


def test_converter_audits_unused_weight_filename_without_rejecting_valid_suite(tmp_path: Path) -> None:
    reference = tmp_path / "reference"
    weights = tmp_path / "weights"
    output = tmp_path / "converted"
    _write_unpartitioned_suite(reference, weights)
    unsupported = weights / "1.w.l2.ldscore.gz"
    _write_text(unsupported, "unused file must not be parsed\n")

    result = ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        output_dir=output,
    )

    assert result.n_rows == 22
    metadata = json.loads((output / "metadata.json").read_text(encoding="utf-8"))
    assert metadata["legacy_ldscore_conversion"]["ignored_files"] == [str(unsupported)]
    issues = pd.read_csv(output / "diagnostics" / "conversion_issues.tsv.gz", sep="\t")
    issue = issues.loc[issues["file"] == str(unsupported)].iloc[0]
    assert issue["severity"] == "warning"
    assert "weights.1.l2.ldscore.gz" in issue["details"]
    assert "Ignoring 1 unsupported weight filename" in (output / "diagnostics" / "convert-legacy-ldscores.log").read_text()


@pytest.mark.parametrize("defect, pattern, remedy", [
    ("missing_ldscore", "<prefix><chrom>.l2.ldscore(.gz)", "one complete family"),
    ("ambiguous_ldscore", "<prefix><chrom>.l2.ldscore(.gz)", "separate directories"),
    ("misnamed_frequency", "<prefix><chrom>.frq(.gz)", "rename"),
    ("misnamed_count", "<reference-prefix><chrom>.l2.M_5_50", "same prefix"),
    ("misnamed_annotation", "<reference-prefix><chrom>.annot(.gz)", "same prefix"),
])
def test_converter_records_filename_remedies_in_error_log_and_issue_table(
    tmp_path: Path, defect: str, pattern: str, remedy: str,
) -> None:
    reference, weights, frequencies = (tmp_path / name for name in ("reference", "weights", "frequencies"))
    output = tmp_path / "converted"
    _write_partitioned_suite(reference, weights, frequencies)
    if defect == "missing_ldscore":
        (reference / "baseline.22.l2.ldscore.gz").unlink()
    elif defect == "ambiguous_ldscore":
        for chrom in range(1, 23):
            (reference / f"other.{chrom}.l2.ldscore.gz").write_bytes(
                (reference / f"baseline.{chrom}.l2.ldscore.gz").read_bytes()
            )
    elif defect == "misnamed_frequency":
        for chrom in range(1, 23):
            (frequencies / f"1000G.EUR.QC.{chrom}.frq.gz").rename(
                frequencies / f"1000G.EUR.QC.{chrom}.freq.gz"
            )
    elif defect == "misnamed_count":
        (reference / "baseline.22.l2.M_5_50").rename(reference / "baseline.22.M_5_50")
    else:
        (reference / "baseline.22.annot.gz").rename(reference / "other.22.annot.gz")

    with pytest.raises(LDSCInputError) as caught:
        ldsc.convert_legacy_ldscores(
            legacy_reference_dir=reference,
            legacy_weight_dir=weights,
            legacy_frequency_dir=frequencies,
            output_dir=output,
            log_level="ERROR",
        )

    message = str(caught.value)
    assert pattern in message
    assert remedy in message
    assert message in (output / "diagnostics" / "convert-legacy-ldscores.log").read_text()
    issues = pd.read_csv(output / "diagnostics" / "conversion_issues.tsv.gz", sep="\t")
    assert message in issues.loc[issues["reason"] == "conversion_error", "details"].tolist()
    assert not (output / "metadata.json").exists()


def test_chr_pos_conversion_uses_reference_build_inference_and_normalizes_zero_based_positions(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # This unit test replaces only build inference; conversion integration tests use children.
    monkeypatch.setattr("ldsc._runtime.worker_runtime._INITIALIZED", True)
    reference = tmp_path / "reference"
    weights = tmp_path / "weights"
    output = tmp_path / "converted"
    _write_unpartitioned_suite(reference, weights)
    monkeypatch.setattr(
        "ldsc._genome.build_policy.infer_chr_pos_build",
        lambda *_args, **_kwargs: SimpleNamespace(genome_build="hg19", coordinate_basis="0-based", inspected_snp_count=500),
    )

    ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        output_dir=output,
        snp_identifier="chr_pos",
        genome_build="auto",
    )

    baseline = pd.read_parquet(output / "ldscore.baseline.parquet")
    assert baseline.loc[baseline["SNP"] == "rs1", "POS"].item() == 101
    metadata = json.loads((output / "metadata.json").read_text(encoding="utf-8"))
    assert metadata["snp_identifier"] == "chr_pos"
    assert metadata["genome_build"] == "hg19"
    assert metadata["legacy_ldscore_conversion"]["coordinate_provenance"] == {
        "coordinate_basis": "0-based",
        "effective_build": "hg19",
        "inference_error": None,
        "inferred_build": "hg19",
        "requested_build": "auto",
    }


def test_baseline_partitioned_conversion_reconstructs_counts_and_full_overlap(tmp_path: Path) -> None:
    reference = tmp_path / "baseline_v1.2"
    weights = tmp_path / "weights_hm3_no_hla"
    frequencies = tmp_path / "1000G_Phase3_frq"
    output = tmp_path / "converted"
    _write_partitioned_suite(reference, weights, frequencies)

    result = ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        legacy_frequency_dir=frequencies,
        output_dir=output,
    )

    assert result.profile == "baseline_partitioned"
    assert result.baseline_columns == ("baseL2", "annot")
    baseline = pd.read_parquet(output / "ldscore.baseline.parquet")
    assert baseline.columns.tolist() == [
        "CHR",
        "POS",
        "SNP",
        "regression_ld_scores",
        "baseL2",
        "annot",
    ]
    metadata = json.loads((output / "metadata.json").read_text(encoding="utf-8"))
    assert metadata["counts"] == [
        {
            "all_reference_snp_count": 44.0,
            "column": "baseL2",
            "common_reference_snp_count": 22.0,
            "group": "baseline",
        },
        {
            "all_reference_snp_count": 22.0,
            "column": "annot",
            "common_reference_snp_count": 0.0,
            "group": "baseline",
        },
    ]
    overlap = pd.read_parquet(output / "ldscore.overlap.parquet")
    all_values = overlap.pivot(index="row_annotation", columns="col_annotation", values="overlap_all_snps")
    common_values = overlap.pivot(index="row_annotation", columns="col_annotation", values="overlap_common_snps")
    assert all_values.loc["baseL2", "baseL2"] == 44.0
    assert all_values.loc["baseL2", "annot"] == 22.0
    assert all_values.loc["annot", "baseL2"] == 22.0
    assert all_values.loc["annot", "annot"] == 22.0
    assert common_values.loc["baseL2", "baseL2"] == 22.0
    assert common_values.loc["annot", "annot"] == 0.0
    assert metadata["overlap_config"]["common_maf_operator"] == ">"
    assert metadata["overlap_config"]["stored_block"] == "baseline_by_baseline"

    loaded = ldsc.load_ldscore_from_dir(str(output))
    assert loaded.overlap is not None
    assert loaded.query_columns == []


def test_failed_overwrite_keeps_the_earlier_converted_directory(tmp_path: Path, monkeypatch) -> None:
    """A conversion that fails while writing leaves the earlier directory complete and loadable."""
    from ldsc._ldscore import overlap_table
    from tests.worker_fixtures import calculation_body

    _write_unpartitioned_suite(tmp_path / "reference", tmp_path / "weights")
    _write_partitioned_suite(tmp_path / "baseline", tmp_path / "baseline_weights", tmp_path / "frequencies")
    output = tmp_path / "converted"
    ldsc.convert_legacy_ldscores(
        legacy_reference_dir=tmp_path / "reference",
        legacy_weight_dir=tmp_path / "weights",
        output_dir=output,
    )

    def fail_overlap_write(*args, **kwargs):
        raise OSError("disk full while writing ldscore.overlap.parquet")

    # Run the converter in this process so the failing overlap writer reaches it.
    monkeypatch.setattr(overlap_table, "overlap_to_long_frame", fail_overlap_write)
    with calculation_body(), pytest.raises(OSError, match="disk full"):
        ldsc.convert_legacy_ldscores(
            legacy_reference_dir=tmp_path / "baseline",
            legacy_weight_dir=tmp_path / "baseline_weights",
            legacy_frequency_dir=tmp_path / "frequencies",
            output_dir=output,
            overwrite=True,
        )

    loaded = ldsc.load_ldscore_from_dir(str(output))
    assert loaded.baseline_columns == ["base"]
    assert len(loaded.baseline_table) == 22
    assert loaded.overlap is None
    assert (output / "RUN_FAILED.txt").exists()
    assert not list(output.glob(".ldsc-batches-*"))


def test_baseline_partitioned_conversion_fails_on_conflicting_legacy_count(tmp_path: Path) -> None:
    reference = tmp_path / "baseline"
    weights = tmp_path / "weights"
    frequencies = tmp_path / "frequencies"
    output = tmp_path / "converted"
    _write_partitioned_suite(reference, weights, frequencies)
    _write_text(reference / "baseline.7.l2.M_5_50", "999 0\n")

    with pytest.raises(LDSCInputError, match=r"count conflict.*chromosome 7.*baseL2"):
        ldsc.convert_legacy_ldscores(
            legacy_reference_dir=reference,
            legacy_weight_dir=weights,
            legacy_frequency_dir=frequencies,
            output_dir=output,
        )

    assert not (output / "metadata.json").exists()
    issues = pd.read_csv(output / "diagnostics" / "conversion_issues.tsv.gz", sep="\t")
    mismatch = issues.loc[issues["reason"] == "count_mismatch"]
    assert mismatch[["chromosome", "annotation"]].iloc[0].tolist() == [7, "baseL2"]


def test_imported_unpartitioned_suite_rejects_all_count_regression_when_m_is_missing(tmp_path: Path) -> None:
    reference = tmp_path / "reference"
    weights = tmp_path / "weights"
    output = tmp_path / "converted"
    _write_unpartitioned_suite(reference, weights, missing_m_chrom=22)
    ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        output_dir=output,
    )
    panel = ldsc.load_ldscore_from_dir(str(output))
    sumstats = SumstatsTable(
        data=pd.DataFrame(
            {
                "SNP": [f"rs{chrom}" for chrom in range(1, 23)],
                "Z": [1.0] * 22,
                "N": [1000.0] * 22,
            }
        ),
        has_alleles=False,
        source_path="current.parquet",
        trait_name="trait",
        config_snapshot=GlobalConfig(snp_identifier="rsid"),
    )

    with pytest.raises(LDSCInputError, match=r"all-SNP counts are unavailable.*base.*\.M"):
        RegressionRunner(regression_config=RegressionConfig(use_common_counts=False)).build_dataset(sumstats, panel)


def test_loader_rejects_imported_count_and_overlap_threshold_drift(tmp_path: Path) -> None:
    reference = tmp_path / "baseline"
    weights = tmp_path / "weights"
    frequencies = tmp_path / "frequencies"
    output = tmp_path / "converted"
    _write_partitioned_suite(reference, weights, frequencies)
    ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        legacy_frequency_dir=frequencies,
        output_dir=output,
    )
    edit_json(output / "metadata.json", lambda metadata: metadata["overlap_config"].update(common_maf_operator=">="))

    with pytest.raises(LDSCInputError, match="count_config and overlap_config disagree"):
        ldsc.load_ldscore_from_dir(str(output))


def test_converter_parser_rejects_abbreviated_flags(capsys):
    from ldsc._ldscore.legacy_converter import build_parser

    with pytest.raises(SystemExit) as exc:
        build_parser().parse_args(["--legacy-ref", "r", "--legacy-weight-dir", "w", "--output-dir", "o"])
    assert exc.value.code == 2
    assert "--legacy-ref" in capsys.readouterr().err


def _write_continuous_suite(
    reference: Path, weights: Path, frequencies: Path, values: tuple[float, float]
) -> None:
    """Write a baseline suite with a binary ``base`` and a continuous ``cont`` annotation.

    Each chromosome has a common SNP (MAF 0.10) carrying ``values[0]`` and a
    rare SNP (MAF 0.01) carrying ``values[1]``. The legacy sums follow
    legacy LDSC: ``.l2.M`` sums both SNPs, ``.l2.M_5_50`` sums the common one.
    """
    common, rare = values
    for chrom in range(1, 23):
        _write_text(
            reference / f"baseline.{chrom}.l2.ldscore.gz",
            (
                "CHR SNP BP baseL2 contL2\n"
                f"{chrom} rs{chrom}a {chrom * 100} 1.0 -0.4\n"
                f"{chrom} rs{chrom}b {chrom * 100 + 10} 1.5 0.7\n"
            ),
        )
        _write_text(
            reference / f"baseline.{chrom}.annot.gz",
            (
                "CHR BP SNP CM base cont\n"
                f"{chrom} {chrom * 100} rs{chrom}a 0.0 1 {common!r}\n"
                f"{chrom} {chrom * 100 + 10} rs{chrom}b 0.1 1 {rare!r}\n"
            ),
        )
        _write_text(reference / f"baseline.{chrom}.l2.M", f"2\t{common + rare!r}\n")
        _write_text(reference / f"baseline.{chrom}.l2.M_5_50", f"1\t{common!r}\n")
        _write_text(
            weights / f"weights.{chrom}.l2.ldscore.gz",
            (
                "CHR SNP BP L2\n"
                f"{chrom} rs{chrom}a {chrom * 100} 3.0\n"
                f"{chrom} rs{chrom}b {chrom * 100 + 10} 4.0\n"
            ),
        )
        _write_text(
            frequencies / f"1000G.EUR.QC.{chrom}.frq.gz",
            f"CHR SNP A1 A2 MAF NCHROBS\n{chrom} rs{chrom}a A C 0.10 1000\n{chrom} rs{chrom}b A G 0.01 1000\n",
        )


@pytest.mark.parametrize(
    "values",
    [
        pytest.param((-1.25, 0.5), id="negative-sum"),
        pytest.param((0.3, 0.45), id="positive-non-integer-sum"),
    ],
)
def test_baseline_conversion_accepts_continuous_annotation_sums(tmp_path: Path, values) -> None:
    """Legacy .l2.M/.l2.M_5_50 hold annotation sums, which a continuous annotation makes non-integer or negative."""
    reference = tmp_path / "baseline"
    weights = tmp_path / "weights"
    frequencies = tmp_path / "frequencies"
    output = tmp_path / "converted"
    _write_continuous_suite(reference, weights, frequencies, values)

    ldsc.convert_legacy_ldscores(
        legacy_reference_dir=reference,
        legacy_weight_dir=weights,
        legacy_frequency_dir=frequencies,
        output_dir=output,
    )

    common, rare = values
    metadata = json.loads((output / "metadata.json").read_text(encoding="utf-8"))
    counts = {record["column"]: record for record in metadata["counts"]}
    assert counts["baseL2"]["all_reference_snp_count"] == 44.0
    assert counts["baseL2"]["common_reference_snp_count"] == 22.0
    assert counts["contL2"]["all_reference_snp_count"] == pytest.approx(22 * (common + rare))
    assert counts["contL2"]["common_reference_snp_count"] == pytest.approx(22 * common)
    assert metadata["annotation_types"] == {"baseL2": "binary", "contL2": "quantitative"}
    overlap = pd.read_parquet(output / "ldscore.overlap.parquet")
    all_values = overlap.pivot(index="row_annotation", columns="col_annotation", values="overlap_all_snps")
    common_values = overlap.pivot(index="row_annotation", columns="col_annotation", values="overlap_common_snps")
    assert all_values.loc["baseL2", "contL2"] == pytest.approx(22 * (common + rare))
    assert all_values.loc["contL2", "contL2"] == pytest.approx(22 * (common**2 + rare**2))
    assert common_values.loc["baseL2", "contL2"] == pytest.approx(22 * common)
    assert common_values.loc["contL2", "contL2"] == pytest.approx(22 * common**2)
    assert ldsc.load_ldscore_from_dir(str(output)).annotation_types == metadata["annotation_types"]


def test_unpartitioned_conversion_accepts_negative_common_sum(tmp_path: Path) -> None:
    """Without .annot files the single value cannot be verified, so its sign is not checked."""
    reference = tmp_path / "reference"
    weights = tmp_path / "weights"
    output = tmp_path / "converted"
    _write_unpartitioned_suite(reference, weights)
    for chrom in range(1, 23):
        _write_text(reference / f"{chrom}.l2.M_5_50", "-10.5\n")

    ldsc.convert_legacy_ldscores(legacy_reference_dir=reference, legacy_weight_dir=weights, output_dir=output)

    metadata = json.loads((output / "metadata.json").read_text(encoding="utf-8"))
    assert metadata["counts"][0]["common_reference_snp_count"] == pytest.approx(22 * -10.5)
    assert metadata["annotation_types"] == {"base": "unknown"}


@pytest.mark.parametrize(
    ("content", "problem"),
    [
        pytest.param("1\tnan\n", "non-finite", id="non-finite"),
        pytest.param("1\tinf\n", "non-finite", id="infinite"),
        pytest.param("1\n", "wrong-number", id="too-few-values"),
        pytest.param("1\t-1.25\t0\n", "wrong-number", id="too-many-values"),
    ],
)
def test_baseline_conversion_rejects_malformed_legacy_sums(tmp_path: Path, content: str, problem: str) -> None:
    reference = tmp_path / "baseline"
    weights = tmp_path / "weights"
    frequencies = tmp_path / "frequencies"
    _write_continuous_suite(reference, weights, frequencies, (-1.25, 0.5))
    bad_file = reference / "baseline.5.l2.M_5_50"
    _write_text(bad_file, content)

    with pytest.raises(LDSCInputError) as exc:
        ldsc.convert_legacy_ldscores(
            legacy_reference_dir=reference,
            legacy_weight_dir=weights,
            legacy_frequency_dir=frequencies,
            output_dir=tmp_path / "converted",
        )

    message = str(exc.value)
    assert str(bad_file) in message
    assert "chromosome 5" in message
    assert "2 finite value(s)" in message
