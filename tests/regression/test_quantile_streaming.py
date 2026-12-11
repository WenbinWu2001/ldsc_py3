"""Independent multi-chromosome expectations for streamed quantile inputs."""

import gzip
import json
from pathlib import Path
from types import SimpleNamespace
import weakref

import numpy as np
import pandas as pd
import pytest

from ldsc.errors import LDSCInputError
from ldsc._regression.quantile_h2 import run_quantile_h2_from_args
from tests.quantile_fixtures import write_quantile_inputs, write_quantile_ldscores


@pytest.fixture
def workflow(tmp_path):
    """The four-SNP problem of ``tests.quantile_fixtures`` with rs2 and rs4 moved to chromosome 2."""
    case = SimpleNamespace(root=tmp_path, args=write_quantile_inputs(tmp_path))
    for name in ("annotations.tsv", "target.tsv", "ref.tsv"):
        path = case.root / name
        frame = pd.read_csv(path, sep="\t")
        frame["CHR"] = [1, 2, 1, 2]
        frame.to_csv(path, sep="\t", index=False)
    return case


def test_exact_float64_targets_across_chromosomes(workflow):
    path = workflow.root / "target.tsv"
    target = pd.read_csv(path, sep="\t")
    # float32 would collapse all four values and produce an empty quantile.
    target["target"] = [1.0, 1.000000001, 1.000000002, 1.000000003]
    target.to_csv(path, sep="\t", index=False)
    result = run_quantile_h2_from_args(workflow.args)
    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])
    assert result.quantile_h2.n_snps.tolist() == [3, 1]
    assert Path(result.alignment_issues_path).is_file()
    assert not hasattr(result, "alignment_issues")
    assert not list(Path(workflow.args.output_dir).glob(".ldsc-annotation-*"))


@pytest.mark.parametrize("filename", ["ref.tsv", "target.tsv"])
def test_global_duplicates_report_both_chromosomes(workflow, filename):
    path = workflow.root / filename
    frame = pd.read_csv(path, sep="\t")
    frame.loc[1, "SNP"] = "rs1"
    frame.to_csv(path, sep="\t", index=False)
    with pytest.raises(LDSCInputError, match="duplicate effective SNP identities"):
        run_quantile_h2_from_args(workflow.args)
    issues = pd.read_csv(Path(workflow.args.output_dir) / "diagnostics/snp_alignment_issues.tsv.gz", sep="\t")
    assert issues.SNP.tolist() == ["rs1", "rs1"]
    assert issues.CHR.tolist() == [1, 2]
    assert not list(Path(workflow.args.output_dir).glob(".ldsc-annotation-*"))


def test_excluded_targets_still_contribute_to_standardization(workflow):
    path = workflow.root / "target.tsv"
    target = pd.read_csv(path, sep="\t")
    target.loc[3, "target"] = -999
    target.to_csv(path, sep="\t", index=False)
    workflow.args.target_missing_value = "-999"
    result = run_quantile_h2_from_args(workflow.args)
    assert result.quantile_h2.n_snps.tolist() == [2, 1]
    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.2, .25])
    np.testing.assert_allclose(result.standardized_coefficients.annotation_sd, [0, np.std([0, 1, 2, 3])])
    np.testing.assert_allclose(result.standardized_coefficients.tau_star, [0, .1 * np.std([0, 1, 2, 3]) * 4 / .8])


def test_high_offset_annotation_variance_is_stable(workflow):
    path = workflow.root / "annotations.tsv"
    frame = pd.read_csv(path, sep="\t")
    frame["cont"] = np.array([1e6, 1e6 + .125, 1e6 + .25, 1e6 + .375], dtype=np.float32)
    frame.to_csv(path, sep="\t", index=False)
    write_quantile_ldscores(workflow.root, overlap=False, cont_common_count=float(frame.cont.sum()), overwrite=True)
    result = run_quantile_h2_from_args(workflow.args)
    np.testing.assert_allclose(result.standardized_coefficients.annotation_sd, [0, np.std(frame.cont.to_numpy(dtype=np.float64))], rtol=1e-12)


def _observe_quantile_reads(args):
    from unittest.mock import patch
    from ldsc._regression import quantile_storage as _quantile_storage
    from ldsc._annotation.bundle import AnnotationBundle

    original = AnnotationBundle.read
    previous, calls = [], []

    def read(bundle, chrom, *, rows=None, columns=None):
        assert all(value() is None for value in previous)
        assert len(rows) <= 1
        assert columns == ["base", "cont"]
        values = original(bundle, chrom, rows=rows, columns=columns)
        previous.append(weakref.ref(values))
        calls.append(chrom)
        return values

    with patch.object(_quantile_storage, "ROW_CHUNK_SIZE", 1), patch.object(AnnotationBundle, "read", read):
        result = run_quantile_h2_from_args(args)
    assert calls == ["1", "1", "2", "2"] * 2
    assert all(value() is None for value in previous)
    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])


def test_bounded_reads_and_released_chromosome_arrays(workflow):
    from ldsc._runtime.serial_calculation import serial_calculation
    # Keep the observer and every numerical phase in the same compute child.
    serial_calculation(_observe_quantile_reads)(workflow.args)


def _plan_identity_queries(args):
    """Run quantile-h2 and return the query plan of every identity-store query and the page cache at close."""
    import sqlite3
    from unittest.mock import patch

    plans, cache_sizes = [], []

    class PlannedCursor(sqlite3.Cursor):
        def execute(self, sql, params=()):
            if sql.lstrip().upper().startswith(("SELECT", "WITH", "INSERT")):
                plan = sqlite3.Cursor(self.connection).execute(f"EXPLAIN QUERY PLAN {sql}", params)
                plans.extend((sql, row[-1]) for row in plan)
            return super().execute(sql, params)

    class PlannedConnection(sqlite3.Connection):
        def cursor(self, factory=PlannedCursor):
            return super().cursor(factory)

        def execute(self, sql, params=()):  # the C implementation does not call cursor()
            return self.cursor().execute(sql, params)

        def close(self):
            cache_sizes.append(sqlite3.Cursor(self).execute("PRAGMA cache_size").fetchone()[0])
            super().close()

    connect = sqlite3.connect
    with patch.object(sqlite3, "connect", lambda path, **kwargs: connect(path, factory=PlannedConnection, **kwargs)):
        result = run_quantile_h2_from_args(args)
    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])
    return plans, cache_sizes


def test_identity_queries_walk_indexes_within_the_page_cache(workflow):
    """No identity query sorts into a temporary B-tree or builds an automatic index.

    Both would hold whole-genome identity columns outside the 8 MiB page cache.
    """
    from ldsc._runtime.serial_calculation import serial_calculation

    plans, cache_sizes = serial_calculation(_plan_identity_queries)(workflow.args)

    assert cache_sizes == [-8192]
    assert {"SELECT", "WITH"} & {sql.lstrip().split()[0].upper() for sql, _ in plans}
    assert [(sql, detail) for sql, detail in plans if "TEMP B-TREE" in detail or "AUTOMATIC" in detail] == []


def test_omitted_alleles_require_globally_unique_reference_bases(workflow):
    write_quantile_ldscores(workflow.root, snp_identifier="rsid_allele_aware", overwrite=True)
    path = workflow.root / "ref.tsv"
    frame = pd.read_csv(path, sep="\t")
    frame["A1"], frame["A2"] = "A", "C"
    frame.loc[1, ["SNP", "A2"]] = ["rs1", "G"]
    frame.to_csv(path, sep="\t", index=False)
    with pytest.raises(LDSCInputError, match="cannot infer omitted alleles.*non-unique"):
        run_quantile_h2_from_args(workflow.args)
    issues = pd.read_csv(Path(workflow.args.output_dir) / "diagnostics/snp_alignment_issues.tsv.gz", sep="\t")
    assert issues.issue.tolist() == ["ambiguous_allele_inference"] * 2
    assert issues.CHR.tolist() == [1, 2]


def test_allele_less_annotations_and_target_log_base_identity_matching(workflow):
    write_quantile_ldscores(workflow.root, snp_identifier="rsid_allele_aware", overwrite=True)
    path = workflow.root / "ref.tsv"
    frame = pd.read_csv(path, sep="\t")
    frame["A1"], frame["A2"] = "A", "C"
    frame.to_csv(path, sep="\t", index=False)

    result = run_quantile_h2_from_args(workflow.args)

    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])
    log = (Path(workflow.args.output_dir) / "diagnostics" / "quantile-h2.log").read_text()
    assert ("annotation SNPs are matched by rsid, the base mode of rsid_allele_aware, without checking alleles: "
            f"{workflow.root / 'annotations.tsv'}.") in log
    assert (f"quantile-h2 target annotation '{workflow.root / 'target.tsv'}' has no A1/A2 columns, so its SNPs "
            "are matched by rsid, the base mode of rsid_allele_aware, without checking alleles.") in log


def test_allele_aware_fit_names_reference_metadata_without_alleles(workflow):
    write_quantile_ldscores(workflow.root, snp_identifier="rsid_allele_aware", overwrite=True)

    with pytest.raises(LDSCInputError) as error:
        run_quantile_h2_from_args(workflow.args)

    message = str(error.value)
    assert f"reference metadata '{workflow.root / 'ref.tsv'}'" in message and "rsid_allele_aware" in message
    assert "chr<N>_meta.tsv.gz" in message and "ldscore --export-ref-metadata" in message


def _issue_rows(args):
    """Return the alignment issue table as text, one list of SNP_ALIGNMENT_ISSUE_COLUMNS values per row."""
    path = Path(args.output_dir) / "diagnostics/snp_alignment_issues.tsv.gz"
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).values.tolist()


def test_invalid_maf_rows_are_reported_before_failing(workflow):
    path = workflow.root / "ref.tsv"
    frame = pd.read_csv(path, sep="\t", dtype=str)
    frame.loc[1, "MAF"], frame.loc[3, "MAF"] = "NA", "inf"
    frame.to_csv(path, sep="\t", index=False)

    with pytest.raises(LDSCInputError) as error:
        run_quantile_h2_from_args(workflow.args)

    issues = Path(workflow.args.output_dir) / "diagnostics/snp_alignment_issues.tsv.gz"
    assert str(error.value) == (
        "quantile-h2 reference metadata contains missing or nonfinite MAF values in 2 SNP rows. "
        "Restore the original SNP frequencies from the panel used for the fit and set "
        "--ref-metadata-sources to that matching metadata; do not replace unknown frequencies with zero. "
        f"See {issues} for the affected SNP rows."
    )
    # The rows fail before any SNP identity is built, so effective_snp_id stays empty.
    details = "MAF must be finite for every intersected reference SNP"
    assert _issue_rows(workflow.args) == [
        ["reference_metadata", str(path), "2", "20", "rs2", "", "", "", "missing_maf", "fatal", details],
        ["reference_metadata", str(path), "2", "40", "rs4", "", "", "", "missing_maf", "fatal", details],
    ]


def test_excluded_rows_are_reported_in_stage_and_source_order(workflow):
    def extend(name, rows):
        path = workflow.root / name
        frame = pd.read_csv(path, sep="\t")
        pd.concat([frame, pd.DataFrame(rows, columns=frame.columns)]).to_csv(path, sep="\t", index=False)
        return str(path)

    # Each pair is written in descending SNP identity order (rs8 > rs7, rs9 > rs5, rs6 > rs10),
    # so the report must follow the source rows rather than the order of an identity index.
    extend("annotations.tsv", [[1, 50, "rs8", 0, 1, 0], [2, 60, "rs7", 0, 1, 0]])
    reference = extend("ref.tsv", [[1, 90, "rs9", 0.2], [2, 95, "rs5", 0.2]])
    target = extend("target.tsv", [[2, 70, "rs6", 1], [1, 80, "rs10", 1]])

    result = run_quantile_h2_from_args(workflow.args)

    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])
    fitted = ["fitted_annotations", "resupplied annotation sources"]
    absent = ["missing_reference_metadata", "excluded"]
    assert _issue_rows(workflow.args) == [
        [*fitted, "1", "50", "rs8", "", "", "rs8", *absent, "annotation SNP is absent from reference metadata"],
        [*fitted, "2", "60", "rs7", "", "", "rs7", *absent, "annotation SNP is absent from reference metadata"],
        ["reference_metadata", reference, "1", "90", "rs9", "", "", "rs9", "missing_baseline_annotation", "excluded",
         "reference SNP is outside the fitted annotation SNP grid"],
        ["reference_metadata", reference, "2", "95", "rs5", "", "", "rs5", "missing_baseline_annotation", "excluded",
         "reference SNP is outside the fitted annotation SNP grid"],
        ["target_annotation", target, "2", "70", "rs6", "", "", "rs6", *absent, "target SNP is absent from reference metadata"],
        ["target_annotation", target, "1", "80", "rs10", "", "", "rs10", *absent, "target SNP is absent from reference metadata"],
    ]


@pytest.mark.parametrize("case", ["first_invalid_alleles", "invalid_maf", "second_file_without_alleles"])
def test_reference_checks_keep_their_precedence_across_files(workflow, case):
    """An allele error is reported only after every reference file was read and every MAF checked."""
    write_quantile_ldscores(workflow.root, snp_identifier="rsid_allele_aware", overwrite=True)
    frame = pd.read_csv(workflow.root / "ref.tsv", sep="\t")
    frame["A1"], frame["A2"] = "A", "C"
    frame["A2"] = frame.A2.astype(object)
    frame.loc[1, "A2"] = np.nan  # missing_allele, in the first file
    frame.loc[2, "A2"] = "A"  # identical alleles (invalid_allele), in the second file
    first, second = workflow.root / "ref.part1.tsv", workflow.root / "ref.part2.tsv"
    frame.iloc[:2].to_csv(first, sep="\t", index=False)
    rest = frame.iloc[2:].copy()
    if case == "invalid_maf":
        rest.loc[3, "MAF"] = np.nan
    if case == "second_file_without_alleles":
        rest = rest.drop(columns=["A1", "A2"])
    rest.to_csv(second, sep="\t", index=False, na_rep="NA")
    workflow.args.ref_metadata_sources = [str(first), str(second)]

    with pytest.raises(LDSCInputError) as error:
        run_quantile_h2_from_args(workflow.args)

    message = str(error.value)
    if case == "first_invalid_alleles":
        assert message.startswith(
            "Cannot build allele-aware SNP identity for reference metadata: "
            "invalid A1/A2 rows were found (missing_allele). "
        )
        assert _issue_rows(workflow.args) == []
    elif case == "invalid_maf":
        assert message.startswith("quantile-h2 reference metadata contains missing or nonfinite MAF values in 1 SNP rows. ")
        assert _issue_rows(workflow.args) == [[
            "reference_metadata", f"{first},{second}", "2", "40", "rs4", "A", "C", "", "missing_maf", "fatal",
            "MAF must be finite for every intersected reference SNP",
        ]]
    else:
        assert message.startswith(f"quantile-h2 reference metadata '{second}' does not have both A1 and A2")


def test_numeric_rsids_in_reference_metadata_match_text_identities(workflow):
    """A reference SNP column read as integers matches the same SNPs as the text identifiers of the other sources."""
    for name in ("annotations.tsv", "target.tsv", "ref.tsv"):
        path = workflow.root / name
        frame = pd.read_csv(path, sep="\t")
        frame["SNP"] = frame.SNP.str.removeprefix("rs")
        frame.to_csv(path, sep="\t", index=False)
    assert pd.read_csv(workflow.root / "ref.tsv", sep="\t").SNP.dtype == np.int64

    result = run_quantile_h2_from_args(workflow.args)

    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])
    assert result.quantile_h2.n_snps.tolist() == [3, 1]


@pytest.mark.parametrize("snp_identifier", ["rsid", "rsid_allele_aware"])
def test_r2_matrix_sidecars_serve_as_reference_metadata(workflow, snp_identifier):
    from ldsc._refpanel.r2_format import SIDECAR_COLUMNS, write_runtime_metadata_sidecar

    write_quantile_ldscores(workflow.root, snp_identifier=snp_identifier, overwrite=True)
    reference = pd.read_csv(workflow.root / "ref.tsv", sep="\t")
    reference["A1"], reference["A2"], reference["CM"] = "A", "C", 0.0
    for chrom, rows in reference.groupby("CHR"):
        # The writer build-r2-matrix uses, so each sidecar starts with its "# ldsc:" identity lines.
        write_runtime_metadata_sidecar(rows.loc[:, list(SIDECAR_COLUMNS)], workflow.root / f"chr{chrom}_meta.tsv.gz",
                                       genome_build="hg19", snp_identifier=snp_identifier)
    with gzip.open(workflow.root / "chr1_meta.tsv.gz", "rt") as stream:
        assert stream.readline().startswith("# ldsc:")
    workflow.args.ref_metadata_sources = [str(workflow.root / "chr@_meta.tsv.gz")]

    result = run_quantile_h2_from_args(workflow.args)

    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])
    assert result.quantile_h2.n_snps.tolist() == [3, 1]


def test_reference_position_may_be_named_bp(workflow):
    path = workflow.root / "ref.tsv"
    pd.read_csv(path, sep="\t").rename(columns={"POS": "BP"}).to_csv(path, sep="\t", index=False)

    result = run_quantile_h2_from_args(workflow.args)

    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])


def test_reference_frequency_named_frq_is_not_read_as_maf(workflow):
    path = workflow.root / "ref.tsv"
    pd.read_csv(path, sep="\t").rename(columns={"MAF": "FRQ"}).to_csv(path, sep="\t", index=False)

    with pytest.raises(LDSCInputError) as error:
        run_quantile_h2_from_args(workflow.args)

    message = str(error.value)
    assert f"reference metadata '{path}'" in message and "MAF" in message and "FRQ" in message
    assert "chr<N>_meta.tsv.gz" in message and "ldscore --export-ref-metadata" in message


@pytest.mark.parametrize("content", [
    b"CHR\tPOS\tSNP\tMAF\n1\tten\trs1\t0.2\n",  # nonnumeric POS
    b"CHR\tPOS\tSNP\tMAF\n1\t10\trs\xe91\t0.2\n",  # Latin-1 byte, not UTF-8
])
def test_unparsable_reference_metadata_is_named(workflow, content):
    path = workflow.root / "ref.tsv"
    path.write_bytes(content)

    with pytest.raises(LDSCInputError, match="could not parse reference metadata") as error:
        run_quantile_h2_from_args(workflow.args)

    assert f"'{path}'" in str(error.value)


def test_global_ties_and_sharded_baselines(workflow):
    annotation = pd.read_csv(workflow.root / "annotations.tsv", sep="\t")
    paths = []
    for chrom, frame in annotation.groupby("CHR"):
        path = workflow.root / f"baseline.{chrom}.annot.gz"
        frame.to_csv(path, sep="\t", index=False)
        paths.append(str(path))
    workflow.args.baseline_annot_sources = paths
    path = workflow.root / "target.tsv"
    frame = pd.read_csv(path, sep="\t")
    frame["target"] = [0, 1, 1, 2]
    frame.to_csv(path, sep="\t", index=False)
    result = run_quantile_h2_from_args(workflow.args)
    assert result.quantile_h2.n_snps.tolist() == [3, 1]
    np.testing.assert_allclose(result.quantile_h2.target_value_upper, [1, 2])
    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.45, .35])


@pytest.mark.parametrize("route", ["annot", "bed", "gene"])
def test_single_query_model_reconstructs_each_query_route(workflow, route):
    from ldsc._ldscore.overlap_table import LDScoreOverlap
    from ldsc._regression.outputs import (
        PARTITIONED_H2_COLUMNS, PartitionedH2DirectoryWriter, PartitionedH2OutputConfig,
        stage_partitioned_h2_fit,
    )
    from tests.ldscore_helpers import write_ldscore_dir

    path = workflow.root / "annotations.tsv"
    frame = pd.read_csv(path, sep="\t")
    frame.drop(columns="cont").to_csv(path, sep="\t", index=False)
    # The fit's LD scores: baseline base and query cont, which covers rs2 and rs3 (one SNP per chromosome).
    identity = pd.DataFrame({"CHR": ["1", "1", "2", "2"], "SNP": ["rs1", "rs3", "rs2", "rs4"], "POS": [10, 30, 20, 40]})
    block = pd.DataFrame([[4.0, 2.0]], index=["base"], columns=["base", "cont"])
    write_ldscore_dir(
        workflow.root / "ldscores", identity.assign(regression_ld_scores=1.0, base=1.0), baseline_columns=["base"],
        query=identity.assign(cont=1.0), query_columns=["cont"], counts={"base": (4.0, 4.0), "cont": (2.0, 2.0)},
        snp_identifier="chr_pos", genome_build="hg38", overwrite=True,
        overlap=LDScoreOverlap(block, block.copy(), pd.Series({"cont": 2.0}), pd.Series({"cont": 2.0}), 4.0, 4.0),
    )
    fitted = workflow.root / "fitted"
    full = pd.read_csv(fitted / "partitioned_h2.tsv", sep="\t").reindex(columns=PARTITIONED_H2_COLUMNS)
    deletes = pd.read_parquet(fitted / "diagnostics/coefficient_delete_values.parquet")
    artifacts = stage_partitioned_h2_fit(workflow.root / "private_fit", full, deletes, {"n_snps": 4})
    shared_metadata = json.loads((fitted / "diagnostics/metadata.json").read_text())
    shared_metadata["analysis_type"] = "cell_type_specific"
    published = workflow.root / "published"
    PartitionedH2DirectoryWriter().write(
        full.iloc[[1]], PartitionedH2OutputConfig(published, write_per_query_results=True),
        {"cont": artifacts}, shared_metadata,
    )
    model_dir = published / "diagnostics/query_annotations/0001_cont"
    workflow.args.partitioned_h2_result_dir = str(model_dir)
    if route == "annot":
        query = frame.drop(columns="base")
        query["cont"] = [0., 1., 1., 0.]
        path = workflow.root / "query.annot.gz"
        query.to_csv(path, sep="\t", index=False)
        workflow.args.query_annot_sources = [str(path)]
    elif route == "bed":
        path = workflow.root / "cont.bed"
        path.write_text("1\t14\t35\n2\t14\t35\n")
        workflow.args.query_annot_bed_sources = [str(path)]
    else:
        catalog = workflow.root / "genes.tsv"
        catalog.write_text("gene_id\tgene_name\tchrom\tstart\tend\tgenome_build\nG1\tONE\t1\t15\t35\thg38\nG2\tTWO\t2\t15\t35\thg38\n")
        path = workflow.root / "cont.txt"
        path.write_text("G1\nG2\n")
        workflow.args.query_annot_gene_list_sources = [str(path)]
        workflow.args.gene_coordinate_file = str(catalog)
    # Small synthetic coordinate artifacts declare their build, like published annotations.
    sidecar = workflow.root / 'diagnostics/metadata.json'
    sidecar.parent.mkdir(exist_ok=True)
    sidecar.write_text(json.dumps({'artifact_type': 'annotation_projection', 'genome_build': 'hg38',
        'files': {'baseline_annotations': ['annotations.tsv', 'ref.tsv', 'target.tsv'],
                  'query_annotations': ['query.annot.gz']}}))
    result = run_quantile_h2_from_args(workflow.args)
    assert result.metadata["selected_model_type"] == "baseline_plus_query"
    np.testing.assert_allclose(result.quantile_h2.h2_obs, [.35, .05])
    assert not list(Path(workflow.args.output_dir).glob(".ldsc-annotation-*"))
