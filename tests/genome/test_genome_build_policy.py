"""Workflow build policy exercised with independently labeled HM3 coordinates."""

from argparse import Namespace

import pandas as pd
import pytest

from ldsc.config import AnnotationBuildConfig, GlobalConfig, LDScoreConfig, RefPanelConfig
from ldsc.errors import LDSCInputError
from ldsc._genome.build_inference import load_packaged_reference_table
from ldsc._ldscore.workflow import _DirectConfigs, _resolve_ldscore_chr_pos_genome_build
from ldsc._ldscore.outputs import LDScoreOutputConfig
from tests.genome_build_fixtures import dense_sorted_chromosome


def ldscore_configs(*, baseline_annot_sources=(), query_annot_bed_sources=(), plink_prefix=None, r2_matrix_dir=None,
                    regr_snps_file=None, snp_identifier="chr_pos"):
    """A direct ``ldscore`` configuration holding the inputs the build check reads.

    Without a panel argument the PLINK prefix names no file; an explicit build never reads it.
    """
    if plink_prefix is None and r2_matrix_dir is None:
        plink_prefix = "absent-panel"
    return _DirectConfigs(
        global_config=GlobalConfig(snp_identifier=snp_identifier),
        genome_build=None,
        annotation_config=AnnotationBuildConfig(baseline_annot_sources=baseline_annot_sources,
                                                query_annot_bed_sources=query_annot_bed_sources),
        ref_panel_config=RefPanelConfig(backend="r2_matrix" if r2_matrix_dir else "plink", plink_prefix=plink_prefix,
                                        r2_matrix_dir=r2_matrix_dir),
        ldscore_config=LDScoreConfig(ld_wind_kb=1.0, regr_snps_file=regr_snps_file),
        output_config=LDScoreOutputConfig(output_dir="out"),
        regr_snps_exclude_regions="none",
    )


def coordinates(chrom, build, n=500):
    reference = load_packaged_reference_table()
    rows = reference.loc[reference.CHR.astype(str).eq(str(chrom))]
    rows = rows if n is None else rows.head(n)
    return pd.DataFrame({"CHR": rows.CHR, "POS": rows[f"{build}_POS"]})


def _raw_schema(path, column_map, config):
    """Read a coordinate-only raw file as munging does, mapping ``column_map`` (raw to canonical column)."""
    from dataclasses import replace
    from ldsc import MungeConfig
    from ldsc._sumstats.munge_input import resolve_raw_schema
    return replace(resolve_raw_schema(str(path), MungeConfig(), config), column_map=column_map)


def test_ldscore_collects_all_build_evidence_before_error(tmp_path):
    paths = []
    for chrom, build in [(1, "hg19"), (2, "hg38")]:
        path = tmp_path / f"baseline.{chrom}.annot"
        coordinates(chrom, build).assign(base=1).to_csv(path, sep="\t", index=False)
        paths.append(str(path))
    keep = tmp_path / "small.tsv"
    coordinates(1, "hg19", n=2).to_csv(keep, sep="\t", index=False)
    bed = tmp_path / "regions.bed"
    bed.write_text("1\t0\t100\n")
    configs = ldscore_configs(baseline_annot_sources=paths, regr_snps_file=str(keep),
                              query_annot_bed_sources=[str(bed)])
    with pytest.raises(LDSCInputError) as caught:
        _resolve_ldscore_chr_pos_genome_build(configs, "auto")
    message = str(caught.value)
    for expected in ("hg19:", "hg38:", "unresolved:", "unchecked:",
                     "baseline.1.annot", "baseline.2.annot", "small.tsv", "regions.bed",
                     "--baseline-annot-sources", "--regr-snps-file", "--genome-build hg19"):
        assert expected in message


def test_annotate_exact_chr2_grid_infers_and_publishes_build(tmp_path):
    from ldsc import GlobalConfig, run_annotate

    grid, bed, output = tmp_path / "grid.annot", tmp_path / "region.bed", tmp_path / "out"
    coordinates(2, "hg38").assign(base=1).to_csv(grid, sep="\t", index=False)
    bed.write_text("2\t0\t1000000000\n")
    result = run_annotate(ref_snp_annot_sources=[grid], query_annot_bed_sources=[bed],
                          global_config=GlobalConfig(snp_identifier="chr_pos", genome_build="auto"),
                          output_dir=output)
    assert result.config_snapshot.genome_build == "hg38"
    emitted = pd.read_csv(output / "query.2.annot.gz", sep="\t")
    assert emitted.BP.tolist() == coordinates(2, "hg38").POS.tolist()


def test_annotate_checks_every_bim_before_publication(tmp_path):
    from ldsc import GlobalConfig, run_annotate

    bims = []
    for chrom, build in [(1, "hg19"), (2, "hg38")]:
        path = tmp_path / f"chr{chrom}.bim"
        frame = coordinates(chrom, build).assign(SNP=lambda f: "rs" + f.POS.astype(str), CM=0, A1="A", A2="C")
        frame[["CHR", "SNP", "CM", "POS", "A1", "A2"]].to_csv(path, sep="\t", header=False, index=False)
        bims.append(path)
    bed = tmp_path / "region.bed"
    bed.write_text("1\t0\t1000000000\n2\t0\t1000000000\n")
    output = tmp_path / "out"
    with pytest.raises(LDSCInputError, match="Genome-build consistency") as caught:
        run_annotate(ref_snp_bim_sources=bims, query_annot_bed_sources=[bed],
                     global_config=GlobalConfig(snp_identifier="chr_pos", genome_build="auto"), output_dir=output)
    assert "chr1.bim" in str(caught.value) and "chr2.bim" in str(caught.value)
    assert not list(output.glob("*.annot.gz"))


def test_restriction_prefers_matching_build_column(tmp_path):
    from ldsc._core.identifiers import read_snp_restriction_keys
    path = tmp_path / 'keep.tsv'
    pd.DataFrame({'CHR': [1], 'POS': [999], 'hg19_POS': [123], 'hg38_POS': [456]}).to_csv(path, sep='\t', index=False)
    keys = read_snp_restriction_keys(path, 'chr_pos', genome_build='hg19')
    assert keys.keys == {'1:123'}


def test_panel_cm_auto_waits_for_inference(tmp_path):
    from ldsc import R2MatrixBuildConfig
    config = R2MatrixBuildConfig(plink_prefix='panel', output_dir=tmp_path,
        source_genome_build='auto', ld_wind_cm=1,
        genetic_map_hg19_sources='hg19.map', genetic_map_hg38_sources='hg38.map')
    assert config.source_genome_build == 'auto'


@pytest.mark.parametrize('requested, fails', [('auto', True), ('hg19', False)])
def test_panel_keep_list_requires_evidence_only_in_auto(tmp_path, requested, fails):
    from ldsc import R2MatrixBuildConfig, R2MatrixBuilder, GlobalConfig
    prefix = tmp_path / 'panel'
    frame = coordinates(1, 'hg19').assign(SNP=lambda f: 'rs' + f.POS.astype(str), CM=0, A1='A', A2='C')
    frame[['CHR', 'SNP', 'CM', 'POS', 'A1', 'A2']].to_csv(str(prefix)+'.bim', sep='\t', header=False, index=False)
    keep = tmp_path / 'keep.tsv'
    coordinates(1, 'hg38', 2).to_csv(keep, sep='\t', index=False)
    config = R2MatrixBuildConfig(plink_prefix=str(prefix), source_genome_build=requested,
        output_dir=tmp_path / 'out', ld_wind_kb=100, ref_panel_snps_file=keep)
    builder = R2MatrixBuilder(GlobalConfig(snp_identifier='chr_pos'))
    if fails:
        with pytest.raises(LDSCInputError, match='--source-genome-build hg19') as caught:
            builder._resolve_source_genome_build(config, [str(prefix)])
        assert 'keep.tsv' in str(caught.value)
    else:
        concrete = builder._resolve_source_genome_build(config, [str(prefix)])
        state = builder._prepare_build_state(concrete)
        assert state is not None


@pytest.mark.parametrize('requested, fails', [('auto', True), ('hg19', False)])
def test_munge_checks_small_coordinate_keep_list(tmp_path, requested, fails):
    from ldsc import GlobalConfig
    from ldsc._sumstats.munge_input import resolve_source_coordinates
    source, keep = tmp_path / 'raw.tsv', tmp_path / 'keep.tsv'
    coordinates(1, 'hg19').to_csv(source, sep='\t', index=False)
    coordinates(1, 'hg38', 2).to_csv(keep, sep='\t', index=False)
    config = GlobalConfig(snp_identifier='chr_pos', genome_build=requested)
    if fails:
        with pytest.raises(LDSCInputError, match='--source-genome-build hg19') as caught:
            resolve_source_coordinates(_raw_schema(source, {'CHR': 'CHR', 'POS': 'POS'}, config), config, restriction_path=keep)
        assert 'keep.tsv' in str(caught.value) and 'raw.tsv' in str(caught.value)
    else:
        result = resolve_source_coordinates(_raw_schema(source, {'CHR': 'CHR', 'POS': 'POS'}, config), config, restriction_path=keep)
        assert result['genome_build'] == 'hg19'


def test_munge_explicit_build_does_not_read_text_coordinate_rows(tmp_path, monkeypatch):
    from ldsc import GlobalConfig
    from ldsc._genome import build_policy
    from ldsc._sumstats import munge_input
    from ldsc._sumstats.munge_input import resolve_source_coordinates
    source = tmp_path / 'raw.tsv'
    coordinates(1, 'hg38').to_csv(source, sep='\t', index=False)

    config = GlobalConfig(snp_identifier='chr_pos', genome_build='hg19')
    schema = _raw_schema(source, {'CHR': 'CHR', 'POS': 'POS'}, config)

    def unexpected_read(*args, **kwargs):
        raise AssertionError('an explicit build read the raw coordinate rows')

    monkeypatch.setattr(build_policy, 'table_frames', unexpected_read)
    monkeypatch.setattr(munge_input, 'read_raw_sumstats', unexpected_read)
    result = resolve_source_coordinates(schema, config)
    assert result['genome_build'] == 'hg19'
    assert result['genome_build_inferred'] is False


def test_munge_trusts_the_selected_build_specific_source_column(tmp_path):
    from ldsc import GlobalConfig
    from ldsc._sumstats.munge_input import resolve_source_coordinates
    source = tmp_path / 'raw.tsv'
    coordinates(1, 'hg38', 2).rename(columns={'POS': 'hg19_POS'}).to_csv(source, sep='\t', index=False)
    config = GlobalConfig(snp_identifier='chr_pos', genome_build='auto')
    result = resolve_source_coordinates(_raw_schema(source, {'CHR': 'CHR', 'hg19_POS': 'POS'}, config), config)
    assert result['genome_build'] == 'hg19'
    assert result['genome_build_inferred'] is False


def test_munge_preview_trusts_the_selected_build_specific_source_column(tmp_path):
    from ldsc._sumstats.munger import main
    source = tmp_path / 'raw.tsv'
    source.write_text('CHR hg19_POS SNP A1 A2 P BETA N\n1 123 rs1 A G 0.05 0.1 1000\n')
    result = main(['--raw-sumstats-file', str(source), '--output-dir', str(tmp_path / 'unused'),
                   '--pos', 'hg19_POS', '--source-genome-build', 'auto', '--output-genome-build', 'hg19',
                   '--infer-only', '--no-snp-restriction'])
    assert result.runnable
    assert result.source_genome_build == 'hg19'
    assert not (tmp_path / 'unused').exists()


def test_munge_preview_infers_the_build_of_a_dense_sorted_chromosome(tmp_path):
    # A full imputed GWAS sorted by position reaches few reference SNPs in its first rows of a chromosome;
    # the build check must use every row, as the tutorial's raw files require.
    from ldsc._sumstats.munger import main
    raw = dense_sorted_chromosome(1, 'hg19')
    reference_rows = coordinates(1, 'hg19', n=None)
    assert raw.head(5000).POS.isin(reference_rows.POS).sum() < 200 <= raw.POS.isin(reference_rows.POS).sum()
    source = tmp_path / 'raw.tsv'
    raw.assign(SNP='rs1', A1='A', A2='G', P=0.5, BETA=0.1, N=1000).to_csv(source, sep='\t', index=False)
    result = main(['--raw-sumstats-file', str(source), '--output-dir', str(tmp_path / 'unused'),
                   '--snp-identifier', 'chr_pos', '--source-genome-build', 'auto',
                   '--output-genome-build', 'hg19', '--infer-only'])
    assert result.source_genome_build == 'hg19', result.notes


def test_munge_preview_infers_the_build_of_a_gwas_with_chromosome_23_rows(tmp_path):
    # The packaged reference covers autosomes only; chromosome 23 (X) rows must not block inference.
    from ldsc._sumstats.munger import main
    raw = pd.concat([dense_sorted_chromosome(1, 'hg19'), pd.DataFrame({'CHR': '23', 'POS': range(2_700_000, 2_750_000, 100)})])
    source = tmp_path / 'raw.tsv'
    raw.assign(SNP='rs1', A1='A', A2='G', P=0.5, BETA=0.1, N=1000).to_csv(source, sep='\t', index=False)
    result = main(['--raw-sumstats-file', str(source), '--output-dir', str(tmp_path / 'unused'),
                   '--snp-identifier', 'chr_pos', '--source-genome-build', 'auto',
                   '--output-genome-build', 'hg19', '--infer-only'])
    assert result.source_genome_build == 'hg19', result.notes


def test_chromosomes_outside_the_packaged_reference_are_unchecked():
    from ldsc._genome.build_policy import GenomeBuildCheck
    uncovered = pd.DataFrame({'CHR': ['X'] * 300 + ['Y'] * 20 + ['MT'] * 5, 'POS': range(1000, 1325)})
    check = GenomeBuildCheck('auto', context='test')
    check.frames('--raw-sumstats-file', 'raw', [pd.concat([coordinates(1, 'hg19'), uncovered])])
    assert check.resolve() == 'hg19'
    assert [(entry.source, entry.chromosome, entry.unchecked) for entry in check.evidence if not entry.builds] == [
        ('raw', 'X', True), ('raw', 'Y', True), ('raw', 'MT', True)]
    # Without a covered chromosome there is no checked evidence, so auto still fails.
    only = GenomeBuildCheck('auto', context='test')
    only.frames('--raw-sumstats-file', 'raw', [uncovered])
    with pytest.raises(LDSCInputError, match='could not be inferred'):
        only.resolve()


def _failed_build_check(check):
    """Return the error that ``check.resolve()`` raises and its report."""
    with pytest.raises(LDSCInputError) as caught:
        check.resolve()
    return caught.value, str(caught.value)


def test_cli_reports_a_failed_build_check_once(tmp_path):
    # The CLI boundary owns the terminal error report (docs/dev/design/logging.md); the workflow log keeps
    # one copy in its failure footer.
    import subprocess
    import sys
    raw = tmp_path / 'raw.tsv'
    raw.write_text('SNP CHR POS A1 A2 P BETA N\n'
                   + ''.join(f'rs{i} 1 {1000 * (i + 1)} A G 0.5 0.1 1000\n' for i in range(50)))
    result = subprocess.run(
        [sys.executable, '-m', 'ldsc', 'munge-sumstats', '--raw-sumstats-file', str(raw),
         '--snp-identifier', 'chr_pos', '--source-genome-build', 'auto', '--output-genome-build', 'hg19',
         '--output-dir', str(tmp_path / 'out')],
        capture_output=True, text=True, check=False)
    assert result.returncode == 1
    assert result.stderr.count('Genome-build consistency check failed') == 1, result.stderr
    log = (tmp_path / 'out' / 'diagnostics' / 'sumstats.log').read_text()
    assert log.count('Genome-build consistency check failed') == 1


def test_failed_report_merges_the_chromosomes_of_one_outcome(caplog):
    import logging
    from ldsc._genome.build_policy import GenomeBuildCheck
    sparse = pd.DataFrame({'CHR': [str(chrom) for chrom in (1, 2, 3) for _ in range(50)],
                           'POS': [100 * (index + 1) for _ in range(3) for index in range(50)]})
    uncovered = pd.DataFrame({'CHR': 'X', 'POS': range(1000, 1300)})
    check = GenomeBuildCheck('auto', context='test', logger=logging.getLogger('LDSC.test'))
    check.frames('--raw-sumstats-file', 'raw', [pd.concat([sparse, coordinates(2, 'hg19', 10), uncovered])])
    with caplog.at_level(logging.INFO):
        error, message = _failed_build_check(check)
    assert ('    --raw-sumstats-file: raw [chr1-3] (too few informative HM3 matches: at most 10 per chromosome; '
            'at least 200 required)\n') in message
    assert ('    --raw-sumstats-file: raw [chrX] (not covered by the packaged HM3 inference SNPs; '
            'uses the workflow build)\n') in message
    assert 'Could not infer genome build for raw' not in message
    assert [(entry.chromosome, entry.matches) for entry in error.build_evidence] == [
        ('1', 0), ('2', 10), ('3', 0), ('X', None)]
    # Per-chromosome counts stay in the workflow log.
    assert 'raw [chr2] (too few informative HM3 matches: 10; at least 200 required)' in caplog.text


def test_failed_report_keeps_disagreeing_chromosomes_apart():
    from ldsc._genome.build_policy import GenomeBuildCheck
    mixed = lambda chrom: pd.concat([coordinates(chrom, 'hg19', 250), coordinates(chrom, 'hg38').iloc[250:]])
    check = GenomeBuildCheck('auto', context='test')
    check.frames('--raw-sumstats-file', 'raw', [pd.concat(
        [coordinates(1, 'hg19'), coordinates(2, 'hg19'), coordinates(3, 'hg38'), mixed(4), mixed(5)])])
    _, message = _failed_build_check(check)
    assert ('  hg19:\n    --raw-sumstats-file: raw [chr1, chr2] '
            '(coordinate inference; 500 informative HM3 matches; 1-based)\n') in message
    assert ('  hg38:\n    --raw-sumstats-file: raw [chr3] '
            '(coordinate inference; 500 informative HM3 matches; 1-based)\n') in message
    # Each inconclusive chromosome keeps its own line and hypothesis support (about 50% for each build).
    for chrom in (4, 5):
        line = next(line for line in message.splitlines() if line.startswith(f'    --raw-sumstats-file: raw [chr{chrom}] '))
        assert '(below the 98% support threshold; hypothesis support: hg19/1-based=' in line
        assert 'hg38/1-based=250/' in line


def test_failed_report_lists_two_build_inputs_as_either_build(tmp_path):
    from ldsc._genome.build_policy import GenomeBuildCheck
    from ldsc._genome.hm3 import packaged_hm3_curated_map_path
    keep = tmp_path / 'keep.tsv'
    pd.DataFrame({'CHR': [1], 'hg19_POS': [100], 'hg38_POS': [200]}).to_csv(keep, sep='\t', index=False)
    check = GenomeBuildCheck('auto', context='test')
    check.frames('--raw-sumstats-file', 'raw', [pd.DataFrame({'CHR': '1', 'POS': range(100, 5100, 100)})])
    check.paths('--sumstats-snps-file', packaged_hm3_curated_map_path(), restriction_mode='chr_pos')
    check.paths('--regr-snps-file', str(keep), restriction_mode='chr_pos')
    _, message = _failed_build_check(check)
    either = message.split('  either build:\n')[1].split('  unresolved:\n')[0]
    columns = 'build-specific position columns hg19_POS and hg38_POS; follows the resolved build'
    assert either == (f'    --sumstats-snps-file: packaged HM3 map (hm3_curated_map.tsv.gz) ({columns})\n'
                      f'    --regr-snps-file: {keep} ({columns})\n')


def test_converter_explicit_build_is_authoritative():
    from ldsc._genome.build_policy import GenomeBuildCheck
    from ldsc._ldscore.legacy_converter import _resolve_output_coordinates
    original = coordinates(1, 'hg38')
    check = GenomeBuildCheck('hg19', context='convert-legacy-ldscores')
    check.frames('--legacy-reference-dir', 'reference', [original])
    emitted, build, provenance = _resolve_output_coordinates(original, 'chr_pos', 'hg19', context='reference',
                                                             build_check=check)
    assert build == 'hg19'
    pd.testing.assert_frame_equal(emitted, original)
    assert provenance['inferred_build'] is None


@pytest.mark.parametrize('requested', ['auto', 'hg19'])
def test_in_memory_build_labels_are_declarations(requested):
    from ldsc._genome.build_policy import GenomeBuildCheck
    frame = coordinates(1, 'hg19', 2).assign(genome_build='GRCh38')
    check = GenomeBuildCheck(requested, context='in-memory annotations')
    check.declared('reference', 'panel', 'hg19')
    check.frames('annotations', 'frame', [frame])
    with pytest.raises(LDSCInputError, match='Conflicting genome-build evidence'):
        check.resolve()


def test_munge_preview_rejects_conflicting_source_declaration(tmp_path):
    from ldsc._sumstats.munger import main
    source = tmp_path / 'raw.tsv'
    source.write_text('CHR hg38_POS SNP A1 A2 P BETA N\n1 123 rs1 A G 0.05 0.1 1000\n')
    result = main(['--raw-sumstats-file', str(source), '--output-dir', str(tmp_path / 'unused'),
                   '--pos', 'hg38_POS', '--source-genome-build', 'hg19', '--output-genome-build', 'hg19',
                   '--infer-only', '--no-snp-restriction'])
    assert not result.runnable
    assert 'Conflicting genome-build evidence' in ' '.join(result.notes)
    assert not (tmp_path / 'unused').exists()


def test_converter_validates_weight_build_declaration_before_conversion(tmp_path, monkeypatch):
    from tests.ldscore.test_legacy_ldscore_converter import _write_unpartitioned_suite, _write_text
    from ldsc._ldscore.legacy_converter import convert_legacy_ldscores
    monkeypatch.setattr('ldsc._runtime.worker_runtime._INITIALIZED', True)
    reference, weights = tmp_path / 'reference', tmp_path / 'weights'
    _write_unpartitioned_suite(reference, weights)
    _write_text(weights / 'weights.2.l2.ldscore.gz', '# ldsc:genome_build=hg38\nCHR SNP BP L2\n2 rs2 201 2\n')
    with pytest.raises(LDSCInputError, match='Conflicting genome-build evidence') as caught:
        convert_legacy_ldscores(legacy_reference_dir=reference, legacy_weight_dir=weights,
                              output_dir=tmp_path / 'out', snp_identifier='chr_pos', genome_build='hg19')
    assert 'weights.2.l2.ldscore.gz' in str(caught.value)
    assert not (tmp_path / 'out' / 'metadata.json').exists()


def test_low_level_reference_validation_does_not_replace_input_build():
    from ldsc import GlobalConfig
    from ldsc._refpanel import adapters as ref_panel
    metadata = {'snp_identifier': 'chr_pos', 'genome_build': 'GRCh38'}
    with pytest.raises(LDSCInputError, match='Conflicting genome-build evidence'):
        ref_panel._validate_r2_identity_matches_config(metadata, GlobalConfig(snp_identifier='chr_pos', genome_build='hg19'))
    assert metadata['genome_build'] == 'GRCh38'


def test_regression_reports_all_traits_and_panel_without_override():
    from ldsc import GlobalConfig
    from ldsc._regression.alignment import _regression_genome_build
    panel = Namespace(config_snapshot=GlobalConfig(snp_identifier='chr_pos', genome_build='hg19'), output_paths={})
    tables = [Namespace(config_snapshot=GlobalConfig(snp_identifier='chr_pos', genome_build=build),
                        source_path=label, trait_name=label, provenance={})
              for label, build in [('first', 'hg38'), ('second', 'hg19')]]
    with pytest.raises(LDSCInputError) as caught:
        _regression_genome_build(tables, panel, 'chr_pos', context='rg')
    message = str(caught.value)
    assert all(label in message for label in ('first', 'second', '--ldscore-dir', 'hg19:', 'hg38:'))
    assert '--genome-build' not in message


def test_keep_list_generic_fallback_only_when_matching_build_column_absent(tmp_path):
    from ldsc._genome.build_policy import GenomeBuildCheck
    path = tmp_path / 'keep.csv'
    frame = coordinates(1, 'hg38').assign(hg19_POS=lambda f: f.POS + 100)
    frame.to_csv(path, index=False)
    check = GenomeBuildCheck('auto', context='test')
    check.declared('--r2-matrix-dir', 'panel', 'hg38')
    check.paths('--regr-snps-file', path, restriction_mode='chr_pos')
    assert check.resolve() == 'hg38'


def test_metadata_and_alternative_columns_are_trusted_without_inference(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from ldsc._genome.build_policy import GenomeBuildCheck
    reference, keep = tmp_path / 'panel.parquet', tmp_path / 'keep.tsv'
    table = pa.Table.from_pandas(coordinates(1, 'hg38', 2)).replace_schema_metadata({b'ldsc:genome_build': b'hg19'})
    pq.write_table(table, reference)
    pd.DataFrame({'CHR': [1], 'hg19_POS': [123], 'hg38_POS': [456], 'POS': [999]}).to_csv(keep, sep='\t', index=False)
    check = GenomeBuildCheck('auto', context='test')
    check.table('--r2-matrix-dir', reference)
    check.paths('--regr-snps-file', keep, restriction_mode='chr_pos')
    assert check.resolve() == 'hg19'
    assert check.inferences == []


def test_panel_auto_failure_is_written_to_workflow_log(tmp_path, monkeypatch):
    from ldsc._refpanel import builder as r2_matrix_builder
    monkeypatch.setattr('ldsc._runtime.worker_runtime._INITIALIZED', True)
    prefix = tmp_path / 'panel'
    frame = coordinates(1, 'hg19').assign(SNP=lambda f: 'rs' + f.POS.astype(str), CM=0, A1='A', A2='C')
    frame[['CHR', 'SNP', 'CM', 'POS', 'A1', 'A2']].to_csv(str(prefix)+'.bim', sep='\t', header=False, index=False)
    (tmp_path / 'panel.fam').write_text('f1 i1 0 0 1 -9\nf2 i2 0 0 2 -9\n')
    (tmp_path / 'panel.bed').write_bytes(b'\x6c\x1b\x01' + bytes(len(frame)))
    keep = tmp_path / 'keep.tsv'
    coordinates(1, 'hg19', 2).to_csv(keep, sep='\t', index=False)
    output = tmp_path / 'out'
    args = r2_matrix_builder.build_parser().parse_args([
        '--plink-prefix', str(prefix), '--output-dir', str(output), '--source-genome-build', 'auto',
        '--snp-identifier', 'chr_pos', '--ref-panel-snps-file', str(keep), '--ld-wind-kb', '1'])
    with pytest.raises(LDSCInputError, match='Genome-build consistency'):
        r2_matrix_builder.run_build_r2_matrix_from_args(args)
    logs = list((output / 'diagnostics').glob('build-r2-matrix*.log'))
    assert len(logs) == 1
    report = logs[0].read_text()
    assert 'keep.tsv' in report and 'unresolved:' in report and '--source-genome-build hg19' in report
    assert not list(output.glob('*/chr*_r2.parquet'))


def test_ldscore_plink_only_auto_resolves_from_bim(tmp_path):
    prefix = tmp_path / 'panel'
    frame = coordinates(2, 'hg38').assign(SNP=lambda f: 'rs' + f.POS.astype(str), CM=0, A1='A', A2='C')
    frame[['CHR', 'SNP', 'CM', 'POS', 'A1', 'A2']].to_csv(str(prefix)+'.bim', sep='\t', header=False, index=False)
    (tmp_path / 'panel.bed').write_bytes(b'\x6c\x1b\x01' + bytes(len(frame)))
    (tmp_path / 'panel.fam').write_text('f i 0 0 1 -9\n')
    assert _resolve_ldscore_chr_pos_genome_build(ldscore_configs(plink_prefix=str(prefix)), 'auto') == 'hg38'


def test_build_evidence_keeps_each_candidate_position_once():
    # Memory is bounded by the packaged table, yet scoring the kept rows equals scoring every row.
    from ldsc._genome.build_evidence import candidate_rows
    from ldsc._genome.build_inference import infer_chr_pos_build
    dense = dense_sorted_chromosome(1, 'hg19')
    kept = candidate_rows([dense, dense.head(3000)], context='test')
    assert list(kept) == ['1']
    assert kept['1'].POS.tolist() == sorted(set(coordinates(1, 'hg19', n=None).POS))
    whole = infer_chr_pos_build(dense, context='every row')
    assert infer_chr_pos_build(kept['1'], context='kept rows').match_counts == whole.match_counts


def test_build_sample_preserves_existing_invalid_coordinate_drop_policy():
    from ldsc._genome.build_policy import GenomeBuildCheck
    raw = pd.concat([pd.DataFrame({'CHR': ['chrUn', None], 'POS': ['bad', 123]}), coordinates(1, 'hg19')], ignore_index=True)
    check = GenomeBuildCheck('auto', context='test')
    check.frames('--raw-sumstats-file', 'raw', [raw])
    assert check.resolve() == 'hg19'


def test_conflicting_r2_footer_declarations_are_both_reported(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from ldsc._genome.build_policy import GenomeBuildCheck
    path = tmp_path / 'chr1_r2.parquet'
    table = pa.table({'IDX_1': [0]}).replace_schema_metadata({b'ldsc:genome_build': b'hg19', b'ldsc:sorted_by_build': b'hg38'})
    pq.write_table(table, path)
    check = GenomeBuildCheck('auto', context='test')
    check.table('--r2-matrix-dir', path)
    with pytest.raises(LDSCInputError, match='Conflicting genome-build evidence') as caught:
        check.resolve()
    assert 'ldsc:genome_build' in str(caught.value) and 'ldsc:sorted_by_build' in str(caught.value)


def test_r2_sidecar_declaration_participates_with_an_explicit_build(tmp_path):
    import gzip
    import pyarrow as pa
    import pyarrow.parquet as pq
    from ldsc._genome.build_policy import GenomeBuildCheck
    path = tmp_path / 'chr1_r2.parquet'
    pq.write_table(pa.table({'IDX_1': [0]}).replace_schema_metadata(
        {b'ldsc:genome_build': b'hg19'}), path)
    with gzip.open(tmp_path / 'chr1_meta.tsv.gz', 'wt') as stream:
        stream.write('# ldsc:genome_build=hg38\nCHR\tPOS\n1\t123\n')
    check = GenomeBuildCheck('auto', context='test')
    check.table('--r2-matrix-dir', path)
    with pytest.raises(LDSCInputError, match='Conflicting genome-build evidence') as caught:
        check.resolve()
    assert 'chr1_r2.parquet' in str(caught.value) and 'chr1_meta.tsv.gz' in str(caught.value)
    explicit = GenomeBuildCheck('hg19', context='test')
    explicit.table('--r2-matrix-dir', path)
    with pytest.raises(LDSCInputError, match='hg38') as caught:
        explicit.resolve()
    assert 'chr1_meta.tsv.gz' in str(caught.value)
    assert 'hg19' in str(caught.value)


@pytest.mark.parametrize('requested, declared', [('hg19', 'GRCh38'), ('GRCh37', 'hg38')])
def test_explicit_build_rejects_conflicting_declarations(requested, declared):
    from ldsc._genome.build_policy import GenomeBuildCheck
    check = GenomeBuildCheck(requested, context='test')
    check.declared('gene catalog', 'genes.tsv', declared)
    with pytest.raises(LDSCInputError) as caught:
        check.resolve()
    message = str(caught.value)
    assert all(value in message for value in ('genes.tsv', 'hg19', 'hg38', 'No coordinates or build labels were changed'))


def test_explicit_build_accepts_aliases_and_unlabeled_coordinates_without_inference(tmp_path, monkeypatch):
    from ldsc._genome.build_policy import GenomeBuildCheck
    monkeypatch.setattr('ldsc._genome.build_policy.infer_chr_pos_build',
                        lambda *a, **k: pytest.fail('Explicit builds must not infer coordinates'))
    declared, unlabeled = tmp_path / 'declared.tsv', tmp_path / 'unlabeled.tsv'
    declared.write_text('# ldsc:genome_build=GRCh37\nCHR\tPOS\n1\t123\n')
    unlabeled.write_text('CHR\tPOS\n1\t456\n')
    check = GenomeBuildCheck('hg19', context='test')
    check.table('annotations', declared)
    check.table('annotations', unlabeled)
    assert check.resolve() == 'hg19'
    assert check.inferences == []


@pytest.mark.parametrize('declared, fails', [('GRCh37', False), ('hg38', True)])
def test_munge_preserves_bzip2_build_validation(tmp_path, declared, fails):
    import bz2
    from ldsc import GlobalConfig
    from ldsc._sumstats.munge_input import resolve_source_coordinates
    path = tmp_path / 'raw.tsv.bz2'
    with bz2.open(path, 'wt') as stream:
        stream.write(f'CHR\tPOS\tgenome_build\n1\t123\t{declared}\n')
    config = GlobalConfig(snp_identifier='chr_pos', genome_build='hg19')
    def resolve():
        return resolve_source_coordinates(_raw_schema(path, {'CHR': 'CHR', 'POS': 'POS'}, config), config)
    if fails:
        with pytest.raises(LDSCInputError, match='Conflicting genome-build evidence') as caught:
            resolve()
        assert str(path) in str(caught.value)
    else:
        assert resolve()['genome_build'] == 'hg19'


def test_annotation_sidecar_declarations_must_agree(tmp_path):
    import json
    from ldsc._genome.build_policy import GenomeBuildCheck
    path = tmp_path / 'baseline.annot'
    path.write_text('CHR\tPOS\tbase\n1\t123\t1\n')
    (tmp_path / 'diagnostics').mkdir()
    (tmp_path / 'diagnostics' / 'metadata.json').write_text(json.dumps({
        'artifact_type': 'annotation_projection', 'files': {'baseline_annotations': [path.name]},
        'projection_genome_build': 'hg19', 'genome_build': 'hg38'}))
    check = GenomeBuildCheck('hg19', context='test')
    check.table('baseline annotations', path)
    with pytest.raises(LDSCInputError, match='Conflicting genome-build evidence'):
        check.resolve()


def test_mixed_catalog_labels_are_conflicts_not_coordinate_alternatives(tmp_path):
    from ldsc._genome.build_policy import GenomeBuildCheck
    path = tmp_path / 'mixed.tsv'
    path.write_text('CHR\tPOS\tgenome_build\n1\t123\thg19\n2\t456\thg38\n')
    check = GenomeBuildCheck('hg19', context='test')
    check.table('catalog', path)
    with pytest.raises(LDSCInputError, match='mixed.tsv'):
        check.resolve()


@pytest.mark.parametrize('build', ['hg19', 'hg38'])
def test_explicit_build_selects_coordinate_alternatives(tmp_path, build):
    from ldsc._genome.build_policy import GenomeBuildCheck
    path = tmp_path / 'alternatives.tsv'
    path.write_text('CHR\thg19_POS\thg38_POS\n1\t123\t456\n')
    check = GenomeBuildCheck(build, context='test')
    check.table('restriction', path)
    assert check.resolve() == build


def test_ldscore_explicit_build_checks_annotation_metadata(tmp_path):
    path = tmp_path / 'baseline.annot'
    path.write_text('# ldsc:genome_build=GRCh38\nCHR\tPOS\tbase\n1\t123\t1\n')
    with pytest.raises(LDSCInputError, match='baseline.annot'):
        _resolve_ldscore_chr_pos_genome_build(ldscore_configs(baseline_annot_sources=[path]), 'hg19')


def test_munge_explicit_source_build_checks_selected_column_and_metadata(tmp_path):
    from ldsc import GlobalConfig
    from ldsc._sumstats.munge_input import resolve_source_coordinates
    source = tmp_path / 'raw.tsv'
    source.write_text('CHR\thg38_POS\n1\t123\n')
    with pytest.raises(LDSCInputError, match='raw.tsv'):
        config = GlobalConfig(snp_identifier='chr_pos', genome_build='hg19')
        resolve_source_coordinates(_raw_schema(source, {'CHR': 'CHR', 'hg38_POS': 'POS'}, config), config)


def test_panel_explicit_source_build_checks_keep_list_declaration(tmp_path):
    from ldsc import GlobalConfig, R2MatrixBuilder, R2MatrixBuildConfig
    keep = tmp_path / 'keep.tsv'
    keep.write_text('# ldsc:genome_build=hg38\nCHR\tPOS\n1\t123\n')
    config = R2MatrixBuildConfig(plink_prefix='panel', output_dir=tmp_path / 'out',
        source_genome_build='hg19', ref_panel_snps_file=keep, ld_wind_kb=1)
    with pytest.raises(LDSCInputError, match='keep.tsv'):
        R2MatrixBuilder(GlobalConfig(snp_identifier='chr_pos'))._resolve_source_genome_build(config, [])


def test_declared_footer_and_column_must_agree(tmp_path):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from ldsc._genome.build_policy import GenomeBuildCheck
    path = tmp_path / 'conflicting.parquet'
    pq.write_table(pa.table({'CHR': [1], 'POS': [123], 'genome_build': ['hg38']})
                   .replace_schema_metadata({b'ldsc:genome_build': b'hg19'}), path)
    check = GenomeBuildCheck('hg19', context='test')
    check.table('annotations', path)
    with pytest.raises(LDSCInputError, match='conflicting.parquet'):
        check.resolve()


@pytest.mark.parametrize('requested', ['hg19', 'auto'])
def test_ldscore_selects_one_available_panel_build(tmp_path, requested):
    import pyarrow as pa
    import pyarrow.parquet as pq
    root = tmp_path / 'panel'
    for build in ('hg19', 'hg38'):
        child = root / build
        child.mkdir(parents=True)
        pq.write_table(pa.table({'IDX_1': [0]}).replace_schema_metadata(
            {b'ldsc:genome_build': build.encode()}), child / 'chr1_r2.parquet')
    baseline = tmp_path / 'baseline.annot'
    baseline.write_text('# ldsc:genome_build=hg19\nCHR\tPOS\tbase\n1\t123\t1\n')
    configs = ldscore_configs(r2_matrix_dir=root, baseline_annot_sources=[baseline])
    assert _resolve_ldscore_chr_pos_genome_build(configs, requested) == 'hg19'
