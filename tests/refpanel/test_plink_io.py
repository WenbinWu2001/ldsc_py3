from pathlib import Path
from contextlib import ExitStack, closing
import tempfile
import unittest

import numpy as np
from numpy.testing import assert_array_almost_equal, assert_array_equal
import pandas as pd


from ldsc._core import plink_files as ps
from ldsc._ldscore import compute as ld
from ldsc._refpanel.plink import PlinkBEDFile
from ldsc._refpanel.r2_format import build_index_remap
from ldsc._refpanel.windows import get_block_lefts
from ldsc.errors import LDSCConfigError, LDSCInputError, LDSCInternalError
from tests.ref_panel_helpers import write_r2_matrix_chromosome

try:
    import bitarray as ba
except ModuleNotFoundError:
    ba = None


PLINK_FIXTURES = Path(__file__).resolve().parents[1] / "fixtures" / "plink"


class LDScoreHelpersTest(unittest.TestCase):
    def test_get_block_lefts(self):
        cases = [
            (np.arange(1, 6), 5, np.zeros(5)),
            (np.arange(1, 6), 0, np.arange(0, 5)),
            ((1, 4, 6, 7, 7, 8), 2, (0, 1, 1, 2, 2, 2)),
        ]
        for coords, max_dist, expected in cases:
            assert_array_equal(get_block_lefts(coords, max_dist), expected)

    def test_get_block_lefts_returns_integer_indices(self):
        self.assertTrue(np.issubdtype(get_block_lefts(np.arange(3), 1).dtype, np.integer))


@unittest.skipIf(ba is None, "bitarray dependency is not installed")
class PlinkBedFileTest(unittest.TestCase):
    def setUp(self):
        self.snp_count = 8
        self.sample_count = 5
        self.bim = ps.PlinkBIMFile(str(PLINK_FIXTURES / "plink.bim"))

    def test_bed(self):
        bed = PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim)
        self.assertEqual(bed.m, 4)
        self.assertEqual(bed.n, self.sample_count)
        self.assertEqual(len(bed.geno), 64)
        expected = np.array([0.6, 0.6, 0.625, 0.625])
        assert_array_almost_equal(bed.freq, expected)

    def test_filter_snps(self):
        bed = PlinkBEDFile(
            str(PLINK_FIXTURES / "plink.bed"),
            self.sample_count,
            self.bim,
            keep_snps=[1, 4],
        )
        self.assertEqual(bed.m, 1)
        self.assertEqual(bed.n, 5)
        self.assertEqual(bed.geno[0:10], ba.bitarray("0001011111"))

    def test_filter_indivs(self):
        bed = PlinkBEDFile(
            str(PLINK_FIXTURES / "plink.bed"),
            self.sample_count,
            self.bim,
            keep_indivs=[0, 1],
        )
        self.assertEqual(bed.m, 2)
        self.assertEqual(bed.n, 2)
        self.assertEqual(bed.geno[0:4], ba.bitarray("0001"))
        self.assertEqual(bed.geno[8:12], ba.bitarray("0001"))

    def test_filter_indivs_and_snps(self):
        bed = PlinkBEDFile(
            str(PLINK_FIXTURES / "plink.bed"),
            self.sample_count,
            self.bim,
            keep_snps=[1, 5],
            keep_indivs=[0, 1],
        )
        self.assertEqual(bed.m, 1)
        self.assertEqual(bed.n, 2)
        self.assertEqual(bed.geno[0:4], ba.bitarray("0001"))

    def test_keep_indivs_index_equal_to_the_sample_count_is_rejected(self):
        # Index n would read the padding bits after the last individual as a sample.
        with self.assertRaisesRegex(LDSCInputError, "outside the `.fam` sample range"):
            PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim,
                         keep_indivs=[0, self.sample_count])

    def test_keep_snps_index_equal_to_the_snp_count_is_rejected(self):
        with self.assertRaisesRegex(LDSCInputError, "outside the `.bim` SNP range"):
            PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim,
                         keep_snps=[0, self.snp_count])

    def test_negative_keep_indivs_index_is_rejected(self):
        # A negative index would count from the end of the sample row, padding bits included.
        with self.assertRaisesRegex(LDSCInputError, "outside the `.fam` sample range"):
            PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim,
                         keep_indivs=[-1, 0])

    def test_negative_keep_snps_index_is_rejected(self):
        with self.assertRaisesRegex(LDSCInputError, "outside the `.bim` SNP range"):
            PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim,
                         keep_snps=[-1])

    def test_bad_filename(self):
        with self.assertRaises(LDSCInputError):
            PlinkBEDFile(str(PLINK_FIXTURES / "plink.bim"), 9, self.bim)

    def test_next_snps_errors(self):
        bed = PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim)
        with self.assertRaises(LDSCConfigError):
            bed.nextSNPs(0)
        with self.assertRaises(LDSCInternalError):
            bed.nextSNPs(5)

    def test_next_snps(self):
        for width in [1, 2, 3]:
            bed = PlinkBEDFile(
                str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim
            )
            x = bed.nextSNPs(width)
            self.assertEqual(x.shape, (5, width))
            self.assertTrue(np.all(np.abs(np.mean(x, axis=0)) < 0.01))
            self.assertTrue(np.all(np.abs(np.std(x, axis=0) - 1) < 0.01))

    def test_next_snps_dtype_default_is_float64(self):
        bed = PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim)
        x = bed.nextSNPs(3)
        self.assertEqual(x.dtype, np.float64)

    def test_next_snps_dtype_float32_matches_float64(self):
        width = 4
        bed = PlinkBEDFile(str(PLINK_FIXTURES / "plink.bed"), self.sample_count, self.bim)
        x64 = bed.nextSNPs(width)
        bed._currentSNP -= width
        x32 = bed.nextSNPs(width, dtype=np.float32)
        self.assertEqual(x32.dtype, np.float32)
        np.testing.assert_allclose(x32, x64, rtol=1e-4, atol=1e-5)


class IndexParquetRuntimeTest(unittest.TestCase):
    """Tests for the 4-column index parquet schema path."""

    def _panel_meta(self, snps, bps, *, a1="A", a2="C"):
        return pd.DataFrame(
            {
                "CHR": ["1"] * len(snps),
                "POS": list(bps),
                "SNP": list(snps),
                "A1": [a1] * len(snps),
                "A2": [a2] * len(snps),
                "CM": [0.0] * len(snps),
                "MAF": [0.3] * len(snps),
            }
        )

    def _write_index_panel(self, tmpdir, panel_meta, pairs, *, genome_build="hg19", row_group_size=2):
        """Write one R2 matrix chromosome and open it for ldscore."""
        from ldsc._refpanel.r2_format import R2MatrixChromosome

        write_r2_matrix_chromosome(Path(tmpdir), panel_meta, pairs, genome_build=genome_build,
                                   n_samples=10, row_group_size=row_group_size)
        return R2MatrixChromosome.open(Path(tmpdir), "1", command="ldscore")

    def _reader(self, chromosome, reader_meta, *, genome_build="hg19"):
        return chromosome.pair_reader(reader_meta, "rsid", genome_build)

    def test_index_init_raises_on_build_mismatch(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            panel = self._panel_meta(["rs1", "rs2"], [100, 120])
            chromosome = self._write_index_panel(tmpdir, panel, [{"i": 0, "j": 1, "R2": 0.5, "sign": "+"}],
                                                 genome_build="hg19")
            with self.assertRaises(LDSCInputError) as ctx:
                self._reader(chromosome, panel, genome_build="hg38")
            self.assertIn("hg19", str(ctx.exception))
            self.assertIn("hg38", str(ctx.exception))

    def test_build_index_remap_rejects_collapsing_sidecar(self):
        # Two distinct panel rows share an rsID; under rsid mode they collapse
        # onto the single retained "rsX", which must be a hard error.
        full = pd.DataFrame({"SNP": ["rsX", "rsY", "rsX"]})
        retained = pd.DataFrame({"SNP": ["rsX", "rsY"]})
        with self.assertRaises(LDSCInputError) as ctx:
            build_index_remap(full, retained, "rsid")
        self.assertIn("collapse", str(ctx.exception).lower())

    def test_build_index_remap_injective_builds_retained_build_idx(self):
        # rsB is absent from the retained universe (maps to -1); rsA, rsC are kept.
        full = pd.DataFrame({"SNP": ["rsA", "rsB", "rsC"]})
        retained = pd.DataFrame({"SNP": ["rsA", "rsC"]})
        remap, retained_build_idx = build_index_remap(full, retained, "rsid")
        np.testing.assert_array_equal(remap, [0, -1, 1])
        np.testing.assert_array_equal(retained_build_idx, [0, 2])

    def test_iter_all_pairs_yields_every_stored_pair_once(self):
        # The reader is closed before the directory is removed: an open file blocks removal on NFS.
        with tempfile.TemporaryDirectory() as tmpdir, ExitStack() as readers:
            snps = ["rs1", "rs2", "rs3", "rs4"]
            bps = [100, 120, 140, 160]
            panel = self._panel_meta(snps, bps)
            pairs = [
                {"i": 0, "j": 1, "R2": 0.4, "sign": "+"},
                {"i": 0, "j": 2, "R2": 0.2, "sign": "+"},
                {"i": 1, "j": 2, "R2": 0.6, "sign": "+"},
                {"i": 2, "j": 3, "R2": 0.5, "sign": "+"},
            ]
            reader = readers.enter_context(closing(
                self._reader(self._write_index_panel(tmpdir, panel, pairs, row_group_size=4), panel)))
            seen = {}
            for i, j, r2v in reader.iter_all_pairs(batch_rows=2):
                self.assertLessEqual(len(i), 2)
                self.assertEqual(i.dtype, np.dtype("int32"))
                self.assertEqual(r2v.dtype, np.dtype("float32"))
                for a, b, v in zip(i.tolist(), j.tolist(), r2v.tolist()):
                    seen[(a, b)] = v
            self.assertEqual(sorted(seen), [(0, 1), (0, 2), (1, 2), (2, 3)])
            # int16-quantized R2: tolerance is the half-step
            np.testing.assert_allclose(
                [seen[k] for k in [(0, 1), (0, 2), (1, 2), (2, 3)]],
                [0.4, 0.2, 0.6, 0.5], rtol=0, atol=2e-5,
            )

    def test_streaming_chunk_size_invariant(self):
        rng = np.random.default_rng(1)
        n = 12
        snps = [f"rs{k+1}" for k in range(n)]
        bps = [100 + 10 * k for k in range(n)]
        panel = self._panel_meta(snps, bps)
        pairs = []
        for a in range(n):
            for b in range(a + 1, min(a + 4, n)):
                pairs.append({"i": a, "j": b, "R2": float(rng.uniform(0.05, 0.95)), "sign": "+"})
        with tempfile.TemporaryDirectory() as tmpdir, ExitStack() as readers:
            reader = readers.enter_context(closing(
                self._reader(self._write_index_panel(tmpdir, panel, pairs, row_group_size=3), panel)))
            block_left = np.array([max(0, k - 3) for k in range(n)], dtype=np.int64)
            annot = rng.uniform(0, 1, size=(n, 3)).astype(np.float32)
            tiny = ld.ld_score_streaming_from_r2_reader(block_left, annot, reader, chunk_pairs=2)
            whole = ld.ld_score_streaming_from_r2_reader(block_left, annot, reader, chunk_pairs=10**9)
            np.testing.assert_allclose(tiny, whole, rtol=0, atol=1e-6)
