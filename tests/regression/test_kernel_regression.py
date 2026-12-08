import math
from types import SimpleNamespace
import unittest
from unittest import mock

import numpy as np

from ldsc._regression import estimators as reg
from ldsc.errors import LDSCInternalError


class NumericalErrorHandlingTest(unittest.TestCase):
    def test_zero_se_retains_legacy_fallback_under_permissive_numpy_policy(self):
        with np.errstate(divide="ignore", invalid="ignore"):
            before = np.geterr().copy()
            p, z = reg.p_z_norm(np.float64(0.0), np.float64(0.0))
            self.assertEqual((p, z), (0.0, float("inf")))
            self.assertEqual(np.geterr(), before)

    def test_zero_weight_denominator_still_raises_under_permissive_numpy_policy(self):
        ones = np.ones((2, 1))
        with np.errstate(divide="ignore", invalid="ignore"):
            before = np.geterr().copy()
            with self.assertRaisesRegex(LDSCInternalError, "variance denominator"):
                reg.Gencov.weights(
                    ones, ones, ones, ones, 10.0, 0.0, 0.0, 0.0,
                    intercept_hsq1=0.0,
                )
            self.assertEqual(np.geterr(), before)


def _pattern_design(n_repeats=10):
    """Four LD-score rows whose column sums are 8 and 4, so each column's share
    of the summed LD score is exactly 2/3 and 1/3 under a constant sample size."""
    pattern = np.array([[1.0, 1.0], [2.0, 0.0], [3.0, 1.0], [2.0, 2.0]])
    x = np.tile(pattern, (n_repeats, 1))
    w_ld = np.tile(np.array([[1.0], [2.0], [3.0], [4.0]]), (n_repeats, 1))
    return x, w_ld


class MultiColumnWeightUpdateTest(unittest.TestCase):
    """The IRWLS update reads the fitted intercept and projects every slope onto
    the summed LD score: slope = sum_c b_c * share_c, share_c = mean(N l_c) / mean(N l_tot).

    Worked example: N = 100 (so Nbar = 100), M = [20, 10] (M_tot = 30),
    shares 2/3 and 1/3, slopes b = (0.9, 0.3) on the N/Nbar-scaled design.
    The heritability on the summed-LD-score scale is 30 * (0.9 * 2/3 + 0.3 * 1/3) / 100 = 0.21,
    so the heteroskedasticity term is intercept + 0.21 * 100 / 30 * l_tot = intercept + 0.7 * l_tot.
    """

    def setUp(self):
        self.x, self.w_ld = _pattern_design()
        n = len(self.x)
        self.N = np.full((n, 1), 100.0)
        self.M = np.array([[20.0, 10.0]])
        self.l_tot = self.x.sum(axis=1).reshape(-1, 1)

    def test_heritability_update_uses_fitted_intercept_and_projected_slope(self):
        chisq = 1.0 + 0.01 * self.l_tot + 0.001 * (np.arange(len(self.x)).reshape(-1, 1) % 3)
        fit = reg.Hsq(chisq, self.x, self.w_ld, self.N, self.M, n_blocks=10, old_weights=True)
        cases = (
            ("free intercept", np.array([[0.9], [0.3], [1.05]]), None, 1.05),
            ("fixed intercept", np.array([[0.9], [0.3]]), 1.0, 1.0),
        )
        for label, coef, fixed, intercept in cases:
            with self.subTest(label):
                ref_ld_tot = self.l_tot if fixed is not None else np.hstack([self.l_tot, np.ones_like(self.l_tot)])
                weights = fit._update_func((coef,), ref_ld_tot, self.w_ld, self.N, 30.0, 100.0, fixed)
                expected = 1.0 / (2.0 * (intercept + 0.7 * self.l_tot) ** 2) / self.w_ld
                np.testing.assert_allclose(weights, expected, rtol=1e-12, atol=0)

    def test_genetic_covariance_update_uses_fitted_intercept_and_projected_slope(self):
        rng = np.random.default_rng(0)
        z1 = rng.standard_normal((len(self.x), 1))
        z2 = 0.5 * z1 + rng.standard_normal((len(self.x), 1))
        fit = reg.Gencov(z1, z2, self.x, self.w_ld, self.N, self.N, self.M, 0.3, 0.6, 1.0, 1.1, n_blocks=10)
        coef = np.array([[0.9], [0.3], [0.2]])
        ref_ld_tot = np.hstack([self.l_tot, np.ones_like(self.l_tot)])
        weights = fit._update_func((coef,), ref_ld_tot, self.w_ld, self.N, 30.0, 100.0)
        # Var(z1 z2) = (N1 h1 l / M + 1.0)(N2 h2 l / M + 1.1) + (sqrt(N1 N2) rho_g l / M + 0.2)^2
        # with h1 = 0.3, h2 = 0.6, rho_g = 0.21, N = 100, M = 30.
        a = self.l_tot + 1.0
        b = 2.0 * self.l_tot + 1.1
        c = 0.7 * self.l_tot + 0.2
        np.testing.assert_allclose(weights, 1.0 / (a * b + c ** 2) / self.w_ld, rtol=1e-12, atol=0)

    def test_one_column_update_keeps_the_ldsc_rule(self):
        x = self.x[:, :1]
        l = x.reshape(-1, 1)
        chisq = 1.0 + 0.01 * l + 0.001 * (np.arange(len(x)).reshape(-1, 1) % 3)
        fit = reg.Hsq(chisq, x, self.w_ld, self.N, np.array([[30.0]]), n_blocks=10, old_weights=True)
        coef = np.array([[0.9], [1.05]])
        weights = fit._update_func((coef,), np.hstack([l, np.ones_like(l)]), self.w_ld, self.N, 30.0, 100.0)
        # h2 = 30 * 0.9 / 100 = 0.27, so the term is 1.05 + 0.27 * 100 / 30 * l = 1.05 + 0.9 * l.
        np.testing.assert_allclose(weights, 1.0 / (2.0 * (1.05 + 0.9 * l) ** 2) / self.w_ld, rtol=1e-12, atol=0)


class RGWeightHeritabilityTest(unittest.TestCase):
    """RG weights its genetic-covariance fit with each trait's heritability on the
    summed-LD-score scale, M_tot * sum_c tau_c * share_c, which is the SNP
    heritability itself when the model has one LD-score column."""

    @staticmethod
    def _traits(n_columns):
        rng = np.random.default_rng(20261207)
        n = 3000
        l1 = rng.gamma(4.0, 25.0, n) + 1.0
        l2 = rng.beta(2, 8, n) * l1 + 4.0
        x = np.column_stack([l1, l2])[:, :n_columns]
        w_ld = np.clip(0.3 * l1, 1.0, None).reshape(-1, 1)
        N1 = rng.integers(40000, 60000, n).reshape(-1, 1).astype(float)
        N2 = rng.integers(30000, 50000, n).reshape(-1, 1).astype(float)
        mean1 = 1.05 + N1[:, 0] * (0.20 * l1 / 5e6 + 0.20 * l2 / 1e6)
        mean2 = 1.0 + N2[:, 0] * (0.15 * l1 / 5e6 + 0.25 * l2 / 1e6)
        z1 = (rng.standard_normal(n) * np.sqrt(mean1)).reshape(-1, 1)
        z2 = (0.3 * z1[:, 0] + rng.standard_normal(n) * np.sqrt(mean2)).reshape(-1, 1)
        M = np.array([[5e6, 1e6]])[:, :n_columns]
        return z1, z2, x, w_ld, N1, N2, M

    def test_multi_column_rg_passes_projected_heritabilities_to_the_covariance_weights(self):
        z1, z2, x, w_ld, N1, N2, M = self._traits(2)
        fit = reg.RG(z1, z2, x, w_ld, N1, N2, M, n_blocks=20)
        for trait, n_values, hsq in ((1, N1, fit.hsq1), (2, N2, fit.hsq2)):
            with self.subTest(trait=trait):
                column_means = (n_values * x).mean(axis=0)
                shares = column_means / (n_values[:, 0] * x.sum(axis=1)).mean()
                expected = M.sum() * float(np.dot(np.ravel(hsq.coef), shares))
                used = fit.gencov.hsq1 if trait == 1 else fit.gencov.hsq2
                np.testing.assert_allclose(used, expected, rtol=1e-12, atol=0)
                self.assertGreater(abs(used - hsq.tot), 1e-3 * abs(hsq.tot))

    def test_one_column_rg_passes_the_snp_heritabilities_unchanged(self):
        z1, z2, x, w_ld, N1, N2, M = self._traits(1)
        fit = reg.RG(z1, z2, x, w_ld, N1, N2, M, n_blocks=20)
        self.assertEqual(fit.gencov.hsq1, fit.hsq1.tot)
        self.assertEqual(fit.gencov.hsq2, fit.hsq2.tot)


class RGKernelTest(unittest.TestCase):
    def test_rg_converts_one_by_one_arrays_to_python_scalars(self):
        hsq1 = SimpleNamespace(
            tot=np.array([0.25]),
            weight_hsq=0.25,
            intercept=np.array([1.0]),
            tot_delete_values=np.array([[0.20], [0.30]]),
        )
        hsq2 = SimpleNamespace(
            tot=np.array([1.0]),
            weight_hsq=1.0,
            intercept=np.array([1.0]),
            tot_delete_values=np.array([[0.80], [1.20]]),
        )
        gencov = SimpleNamespace(
            tot=np.array([0.125]),
            tot_delete_values=np.array([[0.10], [0.15]]),
            N1=None,
            N2=None,
        )
        ratio_jackknife = SimpleNamespace(
            jknife_est=np.array([[0.49]]),
            jknife_se=np.array([[0.07]]),
        )

        with mock.patch.object(reg, "Hsq", side_effect=[hsq1, hsq2]), mock.patch.object(
            reg,
            "Gencov",
            return_value=gencov,
        ), mock.patch.object(
            reg.jk,
            "RatioJackknife",
            return_value=ratio_jackknife,
        ):
            result = reg.RG(
                np.ones((2, 1)),
                np.ones((2, 1)),
                np.ones((2, 1)),
                np.ones((2, 1)),
                np.ones((2, 1)),
                np.ones((2, 1)),
                np.array([[10.0]]),
            )

        self.assertIsInstance(result.rg_jknife, float)
        self.assertIsInstance(result.rg_se, float)
        self.assertIsInstance(result.rg_ratio, float)
        self.assertEqual(result.rg_jknife, 0.49)
        self.assertEqual(result.rg_se, 0.07)
        self.assertEqual(result.rg_ratio, 0.25)


class LiabilityConversionTest(unittest.TestCase):
    def test_known_value(self):
        # c(P=0.5, K=0.01) = K^2(1-K)^2 / (P(1-P) phi(isf(K))^2), verified via scipy.
        c = reg.liability_conversion_factor(0.5, 0.01)
        self.assertAlmostEqual(c, 0.5519073, places=6)

    def test_both_nan_is_one(self):
        self.assertEqual(reg.liability_conversion_factor(float("nan"), float("nan")), 1.0)

    def test_vectorizes_over_K(self):
        K = np.array([0.02, 0.05, 0.10, 0.20])
        c = reg.liability_conversion_factor(0.5, K)
        self.assertEqual(c.shape, K.shape)
        # Liability h2 = c * h2_obs is monotone increasing in K over this range.
        self.assertTrue(np.all(np.diff(c) > 0))

    def test_rejects_out_of_range(self):
        with self.assertRaises(Exception):
            reg.liability_conversion_factor(0.5, 1.0)
        with self.assertRaises(Exception):
            reg.liability_conversion_factor(0.0, 0.01)

    def test_rejects_half_specified(self):
        # One of (P, K) NaN while the other is finite is underspecified.
        with self.assertRaises(Exception):
            reg.liability_conversion_factor(float("nan"), 0.01)
        with self.assertRaises(Exception):
            reg.liability_conversion_factor(0.5, float("nan"))

    def test_gencov_obs_to_liab_uses_sqrt_product(self):
        g = reg.gencov_obs_to_liab(0.1, 0.5, 0.5, 0.01, 0.02)
        expected = (
            0.1
            * math.sqrt(reg.liability_conversion_factor(0.5, 0.01))
            * math.sqrt(reg.liability_conversion_factor(0.5, 0.02))
        )
        self.assertAlmostEqual(g, expected, places=12)


if __name__ == "__main__":
    unittest.main()
