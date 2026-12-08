# Derived from legacy LDSC ldscore/regressions.py.
# GPLv3 (LICENSE). Modified 2024 for Python 3; 2026 for package layering,
# regression outputs, liability-scale calculations, and naming the failed rg
# component. The allele-matching tables from ldscore/sumstats.py that this
# module held moved to ldsc._core.snp_identity in 2026. 2026-11: removed
# the unused slow-jackknife option, fit attributes that nothing read,
# h2_obs_to_liab and unused weight and overlap-table parameters. 2026-12:
# the IRWLS weight updates read the fitted intercept and project every
# slope onto the summed LD score, which legacy read correctly only for a
# one-column design, and RG weights genetic covariance with heritabilities
# on that scale.
# See NOTICE for attribution and dated modifications.

'''
(c) 2014 Brendan Bulik-Sullivan and Hilary Finucane

Estimators of heritability and genetic correlation.

Shape convention is (n_snp, n_annot) for all classes.
Last column = intercept.

'''
from contextlib import contextmanager
import numpy as np
import pandas as pd
from scipy.stats import norm, chi2
from ..config import validate_prevalences
from ..errors import LDSCConfigError, LDSCInternalError, LDSCUsageError
from . import jackknife as jk
from .irwls import IRWLS
from scipy.stats import t as tdist
from collections import namedtuple

# A module-level record can cross the managed serial worker boundary.
_TwoStepJackknife = namedtuple("_TwoStepJackknife", [
    "est", "jknife_se", "jknife_est", "jknife_var", "jknife_cov", "delete_values",
])

def _scalar_float(x):
    """Return a Python float from a scalar or one-element array-like value."""
    values = np.ravel(x)
    if values.size != 1:
        raise LDSCInternalError(
            f"Regression estimator expected exactly one numeric value, got shape {np.shape(x)}. "
            "Most likely a jackknife summary returned a non-scalar value. "
            "Re-run with `--log-level DEBUG` and report the traceback."
        )
    return float(values[0])


def update_separators(s, ii):
    '''s are separators with ii masked. Returns unmasked separators.'''
    maplist = np.arange(len(ii))[np.squeeze(ii)]
    mask_to_unmask = lambda i: maplist[i]
    t = np.apply_along_axis(mask_to_unmask, 0, s[1:-1])
    t = np.hstack(((0), t, (len(ii))))
    return t


def p_z_norm(est, se):
    '''Convert estimate and SE to Z and P, retaining the legacy zero-SE fallback.'''
    try:
        with np.errstate(divide='raise', invalid='raise'):
            Z = est / se
    except (FloatingPointError, ZeroDivisionError):
        Z = float('inf')

    P = chi2.sf(Z ** 2, 1, loc=0, scale=1)  # 0 if Z=inf
    return P, Z


def append_intercept(x):
    '''
    Appends an intercept term to the design matrix for a linear regression.

    Parameters
    ----------
    x : np.matrix with shape (n_row, n_col)
        Design matrix. Columns are predictors; rows are observations.

    Returns
    -------
    x_new : np.matrix with shape (n_row, n_col+1)
        Design matrix with intercept term appended.

    '''
    n_row = x.shape[0]
    intercept = np.ones((n_row, 1))
    x_new = np.concatenate((x, intercept), axis=1)
    return x_new


def _slope_shares(x, x_tot, N):
    """Share of each LD-score column in the sample-size-weighted mean summed LD score.

    Returns ``share_c = mean(N * l_c) / mean(N * l_tot)`` with shape ``(n_annot,)``
    in float64, where ``l_tot`` is the row sum of the columns. The IRWLS weight
    update projects the fitted slopes onto ``l_tot`` with these shares, so the
    projected mean equals the fitted mean over the regression SNPs. The
    denominator is the sum of the numerators, which makes a one-column share
    exactly 1.0; columns are read one at a time so a float32 design is not
    copied to float64 as a whole.
    """
    n = np.ravel(N)
    totals = np.array([np.dot(n, x[:, c]) for c in range(x.shape[1])], dtype=np.float64)
    return totals / np.sum(totals)


def _design_fits_in_place(N, x):
    """Return whether the scaled design can be built directly in its intercept buffer.

    That holds for a float64 result over a multi-column design that is C- or
    F-contiguous (not both), whose layout scaling and appending would keep.
    """
    return (np.result_type(N, x) == np.float64 and x.ndim == 2 and x.shape[1] > 1
            and x.flags.f_contiguous != x.flags.c_contiguous)


def remove_intercept(x):
    '''Removes the last column.'''
    n_col = x.shape[1]
    return x[:, 0:n_col - 1]


def liability_conversion_factor(samp_prev, pop_prev):
    r"""Observed-to-liability heritability conversion factor :math:`c(P, K)`.

    Computes the multiplicative factor that rescales an observed-scale
    heritability (estimated in an ascertained case-control sample) to the
    liability scale in the population, following Lee et al. 2011 as used by
    legacy LDSC:

    .. math::
        c(P, K) = \frac{K^2 (1 - K)^2}{P (1 - P)\, \phi\!\big(\Phi^{-1}(1 - K)\big)^2}

    where :math:`P` is the sample (case) prevalence, :math:`K` the population
    prevalence, :math:`\phi` the standard normal pdf, and :math:`\Phi^{-1}` the
    inverse CDF (``scipy.stats.norm.isf``). The computation is vectorized:
    ``samp_prev`` and ``pop_prev`` broadcast, so a fixed ``P`` against an array of
    ``K`` yields the liability-scale SNP heritability curve used by sensitivity analyses.

    Parameters
    ----------
    samp_prev, pop_prev : float or array_like
        Sample and population prevalences, each a probability in the open
        interval ``(0, 1)`` for a binary trait, or NaN for a quantitative trait
        (which yields a factor of ``1.0``). Element-wise, both must be finite or
        both NaN.

    Returns
    -------
    float or numpy.ndarray
        The factor :math:`c`; ``1.0`` where both inputs are NaN. Scalar inputs
        return a Python float; array inputs return an array of the broadcast
        shape.

    Raises
    ------
    LDSCConfigError
        If any element of ``samp_prev`` or ``pop_prev`` is outside ``(0, 1)`` and
        not NaN, or if a single element has exactly one of ``P``/``K`` NaN
        (``ldsc.config.validate_prevalences``).
    """
    validate_prevalences(samp_prev, pop_prev)
    P_b, K_b = np.broadcast_arrays(np.asarray(samp_prev, dtype=np.float64), np.asarray(pop_prev, dtype=np.float64))
    finite = ~np.isnan(P_b)
    # Substitute in-range values for quantitative traits; the final np.where
    # replaces their unused factors with 1.
    K_safe = np.where(finite, K_b, 0.5)
    P_safe = np.where(finite, P_b, 0.5)
    thresh = norm.isf(K_safe)
    factor = K_safe ** 2 * (1 - K_safe) ** 2 / (P_safe * (1 - P_safe) * norm.pdf(thresh) ** 2)
    out = np.where(finite, factor, 1.0)
    if np.ndim(samp_prev) == 0 and np.ndim(pop_prev) == 0:
        return float(out)
    return out


def gencov_obs_to_liab(gencov_obs, P1, P2, K1, K2):
    '''
    Converts genetic covariance on the observed scale in an ascertained sample to genetic
    covariance on the liability scale in the population

    Parameters
    ----------
    gencov_obs : float
        Genetic covariance on the observed scale in an ascertained sample.
    P1, P2 : float in (0,1)
        Prevalences of phenotypes 1,2 in the sample.
    K1, K2 : float in (0,1)
        Prevalences of phenotypes 1,2 in the population.

    Returns
    -------
    gencov_liab : float
        Genetic covariance between liabilities in the population.

    Note: if a trait is a QT, set P = K = None.

    '''
    c1 = 1
    c2 = 1
    if P1 is not None and K1 is not None:
        c1 = np.sqrt(liability_conversion_factor(P1, K1))
    if P2 is not None and K2 is not None:
        c2 = np.sqrt(liability_conversion_factor(P2, K2))

    return gencov_obs * c1 * c2


class LD_Score_Regression(object):
    """Base class for LD score regression estimators.

    This class owns the weighted least-squares fit, jackknife variance
    estimation, coefficient-to-annotation transforms, and intercept handling that
    are shared by heritability and covariance estimators.
    """

    def __init__(self, y, x, w, N, M, n_blocks, intercept=None, step1_ii=None, old_weights=False):
        """Fit the shared LDSC regression core and derive jackknife summaries."""
        for i in [y, x, w, M, N]:
            try:
                if len(i.shape) != 2:
                    raise LDSCInternalError(
                        f"Regression estimator expected 2D arrays, got shape {i.shape}. "
                        "Most likely regression preprocessing passed an unreshaped vector. "
                        "Re-run with `--log-level DEBUG` and report the traceback."
                    )
            except AttributeError:
                raise LDSCInternalError(
                    f"Regression estimator expected numpy-like arrays, got {type(i).__name__}. "
                    "Most likely regression preprocessing passed a malformed object. "
                    "Re-run with `--log-level DEBUG` and report the traceback."
                )

        n_snp, self.n_annot = x.shape
        if any(i.shape != (n_snp, 1) for i in [y, w, N]):
            raise LDSCInternalError(
                f"Regression estimator expected N, weights, and response to have shape ({n_snp}, 1). "
                f"Got y={y.shape}, w={w.shape}, N={N.shape}. Most likely regression preprocessing "
                "misaligned model inputs. Re-run with `--log-level DEBUG` and report the traceback."
            )
        if M.shape != (1, self.n_annot):
            raise LDSCInternalError(
                f"Regression estimator expected M shape (1, {self.n_annot}), got {M.shape}. "
                "Most likely reference-SNP count metadata is misaligned with retained LD-score columns. "
                "Re-run with `--log-level DEBUG` and report the traceback."
            )

        M_tot = float(np.sum(M))
        x_tot = np.sum(x, axis=1).reshape((n_snp, 1))
        self._slope_shares = _slope_shares(x, x_tot, N)
        self.constrain_intercept = intercept is not None
        self.intercept = intercept
        self.n_blocks = n_blocks
        tot_agg = self.aggregate(y, x_tot, N, M_tot, intercept)
        initial_w = self._update_weights(
            x_tot, w, N, M_tot, tot_agg, intercept)
        Nbar = np.mean(N)  # keep condition number low
        if not self.constrain_intercept and _design_fits_in_place(N, x):
            # Scale into the design that appending the intercept would give, in
            # the same memory layout, without a separate scaled copy.
            design = np.empty((n_snp, self.n_annot + 1), order="F" if x.flags.f_contiguous else "C")
            scaled = design[:, :self.n_annot]
            np.multiply(N, x, out=scaled)
            np.divide(scaled, Nbar, out=scaled)
            design[:, self.n_annot] = 1.0
            x, x_tot = design, append_intercept(x_tot)
            yp = y
        else:
            # Multiplication owns this buffer; division must still promote integers.
            x = np.multiply(N, x)
            if np.issubdtype(x.dtype, np.inexact):
                np.divide(x, Nbar, out=x)
            else:
                x = x / Nbar
            if self.constrain_intercept:
                yp = y - intercept
                self.intercept_se = 'NA'
            else:
                x, x_tot = append_intercept(x), append_intercept(x_tot)
                yp = y
        del y
        self.twostep_filtered = None
        if step1_ii is not None and self.constrain_intercept:
            raise LDSCConfigError(
                "Regression cannot combine two-step estimation with a fixed intercept. "
                "Most likely `two_step_cutoff` was supplied together with an intercept override. "
                "Remove the two-step cutoff or allow the intercept to be estimated."
            )
        elif step1_ii is not None and self.n_annot > 1:
            raise LDSCUsageError(
                "Regression cannot use two-step estimation for partitioned-heritability models. "
                "Most likely `two_step_cutoff` was combined with query annotations. "
                "Remove the two-step cutoff for `partitioned-h2` runs."
            )
        elif step1_ii is not None:
            n1 = np.sum(step1_ii)
            self.twostep_filtered = n_snp - n1
            x1 = x[np.squeeze(step1_ii), :]
            yp1, w1, N1, initial_w1 = map(
                lambda a: a[step1_ii].reshape((n1, 1)), (yp, w, N, initial_w))
            update_func1 = lambda a: self._update_func(
                a, x1, w1, N1, M_tot, Nbar, ii=step1_ii)
            step1_jknife = IRWLS(
                x1, yp1, update_func1, n_blocks, w=initial_w1)
            step1_int, _ = self._intercept(step1_jknife)
            yp = yp - step1_int
            x = remove_intercept(x)
            x_tot = remove_intercept(x_tot)
            update_func2 = lambda a: self._update_func(
                a, x_tot, w, N, M_tot, Nbar, step1_int)
            s = update_separators(step1_jknife.separators, step1_ii)
            step2_jknife = IRWLS(
                x, yp, update_func2, n_blocks, w=initial_w, separators=s)
            c = np.sum(np.multiply(initial_w, x)) / \
                np.sum(np.multiply(initial_w, np.square(x)))
            jknife = self._combine_twostep_jknives(
                step1_jknife, step2_jknife, M_tot, c, Nbar)
        elif old_weights:
            initial_w = np.sqrt(initial_w)
            # Reuse only when float64 weights will not be narrowed into float32.
            x = IRWLS._weight(x, initial_w, out=x if np.result_type(x, initial_w) == x.dtype else None)
            y = IRWLS._weight(yp, initial_w)
            jknife = jk.LstsqJackknifeFast(x, y, n_blocks)
        else:
            update_func = lambda a: self._update_func(
                a, x_tot, w, N, M_tot, Nbar, intercept)
            jknife = IRWLS(
                x, yp, update_func, n_blocks, w=initial_w)

        self.coef, self.coef_cov, self.coef_se = self._coef(jknife, Nbar)
        self.cat, self.cat_cov, self.cat_se =\
            self._cat(jknife, M, Nbar, self.coef, self.coef_cov)

        self.tot, self.tot_cov, self.tot_se = self._tot(self.cat, self.cat_cov)
        self.prop, self.prop_cov, self.prop_se =\
            self._prop(jknife, M, Nbar, self.cat, self.tot)

        if not self.constrain_intercept:
            self.intercept, self.intercept_se = self._intercept(jknife)

        self.jknife = jknife
        self.tot_delete_values = self._delete_vals_tot(jknife, Nbar, M)
        self.part_delete_values = self._delete_vals_part(jknife, Nbar, M)

    @classmethod
    def aggregate(cls, y, x, N, M, intercept=None):
        """Compute the scalar aggregate slope implied by one-response LDSC inputs."""
        if intercept is None:
            intercept = cls.__null_intercept__

        num = M * (np.mean(y) - intercept)
        denom = np.mean(np.multiply(x, N))
        return num / denom

    def _update_func(self, x, ref_ld_tot, w_ld, N, M, Nbar, intercept=None, ii=None):
        """Return the next IRWLS weights for the concrete regression subclass."""
        raise NotImplementedError

    def _delete_vals_tot(self, jknife, Nbar, M):
        '''Get delete values for total SNP heritability or genetic covariance.'''
        n_annot = self.n_annot
        tot_delete_vals = jknife.delete_values[
            :, 0:n_annot]  # shape (n_blocks, n_annot)
        # shape (n_blocks, 1)
        tot_delete_vals = np.dot(tot_delete_vals, M.T) / Nbar
        return tot_delete_vals

    def _delete_vals_part(self, jknife, Nbar, M):
        '''Get delete values for partitioned heritability or genetic covariance.'''
        n_annot = self.n_annot
        return jknife.delete_values[:, 0:n_annot] / Nbar

    def _coef(self, jknife, Nbar):
        '''Get coefficient estimates + cov from the jackknife.'''
        n_annot = self.n_annot
        coef = jknife.est[0, 0:n_annot] / Nbar
        coef_cov = jknife.jknife_cov[0:n_annot, 0:n_annot] / Nbar ** 2
        coef_se = np.sqrt(np.diag(coef_cov))
        return coef, coef_cov, coef_se

    def _cat(self, jknife, M, Nbar, coef, coef_cov):
        '''Convert coefficients to per-annotation SNP heritability or genetic covariance.'''
        cat = np.multiply(M, coef)
        cat_cov = np.multiply(np.dot(M.T, M), coef_cov)
        cat_se = np.sqrt(np.diag(cat_cov))
        return cat, cat_cov, cat_se

    def _tot(self, cat, cat_cov):
        '''Convert per-annotation SNP heritability or genetic covariance to its total.'''
        tot = np.sum(cat)
        tot_cov = np.sum(cat_cov)
        tot_se = np.sqrt(tot_cov)
        return tot, tot_cov, tot_se

    def _prop(self, jknife, M, Nbar, cat, tot):
        '''Convert total and per-annotation values to per-annotation proportions of SNP heritability or genetic covariance.'''
        n_annot = self.n_annot
        n_blocks = jknife.delete_values.shape[0]
        numer_delete_vals = np.multiply(
            M, jknife.delete_values[:, 0:n_annot]) / Nbar  # (n_blocks, n_annot)
        denom_delete_vals = np.sum(
            numer_delete_vals, axis=1).reshape((n_blocks, 1))
        denom_delete_vals = np.dot(denom_delete_vals, np.ones((1, n_annot)))
        prop = jk.RatioJackknife(
            cat / tot, numer_delete_vals, denom_delete_vals)
        return prop.est, prop.jknife_cov, prop.jknife_se

    def _intercept(self, jknife):
        '''Extract intercept and intercept SE from block jackknife.'''
        n_annot = self.n_annot
        intercept = jknife.est[0, n_annot]
        intercept_se = jknife.jknife_se[0, n_annot]
        return intercept, intercept_se

    def _combine_twostep_jknives(self, step1_jknife, step2_jknife, M_tot, c, Nbar=1):
        '''Combine free intercept and constrained intercept jackknives for --two-step.'''
        n_blocks, n_annot = step1_jknife.delete_values.shape
        n_annot -= 1
        if n_annot > 2:
            raise LDSCUsageError(
                "Regression cannot combine two-step jackknife summaries for partitioned-heritability models. "
                "Most likely `two_step_cutoff` was combined with more than one retained annotation. "
                "Remove the two-step cutoff for partitioned models."
            )

        step1_int, _ = self._intercept(step1_jknife)
        est = np.hstack(
            (step2_jknife.est, np.array(step1_int).reshape((1, 1))))
        delete_values = np.zeros((n_blocks, n_annot + 1))
        delete_values[:, n_annot] = step1_jknife.delete_values[:, n_annot]
        delete_values[:, 0:n_annot] = step2_jknife.delete_values -\
            c * (step1_jknife.delete_values[:, n_annot] -
                 step1_int).reshape((n_blocks, n_annot))  # check this
        pseudovalues = jk.Jackknife.delete_values_to_pseudovalues(
            delete_values, est)
        jknife_est, jknife_var, jknife_se, jknife_cov = jk.Jackknife.jknife(
            pseudovalues)
        return _TwoStepJackknife(est, jknife_se, jknife_est, jknife_var, jknife_cov, delete_values)


class Hsq(LD_Score_Regression):
    """Single-trait heritability estimator."""

    __null_intercept__ = 1

    def __init__(self, y, x, w, N, M, n_blocks=200, intercept=None, twostep=None, old_weights=False):
        """Fit the single-trait LDSC heritability estimator."""
        step1_ii = None
        if twostep is not None:
            # Inclusive cutoff: paper removes "all SNPs with chi^2 > 30", so chi^2
            # exactly at the cutoff is retained for step-1 intercept estimation.
            step1_ii = y <= twostep

        LD_Score_Regression.__init__(self, y, x, w, N, M, n_blocks, intercept=intercept,
                                     step1_ii=step1_ii, old_weights=old_weights)
        # Heritability on the summed-LD-score scale, M_tot * sum_c coef_c * share_c:
        # what the weights of a genetic-covariance fit use for this trait. It is
        # the SNP heritability for one LD-score column and differs from it when
        # the columns' LD-score shares differ from their count shares.
        self.weight_hsq = float(np.sum(M)) * float(np.dot(self._slope_shares, np.ravel(self.coef)))
        self.mean_chisq, self.lambda_gc = self._summarize_chisq(y)
        if not self.constrain_intercept:
            self.ratio, self.ratio_se = self._ratio(
                self.intercept, self.intercept_se, self.mean_chisq)

    def _update_func(self, x, ref_ld_tot, w_ld, N, M, Nbar, intercept=None, ii=None):
        '''
        Next IRWLS weights from the current weighted least-squares fit.

        Parameters
        ----------
        x : tuple
            Output of ``np.linalg.lstsq``; ``x[0]`` holds the coefficients on the
            ``N / Nbar``-scaled design, one per LD-score column followed by the
            intercept when the intercept is estimated.
        ref_ld_tot : np.ndarray with shape (n_snp, 1) or (n_snp, 2)
            Summed LD score, followed by the intercept column when the
            intercept is estimated.
        w_ld, N : np.ndarray with shape (n_snp, 1)
            Regression-weight LD scores and per-SNP sample sizes.
        M : float
            Total of the reference SNP counts over the LD-score columns.
        Nbar : float
            Mean sample size used to scale the design.
        intercept : float or None
            Fixed intercept, or None to read the fitted intercept (the last
            coefficient).

        Returns
        -------
        np.ndarray with shape (n_snp, 1)
            Weights from ``Hsq.weights``.

        Notes
        -----
        The expected chi^2 is ``intercept + sum_c b_c * x_c``. The weights
        approximate it with one covariate, the summed LD score:
        ``intercept + kappa * x_tot`` with ``kappa = sum_c b_c * share_c``
        (``_slope_shares``), whose mean over the regression SNPs equals the
        fitted mean. ``hsq = M * kappa / Nbar`` is the heritability on that
        scale; for one column it is the fitted SNP heritability, so the update
        is the single-annotation LDSC rule. Weights affect efficiency, not the
        expectation of the estimates, when the mean model holds.
        '''
        coef = np.ravel(x[0])
        hsq = M * float(np.dot(self._slope_shares, coef[:self.n_annot])) / Nbar
        if intercept is None:
            intercept = coef[-1]
        else:
            if ref_ld_tot.shape[1] > 1:
                raise LDSCInternalError(
                    f"Regression heritability weights received constrained-intercept design shape {ref_ld_tot.shape}. "
                    "Most likely the estimator kept an intercept column after fixing the intercept. "
                    "Re-run with `--log-level DEBUG` and report the traceback."
                )

        ld = ref_ld_tot[:, 0].reshape(w_ld.shape)  # remove intercept
        w = self.weights(ld, w_ld, N, M, hsq, intercept)
        return w

    def _summarize_chisq(self, chisq):
        '''Compute mean chi^2 and lambda_GC.'''
        mean_chisq = np.mean(chisq)
        # median and matrix don't play nice
        lambda_gc = np.median(np.asarray(chisq)) / 0.4549
        return mean_chisq, lambda_gc

    def _ratio(self, intercept, intercept_se, mean_chisq):
        '''Compute ratio (intercept - 1) / (mean chi^2 -1 ).'''
        if mean_chisq > 1:
            ratio_se = intercept_se / (mean_chisq - 1)
            ratio = (intercept - 1) / (mean_chisq - 1)
        else:
            ratio = 'NA'
            ratio_se = 'NA'

        return ratio, ratio_se

    def _overlap_output(self, category_names, overlap_matrix, M_annot, M_tot):
        '''LD score regression summary for overlapping annotations.'''
        overlap_matrix_prop = np.zeros([self.n_annot,self.n_annot])
        for i in range(self.n_annot):
            overlap_matrix_prop[i, :] = overlap_matrix[i, :] / M_annot

        prop_hsq_overlap = np.dot(
            overlap_matrix_prop, self.prop.T).reshape((1, self.n_annot))
        prop_hsq_overlap_var = np.diag(
            np.dot(np.dot(overlap_matrix_prop, self.prop_cov), overlap_matrix_prop.T))
        prop_hsq_overlap_se = np.sqrt(
            np.maximum(0, prop_hsq_overlap_var)).reshape((1, self.n_annot))
        one_d_convert = lambda x: np.array(x).reshape(np.prod(x.shape))
        prop_M_overlap = M_annot / M_tot
        enrichment = prop_hsq_overlap / prop_M_overlap
        enrichment_se = prop_hsq_overlap_se / prop_M_overlap
        overlap_matrix_diff = np.zeros([self.n_annot,self.n_annot])
        for i in range(self.n_annot):
            if not M_tot == M_annot[0,i]:
                overlap_matrix_diff[i, :] = overlap_matrix[i,:]/M_annot[0,i] - \
                    (M_annot - overlap_matrix[i,:]) / (M_tot-M_annot[0,i])

        diff_est = np.dot(overlap_matrix_diff,self.coef)
        diff_cov = np.dot(np.dot(overlap_matrix_diff,self.coef_cov),overlap_matrix_diff.T)
        diff_se = np.sqrt(np.diag(diff_cov))
        diff_p = ['NA' if diff_se[i]==0 else 2*tdist.sf(abs(diff_est[i]/diff_se[i]),self.n_blocks) \
            for i in range(self.n_annot)]

        df = pd.DataFrame({
            'Category': category_names,
            'Prop._SNPs': one_d_convert(prop_M_overlap),
            'Prop._h2': one_d_convert(prop_hsq_overlap),
            'Prop._h2_std_error': one_d_convert(prop_hsq_overlap_se),
            'Enrichment': one_d_convert(enrichment),
            'Enrichment_std_error': one_d_convert(enrichment_se),
            'Enrichment_p':diff_p,
            'Coefficient': one_d_convert(self.coef),
            'Coefficient_std_error': self.coef_se,
            'Coefficient_z-score': one_d_convert(self.coef) / one_d_convert(self.coef_se)
        })
        return df


    def _update_weights(self, ld, w_ld, N, M, hsq, intercept):
        """Adapt the shared weight-update signature to the heritability model."""
        if intercept is None:
            intercept = self.__null_intercept__

        return self.weights(ld, w_ld, N, M, hsq, intercept)

    @classmethod
    def weights(cls, ld, w_ld, N, M, hsq, intercept=None):
        '''
        Regression weights.

        Parameters
        ----------
        ld : np.matrix with shape (n_snp, 1)
            LD scores summed over the LD-score columns.
        w_ld : np.matrix with shape (n_snp, 1)
            LD scores (non-partitioned) computed with sum r^2 taken over only those SNPs included
            in the regression.
        N :  np.matrix of ints > 0 with shape (n_snp, 1)
            Number of individuals sampled for each SNP.
        M : float > 0
            Total of the reference SNP counts over the LD-score columns (need not equal the
            number of SNPs included in the regression).
        hsq : float
            Heritability on the summed-LD-score scale, so that ``hsq * N / M`` is the slope on
            ``ld``; clipped to [0, 1]. For one LD-score column it is the SNP heritability.
        intercept : float or None
            Intercept of the expected chi^2; None means 1.

        Returns
        -------
        w : np.matrix with shape (n_snp, 1)
            Regression weights. Approx equal to reciprocal of conditional variance function.

        '''
        M = float(M)
        if intercept is None:
            intercept = 1

        hsq = max(hsq, 0.0)
        hsq = min(hsq, 1.0)
        ld = np.fmax(ld, 1.0)
        w_ld = np.fmax(w_ld, 1.0)
        c = hsq * N / M
        het_w = 1.0 / (2 * np.square(intercept + np.multiply(c, ld)))
        oc_w = 1.0 / w_ld
        w = np.multiply(het_w, oc_w)
        return w


class Gencov(LD_Score_Regression):
    """Cross-trait genetic covariance estimator."""
    __null_intercept__ = 0

    def __init__(self, z1, z2, x, w, N1, N2, M, hsq1, hsq2, intercept_hsq1, intercept_hsq2,
                 n_blocks=200, intercept_gencov=None, twostep=None):
        """Fit the cross-trait genetic covariance estimator.

        ``hsq1`` and ``hsq2`` enter only the regression weights: each trait's
        heritability on the summed-LD-score scale (``Hsq.weight_hsq``), and
        ``intercept_hsq1`` and ``intercept_hsq2`` its fitted or fixed intercept.
        """
        self.intercept_hsq1 = intercept_hsq1
        self.intercept_hsq2 = intercept_hsq2
        self.hsq1 = hsq1
        self.hsq2 = hsq2
        self.N1 = N1
        self.N2 = N2
        y = z1 * z2
        step1_ii = None
        if twostep is not None:
            # Inclusive cutoff: paper removes "all SNPs with chi^2 > 30", so chi^2
            # exactly at the cutoff is retained for step-1 intercept estimation.
            step1_ii = np.logical_and(z1**2 <= twostep, z2**2 <= twostep)

        LD_Score_Regression.__init__(self, y, x, w, np.sqrt(N1 * N2), M, n_blocks,
                                     intercept=intercept_gencov, step1_ii=step1_ii)

    def _update_func(self, x, ref_ld_tot, w_ld, N, M, Nbar, intercept=None, ii=None):
        '''
        Next IRWLS weights from the current weighted least-squares fit.

        Arguments are as in ``Hsq._update_func``, with ``N`` the per-SNP
        ``sqrt(N1 * N2)``; ``ii`` selects the two-step first-stage rows of the
        stored per-trait sample sizes. The genetic covariance on the
        summed-LD-score scale, ``M * sum_c b_c * share_c / Nbar``, and the fitted
        intercept (the last coefficient) replace the genetic covariance and
        sample-overlap terms of ``Gencov.weights``; for one LD-score column this
        is the fitted genetic covariance and intercept.
        '''
        coef = np.ravel(x[0])
        rho_g = M * float(np.dot(self._slope_shares, coef[:self.n_annot])) / Nbar
        if intercept is None:  # if the regression includes an intercept
            intercept = coef[-1]

        # remove intercept if we have one
        ld = ref_ld_tot[:, 0].reshape(w_ld.shape)
        if ii is not None:
            N1 = self.N1[ii].reshape((w_ld.shape))
            N2 = self.N2[ii].reshape((w_ld.shape))
        else:
            N1 = self.N1
            N2 = self.N2

        return self.weights(ld, w_ld, N1, N2, np.sum(M), self.hsq1, self.hsq2, rho_g,
                         intercept, self.intercept_hsq1, self.intercept_hsq2)

    def _update_weights(self, ld, w_ld, sqrt_n1n2, M, rho_g, intercept):
        '''Weight function with the same signature for Hsq and Gencov.'''
        w = self.weights(ld, w_ld, self.N1, self.N2, M, self.hsq1, self.hsq2, rho_g,
                         intercept, self.intercept_hsq1, self.intercept_hsq2)
        return w

    @classmethod
    def weights(cls, ld, w_ld, N1, N2, M, h1, h2, rho_g, intercept_gencov=None,
                intercept_hsq1=None, intercept_hsq2=None):
        '''
        Regression weights.

        Parameters
        ----------
        ld : np.matrix with shape (n_snp, 1)
            LD scores summed over the LD-score columns.
        w_ld : np.matrix with shape (n_snp, 1)
            LD scores (non-partitioned) computed with sum r^2 taken over only those SNPs included
            in the regression.
        M : float > 0
            Total of the reference SNP counts over the LD-score columns (need not equal the
            number of SNPs included in the regression).
        N1, N2 :  np.matrix of ints > 0 with shape (n_snp, 1)
            Number of individuals sampled for each SNP for each study.
        h1, h2 : float
            Each trait's heritability on the summed-LD-score scale (``Hsq.weight_hsq``); clipped
            to [0, 1]. For one LD-score column these are the SNP heritabilities.
        rho_g : float
            Genetic covariance on the summed-LD-score scale; clipped to [-1, 1].
        intercept_gencov : float or None
            Genetic covariance intercept, on the z1*z2 scale (so should be Ns*rho/sqrt(N1*N2));
            None means 0.
        intercept_hsq1, intercept_hsq2 : float or None
            Heritability intercepts of the two traits; None means 1.

        Returns
        -------
        w : np.matrix with shape (n_snp, 1)
            Regression weights. Approx equal to reciprocal of conditional variance function.

        '''
        M = float(M)
        if intercept_gencov is None:
            intercept_gencov = 0
        if intercept_hsq1 is None:
            intercept_hsq1 = 1
        if intercept_hsq2 is None:
            intercept_hsq2 = 1

        h1, h2 = max(h1, 0.0), max(h2, 0.0)
        h1, h2 = min(h1, 1.0), min(h2, 1.0)
        rho_g = min(rho_g, 1.0)
        rho_g = max(rho_g, -1.0)
        ld = np.fmax(ld, 1.0)
        w_ld = np.fmax(w_ld, 1.0)
        a = np.multiply(N1, h1 * ld) / M + intercept_hsq1
        b = np.multiply(N2, h2 * ld) / M + intercept_hsq2
        sqrt_n1n2 = np.sqrt(np.multiply(N1, N2))
        c = np.multiply(sqrt_n1n2, rho_g * ld) / M + intercept_gencov
        try:
            with np.errstate(divide='raise', invalid='raise'):
                het_w = 1.0 / (np.multiply(a, b) + np.square(c))
        except FloatingPointError:  # bizarre error; should never happen
            raise LDSCInternalError(
                "Regression genetic-correlation weights became numerically invalid while computing heteroskedastic weights. "
                "Most likely an intercept or heritability estimate made the variance denominator non-positive. "
                "Re-run with `--log-level DEBUG` and report the traceback."
            )

        oc_w = 1.0 / w_ld
        w = np.multiply(het_w, oc_w)
        return w


@contextmanager
def _failing_component(name):
    """Name the rg fit, ``trait_1_h2``, ``trait_2_h2`` or ``genetic_covariance``, in its jackknife failures."""
    try:
        yield
    except jk.JackknifeIdentifiabilityError as error:
        for failure in error.failures:
            failure["component"] = name
        raise


class RG(object):
    """Combine two heritability fits and one covariance fit into ``r_g``."""

    def __init__(self, z1, z2, x, w, N1, N2, M, intercept_hsq1=None, intercept_hsq2=None,
                 intercept_gencov=None, n_blocks=200, twostep=None):
        """Fit heritability and covariance models, then derive genetic correlation."""
        self.intercept_gencov = intercept_gencov
        self._negative_hsq = None
        n_snp, n_annot = x.shape
        with _failing_component("trait_1_h2"):
            hsq1 = Hsq(np.square(z1), x, w, N1, M, n_blocks=n_blocks, intercept=intercept_hsq1,
                       twostep=twostep)
        with _failing_component("trait_2_h2"):
            hsq2 = Hsq(np.square(z2), x, w, N2, M, n_blocks=n_blocks, intercept=intercept_hsq2,
                       twostep=twostep)
        with _failing_component("genetic_covariance"):
            gencov = Gencov(z1, z2, x, w, N1, N2, M, hsq1.weight_hsq, hsq2.weight_hsq, hsq1.intercept,
                            hsq2.intercept, n_blocks, intercept_gencov=intercept_gencov,
                            twostep=twostep)
        gencov.N1 = None  # save memory
        gencov.N2 = None
        self.hsq1, self.hsq2, self.gencov = hsq1, hsq2, gencov
        if (hsq1.tot <= 0 or hsq2.tot <= 0):
            self._negative_hsq = True
            self.rg_ratio = self.rg = self.rg_se = 'NA'
            self.p = self.z = 'NA'
        else:
            rg_ratio = np.array(
                gencov.tot / np.sqrt(hsq1.tot * hsq2.tot)).reshape((1, 1))
            denom_delete_values = np.sqrt(
                np.multiply(hsq1.tot_delete_values, hsq2.tot_delete_values))
            rg = jk.RatioJackknife(
                rg_ratio, gencov.tot_delete_values, denom_delete_values)
            self.rg_jknife = _scalar_float(rg.jknife_est)
            self.rg_se = _scalar_float(rg.jknife_se)
            self.rg_ratio = _scalar_float(rg_ratio)
            self.p, self.z = p_z_norm(self.rg_ratio, self.rg_se)
