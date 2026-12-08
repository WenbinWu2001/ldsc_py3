# Regression Configuration Reference (Advanced)

Last updated on: 2026-12-07

This document describes the tunable configuration of the regression module (`ldsc h2`, `ldsc rg`, `ldsc partitioned-h2`).
**You do not need any of this for a standard run.**
The defaults reproduce legacy LDSC behavior, and the common workflow is simply to point each command at munged summary statistics and an LD-score directory.
The parameters below are opt-in controls for advanced users who need to constrain the intercept, exclude outliers, tune the jackknife, or change the per-SNP normalization.

For the plain argument list (paths, output flags) see
[command-line reference](cli.md). This document focuses on
the *statistical* configuration and what each knob does to the estimator.

Source of truth in code: `RegressionConfig` in `src/ldsc/config.py`,
`_configs_from_args` in `src/ldsc/_regression/commands.py`, the fits
`_fit_h2_dataset` and `_fit_rg_dataset` (behind `RegressionRunner.estimate_h2`
and `RegressionRunner.estimate_rg`) in `src/ldsc/_regression/fitting.py`,
`estimate_partitioned_h2_batch` in `src/ldsc/_regression/partitioned.py`, and
the kernel in `src/ldsc/_regression/estimators.py`.

Importing regression or munging workflows preserves the caller's NumPy floating-point error policy. The kernel uses local error contexts for its existing zero-SE fallback, invalid genetic-covariance weight handling, and ratio-jackknife zero-denominator errors; these contexts restore the caller's settings on both success and failure.

Batch failure policy is separate from `RegressionConfig`: `partitioned-h2 --continue-on-query-error` or `RegressionRunner.estimate_partitioned_h2_batch(..., continue_on_query_error=True)` explicitly skips failed query regressions while publishing successful fits. The default is strict. Every attempted query has a diagnostic status, and singular delete-block solves retain block/rank/support context in the log. Filtering, weights, separators, and numerical solves are unchanged. See [query failure handling](results/partitioned-h2.md#query-failures-and-continuation).

---

## 1. Math backbone

LDSC fits a **weighted linear regression** of a per-SNP association statistic on
LD scores, then turns the slope and intercept into heritability / genetic
correlation, and uses a **block jackknife** for standard errors.

### 1.1 Single-trait heritability (`h2`)

Under a polygenic model (Bulik-Sullivan et al., *Nat Genet* 2015):

```
E[χ²_j]  =  N · (h² / M) · ℓ_j  +  intercept
```

| Symbol | Meaning | Source |
|---|---|---|
| `χ²_j` | association chi-square of SNP *j* (`= Z_j²`) | summary-statistics `Z` |
| `ℓ_j` | LD score of SNP *j* (`Σ_k r²_jk`) | LD-score directory |
| `N` | per-SNP sample size | summary-statistics `N` |
| `M` | number of SNPs used for normalization (the heritability denominator) | LD-score count metadata; see `--count-kind` |
| `h²` | SNP heritability — recovered from the **slope** | estimated |
| `intercept` | `1 + N·a`, where `a` captures confounding (population stratification, cryptic relatedness). Equals 1 under no confounding | estimated, or fixed |

The regression is **weighted** to correct two forms of heteroscedasticity: (1) the variance of `χ²` grows with its mean, and (2) SNPs in LD are not independent.
The weights use a separate LD score over the regression SNPs (`regression_ld_scores`, the historical `w_ld`).
These weights are computed internally and are **not** user-tunable.

**Two-step estimator.** When the polygenic signal is strong, the slope and
intercept become correlated and the intercept is biased upward. The two-step
estimator first estimates the intercept using only low-`χ²` SNPs
(`χ² ≤ twostep`, default `30`), fixes it, then estimates the slope from all
retained SNPs. This is the default for single-annotation `h2`.

**Outlier cap (`chisq_max`).** A handful of very large `χ²` SNPs (major-effect
loci, the MHC) violate the infinitesimal/weighting assumptions and can leverage
the fit. Excluding `χ² > cap` mitigates this. See each command below for the
default policy.

### 1.2 Genetic correlation (`rg`)

For a pair of traits (Bulik-Sullivan et al., *Nat Genet* 2015):

```
E[Z_1j · Z_2j]  =  (√(N₁N₂) · ρ_g / M) · ℓ_j  +  intercept_gencov
```

| Symbol | Meaning |
|---|---|
| `Z_1j, Z_2j` | Z-scores of the two traits at SNP *j* |
| `ρ_g` | genetic covariance — recovered from the **slope** |
| `intercept_gencov` | sample-overlap term `≈ N_s·ρ / √(N₁N₂)`; equals 0 when the two GWAS share no samples |

The reported correlation is `rg = ρ_g / √(h²₁ · h²₂)`, so an `rg` run also fits a
single-trait `h2` regression per trait (each following Section 1.1). Only
baseline LD scores are used for `rg`.

**Weights with several baseline LD-score columns.**
`rg` keeps every baseline LD-score column, and each of its heritability and genetic-covariance fits reweights twice from its own estimates, as single-annotation `h2` does.
The weights approximate each SNP's expected statistic with one covariate, the summed LD score $\ell_{\text{tot}}(j) = \sum_C \ell(j, C)$: the fitted intercept plus the slope $\kappa = \sum_C b_C s_C$, where $b_C$ is the fitted slope of column $C$ and $s_C = \overline{N \ell(\cdot, C)} / \overline{N \ell_{\text{tot}}}$ is that column's share of the sample-size-weighted mean summed LD score over the regression SNPs.
This approximation keeps the mean of the fitted statistic over the regression SNPs, and it is the form of the fixed weights of stratified LD score regression (S-LDSC; Finucane et al. 2015), with the fitted intercept in place of 1 and the fitted slopes in place of the mean-$\chi^2$ moment estimate.
The genetic-covariance weights use each trait's SNP heritability on the same scale, $M_{\text{tot}} \sum_C \tau_C s_C$, which equals the SNP heritability when every share $s_C$ equals the count share $M_C / M_{\text{tot}}$; like the single-annotation value, it is clipped to $[0, 1]$.
With one LD-score column every share is 1, and the weights are the single-annotation LDSC weights unchanged.
Legacy LDSC read the first coefficient as the total slope and the second as the intercept in every model, so with several columns it used an annotation's coefficient as the intercept of the weights: its estimates stay consistent, but their variance is larger, and a trait's SNP heritability inside `rg` can disagree with `h2` on the same SNPs (legacy issues #207 and #323).
Weights change the efficiency of the estimates, not their expectation, when the regression model holds; when it does not, different weights can move the estimates, so the heritability fits inside a multi-column `rg` can still differ from multi-annotation `h2`, which uses fixed weights (Section 1.3).

*Validation (2026-12-07, commit `30d53224`).*
The simulations used 60,000 independent SNPs, two LD-score columns, and two traits with fully overlapping samples, heritability intercepts of 1.2 and a genetic-covariance intercept of 0.96, with 150 replicates per setting and overcounting weights of 1, which are correct for independent SNPs.
When each column's LD-score share equalled its count share, the standard deviation of the genetic-correlation estimate was 0.021 with these weights, 0.021 with exact per-SNP reweighting, 0.022 with fixed initial weights and 0.049 with the legacy update.
With an LD-dense, strongly enriched second column, the same four values were 0.030, 0.030, 0.030 and 0.040.
Every mean estimate was within 0.005 of the true value, and the mean block-jackknife standard errors were within about 10% of the replicate standard deviations.
These simulations omit LD between regression SNPs and use only two columns; their scripts are not part of the repository.

### 1.3 Partitioned heritability (`partitioned-h2`)

For a set of (possibly overlapping) annotations *C*
(Finucane et al., *Nat Genet* 2015):

```
E[χ²_j]  =  N · Σ_C τ_C · ℓ(j, C)  +  intercept
```

| Symbol | Meaning |
|---|---|
| `ℓ(j, C)` | LD score of SNP *j* to annotation *C* (`Σ_{k∈C} r²_jk`) |
| `τ_C` | per-SNP heritability contribution of annotation *C* — the **coefficient** |
| `enrichment` | `(proportion of h² in C) / (proportion of SNPs in C)`, overlap-aware |

Multi-annotation `h2` and `partitioned-h2` models use fixed regression weights computed once from the initial heritability estimate (legacy LDSC's "old" weights), and the two-step estimator is **not applicable** (the kernel rejects it for `n_annot > 1`).
Outlier control is therefore done with the `chisq_max` cap instead of the two-step estimator.

### 1.4 Parameter reference

| Parameter (CLI / config) | Backbone role | How to choose (empirical) |
|---|---|---|
| `--num-blocks` / `num_blocks` | Number of block-jackknife blocks for standard errors | Default `200` is the published setting and is almost always correct. Only worth revisiting with unusually small SNP sets (blocks become tiny) — keep the default otherwise. |
| `--count-kind` / `use_common_counts` | Selects `M`, the heritability denominator: `common` = common-SNP count (`.M_5_50`, MAF ≥ 5%), `all` = all-SNP count (`.M`) | Use `common` (default) to match standard LDSC heritability reported in the literature. Use `all` only if your LD scores and target heritability are defined over the full SNP set. |
| `--intercept-h2` / `intercept_h2` | Fixes the heritability intercept to a specific value | Use to pin the intercept to a value from a prior unconstrained run, or to a known stratification level. Leave unset to estimate. |
| `--intercept-gencov` / `intercept_gencov` (`rg` only) | Fixes the genetic-covariance intercept (sample-overlap term) | Use a fixed value only when justified by the analysis; `0` requests the standard fixed covariance intercept. Single-annotation fits also require a fixed `--intercept-h2`, because automatic two-step estimation otherwise conflicts. Leave unset to estimate it. |
| `--two-step-cutoff` / `two_step_cutoff` | Step-1 `χ²` ceiling for two-step intercept estimation | Default `30` is the published value. Lower it if moderate-`χ²` SNPs still carry polygenic signal that inflates the intercept. Applies to single-annotation `h2` and single-annotation `rg` only. |
| `--chisq-max` / `chisq_max` | Excludes SNPs with `χ²` above the cap (for `rg`, on the product `Z₁²·Z₂²`) | Set explicitly to be more aggressive about large-effect loci (e.g. when the MHC or a single locus dominates). See per-command defaults below. |
| `--samp-prev` / `samp_prev`, `--pop-prev` / `pop_prev` | Observed→liability-scale conversion inputs for binary (case-control) traits. `samp_prev` = case fraction in the GWAS sample (`P`); `pop_prev` = disease prevalence in the population (`K`). Output tables report both `*_obs` and `*_liab` columns plus the applied prevalences; the `rg` ratio is scale-invariant and unchanged. | Required only for binary traits; supply both or neither. Each is a probability in the open interval `(0, 1)`, or `nan` for a quantitative trait. For `h2` / `partitioned-h2` these are scalars; for `rg` they are comma-separated per-trait lists, or an `rg` `--prevalence-manifest` TSV (see below). Default (no prevalence) reports observed scale with `*_liab` columns `NaN`. In Python, `RegressionConfig` and the `prevalences` of `RegressionRunner.estimate_rg_pairs()` apply the same rule and raise `LDSCConfigError` before any fit; `estimate_rg_pairs()` takes the per-trait pairs only from `prevalences` and raises `LDSCUsageError` before any fit when its `RegressionConfig` sets `samp_prev` or `pop_prev`. See `docs/user-guide/workflows/liability-scale.md` for worked examples. |
| `--prevalence-manifest` (`rg` only) | TSV of per-trait prevalences looked up by exact munged trait name, as an alternative to the positional `--samp-prev`/`--pop-prev` lists (mutually exclusive). | Use for multi-trait/glob runs where positional alignment is error-prone. Columns `trait_name`, `samp_prev`, `pop_prev` (whitespace/tab-delimited; `#` comment lines ignored). May contain extra traits (a standing repository); every resolved trait must have a row. Duplicate resolved munged names abort the run (use the positional list, or re-munge with distinct names). |
| `--allow-identity-downgrade` / `allow_identity_downgrade` | SNP-identity compatibility override (not a statistical knob) | Mechanical/compatibility only; see [regression provenance and downgrade](snp-identity-and-genome-build.md#regression-provenance-hierarchy-and-downgrade). |

Liability-scale conversion rescales only heritability-type quantities: total and per-annotation SNP heritability, genetic covariance from `rg`, and their standard errors.
The intercept and the coefficients (`tau` with its SE, z, and p) stay on the observed scale, matching legacy LDSC, whose `h2_obs_to_liab` and `gencov_obs_to_liab` (`ldscore/regressions.py:107` and `:75`) scale only those quantities.
The shared factor is `liability_conversion_factor` in [`_regression/estimators.py`](../../src/ldsc/_regression/estimators.py).

### 1.5 Requesting fixed intercepts

The removed legacy LDSC `--no-intercept` shortcut is replaced by explicit values:

| Command | Standard fixed-intercept request |
| --- | --- |
| `h2` | `--intercept-h2 1` |
| `partitioned-h2` | `--intercept-h2 1` |
| `rg` | `--intercept-h2 1 --intercept-gencov 0` |

These disable intercept estimation by fixing heritability intercepts to 1 and covariance intercepts to 0.
In `rg`, one heritability-intercept value is shared by both traits in every pair, and one covariance value is shared by every pair.
Omitting the flags estimates the intercepts with the existing defaults.
Other numeric fixed values are accepted through the same flags.
Fixed values must reflect the intended analysis assumptions; they are not the default policy.
`quantile-h2` reads a saved fitted model and has no intercept-estimation flags.

A single-annotation `rg --intercept-gencov 0` run with a free heritability intercept deliberately remains invalid: automatic two-step estimation selects cutoff 30, which conflicts with the fixed covariance intercept.
There is no new option to turn this automatic step off.
Explicit `--two-step-cutoff` also remains incompatible with fixed intercepts and multi-annotation models.

The public Python `RegressionConfig.use_intercept=False` option remains supported.
It selects a heritability intercept of 1 and a covariance intercept of 0; the CLI now uses only `intercept_h2` and `intercept_gencov` for fixed values.
Sources: `_fit_policy()` and `_FitPolicy.two_step_cutoff()`, which `_fit_h2_dataset` and `_fit_rg_dataset` use, in [`_regression/fitting.py`](../../src/ldsc/_regression/fitting.py), and `_configs_from_args` in [`_regression/commands.py`](../../src/ldsc/_regression/commands.py).
Result metadata records the policy applied: `intercept_h2_policy` (`free` or `fixed:<value>`) for `h2` and `partitioned-h2`, both intercept policies for each `rg` pair, and `effective_two_step_cutoff` beside `effective_chisq_max`.

> **Boundary convention.** Every `χ²` threshold in this module is **inclusive**
> (`χ² ≤ cutoff` / `χ² ≤ cap` / `Z₁²·Z₂² ≤ chisq_max²`), a deliberate deviation
> from legacy LDSC's strict `<`. This follows the project rule that `-max`
> arguments retain the boundary value. All other behavior matches legacy LDSC.

---

### 1.6 Missing or infinite statistics

`h2`, `partitioned-h2`, and `rg` drop summary-statistics rows whose `Z` or `N` is missing or infinite, once per trait, before merging them with the LD scores.
Such a row cannot enter a fit: in a single-annotation `h2` model it made the fit fail with a numerical error, and under a chi-square cap it was removed and counted as an outlier.
Legacy LDSC drops these rows when it reads summary statistics (`_read_ld_sumstats(..., dropna=True)` in `ldscore/sumstats.py`), and LDSC3 keeps that behavior.
The run continues with a warning, and the result metadata records the count as `dropped_nonfinite_statistic_rows`: one integer for `h2` and `partitioned-h2`, and one per trait, in `h2_per_trait` order, for `rg`.
For a legacy `.sumstats(.gz)` input the dropped rows also appear in `diagnostics/dropped_snps/legacy_sumstats.tsv.gz` with reason `nonfinite_statistic`; see [legacy summary statistics](formats/legacy-sumstats.md).
`munge-sumstats` already removes such rows, so they reach regression only from legacy files, edited Parquet files, or tables built in Python.

This is a recorded exception to the rule that filtering a user did not request must fail when it can change the analysis.
A row without a finite statistic carries nothing the model can use, and dropping it matches legacy LDSC.
Missing or infinite LD scores and regression weights are not dropped: they mean the LD-score directory is damaged, so the run stops before any fit, and a damaged query column fails only that query; see [LD scores or regression weights are missing or infinite](../user-guide/troubleshooting.md#regression-ld-scores-or-regression-weights-are-missing-or-infinite).

*Mechanism:* `_prepare_trait_sumstats`, `_project_legacy_sumstats_to_panel` and `_PreparedLDScores` in `_regression/alignment.py`.

### 1.7 Zero-variance and collinear LD-score columns

After the merge, each model drops the LD-score columns that do not vary on its regression SNPs and logs a WARNING that names them.
Before an estimator runs, every `h2` fit, including each `partitioned-h2` model and each trait's own fit in `rg`, and every `rg` pair checks the condition number of its LD-score design matrix.
The threshold of $10^5$ is legacy LDSC's `_check_ld_condnum` (`ldscore/sumstats.py:175`).
Legacy LDSC applies it to each `rg` pair's merged LD scores (`:443`), but its `h2` and `--h2-cts` calls pass only the column names (`:328`, `:265`), so the check never runs there; for `h2` and `partitioned-h2` this stop is new.
Above $10^5$ the annotations cannot be separated, and the fit stops with `LDSCInputError`, naming the two annotations that overlap most in the stored annotation overlap matrix, or, when that matrix is absent or does not cover the model, the two whose LD-score columns are most nearly proportional.
In `h2` and in a baseline-only `partitioned-h2` run the error stops the run, and a `partitioned-h2` query model fails like any other query error ([query failures](results/partitioned-h2.md#query-failures-and-continuation)).
In `rg` a collinear pair is recorded as a failed pair, and a trait whose own fit fails keeps its row in `h2_per_trait.tsv` with status `failed`; the run continues and the trait's pairs are still fitted.
The check runs for every model with two or more LD-score columns; the condition number needs only the design matrix, so a missing or incomplete overlap matrix changes only which pair the error names.

*Mechanism:* `_select_model_columns` in `_regression/alignment.py`; `_raise_on_model_collinearity` in `_regression/fitting.py` and `model_collinearity_error` in `_regression/overlap_model.py`.

## 2. `h2` — single-trait heritability

`h2` and `rg` use only the baseline LD scores of an LD-score directory, even when it contains query files.

Fits one regression per trait over the baseline LD scores. The number of
annotations equals the number of retained baseline LD-score columns
(`n_annot`), which drives the default policy below.

| Aspect | Default behavior |
|---|---|
| Intercept | Estimated freely. |
| Two-step estimator | **On** when single-annotation (`n_annot == 1`), `--two-step-cutoff` unset, and the intercept is free → `twostep = 30`. Disabled if the intercept is fixed (`--intercept-h2`). |
| `chisq_max` | **No cap** when single-annotation (the two-step estimator handles outliers). When multi-annotation (a baseline directory with several annotations), the partitioned default cap applies — see Section 4. An explicit `--chisq-max` always applies and is reported. |
| Counts | Common-SNP counts (`--count-kind common`). |
| Jackknife | `num_blocks = 200`. |

Reported diagnostics (`diagnostics/metadata.json`) include the **post-filter** SNP count (`n_snps`), the `effective_chisq_max` actually applied (`null` when uncapped), the `effective_two_step_cutoff` actually used (`null` without the two-step estimator), the `intercept_h2_policy`, and `n_blocks_used`.
These values come from the regression fit, `RegressionFit`, which retains the ordered final SNP population and annotation columns.
Single-annotation diagnostic bins use this same population, including SNPs outside the two-step estimator’s first-stage subset.
`partitioned-h2` model metadata and `rg` pair metadata likewise consume their actual regression fits; reporting never reapplies a filter.
Public `estimate_h2` and `estimate_rg` return that `RegressionFit`; its `estimator` is the kernel estimator.

*Mechanism:* `_fit_h2_dataset`, behind `RegressionRunner.estimate_h2`, in `_regression/fitting.py`.

---

## 3. `rg` — genetic correlation

Fits a single-trait `h2` regression per trait, then a cross-trait genetic-covariance regression per pair over the baseline LD scores.
Section 2 rules apply to the heritability fits except for the defaults this table states and, with several baseline LD-score columns, the regression weights.

| Aspect | Default behavior |
|---|---|
| Regression weights | Every heritability and genetic-covariance fit reweights twice; with several baseline LD-score columns the weights project the fitted slopes onto the summed LD score (Section 1.2), unlike multi-annotation `h2`. |
| Heritability intercepts | Estimated freely; `--intercept-h2` broadcasts a fixed value to every pair. |
| Genetic-covariance intercept | Estimated freely; `--intercept-gencov` fixes the sample-overlap term. |
| Two-step estimator | **On** for the genetic-correlation fit when single-annotation, `--two-step-cutoff` unset, and the heritability intercept is free → `twostep = 30` (matches legacy `estimate_rg`). |
| `chisq_max` | **No default cap** (matches legacy LDSC `_rg`). The filter is opt-in: when `--chisq-max` is given, SNPs are dropped on the **product** `Z₁²·Z₂² ≤ chisq_max²`. |
| Counts / Jackknife | Common-SNP counts; `num_blocks = 200`. |

Per-pair metadata reports the post-filter `n_snps_used` / `n_blocks_used`, an `effective_chisq_max` field and the `effective_two_step_cutoff` of the genetic-correlation fit.
Because `rg` has no default cap, `effective_chisq_max` simply **echoes** `config.chisq_max` (or `null`); there is no hidden default to reveal.

*Mechanism:* `_fit_rg_dataset` (behind `RegressionRunner.estimate_rg`) in
`_regression/fitting.py`, and `estimate_rg_pairs` in `_regression/rg.py`.

### 3.1 Allele alignment between traits

Before each pair is fitted, `rg` aligns the second trait's `Z` to the first trait's `A1` (the effect allele), reversing its sign where the two traits list the alleles in opposite order or on opposite strands.
Two kinds of SNP cannot be aligned and are dropped from that pair:

- **A/T and C/G SNPs.**
  Their two alleles are each other's strand complements, so both traits name the same SNP, but nothing shows whether they report the same strand, and the sign of `Z₂` relative to `Z₁` is unknown.
  Dropping them is part of the method, as in legacy LDSC (`_filter_alleles` in `ldscore/sumstats.py`), and the count is `dropped_orientation_unknown_rows`.
  The packaged HM3 map has no A/T or C/G SNP, so with the default regression SNPs this count is 0.
- **SNPs whose two traits list different allele pairs.**
  This is usually an input error, such as allele columns mapped wrongly during munging.
  It can only happen in a base mode (`rsid`, `chr_pos`), because an allele-aware mode never matches such SNPs; the count is `dropped_incompatible_allele_rows`.

Root `diagnostics/metadata.json` records both counts, one integer per pair in `rg_full.tsv` row order, and 0 when nothing was dropped.
A pair that keeps no SNP fails with both counts in its error message; a pair that fails earlier records 0.
When either count is nonzero, the command prints one WARNING with the totals to stderr; the workflow log has one line per pair, and the Python function `run_rg` prints nothing.
`h2` and `partitioned-h2` fit $\chi^2 = Z^2$, so they never align alleles and keep A/T and C/G SNPs.

*Mechanism:* `_rg_dataset`, `_allele_pair_flags` and `_same_strand_ambiguous_pair` in `_regression/alignment.py`; `MATCH_ALLELES` in `_core/snp_identity.py`.

---

## 4. `partitioned-h2`

Always multi-annotation by construction (overlap-aware). The two-step estimator
does not apply; outlier control is the `chisq_max` cap. Two usage regimes are
auto-detected from the LD-score directory (no user flag):

### 4.1 Functional-annotation regime (no query columns)

One joint fit of all baseline annotations; one output row per baseline annotation,
headline metric `enrichment`. Reproduces Finucane-2015 / legacy `--overlap-annot`.

### 4.2 Cell-type-specific regime (query columns present)

For each query annotation, a `baseline + one query` model is fit; one output row
per query, headline metric `coefficient` (the conditional `τ`).

### 4.3 Query workers and memory

Concurrency is a batch-workflow option, separate from `RegressionConfig`.
Use `ldsc partitioned-h2 --workers 4 --query-batch-size 100` or `runner.estimate_partitioned_h2_batch(..., workers=4, query_batch_size=100)`.
`--query-batch-size` takes a positive integer: on the command line its argparse type rejects any other value with a usage error and exit status 2, as for `--workers`, and `run_partitioned_h2()` and `estimate_partitioned_h2_batch()` raise `LDSCUsageError` before anything is written.

`--workers` sets the number of workers (default one, each with one BLAS thread); CPU budgets, limits and failure handling are in [parallel execution](parallel-execution.md).

A task fits one complete query-plus-baseline model across all selected chromosomes, including model preparation, weighting, jackknife, summaries, and result staging.
SNP ordering and block boundaries remain unchanged.
The parent stages shared numerical columns once as dtype-preserving read-only maps and dispatches one active task per worker.
Query-column maps are removed between batches; the persistent pool exits before shared scratch cleanup.
Model preparation borrows aligned columns instead of concatenating and copying the shared baseline for each query.
Chi-square filtering slices the frame only if rows are removed, and the numerical design is materialized after that decision.
Sample-size normalization and fixed-weight fitting reuse owned work arrays when NumPy's dtype promotion permits it; shared inputs remain unmodified and float64 calculations retain their precision.
Each model still needs private filtered matrices and estimator workspace, so worker count does not guarantee memory safety.

The existing strict and explicit continuation policies are unchanged.
Worker death, transport errors, and output errors remain run failures.
Existing regression interruption handling still reaps workers before scratch cleanup; forced parent termination can leave files that are never reused as checkpoints.

Workers use `spawn`; Python scripts must guard workflow calls with `if __name__ == "__main__":`, including serial calls.
Unsupported native controls no longer fail initialization solely for that reason: continue and record the limit as unverified or unmet.
The log reports detected CPU budget, requested/resolved concurrency, backend settings, and existing phase timings.
Per-query times summed across workers can exceed elapsed wall time.
`query_worker_native_threads` records the fixed target of 1, not proof of backend verification; runtime logs carry verification details.

Mechanisms: [`estimate_partitioned_h2_batch`](../../src/ldsc/_regression/partitioned.py), [`_QueryWorkers`](../../src/ldsc/_regression/partitioned_parallel.py), and [`_runtime.worker_runtime`](../../src/ldsc/_runtime/worker_runtime.py).
The earlier [query-worker benchmark](../dev/validation/performance.md#partitioned-heritability-regression) remains historical evidence; it does not define the current serial policy.

### Defaults (both regimes)

| Aspect | Default behavior |
|---|---|
| Intercept | Estimated freely (`--intercept-h2` available to fix it). |
| Two-step estimator | **Off** — not applicable to multi-annotation models (the kernel rejects it). |
| `chisq_max` | **Default cap `max(0.001 · N.max(), 80)`** when `--chisq-max` is unset, to keep extreme-`χ²` SNPs from dominating the regression. The cap is inclusive (`χ² ≤ cap`); dropped SNPs are logged as `Removed N SNPs with chi^2 > C (...)`. An explicit `--chisq-max` overrides the default. |
| Counts | Common-SNP counts. `N.max()` for the cap is taken **before** filtering. |
| Jackknife | `num_blocks = 200`. |

Reported diagnostics: the cell-type regime records per-query `n_snps`, `effective_chisq_max` and `effective_two_step_cutoff` (always `null`); the functional regime records them in the aggregate `metadata.json`.
In both, `effective_chisq_max` reveals the silent default cap when `--chisq-max` was not passed.
The aggregate `metadata.json` also records the `intercept_h2_policy`.

> The policy above assumes the genuine multi-annotation case (`n_annot > 1`),
> which holds for any real partitioning. A degenerate functional run over a
> single retained annotation collapses to the single-annotation `h2` policy
> (two-step `30`, no default cap), because the default policy keys off the
> retained annotation count, not the command name. In that case the run logs a
> `WARNING` ("...functional regime retained a single annotation...degenerate...")
> and you should supply multiple baseline annotations for a meaningful
> partitioned analysis. The cell-type regime always fits `baseline + one query`
> (`n_annot >= 2`) and so never degenerates.

*Mechanism:* `estimate_partitioned_h2_batch` in
`_regression/partitioned.py`.

---

## 5. Internal constants (not user-exposed)

These are fixed in code and relevant to the regression configuration, but are
**not** CLI flags. They are listed so advanced users understand the full
estimator state.

| Constant | Value | Where | Role |
|---|---|---|---|
| Default two-step cutoff | `30` | `_FitPolicy.two_step_cutoff` | Step-1 `χ²` ceiling when two-step is enabled and `--two-step-cutoff` is unset; recorded as `effective_two_step_cutoff`. |
| Default partitioned cap | `max(0.001 · N.max(), 80)` | `_resolve_default_chisq_max` | Outlier cap for multi-annotation `h2` when `--chisq-max` is unset. |
| Constrained heritability intercept | `1` | `Hsq.__null_intercept__` | Standard fixed heritability intercept, requested with `--intercept-h2 1`. |
| Constrained genetic-covariance intercept | `0` | `RG`/`Gencov.__null_intercept__` | Standard fixed covariance intercept, requested with `--intercept-gencov 0`. |
| `old_weights` | `True` iff `n_annot > 1` | `estimate_h2` | Fixed initial regression weights for multi-annotation `h2` and `partitioned-h2`; `rg` never sets it (Section 1.2). |
| Reweightings | `2` | `IRWLS.irwls` | Weight updates after the initial weights in single-annotation `h2` and every `rg` fit; each uses the fitted intercept and the slopes projected onto the summed LD score (Section 1.2). |
| Two-step mask | `χ² ≤ cutoff` (`h2`); `Z₁² ≤ cutoff and Z₂² ≤ cutoff` (`rg`) | `_regression/estimators.py` | Step-1 SNP selection (inclusive; legacy used `<`). |
| `λ_GC` divisor | `0.4549` | `_regression/estimators.py` | `median(χ²)/0.4549`, the genomic-control inflation summary. |
| Regression weights (`w_ld`) | from `regression_ld_scores` column | LD-score directory | Heteroscedasticity/LD weights; computed internally, not tunable. |

---

## 6. Summary of default policies

| Command | Default two-step | Default `chisq_max` | Default intercept | Counts |
|---|---|---|---|---|
| `h2` (single-annotation) | `30` (free intercept) | none | estimated | common-SNP |
| `h2` (multi-annotation baseline) | none | `max(0.001·N.max(), 80)` | estimated | common-SNP |
| `rg` | `30` (free heritability intercept) | none (opt-in, product form) | estimated (heritability and genetic covariance) | common-SNP |
| `partitioned-h2` (functional) | none | `max(0.001·N.max(), 80)` | estimated | common-SNP |
| `partitioned-h2` (cell-type) | none | `max(0.001·N.max(), 80)` | estimated | common-SNP |

All defaults reproduce legacy LDSC exactly, except that every `χ²` threshold is applied inclusively (`≤`) rather than with legacy's strict `<`, and that an `rg` run with several baseline LD-score columns uses the fitted intercept in its regression weights (Section 1.2).
