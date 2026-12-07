# Partitioned-Heritability Result Columns

Last updated on: 2026-12-01

TODO: add an example output file str.

This page describes the tabular outputs from `ldsc partitioned-h2`.
The summaries are **overlap-aware**: they reproduce the legacy `--overlap-annot` math, in which each annotation's heritability is propagated through the annotation overlap matrix $O = A^\top A$ rather than assuming disjoint annotations.
The required overlap matrix is read from `ldscore.overlap.parquet` in the LD-score directory; a directory produced by an older `ldsc ldscore` is rejected with a regenerate message (`h2` and `rg` do not need it).

## Two regimes

`partitioned-h2` auto-detects one of two regimes from the LD-score directory,
with no user flag:

- **Functional-category regime** — the directory has **no** query columns.
  A single joint fit of all baseline annotations yields one row per baseline annotation.
  The headline is `enrichment` (with two-sided `enrichment_p`).
  This reproduces the joint functional-enrichment analysis (Finucane et al. 2015 / legacy `--overlap-annot`).
- **Cell-type-specific regime** — the directory **has** query columns.
  For each query annotation a `baseline + one query` model is fit, yielding one row per query.
  The headline is `coefficient` (with one-sided `coefficient_p`).
  This is the cell-type enrichment analysis of LDSC-SEG (Finucane et al. 2018): the query's conditional contribution beyond the baseline.

Both regimes write the **same** `partitioned_h2.tsv` column schema; they differ
only in which rows appear (baseline annotations vs. queries) and the default sort.

Annotation-specific LD scores, not the overlap matrix, identify the fitted coefficients and their jackknife uncertainty.
The current command still consumes the overlap matrix to retain the legacy numerical `prop_snps`, `prop_h2`, and `enrichment` summaries.
When any fitted annotation is continuous, the log names it and warns that those weighted summaries do not have the ordinary binary-annotation interpretation; the numerical values are not replaced with `NaN`.
For a continuous annotation $C$, $M_C$ is the sum of its annotation values, which can be near zero or negative, so its own `prop_snps` and `enrichment` can be extreme or negative; they are kept for parity with legacy LDSC.
The `prop_h2` and `enrichment` of a binary annotation remain valid in a model that also contains continuous annotations, because $M_j$ cancels in $\sum_j (O_{Cj}/M_j)\,\mathrm{prop}_j$, unless a continuous annotation sums to exactly zero.
The classification comes from `annotation_types` in the LD-score directory, written by `ldscore` and by `convert-legacy-ldscores`.
It does not alter fitting or any numerical result; it decides the `overlap_annot` flag below and which rows the [functional enrichment plot](../../user-guide/workflows/plotting.md) draws.
Use [continuous-annotation quantile heritability](quantile-h2.md) for a post-fit magnitude summary.

## `partitioned_h2.tsv`

One uniform schema, written in this column order:

All columns are lowercase `snake_case`, consistent with the `h2` and `rg`
regression outputs (so `total_h2_obs`/`samp_prev`/`*_se` match across commands).

| Column | Meaning |
| --- | --- |
| `category` | Baseline annotation (functional regime) or query annotation (cell-type regime). |
| `prop_snps` | $M_C / M_{\mathrm{tot}}$: the annotation's share of the reference SNPs. |
| `prop_h2` | **Marginal**, overlap-aware proportion of total heritability tagged by the SNPs in this annotation: $\sum_j (O_{Cj}/M_j)\,\mathrm{prop}_j$. Folds in every annotation those SNPs also belong to. See the overlap caveat in Notes For Interpretation: this is **not** `category_h2_obs / total_h2_obs`. |
| `prop_h2_se` | Jackknife standard error for `prop_h2`. |
| `enrichment` | `prop_h2 / prop_snps`. The headline of the functional regime. |
| `enrichment_se` | Standard error of `enrichment`. |
| `enrichment_p` | **Two-sided** t-test (df = `n_blocks`) of whether the annotation's mean per-SNP heritability differs from the rest of the model (the legacy overlap contrast). `NaN` for an annotation that contains every SNP (e.g. `base`). |
| `coefficient` | Conditional per-SNP contribution $\tau_C$ (controls for the other model annotations). The headline of the cell-type regime. |
| `coefficient_se` | Jackknife standard error for `coefficient`. |
| `coefficient_z` | `coefficient / coefficient_se`. |
| `coefficient_p` | **One-sided** normal p-value testing `coefficient > 0` (does this annotation add heritability beyond the baseline?). |
| `overlap_annot` | Whether two annotations of the fitted model share SNPs: any off-diagonal entry of $O$ greater than 0 between two annotations not classified as continuous (`binary` or `unknown` in `annotation_types`). Continuous annotations are left out because their entries of $O$ are inner products of annotation values, not numbers of shared SNPs. With a `base` (all-ones) annotation and another binary annotation this is effectively always true. |
| `total_h2_obs` | **Observed-scale total** heritability of the fitted model. Constant across one model's rows: in the functional regime every row shares the single joint fit; in the cell-type regime each query row carries its own `baseline + query` model's total. This is the reference denominator for reading the `category_h2_*` columns. Matches the `h2` command's `total_h2_obs`. |
| `total_h2_obs_se` | Jackknife standard error for `total_h2_obs`. |
| `total_h2_liab` | **Liability-scale** total heritability: `total_h2_obs` times the observed-to-liability factor $c(P, K)$ for sample prevalence $P$ (`samp_prev`) and population prevalence $K$ (`pop_prev`). `NaN` unless both `--samp-prev` and `--pop-prev` are supplied. |
| `total_h2_liab_se` | Jackknife standard error for `total_h2_liab`. |
| `category_h2_obs` | **Observed-scale conditional** annotation heritability $M_C \tau_C$ (this annotation's own coefficient times its SNPs). Can be negative under overlap. |
| `category_h2_obs_se` | Jackknife standard error for `category_h2_obs`. |
| `category_h2_liab` | **Liability-scale** conditional annotation heritability: `category_h2_obs` times the observed-to-liability factor $c(P, K)$ for sample prevalence $P$ (`samp_prev`) and population prevalence $K$ (`pop_prev`). `NaN` unless both `--samp-prev` and `--pop-prev` are supplied. |
| `category_h2_liab_se` | Jackknife standard error for `category_h2_liab` (the observed SE scaled by the same `c`). |
| `samp_prev` | Sample (case) prevalence applied for liability conversion, or `NaN` for an observed-scale run. |
| `pop_prev` | Population prevalence applied for liability conversion, or `NaN`. |
| `query_result_dir` | Per-query result directory relative to the output root, e.g. `diagnostics/query_annotations/0003_mygeneset`. `NaN` when no per-query tree is written, including baseline-only runs. |

The root summary appends `query_result_dir` to the scientific columns without changing `category`.
Paths use the exact sanitized folders in `diagnostics/query_annotations/manifest.tsv`; resolve them relative to the directory containing the root `partitioned_h2.tsv`, even after re-sorting its rows.
Folder numbers follow the saved summary order and are not stable query identifiers across runs.
This navigation column is added at publication; in-memory Python summaries retain the scientific columns.

Each one-row `diagnostics/query_annotations/<folder>/partitioned_h2.tsv` file uses the scientific columns above, without `query_result_dir`.

Current baseline-only outputs also store `diagnostics/coefficient_delete_values.parquet`. Each row is one delete-one-block coefficient vector; `delete_block` is followed by annotation columns in fitted order and preserved as float64. In the cell-type regime, each requested per-query directory stores its own `coefficient_delete_values.parquet` for that complete baseline-plus-query fit. These artifacts support post-fit transformations without combining coefficients across different regressions.

### Choosing the right column

- **Functional enrichment** ("are this annotation's SNPs enriched for heritability?"): read `enrichment` and `enrichment_p`.
  `enrichment > 1` means the annotation's SNPs carry a larger heritability share than their SNP share; a small `enrichment_p` means the enrichment is significantly different from 1.
- **Cell-type-specific contribution** ("does this annotation add heritability
  beyond the baseline?"): read `coefficient` together with the one-sided `coefficient_p`.
  A positive `coefficient` with a small `coefficient_p` is the de-confounded signal.
  The `enrichment` of a query is confounded by its overlap with generally-enriched baseline annotations, so prefer `coefficient_p` here.

### Sorting and signaling

`--summary-sort-by` defaults to `auto`, which resolves to `coefficient-p` in the
cell-type regime (most significant query first) and `category` in the functional
regime (baseline-annotation order). Explicit keys are `category`, `prop-snps`,
`prop-h2`, `enrichment`, `enrichment-p`, `coefficient`, and `coefficient-p`;
p-value keys sort ascending, other numeric keys descending, ties preserve input
order, and missing values are placed last. When per-query diagnostics are
enabled, the manifest order and folder ordinals follow the sorted summary order.

The run logs a one-block regime banner naming the column to focus on, and records
`analysis_type` (`functional_category` | `cell_type_specific`), `headline_metric`
(`enrichment` | `coefficient`), `enrichment_p_test` (`two_sided_t`), and
`coefficient_p_test` (`one_sided_greater`) in `diagnostics/metadata.json`.

Output directories follow the coherent artifact-family policy. The root
`partitioned_h2.tsv`, diagnostic metadata, optional
`diagnostics/query_annotations/` tree, and `diagnostics/partitioned-h2.log` are
checked together. `--output-dir` is required. Without overwrite, any existing
owned sibling rejects the run. With overwrite, a successful baseline-only run
removes a stale `diagnostics/query_annotations/` tree from an earlier query run.

## Query failures and continuation

The following contract applies to serial and parallel whole-query runs (`--workers`, default 1). Completion order never changes the input-order status ledger, stable summary sorting, or manifest ordinals. Workers stage into distinct ordinal directories; only the coordinator publishes the final result family. An abruptly exited worker or a broken communication channel is fatal even with continuation because completion of its in-flight query cannot be established. The error identifies the affected in-flight queries; workers are stopped before scratch cleanup. See [worker and memory policy](../regression-options.md#43-query-workers-and-memory).

There is one CLI flag and one equivalent Python argument:

| CLI | Python batch argument | If a query raises an exception |
| --- | --- | --- |
| Flag omitted | `continue_on_query_error=False` (default) | Fail the run without publishing new scientific results. |
| `--continue-on-query-error` | `continue_on_query_error=True` | Skip and mark that query; publish successful fits after the scan. |

`--continue-on-query-error` is off by default. Strict query scans collect per-query preparation, estimator, and summary exceptions, write the attempted-query diagnostics, then fail without publishing new scientific results if any query failed. With the option enabled, the scan skips each failed query and publishes successful fits after completing the scan. Shared input loading, output staging/publication failures, `KeyboardInterrupt`, and `SystemExit` remain fatal; a scan with no successful queries also fails. Baseline-only regressions have no query to skip.

Every completed query scan writes `diagnostics/query_status.tsv`, in requested query order, with columns `query_annotation`, `status`, `stage`, `error_type`, and `error_message`. Status is `success`, `unestimable` for singular jackknife deletions, or `failed` for other exceptions. Stage is `model_preparation`, `estimator`, `summary`, or `complete`. Failed queries appear only in this ledger and the log: they have no row in `partitioned_h2.tsv`, no coefficient or p-value, and no model directory. Successful manifest ordinals continue to follow the sorted scientific summary. Keep the full ledger when tracking the requested testing family.

Successful result metadata records `query_error_policy` (`raise` or `continue`), `n_queries_requested`, `n_queries_successful`, and `n_queries_failed`, and links `files.query_status`. `RegressionRunner.estimate_partitioned_h2_batch(..., continue_on_query_error=True)` returns the same ledger as `PartitionedH2BatchResult.query_status`. A successful baseline-only overwrite removes stale query statuses and query model folders.

The CLI installs `diagnostics/partitioned-h2.log`. Direct calls to the Python batch method use the configured `LDSC` logger without installing a file handler; they still write the status TSV. A shared loading/output failure or interrupt can stop execution before the scan's final status table is written. Gene-list resolution is an earlier LD-score-generation policy and is not changed by the continuation flag.

The log records each failed query, stage, exception, and traceback, plus a final success/failure count. Singular jackknife diagnostics name every failed block (one-based display and zero-based index), its zero-based half-open retained-row interval, the normal-matrix numerical rank, parameter names, zero columns, and LD-score support counts before and after deletion. Genomic spans use the coordinates of the regression SNPs in the LD-score directory where available, including rsID-only traits. Filtering precedes block assignment. Nonzero columns can also become dependent after deletion; zero support is not the only possible cause. Normal-matrix ranks are diagnostic measurements after a failed solve, not a new condition-number threshold for accepting otherwise successful solves. No coefficients are imputed, no pseudoinverse is used, and the existing contiguous block rule is unchanged. See `LstsqJackknifeFast.block_values_to_delete_values()` and `_add_jackknife_model_context()`.

## `partitioned_h2_full.tsv`

In the cell-type regime, each query folder contains `partitioned_h2_full.tsv` by default.
This table uses the scientific columns of `partitioned_h2.tsv` (without `query_result_dir`), with one row for every retained annotation in that query's fitted `baseline + query` model (all baseline annotations plus the query).
Its baseline rows are the joint functional enrichments conditional on the added query.

## Notes For Interpretation

`prop_h2`, `category_h2_obs` (and its liability counterpart `category_h2_liab`),
and `enrichment` are regression estimates and can be negative or greater than one
when estimates are noisy or annotations are correlated; `category_h2_obs` is
especially prone to this under overlap because it is the conditional $M_C \tau_C$.
Only the `*_obs`/`*_liab` columns differ between scales; `prop_snps`, `prop_h2`, `enrichment`, and the coefficients are scale-invariant.
P-values and standard errors may be missing when a valid comparison cannot be formed — for example `enrichment_p` is `NaN` for an annotation that contains every SNP, and `coefficient_p` is `NaN` when the coefficient standard error is zero.

**Caveat -- overlap:** When annotations overlap (almost always the case: a `base` all-ones annotation plus broad functional annotations make the off-diagonal of $O$ nonzero, so `overlap_annot` is effectively always `True`), `prop_h2` is **not** `category_h2_obs / total_h2_obs`.
`category_h2_obs` $= M_C \tau_C$ is the annotation's *own conditional* contribution -- its coefficient alone -- whereas `prop_h2` is the *overlap-aware (marginal) attributable* share: the heritability tagged by every SNP in the annotation, **including the heritability those SNPs carry through the other annotations they also belong to** ($\sum_j (O_{Cj}/M_j)\,\mathrm{prop}_j$), divided by the total.
The two coincide only for an annotation disjoint from all others (the off-diagonal of $O$ for that annotation is zero).
Use `total_h2_obs`/`total_h2_liab` as the reference total when reading the absolute `category_h2_*` values.

The `diagnostics/query_annotations/manifest.tsv` file is an index for the
per-query result tree. It records each original query annotation name, the
sanitized folder name, and the relative path columns `summary_path`,
`partitioned_h2_full_path`, and `metadata_path`. It is not a scientific result
table.

`RegressionRunner.estimate_partitioned_h2_batch(..., output_dir=..., query_batch_size=100)` shares trait/baseline preparation, fits each query separately, and stages completed details immediately.
After stable summary sorting, the writer publishes the canonical per-query tree.
The returned `PartitionedH2BatchResult` contains `summary`, `output_paths`, persistent `per_query_artifacts` paths, `query_status`, and `legacy_sumstats_drops`, the legacy projection's dropped rows (`None` unless the input was a legacy `.sumstats(.gz)` table).
For a legacy input the writer also writes those rows to `diagnostics/dropped_snps/legacy_sumstats.tsv.gz`, named `legacy_sumstats_drops` in `output_paths`.
The old annotation-bundle argument, retained-detail dictionaries, and `include_full_partitioned_h2` option are removed.
Low-level writer callers pass `PartitionedH2FitArtifacts` through `per_query_artifacts`; `PartitionedH2OutputConfig.write_per_query_results` remains its publication control.

Run-level provenance, including the annotation-type dictionary, is stored once in `diagnostics/metadata.json`.
It names the summary statistics (`sumstats_file`), genome build, effective SNP identifier mode, count vector and `intercept_h2_policy` of the run, as `h2` metadata does; see [artifact metadata](../formats/artifact-metadata.md#partitioned-h2).
Each query's `metadata.json` stores model-specific fields and `global_metadata: "../../metadata.json"`, resolved relative to that query directory.
`load_fitted_partitioned_model()` merges shared and model metadata, with model fields taking precedence, including the retained columns and actual SNP/block counts.
Keep the complete result directory when copying fitted queries; a query folder alone is incomplete for `quantile-h2`.
Manifest paths and each query metadata's `files` paths remain relative to the aggregate result root.

`stage_partitioned_h2_fit()` returns `PartitionedH2FitArtifacts(owned=True)` for disposable staging on the output filesystem.
Publication moves its full table and float64 coefficient-delete file into the sorted private tree without loading or rewriting them.
These source files can be consumed even if later publication fails; the workflow owns scratch cleanup, and the final query tree is published only after successful staging.
The default descriptor has `owned=False`, so saved input artifacts are copied and remain reusable.
Descriptors returned in `PartitionedH2BatchResult.per_query_artifacts` refer to persistent files and retain this default.
