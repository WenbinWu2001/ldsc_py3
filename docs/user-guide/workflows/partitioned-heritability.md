# Partitioned heritability

Last updated on: 2026-12-18

Partitioned heritability asks how SNP heritability is distributed across annotations, estimated with stratified LD score regression (S-LDSC; Finucane et al. 2015).
LDSC3 runs it in two steps: `ldsc ldscore` computes LD scores for baseline annotations and any query annotations, and `ldsc partitioned-h2` fits the regression.
The analysis has two forms, chosen automatically from the LD-score directory:

- **Baseline only.** With no query annotations, one joint model fits all baseline annotations and reports one row per baseline annotation; read `enrichment`.
- **Baseline plus queries.** With query annotations, each query is fitted separately in its own baseline-plus-one-query model and reported as one row; read `coefficient`.

Testing one query annotation per cell type is [cell-type enrichment](cell-type-enrichment.md), which uses the same commands.

## Inputs you need

- **Munged summary statistics** for one trait: the Parquet file written by [`munge-sumstats`](munge-sumstats.md), or a legacy `.sumstats(.gz)` file with `SNP`, `Z` and `N`, with or without `A1` and `A2` (see [legacy summary statistics](../../reference/formats/legacy-sumstats.md)).
- **Baseline annotations**: a chromosome suite of `.annot(.gz)` files, for example a baseline-LD release.
  No baseline annotations are packaged with LDSC3; see [reference data](../reference-data.md).
- **A PLINK reference panel**: one `.bed/.bim/.fam` trio per chromosome (`--plink-prefix`); a prebuilt [R² matrix](r2-matrices.md) can replace it.
- **Annotation files that align**: when several files supply annotation columns for one chromosome, their SNP rows must match exactly and their column names must be unique; see [input paths](../../reference/input-paths.md).
- **Query annotations** (optional), from exactly one of three routes: BED files (`--query-annot-bed-sources`), prebuilt annotation files (`--query-annot-sources`), or gene lists (`--query-annot-gene-list-sources`; see [gene-list LD scores](gene-list-ld-scores.md)).

Use the same SNP identifier mode and genome build for the annotations, the reference panel and the munged summary statistics.
`partitioned-h2` has no build override: if its grouped build check fails, rebuild the mismatched upstream input.
See [SNP identity and genome build](../concepts/snp-identity-and-genome-build.md) and the [genome-build policy](../../reference/snp-identity-and-genome-build.md#genome-build-policy).

## Step 1: compute baseline-plus-query LD scores

This example projects BED files directly onto the baseline annotation rows, with no intermediate query `.annot.gz` files:

```bash
ldsc ldscore \
  --snp-identifier chr_pos_allele_aware \
  --genome-build hg19 \
  --baseline-annot-sources "/path/to/baseline/baseline.@.annot.gz" \
  --query-annot-bed-sources "/path/to/beds/*.bed" \
  --plink-prefix /path/to/plink/1000G.EUR.QC. \
  --ld-wind-cm 1.0 \
  --output-dir /path/to/results/partitioned_ldscores
```

- `--baseline-annot-sources` uses `@` as the chromosome placeholder; query annotations always require explicit baseline annotations.
- `--query-annot-bed-sources` takes a quoted glob; each BED file becomes one query annotation.
  BED intervals are zero-based half-open; see [BED intervals](../../reference/formats/bed-intervals.md) and the optional `--padding-bp`.
- `--plink-prefix` takes the shared stem of the per-chromosome PLINK files, here `1000G.EUR.QC.` for `1000G.EUR.QC.1.bed`, `.bim` and `.fam`; see [PLINK input](ld-scores.md#plink-input).
- `--snp-identifier` and `--genome-build` must match the munged summary statistics; coordinate-family modes require `--genome-build` on the command line.
- `--ld-wind-cm 1.0` sets a 1 cM LD window; supply exactly one of `--ld-wind-cm`, `--ld-wind-kb` or `--ld-wind-snps`.

Defaults used by this command:

- Regression SNPs are the HapMap3 SNPs; `--regr-snps-file` replaces them.
- `--regr-snps-exclude-regions mhc-and-centromeres` removes MHC and centromere SNPs from the regression SNPs only; reference SNPs and annotation counts are unchanged.
- `--common-maf-min 0.05` defines the common-SNP counts (MAF at least 0.05).
- Reference SNPs are the PLINK SNPs on the baseline annotation SNP grid, and all of them contribute to LD scores; `--ref-panel-snps-file` restricts them.

For a baseline-only analysis, omit the query flag.
For the difference between reference SNPs and regression SNPs and the exact filters behind each, see [how each SNP set is formed](../../reference/ldscore-snp-universes.md#how-each-snp-set-is-formed); all `ldscore` options are described in [LD scores](ld-scores.md).

### Reuse query annotations across runs

To keep query annotations as files, project them once with `ldsc annotate` on the baseline annotation grid:

```bash
ldsc annotate \
  --snp-identifier chr_pos_allele_aware \
  --genome-build hg19 \
  --ref-snp-annot-sources "/path/to/baseline/baseline.@.annot.gz" \
  --query-annot-bed-sources "/path/to/beds/*.bed" \
  --output-dir /path/to/annotations/query_from_beds
```

The annotation grid route writes aligned `baseline.<chrom>.annot.gz` and `query.<chrom>.annot.gz` files on the same cleaned rows.
Pass both families together to `ldscore`:

```bash
ldsc ldscore \
  --snp-identifier chr_pos_allele_aware \
  --genome-build hg19 \
  --baseline-annot-sources "/path/to/annotations/query_from_beds/baseline.@.annot.gz" \
  --query-annot-sources "/path/to/annotations/query_from_beds/query.@.annot.gz" \
  --plink-prefix /path/to/plink/1000G.EUR.QC. \
  --ld-wind-cm 1.0 \
  --output-dir /path/to/results/partitioned_ldscores
```

See [annotations](annotations.md) for the BIM-grid alternative and the [`annotate` reference](../../reference/annotate.md) for its outputs.

## Step 2: fit partitioned heritability

```bash
ldsc partitioned-h2 \
  --sumstats-file /path/to/results/trait/trait.parquet \
  --ldscore-dir /path/to/results/partitioned_ldscores \
  --output-dir /path/to/results/partitioned_h2
```

The command reads the baseline, query, count and overlap files recorded in the LD-score directory's `metadata.json`; it never recomputes LD scores.
An LD-score directory converted from legacy LDSC with [`convert-legacy-ldscores`](migrating-from-legacy-ldsc.md) is accepted for a baseline-only analysis.

Defaults used by this command:

- `--count-kind common` scales estimates by common-SNP counts and `--count-kind all` by all-SNP counts; the run stops before fitting if the LD-score directory lacks the requested counts for a baseline annotation, or for a query annotation unless `--continue-on-query-error` records that query as failed; the other kind is never substituted.
- The intercept is estimated; add `--intercept-h2 1` to fix it at 1 (the replacement for legacy LDSC `--no-intercept`; see [requesting fixed intercepts](../../reference/regression-options.md#15-requesting-fixed-intercepts)).
- `--num-blocks 200` sets the block jackknife.
- Results are on the observed scale; for a binary trait, add `--samp-prev` and `--pop-prev` as described in [liability scale](liability-scale.md).
- `--summary-sort-by auto` sorts query rows by ascending `coefficient_p` and baseline-only rows in annotation order.

For unpartitioned SNP heritability, use [`h2`](heritability.md) instead.

## Reading the outputs

A run with query annotations writes:

```text
partitioned_h2/
    partitioned_h2.tsv
    diagnostics/
        metadata.json
        partitioned-h2.log
        query_status.tsv
        query_annotations/
            manifest.tsv
            0001_<query-name>/
                partitioned_h2.tsv
                partitioned_h2_full.tsv
                coefficient_delete_values.parquet
                metadata.json
```

A baseline-only run writes no per-query tree and keeps its complete-model files, including `diagnostics/coefficient_delete_values.parquet`, under the result root.

`partitioned_h2.tsv` has one row per baseline annotation (baseline only) or per successfully fitted query (baseline plus queries); baseline rows are not repeated in the query summary.
Choose the column by question:

- **Is a baseline annotation enriched?** Read `enrichment` (proportion of heritability divided by proportion of SNPs) and its two-sided `enrichment_p`.
- **Does a query annotation add heritability beyond the baseline?** Read the conditional `coefficient` and its one-sided `coefficient_p`.
  A query's `enrichment` is confounded by its overlap with enriched baseline annotations, so prefer `coefficient_p`.

For continuous annotations, the enrichment-type summaries lack their binary interpretation; see [continuous annotations](continuous-annotations.md).
Every column, including the difference between `prop_h2` and `category_h2_obs` under overlap, is defined in the [result reference](../../reference/results/partitioned-h2.md#partitioned_h2tsv).

The root table's `query_result_dir` column gives each query's folder relative to the result directory, so you can open a query's details even after re-sorting the table; `category` keeps the original query name.
Folder numbers follow this run's sorted order and are not stable identifiers across runs.
Each folder's `partitioned_h2_full.tsv` reports the complete fitted baseline-plus-query model.

Keep the whole result directory together when moving or sharing fitted queries.
Run-wide provenance is stored once in `diagnostics/metadata.json`, and each query's `metadata.json` points to it, so a query folder alone is incomplete for [`quantile-h2`](continuous-annotations.md).
To summarize the result as a figure, run `ldsc plot --result-dir /path/to/results/partitioned_h2`; see [plotting](plotting.md).
The full output layout is listed in [artifact metadata](../../reference/formats/artifact-metadata.md#partitioned-h2).

### Example: baseline only

This example fits `mdd2025` from the [guided tutorial](../guided-tutorial.md) on the 53 baseline_v1.2 annotations alone, with LDSC3 revision `31becac9` and LD scores computed from the 1000 Genomes Phase 3 EUR PLINK reference panel (`--ld-wind-cm 1`).
Selected rows and columns of `partitioned_h2.tsv`, rounded:

```text
category                      prop_snps  prop_h2  enrichment  enrichment_se  enrichment_p  coefficient_p
base                          1.000      1.000     1.00       0.00           NaN           0.23
Coding_UCSC                   0.014      0.086     6.06       1.10           7.0e-06       0.10
Conserved_LindbladToh         0.025      0.440    17.85       1.39           2.5e-26       1.4e-27
H3K9ac_peaks_Trynka           0.038      0.249     6.52       0.91           8.3e-09       6.3e-06
Intron_UCSC.extend.500        0.397      0.487     1.23       0.04           9.3e-08       0.85
Repressed_Hoffman.extend.500  0.718      0.650     0.90       0.03           1.9e-03       0.97
Enhancer_Andersson            0.004      0.007     1.65       2.50           0.79          0.58
```

- **Strong enrichment.** `Conserved_LindbladToh` holds 2.5% of the SNPs (`prop_snps`) but 44% of the SNP heritability (`prop_h2`), an `enrichment` of 17.85 with a small `enrichment_p`.
- **Depletion.** `Repressed_Hoffman.extend.500` has an `enrichment` below 1: its SNPs carry less heritability than their share of SNPs.
- **Imprecise estimates.** `Enhancer_Andersson` covers 0.4% of the SNPs, and its standard error of 2.50 is larger than the estimate itself, so the data say little about it.
- **Enriched, but not conditionally.** `Intron_UCSC.extend.500` and `Coding_UCSC` are enriched, yet their `coefficient_p` values (0.85 and 0.10) show little or no evidence of a positive contribution once the other annotations are in the model: their enrichment is shared with overlapping enriched annotations.
  This is why a query annotation is judged by `coefficient_p`, not by `enrichment`.
- **`base`.** The all-ones annotation contains every SNP, so its enrichment is 1 by definition and `enrichment_p` is `NaN`.

`ldsc plot --result-dir` draws the `enrichment` column of every binary annotation, in the table's order:

![Functional heritability enrichment of mdd2025 across the 53 baseline annotations, with Conserved_LindbladToh far to the right of the dashed line at 1](../../assets/examples/mdd2025-functional-h2-enrichment.png)

Bars to the right of the dashed line at 1 are enriched and bars to its left are depleted; the error bars span one standard error, and the label after each bar repeats the value and its standard error.
Long error bars, such as those of `Enhancer_Andersson` and `PromoterFlanking_Hoffman`, mark annotations too small to estimate well.

### Example: baseline plus queries

This example adds 10 gene lists to the same baseline as query annotations (`--query-annot-gene-list-sources` with `--padding-bp 100000`), so each row comes from its own baseline-plus-one-query fit; BED-file query annotations, as in the guided tutorial, give the same table.
The first three of the ten rows of `partitioned_h2.tsv`, selected columns, rounded, with `category` moved last because the gene-list names are long:

```text
prop_snps  enrichment  coefficient  coefficient_se  coefficient_p  category
0.042      2.06        3.84e-09     7.91e-10        5.9e-07        wes__implicated-in-neurodevelopmental-disorders-2022-fdr-0-001__gs17930
0.009      2.10        3.47e-09     1.57e-09        0.013          wes__implicated-in-autism-2022-fdr-0-001__gs17928
0.006      1.92        2.98e-09     1.43e-09        0.019          wes__implicated-in-schizophrenia-2026-fdr-0-05__gs17931
```

- **Order.** Rows are sorted by `coefficient_p`, smallest first.
- **Evidence.** Only the first gene list stays below 0.005, a Bonferroni threshold for the 10 queries; the next two are nominally significant only.
- **Enrichment is not the test.** All three have an `enrichment` near 2, but only the first has strong conditional evidence; enrichment of a query includes heritability it shares with the baseline annotations.
- **Coefficient size.** `coefficient` is per-SNP heritability, so its value is small and depends on the annotation's size; compare queries by `coefficient_p`.

`ldsc plot --result-dir` shows the evidence for every query as $-\log_{10}$ of `coefficient_p`:

![Query annotation evidence for mdd2025: the neurodevelopmental-disorder gene list stands far to the right of the other nine gene lists](../../assets/examples/mdd2025-query-evidence.png)

A point farther right is a smaller `coefficient_p`; the neurodevelopmental-disorder gene list stands apart, and the rest cluster below 2.
The figure shows nominal values without a multiple-testing correction.

## Options and variations

### Many query annotations

Partitioned heritability can test many query annotations in one run, for example 1,000 gene lists; each query is still fitted separately against the same baseline.
Both commands take `--query-batch-size`, default 100, and the two settings are independent:

- In `ldscore`, it sets how many query annotations are computed together.
  Each completed batch is written as its own genome-wide query file (`ldscore.query.parquet` for one batch, numbered `ldscore.query.batchNNNNN.parquet` files otherwise), recorded in the `query_batches` manifest of `metadata.json`.
  Direct computation repeats the reference-panel pass for every batch, so smaller batches use less memory but take longer.
- In `partitioned-h2`, it sets how many query annotations are loaded at once; one read can span several query files.
  A smaller value loads fewer query values but does not reduce the SNPs or baseline annotations in each fit.

LD-score directories without the `query_batches` manifest come from an older version; regenerate them.

### Fit queries concurrently

With several allocated CPUs, `--workers` fits several complete baseline-plus-query models at once:

```bash
ldsc partitioned-h2 \
  --sumstats-file /path/to/results/trait/trait.parquet \
  --ldscore-dir /path/to/results/partitioned_ldscores \
  --output-dir /path/to/results/partitioned_h2 \
  --workers 4 \
  --query-batch-size 100
```

This loads at most 100 query annotations at a time and runs up to four fits together.
Each worker performs its own filtering, weighting, regression and block jackknife; SNP order, jackknife blocks and the final row order are the same as in a serial run.
Start with the default of one worker and increase it only within your CPU and memory allocation, because every worker needs memory for its own model.
Worker counts, CPU detection and process start-up are described in [parallel execution](../../reference/parallel-execution.md) and [query workers and memory](../../reference/regression-options.md#43-query-workers-and-memory).

### When a query fails

By default, any query error stops the run without publishing new results.
For a large scan in which the successful fits should be kept, add `--continue-on-query-error`:

| Regression command | If a query fails |
| --- | --- |
| Without `--continue-on-query-error` (default) | Collect the per-query errors and fail without publishing new scientific results. |
| With `--continue-on-query-error` | Skip and record the failed query, finish the scan and publish the successful fits. |

Every completed scan writes `diagnostics/query_status.tsv` in the requested order, with columns `query_annotation`, `status`, `stage`, `error_type` and `error_message`.
Status is `success`, `unestimable` (a block jackknife deletion left the model unidentifiable) or `failed`.
A failed query has no row in `partitioned_h2.tsv` and no folder; its absence is not a null association, so keep the full status table when accounting for the number of tests.
`diagnostics/partitioned-h2.log` records each failure's stage, traceback and, for jackknife failures, the affected blocks and SNP support.
Shared input or output failures, interrupts, worker exits and scans with no successful query still stop the run.
The flag does not change filtering, weights, jackknife blocks or the solver, and it is separate from `ldscore --allow-unresolved-genes`, which acts on gene lists before regression.
See [query failures](../../reference/results/partitioned-h2.md#query-failures-and-continuation) and [troubleshooting](../troubleshooting.md#partitioned-h2-a-query-regression-fails).

### Other regression settings

`--count-kind`, `--intercept-h2`, `--chisq-max`, `--num-blocks`, `--summary-sort-by` and `--allow-identity-downgrade` are described in [regression options](../../reference/regression-options.md) and `ldsc partitioned-h2 --help`.

## Run time and memory

A baseline-only fit of 53 annotations took 31 seconds for three traits together, with a peak memory of 3.4 GiB ([performance measurements](../../dev/validation/performance.md#workflow-steps-at-tutorial-scale)); 15 minutes and 8 GB is ample.
With query annotations, each query is a separate fit; for the time of the whole workflow, including the LD scores, see [cell-type enrichment](cell-type-enrichment.md#run-time-and-memory), and for fitting many queries with several workers, see the [regression measurements](../../dev/validation/performance.md#partitioned-heritability-regression).

## Caveats

- Query annotations require explicit baseline annotations.
  The synthetic all-ones `base` annotation is produced only for ordinary unpartitioned LD scores, which serve [`h2`](heritability.md) and [`rg`](genetic-correlation.md), not partitioned heritability.
- `partitioned-h2` needs `ldscore.overlap.parquet`, which `ldscore` writes when there are at least two annotation columns; see [missing overlap matrix](../troubleshooting.md#partitioned-h2-missing-overlap-matrix).
- Existing outputs, including a stale `diagnostics/query_annotations/` tree, stop the run before anything is written; add `--overwrite` only when you intend to replace them.
  See [logs and outputs](../../reference/logs-and-outputs.md).
- Query runs always write the per-query tree; the retired `--write-per-query-results` flag is rejected.
- The total SNP heritability that `partitioned-h2` reports comes from the partitioned model; it estimates the same quantity as [`h2`](heritability.md) but generally differs numerically, because the two fit different models ([SNP heritability from LDSC versus partitioned heritability](../concepts/ldsc-vs-partitioned-h2.md)).
- `prop_h2`, `category_h2_obs` and `enrichment` are regression estimates and can be negative or exceed one when estimates are noisy or annotations overlap.

## Reference

- [Partitioned heritability result columns](../../reference/results/partitioned-h2.md)
- [Regression options](../../reference/regression-options.md)
- [Reference and regression SNPs](../../reference/ldscore-snp-universes.md)
- [Artifact metadata](../../reference/formats/artifact-metadata.md)
- [Input paths](../../reference/input-paths.md)
- [Logs and outputs](../../reference/logs-and-outputs.md)
- [Parallel execution](../../reference/parallel-execution.md)
- [Guided tutorial](../guided-tutorial.md)

For the Python API, see [Python usage](../python-usage.md#partitioned-heritability).
