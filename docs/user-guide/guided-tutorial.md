# Guided tutorial

Last updated on: 2026-12-18

This tutorial runs one complete analysis with LDSC3, from raw summary statistics to SNP heritability, genetic correlation and partitioned heritability.
It follows the main path only; each section links to the workflow page that covers the options, outputs and caveats in full.

## What you will run

| Stage | Command | Result |
| --- | --- | --- |
| Munge summary statistics for three traits | `ldsc munge-sumstats` | `sumstats_processed/<trait>/<trait>.parquet` |
| Analysis 1: SNP heritability | `ldsc ldscore`, then `ldsc h2` | `h2/mdd2025/h2.tsv` |
| Analysis 2: genetic correlation | `ldsc rg` | `rg/mdd2025_scz2022_adhd2019/rg.tsv` |
| Analysis 3: partitioned heritability (cell-type enrichment) | `ldsc ldscore` with query annotations, then `ldsc partitioned-h2` | `partitioned-h2/mdd2025/partitioned_h2.tsv` |

Analyses 1 and 2 share the same unpartitioned LD scores.
Analysis 3 computes its own LD scores with baseline and query annotations.

Measured run time and peak memory of each stage, with the 1000 Genomes Phase 3 EUR PLINK reference panel on one CPU core, and a suggested starting Slurm request of about twice those values ([performance measurements](../dev/validation/performance.md#workflow-steps-at-tutorial-scale)):

| Stage | Measured | Suggested request |
| --- | --- | --- |
| Munge summary statistics, three traits | 2 min, 1.3 GiB | 15 min, 4 GB |
| Unpartitioned LD scores | 31 min, 2.1 GiB; with `--workers 8`, 7 min, 8.4 GiB | 1 h, 4 GB; with `--workers 8`, 30 min, 16 GB |
| `h2` or `rg` | under 1 min, 2.1 GiB | 15 min, 4 GB |
| Baseline-plus-query LD scores and `partitioned-h2` | 48 min, 2.7 GiB (10 gene lists as query annotations) | 2 h, 8 GB |

## Before you begin

Install LDSC3 as described in [installation](installation.md), then activate the environment:

```bash
conda activate ldsc3
```

The example studies the trait `mdd2025`, with `scz2022` and `adhd2019` added for genetic correlation.
It uses 1000 Genomes Phase 3 as the reference panel, the baseline v1.2 annotations (`baseline.<chrom>.annot.gz`) as the baseline annotations, and four BED files (`Hippocampus_PP1.bed`, `Cerebellum_PC16.bed`, `Cerebellum_PP3.bed` and `Cerebellum_PP1.bed`) as the query annotations.
LDSC3 does not ship these files; replace each `/path/to/...` below with the location of your own copy.
The reference panel is the PLINK reference panel, one `.bed`/`.bim`/`.fam` set per chromosome named `1000G.EUR.QC.<chrom>`.

The commands are written for Bash; the munging loop below does not work in zsh, the default shell on macOS, so type `bash` first to start a Bash session there.
Run every command below in one Bash session, starting with these variables:

```bash
OUTPUT_ROOT="/path/to/tutorial_output"

# PLINK reference panel from 1000 Genomes Phase 3 EUR (hg19); the prefix ends before the chromosome number.
PLINK_PREFIX="/path/to/1000G_EUR_Phase3_plink/1000G.EUR.QC."
```

The tutorial uses two settings throughout:

- the SNP identifier mode `chr_pos`, which identifies a SNP by chromosome and position without alleles (the package default is `chr_pos_allele_aware`);
  if every input carries rsIDs, `--snp-identifier rsid` is an alternative that matches SNPs by rsID instead;
- the genome build hg19 for every coordinate input.

Every input you combine must use the same SNP identifier mode and genome build; see [SNP identity and genome build](concepts/snp-identity-and-genome-build.md).

A few conventions apply to every command:

- Quote path tokens such as globs and `@` chromosome suites so the shell passes them to LDSC3 unchanged; see [input paths](../reference/input-paths.md#pattern-support-in-command-help).
- Each command creates its `--output-dir` if needed and refuses to write into a directory that already holds that command's outputs, including the log of a failed run; to rerun a step into the same directory, add `--overwrite`, which replaces that command's earlier outputs there.
- Each command writes its log under `diagnostics/` in its output directory.
- By default, the regression SNPs are the HapMap3 SNPs outside the MHC and centromere regions, and munging keeps only HapMap3 SNPs; the exact filters behind each SNP set are in [how each SNP set is formed](../reference/ldscore-snp-universes.md#how-each-snp-set-is-formed).

## Munge summary statistics

**Goal:** convert raw summary statistics into munged summary statistics, the input of every regression command.

Munge all three traits once:

```bash
TRAIT_NAMES=("mdd2025" "scz2022" "adhd2019")
RAW_SUMSTATS_FILES=(
  "/path/to/mdd2025_raw_sumstats.tsv"
  "/path/to/scz2022_raw_sumstats.tsv"
  "/path/to/adhd2019_raw_sumstats.tsv"
)

for i in "${!TRAIT_NAMES[@]}"; do
  ldsc munge-sumstats \
    --snp-identifier chr_pos \
    --source-genome-build "auto" \
    --output-genome-build "hg19" \
    --raw-sumstats-file "${RAW_SUMSTATS_FILES[$i]}" \
    --trait-name "${TRAIT_NAMES[$i]}" \
    --output-dir "${OUTPUT_ROOT}/sumstats_processed/${TRAIT_NAMES[$i]}"
done
```

LDSC3 infers the file format, common column names and the source genome build.
Before the real run, add `--infer-only` to one command to preview the inferred columns and get a suggested command; it writes nothing.
If the source and output builds differ, munging lifts the positions over to the output build.
See [munge summary statistics](workflows/munge-sumstats.md) for column flags, liftover and the run summary.

Each trait's output directory contains:

```text
sumstats_processed/
    mdd2025/
        mdd2025.parquet
        diagnostics/
            sumstats.log
            dropped_snps/
                dropped.tsv.gz
```

## Analysis 1: SNP heritability

**Goal:** compute LD scores from the reference panel, then estimate the SNP heritability of `mdd2025`.

**Starting here?** Run [Before you begin](#before-you-begin) and munge `mdd2025` in [Munge summary statistics](#munge-summary-statistics) first.

### Step 1: compute unpartitioned LD scores

```bash
LDSCORE_DIR="${OUTPUT_ROOT}/unpartitioned_ldscore"

ldsc ldscore \
  --snp-identifier chr_pos \
  --genome-build hg19 \
  --plink-prefix "${PLINK_PREFIX}" \
  --ld-wind-cm 1.0 \
  --output-dir "${LDSCORE_DIR}"
```

Without annotations, `ldscore` computes LD scores for one all-ones annotation named `base`.

```text
unpartitioned_ldscore/
    metadata.json
    ldscore.baseline.parquet
    diagnostics/
        ldscore.log
```

Pass this whole LD-score directory to the regression commands.
See [calculate LD scores](workflows/ld-scores.md) for LD windows, reference-panel options and memory.

### Step 2: estimate SNP heritability

```bash
TRAIT_NAME="mdd2025"
H2_OUTPUT_DIR="${OUTPUT_ROOT}/h2/${TRAIT_NAME}"

ldsc h2 \
  --sumstats-file "${OUTPUT_ROOT}/sumstats_processed/${TRAIT_NAME}/${TRAIT_NAME}.parquet" \
  --ldscore-dir "${LDSCORE_DIR}" \
  --output-dir "${H2_OUTPUT_DIR}"
```

```text
h2/mdd2025/
    h2.tsv
    diagnostics/
        ld_score_regression_bins.tsv
        metadata.json
        h2.log
```

`h2.tsv` has one row.
Read `total_h2_obs` and `total_h2_obs_se`, the SNP heritability on the observed scale and its block-jackknife standard error.
`intercept` measures confounding, and `ratio` is the share of the inflation of mean $\chi^2$ above 1 that the intercept accounts for.
For example, `mdd2025` fitted by LDSC3 revision `31becac9`, with LD scores computed from the PLINK reference panel, gave (selected columns, rounded):

```text
trait_name  total_h2_obs  total_h2_obs_se  intercept  mean_chisq  ratio
mdd2025     0.0244        0.0009           1.150      1.991       0.151
```

The intercept is above 1, but the ratio attributes only about 15% of the inflation of mean $\chi^2$ to it; the rest is attributed to polygenic signal.

To draw the binned diagnostic plot, run `ldsc plot --result-dir "${H2_OUTPUT_DIR}"`.
For the same `mdd2025` fit it looks like this; mean $\chi^2$ rises with LD score along the fitted line:

![Binned LD score regression diagnostic for mdd2025](../assets/examples/mdd2025-ld-score-regression.png)

For a binary trait, `ldsc convert-h2-scale` reports the result on the liability scale without refitting.
See [estimate SNP heritability](workflows/heritability.md) for every column, a [full reading of this example](workflows/heritability.md#example-reading-an-h2-result), the liability scale and the options.

## Analysis 2: genetic correlation

**Goal:** estimate the genetic correlation between every pair of the three traits.

**Starting here?** Run [Before you begin](#before-you-begin), munge all three traits in [Munge summary statistics](#munge-summary-statistics), and compute the LD scores in [Analysis 1, Step 1](#step-1-compute-unpartitioned-ld-scores).

```bash
LDSCORE_DIR="${OUTPUT_ROOT}/unpartitioned_ldscore"
RG_OUTPUT_DIR="${OUTPUT_ROOT}/rg/mdd2025_scz2022_adhd2019"

ldsc rg \
  --sumstats-sources \
    "${OUTPUT_ROOT}/sumstats_processed/mdd2025/mdd2025.parquet" \
    "${OUTPUT_ROOT}/sumstats_processed/scz2022/scz2022.parquet" \
    "${OUTPUT_ROOT}/sumstats_processed/adhd2019/adhd2019.parquet" \
  --ldscore-dir "${LDSCORE_DIR}" \
  --output-dir "${RG_OUTPUT_DIR}"
```

`rg` fits every pair of the listed traits.

```text
rg/mdd2025_scz2022_adhd2019/
    rg.tsv
    rg_full.tsv
    h2_per_trait.tsv
    diagnostics/
        metadata.json
        rg.log
```

`rg.tsv` has one row per pair.
Read `rg`, the genetic correlation, with its block-jackknife standard error `rg_se` and its nominal two-sided `p`.
`h2_per_trait.tsv` holds each trait's SNP heritability from the same run.
For these three traits, a run with LDSC3 revision `31becac9` gave (rounded):

```text
trait_1  trait_2   n_snps_used  rg     rg_se  p        note
scz2022  mdd2025   1003573      0.365  0.020  1.9e-71
scz2022  adhd2019  1004294      0.161  0.034  2.7e-06
mdd2025  adhd2019   950255      0.543  0.031  1.3e-70
```

All three pairs are positively correlated, most strongly `mdd2025` with `adhd2019`, and every `p` is far below 0.05/3, a Bonferroni threshold for the three pairs.

To draw a heatmap of the genetic correlations, with each trait's observed-scale SNP heritability on the diagonal, run `ldsc plot --result-dir "${RG_OUTPUT_DIR}"`; it writes `plots/rg_heatmap.png` inside the `rg` result directory:

![Genetic-correlation heatmap of scz2022, mdd2025 and adhd2019](../assets/examples/rg-heatmap.png)

The diagonal values are on the observed scale, so they cannot be compared across case-control traits with different case fractions.
See [estimate genetic correlation](workflows/genetic-correlation.md) for the anchor-trait design and failed pairs, and [plotting](workflows/plotting.md) for how to read the figure.

## Analysis 3: partitioned heritability (cell-type enrichment)

**Goal:** test whether each query annotation adds SNP heritability for `mdd2025` beyond the baseline annotations.

The method is stratified LD score regression (S-LDSC; Finucane et al. 2015): each query annotation is fitted in its own model together with the same baseline annotations.

**Starting here?** Run [Before you begin](#before-you-begin) and munge `mdd2025` in [Munge summary statistics](#munge-summary-statistics) first.
This analysis does not use the LD scores from Analysis 1.

### Step 1: compute LD scores with baseline and query annotations

`ldsc ldscore` reads BED files directly, so no separate annotation step is needed.
Each query BED file defines one query annotation: a SNP belongs to it when its position falls in one of the file's intervals.
A BED file is plain text with no header and at least three tab-separated columns, chromosome, start and end, in zero-based half-open coordinates in the same genome build as the other inputs (hg19 here); extra columns are ignored:

```text
chr1	1000000	1250000
chr1	3400000	3420000
chr2	500000	620000
```

Lines on chromosomes X, Y, M and MT, such as `chrX`, are skipped and counted, because LD scores use autosomes 1–22 only.
See [BED intervals](../reference/formats/bed-intervals.md) for the full format.

Put the query BED files in one directory and select them with a quoted glob, so that one command handles many files.
Each file becomes its own query annotation and is tested separately against the baseline annotations:

```bash
BASELINE_ANNOT_SOURCES="/path/to/baseline_v1.2/baseline.@.annot.gz"
QUERY_BED_SOURCES="/path/to/query_beds/*.bed"
PARTITIONED_LDSCORE_DIR="${OUTPUT_ROOT}/partitioned_ldscore"

ldsc ldscore \
  --snp-identifier chr_pos \
  --genome-build "hg19" \
  --baseline-annot-sources "${BASELINE_ANNOT_SOURCES}" \
  --query-annot-bed-sources "${QUERY_BED_SOURCES}" \
  --plink-prefix "${PLINK_PREFIX}" \
  --ld-wind-cm 1.0 \
  --output-dir "${PARTITIONED_LDSCORE_DIR}"
```

These LD scores can be reused for any trait.

```text
partitioned_ldscore/
    metadata.json
    ldscore.baseline.parquet
    ldscore.query.parquet
    ldscore.overlap.parquet
    diagnostics/
        ldscore.log
        query_annotation_status.tsv
```

`diagnostics/query_annotation_status.tsv` records whether each query annotation was kept or skipped.
With more than 100 query annotations, the query LD scores are split into numbered files; see [many query annotations and workers](workflows/ld-scores.md#many-query-annotations-and-workers).

#### Gene lists as query annotations

Query annotations can also be gene lists, each tested as a separate query.
A gene list is a plain-text file with no header and one gene identifier per line; for example, `pathway_A.txt`:

```text
GENE001
GENE002
```

Each identifier must match a `gene_id` or an unambiguous `gene_name` in the gene coordinate catalog described next; prefer gene IDs, such as Ensembl gene IDs, because gene names can be shared.
The file name without `.txt` becomes the query annotation name, here `pathway_A`.

The gene coordinate catalog, which you supply, gives each gene's interval.
It is a TSV file with a header and these six columns, in any order:

```tsv
gene_id	gene_name	chrom	start	end	genome_build
GENE001	GENEA	1	100001	110000	hg19
GENE002	GENEB	2	200001	220000	hg19
```

The genes and coordinates above are fictional.
Unlike BED intervals, `start` and `end` are one-based and inclusive, so the first row covers the one-based positions 100,001 to 110,000.
Every row declares the same genome build, which must match the other inputs (hg19 here).

LDSC3 turns each listed gene into its catalog interval, padded on each side; the command differs from the BED version only in its query options:

```bash
QUERY_GENE_LIST_SOURCES="/path/to/gene_lists/*.txt"
GENE_COORDINATE_FILE="/path/to/gene-coordinates.hg19.tsv"

ldsc ldscore \
  --snp-identifier chr_pos \
  --genome-build "hg19" \
  --baseline-annot-sources "${BASELINE_ANNOT_SOURCES}" \
  --query-annot-gene-list-sources "${QUERY_GENE_LIST_SOURCES}" \
  --gene-coordinate-file "${GENE_COORDINATE_FILE}" \
  --padding-bp 100000 \
  --plink-prefix "${PLINK_PREFIX}" \
  --ld-wind-cm 1.0 \
  --output-dir "${PARTITIONED_LDSCORE_DIR}"
```

`--padding-bp 100000` adds 100 kb on each side of every gene.
See [cell-type enrichment](workflows/cell-type-enrichment.md#route-b-one-gene-list-per-cell-type) for the full gene-list route, and [gene lists](../reference/formats/gene-lists.md) for the file formats.

### Step 2: estimate partitioned heritability

```bash
TRAIT_NAME="mdd2025"
PARTITIONED_H2_OUTPUT_DIR="${OUTPUT_ROOT}/partitioned-h2/${TRAIT_NAME}"

ldsc partitioned-h2 \
  --sumstats-file "${OUTPUT_ROOT}/sumstats_processed/${TRAIT_NAME}/${TRAIT_NAME}.parquet" \
  --ldscore-dir "${PARTITIONED_LDSCORE_DIR}" \
  --output-dir "${PARTITIONED_H2_OUTPUT_DIR}"
```

```text
partitioned-h2/mdd2025/
    partitioned_h2.tsv
    diagnostics/
        metadata.json
        partitioned-h2.log
        query_status.tsv
        query_annotations/
            manifest.tsv
            0001_<query-annotation-name>/
                partitioned_h2.tsv
                partitioned_h2_full.tsv
                coefficient_delete_values.parquet
                metadata.json
```

`partitioned_h2.tsv` has one row per query annotation, sorted from the smallest to the largest `coefficient_p`.
Read `coefficient`, the query annotation's per-SNP heritability conditional on the baseline, and its one-sided `coefficient_p`, which tests whether the query adds heritability.
Prefer `coefficient_p` over `enrichment` for query annotations, because enrichment is confounded by overlap with enriched baseline annotations.
Each query's complete baseline-plus-query fit is under `diagnostics/query_annotations/`; the `query_result_dir` column points to it.

For example, a run of `mdd2025` with LDSC3 revision `31becac9` that used 10 gene lists as query annotations in place of the BED files began (selected columns, rounded, with `category` moved last):

```text
enrichment  coefficient_p  category
2.06        5.9e-07        wes__implicated-in-neurodevelopmental-disorders-2022-fdr-0-001__gs17930
2.10        0.013          wes__implicated-in-autism-2022-fdr-0-001__gs17928
1.92        0.019          wes__implicated-in-schizophrenia-2026-fdr-0-05__gs17931
```

The three gene lists have similar enrichment, but only the first has strong evidence of adding heritability beyond the baseline; it alone stays below 0.005, a Bonferroni threshold for the 10 queries.

To plot the evidence for every query, run `ldsc plot --result-dir "${PARTITIONED_H2_OUTPUT_DIR}"`; it writes `plots/cell_type_query_pvalues.png` inside the result directory.
For the same run it shows each gene list's $-\log_{10}$ `coefficient_p`, without a multiple-testing correction:

![Query annotation evidence for mdd2025 and 10 gene lists: the neurodevelopmental-disorder gene list stands far to the right of the other nine](../assets/examples/mdd2025-query-evidence.png)

The [partitioned heritability examples](workflows/partitioned-heritability.md#example-baseline-only) read this table, a baseline-only table and both figures in full.

By default, any failed query stops the run without publishing results; `--continue-on-query-error` keeps the successful queries.
Keep the whole result directory together when you move it.
See [partitioned heritability](workflows/partitioned-heritability.md) for every output, concurrent fitting and query failures.

## Next steps

- Build reusable annotation files from BED files or gene lists: [annotations](workflows/annotations.md).
- Score many gene lists: [gene-list LD scores](workflows/gene-list-ld-scores.md) and [cell-type enrichment](workflows/cell-type-enrichment.md).
- Use precomputed alternatives to the PLINK reference panel for special uses: [R² matrices](workflows/r2-matrices.md) and [gene LD-score index](workflows/gene-ldscore-index.md).
- Analyze a continuous annotation by quantile: [continuous annotations](workflows/continuous-annotations.md).
- Report a binary trait on the liability scale: [liability scale](workflows/liability-scale.md).
- Plot any saved result: [plotting](workflows/plotting.md).
- Use legacy LDSC files: legacy munged `.sumstats.gz` files go directly to `h2`, `rg` and `partitioned-h2`, and legacy LD-score files need `ldsc convert-legacy-ldscores` first; see [migrating from legacy LDSC](workflows/migrating-from-legacy-ldsc.md).
- Find reference panels and baseline annotations: [reference data](reference-data.md).
