# Score gene lists with a gene LD-score index

Last updated on: 2026-12-18

A gene LD-score index moves the expensive reference-panel calculation for one baseline, one PLINK reference panel and one gene coordinate catalog into a one-time build.
Later gene-list runs, in indexed mode, assemble exact LD scores from the stored index without rereading the PLINK genotypes or the baseline annotations.
It suits analyses whose gene lists all draw their genes from one fixed gene coordinate catalog, such as all protein-coding genes: on the Longleaf cluster, indexed scoring of 1,000 gene lists took about 8 minutes on one worker, whereas direct scoring of 500 gene lists from the PLINK reference panel took 3.2 hours ([performance measurements](../../dev/validation/performance.md)); the two runs used different revisions and settings, so the ratio is not a matched speedup.

Most analyses do not need an index.
The [gene-list LD scores](gene-list-ld-scores.md) and [cell-type enrichment](cell-type-enrichment.md) workflows compute gene-list LD scores directly from the PLINK reference panel, and this page assumes you know that route.

## When to build an index

| Route | Use when | What you supply |
| --- | --- | --- |
| Direct `ldscore` | You run a few gene-list batches, or need settings that change between runs. | Baseline annotations, a PLINK reference panel, a gene coordinate catalog and the padding, on every run. |
| Indexed `ldscore` | Your gene lists all draw from one fixed gene coordinate catalog, such as all protein-coding genes, with one fixed baseline and PLINK reference panel, and you want fast repeated runs. | A gene LD-score index, built once with `ldsc build-gene-ldscore-index`; it contains the gene coordinate catalog and all scientific settings. |

Both routes write the same kind of self-contained LD-score directory, which `partitioned-h2` reads without the index.
Every scientific setting is fixed when the index is built, so an index pays off only when many runs share those settings.

## Step 1: build the index

```bash
ldsc build-gene-ldscore-index \
  --snp-identifier rsid \
  --genome-build hg19 \
  --baseline-annot-sources "/path/to/baseline/baseline.@.annot.gz" \
  --gene-coordinate-file /path/to/genes/gene-coordinates.hg19.tsv.gz \
  --padding-bp 100000 \
  --gene-exclude-regions mhc \
  --plink-prefix /path/to/plink/1000G.EUR.QC. \
  --ld-wind-cm 1.0 \
  --output-dir /path/to/indexes/baseline_100kb \
  --regr-snps-exclude-regions mhc-and-centromeres
```

The build requires:

- an explicit `--snp-identifier` (any of the four modes) and an explicit `--genome-build hg19` or `hg38`, with no `auto`, inference or liftover;
- exactly one LD window, `--ld-wind-cm`, `--ld-wind-kb` or `--ld-wind-snps`, with no default; LD windows covering a whole chromosome are rejected and there is no `--yes-really`;
- a PLINK reference panel and baseline annotations covering all autosomes 1 to 22; partial builds are not supported, and an R² matrix cannot replace the PLINK reference panel;
- a gene coordinate catalog in the asserted genome build; every row is checked before the build starts, and the whole gene coordinate catalog, including MHC-excluded genes, is stored in the index.

The gene coordinate catalog and gene-list formats are those of direct runs; see [gene lists and coordinate authority](gene-list-ld-scores.md#gene-lists-and-coordinate-authority).

### Settings fixed in the index

The padding and gene exclusion are fixed in the index.
The index defaults are `--padding-bp 0` (gene bodies) and `--gene-exclude-regions mhc`, unlike direct runs, where `--padding-bp` has no default and `--gene-exclude-regions` defaults to `none`.
The example above requests 100 kb padding, which is why its directory is named `baseline_100kb`.
Regression SNPs default to the HapMap3 SNPs minus `mhc-and-centromeres`.
To use your own regression SNPs, add `--regr-snps-file custom_regression_snps.tsv`, a headered table whose required columns depend on the SNP identifier mode (`SNP`, or `CHR` and `POS` in the asserted genome build); `--regr-snps-exclude-regions` still applies afterwards, and `none` keeps every listed SNP.
The file format is in [build one complete index](../../reference/gene-ldscore-index.md#build-one-complete-index).

### How the inputs are combined

- Baseline and PLINK SNPs are matched on the SNP identity of the chosen mode, as in PLINK-based `ldscore`; SNPs found on only one side are dropped and counted, every SNP of a duplicated SNP identity is dropped and listed in `diagnostics/dropped_snps/`, and an empty match fails.
- PLINK supplies the published `CHR`, `POS`, `SNP`, `A1` and `A2`; conflicting coordinates for one rsID, or incompatible alleles at one position, stop the build with the repair table `<index-dir>/.build/baseline_plink_issues.tsv`.
- The baseline LD scores, counts and regression weights are recomputed from the PLINK genotypes; precomputed `.l2.ldscore.gz`, `.M` and `.M_5_50` files distributed beside the baseline annotations are not used, so everything in the index shares one set of samples, filters and LD window.
- Gene intervals do not restrict the baseline LD scores: every retained reference SNP contributes according to its baseline annotation value, whether or not it lies in a gene.
  Do not prefilter the PLINK or baseline inputs to gene regions unless you intend that narrower reference panel.

The matching rules are in [SNP identity contract](../../reference/gene-ldscore-index.md#snp-identity-contract), the baseline recomputation in [baseline-suite component usage](../../reference/gene-ldscore-index.md#baseline-suite-component-usage), and the gene-region caveat in [baseline reference-SNP caveat](../../reference/gene-ldscore-index.md#baseline-reference-snp-caveat).

### Resources

- Keep `--workers 1` until you have profiled memory on your system, because each worker can multiply peak memory.
- Lower `--atom-batch-size` (default 64) or `--snp-batch-size` (default 512) to reduce memory; neither changes the results.
- `--keep-indivs-file` keeps the listed individuals, one IID per row.
- A cM LD window needs informative `.bim` `CM` values or `--genetic-map-hg19-sources` or `--genetic-map-hg38-sources` for the asserted genome build; kb and SNP-count LD windows need no genetic map.
  SNP-count LD windows count SNPs after SNP identity matching, genotype and MAF filtering.

### Follow the build

While the build runs, follow its log in the destination's hidden build directory:

```bash
tail -f /path/to/indexes/baseline_100kb/.build/build-gene-ldscore-index.log
```

The log first reports annotation preparation (`Reading annotation inputs`, then SNP identity checks, then `Annotation preparation complete`) and then each chromosome.
Its final `Finished` or `Failed` line gives the outcome.
Each chromosome worker writes its own log under `.build/chromosome-logs/chrN.log`, which holds that chromosome's detailed records and, if it fails, its full Python traceback.
On success, the closed log moves to `/path/to/indexes/baseline_100kb/diagnostics/build-gene-ldscore-index.log`, the chromosome logs to `diagnostics/chromosome-logs/`, and `.build/` is removed; the build writes nothing outside the destination.
Input checks run before any computation, and failed checks write their repair tables, such as `plink_input_issues.tsv`, under `<index-dir>/.build/`.
If the gene coordinate catalog fails validation, repair it using `<index-dir>/.build/gene_coordinate_catalog_issues.tsv.gz` ([catalog repair](../../reference/results/gene-list-diagnostics.md#gene-coordinate-catalog-repair-and-index-builder-issues)).
Build errors are covered in [troubleshooting](../troubleshooting.md#build-gene-ldscore-index).

### Rebuild or replace an index

One output directory holds one complete, immutable index with a single `index_id`; it cannot be extended with chromosomes or settings, so any change to an input or setting needs a complete rebuild.
The destination stays absent or empty until the whole index is published, and a failed build never leaves a partial index.
Replacing an existing valid index requires `--overwrite`, and the old index stays usable until its replacement has been validated.
A build never resumes from an earlier failed or interrupted attempt.
An index in another format version must be rebuilt.
The directory layout, `index_id` and replacement rules are in [artifact and identity contract](../../reference/gene-ldscore-index.md#artifact-and-identity-contract) and [output preflight, logging and replacement](../../reference/gene-ldscore-index.md#output-preflight-logging-and-replacement).

## Step 2: score gene lists from the index

```bash
ldsc ldscore \
  --query-annot-gene-list-sources "/path/to/gene-lists/*.txt" \
  --output-dir results/ldscores/gene-lists \
  --gene-ldscore-index-dir /path/to/indexes/baseline_100kb
```

The index supplies the gene coordinate catalog, baseline annotations, reference SNPs, genome build, SNP identifier mode, LD window, padding, gene exclusion, regression SNPs, region exclusion, MAF rules, annotation counts and regression weights; its metadata is the record of these settings.
Do not pass any of them: options such as `--baseline-annot-sources`, `--plink-prefix`, `--r2-matrix-dir`, `--snp-identifier`, `--genome-build`, `--ld-wind-*`, `--padding-bp`, `--gene-exclude-regions` or `--regr-snps-file` are rejected in indexed mode, even when they equal the stored value.
Indexed mode accepts `--control-gene-list-file`, `--allow-unresolved-genes`, `--workers`, `--query-batch-size`, `--overwrite` and `--log-level`; the runtime options do not change the stored scientific settings.
A missing or damaged index stops the run; LDSC3 never falls back to direct computation.
The output records the inherited SNP identifier mode, genome build and `index_id`, and the regression commands use it without the index.

Strict and exploratory resolution (`--allow-unresolved-genes`) work as in direct runs; see [strict versus exploratory resolution](gene-list-ld-scores.md#strict-versus-exploratory-resolution).
Indexed runs write the same gene-list diagnostics as direct runs, except that `diagnostics/ldscore.log` has no annotation-preparation steps, because the run reads the prepared index; see [diagnose and curate](gene-list-ld-scores.md#diagnose-and-curate).

### Add a control gene list

```bash
ldsc ldscore \
  --query-annot-gene-list-sources "/path/to/gene-lists/*.txt" \
  --control-gene-list-file /path/to/gene-lists/control-genes.txt \
  --output-dir results/ldscores/gene-lists-with-control \
  --gene-ldscore-index-dir /path/to/indexes/baseline_100kb
```

The control gene list must be one existing file and inherits the index's gene coordinate catalog, genome build, padding and gene exclusion.
It becomes the baseline annotation `gene_control`, as in direct runs; see [optional control gene list](gene-list-ld-scores.md#optional-control-gene-list).

### Query batches and workers

`--query-batch-size` (default 100) sets how many query annotations are assembled together; a smaller value lowers memory and temporary space, but indexed mode then rereads the stored chromosome data for each query batch.
More workers hold more chromosome data in memory at once ([parallel execution](../../reference/parallel-execution.md)).

For indexed scoring of a workload like the one measured on the Longleaf cluster (1,000 gene lists across 22 chromosomes), start with `--workers 8` and a Slurm allocation of `--cpus-per-task=8 --mem=128G`, a provisional starting point rather than an established optimum, while the package default stays at one worker ([performance measurements](../../dev/validation/performance.md)).

## Continue to partitioned heritability

The finished LD-score directory is self-contained: pass it to `ldsc partitioned-h2 --ldscore-dir` exactly as in [continue to partitioned heritability](gene-list-ld-scores.md#continue-to-partitioned-heritability).
Each query result is conditional on the baseline annotations stored in the index and on `gene_control` when present.

## Reference

- [Gene LD-score index reference](../../reference/gene-ldscore-index.md) and [its mathematics](../../reference/methods/gene-ldscore-index-math.md)
- [Gene lists](../../reference/formats/gene-lists.md) and [gene-list diagnostics](../../reference/results/gene-list-diagnostics.md)
- [Troubleshooting `build-gene-ldscore-index`](../troubleshooting.md#build-gene-ldscore-index)

For the Python API, see [Python usage](../python-usage.md#gene-ld-score-index).
