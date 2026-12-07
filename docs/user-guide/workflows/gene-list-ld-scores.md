# Calculate LD scores from gene lists

Last updated on: 2026-12-07

Use gene-list mode to turn pathway, expression, proteomic, GO or other gene lists into query annotations for partitioned heritability, estimated with stratified LD score regression (S-LDSC; Finucane et al. 2015).
LDSC3 resolves each gene list against one gene coordinate catalog, marks the SNPs inside the listed genes' intervals, and writes an ordinary, self-contained LD-score directory that `partitioned-h2` reads.

This page computes the LD scores directly from baseline annotations and a PLINK reference panel, and every general `ldscore` option and output is described in [Calculate LD scores](ld-scores.md).
When every gene list draws its genes from one fixed gene coordinate catalog, such as all protein-coding genes, a [gene LD-score index](gene-ldscore-index.md) built once for that catalog, baseline and PLINK reference panel gives much faster runs that skip the PLINK genotypes.

## Gene lists and coordinate authority

### Gene coordinate catalog

The gene coordinate catalog is a headered TSV or `.tsv.gz` file with these six columns in any order:

```tsv
gene_id	gene_name	chrom	start	end	genome_build
GENE001	GENEA	1	100001	110000	hg19
GENE002	GENEB	2	200001	220000	hg19
```

The coordinates above are fictional.

- `start` and `end` are one-based and inclusive, so these are not BED coordinates.
- `gene_id` values must be unique; `gene_name` may be blank but the column is required.
- `chrom` is an autosome, written `1` or `chr1`.
- Every row declares the same genome build, `hg19`/`GRCh37` or `hg38`/`GRCh38`.
- Extra columns are ignored.

Build the gene coordinate catalog from one authoritative gene annotation release in one genome build: LDSC3 cannot detect rows that silently mix genome builds.
It defines the entire set of genes a gene list can name, and no gene coordinate catalog is packaged with LDSC3.
`ldscore` reads it from `--gene-coordinate-file`.
The full contract is in [gene coordinate catalog](../../reference/formats/gene-lists.md#gene-coordinate-catalog).

### Gene lists

Each gene list is a headerless text file, plain or gzip, with one identifier per line; for example, `pathway_A.txt` selecting both genes above:

```text
GENE001
GENE002
```

- Each identifier must exactly match a `gene_id` or an unambiguous `gene_name`; prefer gene IDs, because names can be shared.
- Matching is case-sensitive, Ensembl version suffixes are not removed and synonyms are not inferred.
- Blank lines are ignored and surrounding whitespace is removed; there is no comment syntax, so `#TP53` is read as an identifier, and extra tab-separated fields make the line malformed.
- An identifier repeated in one file, or two names of the same gene, selects that gene once.
- The file name becomes the query annotation name after removing a final `.gz` and then one final `.txt`, `.tsv` or `.list`: `pathway_A.txt.gz` becomes `pathway_A`.
  Query names must be unique and must not equal a baseline column, a SNP metadata name such as `SNP` or `CHR`, or `gene_control`.

Pass gene lists with `--query-annot-gene-list-sources` as exact paths or quoted `*` patterns such as `"/path/to/gene-lists/*.txt"`; `@` is not expanded.
The full parsing rules are in [gene-list source format](../../reference/formats/gene-lists.md#gene-list-source-format).

## Compute gene-list LD scores

```bash
ldsc ldscore \
  --snp-identifier rsid \
  --genome-build hg19 \
  --baseline-annot-sources "/path/to/baseline/baseline.@.annot.gz" \
  --query-annot-gene-list-sources "/path/to/gene-lists/*.txt" \
  --padding-bp 100000 \
  --gene-coordinate-file /path/to/genes/gene-coordinates.hg19.tsv.gz \
  --gene-exclude-regions mhc \
  --plink-prefix /path/to/plink/1000G.EUR.QC. \
  --ld-wind-cm 1.0 \
  --output-dir results/ldscores/gene-lists
```

- `--padding-bp` is required and must be chosen deliberately: `0` uses the gene bodies, and a positive value adds that many base pairs on both sides of each gene.
- `--gene-exclude-regions mhc` removes genes whose unpadded interval overlaps the MHC, before padding; the default is `none`.
  This gene exclusion is recorded in the diagnostics and is separate from `--regr-snps-exclude-regions`, which removes regression SNPs.
- `--genome-build` defaults to `auto` for gene-list runs, and the gene coordinate catalog's declared genome build must agree with the baseline annotations and reference panel; there is no liftover.
- Every selected gene must lie on a chromosome covered by both the baseline annotations and the reference panel; a gene list is never truncated to fit, and an uncovered gene fails the whole batch ([chromosome scope](../../reference/formats/gene-lists.md#direct-query-chromosome-scope)).

## Optional control gene list

When your gene lists were selected from a specific set of genes, such as the genes measured by an assay, add that set as one control gene list:

```bash
ldsc ldscore \
  --snp-identifier rsid \
  --genome-build hg19 \
  --baseline-annot-sources "/path/to/baseline/baseline.@.annot.gz" \
  --query-annot-gene-list-sources "/path/to/gene-lists/*.txt" \
  --padding-bp 100000 \
  --gene-coordinate-file /path/to/genes/gene-coordinates.hg19.tsv.gz \
  --gene-exclude-regions mhc \
  --plink-prefix /path/to/plink/1000G.EUR.QC. \
  --ld-wind-cm 1.0 \
  --control-gene-list-file /path/to/gene-lists/control-genes.txt \
  --output-dir results/ldscores/gene-lists-with-control
```

The control gene list uses the gene-list file format but must be one exact file, not a pattern.
It becomes the baseline annotation `gene_control`, using the same gene coordinate catalog, gene exclusion and padding as the query annotations, so each query result is conditional on it.
A requested control gene list is never dropped silently: no resolved genes, no annotation SNPs or LD scores without variation stop the run.
Without this option, no control is added.

## Strict versus exploratory resolution

Strict resolution is the default and suits final analyses.
LDSC3 checks every gene list and the control gene list together, and any unresolved or ambiguous identifier stops the run before the LD-score calculation, with the whole batch reported.

For a preliminary screen of hundreds of pathways, add `--allow-unresolved-genes`, which takes no value.
The run then uses only the resolved genes, records the resolved and total counts, and skips unusable query annotations without failing the usable ones.
Because this changes the submitted gene lists, the console, the result metadata, the audit and the summary all record it, and the command prints a short notice when genes have no SNP support or query annotations were skipped.
It does not relax malformed inputs, chromosome coverage or the checks on a control gene list.
See [strict and exploratory resolution](../../reference/formats/gene-lists.md#strict-and-exploratory-resolution).

## Diagnose and curate

1. Open `diagnostics/gene_list_resolution_summary.tsv` to find the affected gene lists, including the control gene list.
2. Filter `diagnostics/gene_list_audit.tsv.gz` to the rejected rows of that gene list.
3. Fix your gene list first: replace ambiguous names with gene IDs, correct or remove unmatched values, and remove malformed or duplicate rows.
4. Rerun with `--overwrite` and compare the audit.
5. Change or rebuild the gene coordinate catalog only when its line-level evidence shows a defect in how it was produced.

After the identifiers are resolved, `diagnostics/query_annotation_status.tsv` records query annotations skipped for having no SNPs or no LD-score variation.
Genes without SNP support and genes removed by the MHC exclusion are recorded in the audit but are not unresolved identifiers.
`diagnostics/ldscore.log` summarizes intentional MHC exclusions on one INFO line per gene list and role, and logs the annotation-preparation steps ([annotation preparation](../../reference/logs-and-outputs.md#annotation-preparation)).
Every column, reason and repair step is in [gene-list diagnostics and repair](../../reference/results/gene-list-diagnostics.md), and common failures are in [troubleshooting](../troubleshooting.md#ldscore-gene-list-preflight-stopped-or-a-focal-query-is-missing).

## Continue to partitioned heritability

```bash
ldsc partitioned-h2 \
  --sumstats-file /path/to/trait/sumstats.parquet \
  --ldscore-dir results/ldscores/gene-lists \
  --output-dir results/partitioned-h2/trait
```

Each query result is conditional on the baseline annotations and on `gene_control` when present.
A query annotation missing from the output is a workflow status, not evidence of a biological null; check `diagnostics/query_annotation_status.tsv` before the regression.
Regression failures are handled separately from gene resolution: `--continue-on-query-error` in `partitioned-h2` skips query annotations whose regression fails, whereas `--allow-unresolved-genes` in `ldscore` concerns identifiers.
The regression options, result files and plots are covered in [Partitioned heritability](partitioned-heritability.md), [query failures and continuation](../../reference/results/partitioned-h2.md#query-failures-and-continuation) and [plotting](plotting.md).

## Many gene lists

For 1,000 pathways, `partitioned-h2` tests each pathway separately against the same baseline annotations.
`--query-batch-size` (default 100) sets how many query annotations `ldscore` computes together.
A smaller value lowers memory, but `ldscore` then repeats the reference-panel pass for each query batch.
More workers hold more chromosome data in memory at once ([parallel execution](../../reference/parallel-execution.md)).
The baseline and overlap files are shared, and each query batch writes its own query file; the batch widths of `ldscore` and `partitioned-h2` may differ.
Memory and query batches are covered further in [Calculate LD scores](ld-scores.md#many-query-annotations-and-workers).

For the Python API, see [Python usage](../python-usage.md#gene-list-ld-scores).
