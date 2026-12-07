# User Guide

Last updated on: 2026-12-07

This guide is for scientists running analyses with LDSC3.
It explains what each analysis does, which inputs it needs, how to run it from the command line, and how to read the results.
Exact option lists, file formats and result columns are in the [reference](../reference/index.md).

## Start here

1. [Installation](installation.md): set up the package and its conda environment.
2. [Guided tutorial](guided-tutorial.md): one end-to-end analysis, from raw summary statistics to SNP heritability, genetic correlation and partitioned heritability.
3. [SNP identity and genome build](concepts/snp-identity-and-genome-build.md) and [inputs and outputs](concepts/inputs-and-outputs.md): the two conventions every command shares.
4. [Reference data](reference-data.md): which reference panels, baseline annotations and maps you need.

## Workflows

| Task | Page |
| --- | --- |
| Prepare GWAS summary statistics | [Munge summary statistics](workflows/munge-sumstats.md) |
| Compute LD scores | [LD scores](workflows/ld-scores.md), [gene-list LD scores](workflows/gene-list-ld-scores.md) |
| Make annotation files from BED files or gene lists | [Annotations](workflows/annotations.md) |
| Estimate SNP heritability | [SNP heritability](workflows/heritability.md) |
| Estimate genetic correlation | [Genetic correlation](workflows/genetic-correlation.md) |
| Partition heritability across annotations | [Partitioned heritability](workflows/partitioned-heritability.md) |
| Test cell types or gene sets for enrichment | [Cell-type enrichment](workflows/cell-type-enrichment.md) |
| Analyze continuous annotations by quantile | [Continuous annotations](workflows/continuous-annotations.md) |
| Report binary traits on the liability scale | [Liability scale](workflows/liability-scale.md) |
| Plot a saved result | [Plotting](workflows/plotting.md) |
| Inspect Parquet and NPZ files | [Inspect artifacts](workflows/inspect-artifacts.md) |
| Move from legacy LDSC | [Migrating from legacy LDSC](workflows/migrating-from-legacy-ldsc.md) |

All Python API usage is collected in [Python usage](python-usage.md); the workflow pages show the command line.

## Specialized workflows

The workflows above compute LD scores directly from a PLINK reference panel, which suits most analyses.
These pages cover two precomputed alternatives for special uses:

| Task | Page |
| --- | --- |
| Look up LD between SNP pairs, or reuse stored pairwise R² instead of PLINK genotypes | [R² matrices](workflows/r2-matrices.md) |
| Score gene lists drawn from one fixed gene coordinate catalog, such as all protein-coding genes, faster than from PLINK genotypes | [Gene LD-score index](workflows/gene-ldscore-index.md) |

## Concepts

- [SNP identity and genome build](concepts/snp-identity-and-genome-build.md)
- [Inputs and outputs](concepts/inputs-and-outputs.md)
- [Allele orientation](concepts/allele-orientation.md): what `A1` means in each file and how missing alleles are handled
- [SNP heritability from LDSC versus partitioned heritability](concepts/ldsc-vs-partitioned-h2.md)
- [Glossary](../dev/DOCS_VOCABULARY.md): the meaning of each term used in these pages

## When something goes wrong

Error messages point to the matching section of [troubleshooting](troubleshooting.md), which lists likely causes, how to check each, and remedies.

```{toctree}
:hidden:
:caption: Start here

installation
guided-tutorial
reference-data
```

```{toctree}
:hidden:
:caption: Workflows

workflows/munge-sumstats
workflows/ld-scores
workflows/gene-list-ld-scores
workflows/annotations
workflows/heritability
workflows/genetic-correlation
workflows/partitioned-heritability
workflows/cell-type-enrichment
workflows/continuous-annotations
workflows/liability-scale
workflows/plotting
workflows/inspect-artifacts
workflows/migrating-from-legacy-ldsc
```

```{toctree}
:hidden:
:caption: Specialized workflows

workflows/r2-matrices
workflows/gene-ldscore-index
```

```{toctree}
:hidden:
:caption: Python and concepts

python-usage
concepts/snp-identity-and-genome-build
concepts/inputs-and-outputs
concepts/allele-orientation
concepts/ldsc-vs-partitioned-h2
concepts/partitioned-h2-math
troubleshooting
```
