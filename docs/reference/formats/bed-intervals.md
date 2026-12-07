# BED Input Format

Last updated on: 2026-12-07

Gene-list queries use the same interval projection and padding semantics after
resolution; see [gene-lists.md](gene-lists.md).

This document defines the package contract for text BED interval inputs. It
applies to user-supplied query annotation BEDs:

- `--query-annot-bed-sources`
- `AnnotationBuildConfig(query_annot_bed_sources=...)`
- `AnnotationBuilder.run(..., output_dir=...)` with BED sources configured
- `run_annotate(...)`

This contract does not apply to PLINK binary `.bed` genotype files. PLINK
inputs are accepted through `plink_prefix` / `--plink-prefix` and must be part
of a complete `.bed/.bim/.fam` trio.

## Standard BED

Text BED inputs must use BED3 or wider format:

```text
chrom  start  end  [optional extra columns...]
```

The first three fields are required:

| Field | Meaning | Requirement |
| --- | --- | --- |
| `chrom` | Chromosome label | 1–22, X, Y, M or MT, with or without `chr` prefix, for example `1`, `chr1`, `X`, or `chrX`. `ldscore` skips lines on X, Y, M and MT; see [lines on chromosomes X, Y, M and MT](#lines-on-chromosomes-x-y-m-and-mt). |
| `start` | Interval start | Integer, 0-based, inclusive. |
| `end` | Interval end | Integer, 0-based, exclusive. Must be greater than `start`. |

All intervals are interpreted as 0-based half-open intervals: `[start, end)`.
For a 1-based SNP position `p`, the corresponding BED coordinate is `p - 1`;
the SNP overlaps an interval when `start <= p - 1 < end`.

Extra columns are allowed.
LDSC3 uses only interval membership and ignores extra BED columns during annotation projection.

## Lines on chromosomes X, Y, M and MT

`ldscore`, from the command line or Python, validates every BED line and then skips the lines on chromosomes X, Y, M and MT instead of stopping.
LD scores and the regression use autosomes 1–22 only, so these intervals overlap no reference SNP, and skipping them gives the same LD scores as deleting the lines.
Each query's number of skipped lines is in the `n_non_autosomal_lines` column of `diagnostics/query_annotation_status.tsv`, and a successful command-line run prints one `WARNING` that names the affected queries.
A BED file whose lines are all on these chromosomes has no intervals left, so its query is skipped with reason `empty_input`.
Lines on other contigs, such as `chrUn_gl000220` or `chr6_ssto_hap7`, are not skipped: they fail as malformed input, because an unrecognized chromosome label can mean that the file is not BED.

`annotate` and `AnnotationBuilder` keep these lines, because an annotation SNP grid can hold rows on X, Y, M or MT and the intervals mark them; their `n_non_autosomal_lines` is blank.

## Skipped Lines

BED readers should ignore non-interval lines before validating data rows:

- blank lines
- comment lines whose first non-whitespace character is `#`
- UCSC `track ...` lines
- UCSC `browser ...` lines
- one optional leading header row whose first three fields are, ignoring case:
  - `chrom start end`
  - `chrom chromStart chromEnd`

The optional `chrom start end` or `chrom chromStart chromEnd` header is skipped
only when it appears before the first data row. A header-like line after data
rows is treated as malformed input rather than silently ignored.

Examples:

```bed
# enhancer intervals
chrom	start	end	name
chr1	1000	1250	enhancer_A
chr1	5000	5400	enhancer_B
```

```bed
browser position chr6:25000000-35000000
track name="mhc_exclusion" description="MHC exclusion interval"
chrom	chromStart	chromEnd
chr6	25000000	35000000
```

```bed
# centromere intervals
browser hide all
track name="centromeres"
1	121535434	124535434
2	92326171	95326171
```

## Delimiters

BED is conventionally tab-delimited. The package should prefer tab-delimited
examples and documentation, but accept any whitespace between fields in user
inputs. CSV input is not part of the BED contract.

## Validation

After skipped lines are removed, every data row must satisfy the standard BED
requirements:

- at least three fields
- integer `start` and `end`
- non-negative `start`
- `start < end`

Files that violate these requirements identify the file and line where parsing
failed.
`ldsc annotate` and `ldsc ldscore` read every requested BED file before projection and stop with one `BED query content validation failed` error that lists every unreadable or malformed file; `annotate` also writes the list to `diagnostics/input_issues.tsv`.
A BED file without intervals is not an error: it is skipped as `empty_input` in `diagnostics/query_annotation_status.tsv`, and a run whose queries are all skipped writes its diagnostics and then fails.

## Workflow-Specific Handling

The shared syntax contract is the same for all text BED interval inputs, but
workflow-specific transforms still happen after parsing:

- query annotation BEDs may be expanded by `padding_bp` /
  `--padding-bp`; starts are clipped at zero after padding, and the default `0`
  leaves intervals unchanged
- query annotation BED column names are derived from the resolved file basename
  with the final suffix removed (`pathlib.Path.stem`); directory names are not
  included, so `/path1/annot.bed` and `/path2/annot.bed` both map to `annot`

Query annotation BED stems must be unique because they become annotation column
names.
If two resolved BED inputs have the same stem, or a BED stem equals a reserved name (`gene_control`, `CHR`, `POS`, `BP`, `SNP`, `CM`, `A1`, `A2` or `MAF`) or a column of the supplied baseline or query annotation files, `annotate`, `ldscore`, `quantile-h2` and `AnnotationBuilder` raise one input error listing every such file before any BED file is read.
Under the current `Path.stem` rule, only the final suffix is removed: `annot.bed.gz` maps to `annot.bed`.

## Compression

Query annotation BEDs accept plain-text `.bed` files and gzip-compressed
`.bed.gz` files.
