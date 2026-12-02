---
orphan: true
---

# Legacy suites with continuous annotations

Last updated on: 2026-12-01

Status: implemented on the `restructure` branch (uncommitted at the time of writing) and validated on Longleaf on 2026-12-01; see "Validation results".
All decisions below are confirmed by the maintainer.

## Context

`ldsc convert-legacy-ldscores` rejected the released baselineLD v2.2 suite (97 annotations) on chromosome 1 with "must contain 97 finite, nonnegative value(s)".
The same command converts baseline v1.2 (53 binary annotations).

In legacy LDSC, `.l2.M` and `.l2.M_5_50` hold the column sums of the annotation matrix over all reference SNPs and over reference SNPs with MAF > 0.05 (legacy `ldsc.py`, lines 355-370 in the legacy repository).
They equal SNP counts only for binary (0/1) annotations.
baselineLD v2.2 contains continuous annotations, some standardized to mean zero (`MAF_Adj_Predicted_Allele_Age`, `MAF_Adj_LLD_AFR`, `MAF_Adj_ASMC`), whose sums are negative or near zero, and others whose sums are positive but not integers.
Legacy LDSC accepts these files in `ldsc.py --h2 --overlap-annot`.

## Findings that the decisions rely on

- The only check that rejects the suite is the sign test in `_read_count_vector` ([legacy_converter.py](../../src/ldsc/_ldscore/legacy_converter.py), "values < 0").
  It was added with the converter in commit `26bea61b` without a recorded rationale and without a test.
- The original converter design already anticipated continuous annotations: counts are reconciled against sums rebuilt from the `.annot` matrix, exactly for integer-valued columns and within `rtol=1e-8, atol=1e-6` otherwise (`_validate_reconstructed_counts`; [legacy-ldscores.md](../reference/formats/legacy-ldscores.md), "Counts").
- The converter rebuilds sums and the overlap matrix $A^\top A$ from the `.annot` values in float64 and applies the legacy common-SNP rule (`MAF > 0.05`, or `0.05 < FRQ < 0.95`), which matches legacy `ldscore/parse.py` `annot_parser` with `--frqfile-chr`.
- Regression checks count metadata only for finiteness (`_count_totals_for_columns` in [alignment.py](../../src/ldsc/_regression/alignment.py)); `--count-kind` only selects the common-SNP or all-SNP vector.
- The estimator is a port of legacy LDSC: the total $M$ is the sum of the per-annotation values, per-annotation heritability is $M_C \tau_C$, and `_overlap_output` divides by $M_C$, $M_{tot}$ and $M_{tot} - M_C$ ([estimators.py](../../src/ldsc/_regression/estimators.py)).
  The proportion of heritability of annotation $i$ is $\sum_j (O_{ij}/M_j)(M_j\tau_j/h^2_g) = \sum_j O_{ij}\tau_j / h^2_g$, in which $M_j$ cancels, so the enrichment of a binary annotation stays valid in a model that also contains continuous annotations, unless a continuous sum is exactly zero.
- The converter does not classify annotations, so a converted LD-score directory records `"unknown"` for every column in `annotation_types` ([outputs.py](../../src/ldsc/_ldscore/outputs.py), `LDScoreDirectoryWriter`).
  `ldsc ldscore` classifies each column as `"binary"` or `"quantitative"` with `classify_annotation_values` ([semantics.py](../../src/ldsc/_annotation/semantics.py)), and `partitioned-h2` warns when a fitted model contains a continuous annotation ([partitioned.py](../../src/ldsc/_regression/partitioned.py), `_log_quantitative_annotation_interpretation`).

## Confirmed decisions

### 1. Drop the sign check everywhere

`_read_count_vector` keeps two checks: the expected number of values and finiteness.
Its error message keeps naming the file and the chromosome.

Rationale: for baseline partitioned suites, reconciliation against the rebuilt `.annot` sums is stricter than a sign test, since a binary column must equal its rebuilt count exactly, which already forces a nonnegative integer.
For unpartitioned suites no annotation matrix exists to verify the value, and a sign test would only reject a rare valid case, a single continuous annotation distributed without its `.annot` files.

### 2. The converter classifies annotations

The converter classifies every baseline column with `classify_annotation_values`, combines the per-chromosome results, and records them in `annotation_types`.
Converted suites then trigger the same continuous-annotation warning in `partitioned-h2` and record the same metadata as `ldsc ldscore` output.

Accepted consequence: a converted baseline v1.2 directory changes only in `metadata.json`, where `annotation_types` goes from `"unknown"` to `"binary"`.
LD scores, counts and overlap must remain identical to the current output.

### 3. Keep the numerical summaries for continuous annotations

`partitioned_h2.tsv` keeps the numerical `prop_snps`, `prop_h2` and `enrichment` of continuous annotations, as legacy LDSC and the current `ldsc ldscore` path do.
No value is replaced with `NaN`.

### 4. No bit-for-bit agreement between the two LD-score paths

A converted suite and an `ldsc ldscore` directory built from the same `.annot` files need not agree bit for bit.
Expected sources of difference: float32 annotation reads in `ldsc ldscore`, the common-SNP rule (`MAF > 0.05` against `MAF >= common_maf_min`), the frequency source (`.frq` files against panel MAF), and reference SNPs dropped by reference-panel filtering.
Agreement is judged on the shared reference SNPs within a stated tolerance.

### 5. Scope extension: plot and overlap flag

The maintainer authorized two changes to existing `ldsc ldscore`-path behaviour:

- the `functional_h2_enrichment` plot draws only annotations classified `"binary"` when the result metadata records `annotation_types`;
- `overlap_annot` in `partitioned_h2.tsv` is computed from pairs of annotations that are both classified `"binary"`.

Both rely on decision 2, so that converted suites and `ldsc ldscore` output feed the same classification to both features.
`partitioned_h2.tsv` keeps the numerical values of continuous annotations (decision 3).
Existing tests or golden expectations that change because of these behaviour changes are reported, not silently updated.

### 6. Validation

- Inputs on Longleaf: baselineLD v2.2 and v2.3 and baseline v1.2 under `/users/w/e/wenbinwu/Sullivan/LDSC/data/S-LDSC-ref-files/`, with the Phase 3 weights and frequencies named in the original request; the maintainer granted read access to these paths.
  Outputs go to `/users/w/e/wenbinwu/Sullivan/LDSC/codex-workspace/`.
- Reference `ldsc ldscore` output for baselineLD v2.2: `/users/w/e/wenbinwu/Sullivan/LDSC/codex-workspace/baseline_curation/checks/flank_peak/package_ldscore/full97_flank/`.
  The directories under `.../checks/flank_peak/converted/` are leftovers of the failed conversion and are not used.
- Legacy comparison: legacy `ldsc.py --h2 --overlap-annot --frqfile-chr` on the same files, for at least `PASS.Height.Yengo2022.sumstats.gz`.
  Coefficients, their SEs and total SNP heritability are compared for all 97 annotations, and enrichment for the binary annotations.
- Tolerance: the same-inputs criterion of the legacy LDSC benchmark (decision D18 in `code/benchmarking/ldsc2_vs_ldsc3/docs/decisions.md` of the LDSC project repository), a difference of at most half of the last digit legacy LDSC prints.

### 7. Documentation

The `--legacy-reference-dir` help text and the pages that call `.l2.M` and `.l2.M_5_50` SNP counts are updated to describe annotation sums.

### 8. One rule for both features: leave out only known continuous annotations

The plot and `overlap_annot` leave out only annotations classified `"quantitative"`.
Annotations classified `"binary"` or `"unknown"`, and annotations absent from `annotation_types`, keep today's behaviour.

Rationale: after decision 2 every current writer classifies its annotations, so `"unknown"` remains only in directories converted before this change and in results written from them.
Treating `"unknown"` as continuous would silently change their plot and flag; re-converting the directory gives the new behaviour.

### 9. Plot: how omitted annotations are reported

The `functional_h2_enrichment` plot reports the continuous annotations it leaves out in three places:

- the plot `metadata.json` field `omitted_continuous_annotations`, a list of their names in table order;
- one INFO line in `diagnostics/plot.log`;
- a note on the figure naming how many continuous annotations are not shown and pointing to `partitioned_h2.tsv`.

The note is on the figure because users are not expected to read logs after a successful run.

### 10. Plot: no binary annotation left

When every row of the table is a continuous annotation, `ldsc plot` stops with an `LDSCInputError` before writing any file.
The message names the continuous annotations and points to `coefficient` in `partitioned_h2.tsv` and to `ldsc quantile-h2`.

### 11. `overlap_annot`: how annotation types reach the table

- `RegressionDataset` gains an `annotation_types` field, empty by default, filled from `LDScoreSource.annotation_types` where `ldscore_overlap` is filled ([alignment.py](../../src/ldsc/_regression/alignment.py)).
- `summarize_partitioned_h2` ([fitting.py](../../src/ldsc/_regression/fitting.py)) turns it into a Boolean array over the retained LD-score columns.
- `overlap_aware_category_table` ([overlap_model.py](../../src/ldsc/_regression/overlap_model.py)) takes that array as a new required argument and sets `overlap_annot` to whether any off-diagonal overlap between two flagged annotations is positive.

`overlap_model.py` never reads metadata strings and gains no import, so the dependency direction is unchanged.
The two direct calls in `tests/regression/test_overlap_matrix.py` gain the argument; their assertions are unchanged.

### 12. Terminology

The approved glossary entry "common-SNP count" ([DOCS_VOCABULARY.md](../dev/DOCS_VOCABULARY.md)) defines a number of SNPs, which does not hold for continuous annotations.
A row under "Proposed terms" proposes widening the definition to the sum of annotation values over common reference SNPs, which is the number of those SNPs for a binary annotation.
Changing the approved entry remains the maintainer's decision.
Text written for this change keeps the approved term and states that, for a continuous annotation, the value is a sum of annotation values.

### 13. Publishing decision records

Decision records under `docs/decisions/` carry `orphan: true` front matter: the documentation site builds them without linking them from an index, and the `-W` build does not fail on them.
The repository's `CLAUDE.md` names this record in its documentation map.

## Validation results

Run on Longleaf on 2026-12-01 with a snapshot of the patched `src/` on base commit `31becac9`, against the unchanged checkout at the same commit and legacy LDSC at commit `7b8bdb23`.
Jobs, scripts and outputs are under `codex-workspace/20261201_legacy_continuous_sums/`; the result tables are copied to `results_local/2026-12-01_legacy_continuous_sums_validation/` in the LDSC project directory.

- The unchanged checkout reproduces the reported error on baselineLD v2.2, chromosome 1.
- The patched code converts baselineLD v2.2 (97 annotations, 13 classified continuous, one negative common-SNP count) and baselineLD v2.3 (111 annotations, 14 continuous); every legacy sum matched its reconstruction within the existing tolerance.
- Baseline v1.2: the LD-score and overlap Parquet tables are identical to those of the unchanged checkout, and `metadata.json` differs only in `annotation_types` (`unknown` to `binary` for all 53 columns).
- Converted v2.2 against the `ldsc ldscore` directory `full97_flank`: identical annotation classifications and reference-SNP totals (9,997,231 all, 5,961,159 common); annotation sums agree within a relative difference of $1.2 \times 10^{-5}$ and overlap entries within $2.3 \times 10^{-4}$, the largest for `MAFbin7` against the mean-centered `MAF_Adj_Predicted_Allele_Age`, consistent with float32 annotation reads in `ldsc ldscore`.
- `partitioned-h2` on the converted v2.2 suite against legacy `ldsc.py --h2 --overlap-annot --frqfile-chr --print-coefficients`, trait `PASS.Height.Yengo2022`: the same 97 annotations; total SNP heritability 0.44522 (SE 0.01691) against the printed 0.4452 (0.0169), within half of the last printed digit.
  Coefficients differ by at most $2.1 \times 10^{-6}$ relative and $2.7 \times 10^{-7}$ SE, coefficient SEs by at most $6.8 \times 10^{-8}$ relative, and the enrichment of the 84 binary annotations by at most $3.8 \times 10^{-7}$ relative and $2.2 \times 10^{-7}$ SE.
  Legacy LDSC writes `.results` with about 16 significant digits, so the half-last-digit criterion of the benchmark's D18 is not met for those values; the measured differences are far below one SE.
- The converted suite triggers the continuous-annotation warning (13 annotations), and the functional enrichment plot leaves out exactly those 13 annotations and draws the 84 binary ones.
