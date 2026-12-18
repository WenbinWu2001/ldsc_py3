# Reference and regression SNPs

Last updated on: 2026-12-18

This page defines the SNP sets used by canonical LD score regression (LDSC) and by stratified LD score regression (S-LDSC; Finucane et al. 2015), and states which inputs are intersected to form each one.
It is especially important for MHC and pericentromeric exclusions, which remove regression SNPs but never reference SNPs.

| Quantity | SNP set |
|---|---|
| Reference SNPs $k$ that contribute to baseline and query LD scores | Reference-panel SNPs ∩ `--ref-panel-snps-file` ∩ SNPs with a valid SNP identity ∩ annotation SNP grid ∩ SNPs that pass genotype QC ∩ MAF at least `--maf-min`; MHC and pericentromeric SNPs are kept |
| Written LD-score rows and regression SNPs $j$ | Reference SNPs ∩ (HM3 map, or `--regr-snps-file`), minus the region-exclusion preset (MHC and centromeres by default) |
| Regression-weight LD score `w_ld` (`regression_ld_scores`) | Rows and contributing SNPs are both the regression SNPs; excluded-region SNPs neither enter the regression nor contribute to `w_ld` |
| All-SNP counts, common-SNP counts, and baseline-overlap counts | All reference SNPs, which are also the assumed causal SNPs; common-SNP counts keep the reference SNPs with MAF at least `--common-maf-min` |
| Final `h2` and `partitioned-h2` observations | Regression SNPs ∩ the trait's munged summary statistics, minus rows with missing or infinite `Z` or `N`, minus SNPs above the chi-square cap when one applies |
| Final `rg` observations | Regression SNPs ∩ trait 1 ∩ trait 2, minus the same rows, minus A/T and C/G SNPs and SNPs whose two traits list different allele pairs, minus SNPs above `--chisq-max` when given |

## How each SNP set is formed

Every intersection below matches SNPs on their SNP identity under the run's SNP identifier mode.
A SNP restriction file or annotation file without `A1` and `A2` is matched on base identity (rsID, or `CHR` and `POS`) even in an allele-aware mode.
The sets are nested: every regression SNP is a reference SNP, and every regression observation is a regression SNP.

### Reference SNPs

The reference SNPs of one `ldscore` run are, per chromosome, the reference-panel SNPs that survive every step below.
The steps are listed in the PLINK execution order and named as in the [reference-SNP funnel](#reference-snp-funnel), which counts the SNPs each step removed.

1. `panel_rows`: the SNP rows of the reference panel, the `.bim` rows of a PLINK reference panel or the sidecar rows of an R² matrix.
2. `ref_panel_snps_file`: intersected with `--ref-panel-snps-file` when given.
3. `identity_cleanup`: minus the rows that SNP identity cleanup drops (rows without an allele-aware SNP identity, multi-allelic positions and duplicate SNP identities), as described under [reference-panel rows without an allele-aware SNP identity](#reference-panel-rows-without-an-allele-aware-snp-identity).
4. `annotation_snp_grid`: intersected with the annotation SNP grid, the rows of the baseline (or prebuilt query) annotation files, as described under [reference SNPs on the annotation SNP grid](#reference-snps-on-the-annotation-snp-grid).
   BED and gene-list queries are projected onto the baseline rows and add no step.
   A run with no annotation files has no grid and skips this step.
5. `genotype_qc` (PLINK only): minus SNPs that are monomorphic or have no genotype among the individuals kept by `--keep-indivs-file`.
6. `maf_floor`: minus SNPs whose MAF is below `--maf-min` when given (a SNP with MAF equal to the value is kept).

For an R² matrix, steps 3 and 5 and `--keep-indivs-file` were applied when `build-r2-matrix` wrote the sidecar, together with that command's own SNP restriction, `--maf-min`, liftover and duplicate-position filtering.
`ldscore` then applies only its `--ref-panel-snps-file`, its `--maf-min` and the annotation SNP grid to the sidecar rows, and it rejects `--keep-indivs-file`.

The reference SNPs are not intersected with the HM3 map, `--regr-snps-file` or the region-exclusion preset, and `--common-maf-min` removes no SNP.
MHC and pericentromeric SNPs therefore stay reference SNPs and contribute to LD scores, counts and overlaps; see [consequence for region exclusions](#consequence-for-region-exclusions).

### Regression SNPs

The regression SNPs are the rows written to `ldscore.baseline.parquet` and every query file:

regression SNPs = reference SNPs ∩ regression-SNP candidates, minus the SNPs inside the region-exclusion preset.

- The regression-SNP candidates are the HM3 map by default, matched on its rsIDs in rsID-family modes or on its positions in the run's genome build in coordinate-family modes, and also on its alleles in allele-aware modes.
  `--regr-snps-file` replaces the HM3 map; it does not add to it.
- `--regr-snps-exclude-regions` selects the preset, `mhc-and-centromeres` by default; `none` removes nothing.
- Because they are reference SNPs, the regression SNPs are on the annotation SNP grid and pass `--maf-min`; a regression-SNP candidate that is not a reference SNP is not written.
- `LDScoreCalculator.run()` called from Python without `regression_snps` has no candidate list, so every reference SNP outside the excluded regions is a regression SNP; see [Python usage](../user-guide/python-usage.md).

The regression-weight LD score `regression_ld_scores` uses the regression SNPs both as its rows and as its contributing SNPs.
The source is `compute_chromosome()` and `regression_mask_from_keys()` in [_ldscore/compute.py](../../src/ldsc/_ldscore/compute.py).

### Counts and overlap

The all-SNP count of an annotation sums its values over all reference SNPs, and the common-SNP count sums them over the reference SNPs with MAF at least `--common-maf-min` (default 0.05).
The annotation overlap matrix uses the same reference SNPs.
Neither depends on the regression SNPs or the region-exclusion preset (`annotation_statistics` in [_annotation/overlap.py](../../src/ldsc/_annotation/overlap.py)).

### Regression observations

`h2`, `partitioned-h2` and `rg` never recompute LD scores, so their SNPs are a subset of the regression SNPs fixed by `ldscore`:

- `h2` and `partitioned-h2` fit regression SNPs ∩ the trait's munged summary statistics, minus summary-statistics rows with missing or infinite `Z` or `N` ([missing or infinite statistics](regression-options.md#16-missing-or-infinite-statistics)), minus SNPs whose $\chi^2$ exceeds the cap when one applies.
  The cap applies by default to `partitioned-h2` and to `h2` with several LD-score columns; single-annotation `h2` is capped only with `--chisq-max` ([regression options](regression-options.md#14-parameter-reference)).
- `rg` fits regression SNPs ∩ trait 1 ∩ trait 2, minus the same missing or infinite rows of either trait, minus A/T and C/G SNPs and SNPs whose two traits list different allele pairs ([allele alignment between traits](regression-options.md#31-allele-alignment-between-traits)), minus SNPs with $Z_1^2 Z_2^2$ above the square of `--chisq-max` when given.

The munged summary statistics are themselves restricted to the HM3 map by default (`munge-sumstats --sumstats-snps-file` replaces it and `--no-snp-restriction` removes the restriction); see [munge summary statistics](../user-guide/workflows/munge-sumstats.md).
The post-filter SNP count of each fit is recorded in the result metadata (`n_snps`, or `n_snps_used` per `rg` pair).

## Reference SNPs on the annotation SNP grid

The annotation files given to `ldscore` define the annotation SNP grid: their SNP rows are the candidate SNPs.
Baseline and prebuilt query files must list the same SNP rows in the same order, and BED and gene-list queries are projected onto the baseline rows, so all annotation files of one run share one grid.
The reference SNPs are the grid SNPs among the reference-panel SNPs that pass the panel's filters: `--ref-panel-snps-file`, identity cleanup, `--keep-indivs-file`, genotype QC and `--maf-min`.
Reference-panel SNPs without an annotation row are excluded at the `annotation_snp_grid` step, and grid rows without a reference-panel SNP are dropped at the same step.
No annotation value is filled in or imputed; a missing annotation value is rejected when the file is read.

The exclusion does not stop the run.
It is a deliberate exception, confirmed by the maintainer on 2026-10-28, to the repository rule that unrequested filtering that can change the analysis must fail ([AGENTS.md](../../AGENTS.md), "Existing warning, error, and diagnostic policy").
Supplying annotation files is the explicit choice of candidate SNPs.
Legacy baseline-LD continuous annotations exist only for 1000 Genomes Phase 3 SNPs, so a newer panel's extra SNPs cannot be annotated, and requiring an option on every such run was rejected.
Legacy LDSC instead required the `.annot` rows to equal the `.bim` rows (legacy `ldsc.py`, lines 156-158).

The exclusion is never silent:

- `diagnostics/reference_snp_funnel.tsv` records every chromosome's reference-SNP funnel, including skipped chromosomes;
- when the `annotation_snp_grid` step removes at least one reference-panel SNP, `diagnostics/ldscore.log` receives one WARNING with the total, the number of chromosomes and the funnel path, and a successful command-line run prints the same line to stderr;
- Python callers of `LDScoreCalculator.run` without an output directory find the same table in `LDScoreResult.reference_snp_funnel`, and the WARNING in the package log.

The warning has no threshold.
`metadata.json` records the number of reference SNPs on the grid as `snp_universe_policy.ld_reference_universe.retained_snp_count`, and the funnel describes how they were selected.

### Reference-SNP funnel

Each chromosome has two funnels in `diagnostics/reference_snp_funnel.tsv`, one row per step, with the columns `funnel`, `chrom`, `backend`, `step_index`, `step`, `removed` and `remaining`.
Steps follow the backend's own execution order.
Each backend always writes the same rows.
A step that did not run, because its option was not set, the identifier mode skips it, or preparation stopped earlier, has `removed` equal to `NA` and leaves `remaining` unchanged.

| Funnel | Backend | Steps in order |
| --- | --- | --- |
| `reference_panel` | PLINK | `panel_rows` (BIM rows on the chromosome), `ref_panel_snps_file`, `identity_cleanup` (see [rows without an allele-aware SNP identity](#reference-panel-rows-without-an-allele-aware-snp-identity)), `annotation_snp_grid`, `genotype_qc` (monomorphic or all-missing SNPs after `--keep-indivs-file`), `maf_floor` |
| `reference_panel` | R² matrix | `panel_rows` (sidecar rows), `ref_panel_snps_file`, `maf_floor`, `annotation_snp_grid` |
| `annotation_snp_grid` | PLINK | `grid_rows`, `annotation_snp_grid` (grid rows with no remaining reference-panel SNP), `genotype_qc`, `maf_floor` |
| `annotation_snp_grid` | R² matrix | `grid_rows`, `annotation_snp_grid` |

For PLINK panels the grid step runs before genotype QC, so a reference-panel SNP off the grid is counted even when genotype QC would have removed it, and the genotype-QC and MAF counts cover grid SNPs only.
For R² matrices the MAF floor comes from the sidecar and runs before the grid step, and identity cleanup ran when `build-r2-matrix` wrote the sidecar, so `panel_rows` counts rows that already passed it.
Both funnels of a chromosome end at the same count: the reference SNPs that enter LD scores, SNP counts and overlap.
The counts come from one reference preparation per chromosome per run; later query batches and the gene-list support pass add nothing.
Sources: `ReferenceSNPFunnel` in [_refpanel/funnel.py](../../src/ldsc/_refpanel/funnel.py), `_align_annotations()` and each panel's `prepare_chromosome()` in [_refpanel/adapters.py](../../src/ldsc/_refpanel/adapters.py), and `_DirectProducer.reduce()` in [_ldscore/direct_batches.py](../../src/ldsc/_ldscore/direct_batches.py).

### Empty chromosomes

If the `annotation_snp_grid` step removes every reference-panel SNP left on a chromosome, `ldscore` fails and names every such chromosome with its grid-row and reference-panel SNP counts.
A whole chromosome without one shared SNP usually indicates a genome-build, allele or SNP-identifier mismatch; to exclude a chromosome on purpose, leave it out of the annotation files.
Gene-list runs raise this error in the gene-support pass, before LD-score computation; other runs raise it after the first query batch's reference preparation.
A chromosome emptied by an earlier step, such as `--ref-panel-snps-file`, or by genotype QC is skipped with a WARNING in `diagnostics/ldscore.log`, and its funnel shows the step that removed its SNPs.
This includes a PLINK chromosome on which identity cleanup removes every row that `--ref-panel-snps-file` kept.
Runs without annotation files skip these chromosomes the same way, with the WARNING and the funnel: they build the synthetic all-ones `base` annotation from the reference SNPs each chromosome keeps (`prepare_synthetic_base()` in [_ldscore/direct_annotation.py](../../src/ldsc/_ldscore/direct_annotation.py)), so a chromosome without reference SNPs gets no `base` rows.
Without `--ref-panel-snps-file`, identity cleanup that removes every row of a PLINK chromosome stops the run, because the panel has no usable SNP identity on that chromosome; the error counts the removed rows by reason.
A run in which no chromosome keeps a reference SNP fails.

## Reference-panel rows without an allele-aware SNP identity

In allele-aware modes a SNP's identity includes its allele pair, so a reference-panel row whose alleles are missing, non-`A/C/G/T` (such as an indel), or identical has no SNP identity.
Every reference-panel command drops such rows before computing anything: `ldscore --plink-prefix` (including `--export-ref-metadata`), `build-gene-ldscore-index`, `build-r2-matrix` and `annotate`.
The same identity cleanup also drops multi-allelic positions (`multi_allelic_base_key`) and duplicate identities (`duplicate_identity`) under [the duplicate SNP identity policy](formats/column-schema.md#duplicate-snp-identity-policy); those drops are reported the same way.
Base modes ignore alleles and keep these rows.
A/T and C/G SNPs are not affected: their allele pair is a valid identity, so they are reference SNPs and enter the all-SNP and common-SNP counts, as in legacy LDSC.

The drop does not stop the run.
It is a deliberate exception, confirmed by the maintainer on 2026-11-04, to the repository rule that unrequested filtering that can change the analysis must fail ([AGENTS.md](../../AGENTS.md), "Existing warning, error, and diagnostic policy").
Raw panels often carry indels and other non-SNP records, and allele-aware SNP identity is defined only for SNPs, so these rows cannot take part in an allele-aware analysis; stopping every such run would make the default SNP identifier mode unusable with them.
To keep the rows, use a base SNP identifier mode; to remove them explicitly, filter the panel first, for example with `plink2 --snps-only just-acgt`.

The drop is never silent:

- `diagnostics/dropped_snps/` lists every dropped row with its `reason` (`missing_allele`, `invalid_allele`, `multi_allelic_base_key` or `duplicate_identity`) and `stage`;
- for PLINK panels the reference-SNP funnel counts the rows at the `identity_cleanup` step;
- a successful command-line run prints one stderr WARNING with the counts by reason and the diagnostics directory, for example `WARNING: ldscore dropped 352 SNP rows (invalid_allele=340, missing_allele=12); each dropped row and its reason is listed in .../diagnostics/dropped_snps. ...`;
- the workflow log records each chromosome's counts, and Python entry points print nothing.

With `--ref-panel-snps-file`, the restriction applies first and identity cleanup runs on the rows it keeps, in `ldscore --plink-prefix` as in `build-r2-matrix`.
A row without an allele-aware SNP identity whose rsID or `CHR:POS` the restriction lists is kept by the restriction, then dropped and reported by cleanup; any other such row is removed by the restriction and not listed.
A position is multi-allelic only when the restriction keeps more than one of its allele pairs, so restriction and identity cleanup select the same rows in both commands.
The reference SNPs can still differ, because `build-r2-matrix` also runs liftover and duplicate-position filtering, which `ldscore --plink-prefix` does not.
A `.bim` position that is missing, non-numeric, nonpositive or not a whole number stops every PLINK command (`ldscore --plink-prefix`, `build-r2-matrix` and `build-gene-ldscore-index`) during input checks, before any computation, because truncating such a position or dropping the row would change the reference SNPs.
The error and the run's input-issue table name up to five such SNP rows, with their SNP labels and positions, and count the rest.
SNP rows are counted in `.bim` SNP order, which skips blank lines, so a row number can differ from the file line number.
If cleanup removes every row the restriction keeps on a PLINK chromosome, `ldscore` skips that chromosome as described under [empty chromosomes](#empty-chromosomes); its funnel and its skip WARNING count the removed rows, and no `diagnostics/dropped_snps/` table is written for it.

Sources: `inspect_plink_inputs()` and `select_plink_chromosome()` in [_refpanel/plink_source.py](../../src/ldsc/_refpanel/plink_source.py), `PlinkRefPanel._load_source()` and `R2MatrixRefPanel._load_reference()` in [_refpanel/adapters.py](../../src/ldsc/_refpanel/adapters.py), `build_restriction_mask()` in [_refpanel/plink_source.py](../../src/ldsc/_refpanel/plink_source.py), `R2MatrixBuilder._select_chromosome_snps()` in [_refpanel/builder.py](../../src/ldsc/_refpanel/builder.py), `clean_identity_artifact_table()` and `emit_dropped_snps_notice()` in [_core/snp_identity.py](../../src/ldsc/_core/snp_identity.py).

## Chromosome coverage versus SNP support

Direct query chromosome coverage is established from validated baseline/reference inputs before SNP, sample, or MAF filtering.
Their chromosome sets must match exactly.
`@` declares autosomes 1–22; exact paths and globs select actual artifacts whose contents establish scope.
Every selected gene must lie within scope after explicit gene exclusions.
Coverage failures abort the batch.
A valid chromosome emptied by `--ref-panel-snps-file` or QC supplies a measured zero-support outcome; one emptied at the annotation SNP grid step fails, as described under [empty chromosomes](#empty-chromosomes).
Direct gene support counts the reference SNPs on the annotation SNP grid; indexed support uses immutable gene-to-atom counts.
Unknown or unevaluated support stays blank.
Query LD-score variance is assessed separately on the regression SNPs.
See [coverage diagnostics](results/gene-list-diagnostics.md#chromosome-scope-and-pathway-coverage).

## Projection and traversal contract

Within each direct query execution batch, baseline/control annotations, the active query columns, and the binary regression-SNP mask share one numerical LD traversal per chromosome.
PLINK computes each genotype-correlation block once for that batch; an R² matrix decodes bounded pair chunks.
The next execution batch repeats reference preparation and genotype/R² traversal, projecting only its query columns; the baseline, regression weights, baseline counts and baseline overlap block come from the first batch.
This repeated work is deliberate: completed query batches are written and released before the next batch is prepared.
Every later batch's query rows must equal the first batch's baseline rows exactly, so baseline and query LD scores stay aligned row by row.
Shared baseline counts and overlap blocks are retained once, not added repeatedly across execution batches.
The synthetic all-ones `base` annotation uses one no-query calculation in unpartitioned runs.

The implementation reads bounded annotation tiles and resolves output rows before score allocation.
It accumulates scores only for output rows while retaining every eligible reference SNP and the established SNP sets for all-SNP counts, common-SNP counts and overlap.
Non-output endpoints still contribute to output endpoints.
`w_ld` keeps its distinct set of contributing SNPs, the filtered regression SNPs.
A caller requesting all output rows remains supported.
Counts sum binary 0/1 and normalized float32 continuous annotation values in float64, preserving existing validation tolerances across query widths and array layouts.
Packed storage and selected decoding follow the [annotation format policy](../dev/design/memory-and-cpu.md#annotation-format-policy).

The [sequential query-batch design](../dev/design/memory-and-cpu.md#direct-ld-score-computation) supersedes the earlier requirement for one traversal across all queries. Public output contains one shared genome-wide baseline file and one or more genome-wide query files, with chromosome row groups and the required ordered `query_batches` manifest. Generation batch width and chromosome workers affect execution memory, not SNP membership or scientific definitions. Sources: `LDScoreCalculator.run` in [_ldscore/calculator.py](../../src/ldsc/_ldscore/calculator.py), `ProjectionAccumulator` in [_ldscore/compute.py](../../src/ldsc/_ldscore/compute.py), and `annotation_statistics` in [_annotation/overlap.py](../../src/ldsc/_annotation/overlap.py). See the [batch verification](../dev/design/memory-and-cpu.md#diagnostics-and-verification).

The gene LD-score index builder applies the same rule to its fixed common payload:
supplied baseline columns and the regression mask share one PLINK traversal.
Its separate PLINK calls for bounded gene-atom column batches are intentional:
they construct the stored atom operator without materializing the full
SNP-by-atom matrix and are not a second computation of the regression weights.

## Exact gene LD-score index

The gene LD-score index forms its SNP sets with the formulas of [how each SNP set is formed](#how-each-snp-set-is-formed), fixed when the index is built:

- reference SNPs = PLINK `.bim` rows after identity cleanup ∩ the baseline annotation SNP grid ∩ SNPs that pass genotype QC among the `--keep-indivs-file` individuals ∩ MAF at least `--maf-min`; `build-gene-ldscore-index` has no `--ref-panel-snps-file`;
- regression SNPs = reference SNPs ∩ (HM3 map, or `--regr-snps-file`), minus the `--regr-snps-exclude-regions` preset (`mhc-and-centromeres` by default).

A custom `--regr-snps-file` replaces the HapMap3 candidate set, and the selected `--regr-snps-exclude-regions` policy is then subtracted.
This is a **regression-SNP policy**, not an HM3-only reference panel:

- baseline and query LD scores still receive contributions from the broad retained reference SNPs in the PLINK panel;
- non-HM3, MHC, and pericentromeric SNPs remain eligible reference SNPs;
- counts and overlap sufficient statistics use the broad retained reference SNPs;
- only `regression_ld_scores`/`w_ld` uses the filtered regression SNPs both as rows and as contributing SNPs.

The policy is fixed when the index is built. Indexed `ldscore` does not accept
an online regression-SNP or region override; build a complete new index for a
different policy.

The index build applies the annotation SNP grid rule above to its baseline annotations and stores each chromosome's reference-SNP funnel in the index.
Its `annotation_snp_grid` funnel starts from every baseline row, as in direct `ldscore`, because each chromosome's baseline rows go to PLINK panel preparation unmatched.
The build logs and prints the same WARNING, pointing to `diagnostics/build-gene-ldscore-index.json`.
Indexed `ldscore` copies the stored funnel to its own `diagnostics/reference_snp_funnel.tsv` and repeats the WARNING; it does not recompute the funnel.

## Consequence for region exclusions

For canonical LDSC-compatible artifacts, MHC and pericentromeric exclusions are applied to the regression SNPs and output rows.
They must not remove SNPs from the reference SNPs that contribute to baseline and query LD scores, because doing so changes the reference (assumed causal) SNPs and the numerical LD scores.

The `w_ld` exception is deliberate: it is an overcounting weight calculated within regression SNPs, so it follows the filtered regression SNPs.

The first LD score regression paper removes long-range-LD and pericentromeric variants from LD score regression while retaining the former in LD-score estimation.
The S-LDSC supplement separately defines HapMap3 regression SNPs and broad 1000 Genomes reference SNPs, which are also the assumed causal SNPs.
See:

- [Bulik-Sullivan et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4495769/)
- [Finucane et al. 2015](https://www.nature.com/articles/ng.3404)
- [legacy LDSC partitioned-heritability wiki](https://github.com/bulik/ldsc/wiki/Partitioned-Heritability)

The legacy implementation confirms the mechanism: it computes LD scores over
the full genotype/annotation matrix, applies `--print-snps` only when writing
rows, and then calculates the all-SNP and common-SNP counts (`M` and `M_5_50`)
from the full annotation matrix.
