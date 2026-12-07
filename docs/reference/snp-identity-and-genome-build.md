# SNP Identifier / Genome Build: Default Design

Last updated on: 2026-12-07

## Standalone build inspection

```bash
ldsc infer-genome-build PATH
```

Supply one exact file or recognized LDSC3 artifact directory; `--help` is the only option.
The helper supports standalone BIM files without BED/FAM companions, headered text tables (including gzip), Parquet, and recognized LDSC3 metadata JSON.
It recognizes annotation, munged summary-statistics, LD-score directory, R² matrix (root or build child), gene LD-score index, and saved-result layouts.
It reads their own metadata and relevant members without following upstream input paths or recursively searching unrelated files.
It does not accept batches, globs, chromosome-suite expansion, build overrides, or column overrides.
No new Python API is exported.

Concrete metadata or build-specific position columns establish a declared build, using the existing build aliases.
Otherwise, the build is inferred from the recognizable SNP coordinates of every relevant file/chromosome: every row is examined, and the rows at positions of the packaged inference reference must meet the HM3 criteria of at least 200 informative matches and at least 98% support.
The inferred output includes the input coordinate basis; no coordinates are changed.
Chromosomes that the packaged inference reference does not cover, such as X, are listed as `Not checked` and do not make the result `unknown`.
The uncovered chromosomes of one file share one line, such as `Not checked: sumstats.tsv [chrX, chrY] (not covered by the packaged HM3 inference SNPs).`
Declared metadata is not independently verified.
The helper reports the artifact's own coordinates rather than substituting an upstream source build.
For example, a panel's emitted builds describe its outputs; `source_genome_build` does not replace them.

```text
Genome build: hg19 (inferred from SNP coordinates; 1-based).
This artifact’s workflow uses rsIDs for SNP matching.
```

The second sentence appears only when applicable metadata records `rsid` or `rsid_allele_aware`.
An rsID column alone does not establish the workflow's SNP identifier mode.
The sentence may also accompany an unknown result.

Insufficient or inconclusive evidence produces `Genome build: unknown (...)` with a short reason.
This includes rsID-only inputs and ordinary BED intervals without build metadata; interval endpoints are not SNP positions.
An unresolved chromosome or member prevents a single inferred build for the complete artifact.
Conflicting declarations or confident chromosome/member inferences for the same coordinate set cause an error.
Explicit alternatives, such as separate hg19/hg38 position columns or R² build directories, receive separate labeled results ordered hg19 then hg38.
Independent alternatives are not treated as conflicts.

| Exit code | Meaning |
| --- | --- |
| 0 | Inspection completed, including `unknown` or deliberately available multiple builds. |
| 1 | Missing/unreadable input, malformed or unsupported format, unrecognized directory, or conflicting build evidence. |
| 2 | Invalid command syntax or an unexpected internal failure. |

Reports go to stdout and errors go to stderr.
No artifact files, directories, logs, or failure markers are created, including when invalid options are supplied.
This informational helper does not weaken the workflow consistency rules below.
See [inspection troubleshooting](../user-guide/troubleshooting.md#infer-genome-build-input-cannot-be-inspected) for input failures.

## Genome-build policy

This contract governs inference, checking, and resolution before coordinate-dependent computation.
The shared collector is `GenomeBuildCheck` in [_genome/build_policy.py](../../src/ldsc/_genome/build_policy.py); statistical evidence remains in `_genome/build_inference.py`.
No new flags or per-input build declarations are required by this policy.

### One build for inputs used together

Inputs whose coordinates are used together must share one workflow genome build.
A concrete build supplied through the command's existing option must agree with every applicable input declaration after equivalent names are normalized, including GRCh37/hg19 and GRCh38/hg38.
An existing metadata label is a declaration regardless of whether an earlier workflow inferred it or a user supplied it.
Unlabeled inputs are admissible under an explicit build assertion; fresh statistical inference cannot override that assertion.
For example, `--genome-build hg19` declares hg19 for the applicable workflow, while `--source-genome-build hg19` declares the source build for panel building or munging.
An explicit assertion establishes how unlabeled coordinates are interpreted; it never overwrites an input label, converts positions, or replaces an existing liftover operation.
Source and target builds in a workflow that performs liftover remain separate coordinate stages, so an intentional source-to-target liftover is not itself a build conflict.
Errors must suggest only options supported by the affected command; workflows without a build override direct the user to matching upstream artifacts.

Without a concrete assertion, inspect build evidence across all relevant inputs and their selected shards before deciding whether the workflow can proceed.
No input wins a disagreement because it was listed or read first.
Conflicting hg19 and hg38 evidence causes an error before substantial computation or publication of scientific outputs.
If neither the inputs nor a concrete assertion establish a workflow build, resolution fails instead of choosing a default build.
Path syntax does not determine the build: exact paths, globs, and `@` declarations use the same build policy for the files they select.
Existing chromosome-coverage requirements remain separate from build consistency.

### Build declarations and coordinate inference

Valid artifact build metadata or a build-specific position column establishes that input's build without coordinate re-inference.
Compare the declared builds across inputs using the same consistency rule as inferred builds; a declaration on one input does not override conflicting evidence from another input.
A concrete user-supplied build bypasses fresh coordinate inference while retaining declaration checks.
A disagreement stops the run before substantial computation or scientific output publication.
Repair the inputs by supplying matching coordinates, correcting erroneous metadata only after verification, or performing an explicit liftover.

For inputs that require coordinate inference, examine every row of every relevant file/chromosome.
Coordinate columns are streamed; a row is kept only at a position that a SNP of the packaged inference reference takes on its chromosome under one of the four hypotheses below, and each position is kept once.
Memory is therefore bounded by the packaged inference reference (at most 4,000 positions per autosome), and inference on the kept rows equals inference on every row.
The current criteria require at least 200 uniquely informative packaged HM3 matches and at least 98% support for the winning build/coordinate-basis hypothesis.
The support threshold leaves room for chance coordinate coincidences: in a dense input, other variants sit one base below some packaged positions or at their other-build positions.
Measured on 2026-12-07 against `hm3_chr_pos_reference.tsv.gz`, per-chromosome support for the true hypothesis was 98.4% to 99.8% for three full imputed GWAS files (PGC schizophrenia 2022, ADHD 2019 and major depression 2025) and 98.0% to 99.5% for the 1000 Genomes EUR Phase 3 panel, whose chromosome 12 is the lowest at 98.0%.
The previous 99% threshold rejected 6 to 8 chromosomes of each GWAS file and 15 of the 22 panel chromosomes.
An input denser than these, such as an unfiltered sequencing call set, can fall below 98%; declare its build explicitly after confirming it.
See `MIN_INSPECTED_REFERENCE_SNPS` and `DOMINANCE_THRESHOLD` in [_genome/build_inference.py](../../src/ldsc/_genome/build_inference.py).
Successful inference for one input must not stop evidence collection for the remaining inputs or shards.
Only rows at those positions count as evidence, so a mixture confined to rows away from them escapes detection.
The packaged inference reference covers autosomes 1 to 22 only.
A chromosome it does not cover, such as X, Y or the mitochondrial chromosome, cannot be inferred: it is recorded as unchecked and takes the build resolved from the remaining evidence, without a warning.
An input with rows only on such chromosomes therefore has no checked evidence, and `auto` fails for it until its build is declared.

### Inference method and reference maps

`infer_chr_pos_build()` in `src/ldsc/_genome/build_inference.py` compares input `(CHR, POS)` pairs with four hypotheses: hg19 one-based, hg19 zero-based, hg38 one-based, and hg38 zero-based.
It deduplicates valid pairs, counts a pair as informative only when it matches exactly one hypothesis, and accepts the best hypothesis only when the thresholds above are met.
When the best hypothesis falls short, the error lists the matched counts and fractions for all four hypotheses; [troubleshooting](../user-guide/troubleshooting.md#common-genome-build-could-not-be-inferred) explains how to read them.
Zero-based input is converted to one-based positions before downstream matching; all normalized coordinates used downstream are one-based.

Inference uses the compact packaged reference `src/ldsc/data/hm3_chr_pos_reference.tsv.gz`: 22,000 HapMap3 SNPs, up to 1,000 per autosome, with columns `CHR`, `hg19_POS` and `hg38_POS` (one-based).
Its SNPs are non-strand-ambiguous, unique in both `(CHR, hg19_POS)` and `(CHR, hg38_POS)`, have different hg19 and hg38 positions, and are evenly spaced by hg38 position; no allele-frequency filter is applied.
It is built from the HM3 map with `python tools/hm3/build_hm3_chr_pos_reference.py --curated-map src/ldsc/data/hm3_curated_map.tsv.gz --output src/ldsc/data/hm3_chr_pos_reference.tsv.gz` and loaded once per process by `load_packaged_reference_table()`.
The HM3 map itself (`src/ldsc/data/hm3_curated_map.tsv.gz`, loaded by `ldsc.load_hm3_curated_map()` with columns `CHR`, `hg19_POS`, `hg38_POS`, `SNP`, `A1` and `A2`) is the regression-SNP, restriction and quick-liftover map, not the inference reference; allele-aware keep-list matching uses its `A1` and `A2`.

Evidence collected per input type before a workflow build is resolved (`GenomeBuildCheck` in `src/ldsc/_genome/build_policy.py`):

| Input type | Evidence |
| --- | --- |
| Raw summary statistics (text or gzip) and PLINK BIM files | Coordinate columns are streamed and every row is examined; only rows at positions of the packaged inference reference are kept for inference. |
| Annotation chromosome suites | All selected shards are checked, using applicable metadata before coordinate inference. |
| Parquet artifacts | Concrete build declarations in schema metadata are preferred; otherwise recognized SNP coordinate columns are used. |
| Build-specific coordinate columns | Named hg19 and hg38 positions are declared alternatives, reported under `either build`; the workflow selects the build it needs. |
| Ordinary BED files and rsID-only keep lists | No SNP coordinate inference: BED files inherit the workflow build, and rsID filtering needs no coordinate check. |

An R² matrix directory name is not evidence of its build; use a build-specific R² matrix directory when a workflow needs one build.
R² matrices declare their build in the required `ldsc:sorted_by_build` metadata ([R² matrix format](formats/r2-matrices.md)), read from the Parquet footer without row data; an R² matrix whose build differs from the run's genome build is an error.
Munging resolves the source build before any requested liftover and records only the final output build in the Parquet identity footer of the munged summary statistics; source-build evidence is never reported as the output build.
When inference succeeds, the workflow log records the selected build, the coordinate basis and the support for all four hypotheses.

### SNP keep-list rules

Build validation depends on the SNP identifiers actually used for filtering, not merely on which columns happen to be present in the keep-list.
Apply these rules consistently to user-supplied reference-panel and regression SNP restrictions and other keep-list readers:

| Keep-list type and filtering identity | Genome-build validation |
| --- | --- |
| rsIDs only, with filtering by rsID | Not required; no coordinate build is used by this restriction. |
| Explicit build-specific positions, such as `hg19_POS` | Select the column matching the workflow's build; its declaration supplies the build without coordinate inference. |
| Generic `CHR/POS`, with coordinate filtering and no build declaration | Under `auto`, attempt inference and raise an error if evidence is insufficient. |

Existing valid artifact build metadata remains sufficient evidence under the shared declaration rule above.
When both generic `POS` and a position column matching the resolved build are present, prefer the matching build-specific column.
For example, an hg19 workflow uses `hg19_POS` even when `POS` is also present.
Use generic `POS` only when the matching build-specific column is absent.
An unused generic column does not create a genome-build conflict.
The presence of both hg19 and hg38 coordinate columns represents available alternatives; select the column for the resolved workflow build rather than treating unused alternatives as conflicting inputs.

A generic coordinate keep-list with insufficient inference evidence remains `unresolved` and causes an automatic run to fail, even when the other inputs agree on one build.
It does not inherit the build from those other inputs.
Finish examining the remaining inputs and include the keep-list's flag, path, and inference failure reason in the grouped error and workflow log.
The actionable message asks the user to check the keep-list's coordinate build and explicitly specify `--genome-build hg19` or `--genome-build hg38` for commands supporting that option.
Use `--source-genome-build` for source-build workflows instead; do not suggest an unsupported flag.
A concrete assertion permits an unlabeled generic coordinate keep-list without successful coordinate-based inference, while ordinary input-format and identifier validation still apply.
See the [insufficient-evidence example](../user-guide/troubleshooting.md#common-keep-list-build-could-not-be-resolved).

### Ordinary BED files inherit the workflow build

Ordinary BED interval files are not independently checked for genome build.
Report them as `unchecked`, then interpret their intervals in the workflow's resolved or explicitly declared build.
This is an accepted assumption about compatibility, not an inferred or verified build for the BED file.
An ordinary BED file does not supply build evidence, and its unchecked status alone does not prevent a run whose build is otherwise resolved.
BED's zero-based, half-open interval convention remains unchanged.
Unlike an unresolved generic coordinate keep-list, an ordinary BED file is deliberately unchecked and does not need inference evidence.

### Complete, grouped validation errors

Finish examining every relevant input before raising a genome-build consistency error.
Record a missing, unreadable, or otherwise unusable input and continue examining the other inputs that can be inspected; do not stop at the first mismatch or failed inference.
The report must account for every relevant input, including inputs that agree and ordinary BED files that are deliberately unchecked.
Group the findings by `hg19`, `hg38`, `either build`, `unresolved`, and `unchecked`.
These are user-facing report labels, not a persisted artifact status enum.

| Report group | Meaning |
| --- | --- |
| `hg19` or `hg38` | Available evidence identifies that build; distinguish coordinate inference from a metadata declaration. |
| `either build` | The input offers both builds, such as a table with `hg19_POS` and `hg38_POS` columns or an R² matrix directory with `hg19/` and `hg38/` children; it follows the resolved build and does not establish one. |
| `unresolved` | The input could not be assigned a build; include the reason, such as insufficient informative coordinates or an unreadable file. |
| `unchecked` | Build checking is intentionally omitted; ordinary BED files inherit the resolved workflow build, while rsID-only restrictions used for rsID filtering need no coordinate build. |

List the CLI input flag and the concrete file or shard under each group, with chromosome and evidence source where useful.
Coordinate inference runs on each chromosome of a file; the chromosomes of one file that share an outcome (an inferred coordinate basis, too few informative matches, or no packaged coverage) are listed on one line, such as `raw.tsv [chr1-22]`.
A chromosome below the support threshold keeps its own line with its hypothesis support.
The packaged HM3 map is named `packaged HM3 map (hm3_curated_map.tsv.gz)` instead of its installed path.
When members supplied by one flag disagree, show that flag in each affected group and identify the individual members.
The same flags identify input roles in reports from Python workflows; Python callers set the corresponding configuration fields.
Use a group heading such as "Build evidence across inputs" because not every known build was inferred from coordinates.
State the observed conflict, identify unresolved evidence without pretending it was checked successfully, and explain what the user can do next.
The actionable guidance asks the user to check the listed inputs for a consistent build and gives a command-appropriate explicit assertion example for verified unlabeled inputs when available.
The message must identify the affected input, declared and requested or conflicting builds, and actionable remedies.
The grouped findings belong in the run-aborting message, so users do not need `DEBUG` or repeated failed runs to discover additional input conflicts.
The CLI prints that message once on stderr, and the workflow log records it once in its failure footer; when chromosomes were inferred, the log first lists the report at `INFO` with one line per chromosome.
See the [grouped report example](../user-guide/troubleshooting.md#common-genome-build-consistency-check-failed).

### Command scope

| Command | Evidence and interpretation |
| --- | --- |
| `annotate` | Selected annotation/BIM grids and the supplied gene coordinate catalog declaration; ordinary BED inherits the resolved projection build. |
| Direct `ldscore` | Baseline and prebuilt query annotations, PLINK BIM shards or R² matrix Parquet and sidecar declarations, the gene coordinate catalog when used, and coordinate keep lists. |
| `build-r2-matrix` | All source BIM shards and the source-coordinate keep list, before filtering; genetic maps are selected by the resolved source/emitted build. cM map validation waits until source inference. |
| `munge-sumstats` | Raw source coordinates and the source-coordinate keep list, before QC; explicit `--output-genome-build` remains a separate target. `--infer-only` checks the same source-build declarations and reports conflicts without creating output files. |
| `convert-legacy-ldscores` | Reference declarations or per-chromosome inference establish coordinate identity; weight/annotation declarations must agree. Other unlabeled legacy coordinates remain descriptive because rsID joins transfer reference coordinates to the output. rsID output requires no build inference. |
| `h2`, `partitioned-h2`, `rg` | Coordinate-family saved artifacts must agree; all `rg` traits participate before fitting. No CLI build override. Footerless Parquet remains invalid; legacy text uses panel-owned coordinate projection. |
| `quantile-h2` | Saved LD-score build and resupplied coordinate artifacts must agree; BED inherits that build. No CLI build override. |
| `build-gene-ldscore-index` | Required explicit hg19 or hg38 must agree with the catalog and applicable input declarations; no auto or liftover. Indexed scoring later inherits the immutable index and rejects live configuration overrides. |
| `query-r2-matrix` | Existing concrete build selects/interprets an R² matrix; otherwise R² matrix shard metadata must agree. Pair endpoints are lookup requests interpreted in the selected R² matrix's build, with no separate pair-build inference. |
| `convert-h2-scale`, `plot` | Saved-result consumers; no coordinate-build inference. |

Build metadata describes emitted coordinates.
After munging liftover it is the output build; each R² matrix output records its own emitted build.
Neither should be read as an assertion about the original pre-liftover coordinates.
SNP identity and file-format validation remain separate: an explicit build does not permit invalid alleles, missing required columns, broken sidecar bindings, or incompatible SNP identifier modes.

## Liftover

`munge-sumstats` and `build-r2-matrix` share one chain-file translation and duplicate-coordinate detection, `src/ldsc/_genome/liftover.py`; summary-statistics liftover, including HM3 quick liftover, is in `src/ldsc/_sumstats/liftover.py`.
Workflow-specific options and drop accounting are in the [`munge-sumstats` reference](munge-sumstats.md#liftover-rules) and the [R² matrix tutorial](../user-guide/workflows/r2-matrices.md).
Liftover is available only in coordinate-family modes.

- Chain mapping takes and returns one-based positions; the 0-based coordinates of `pyliftover` are converted on both sides.
- When a position maps to several places, the first hit on the same chromosome is used; a position with no same-chromosome hit is dropped as a cross-chromosome mapping.
- Only `CHR` and `POS` change: the strand of a chain hit is ignored, so alleles are never complemented.
- SNPs whose source or target positions collide are dropped as whole groups; no representative row is kept, because no row of a colliding group is a safer choice than another.
- There is no option to turn colliding positions into an error instead of a drop.
- HM3 quick liftover is available only in munging, because the HM3 map covers only HapMap3 SNPs and cannot lift a full reference panel.

## Design Decisions

### The invariant pair

`GlobalConfig` has two fields that form a constraint pair:

| Field | Purpose |
|---|---|
| `snp_identifier` | one of exactly `"rsid"`, `"rsid_allele_aware"`, `"chr_pos"`, `"chr_pos_allele_aware"` — how SNPs are identified |
| `genome_build` | `"hg19"`, `"hg38"`, `"auto"`, or `None` — coordinate system for CHR:POS |

`GlobalConfig.genome_build` is only meaningful in the `chr_pos` family. In the
`rsid` family it is irrelevant and is silently coerced to `None`. A gene-list
LD-score run is the narrow exception at the workflow level: it separately
selects hg19 or hg38 for interval projection without changing rsID identity
metadata.

`build-gene-ldscore-index` is a second narrow workflow-level exception.
New construction requires an explicit choice among all four SNP identifier modes and an explicit hg19 or hg38 assertion in its own `GeneLDScoreIndexBuildConfig`.
Exactly one cM, kb, or SNP-count window is required, without a default.
In rsID-family modes, ordinary `GlobalConfig` still carries `genome_build=None`; the index independently binds its projection build because gene intervals, region masks, maps, and PLINK positions use that coordinate system.

### Why `chr_pos_allele_aware` is the package default

rsIDs have well-known anomalies: retired IDs, cross-build merges, and
platform-specific artefacts. Coordinate identity makes the coordinate system
explicit, while allele-aware identity reduces accidental merges at the same
rsID or `CHR:POS`. The package therefore defaults to
`chr_pos_allele_aware`.

### Why `"auto"` is the default companion for coordinate-family modes

`"auto"` is the only honest value when the user has not yet specified a genome
build. It encodes "I'll infer the build from data when a workflow needs it"
without silently committing to `hg19` or `hg38`.

`None` is not appropriate as a coordinate-family default because it is
semantically ambiguous — in `rsid`-family modes `None` means "irrelevant"; in
coordinate-family modes `None` would mean "missing required information."
Using the same literal for two opposite semantics is confusing and error-prone.

### Identity semantics

The `SNP` column of an LD-score directory is a carried label, not necessarily a dbSNP rsID.
For a synthetic `base` annotation it is the reference panel's `.bim` `SNP` value, carried through the R² matrix sidecar, so a panel built from IDs such as `22:10684250:C:G` shows those strings; with explicit baseline annotations, the annotation files' `SNP` labels are kept and the reference panel only filters and aligns rows.

Annotation files may omit both `A1` and `A2`, even in allele-aware modes; annotation rows then match by base SNP identity, and LD-score calculation takes the alleles from the reference panel.
An annotation file with only one of the two allele columns is rejected.

Mode names, base-mode identity and allele-aware key construction are defined in [SNP identifier modes](formats/column-schema.md#snp-identifier-modes).

Allele-aware modes require usable `A1/A2` on package-written identity artifacts: munged summary statistics, reference-panel metadata, R² matrix sidecars, and LD-score directories.
They drop missing, invalid/non-SNP and identical allele pairs, multi-allelic base-key clusters, and duplicate effective-key clusters ([duplicate SNP identity policy](formats/column-schema.md#duplicate-snp-identity-policy)).
This identity cleanup runs on the rows a SNP restriction keeps: `--ref-panel-snps-file` in `ldscore --plink-prefix` and `build-r2-matrix`, and the summary-statistics SNP keep-list in `munge-sumstats`, apply first.
A position is therefore multi-allelic only when more than one of its allele pairs passes the restriction, and an allele-bearing restriction that lists one allele pair of a multi-allelic position keeps that SNP in both reference-panel commands.
A/T and C/G pairs are valid identities and are kept; only signed uses treat their strand as unknown.

Multi-allelic base-key clusters are dropped because allele-aware modes exist for safer merging, not for retaining multi-allelic sites.
Computing LD scores over retained same-position clusters would need its own design for same-position pair semantics, LD-window traversal, and R² endpoint indexing.
That design must also revisit the R² matrix `--ld-wind-snps` ordering of same-position SNPs, which relies on this drop; see [`--ld-wind-snps` counts R² matrix rows](formats/r2-matrices.md#37-ld-windows-and-sidecar-values-in-ldscore).

### Validity table

| `snp_identifier` | `genome_build` | Valid? | Notes |
|---|---|---|---|
| `rsid` / `rsid_allele_aware` | `None` | yes | only valid rsID-family state |
| `rsid` / `rsid_allele_aware` | `"auto"` | **raise** | auto-inference is meaningless without coordinates |
| `rsid` / `rsid_allele_aware` | `"hg19"` / `"hg38"` | warn + coerce to `None` | build is irrelevant in rsID-family modes |
| `chr_pos` / `chr_pos_allele_aware` | `None` | **raise** | fix-it message: "Pass genome_build='auto' to infer from data." |
| `chr_pos` / `chr_pos_allele_aware` | `"auto"` | yes | `GlobalConfig()` default companion |
| `chr_pos` / `chr_pos_allele_aware` | `"hg19"` / `"hg38"` | yes | concrete coordinate-family state |

`__post_init__` enforces this table. The coordinate-family `None` raise
converts a latent error into an early, actionable failure.

The rsID-family warning is for a build the caller supplied to `GlobalConfig`.
Reference panels always record their build, and an rsID-family run drops that recorded build without a warning (`_artifact_global_config()` in `src/ldsc/_refpanel/adapters.py`).

---

## Default State

```python
GlobalConfig()
# → snp_identifier="chr_pos_allele_aware", genome_build="auto"
```

The process-wide registry and `reset_global_config()` both return `GlobalConfig()`.

---

## Per-Workflow Behavior

### CLI: stricter than the Python API

CLI `--genome-build` defaults to `None` in most workflow parsers. A CLI user in
a coordinate-family mode must type `--genome-build auto` (or a concrete build)
explicitly unless that workflow can infer the build from another current
artifact. `munge-sumstats` is the exception: its raw source build defaults to
`--source-genome-build auto`, and coordinate-family runs require the user to
choose the final build with `--output-genome-build`.
This is intentional: CLI users benefit from the choice being visible in their
shell history and scripts. The API and CLI have different ergonomic defaults
because they serve different user models.

| Workflow | Identifier default | Genome-build default | Notes |
|---|---|---|---|
| `annotate` | `chr_pos_allele_aware` | `None`; the gene-list route treats omission as `auto` in every mode | The BED route in coordinate-family modes requires `--genome-build`; rsID-family BED runs need no build (`_annotation/annotate.py`, `_annotation/builder.py`). |
| `munge-sumstats` | `chr_pos_allele_aware` | source: `auto`; output: required for coordinate-family modes | Pass `--output-genome-build hg19` or `--output-genome-build hg38`; the raw source build is inferred unless `--source-genome-build hg19/hg38` is supplied. rsID-family modes reject source/output/liftover build flags and store `genome_build=None`. Requires usable `A1/A2`; rerun with `--snp-identifier chr_pos` or `--snp-identifier rsid` to run without allele-aware identity. |
| `ldscore` | `chr_pos_allele_aware` | `None`; gene-list route treats omission as `auto` | Coordinate-family modes require a concrete/inferred build. In rsID-family modes, gene-list projection also requires a build, and a concrete `--genome-build` selects the `--regr-snps-exclude-regions` presets; shared rsID artifact metadata remains `genome_build=None`, and the build never enters `GlobalConfig`, so no warning is printed (`_requested_global_config()` and `_regression_region_build()` in `src/ldsc/_ldscore/workflow.py`). |
| `build-r2-matrix` | registry or `--snp-identifier` | **ignored** | Uses `--source-genome-build` (separate field); `GlobalConfig.genome_build` is never consulted. |
| `h2`, `partitioned-h2`, `rg` | registry at construction | registry at construction | Current Parquet uses footer provenance. Legacy `.sumstats[.gz]` is treated as rsID lookup input and projected onto the LD-score directory's identity; footerless Parquet is rejected. |
| `convert-legacy-ldscores` | `rsid` | `auto` evidence | Output identity is restricted to allele-unaware `rsid` or `chr_pos`. rsID output remains buildless; `chr_pos` output requires an inferred or explicit build for the reference LD-score files. |
| Python `run_ldscore()` wrapper | registry | registry (`"auto"`) | Inherits `chr_pos_allele_aware + auto` from the registry; `auto` is resolved to `hg19`/`hg38` during inference. |

### `build-r2-matrix` isolation

`build-r2-matrix` is intentionally isolated from `GlobalConfig.genome_build`.
The PLINK source build is owned by `R2MatrixBuildConfig.source_genome_build`
and defaults to `"auto"`, which checks every `.bim` shard together with coordinate-based SNP restrictions. This keeps the R² matrix building
workflow self-contained: it neither reads nor writes the global genome-build
assumption. The `GlobalConfig` that `build-r2-matrix` constructs internally holds
`genome_build="auto"` only to satisfy the construction invariant; that value is
never consumed by the workflow.

---

## Regression Provenance Hierarchy And Downgrade

Regression workflows (`h2`, `partitioned-h2`, `rg`) can see three independent
`GlobalConfig` sources for any given run:

1. The LD-score root metadata snapshot — `LDScoreResult.config_snapshot`
2. The reconstructed summary-statistics artifact snapshot — `SumstatsTable.config_snapshot`
3. The runner's live `self.global_config` — from the process registry at construction time

Coordinate-family regression checks the LD-score directory and all participating traits before fitting.
Known artifact snapshots establish builds; suitable in-memory objects without a concrete build use coordinate inference.
Conflicting or unresolved builds produce one grouped error.
The runner's live configuration does not override saved artifact provenance.

Effective identifier resolution selects the mode in priority order:

```
LD-score snapshot → summary-statistics snapshot → runner config → "chr_pos_allele_aware" fallback
```

The runner's live config is only the fallback for manually constructed in-memory
objects that do not carry provenance. Package-written disk artifacts must carry
current identity provenance, and persisted provenance always dominates.

By default, regression requires exact mode compatibility when both artifacts
carry current provenance. `--allow-identity-downgrade` is regression-only. It
allows same-family allele-aware/base mixes to run under the base mode, with
drop-all duplicate filtering recomputed under that base mode. rsID-family and
coordinate-family modes never mix. Original modes and dropped duplicate counts
are logged, not persisted in detail metadata.

### Failure modes by provenance state

| LD metadata | Summary-statistics snapshot | Outcome |
|---|---|---|
| `rsid` | `rsid` | Pair check passes; merge uses `SNP` column. Runner's `chr_pos_allele_aware+auto` default is ignored. |
| `rsid_allele_aware` | `rsid` | Raises unless `--allow-identity-downgrade`; with downgrade, merge uses `SNP` and base-mode duplicate cleanup. |
| `rsid` | `chr_pos` | Error: rsID-family and coordinate-family modes cannot mix. |
| `chr_pos_allele_aware` | `chr_pos_allele_aware` | Pair check passes; merge uses `CHR:POS:<allele_set>`. |
| `chr_pos_allele_aware` | missing current provenance | Package-written summary statistics are rejected; regenerate them with the current LDSC3 package. |
| missing current provenance | missing current provenance | Package-written artifacts are rejected; manually constructed in-memory objects without provenance fall back to runner config and still undergo column/allele validation. |

The key implication: on-disk provenance is transparent to the
`chr_pos_allele_aware + auto` registry default. An rsID-keyed pipeline whose
artifacts carry current production snapshots continues to work correctly
without any user intervention.

### Empty-merge diagnostic

When the merge of summary statistics and LD scores retains no SNPs, regression stops with an input error before fitting.
`_prepare_h2_inputs` (h2 and partitioned-h2) and `_rg_dataset` (each rg pair) in `src/ldsc/_regression/alignment.py` raise it.
The message names the effective SNP identifier mode, the summary-statistics source path (or trait name) and the number of LD-score rows, and links the troubleshooting section [regression: no SNPs remain after merging regression inputs](../user-guide/troubleshooting.md#regression-no-snps-remain-after-merging-regression-inputs):

```
h2 regression retained no overlapping chr_pos_allele_aware SNPs after merging summary statistics
'sumstats.parquet' with 45321 LD-score rows. Most likely the summary statistics and LD-score
directory use different SNP identifiers or genome builds. ...
```

The message does not print the registered `GlobalConfig`, which is only the fallback for in-memory objects without provenance.
