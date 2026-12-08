
# Lessons

Last updated on: 2026-12-07

## Refactoring must preserve attribution outside removable banners

- Summary/root cause/correction: Parser docstring replacement and munging-banner removal dropped upstream notices during refactoring; preserve them as source notices, carry credit through extracted helpers, and check that LICENSE and NOTICE ship in both distribution formats.

## Streamed summary assembly must preserve its schema

- Summary/root cause/correction: Reconstructing a batch summary from per-source pandas Series preserved repeated row labels and inferred plain integer types; reset the shared row index and explicitly retain nullable count and diagnostic dtypes before publishing or comparing summaries.

## Wrapper retirement must account for unmigrated callers

- Summary/root cause/correction: Mechanical wrapper removal during a staged migration left an active caller and an empty import block; search every call site before retirement, replace still-needed forwarding calls directly, and parse edited modules before running the affected suite.
- Recurrence: Removing the last imported symbol during schema-helper consolidation again left an empty parenthesized import; remove its entire import statement and parse every edited module immediately, including import-only edits.

## Parser defaults must not be obtained by parsing invented required paths
- Summary/root cause/correction: Python wrappers for LD-score and reference-panel workflows parsed fake required paths (`placeholder`/`out`) to obtain argparse defaults, which let omitted user arguments become unintended filesystem targets; collect action defaults directly and validate required wrapper arguments before constructing the namespace.

## Cleanup-capable preflights must declare every artifact the current run will write
- Summary: A direct partitioned LD-score overwrite successfully wrote
  `ldscore.overlap.parquet`, then the workflow's post-success stale-artifact
  cleanup deleted that newly written file while `metadata.json` still pointed
  to it.
- Root cause: The direct workflow performs an early preflight before expensive
  computation and the canonical writer performs a second exact preflight. The
  early preflight's `owned_paths` included overlap, but its `produced_paths`
  prediction omitted overlap. With overwrite enabled, the pre-existing overlap
  was therefore captured as stale; path identity meant the later cleanup
  unlinked the replacement written at the same location.
- Correction: Declare artifact ownership once per directory writer and share it with early preflight, including chromosome drop reports; discard early stale predictions and let the final writer reconcile actual production. Cover write/overwrite/reload transitions, checking metadata-listed files, regenerated reports, obsolete overlap removal, and unrelated-file preservation.

## Regression-weight LD scores belong in the shared PLINK projection pass
- Summary: Direct PLINK LD-score calculation and gene-index construction projected baseline/query annotations first, then reset the genotype cursor and recomputed the same correlation blocks for the one-column regression-SNP mask.
- Root cause: The regression-weight output was treated as a separate result family instead of one more annotation projection, obscuring that `ldScoreVarBlocks` recomputes genotype correlations on every call.
- Correction: Append the binary regression mask after all ordinary annotation columns, call `ldScoreVarBlocks` once, then split partitioned scores from `w_ld`; keep the separately reset gene-atom batch calls because those bound index-builder memory.

## Inferred projection builds must reach coordinate-based sibling features
- Summary/root cause/correction: rsID gene-list runs inferred `gene_catalog_build` but default region exclusions consulted only build-independent identity metadata, so reuse the concrete projection build for named regions and cover the combined path rather than testing normalization and exclusion resolution separately.

## scipy CSR @ dense accumulates in the operand dtype — use float64 for LD-score scatter
- Summary: Replacing `np.add.at` with a scipy.sparse CSR `U @ annot` for the parquet LD-score scatter lost ~3e-3 precision (above the int16 quantization floor) when `U.data`/`annot` were float32.
- Root cause: scipy's CSR·dense SpMM sums each row in the operand dtype; float32 operands accumulate hundreds of within-window terms in float32. `np.add.at` had hidden this by accumulating into a float64 `cor_sum` even from float32 products.
- Correction: build `U.data` and cast `annot` to float64 before the SpMM (`cor_sum = annot64 + U@annot64 + U.T@annot64`). Float64 SpMM is exact vs a float64 reference and still ~75x faster than `np.add.at`; the only cost is 8-byte CSR data (12*K bytes/chunk instead of 8*K).

## Manual dataclass reconstruction silently drops newly-added fields
- **Summary:** A new `LDScoreResult.overlap` field was written to disk but missing
  from the result returned by `run_ldscore`.
- **Root cause:** `_replace_result_output_paths` rebuilt `LDScoreResult(...)` by
  listing every field by hand, so it dropped `overlap` (added later). The writer
  ran before this rebuild, so the sidecar existed but the returned object lost it.
- **Correction:** Use `dataclasses.replace(result, ...)` instead of manual
  field-by-field reconstruction so future fields carry over automatically. An
  end-to-end test (write to disk + assert the returned result) caught what every
  unit test missed.

## MAF `>` carried an implicit monomorphic-SNP guard in the PLINK reader
- **Summary:** Flipping the genotype MAF filter from strict `>` to inclusive
  `>=` (threshold-boundary harmonization) silently broke monomorphic-SNP
  exclusion and changed golden LD outputs.
- **Root cause:** `plink_bed.py` used `np.minimum(f, 1 - f) > mafMin` with the
  default `mafMin=0`. The strict `> 0` did double duty: it applied the user MAF
  floor *and* dropped monomorphic (folded MAF == 0, zero-variance) SNPs. Pure
  `>= 0` keeps those invariant SNPs, so polymorphic count `m` and the normalized
  genotype matrix changed (golden `m`: 4 → 6).
- **Correction:** Separate the two concerns — keep `maf > 0` as an explicit
  monomorphic guard and apply the user floor inclusively: `maf > 0 and
  maf >= mafMin`. Other MAF sites did not need this (their thresholds are
  skipped when unset, or default to 0.05 which is always > 0).
- **Takeaway:** Before flipping a comparison operator, check whether the
  boundary value (here, 0) encodes a second invariant beyond the nominal
  threshold.

## Key/row alignment is not genomic ordering — verify order at the boundary
- **Summary:** While auditing CHR:POS sort dependencies, I claimed legacy `.bed`
  ldscore mode was an unguarded gap (raw `.bim` order flowing into the
  forward-only `get_block_lefts` window) and that the regression merge would put
  sumstats into LD-score order. Both were wrong on mechanism.
- **Root cause:** I reasoned about *upstream* order instead of tracing it. (1)
  `compute_chrom_from_plink` discards `.bim` order: `keep_snps` is built from the
  already-sorted annotation metadata, `PlinkBEDFile.__filter_snps_maf__` preserves
  `keep_snps` order, and the panel merge is `sort=False` — so `geno_meta` is sorted
  by construction. (2) `pd.merge(left, right, how="inner", sort=False)` aligns
  *values* by key but keeps the *left* frame's row order; a key match never adopts
  the right frame's order.
- **Correction:** For the window precondition, add a boundary tripwire
  (`validate_window_positions_sorted`, raises `LDSCInternalError`) rather than
  trusting upstream sorts. For jackknife block order (Gap C), make the
  genomically-sorted LD-score frame the *left* side of the merge so the result
  inherits its order — in every identifier mode, since the order originates from
  the LD-score artifact, not the sumstats.
- **Takeaway:** "Aligned" ≠ "ordered." When a downstream step needs genomic order
  (two-pointer windows, contiguous jackknife blocks), assert it at the boundary or
  establish it by construction at the point of use; do not infer it from an
  upstream sort you did not trace.

## Squash-merging `restructure` into `main`: apply the diff, not `git merge --squash`
- **Summary:** A plain `git merge --squash restructure` onto `main` produced
  spurious conflicts and resurrected files that `restructure` had deleted.
- **Root cause:** `main` is a chain of independent squash commits, so it shares
  no real ancestry with `restructure`. The 3-way merge base is stale, so git
  treats `restructure`'s deletions as `main`-side additions and re-adds them
  (e.g. `misc/generate_pgc_top50_munge_commands.py`).
- **Correction:** Reset `main` to `origin/main`, then make its tree exactly equal
  the authoritative `restructure` tip via
  `git diff --binary origin/main restructure | git apply --index`, verify
  `git diff restructure` is empty, and commit one `Squash merge restructure`.
  Full runbook in `docs/dev/release.md`.
- **Takeaway:** When two branches share content but not history (squash/rebase
  workflows), do not rely on 3-way merge; reconstruct the target tree
  deterministically from the authoritative side and assert tree-equality.

## Missing metadata must be explicit in reusable whitespace-parsed tables
- **Summary/root cause/correction:** `ldsc annotate` wrote empty `CM` fields that regex-whitespace readers collapsed, shifting every query annotation left and filling the final column with NaN; write `CM=NA`, require numeric non-missing annotation values at the shared loader seam, and cover the writer-to-LD-score-parser round trip with distinguishable columns.

## Adapter correctness must reach the production numerical path

- Summary/root cause/correction: Raw R² metadata was resolved by the panel adapter but bypassed by the chromosome workflow, silently omitting bias correction; make `RefPanel.prepare_chromosome` the shared production/test path for aligned rows, windows, and reader policy, then assert known ordinary and regression-weight scores through the public calculator; keep physical BIM/BED indices through sorting and close chromosome readers on success or failure.

## Numerical error policies belong around the operations that need them

- Summary/root cause/correction: Import-time `np.seterr` calls made behavior depend on import order, while eager `np.where` division crashed zero-variance quantile tests under strict settings; preserve caller policy, scope required estimator exceptions with `np.errstate`, and use masked division for undefined quantile tests.

## Read-only CLI modes must bypass the entire failure-marker lifecycle

- Summary/root cause/correction: The overwrite marker wrapper treated argparse's successful help exit as a failed run; exclude help and inference-only parsing checks from the marker scope and verify absent directories and existing markers remain untouched on success and failure.
- Recurrence: An argument-parsing error with `--overwrite` (a misspelled or missing option) created the output directory and a marker reading `SystemExit: 2`, because the marker helper treated every `BaseException` as a failed run; `overwrite_failure_marker` now re-raises `SystemExit` without touching the output scope, and `tests/runtime/test_failure_markers.py` covers argument-parsing errors for a workflow-parsed, a CLI-parsed and a derived-destination command.

## Munging summaries must use parser accounting

- Summary/root cause/correction: Munging discarded chunk QC counters and reconstructed input counts from physical lines while returning provenance through mutated parser attributes; return a typed result with parser row counts, exclusive stage removals, and provenance, and test conservation on raw files containing blank lines and overlapping rejection reasons, including bad-allele rows deferred by keep-list filtering to final identity cleanup.

## Test runners that share pybedtools temporary files must run sequentially

- Summary/root cause/correction: Concurrent pytest and unittest runs intermittently lost BED overlap files because `pybedtools.cleanup(remove_all=True)` deletes other processes' files in the shared temporary directory; run these compatibility checks sequentially or isolate their temporary roots.

## Empty batch members can change pandas boolean-mask dtype

- Summary/root cause/correction: Concatenating empty and populated gene lists coerced an internal boolean column to object, so bitwise inversion produced integer indices instead of a boolean mask; use an explicit boolean comparison and test mixed empty/nonempty batches through the real workflow.

## Import rewrites need compilation, not only AST parsing

- Summary/root cause/correction: Mechanical import edits left empty import groups and later moved future imports below ordinary imports; AST parsing did not catch the latter, so compile every edited module before running behavioral tests and preserve future-import placement.


## A saved workflow result must detach from its construction owner

- Summary/root cause/correction: Standalone annotation finished writing but retained private preparation shards through the returned bundle, so successful CLI runs left scratch behind; return persistent query descriptors with original baseline dependencies, defer any later read preparation, close the construction owner before return, and verify both immediate scratch cleanup and saved-query reads after original gene inputs are removed.

## Float32 reduction order can invalidate aggregate metadata

- Summary/root cause/correction: A completion audit found batch-dependent quantitative annotation counts after column-major inputs became detached row-major reads and row tiles were reduced separately in float32; reduce normalized annotation values in float64 and verify signed/high-offset counts against independent `math.fsum` values across batch widths and C/F layouts without loosening tolerances. LD-score equivalence on binary fixtures does not establish quantitative count equivalence. The completion review that found it was removed from the tree; see `git show 479fc4d:docs/audits/annotation-memory/completion-review.md`.
- Recurrence (2026-11-04): `build-gene-ldscore-index` still summed baseline counts in float32 through `compute_counts`, so a continuous baseline column gave counts about 1e-5 off the direct `ldscore` counts (`23610614` takes them from the float64 `annotation_statistics` call).
  The direct-versus-indexed parity test used only an all-ones `base` column, so it could not see the gap.
  Any parity test of counts or annotation metadata needs a continuous annotation column checked against `math.fsum`.

## Optional coordinates must not shift frequency columns in TSV

- Summary/root cause/correction: Frequency round-trip testing exposed blank CHR/POS fields collapsing under the whitespace sumstats reader and shifting Z/N/FRQ; serialize missing fields as `NA` and verify emitted Parquet and gzip TSV preserve selected frequency, including values above 0.5 and sub-three-decimal precision.

## Worker-initialization tests must restore package logging

- Summary/root cause/correction: Calling the pool initializer in the pytest process left the LDSC logger at WARNING and suppressed later INFO capture; scope its logging changes with `caplog.at_level(..., logger="LDSC")` and verify the formerly failing test order.

## Packaged HM3 restriction includes allele identity

- Summary/root cause/correction: Documentation described the packaged HM3 keep-list as allele-free after inspecting the coordinate-only inference view; the full curated map contains A1/A2. Inspect the actual restriction resource and reader, document allele-aware matching, and validate synthetic munging fixtures with compatible reference alleles or explicit base identity.

## Tutorial correlation plots need finite jackknife uncertainty

- Summary/root cause/correction: The 20-SNP rg tutorial produced finite rg with NaN SE because one delete-block heritability product was negative; increase the synthetic Z magnitudes to keep these toy fits positive, assert finite rg/SE before plotting, and execute every tutorial code cell without weakening the plotting validation.

## Diagnostic scratch must follow execution ownership

- Summary/root cause/correction: Prebuilt query batches reused the long-lived input workspace for per-batch drop reports, so completed diagnostics accumulated despite releasing query tables; give every execution batch its own scratch owner, including batches requiring no query projection, and assert earlier diagnostic paths are gone before the next batch.

## NumPy raw staging needs contiguous row tiles

- Summary/root cause/correction: Replacing numeric pickles with raw staging initially slowed wide annotation scans because `ndarray.tofile()` wrote pandas' column-major blocks element by element; convert each bounded tile with `np.ascontiguousarray()` before writing and benchmark scan time separately from downstream reads.

## PLINK filename parsing must be shared across workflows

- Summary/root cause/correction: Dotted chromosome prefixes failed in gene-index construction while direct LD scores worked because filename-based discovery stripped `.22` with `Path.stem` and a separate preflight had already switched to BIM contents; centralize PLINK discovery, trio validation, and chromosome assignment, pass resolved mappings to workers, and test equivalent token forms through both numerical workflows.
- Recurrence: `build-r2-matrix` still named its failure marker from the prefix's file name after its log, metadata and output ownership had moved to BIM contents, so a prefix such as `panel` holding chromosome 22 left `RUN_FAILED.txt`, and a successful job for another chromosome in the same output directory deleted it.
  The marker now opens after `R2MatrixBuilder._inspect_inputs()` and uses `_is_chromosome_scoped_invocation()`; see `test_a_chromosome_job_never_removes_another_chromosomes_marker` in `tests/runtime/test_failure_markers.py`.

## Failure markers must not block their own retry

- Summary/root cause/correction: A failed gene-index overwrite created a marker-only output directory that the next run rejected as unrecognized; both preflight and publication used a diagnostics predicate that omitted `RUN_FAILED.txt`. Recognize the regular root marker alongside owned diagnostics, preserve rejection of unrelated contents, and test repeated failure followed by successful publication and marker removal.

## Output ownership must cover normalization and recovery

- Summary/root cause/correction: A package-wide retry audit found raw-path logs/audits/scratch and markers diverging from normalized result roots, CLI markers choosing the first repeated destination, and index recovery rejecting its own marker while diagnostic scans overlooked empty directories and symlinks; reuse normalized destinations, follow argparse's final value, share index preflight, inspect every diagnostic entry, and test the existing owned-backup recovery with a retained failure marker.
- Recurrence: the CLI's own marker scope, read from raw arguments, treated `--output-dir ""` as the working directory and wrote `RUN_FAILED.txt` there; markers now come only from the workflows' parsed scopes, and an empty destination is rejected outright (see "An empty destination is the working directory").

## Worker counts need one CPU-budget policy

- Summary/root cause/correction: The thread-option audit confirmed that gene-index construction used machine-wide CPU counts while both LD-score modes used CPU affinity, and only indexed-query API calls rejected non-integer thread values; share validation and worker resolution, then select inline execution from the resolved count. Implemented in `_parallelism.py` and verified through real builds and both scoring workflows under restricted affinity, including effective-one executor avoidance. The audit was removed from the tree; see `git show 479fc4d:docs/audits/2026-09-14-thread-option-consistency.md`.

- Recurrence: A query-specific resolver introduced extra CPU/SLURM caps after the shared policy was established; reuse `_resolve_worker_count` with the bounded query work count, and test partitioned fitting alongside direct/indexed LD scoring and index construction under the same affinity and scheduler settings.

## Preflight must preserve every supported input route

- Summary/root cause/correction: Staged preflight integration initially used unresolved munging state and assumed only the root fitted-model metadata layout; move consumers with their path dependencies, reuse existing scalar/group and model-layout policies, and test all supported entry routes before treating an early gate as equivalent to the content loader. Keep input validation separate from output authorization and retain collected repair records on early failures.

## Full-data rank does not establish jackknife identifiability

- Summary/root cause/correction: A partitioned-h2 query supported in one genomic block passes the full-data check but loses its coefficient when that block is deleted; independently constructed equal-row blocks reproduce this without batch sharing. Report failed solves with query/block/rank/support context and retain LD-score panel coordinates for rsID-only trait diagnostics; keep strict publication by default and allow explicit continuation with an attempted-query ledger. A pseudoinverse or automatic repartitioning does not establish valid uncertainty estimates.

## Structured exceptions need an explicit process transport contract

- Summary/root cause/correction: A spawned query returned a singular-jackknife exception that failed to unpickle in the parent because default exception pickling passed its message into a structured constructor; preserve failures, block count, separators, and notes through `__reduce__`, and test strict/continue behavior through real worker processes.

## Native thread-limit tests must identify the actual backend

- Summary/root cause/correction: A worker thread-limit assertion passed vacuously because `threadpoolctl` returned no libraries for Apple Accelerate; inspect NumPy's linked backend and verify Apple's runtime BLAS/LAPACK threading mode directly, using its macOS 15 setter or an inherited launch-time limit on older macOS.


## Per-object summaries can still overwhelm batch logs

- Summary/root cause/correction: Query phase boundaries, forced source updates, and one exclusion summary per gene list bypassed time throttling and grew with input count; move INFO progress to collection/batch owners, count actual outcomes, keep row detail in diagnostics, and test both many-small-input volume and inline/parallel results. Preserve explicit batch/chromosome boundaries and failure evidence.

## Process-pool crash tests must use the executor's exception hierarchy

- Summary/root cause/correction: Direct LD scoring caught `multiprocessing.ProcessError` for worker crashes, and its test raised the same unrelated exception, so both missed real `concurrent.futures.process.BrokenProcessPool` failures; catch the executor's actual exception, include initial task submission in the handler's scope, and verify submission/result failures preserve the original cause in the workflow error.

## Serial child execution requires serializable fitted results

- Summary/root cause/correction: The two-step regression path constructed its jackknife namedtuple inside the fit method, so a real serial child could compute the correct result but could not return it through process transport.
  Define the unchanged record schema at module scope and test a complete serial baseline fit across the process boundary; numerical equivalence alone does not test transport.

## Spawned-worker probes belong inside the child

- Summary/root cause/correction: Parent-only mocks stopped observing calculation after serial work moved into spawned children.
  Exercise mocked algorithm bodies through explicit local unit-test seams, and install importable child probes for resource, failure, and transport integration checks.

## Compare canonical paths when recognizing owned log handlers

- Summary/root cause/correction: On macOS, temporary paths spelled with `/var` and `/private/var` referred to the same open LD-score log but compared unequal.
  Resolve both handler and requested paths before deciding whether a workflow already owns the log; this avoids incorrectly rejecting the current run during nested output preflight.

## Input errors must retain their failed check and original causes

- Summary/root cause/correction: A missing literal sumstats path fell through chromosome-suite expansion and became a bare pathname, while the input gate discarded the original exception; guard suite expansion by an explicit `@`, retain captured causes, and report the failed path check and repair without duplicating its pathname.
  Verify the CLI, diagnostic table, and chained file traceback with synthetic inputs, and preserve failure counts and subsecond elapsed time in short runs.
- Recurrence (2026-11-06): `InputGate.check` reports an `LDSCInputError` chained from a `FileNotFoundError` with the generic "path resolution found no matching file" wording, which replaced the LD-score manifest's own message naming the missing query Parquet (`86b57aa4` raises it without that chain).
  Changing the cause chain also changed the issue's `reason` and repair columns, because the gate classifies by the cause; assert the reason column whenever an error's chain changes.
  Other errors chained this way inside a gate were not audited.

## Batch width does not bound fragments produced before consumption

- Summary/root cause/correction: Indexed chromosome tasks wrote every query batch before parent assembly began, so temporary float64 scores scaled with all requested queries and assembly retained genome-wide copies.
  Schedule one batch at a time through a persistent pool, stage lossless float64 chromosome Parquet, and consume/delete each fragment before advancing.
  Combine exact float64 variation summaries before pruning and public float32 conversion, and wait for running workers before batch cleanup.
  Tests must measure outstanding fragments and object lifetimes, not just multiplication width or a falling RSS trace.
  File-cache dominance in historical Slurm peaks remains unproven without anonymous/file-cache measurements.

## Reader fixtures must include the writer's real manifest

- Summary/root cause/correction: Quantile tests supplied hand-built query metadata without `files`, hiding a preflight path error.
  The real partitioned writer records file paths relative to the aggregate result root, but the reader prepended the nested query directory again and rejected valid files.
  Resolve those manifest paths from the aggregate root and test annotation, BED, and gene-list quantile reconstruction from actual writer-produced artifacts, including shared metadata.
- Recurrence (2026-11-04): R² matrix sidecars start with `# ldsc:<key>=<value>` identity lines, and `quantile-h2` read `--ref-metadata-sources` with a private pandas reader that did not skip them, so the documented R² matrix route failed with a misleading missing-column error.
  Three readers of the same files kept their own header handling, and no consumer test used a file from the real writer.
  `0f494419` reads them through a shared `_core.identifiers` helper, `open_identity_table` since `479d900d`, and tests with a sidecar written by the production writer.

## Reusable annotation families must share the cleaned grid

- Standalone annotation removed duplicate SNP identities from generated queries while retaining the original baseline files as downstream inputs.
  The LD-score reader checks row alignment before identity cleanup, so those inputs could fail despite coming from one annotation run.
  Export supplied baseline values and generated queries from the same cleaned grid, and return handles to the exports.
  BIM-only projection has no supplied baseline values and must not fabricate any.
  Verify downstream scoring after deleting the original baseline input, including continuous-value preservation; see `tests/annotation/test_annotate_grid.py`.

## Identifier failures must not hide independent query-name failures

- Standalone annotation aborted on rejected gene identifiers before checking source-derived query names, hiding simultaneous baseline or reserved-name collisions from both the terminal and source summary.
  Check names from resolved declarations and validated annotation headers before the fatal gene-list gate, then write the enriched diagnostics and raise once.
  Preserve resolver-owned duplicate-name reasons and stop before grid preparation or projection.
  Verify terminal messages, saved audits, and preparation boundaries together; see `tests/annotation/test_annotate_preflight.py`.

## Build-specific column specifications must not declare generic POS

- Summary/root cause/correction: Both build-specific restriction specifications used `POS` as their canonical field, so asking whether hg19/hg38 columns existed classified a generic `POS` column as both declarations and bypassed coordinate inference.
  Give build-specific specifications their own canonical column names, prefer the matching declaration, and test ordinary generic, named, and alternative-column inputs through the workflow build check.
  Keep build evidence collection separate from the reader's final column selection; see `tests/genome/test_genome_build_policy.py`.

## Read-only commands must bypass writes before argument parsing

- Summary/root cause/correction: Registering a read-only helper in the shared CLI also admitted it to failure-marker handling, which examines raw `--overwrite` and `--output-dir` arguments before the command parser rejects them.
  Exclude read-only helpers from that lifecycle before parsing; test rejected write options against an existing input directory and assert that no failure marker or other file appears.
  Internal-error advice must also omit workflow-only logging options and stale workflow-log pointers for the helper; see `tests/genome/test_genome_build_inspection.py`.

## Recorded run settings must come from the artifact that binds them

- Summary/root cause/correction: Indexed LD-score output rebuilt its `GlobalConfig` with a literal `== "rsid"` comparison and hardcoded the common-SNP threshold as 0.05, so every allele-aware index was recorded as `chr_pos` and every `--common-maf-min` as 0.05; regression then rejected allele-aware summary statistics against those LD scores.
  The index already stored the correct values, and the only direct-versus-indexed test used `rsid` at 0.05, the one setting where the rebuilt values were right.
  Read recorded settings from the artifact that binds them (`LoadedGeneLDScoreIndex.global_config` and `count_config`), keep a mode-family rule in one helper, and give parity tests a non-default mode and threshold; see `test_indexed_output_records_the_index_identity_and_common_threshold` in `tests/ldscore/test_gene_query_integration.py`.

## Re-raising handlers must catch the exception the wrapped call raises

- Summary/root cause/correction: Seven config constructors wrapped `normalize_genome_build()` or `normalize_snp_identifier_mode()` in `except ValueError` to add the field name and its valid values, but the normalizers raise `LDSCConfigError`, which is not a `ValueError`; every handler was dead, so users saw a generic message that named the wrong field and offered `'auto'` where only hg19 or hg38 is valid.
  Catch the exception type the wrapped function documents or raises, and test the message a user sees, not only the exception class; see `test_invalid_build_or_mode_reports_the_configs_own_message` in `tests/core/test_config_identifiers.py`.

## Recorded input paths must be absolute where later commands reopen them

- Summary/root cause/correction: `h2` and `partitioned-h2` recorded `--ldscore-dir` as typed, and `metadata.setdefault()` let a caller's relative value replace the absolute directory derived from the loaded LD scores; `quantile-h2` then guessed a base directory and could silently read a same-named folder in its own working directory.
  Resolve a recorded path against the working directory at the moment it is recorded, and make the reader reject a relative value instead of guessing; see `test_commands_record_the_absolute_ldscore_directory` and `test_loader_rejects_a_relative_ldscore_directory`.

## Full-suite runs on exported copies need the workspace `resources/`

- Summary/root cause/correction: A full pytest run on a `git archive` export outside the workspace reported five `build-r2-matrix` tests as skipped ("resources directory is not available from this workspace"), because `_find_resources_root()` in `tests/refpanel/test_r2_matrix_builder.py` searches the test file's parent directories for `resources/`, which lives in the workspace, not in the repository.
  Before running an exported copy, link the workspace `resources/` into a parent of the export, check the run's `SKIPPED` lines, and do not report a run with these skips as the full suite.

## A NaN row passes or fails a filter by accident, not by rule

- Summary/root cause/correction: A summary-statistics row with a missing `Z` reached the `h2` fit, because only `rg` dropped missing values after its merge.
  The outcome then depended on an unrelated setting: a single-annotation `h2` fit raised "SVD did not converge"; under a chi-square cap, `chisq <= cap` is `False` for NaN, so the cap removed the row silently and logged it as an outlier; `rg` aborted in its per-trait `h2` loop.
  Decide missing and infinite values explicitly where the input is prepared (`_prepare_trait_sumstats` in `src/ldsc/_regression/runner.py`), record what was dropped, and test each downstream path that used to absorb them; see `tests/regression/test_nonfinite_statistics.py`.
- Recurrence (2026-11-03): an LD window of NaN passed the "must be positive" checks of `LDScoreConfig` and `R2MatrixBuildConfig`, because `nan <= 0` is False, and inf passed them too.
  `ldscore --ld-wind-kb nan` then made every SNP's window start at the first SNP, so `--yes-really` produced whole-chromosome LD scores, and `build-r2-matrix` wrote a footer value its own reader rejects.
  `_ld_window()` in `src/ldsc/config.py` checks finiteness before comparing, for all three window configs; see `tests/core/test_ld_window.py`.

## Per-thread state does not cross the worker boundary

- Summary/root cause/correction: Failure markers written in the calling process read the most recent workflow log from per-thread state, but `build-r2-matrix`, `convert-legacy-ldscores` and `quantile-h2` open their log inside a `serial_calculation` worker, so their markers said "No workflow log was opened" while the log held the traceback; the last two also ran their marker guard inside the worker, where a killed worker writes nothing.
  `serial_calculation` now returns the worker's log path, and each guard runs in the calling process around a separately named worker function, because the worker looks the function up by name and would otherwise run the guard again.
  Test state handed across a process boundary through a real worker; see `tests/runtime/test_serial_calculation.py`.

## An empty destination is the working directory

- Summary/root cause/correction: `normalize_path_token("")` is `""` and `Path("")` is `.`, so `ensure_output_directory("")` accepted the working directory; `annotate`, `convert-legacy-ldscores` and `SumstatsMunger.run` published into it, and an authorized `annotate` overwrite deleted a user's `query.21.annot.gz` there as a stale owned sibling.
  A whitespace-only value created a directory literally named by its spaces.
  Only some workflows checked for an empty value, each in its own way.
  `output_directory_path()` in `_runtime/paths.py` now rejects a missing or blank destination, every output-path derivation goes through it, and `cli_help.output_directory_argument` rejects a blank destination option while parsing.
  Test every command and Python entry point with `""` and `"  "` from an empty working directory and assert it stays empty; see `tests/runtime/test_output_confinement.py`.

## A second writer lacks the first writer's publication guarantees

- Summary/root cause/correction: `convert-legacy-ldscores` wrote its LD-score directory through `LDScoreDirectoryWriter.write()`, a second writer beside the staged `write_batches()`, so it wrote Parquet files over the destination in place.
  An authorized overwrite that failed while writing `ldscore.overlap.parquet` left the new baseline beside the earlier `metadata.json`, and loading the directory raised `LDSCInternalError`.
  The converter now publishes through `write_batches()` as a one-item batch, and `write()` is gone.
  Route every producer of one artifact family through one publication path, and test a failed overwrite for each producer, not only the main workflow; see `test_failed_overwrite_keeps_the_earlier_converted_directory` in `tests/ldscore/test_legacy_ldscore_converter.py`.

## A rule stated in a docstring is not a check

- Summary/root cause/correction: The `RegressionConfig` docstring said both prevalences "must be supplied together", but no code checked it; only the CLI parser did, so `RegressionConfig(samp_prev=0.5)` reached the fit, which silently stayed on the observed scale.
  `estimate_rg_pairs(prevalences=...)` checked nothing either: a list of the wrong length failed every pair with an `IndexError`, recorded as ordinary failed pairs.
  Every test of the rule went through the CLI parser, the one route that enforced it.
  `normalize_prevalence_pair()` in `src/ldsc/config.py` now holds the rule, and `RegressionConfig`, the `rg` prevalence parsers and `estimate_rg_pairs()` apply it before any fit.
  When a docstring states a constraint, find the code that enforces it on every public route and test the Python seams, not only the command; see `tests/regression/test_prevalence.py`.
- Recurrence (2026-11-04): `run_build_r2_matrix()` documented that the SNP identifier mode comes from the registered `GlobalConfig`, but `config_from_args()` used `args.snp_identifier or registered_config.snp_identifier`, which falls back only while the parser default is `None`.
  When the parser default became `chr_pos_allele_aware`, `a47b676` changed the wrapper test to expect the parser default instead of restoring the documented behavior.
  The wrapper now sets the registered mode on its namespace, as `run_ldscore()` does.
  When a changed default breaks a test, check the test against the documented contract before changing its expectation.

## Fixtures must contain the input classes real data carries

- Summary/root cause/correction: The default `chr_pos_allele_aware` mode stopped every PLINK-panel command on standard 1000 Genomes panels, where about 15% of SNPs are A/T or C/G, while the documentation said such rows were dropped.
  `PlinkRefPanel._load_source()` cleaned identities only in base modes, then validated every row with the strict key builder, so the allele-aware cleanup in `_align_annotations()` was never reached; the 32-SNP chromosome-22 fixture had no A/T, C/G, indel or identical-allele row, so no test reached the validation either.
  The rule was also wrong for science: an A/T pair is a valid SNP identity, and only signed comparisons need its strand.
  Identity now accepts A/T and C/G, cleanup runs before validation in every mode, and `tests/ldscore/test_strand_ambiguous_snps.py` and `tests/ldscore/test_unusable_panel_alleles.py` relabel fixture alleles to cover these classes.
  When a rule filters a class of rows, test it with a fixture that contains that class on every route, and order cleanup before any strict validation of the same rows.

## Suffix column matching is unsafe where leftover columns are data

- Summary/root cause/correction: Annotation readers took optional `SNP`, `CM` and `MAF` metadata columns by case-insensitive suffix and dropped them from the model, so annotation columns such as `lowMAF` and `eQTL_SNP`, and through the short SNP aliases `RS` and `ID` also `Enhancers` or `Thyroid`, silently left partitioned-heritability models.
  The annotation reader reused the permissive column specifications written for external inputs, where a suffix match only renames a column, while in an annotation file every column that is not metadata is a value.
  `a3d9b70a` takes the `SNP`, `CM`, `MAF`, `A1` and `A2` annotation metadata columns only by canonical name or listed alias (`allow_suffix_match=False` specifications kept in the `_core/columns.py` registry), as the user decided on 2026-11-06, while the required `CHR` and `POS` keep the shared suffix ranking.
  Before a reader resolves columns by suffix, check whether the columns it does not claim are scientific values; then exact names and aliases are the only safe rule, and real metadata under another name becomes data, which the documentation must say.

## Identifier files must be read and matched as exact text

- Summary/root cause/correction: A keep file that listed an IID twice shifted every later selected `.fam` row by one, so `ldscore`, `build-r2-matrix` and `build-gene-ldscore-index` kept individuals the file does not list and could read the unused bits at the end of a BED SNP record as a sample; the BED reader also accepted index `n`.
  Pandas inferred numeric ID columns, so `01003` matched `1003`, and a numeric keep list matched nothing in a `.fam` that also held text IIDs; `dtype=str` alone still turned `NA`, `nan` and `NULL` into NaN, and `merge` and `isin` match NaN with NaN.
  A review claim that the old `merge` "failed loudly" on a dtype mismatch was false when run: both sides were object columns and it matched nothing silently.
  A keep file is now a set (`cb37030c`), indices outside `[0, n)` are rejected (`c816dca1` for `n` and above, `1df446b3` for negative indices), IDs are read with `dtype=str` and `na_filter=False` and matched as text (`5eb034f8`, `ecccfb0c`), and a keep IID naming several `.fam` rows stops the run (`b225a77e`).
  Read identifier files as text at read time, not by converting at match time, and check claims about earlier failure modes by running the earlier code.

## Restriction and identity cleanup do not commute in allele-aware modes

- Summary/root cause/correction: `0a03f69` moved PLINK identity cleanup before `--ref-panel-snps-file`, so an allele-bearing restriction that listed one allele pair of a multi-allelic position made `ldscore --plink-prefix` drop both rows while `build-r2-matrix` kept the listed one.
  The two steps commute in base modes and with allele-free restrictions, because base-key restrictions keep all rows of a position or none, but not when an allele-aware restriction keeps a subset of a position's allele pairs; the harness had no multi-allelic site under a restriction.
  `de753731` restricts first and cleans second on every PLINK route.
  Before reordering two filters, check whether they commute in every SNP identifier mode, and test the order with a fixture where they do not.

## Removing a round trip can remove the normalizations it carried

- Summary/root cause/correction: Replacing the `build_gene_ldscore_index()` namespace round trip with a typed call dropped two normalizations the round trip applied implicitly: joining and resplitting path tokens removed blank tokens and split comma lists.
  The first repair split after expanding environment variables, which breaks values that contain commas; `6f2d5ca0` splits the raw text first and expands once.
  Before removing a serialization step that looks redundant, list each transformation it applies and move each one, in the same order, to the new boundary; test blank tokens, trailing commas and variable values containing commas on both routes.

## Hoisting an import moves the test patch seam

- Summary/root cause/correction: After `e8b2f86e` hoisted function-level imports, tests that patched a name on its source module stopped reaching the consumer, because the consumer had bound the original object at import time, so the patch silently no longer applied.
  Patch the attribute on the consuming module, or import the provider as a module and call `module.name(...)` where a test needs to patch it.

## A nullable-dtype round trip changes missing values in memory

- Summary/root cause/correction: Uppercasing base-mode alleles through the pandas `string` dtype (`636ed2e0`) returned missing alleles as `pd.NA` instead of float NaN, so the `rg` allele comparison raised "boolean value of NA is ambiguous" on munged tables passed in memory.
  The tests reloaded munged files from disk, which turns nulls back into NaN, so only the in-memory Python route failed; `559cbf8b` restores the original missing sentinel.
  When a normalization goes through a nullable dtype, restore the missing sentinel and test the in-memory route (`SumstatsMunger.run` into `estimate_rg_pairs`) as well as the written files.

## A test that undoes its patches before asserting can pass for the wrong reason

- Summary/root cause/correction: A gene LD-score index test injected a publication failure after root `metadata.json` was written, then called `monkeypatch.undo()` before loading the index; undo restored the 22-chromosome loader, which rejected the narrowed fixture index whatever its state, so "no reader accepts the interrupted index" passed while the index was complete.
  The test now fails publication at the `os.replace` of root `metadata.json` and asserts while the narrowing is in place.
  Inject a failure at the step under test, assert before undoing patches, and prefer a real filesystem failure (a non-writable subdirectory) to patching a removal call, which goes stale when the code removes things another way.

## Entry points documented to agree must be compared whole

- Summary/root cause/correction: `infer_raw_sumstats()` was documented to return the `--infer-only` report, but its test compared only `missing_fields` and notes, so the Python `suggested_args` lacked the request's QC thresholds, constants, and output and logging options that only the CLI added; the first repair then missed the alias column-hint keys `N`, `N_cas`, `N_con` and `signed_sumstats` that `MungeConfig.column_hints` accepts but the parser never produces (`e52089cc`, `ebe0c293`).
  Compare the whole report object between the two entry points, and build a preview from every key the run reads, not only the keys the parser sets.

## Test a worktree's code, not the editable install, and never change a checkout while its suite runs

- Summary/root cause/correction: The editable install points at the main checkout, so tests in another git worktree import the main checkout's code unless `PYTHONPATH=<worktree>/src` is set, and `python -I` ignores `PYTHONPATH` and silently imports the main checkout again.
  A full suite running in the main checkout was invalidated when commits were cherry-picked into that checkout during the run, and `pytest ... | tail` hid a failing exit status before a commit.
  Print `ldsc.__file__` before trusting a worktree run, run long suites on a detached tree that nothing else changes, and check pytest's own exit status.

## Replacing `shutil.rmtree` with a loop drops its symlink protection

- Summary/root cause/correction: To remove the gene LD-score index build lock file last, `f4aac520` replaced `shutil.rmtree(.build)` with a loop over `build_dir.iterdir()`; `shutil.rmtree` refuses a symlinked top directory, but the loop listed and removed entries through the path, so a `.build/` swapped for a symlink after the lock had the link target emptied after publication.
  A security review of the fix commits found it, and both skeptics reproduced the deletion with synthetic data.
  `6adf7d3e` opens the directory with `O_NOFOLLOW` and removes entries with `dir_fd`, which also defeats a swap during the removal.
  When hand-written removal replaces `shutil.rmtree`, keep its guarantees: never follow a symlink at the top or inside, and remove relative to a descriptor of the directory that was checked.

## Thread-probe tests must wait on the event they assert, not on a side effect

- Summary/root cause/correction: The staged-shard gene-index test polled for the `chr2` stage directory and then asserted the rename observer's event and the coordinator's "Finished chromosome 2" log line.
  The directory exists as soon as `os.replace` returns, before the observer sets its event and before the coordinator's `collect` callback logs, so under concurrent test runs plus CPU load it failed about 6% of the time (6 of 96); CPU load alone did not trigger it.
  `5446b20c` (merged as `802193fd`) wraps `run_chromosome_tasks` so the test continues only after `collect("2", ...)` returns, keeps timeouts as hang guards only, and adds a check that nothing of the blocked chromosome is staged; the same reproduction then failed 0 of 160 times.
  Reproduce a flaky thread probe with several concurrent test loops on top of CPU load, and synchronize on the step being asserted rather than on a file or flag it happens to produce first.

## A bounded evidence sample can hide every criterion behind the first

- Summary/root cause/correction: `munge-sumstats --source-genome-build auto` failed on every full, position-sorted GWAS file because build inference kept only the first 5,000 rows of each chromosome, which span about 10 Mb and reach fewer than 50 of the 1,000 packaged inference SNPs, against the 200 required.
  Benchmarks ran with `--snp-identifier rsid`, which skips inference, so no full-size coordinate input exercised it; the small sample also hid two further failures that only appeared once every row was scored: dense inputs reach 98.0-99.8% support against the former 99% threshold, and chromosome X, absent from the autosome-only reference, could never be inferred.
  The fix (`02251055`, `a26e114e`, `6b2f99d9`) scores every row while keeping only rows at candidate positions, lowers the threshold to 98%, and leaves uncovered chromosomes unchecked.
  Validate a sampled-evidence design on full-size real inputs in the mode that exercises it, and check every criterion the complete evidence must pass, not only the one that fails first.

## A positional coefficient read can hold only for the design it was written for

- Summary/root cause/correction: The IRWLS weight updates of `Hsq` and `Gencov`, ported from legacy, read the first `lstsq` coefficient as the total slope and the second as the intercept; that holds for one LD-score column, but `rg` keeps every baseline column, so multi-column `rg` weighted with an annotation's coefficient as the intercept.
  Estimates stayed consistent, so no test or golden value flagged it: the jackknife standard errors grew with the extra variance, and the only visible symptoms were a heritability inside `rg` that disagreed with `h2` (legacy issues #207 and #323); no existing test reached the update with more than one column.
  The fix (`30d53224`) reads the intercept as the last coefficient and projects every slope onto the summed LD score with mean-matched shares, which is the single-annotation rule exactly for one column.
  When a kernel indexes coefficients by position, test it at every design width its callers can pass, and judge a weighting change by its variance in a correctly specified simulation, not by the estimate's mean: a simulation of independent SNPs that still applied the overcounting weights first exaggerated the gain over fixed weights from about 4% to 20%.
