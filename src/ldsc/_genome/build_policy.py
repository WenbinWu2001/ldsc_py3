"""Collect workflow build evidence before making one consistency decision.

Concrete user builds must agree with input declarations and supply the build
for unlabeled inputs without statistical inference. Otherwise each selected
input contributes declared or sampled evidence, and unresolved coordinate inputs
remain errors even when other inputs agree. Numerical readers consume the
resolved build; they do not repeat this workflow-level decision.
"""

from dataclasses import dataclass
import json
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq

from .._core.identifiers import open_identity_table
from .._core.columns import (
    normalize_genome_build, resolve_optional_column, resolve_required_column, RESTRICTION_CHRPOS_SPEC_MAP,
)
from ..errors import LDSCInputError, LDSCUserError
from .build_evidence import (
    UNCOVERED_CHROMOSOME, build_position_columns, candidate_rows, r2_members, r2_sidecar_path, table_frames,
    text_options,
)
from .build_inference import infer_chr_pos_build
from .._runtime.paths import resolve_file_group, resolve_plink_prefix_group, split_cli_path_tokens

_INPUT_ERRORS = (OSError, ValueError, KeyError, EOFError, LDSCUserError)
_BUILDS = frozenset(("hg19", "hg38"))


@dataclass(frozen=True)
class BuildEvidence:
    """One input's declared, inferred, unresolved, or unchecked build evidence."""

    role: str
    source: str
    builds: frozenset[str]
    detail: str
    unchecked: bool = False


class GenomeBuildCheck:
    """Inspect all supplied evidence, then resolve one workflow coordinate build.

    Parameters
    ----------
    requested : {'auto', 'hg19', 'hg38'} or None
        A concrete build bypasses fresh inference, never declaration checks.
        ``None`` behaves as auto here; command-specific omission rules belong
        to the calling workflow.
    context : str
        Workflow name used in actionable errors.
    option : str or None
        Existing CLI build option, or None when no assertion is available.
    logger : logging.Logger or None
        Receives the complete grouped report on failure.
    """

    def __init__(self, requested, *, context, option="--genome-build", logger=None):
        self.requested = normalize_genome_build(requested)
        self.context, self.option, self.logger = context, option, logger
        self.evidence = []
        self.inferences = []
        self._generic_fallbacks = []
        self._panel_alternatives = []

    @property
    def explicit(self):
        return self.requested in _BUILDS

    def declared(self, role, source, build, detail="metadata declaration"):
        """Record a declaration without re-inferring its coordinates."""
        for value in (build if isinstance(build, (set, frozenset, list, tuple)) else [build]):
            builds = frozenset([normalize_genome_build(value)]) & _BUILDS
            self.evidence.append(BuildEvidence(role, str(source), builds, detail))

    def unresolved(self, role, source, reason):
        # The grouped decision owns command-specific repair advice.
        reason = str(reason).split("Pass --genome-build")[0].strip()
        self.evidence.append(BuildEvidence(role, str(source), frozenset(), reason))

    def unchecked(self, role, sources, reason):
        for source in split_cli_path_tokens(str(sources) if isinstance(sources, Path) else sources):
            self.evidence.append(BuildEvidence(role, str(source), frozenset(), reason, True))

    def frames(self, role, source, frames, *, infer_unlabeled=True):
        """Record frame declarations and infer each chromosome of unlabeled frames.

        A chromosome the packaged reference table does not cover, such as X,
        cannot be inferred; it is recorded as unchecked and takes the build
        that the other evidence resolves.
        """
        declared = False

        def unlabeled():
            nonlocal declared
            for frame in frames:
                labels = set(frame['genome_build'].dropna().astype(str)) if 'genome_build' in frame else set()
                for key in ('genome_build', 'ldsc:genome_build'):
                    if frame.attrs.get(key):
                        labels.add(frame.attrs[key])
                for label in sorted(labels):
                    self.declared(role, source, label, 'in-memory metadata declaration')
                declared = declared or bool(labels)
                if self.explicit or labels or not infer_unlabeled:
                    continue
                missing = {"CHR", "POS"} - set(frame.columns)
                if missing:
                    raise LDSCInputError(f"missing required coordinate columns: {', '.join(sorted(missing))}; supply a coordinate-bearing input")
                yield frame

        try:
            samples = candidate_rows(unlabeled(), context=source)
            if not samples and not declared and not self.explicit and infer_unlabeled:
                self.unresolved(role, source, "no coordinate rows")
            for chrom, sample in samples.items():
                label = f"{source} [chr{chrom}]"
                if sample is None:
                    self.evidence.append(BuildEvidence(
                        role, label, frozenset(), f"{UNCOVERED_CHROMOSOME}; uses the workflow build", True))
                    continue
                try:
                    inference = infer_chr_pos_build(sample, context=label)
                    self.inferences.append((str(source), inference))
                    self.declared(role, label, inference.genome_build,
                                  f"coordinate inference; {inference.inspected_snp_count} informative HM3 matches; {inference.coordinate_basis}")
                except _INPUT_ERRORS as exc:
                    self.unresolved(role, label, exc)
        except _INPUT_ERRORS as exc:
            self.unresolved(role, source, exc)

    def paths(self, role, tokens, *, bim=False, restriction_mode=None):
        """Resolve exact paths, globs, and @ suites without short-circuiting siblings."""
        if restriction_mode and restriction_mode.startswith("rsid"):
            self.unchecked(role, tokens, "rsID filtering; no coordinate build required")
            return
        seen = set()
        for token in split_cli_path_tokens(str(tokens) if isinstance(tokens, Path) else tokens):
            try:
                paths = resolve_file_group([token], allow_chromosome_suite=True, label=role)
            except _INPUT_ERRORS as exc:
                self.unresolved(role, token, exc)
                continue
            for path in paths:
                if path not in seen:
                    seen.add(path)
                    self.table(role, path, bim=bim)

    def plink(self, role, tokens):
        if self.explicit:
            return
        for token in split_cli_path_tokens(str(tokens) if isinstance(tokens, Path) else tokens):
            try:
                prefixes = resolve_plink_prefix_group([token], allow_chromosome_suite=True)
                for prefix in prefixes:
                    self.table(role, prefix + ".bim", bim=True)
            except _INPUT_ERRORS as exc:
                self.unresolved(role, token, exc)

    def r2(self, role, directory):
        """Inspect selected R2 matrix shards, treating build children as alternatives."""
        root = Path(directory)
        members = r2_members(root)
        if members[""]:
            for path in members[""]:
                self.table(role, path)
            return
        alternatives = {build: paths for build, paths in members.items() if build and paths}
        if not alternatives:
            self.unresolved(role, root, 'no R2 Parquet files found')
            return
        if len(alternatives) == 1:
            # A directory name selects an available branch, not a declaration.
            for path in next(iter(alternatives.values())):
                self.table(role, path)
            return
        entry = BuildEvidence(role, str(root), frozenset(alternatives), 'available R2 matrix build children')
        self.evidence.append(entry)
        self._panel_alternatives.append((entry, alternatives))

    def table(self, role, path, *, bim=False, infer_unlabeled=True):
        """Collect declarations; infer unlabeled coordinates only in auto mode."""
        try:
            if bim:
                if self.explicit:
                    self.unchecked(role, path, 'unlabeled BIM; uses explicit workflow build')
                    return
                with pd.read_csv(path, sep=r"\s+", header=None, usecols=[0, 3],
                                 names=["CHR", "POS"], chunksize=50000) as reader:
                    self.frames(role, path, reader)
                return
            evidence_start = len(self.evidence)
            parquet = str(path).endswith(".parquet")
            if parquet:
                self._r2_sidecar_declaration(role, path)
                schema = pq.read_schema(path)
                metadata = schema.metadata or {}
                declarations = [(key, metadata[key].decode()) for key in
                                (b"ldsc:genome_build", b"ldsc:sorted_by_build") if metadata.get(key)]
                if declarations:
                    for key, build in declarations:
                        self.declared(role, path, build, f"Parquet {key.decode()} declaration")
                columns = schema.names
            else:
                options, text_metadata = text_options(path)
                build = text_metadata.get("genome_build")
                if build and normalize_genome_build(build) in _BUILDS:
                    self.declared(role, path, build, "text artifact build metadata")
                columns = list(pd.read_csv(path, nrows=0, **options).columns)
                # Only trust an annotation sidecar that explicitly owns this file.
                sidecar = Path(path).parent / "diagnostics" / "metadata.json"
                if sidecar.is_file():
                    payload = json.loads(sidecar.read_text())
                    owned = payload.get("files", {})
                    members = owned.get("baseline_annotations", []) + owned.get("query_annotations", [])
                    if payload.get("artifact_type") == "annotation_projection" and Path(path).name in members:
                        for key in ("projection_genome_build", "genome_build"):
                            build = payload.get(key)
                            if build and normalize_genome_build(build) in _BUILDS:
                                self.declared(role, path, build, f"annotation artifact {key} metadata")
            declared_column = next((col for col in columns if str(col).lower() == "genome_build"), None)
            if declared_column:
                values = set()
                for frame in table_frames(path, [declared_column], parquet):
                    values.update(frame[declared_column].dropna().astype(str))
                if not values:
                    self.unresolved(role, path, "empty genome_build declaration")
                for value in sorted(values):
                    self.declared(role, path, value, "genome_build column declaration")
            if len(self.evidence) > evidence_start:
                return
            if not infer_unlabeled:
                self.unchecked(role, path, 'unlabeled descriptive coordinates; no coordinate computation')
                return
            alternatives = build_position_columns(columns, context=str(path))
            if alternatives:
                entry = BuildEvidence(role, str(path), frozenset(alternatives), "alternative build-specific position columns")
                self.evidence.append(entry)
                generic = resolve_optional_column([col for col in columns if col not in alternatives.values()],
                                                  RESTRICTION_CHRPOS_SPEC_MAP["POS"], context=str(path))
                if generic is not None and len(alternatives) == 1:
                    self._generic_fallbacks.append((self.evidence[-1], path, columns, generic, parquet))
                return
            if self.explicit:
                self.unchecked(role, path, 'unlabeled coordinates; uses explicit workflow build')
                return
            chr_col = resolve_required_column(columns, RESTRICTION_CHRPOS_SPEC_MAP["CHR"], context=str(path))
            pos_col = resolve_required_column(columns, RESTRICTION_CHRPOS_SPEC_MAP["POS"], context=str(path))
            self._coordinate_columns(role, path, chr_col, pos_col, parquet)
        except _INPUT_ERRORS as exc:
            self.unresolved(role, path, exc)

    def _coordinate_columns(self, role, path, chr_col, pos_col, parquet):
        """Infer a table's build from its selected chromosome and position columns."""
        self.frames(role, path, (frame.rename(columns={chr_col: "CHR", pos_col: "POS"})
                                for frame in table_frames(path, [chr_col, pos_col], parquet)))

    def _r2_sidecar_declaration(self, role, path):
        """Compare a bound R2 matrix sidecar's declaration without re-inferring it.

        The owning Parquet declaration establishes the artifact build when
        the sidecar has no separate declaration. Runtime binding checks still
        validate that the sidecar describes the same SNP order and identities.
        """
        sidecar = r2_sidecar_path(path)
        if sidecar is not None and sidecar.is_file():
            try:
                with open_identity_table(sidecar, sep="\t") as (identity, _, _):
                    build = identity.get("genome_build")
                if build:
                    self.declared(role, sidecar, build, "R2 matrix sidecar build metadata")
            except _INPUT_ERRORS as exc:
                self.unresolved(role, sidecar, exc)

    def resolve(self):
        """Return the shared build or raise one grouped, actionable input error."""
        # Do not infer an unused generic column. Select its fallback only when
        # independent evidence establishes a build without a matching column.
        deferred = {entry for entry, *_ in self._generic_fallbacks}
        known = {next(iter(entry.builds)) for entry in self.evidence
                 if entry not in deferred and not entry.unchecked and len(entry.builds) == 1}
        if self.explicit or len(known) == 1:
            target = self.requested if self.explicit else next(iter(known))
            for entry, path, columns, pos_col, parquet in self._generic_fallbacks:
                if target not in entry.builds:
                    self.evidence.remove(entry)
                    if self.explicit:
                        self.unchecked(entry.role, path, 'generic coordinate column; uses explicit workflow build')
                        continue
                    try:
                        chr_col = resolve_required_column(columns, RESTRICTION_CHRPOS_SPEC_MAP["CHR"], context=str(path))
                        self._coordinate_columns(entry.role, path, chr_col, pos_col, parquet)
                    except _INPUT_ERRORS as exc:
                        self.unresolved(entry.role, path, exc)
        self._generic_fallbacks.clear()
        candidates = {self.requested} if self.explicit else set(_BUILDS)
        for entry in self.evidence:
            if not entry.unchecked:
                candidates.intersection_update(entry.builds)
        if len(candidates) == 1:
            selected = next(iter(candidates))
            for entry, alternatives in self._panel_alternatives:
                for path in alternatives[selected]:
                    self.table(entry.role, path)
            self._panel_alternatives.clear()
        checked = [entry for entry in self.evidence if not entry.unchecked]
        candidates = {self.requested} if self.explicit else set(_BUILDS)
        for entry in checked:
            candidates.intersection_update(entry.builds)
        if (checked or self.explicit) and len(candidates) == 1:
            build = next(iter(candidates))
            if self.logger:
                self.logger.info("Resolved %s genome build: %s.", self.context, build)
                self.logger.debug(self.report(build))
            return build
        message = f"Genome-build consistency check failed for {self.context}.\n{self.report()}\n"
        if self.explicit:
            message += f"Requested genome build: {self.requested}. Input declarations must agree with this build. "
        known = {next(iter(e.builds)) for e in checked if len(e.builds) == 1}
        if len(known) > 1 or (self.explicit and any(entry.builds and self.requested not in entry.builds for entry in checked)):
            message += "Conflicting genome-build evidence: inputs identify both hg19 and hg38. "
        if any(not entry.builds for entry in checked) or not checked or not known:
            message += "The genome build could not be inferred or resolved for every required coordinate input. "
        message += ("Provide inputs with matching coordinates, correct erroneous build metadata only after "
                    "verifying the coordinates, or perform an explicit liftover before this stage. "
                    "No coordinates or build labels were changed. ")
        if self.option:
            message += (f"For unlabeled inputs with a verified build, specify {self.option} hg19 or "
                        f"{self.option} hg38; this cannot override conflicting declarations. ")
        else:
            message += "Regenerate or supply matching upstream artifacts. "
        message += "See https://wenbinwu2001.github.io/ldsc_py3/user-guide/troubleshooting.html#common-genome-build-consistency-check-failed."
        if self.logger:
            self.logger.error(message)
        error = LDSCInputError(message)
        error.build_evidence = tuple(self.evidence)
        raise error

    def report(self, resolved=None):
        groups = {key: [] for key in ("hg19", "hg38", "unresolved", "unchecked")}
        for entry in self.evidence:
            group = "unchecked" if entry.unchecked else (
                next(iter(entry.builds)) if len(entry.builds) == 1 else
                resolved if resolved in entry.builds else "unresolved")
            groups[group].append(f"    {entry.role}: {entry.source} ({entry.detail})")
        return "Build evidence across inputs:\n" + "\n".join(
            f"  {group}:\n" + ("\n".join(rows) if rows else "    none") for group, rows in groups.items())
