# SeqFeat Roadmap

**Status reviewed: 2026-12-31**

This roadmap distinguishes implemented functionality, verified milestones, outstanding defects, release-readiness work, and optional future development. It describes the current development branch, not a published release.

For historical development details, see [docs/DEVLOG.md](docs/DEVLOG.md).

## Status summary

| Area | Current status |
|---|---|
| Core CLI and input handling | Implemented |
| Seven feature families | Implemented |
| Paired FASTA execution | Implemented |
| Independent feature-specific chunking | Implemented |
| Serial, local, and Slurm execution | Implemented |
| Feature-specific Slurm resource profiles | Implemented |
| Resume validation and recovery | Implemented |
| Streaming feature integration | Implemented |
| Separate merge/finalize jobs | Implemented |
| Execution and merge reporting | Implemented |
| Structural audit CLI | Implemented and regression-tested |
| Core user documentation | Updated |
| Packaging, final repository cleanup, and release reproducibility | Pending final review |
| Paired dummy-input generation | Implemented and validated |

The current full regression suite has passed **193 tests and 10 subtests**, including nine structural-audit tests and nine dummy-input tests. These results establish the tested regression baseline; they are not a claim that every production configuration or input combination has been independently validated.

## Part I — Implemented capabilities

### 1. Core CLI, input handling, and installation

- [x] Typer-based CLI: `seqfeat run`.
- [x] Editable package installation through `pyproject.toml`.
- [x] Feature registry and feature-specific dependency checks.
- [x] Input autodetection for `--input1`.
- [x] Single FASTA input.
- [x] Paired FASTA input.
- [x] BED input with genome configuration.
- [x] VCF-style TSV input with internally generated REF/ALT sequences.
- [x] Input normalization, sanitization, and identifier mapping.

### 2. Feature extraction

#### Sequence composition

- [x] `polyrun`.
- [x] `gc`.
- [x] `kmer` with configurable k-mer length.

#### FIMO motif scanning

- [x] Multiple motif databases per run.
- [x] Motif asset resolution and automatic downloading.
- [x] Per-database raw hit outputs.
- [x] Sequence-level summary statistics.
- [x] Motif-specific significant-hit counts and mean scores.
- [x] Configurable q-value cutoff recorded in run metadata.
- [x] Fixed motif schema with zero-filling of absent significant hits where applicable.
- [x] Alignment of paired significant-hit feature schemas.
- [x] Optional suppression of bulky top-level FIMO side tables while retaining FIMO-derived primary matrix columns.

#### DNAshape

- [x] DNAshapeR feature extraction.
- [x] Uniform-length validation and handling of ineligible mixed-length inputs.
- [x] DNAshape-only fixed-window center truncation.
- [x] Configurable `--dnashape-window-size` and `--dnashape-center-policy`.
- [x] Retention of full sequence input for other feature families.

#### DeepBind

- [x] DeepBind executable and model asset resolution.
- [x] Asset downloading and IDS validation.
- [x] Removal of model IDs without corresponding parameter files.
- [x] Detection and regeneration of stale IDS caches.
- [x] DeepBind-specific conversion of non-ACGT symbols to N.
- [x] Chunk schema validation against resolved model assets.

#### DeepSEA / Sei

- [x] HumanBase API backend.
- [x] Local Sei inference backend.
- [x] API prediction ID validation against submitted FASTA records.
- [x] API cache reuse and optional resubmission on ID mismatch.
- [x] Local Sei model and resource asset configuration.
- [x] Configurable local Sei input handling, device, batching, and cache output.

### 3. Paired sequence analysis and feature integration

- [x] Matched paired FASTA records and normalized sequence backbone.
- [x] Side-specific `input1` and `input2` feature columns.
- [x] Authoritative paired differential matrix for compatible numeric features.
- [x] Optional global side tables and per-feature convenience exports.
- [x] Independent per-feature chunk grids.
- [x] Memory-efficient verified streaming integration.
- [x] Final integration validation against the sequence backbone.
- [x] Ordered final feature and differential schema files.
- [x] Final merge report.
- [x] Atomic writing for relevant output and reporting paths.
- [x] Separate final merge/finalize execution.

### 4. Execution, resources, and recovery

- [x] Serial execution.
- [x] Local parallel execution.
- [x] Slurm feature-chunk execution.
- [x] Feature-specific chunk sizes and resource profiles.
- [x] Effective Slurm resource information in run metadata.
- [x] Slurm concurrency and submission-backpressure controls.
- [x] Run-level machine-readable `chunk_status.tsv`.
- [x] Chunk-level `STATUS.json` validation metadata.
- [x] Validated resume with row-count and column-schema checks in applicable validation paths.
- [x] Automatic retries for configured recoverable Slurm states, including PREEMPTED and NODE_FAIL by default.
- [x] Feature-aware failure recommendations for investigating OOM and TIMEOUT.
- [x] Chunk-only, merge-only, and separate Slurm merge execution modes.

### 5. Audit and testing

- [x] Public structural audit command: `seqfeat audit`.
- [x] Audit final feature and paired differential tables.
- [x] Validate expected final and planned chunk table existence.
- [x] Verify normalized sequence ID identity and order, row counts, row widths, and recorded ordered schemas.
- [x] Verify chunk schema hashes and planned chunk coverage.
- [x] Produce an atomic machine-readable audit report with CLI exit codes.
- [x] Verify a controlled paired run: two final matrices and six chunks.
- [x] Detect six tested corruption scenarios.
- [x] Add automated audit regression tests for single and paired inputs, corruption detection, and CLI exit codes.
- [x] Pass the current complete regression baseline of 193 tests and 10 subtests.

The structural audit does not independently recompute feature values, establish biological validity, or provide comprehensive Slurm failure diagnostics.

### 6. Documentation and example workflows

- [x] Updated main README to reflect current supported features and execution architecture.
- [x] Updated input-format documentation.
- [x] Updated output-contract documentation.
- [x] Updated development log.
- [x] Provide single and paired local/Slurm example workflows and an all-feature resource-profile example.

The current example workflow contents should be reviewed against the intended release package before distribution.

## Part II — Remaining work, prioritized

### P0 — Correctness, release hygiene, and reproducibility

These are recommended priorities before tagging and distributing the publication-associated release.

#### P0.1 — Resolve the paired dummy-input defect (COMPLETE)

- [x] Fix `--dummy --dummy-paired` when explicit input paths are not supplied.
- [x] Verify generated inputs are assigned before input-format reading and paired validation.
- [x] Add regression tests for single and paired dummy-input CLI execution, including cases without explicit input paths.

Observed failure: an unset `config.input1` reached FASTA processing. The defect has been resolved and validated across serial, local, Slurm, and separate Slurm merge execution.

#### P0.2 — Review configuration and cached-run compatibility

- [ ] Verify that cached outputs cannot be silently reused when input sequence contents, feature parameters, model selections, motif databases, or relevant feature schemas change.
- [ ] Confirm whether all relevant configuration changes are detected independently of output row and column counts.
- [ ] Add or strengthen a run-plan compatibility or configuration-fingerprint guard if coverage is incomplete.
- [ ] Test that effective resource-profile and `sbatch_args` resolution matches configuration precedence.

Existing output validation is implemented; this item focuses on remaining configuration-drift risk rather than replacing validated resume behavior.

#### P0.3 — Verify package metadata and environment reproducibility

- [ ] Review `pyproject.toml`, dependency declarations, package data, and installation instructions against the current source tree.
- [ ] Review `environment.yml` against the validated development and production environments.
- [ ] Confirm feature-specific external dependencies, optional dependencies, and version constraints.
- [ ] Verify a fresh environment installation, including `seqfeat run` and `seqfeat audit`.
- [ ] Record relevant Python, R, MEME/FIMO, DeepBind, and local Sei runtime and model-asset versions used for the release.

#### P0.4 — Verify release workflows and test coverage

- [ ] Verify the documented single and paired examples using explicit FASTA inputs.
- [ ] Confirm expected output contracts with optional FIMO, side-table, and per-feature export flags.
- [ ] Review existing regression coverage for DeepSEA parameter validation, DeepSEA exports, paired output contracts, and resource profiles; add targeted tests where missing.
- [ ] Verify the selected feature combinations across serial, local, and Slurm execution as applicable to the intended release.
- [ ] Run the complete regression suite in the release environment and preserve its result.

The existing 193-test baseline should be preserved unless test additions or intentional changes justify a changed count.

#### P0.5 — Prepare the version-controlled release

- [ ] Review modified, deleted, and untracked repository files.
- [ ] Distinguish source code, tests, documentation, and required examples from generated outputs, model downloads, backups, temporary tests, and archives.
- [ ] Review `.gitignore` and avoid accidentally committing data, large assets, or generated artifacts.
- [ ] Confirm required model-asset retrieval pathways and asset provenance.
- [ ] Reconcile the package version, release notes, and manuscript/software references.
- [ ] Create an identifiable release or tag only after the final review and regression checks pass.

### P1 — Audit and production hardening improvements

- [ ] Consolidate or retire the preliminary `audit_seqfeat()` implementation in `pipeline.py` after checking for callers, retaining the public audit command implemented in `seqfeat/audit.py`.
- [ ] Review audit behavior when legacy runs lack schema files or status metadata, when planned features are skipped, and when output directories have been moved or partially archived.
- [ ] Consider validating cross-feature or cross-chunk schema consistency independently of each chunk's own recorded schema when scientifically appropriate.
- [ ] Consider checking merge-report integrity and execution-event summaries without treating successfully recovered historical failures as current structural failures.
- [ ] Consider optional audit modes that check only final tables when chunk artifacts are intentionally archived, while clearly differentiating them from full audits.
- [ ] Extend audit reporting to planned one-shot feature outputs if one-shot execution is introduced in the future.
- [ ] Consider optional numerical validation of finite values and feature-specific constraints, separate from the current structural audit.
- [ ] Strengthen failure diagnostics and reporting for unusual Slurm accounting and filesystem conditions where further testing identifies gaps.

These are improvements beyond the current validated structural audit, not reasons to disregard its verified results.

### P2 — User experience and portability

- [ ] Add `seqfeat features list` or an equivalent feature-discovery interface.
- [ ] Add `seqfeat outputs describe` or an equivalent output-schema helper.
- [ ] Add explicit asset-inspection and dependency-checking commands for FIMO, DeepBind, and local Sei.
- [ ] Improve actionable validation messages for invalid feature-specific options or missing dependencies.
- [ ] Document a reproducible host-submitted Slurm / containerized child-job workflow, if container distribution is pursued.
- [ ] Improve environment portability and cluster-agnostic examples.

### P3 — Optional feature and storage enhancements

- [ ] Add an optional summarized DNAshape representation (mean, maximum, standard deviation, or other explicitly defined summaries).
- [ ] Evaluate compressed final matrices or alternative storage formats for very wide outputs, retaining an explicit and reproducible schema contract.
- [ ] Evaluate paired BED support if a clear use case emerges.
- [ ] Evaluate additional input support only where scientifically justified. VCF-style TSV already generates REF/ALT sequences internally; an explicit second VCF-style input is not currently supported and may not be necessary.

## Release strategy

Prioritize correctness, reproducibility, and a clean release over adding new feature families.

Suggested order:

1. Resolve known defects and verify configuration safety.
2. Align packaging, environment, and example workflows.
3. Review current regression coverage and run final release checks.
4. Clean and review the repository, then tag the verified release.
5. Continue nonessential audit, usability, and feature work after the release.

The following are intentionally separate activities:

- **Structural correctness:** validated schemas, sequence IDs, row counts, and planned artifacts.
- **Numerical correctness:** independent feature-specific reference comparisons.
- **Computational performance:** reproducible benchmark measurements.
- **Real-data applicability:** representative biological datasets and their validated outputs.
- **Release reproducibility:** identifiable source version, model assets, environment, and documented workflows.

See [DEVLOG](docs/DEVLOG.md) for verified development milestones and [README](README.md) for current usage.
