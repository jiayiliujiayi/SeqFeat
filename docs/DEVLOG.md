# SeqFeat Devlog

A reverse-chronological log of major development decisions, output-contract changes, and pipeline milestones. Older entries describe behavior at the time of their corresponding milestone and may differ from the current implementation.

## 2026-12-31 — Dummy FASTA generation completed and validated

- Added deterministic single and paired dummy FASTA generation in `seqfeat/dummy.py`.
- Integrated generation into the parent pipeline using `dataclasses.replace()`.
- Paired dummy records contain one central nucleotide substitution.
- Added protection against overwriting incompatible generated inputs.
- Implemented cleanup of newly generated inputs when requested.
- Deferred integration requires retaining generated dummy inputs.
- Validated serial, local parallel, Slurm, and separate Slurm merge execution.
- All corresponding structural audits passed.
- Added nine dummy-input regression tests.
- Complete regression suite: **193 passed, 10 subtests passed**.
- Dummy generation currently supports FASTA only.

## 2026-12-31 — Structural audit, regression validation, and documentation synchronization

### Structural audit

- Implemented an independent structural audit module in `seqfeat/audit.py`.
- Registered the public `seqfeat audit --outdir <dir> --prefix <prefix>` CLI command in `seqfeat/cli.py`.
- Used the normalized primary FASTA and `run_plan.json` to establish the expected sequence backbone and planned independent feature chunks.
- Validated the authoritative feature matrix and, when applicable, the paired differential matrix against their exported ordered column schemas.
- Validated sequence ID identity and order, expected row counts, physical TSV row widths, and column names and order.
- Used chunk-level `STATUS.json` column metadata and schema hashes to verify the observed feature-chunk schema.
- Checked planned chunk coverage and detected entirely missing chunk directories instead of relying on filesystem discovery alone.
- Implemented streaming, row-by-row structural checks without loading the complete feature matrix into memory.
- Wrote the audit report atomically to `logs/{prefix}.audit.tsv`.
- Established CLI exit codes: 0 for a successful audit, 1 for detected structural failures, and 2 when the audit cannot be performed.

### Audit verification

A controlled paired FASTA run used five sequences, the GC and k-mer feature families, and a chunk size of two, producing six independent feature chunks.

| Output | Data rows | Columns |
|---|---:|---:|
| Final feature matrix | 5 | 2,059 |
| Final differential feature matrix | 5 | 1,030 |
| GC feature-chunk table | 1–2 | 7 |
| K-mer feature-chunk table | 1–2 | 2,053 |

All eight structural checks passed: two final matrices and six feature chunks.

Six negative tests verified detection of:

1. A missing entire chunk directory.
2. A missing differential matrix.
3. An incorrect sequence ID.
4. A malformed TSV row.
5. An incorrect column schema or order.
6. Missing chunk validation metadata.

The sequence-ID negative test was corrected to replace the actual observed normalized ID instead of assuming the first ID was `seq1`. The normalized first ID in the reference run was `seq0`; the corrected test detected the corruption as expected.

### Regression testing

Added `tests/test_audit.py` with nine tests covering valid single and paired runs, six corruption scenarios, and all three CLI exit codes.

| Test scope | Verified result |
|---|---|
| Audit-specific tests | 9 passed |
| Previous complete regression baseline | 175 passed, 10 subtests passed |
| Complete regression suite after audit integration | 184 passed, 10 subtests passed |

The full regression suite detected no regression following the addition of the structural audit.

### Documentation

- Updated `README.md` to reflect the seven feature families, current CLI, independent feature chunking, execution backends, resource profiles, streaming integration, resume and recovery, output contract, and structural audit.
- Updated `docs/INPUT_FORMATS.md` to document paired alignment, normalized sequence identifiers, feature-specific sequence handling, DNAshape fixed-window preprocessing, and local Sei input-length requirements.
- Updated `docs/OUTPUTS.md` to distinguish authoritative matrices, schemas, convenience exports, independent chunk artifacts, execution metadata, and audit reports.
- Removed reliance on obsolete CLI examples in the updated documentation.

### Known limitations and follow-up

- The new structural audit is not an independent numerical correctness assessment and does not replace feature-specific scientific validation.
- Comprehensive Slurm failure classification is not part of the structural audit. Job-level execution history and failure information remain available through `chunk_status.tsv` and execution logs.
- All current feature families use independent chunk grids. Separate one-shot feature auditing would need to be implemented if one-shot feature execution is introduced in the future.
- The pre-existing preliminary `audit_seqfeat()` function in `pipeline.py` is not the implementation used by the new CLI command. Its eventual retirement or consolidation remains separate cleanup work.
- A paired dummy-input run using `--dummy --dummy-paired` without explicit input paths failed because `config.input1` was unset when FASTA processing began. Explicit paired FASTA inputs provided a successful workaround. The dummy-input generation bug was subsequently resolved as documented above.

## 2026-12-31 — Current production architecture snapshot

This entry summarizes previously implemented capabilities verified or documented during the December repository review; it does not imply that all features were first implemented on this date.

### Feature extraction

- Seven supported feature families: `polyrun`, `gc`, `kmer`, `fimo`, `dnashape`, `deepbind`, and `deepsea`.
- Single and paired FASTA workflows.
- Independent feature-specific chunk grids and configurable chunk sizes.
- DNAshape-only center-truncation through `--dnashape-window-size` and `--dnashape-center-policy`; other features continue to use full input sequences.
- DeepBind-specific conversion of non-ACGT nucleotide symbols to N and validation of selected model assets.
- HumanBase API and local Sei backends for the `deepsea` feature family.
- FIMO significant-hit schema alignment, including zero-filled absent significant hits when required by the fixed motif schema.
- Optional suppression of bulky FIMO side tables without removing FIMO feature columns from the primary matrices.

### Execution and recovery

- Serial, local parallel, and Slurm executors.
- Feature-specific Slurm resource profiles, including chunk sizes, CPU, memory, time, and in-flight job limits.
- Recording of resolved configuration, planned chunks, and effective Slurm settings in the run plan.
- Slurm lifecycle, backpressure, recoverable-state retry, and failure-reporting infrastructure.
- Default automatic retry configuration for PREEMPTED and NODE_FAIL.
- Resource-aware recommendations for investigating OOM and TIMEOUT failures.
- Chunk-level validation metadata and completion markers for resume.
- Final merge execution inside the wrapper or through a separate Slurm job.

### Integration and output contract

- Independent feature-chunk outputs organized under `.out/chunks/{prefix}/{feature}/chunk_0000/`.
- Memory-efficient, verified streaming integration of feature tables.
- Authoritative sequence-level feature and paired differential matrices.
- Exported, ordered column schema files.
- Original-to-normalized identifier mappings and normalized sequence backbone.
- Final merge report documenting missing, extra, and duplicated sequence IDs.
- Machine-readable chunk lifecycle and execution status records.
- Optional global side and per-feature exports disabled by default to reduce unnecessary memory, storage, and I/O.

## 2026-03-12 — Documentation synced to current branch behavior

- Updated docs to reflect that `deepsea` is implemented and exposed in the feature registry
- Updated docs to reflect that paired FASTA mode is supported
- Clarified that paired BED and paired VCF-style TSV are still unsupported
- Added explicit editable-install and test guidance so `pytest` works consistently in development environments
- Documented paired side exports and diff-table behavior at the top-level output layer

## 2026-02-13 — DeepSEA / Sei integration working end-to-end

- Added `deepsea` feature module backed by HumanBase job submission
- Added cache reuse for previously downloaded prediction tables when returned IDs still match the submitted FASTA
- Added strict row-ID validation between submitted FASTA records and downloaded prediction tables
- Added optional controlled resubmission on ID mismatch
- Added top-level convenience export support for `deepsea.*` columns

## 2026-02-09 — Added DeepBind feature with robust IDS handling

- Added `deepbind` feature module that runs DeepBind on chunk FASTA and returns per-sequence model score columns
- Added DeepBind asset auto-install from Zenodo unless disabled
- Implemented IDS generation filtered by species and experiment technology
- Pruned IDS entries lacking `db/params/<ID>.txt`
- Regenerated stale IDS caches automatically
- Added top-level convenience export: `{prefix}_deepbind.tsv`

## 2026-02-09 — Added DNA shape feature

- Added `dnashape` feature module powered by `DNAshapeR` via `Rscript`
- Added top-level convenience export: `{prefix}_dnashape.tsv`
- Enforced or checked uniform sequence length per processed FASTA chunk
- Added skip-with-warning behavior on mixed-length FASTA input

## 2026-02-09 — Added GC and k-mer features

- Added `gc` feature module with `gc.length`, `gc.gc_count`, and `gc.gc_content`
- Added `kmer` feature module with configurable `--kmer-k`
- Added top-level convenience exports:
  - `{prefix}_polyrun.tsv`
  - `{prefix}_gc.tsv`
  - `{prefix}_kmer.k<k>.tsv`

## 2026-02-06 — FIMO output contract finalized

- `{prefix}.features.tsv` established as the authoritative sequence-level matrix
- `{prefix}.features_categories.tsv` limited to sequence-level columns only
- raw hit-level FIMO outputs split per DB:
  - `{prefix}.fimo_CIS_BP.tsv`
  - `{prefix}.fimo_ENCODE.tsv`
- combined significant-hit logic standardized through `--fimo-q-cutoff`
- wide significant-hit columns included in categories, while raw hit-level columns remain excluded

## 2026-02-05 — Chunked pipeline working end-to-end

- Confirmed `seqfeat run` executes in Singularity and HPC-style contexts
- Chunk outputs live under `.out/chunks/{prefix}/chunk_0000/` with `DONE` markers
- `--resume` skips completed chunks

## 2026-12-31 — Release validation and environment portability

### Release candidate

- Development commit: `cf8097f`.
- Package version: `0.1.0b1`.
- Build artifacts: Python wheel and source distribution.
- Package discovery restricted to `seqfeat` and `seqfeat.features`.
- Generated outputs, runtime assets, and local backups excluded from
  version control and release package contents.

### Fresh Python environment validation

- Python: 3.11.
- NumPy: 2.4.6.
- pandas: 3.1.2.
- pytest: 9.2.0.
- Wheel installation and CLI execution: PASS.
- Single and paired GC numerical smoke tests: PASS.
- Regression suite: 216 tests passed, 10 subtests passed.
- Dependency consistency check: PASS.

### Fresh Conda environment validation

The revised environment.yml was successfully resolved and installed
using strict channel priority.

Validated components:

| Component | Version |
|---|---|
| Python | 3.11 |
| NumPy | 1.26.4 |
| pandas | 2.2.1 |
| SAMtools | 1.24 |
| BEDTools | 2.31.1 |
| MEME Suite / FIMO | 5.5.9 |
| R | 4.3.3 |
| DNAshapeR | 1.30.0 |
| Biostrings | 2.70.1 |

Real FIMO and DNAshapeR execution passed in the fresh Conda
environment. DNAshapeR generated 358 columns for two test sequences.
Streaming integration and output validation completed successfully.

The local Sei development runtime used:

- PyTorch 2.3.1+cu121.
- CUDA build 12.1.
- h5py 3.10.0.
- SciPy 1.17.1.

SciPy was added to the optional sei-local dependencies because
the inspected external Sei model directly imports scipy.interpolate.
The unused Selene SDK dependency was removed from environment.yml.
Fresh-environment local Sei inference requires separate validation.

### Amarel HPC environment lessons

1. Temporary directories under /tmp are node-local. Restarting an srun
   session on a different compute node can make the previous temporary
   environment, build artifacts, and validation logs inaccessible.

2. Environment variables exported in one terminal session are not
   necessarily retained when a new session is started.

3. Conda shell initialization may need to be repeated after restarting
   a shell. On the development HPC system, source the conda.sh script
   before activating a Conda environment.

4. Preloaded HPC software can override Conda executables. During
   validation, the community SAMtools 1.23 executable was initially
   selected instead of environment-local SAMtools 1.24.

5. Inherited Python paths or user site-packages can expose unrelated
   Jupyter and Kipoi packages, producing misleading pip check errors.

6. Isolating Python paths, disabling user site-packages, placing
   CONDA_PREFIX/bin first in PATH, and refreshing shell command
   resolution eliminated these issues. The isolated environment
   passed pip check and selected SAMtools 1.24 correctly.

7. Conda package metadata can differ from the actual imported Python
   versions when pip packages overwrite Conda-managed packages.
   Runtime imports and executable versions must therefore be verified.

### Shared-storage release validation

After changing Amarel compute nodes, the original node-local temporary
environment was inaccessible. A replacement environment was created
successfully on shared project storage:

- Validation directory:
  /projectsp/f_ak1833_1/jliu/test/seqfeat-release-89tpJK
- Conda environment creation: PASS.
- Further optional-feature validation: pending.

The shared-storage environment is a development-validation resource,
not a prerequisite or hard-coded path for public SeqFeat users.

### Additional release validation — 2026-12-31

#### Distribution packaging

A build directly from the working tree exposed a packaging issue:
setuptools included two untracked Python backup modules despite their
exclusion by .gitignore:

- seqfeat/pipeline.bak.py
- seqfeat/fimo_streaming.bak.py

Both obsolete backup files were removed with user approval.
The build directory and seqfeat.egg-info were removed before rebuilding.

Final distribution audit: PASS.

- Wheel: 133 KB, 38 entries.
- Source distribution: 153 KB, 68 entries.
- Unexpected entries detected by archive screening: 0.
- Fresh Conda wheel installation: PASS.
- pip check: PASS.
- Package import and CLI executable resolved to the isolated environment.

Future release builds should originate from a clean Git checkout
rather than a development working tree containing ignored files.

#### DeepBind fresh-environment validation

- Installed release wheel: seqfeat 0.1.0b1.
- Executor: serial.
- Existing DeepBind assets reused.
- Strict execution: PASS.
- Sequence rows: 2.
- Feature columns: 515.
- Total feature values: 1,030.
- Missing, nonnumeric or infinite values: 0.
- Output integrity audit: PASS.

#### Local Sei fresh-environment validation

Validated optional CPU inference environment:

- Python: 3.11.17.
- NumPy: 1.26.4.
- pandas: 2.2.1.
- SciPy: 1.17.1.
- h5py: 3.16.0.
- PyTorch: 2.3.1+cpu.
- CUDA runtime: None.
- pip check: PASS.

Inference configuration:

- Backend: sei_local.
- Model: Sei.
- Device: CPU.
- Input mode: exact.
- Input length: 4,096 bp.
- Batch size: 1.
- DataLoader workers: 0.
- Existing model assets from Zenodo record 4906997.
- Executor: serial.
- Strict execution: PASS.

Output validation:

- Sequence rows: 2.
- Feature columns: 21,907.
- Total prediction values: 43,814.
- Duplicate IDs: 0.
- Duplicate columns: 0.
- Missing, nonnumeric or infinite values: 0.
- Minimum prediction: 4.849149e-09.
- Maximum prediction: 0.693064.
- Output integrity audit: PASS.

#### Validation limitations

These tests establish installed-package execution and output integrity.
They do not independently establish prediction accuracy, GPU portability,
fresh asset provisioning, or compatibility with every supported platform.

The MIT license classifier deprecation warning remains pending
licensing finalization. Remote GitHub Actions execution also remains
unverified.
