# SeqFeat Devlog (DEVLOG.md)

A chronological log of major development decisions, output contract changes, and pipeline milestones.

## 2026-02-05 — Chunked pipeline working end-to-end

- Confirmed `seqfeat run` executes in Singularity/HPC context.
- Chunk outputs live under `.out/chunks/{prefix}/chunk_0000/` with `DONE` markers.
- `--resume` skips completed chunks.

## 2026-02-06 — FIMO output contract finalized

### Output contract updates
- `{prefix}.features.tsv` is authoritative sequence-level matrix.
- `{prefix}.features_categories.tsv` describes **sequence-level columns only**:
  - includes sig-wide columns (`fimo_n_*`, `fimo_score_*`)
  - excludes hit-level raw FIMO columns from `{prefix}.fimo_<DB>.tsv`
- Per-DB raw outputs written to:
  - `{prefix}.fimo_CIS_BP.tsv`
  - `{prefix}.fimo_ENCODE.tsv`
  - (no combined `{prefix}.fimo.tsv`)
- Added `--fimo-q-cutoff` (default 0.05) and ensured run plan records the **effective** cutoff value used.

## 2026-02-09 — Added GC + k-mer features; top-level per-feature exports

### Changes
- Added `gc` feature module (GC content; outputs `gc.length`, `gc.gc_count`, `gc.gc_content`).
- Added `kmer` feature module (k-mer counts; default 5-mers) with CLI flag `--kmer-k`.
- Added convenience top-level exports derived from the final feature matrix:
  - `{prefix}_polyrun.tsv`
  - `{prefix}_gc.tsv`
  - `{prefix}_kmer.k<k>.tsv`

### Notes
- With chunking enabled, per-feature tables are written chunk-locally under:
  - `.out/chunks/{prefix}/chunk_XXXX/.out/features/`
- The top-level `{prefix}_*.tsv` convenience exports are derived from the final merged `{prefix}.features.tsv`.
- `kmer` counting skips windows containing non-ACGT characters.

## 2026-02-09 — Added DNA shape feature (DNAshapeR)

- Added `dnashape` feature module powered by `DNAshapeR` executed via `Rscript`.
- Added top-level convenience export: `{prefix}_dnashape.tsv` (derived from the final merged matrix).
- Enforced/checked uniform sequence length within the processed FASTA (per chunk) for `dnashape`.
- Pipeline notes: `dnashape` writes chunk-local intermediate files to `chunk_cfg.outdir` and relies on `chunk_cfg.prefix` for unique filenames.

## 2026-02-09 — Added DeepBind feature (auto-download + robust IDS)

### Changes
- Added `deepbind` feature module that runs DeepBind on the chunk FASTA via stdin and returns per-sequence model score columns (`deepbind.<MODEL_ID>`).
- Added DeepBind asset auto-install from Zenodo into `assets/deepbind/zenodo_<record>/...` (unless `--no-auto-download`).
- Implemented `ensure_deepbind_ids()`:
  - filters `db/db.tsv` by species and experiment technology
  - **prunes IDs** lacking param files under `db/params/<ID>.txt`
  - validates cached IDS files and regenerates if stale (prevents runtime failures like missing `D00290.001.txt`)
- Added top-level convenience export: `{prefix}_deepbind.tsv` derived from the final merged matrix.

### Notes
- DeepBind bundles may unzip into a nested folder; asset resolution must discover the bundle root containing `deepbind` and `db/db.tsv`.
- If DeepBind emits “Could not open param file …” to STDOUT, treat it as a hard failure.
- Minor performance note: constructing the deepbind score DataFrame should avoid repeated column insertions (can trigger pandas fragmentation warnings); prefer constructing with `pd.concat` or inserting `seq_id` once.
