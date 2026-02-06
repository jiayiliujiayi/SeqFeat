# SeqFeat — Outputs

This document specifies the output files produced by `seqfeat run`, including naming conventions, locations, and schemas at a high level.

## Conventions

- `{outdir}`: output directory (CLI `--outdir`, default: `out`)
- `{prefix}`: run prefix (CLI `--prefix`)
- `.out/`: internal working directory under `{outdir}` (not intended as the main deliverable surface)
- `chunk_XXXX`: zero-padded chunk index

SeqFeat always writes a **run plan** and a **log**. Non-dryrun runs additionally write feature tables and feature-specific artifacts.

---

## Always produced (dryrun and non-dryrun)

### Run plan JSON
**Path**
- `{outdir}/{prefix}.run_plan.json`

**Purpose**
- Reproducibility / provenance: captures resolved inputs, normalized FASTA paths, resolved features, dependency checks, executor/chunk settings, and relevant gatekeeper metadata.

### Log file
**Default path**
- `{outdir}/.out/log/{prefix}.log`

**Notes**
- Log destination is controlled by `--log-file` (directory), while file name is `{prefix}.log`.

---

## Produced on non-dryrun

### Combined feature matrix
**Path**
- `{outdir}/{prefix}.features.tsv`

**Type**
- Tab-delimited, wide table.

**Required columns**
- `seq_id` (sanitized stable ID; `seq0..seqN-1`)

**Other columns**
- One or more feature columns, typically namespaced by feature:
  - `fimo.<db>.<metric>`
  - `polyrun.<metric>`

**Row semantics**
- One row per `seq_id` in the normalized input FASTA used for featurization (for VCF TSV this is typically the **ref** FASTA unless you run alt separately or extend the pipeline).

### Feature categories table
**Path**
- `{outdir}/{prefix}.features_categories.tsv`

**Type**
- Tab-delimited, long table.

**Intended schema**
- `feature` : column name as it appears in `{prefix}.features.tsv`
- `category`: high-level category (e.g., `fimo`, `polyrun`)
- `source`  : (optional) additional descriptor (e.g., `CIS_BP`, `ENCODE`, or empty)
- `description` : (optional) short human-readable description

This table is meant to help downstream plotting / feature selection by grouping columns.

---

## Chunk workspace layout (non-dryrun)

Chunks are processed under:

- `{outdir}/.out/chunks/{prefix}/chunk_XXXX/`

A chunk directory typically contains:
- chunk-local sanitized FASTA(s)
- chunk-local `.out/` directories for feature tools (e.g., FIMO output folders)
- a chunk-level feature TSV produced by the feature execution step

These files are considered internal and are primarily used for resume / debugging.

---

## Feature-specific artifacts

### FIMO (`--features fimo`)

FIMO produces both **sequence-level summaries** and **raw hit tables**.

#### FIMO summary (sequence-level)
**Path**
- `{outdir}/{prefix}.fimo_summary.tsv`

**Type**
- Tab-delimited, wide table keyed by `seq_id`.

**Typical columns**
- `seq_id`
- `fimo.<dbslug>.n_hits`
- `fimo.<dbslug>.min_pvalue`
- `fimo.<dbslug>.min_qvalue`
- `fimo.<dbslug>.max_score`

Where `<dbslug>` is a normalized DB identifier derived from `--motif-db` (e.g., `cis_bp`, `encode`).

This summary is designed to be directly mergeable into `{prefix}.features.tsv`.

#### FIMO raw hits (concatenated)
**Path**
- `{outdir}/{prefix}.fimo.tsv`

**Type**
- Tab-delimited, long table (concatenation of all chunk-level `fimo.tsv` files).

**Contents**
- The standard FIMO TSV columns (e.g., `motif_id`, `sequence_name`, `start`, `stop`, `strand`, `score`, `p-value`, `q-value`, `matched_sequence`, etc.) plus:
  - `motif_db` (which DB produced the hit; useful when multi-DB is enabled)

**Where raw chunk files live**
- Within each chunk workspace, e.g.:
  - `{outdir}/.out/chunks/{prefix}/chunk_XXXX/.out/fimo/<...>/fimo.tsv`

The pipeline concatenates these into `{outdir}/{prefix}.fimo.tsv`.

---

### polyrun (`--features polyrun`)

polyrun computes max homopolymer run lengths per sequence.

#### polyrun table (sequence-level)
**Path**
- `{outdir}/{prefix}.polyrun.tsv`

**Type**
- Tab-delimited, wide table keyed by `seq_id`.

**Columns**
- `seq_id`
- `polyrun.max_polyA`
- `polyrun.max_polyT`
- `polyrun.max_polyC`
- `polyrun.max_polyG`

This table is designed to be directly mergeable into `{prefix}.features.tsv`.

---

## Notes on ID mapping and sanitized IDs

If `--sanitize` (default), SeqFeat writes ID maps for each input stream (input1/input2) during preprocessing:

- `{outdir}/{prefix}.id_map.input1.tsv`
- (paired mode planned) `{outdir}/{prefix}.id_map.input2.tsv`

The `seq_id` values used in feature outputs correspond to sanitized IDs and are stable by input row order.

---

## Resume behavior

If `--resume` is enabled, chunk processing will skip chunks that have already produced their expected outputs in the chunk workspace. This makes it safe to re-run interrupted runs without redoing completed chunks.

---

## Future extensions (planned)

- Paired-mode feature tables for FASTA/BED inputs (`--mode paired`)
- Additional feature families (DNA shape, k-mers, deep learning scores, bigWig signal summaries)
- Stronger output schema guarantees and an optional machine-readable manifest of produced artifacts
