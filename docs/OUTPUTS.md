# SeqFeat Outputs

This document describes the **top-level output contract** written to `--outdir`.

## 1) `{prefix}.features.tsv` (sequence-level feature matrix)

This is the **authoritative** merged feature matrix (one row per `seq_id`).

Typical columns include:

- `seq_id`
- `polyrun.max_polyA_len`, `polyrun.max_polyT_len`, `polyrun.max_polyC_len`, `polyrun.max_polyG_len`
- `gc.length`, `gc.gc_count`, `gc.gc_content`
- `kmer.k`, `kmer.n_windows`, and k-mer count columns such as `kmer.k5_AAAAA` (or `kmer.k6_AAAAAA` when `--kmer-k 6`)
- `dnashape.<shape>.nt<i>` per-position DNA shape values (e.g., `dnashape.HelT.nt1`, `dnashape.MGW.nt1`), computed by DNAshapeR (NA filled with 0).
- FIMO summary metrics per DB (canonical in `features.tsv`):
  - `fimo.<db_slug>.n_hits`
  - `fimo.<db_slug>.min_pvalue`
  - `fimo.<db_slug>.min_qvalue`
  - `fimo.<db_slug>.max_score`
- FIMO significant wide columns:
  - `fimo_n_<DB>_motif_id_<MID>_alt_id_<ALT>`
  - `fimo_score_<DB>_motif_id_<MID>_alt_id_<ALT>`
- DeepBind model score columns:
  - `deepbind.<MODEL_ID>` for each selected model (e.g., `deepbind.D00328.003`)

Notes:
- `<db_slug>` is normalized to lowercase token form (e.g., `cis_bp`, `encode`)
- `<DB>` is uppercased token form used in filenames (e.g., `CIS_BP`, `ENCODE`)
- DeepBind model panels are determined by `--deepbind-species` and `--deepbind-tech`, then pruned to IDs with `db/params/<ID>.txt`.

## 2) `{prefix}.features_categories.tsv` (data dictionary)

A row-per-column data dictionary describing **sequence-level** columns present in `{prefix}.features.tsv`.

Rules:
- Includes `polyrun.*`, `gc.*`, `kmer.*`, `dnashape.*`, `deepbind.*`, `fimo.*`, and the sig-wide `fimo_n_*` / `fimo_score_*` columns.
- **Must not** include hit-level raw FIMO columns (e.g., `motif_id`, `start`, `q-value`, etc.).

## 3) FIMO outputs

### 3.1 `{prefix}.fimo_<DB>.tsv` (hit-level raw, per DB)

Top-level concatenation of raw hit tables across chunks for each requested motif DB.

Examples:
- `{prefix}.fimo_CIS_BP.tsv`
- `{prefix}.fimo_ENCODE.tsv`

These are **hit-level** and are intentionally excluded from categories.

### 3.2 `{prefix}.fimo_summary.tsv` (sequence-level summary)

Sequence-level summary metrics for FIMO, written as **aliases-only** (no duplicate canonical+alias columns).

Columns are of the form:
- `fimo_<DB>_n_hits`
- `fimo_<DB>_min_pvalue`
- `fimo_<DB>_min_qvalue`
- `fimo_<DB>_max_score`

### 3.3 `{prefix}.fimo_<DB>_sig_hits_score.tsv` (sequence-level, wide)

Per-motif significant hit summaries in wide format:

- `fimo_n_<DB>_motif_id_<MID>_alt_id_<ALT>` = count of significant hits
- `fimo_score_<DB>_motif_id_<MID>_alt_id_<ALT>` = mean score among significant hits

Significance:
- defined by `q-value <= --fimo-q-cutoff` (default 0.05)
- scores for missing motifs are filled with `0.0`

## 4) DeepBind outputs

### 4.1 DeepBind asset + IDS cache (under `assets/`)

When `deepbind` is requested, SeqFeat ensures the DeepBind bundle exists under:

- `assets/deepbind/zenodo_<record>/.../deepbind` (bundle root may be nested after unzip)

SeqFeat generates a cached IDS file under:

- `assets/deepbind/zenodo_<record>/.../ids/deepbind.<species>.tech_<TECH>.ids`

The IDS file is validated against `db/params/<ID>.txt`; stale IDs are removed and the file is regenerated if needed.

### 4.2 DeepBind model score columns in `{prefix}.features.tsv`

DeepBind contributes per-sequence score columns:

- `deepbind.<MODEL_ID>`

The number of columns depends on the selected model panel (species/tech) after pruning.

## 5) Convenience exports

Optional convenience exports derived from the final `{prefix}.features.tsv`:

- `{prefix}_polyrun.tsv` contains: `seq_id` + all `polyrun.*` columns
- `{prefix}_gc.tsv` contains: `seq_id` + all `gc.*` columns
- `{prefix}_kmer.k<k>.tsv` contains: `seq_id` + all `kmer.*` columns; `<k>` reflects the effective `--kmer-k` used
- `{prefix}_dnashape.tsv` contains: `seq_id` + all `dnashape.*` columns
- `{prefix}_deepbind.tsv` contains: `seq_id` + all `deepbind.*` columns

These are redundant with `{prefix}.features.tsv` and exist for UX / downstream tooling.

## Internal outputs (for debugging)

SeqFeat uses chunk-local working directories under:

- `.out/chunks/{prefix}/chunk_0000/` (per chunk)

Within each chunk, feature modules write per-feature tables to:

- `.out/chunks/{prefix}/chunk_0000/.out/features/{prefix}.chunk_0000.<feature>.tsv`

These are primarily for debugging; the authoritative final matrix is `{prefix}.features.tsv`.

## Notes on `dnashape`

- Requires `Rscript` plus R packages `DNAshapeR` and `Biostrings` in the runtime environment.
- Requires uniform sequence length within each processed FASTA (per-chunk).
- DNAshapeR generates intermediate `*.fa..*` files adjacent to the FASTA; SeqFeat cleans them up after extracting results.
