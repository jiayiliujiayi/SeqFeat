# SeqFeat

SeqFeat is a chunked, resume-capable sequence featurization CLI designed for HPC/Singularity workflows. It converts supported inputs (FASTA/BED/VCF-TSV) into a **sequence-level feature matrix** and optional convenience tables.

## Quickstart

### FASTA input (single)

```bash
# Tip: resume reuses chunk outputs. For clean reruns after code changes or new features:
rm -rf out/.out/chunks/myrun
rm -f out/myrun.features.tsv out/myrun.features_categories.tsv

seqfeat run \
  --input1 ./tests/data/locs_uniform.fasta \
  --features polyrun,fimo,gc,kmer,dnashape,deepbind \
  --motif-db CIS_BP,ENCODE \
  --outdir out --prefix myrun \
  --chunk-size 5 --executor local --jobs 3
```

### Control significant FIMO threshold

`--fimo-q-cutoff` controls which FIMO hits are considered “significant” for the wide per-motif summary tables:

```bash
seqfeat run \
  --input1 ./tests/data/locs.fasta \
  --features fimo \
  --motif-db CIS_BP,ENCODE \
  --fimo-q-cutoff 0.20 \
  --outdir out --prefix myrun_q20
```

### Control k-mer size

`kmer` defaults to **5-mers**, configurable via `--kmer-k`:

```bash
seqfeat run \
  --input1 ./tests/data/locs.fasta \
  --features kmer \
  --kmer-k 6 \
  --outdir out --prefix myrun_k6
```

### DNA shape features (DNAshapeR)

`dnashape` computes per-position DNA shape features using the R package **DNAshapeR** (via `Rscript`).

Requirements:
- `Rscript` available in the runtime (Singularity image / PATH)
- R packages: `DNAshapeR`, `Biostrings`

Important constraints:
- `dnashape` assumes **uniform sequence length** within each processed FASTA (per-chunk). If your inputs have mixed lengths, split them by length or omit `dnashape`.
- SeqFeat detects mixed lengths and skips `dnashape` with a warning.

Example:

```bash
seqfeat run \
  --input1 ./tests/data/locs_uniform.fasta \
  --features dnashape \
  --outdir out --prefix myrun_shape
```

### DeepBind (protein-binding predictions)

`deepbind` computes per-sequence binding scores using the **DeepBind** executable and its bundled model parameters.

Asset behavior:
- If DeepBind is not present under `assets/deepbind/`, SeqFeat auto-downloads and unzips the Zenodo bundle (unless `--no-auto-download`).
- SeqFeat generates a cached model-id list (`*.ids`) by filtering `db/db.tsv` and **removing IDs missing param files** under `db/params/`.
- If a cached `*.ids` file is stale (contains IDs with missing param files), SeqFeat logs a warning and regenerates it.

Default filtering:
- `--deepbind-species hs` (maps to `Homo sapiens`)
- `--deepbind-tech ChIP-seq,SELEX` (substring match; `SELEX` matches `HT-SELEX`)

Example:

```bash
seqfeat run \
  --input1 ./tests/data/locs_uniform.fasta \
  --features deepbind \
  --outdir out --prefix myrun_deepbind
```

Optional knobs:
- `--deepbind-species <code>` (default `hs`)
- `--deepbind-tech <csv>` (default `ChIP-seq,SELEX`)
- `--deepbind-zenodo-record <id>` (default `18573851`)

## Outputs (top-level contract)

SeqFeat writes the following outputs to `--outdir`:

- `{prefix}.features.tsv` — **authoritative** sequence-level feature matrix
- `{prefix}.features_categories.tsv` — data dictionary for **sequence-level columns only**
- `{prefix}.run_plan.json` — run configuration, resolved assets, chunk plan, dependency check results, etc.
- `{prefix}.fimo_summary.tsv` — per-sequence FIMO summary metrics (aliases-only; no duplicate canonical+alias columns)
- `{prefix}.fimo_<DB>.tsv` — hit-level raw FIMO table for that motif DB (e.g., `CIS_BP`, `ENCODE`)
- `{prefix}.fimo_<DB>_sig_hits_score.tsv` — wide per-sequence table of **significant** motif hit counts + mean scores (q-filtered)

Optional convenience exports (derived from the final `{prefix}.features.tsv`):

- `{prefix}_polyrun.tsv` — `seq_id` + all `polyrun.*`
- `{prefix}_gc.tsv` — `seq_id` + all `gc.*`
- `{prefix}_kmer.k<k>.tsv` — `seq_id` + all `kmer.*` (filename includes the effective k)
- `{prefix}_dnashape.tsv` — `seq_id` + all `dnashape.*`
- `{prefix}_deepbind.tsv` — `seq_id` + all `deepbind.*` model score columns

See `docs/OUTPUTS.md` for full details.

## Feature modules

Current feature modules:

- `polyrun` — max homopolymer run lengths (`polyrun.max_polyA_len`, etc.)
- `gc` — GC composition (`gc.length`, `gc.gc_count`, `gc.gc_content`)
- `kmer` — k-mer counts (default 5-mers; `--kmer-k`), outputs `kmer.k`, `kmer.n_windows`, and columns such as `kmer.k6_AAAAAA`
- `fimo` — motif scanning (multi-DB), plus per-motif significant hit summaries
- `dnashape` — DNAshapeR per-position shape features (`dnashape.<shape>.nt<i>`)
- `deepbind` — DeepBind binding scores for a filtered panel of models (`deepbind.<MODEL_ID>`)

## Resume gotcha

When `--resume` is enabled (default), completed chunks are skipped if `DONE` markers exist under:

- `out/.out/chunks/{prefix}/chunk_0000/DONE`

If you add a new feature module (e.g., `deepbind`) or change feature outputs, **delete the chunk cache** for that prefix to force recomputation:

```bash
rm -rf out/.out/chunks/myrun
rm -f out/myrun.features.tsv out/myrun.features_categories.tsv
```

## Docs

- `docs/INPUT_FORMATS.md` — supported inputs and required flags
- `docs/OUTPUTS.md` — output file contract and column naming
- `docs/DEVLOG.md` — development changelog
- `ROADMAP.md` — planned work
