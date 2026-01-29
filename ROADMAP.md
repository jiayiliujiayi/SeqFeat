# SeqFeat Roadmap

_Last updated: 2026-01-28_

SeqFeat (`seqfeat`) is a Typer-based CLI for sequence featurization on HPC (Conda-first; Singularity-friendly). The project is currently focused on **robust input ingestion, sanitization, normalization, and reproducible planning (`--dryrun`)** before implementing heavy feature computation.

---

## Guiding principles

- **Sanitize early**: convert arbitrary record IDs into stable `seq0..seqN-1` before any downstream processing.
- **Reproducible runs**: seed-controlled, always emit a `{outdir}/{prefix}.run_plan.json` describing resolved inputs, outputs, and dependency checks.
- **HPC-first ergonomics**: no Docker requirement during development; compatible with Singularity.
- **External assets**: large reference files are not bundled; they are checked under `--asset-dir` and downloaded once if missing (Zenodo planned, but URL-agnostic).

---

## Current status (baseline)

### Implemented
- CLI shape: `seqfeat run ...`
- `--dryrun`: creates run plan JSON + logs under `{outdir}/.out/log/{prefix}.log`
- Inputs:
  - FASTA
  - BED (3-col or 4-col with name)
  - VCF-like TSV (**5-column TSV**: `chr pos name ref alt`), tolerant of ragged rows (`NF>=5`, extras ignored)
- Sanitization (`--sanitize` default True):
  - emits `*.id_map.input1.tsv`
  - uses `seq0..seqN-1` as stable join keys
- Normalization:
  - BED → fixed-length windows → FASTA using reference genome
  - VCF TSV (single-input only) → window BED → **ref + alt FASTA**
- Feature framework:
  - `seqfeat/features/` scaffold (`base.py`, `registry.py`, `fimo.py`)
  - dependency checks run in dryrun (`--strict/--no-strict`)
- Tests:
  - minimal pytest suite; currently passing

### Not implemented yet
- Non-dryrun feature computation (joining per-feature tables into a final feature matrix)
- Paired mode for FASTA/BED (VCF TSV “paired” is represented by ref/alt outputs, not `--input2`)
- Dummy generation (`--dummy`) end-to-end

---

## Milestones

### P0 — Enable non-dryrun execution + first real feature (FIMO)

**P0.1 Non-dryrun execution skeleton**
- Implement compute branch in `pipeline.py`:
  - build base DF keyed by `seq_id`
  - iterate selected features; each returns DF keyed by `seq_id`
  - left-join into final matrix
  - write outputs
- Add I/O helpers:
  - TSV output as default (R-friendly)
  - optional parquet later
- Outputs (proposal):
  - `{outdir}/{prefix}.features.tsv`
  - `{outdir}/{prefix}.run_plan.json` (also in non-dryrun)
  - id map TSV(s) if sanitize enabled

**P0.2 Real FIMO feature**
- Add `--motif-db PATH` (preferred) or manage motif DB under assets (later)
- Run `fimo` and summarize per `seq_id`:
  - total hit count
  - best p-value / q-value
  - optional top-N motif hit counts (configurable)
- Write raw artifacts under `{outdir}/{prefix}.fimo/` (or similar)

**P0.3 Output contract + docs**
- Document file outputs in README
- Include a schema snippet for the feature table and run plan

---

### P1 — Paired mode for FASTA/BED (VCF TSV stays single-input)

**P1.1 Paired FASTA**
- Read + sanitize both inputs
- Preflight:
  - record count equality: hard fail if mismatch
  - per-row length equality: warn and set `dnashape_eligible=False` if mismatch
- Provide `ctx.fasta1` and `ctx.fasta2` to paired-capable features

**P1.2 Paired BED**
- Same as FASTA, but normalize both to same window length prior to FASTA extraction

---

### P2 — Dummy mode for stress testing

- Implement `--dummy` generation for:
  - FASTA/BED/VCF TSV
  - “weird” IDs containing `:*<>` (no whitespace)
- Implement `--dummy_paired` for FASTA/BED
- Ensure `--dummy + --dryrun` works: generate → sanitize → normalize → dep-check → run plan → exit
- Add tests for dummy parsing + sanitize mapping robustness

---

### P3 — Additional features (incremental, one feature per milestone)

Suggested order:
1. `dna_shape` (DNAshapeR wrapper; only if `dnashape_eligible=True`)
2. `kmer` counts (fast; no external deps)
3. `deepsea` / `sei` inference (batch_size aware; HPC/GPU considerations)
4. BigWig-based epigenetic summaries (requires bigwig assets + tooling)

Each feature must implement:
- `check_deps(ctx)`
- `compute(ctx) -> DataFrame` keyed by `seq_id`
- optional raw artifact output directory

---

### P4 — Asset management hardening

- Formalize asset registry:
  - hg19/hg38 FASTA URLs + optional checksums
  - optional chrom sizes
- `--no-auto-download`: strict fail with actionable error message
- Optional: index generation (`.fai`) and caching policy

---

### P5 — Documentation + reproducibility polish

- Expand `docs/INPUT_FORMATS.md`:
  - examples for FASTA/BED/vars.tsv
  - ragged TSV behavior
  - VCF TSV indel policy notes
- Keep `docs/DEVLOG.md` updated per milestone
- Add `docs/ROADMAP.md` (this file)

---

### P6 — Packaging + HPC distribution

- Keep Conda dev workflow as primary
- Provide Singularity recipe later (optional)
- Avoid bundling large assets in package wheels/sdist
