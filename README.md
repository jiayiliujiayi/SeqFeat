# SeqFeat (`seqfeat`)

`seqfeat` is a Typer-based sequence featurization CLI designed for HPC-friendly workflows (Conda-first; Singularity-friendly).

SeqFeat standardizes a **sanitize → normalize → featurize** pipeline across multiple input types and produces:
- a **feature matrix** (`{prefix}.features.tsv`)
- per-feature artifacts (e.g. FIMO raw hits)
- a reproducible **run plan** (`{prefix}.run_plan.json`)

---

## Installation (development)

```bash
# inside your conda env
pip install -e .
```

---

## Quickstart

### Show help
```bash
seqfeat --help
seqfeat run --help
```

### Non-dryrun (FASTA; local chunked execution)
Runs the pipeline and computes requested features. Chunking defaults to 1000 sequences per chunk.

```bash
seqfeat run \
  --input1 tests/data/locs.fasta \
  --features polyrun,fimo \
  --motif-db CIS_BP \
  --outdir out --prefix myrun \
  --chunk-size 1000 \
  --executor local --jobs 8 \
  --resume
```

### Multi motif DBs (comma-separated or repeated flags)
```bash
# comma-separated
seqfeat run --input1 tests/data/locs.fasta --features fimo --motif-db CIS_BP,ENCODE --outdir out --prefix myrun

# repeated flags
seqfeat run --input1 tests/data/locs.fasta --features fimo --motif-db CIS_BP --motif-db ENCODE --outdir out --prefix myrun
```

### Dryrun (FASTA)
Dryrun validates inputs + resolves dependencies and writes a run plan JSON (but does not compute features).

```bash
seqfeat run --dryrun \
  --features fimo \
  --motif-db CIS_BP \
  --input1 tests/data/locs.fasta \
  --outdir out --prefix test_fa
```

### BED → FASTA (requires genome)
```bash
seqfeat run --dryrun \
  --features fimo \
  --motif-db CIS_BP \
  --input1 tests/data/locs.bed \
  --genome hg19 \
  --asset-dir assets \
  --outdir out --prefix test_bed
```

### VCF TSV → ref/alt FASTA (requires genome)
VCF TSV is **single input only** and emits two FASTAs: `ref` and `alt`. (Pairing is internal: ref vs alt.)

```bash
seqfeat run --dryrun \
  --features fimo \
  --motif-db CIS_BP \
  --input1 tests/data/vars.tsv \
  --genome hg19 \
  --asset-dir assets \
  --flank 150 \
  --outdir out --prefix test_vcf
```

---

## Outputs

SeqFeat always writes:

- **Run plan JSON**: `{outdir}/{prefix}.run_plan.json`
- **Log file**: `{outdir}/.out/log/{prefix}.log`

On **non-dryrun**, SeqFeat also writes:

- **Combined feature matrix**: `{outdir}/{prefix}.features.tsv`
- **Feature categories table**: `{outdir}/{prefix}.features_categories.tsv`

Feature-specific outputs (current):
- **FIMO summary (sequence-level)**: `{outdir}/{prefix}.fimo_summary.tsv`
- **FIMO raw hits (concatenated across chunks)**: `{outdir}/{prefix}.fimo.tsv`
- **Poly-run features**: `{outdir}/{prefix}.polyrun.tsv` (sequence-level)

Chunk intermediates live under:
- `{outdir}/.out/chunks/{prefix}/chunk_XXXX/...`

---

## Features

### `polyrun`
Sequence-level max homopolymer run length features:
- `polyrun.max_polyA`
- `polyrun.max_polyT`
- `polyrun.max_polyC`
- `polyrun.max_polyG`

### `fimo`
Runs MEME Suite `fimo` against one or more motif DBs and summarizes hits per sequence.
- Requires `--motif-db` (CIS_BP and/or ENCODE, or a direct path to a `.meme` file).
- Motif assets are downloaded on demand into `{asset_dir}/motifs/` unless `--no-auto-download` is set.

---

## Assets

### Reference genomes (BED / VCF TSV)
BED and VCF TSV require a reference genome FASTA:
- `--genome hg19|hg38`
- `--asset-dir` controls where assets live (default: `assets/`)
- If required assets are missing, the tool can download them once unless `--no-auto-download` is set.

### Motif databases (FIMO)
Supported keys:
- `CIS_BP` (extracted from the MEME motif bundle)
- `ENCODE` (Factorbook motif catalog)

Motif files are cached under:
- `{asset_dir}/motifs/`

---

## Input formats

See: `docs/INPUT_FORMATS.md`

---

## Development notes

See: `docs/DEVLOG.md` and `ROADMAP.md`
