# SeqFeat (seqfeat) — Development Log

This file tracks design decisions, implemented milestones, known issues, and next steps for the SeqFeat project.

---

## 2026-01-28 — CLI v0 scaffold + dryrun workflow

### Goal
Establish a Typer-based CLI that can:
1) parse inputs and options
2) sanitize identifiers
3) perform gatekeeper checks
4) ensure/download genome assets when required
5) emit a reproducibility-friendly run plan JSON + logs  
without yet running feature computation.

### Decisions
- **CLI framework**: Typer (preferred over argparse for subcommands, help UX, and type annotations).
- **Primary entrypoint**: `seqfeat run ...` (subcommand-based interface).
- **Execution mode**: `--dryrun` validates + prints a plan; no feature computation in v0 milestone.
- **No Slurm arrays/manifests**: explicitly deferred from v0.

### Implemented CLI options (current contract)
- Input / mode
  - `--mode {single,paired}` (default: single)
  - `--genome {hg19,hg38}` (required for BED/VCF transforms; not needed for pure FASTA)
  - `--input1 PATH` (required unless dummy generation is enabled)
  - `--input2 PATH` (required for paired FASTA/BED only)
- Feature selection
  - `--features` accepts comma-separated and/or space-separated lists
- Output control
  - `--outdir` (default: `out`)
  - `--prefix` (default derived from input name; explicit supported)
- Execution controls
  - `--dryrun`
  - `--dummy` and dummy knobs (planned/partially wired; not yet fully integrated)
- Performance
  - `--threads`, `--batch_size`
- Strictness / reproducibility
  - `--strict`
  - `--seed`
- Logging
  - `--log_level`
  - `--log_file` default `.out/log`

### Supported input formats (v0 reader)
- **FASTA**
- **BED**
- **VCF TSV** (5 columns): `chr, pos, name, ref, alt`

Format detection is extension-based (subject to future improvements).

### Sanitization (implemented)
Sanitization happens **before** any normalization or gatekeeper checks.

When `--sanitize` is TRUE (default):
- exported IDs become stable: `seq0..seqN-1` (row-order stable)
- an ID map table is exported (TSV recommended)

Per-format behavior:
- FASTA: sanitize headers, export map: `seq_id, row_index, orig_id`
- BED: if name column exists, map it; otherwise create it; export map
- VCF TSV: if name/ID exists, map it; otherwise create it; export map

Paths to mapping files are logged.

### Gatekeeper checks (implemented / v0)
- FASTA single: sequences must be same length to be DNAshapeR-eligible; if not, warn and mark DNAshapeR skipped.
- FASTA paired: require same record count (else error). If per-row lengths mismatch or variable lengths exist, warn and mark DNAshapeR skipped.
- BED single: intervals normalized to a fixed target length (max length) before extraction.
- BED paired: require same record count (else error). Both inputs normalized to a shared target length before extraction.
- VCF TSV: see VCF section below.

### Reference genome assets (implemented via `assets.py`)
- BED and VCF TSV require a reference genome FASTA.
- Tool checks `--asset-dir` for required files; if missing, can auto-download (one-off) unless disabled.
- Source does not have to be Zenodo (UCSC acceptable).
- `ensure_genome_fasta()` is the primary asset gate.

### VCF TSV: single input only, emits ref+alt FASTA (implemented)
VCF TSV does **not** support paired input files.

Behavior:
- `--input2` is rejected for VCF TSV.
- `--mode paired` is ignored (informational log), since pairing is derived internally.
- After sanitization, VCF TSV is converted into two FASTA files using:
  - reference genome
  - `--flank` (default 150)
  - `--indel_policy`

Outputs:
- `{prefix}.ref.sanitized.fa`
- `{prefix}.alt.sanitized.fa`

These become the downstream “paired” sequences for variant-centric features.

### Observability / reproducibility outputs (implemented)
- Log file written to: `{outdir}/.out/log/{prefix}.log`
- Run plan JSON written to: `{outdir}/{prefix}.run_plan.json`
  - includes config snapshot
  - detected formats
  - id_map paths
  - normalized fasta paths (where applicable)
  - gatekeeper stats (counts, lengths, target lengths, VCF stats)

### Issues encountered + resolutions
- **Typer command shape**:
  - Initially `seqfeat run` was not wired correctly → fixed by implementing subcommand.
- **Circular imports**:
  - `normalize.py` attempted `from .normalize import ...` → fixed by removing self-import and keeping helpers local (or splitting helpers later).
- **Function rename mismatch**:
  - pipeline imported `vcf_to_fasta` while normalize exposed `vcf_to_ref_alt_fastas` → fixed by updating pipeline import and/or adding compatibility alias.
- **VCF TSV parsing error**:
  - Pandas `ParserError: Expected 5 fields ... saw 6` indicates malformed TSV rows (extra tab/column).
  - Plan: either enforce strictly 5 columns for tests OR make `read_vcf_tsv()` tolerant of extra columns and slice first 5.

---

## Current status
- `seqfeat run --dryrun ...` works for FASTA and BED transforms and writes run_plan + logs.
- VCF TSV path is close; remaining work is stabilizing TSV parsing and confirming ref/alt FASTA generation end-to-end on real test inputs.

---

## Next milestones (near-term)
### M1 — Robust input reader + VCF TSV hardening
- Make `read_vcf_tsv()` robust to extra columns (NF >= 5) and ignore extras
- Validate and log malformed rows more clearly
- Confirm that `{prefix}.ref.sanitized.fa` and `{prefix}.alt.sanitized.fa` are always emitted in dryrun

### M2 — Dummy generation fully integrated
- `--dummy --dummy_format {fasta,bed,vcf}` generates synthetic inputs (including weird IDs like `:*<>`)
- `--dummy --dryrun` generates inputs → sanitize → normalize → plan → exit
- Confirm mapping tables cleanly preserve original IDs

### M3 — First real feature execution (FIMO)
- Add feature registry
- Implement `features/fimo.py` with:
  - dependency checks
  - minimal output table keyed by `seq_id`
- Implement feature merging on `seq_id`
- Produce final feature table outputs and keep run_plan for reproducibility

---

## Longer-term roadmap (deferred)
- Containerization (Docker for general users; Singularity definition for HPC)
- Web app wrapper (after CLI stabilizes)
- Slurm manifest/array support for large-scale runs
- Asset management improvements (version pinning, checksum verification, Zenodo record support)
