# DEVLOG — SeqFeat

This is a development log for SeqFeat (`seqfeat`), a Typer-based sequence featurizer designed for HPC workflows (Conda-first; Singularity-friendly).

---

## 2026-01-28 — Milestone: Input ingestion, sanitization, normalization, and dryrun planning

### CLI and execution model
- Established CLI shape: `seqfeat run ...` (Typer subcommand).
- Implemented `--dryrun` behavior:
  - Writes `{{outdir}}/{{prefix}}.run_plan.json`
  - Initializes logging to `{{outdir}}/.out/log/{{prefix}}.log`
- Added `--seed` for reproducibility; sets both `random` and `numpy` RNG seeds.

### Inputs and format detection
- Implemented `detect_format()` supporting:
  - FASTA: `.fa`, `.fasta`, `.fna`
  - BED: `.bed`
  - VCF-like TSV: `.tsv`, `.txt` (and `.vcf` if it does not resemble a real VCF header)
- Defined the “VCF” input as **5-column TSV** (VCF-like, not a standard VCF):
  - `chr`, `pos`, `name`, `ref`, `alt`

### Robust VCF TSV parsing
- Fixed prior parser crashes due to ragged rows (extra columns):
  - `read_vcf_tsv()` now parses line-by-line, accepts `NF>=5`, ignores extra columns, and rejects `NF<5` with informative errors.
- Retained backward compatibility:
  - exported `FastaRecord = Record` alias for modules that previously imported `FastaRecord`.

### Sanitization (pre-normalization)
- Confirmed policy: sanitization happens **before** normalization and featurization.
- Implemented mapping outputs:
  - FASTA → `*.id_map.input1.tsv`
  - BED name handling:
    - if name exists, map exported; if not, assigns `seq0..` and exports mapping
  - VCF TSV:
    - uses `name` if present; else assigns `seq0..` and exports mapping

### Normalization
- BED:
  - requires `--genome` and reference FASTA under `--asset-dir`
  - extracts FASTA from genome
- VCF TSV:
  - **single-input only**
  - generates window BED using `--flank`
  - emits **ref** and **alt** sanitized FASTAs:
    - `{{prefix}}.ref.sanitized.fa`
    - `{{prefix}}.alt.sanitized.fa`
  - emits window BED:
    - `{{prefix}}.vcf_window.bed`

### Assets
- Implemented asset checking via `ensure_genome_fasta(genome, asset_dir, auto_download=...)`.
- Policy: large genome references are **not bundled**; tool checks under `--asset-dir` and downloads once if missing.
- Zenodo planned as a hosting location, but the asset registry is URL-agnostic.

### Feature framework
- Added feature plugin scaffold:
  - `seqfeat/features/base.py`, `registry.py`, and placeholder `fimo.py`
- Implemented dryrun dependency checks:
  - `--strict` fails if deps missing
  - `--no-strict` records/warns and continues
- Verified dependency checks resolve `fimo` as a feature and produce `resolved_features` in run plan.

### Testing and QA
- Added `pytest.ini` to ignore runtime/build directories (`out/`, `build/`, etc.).
- Added minimal unit tests:
  - format detection
  - VCF TSV ragged rows acceptance (`NF>=5`)
  - VCF window sizing equals `2*flank + 1`
- Current test status: **5 passed**.

---

## Next planned milestones (high level)

1. Implement non-dryrun compute branch:
   - run selected features
   - join per-feature tables on `seq_id`
   - write `{{prefix}}.features.tsv`
2. Implement real FIMO computation and summarized outputs.
3. Implement paired FASTA/BED mode (VCF TSV remains single-input producing ref/alt).
4. Implement dummy generation (`--dummy`) end-to-end.
5. Add additional features (DNAshape, kmer, DeepSEA/Sei, bigwig summaries).
6. Harden asset registry and documentation.

---

## 2026-02-05 — Milestone: Non-dryrun execution, chunking, and first real features (FIMO + polyrun)

### Non-dryrun execution
- Implemented non-dryrun compute path:
  - resolves features
  - executes features in chunked mode (default chunk size: 1000)
  - merges per-chunk feature tables by `seq_id`
  - writes combined feature matrix: `{outdir}/{prefix}.features.tsv`
  - writes feature category table: `{outdir}/{prefix}.features_categories.tsv`
- Always writes run plan JSON in both dryrun and non-dryrun.

### Chunking + execution
- Added chunk execution controls:
  - `--chunk-size` (default 1000)
  - `--executor serial|local|slurm` (local is multiprocessing-based; slurm optional)
  - `--jobs` for local executor worker count
  - `--resume` to skip completed chunk outputs

### FIMO feature (real compute)
- Implemented real `fimo` execution using MEME Suite binary available in the Conda env.
- Added motif DB support via `--motif-db`:
  - supports `CIS_BP`, `ENCODE`, or a direct `.meme` file path
  - supports multiple DBs via comma-separated value or repeated flags
- Outputs:
  - `{prefix}.fimo_summary.tsv` (sequence-level summarized metrics)
  - `{prefix}.fimo.tsv` (raw hits concatenated across chunks)

### polyrun feature
- Implemented max homopolymer run lengths (A/T/C/G) per sequence.
- Output:
  - `{prefix}.polyrun.tsv` (sequence-level)

### Assets: motif DB auto-download
- Added motif DB caching under `{asset_dir}/motifs/`:
  - CIS-BP is extracted from the MEME motif bundle tarball
  - ENCODE Factorbook motif catalog is downloaded (gz) and gunzipped
