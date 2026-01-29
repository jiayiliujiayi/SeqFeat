# SeqFeat (`seqfeat`)

`seqfeat` is a Python-based sequence featurization CLI designed for HPC-friendly workflows (Conda-first; Singularity-compatible).

Current milestone focus is **input handling + sanitization + gatekeeper checks + reference-genome asset management**. Feature computation (e.g., FIMO, DNAshapeR, DeepSEA) will be added incrementally.

---

## Installation (development)

You are currently developing in a Conda environment (Python 3.11 recommended).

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

### Dryrun (FASTA)
```bash
seqfeat run --dryrun \
  --features fimo \
  --input1 tests/locs.fa \
  --outdir out --prefix test_fa
```

### Dryrun (BED → FASTA requires genome)
```bash
seqfeat run --dryrun \
  --features fimo \
  --input1 tests/locs.bed \
  --genome hg19 \
  --asset-dir assets \
  --outdir out --prefix test_bed
```

### Dryrun (VCF TSV → ref/alt FASTA requires genome)
VCF TSV is **single input only** and emits two FASTAs: `ref` and `alt`.

```bash
seqfeat run --dryrun \
  --features fimo \
  --input1 tests/vars.tsv \
  --genome hg19 \
  --asset-dir assets \
  --flank 150 \
  --outdir out --prefix test_vcf
```

---

## Outputs

On `--dryrun`, `seqfeat` writes:

- **Run plan JSON**: `{outdir}/{prefix}.run_plan.json`
- **Log file**: `{outdir}/.out/log/{prefix}.log`

Depending on input type, the run plan will include paths to:
- Sanitized ID mapping tables
- Normalized FASTA files (for BED / VCF TSV)
- Gatekeeper stats (counts, lengths, DNAshape eligibility, etc.)

---

## Input formats

See: `docs/INPUT_FORMATS.md`

---

## Assets (reference genomes)

BED and VCF TSV require a reference genome FASTA.

- `--asset-dir` controls where assets live (default: `assets/`)
- If required assets are missing, the tool can download them **once** (unless `--no-auto-download` is set).

---

## Notes on modes

- `--mode single` (default): one input (FASTA/BED/VCF TSV)
- `--mode paired`: **two inputs** for FASTA or BED only
- For VCF TSV, pairing is derived internally as **ref vs alt**; `--input2` is not allowed.

---

## Development roadmap (near-term)

1. Harden VCF TSV reader to tolerate extra columns and provide clearer parse errors
2. Integrate `--dummy` generation end-to-end
3. Implement first real feature module (start with FIMO) via a feature registry

See: `docs/DEVLOG.md`

---

## License
TBD.


SeqFeat/
├── README.md
├── pyproject.toml
├── LICENSE                      # optional for now
├── .gitignore
├── docs/
│   ├── DEVLOG.md
│   └── INPUT_FORMATS.md
├── seqfeat/
│   ├── __init__.py
│   ├── cli.py                   # Typer app, `seqfeat run ...`
│   ├── types.py                 # Config dataclass + core types/exceptions
│   ├── pipeline.py              # run_pipeline(): sanitize -> gatekeep -> normalize -> plan/execute
│   ├── logging_utils.py         # init_logging(outdir, prefix, log_file, log_level)
│   ├── input_reader.py          # detect_format(), read_fasta(), read_bed(), read_vcf_tsv()
│   ├── sanitize.py              # sanitize_fasta/bed/vcf + write_id_map()
│   ├── normalize.py             # bed_to_fasta(), vcf_to_ref_alt_fastas(), helpers (apply_alt_to_window, etc.)
│   ├── assets.py                # ensure_genome_fasta(), download helpers, URLs, checksums (later)
│   ├── utils.py                 # small shared utilities (paths, subprocess wrappers, hashing)
│   └── features/
│       ├── __init__.py
│       ├── registry.py          # FEATURE_REGISTRY + resolve_features()
│       ├── base.py              # Feature interface (check_deps, run)
│       ├── fimo.py              # first real feature module (planned)
│       ├── dnashape.py          # later
│       ├── deepsea.py           # later
│       └── ...                  # other feature modules
├── tests/
│   ├── data/
│   │   ├── locs.fa
│   │   ├── locs.bed
│   │   ├── vars.tsv
│   │   └── paired/
│   │       ├── locs_1.fa
│   │       ├── locs_2.fa
│   │       ├── locs_1.bed
│   │       └── locs_2.bed
│   ├── test_input_reader.py     # parse + robustness tests (e.g., vcf NF>5)
│   ├── test_sanitize.py         # seq0.. mapping correctness
│   ├── test_gatekeeper.py       # length/count checks
│   ├── test_normalize.py        # bed->fasta; vcf->ref/alt fasta
│   └── test_cli_smoke.py        # `seqfeat run --dryrun ...`
└── scripts/
    ├── dev_smoke.sh             # convenience smoke tests (optional)
    └── lint.sh                  # ruff/black/mypy hooks (optional)
