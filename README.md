# SeqFeat

SeqFeat is a scalable, chunked, resume-capable command-line tool for extracting sequence-level features from genomic DNA.

It integrates seven feature families into a unified feature matrix and supports single-sequence and paired-sequence analysis using serial, local parallel, or Slurm execution. SeqFeat is designed for both small-scale analyses and large-scale genomic datasets processed on HPC systems.

## Features

- Single and paired sequence analysis.
- Seven integrated feature families.
- Independent, feature-specific chunking.
- Serial, local parallel, and Slurm execution.
- Feature-specific Slurm resource profiles.
- Validated checkpointing and resume.
- Automatic retry of selected recoverable Slurm failures.
- Memory-efficient streaming integration of feature tables.
- Separate merge/finalize jobs for large Slurm analyses.
- Machine-readable execution and validation reports.
- Structural auditing of completed outputs.

## Installation

SeqFeat supports a lightweight Python installation and a Conda-based
bioinformatics environment. Python 3.11 is the validated release
configuration.

### Option 1: Core Python installation

From the cloned repository:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install .
```

This installation supports core sequence features such as GC content,
k-mer frequencies, and nucleotide homopolymer runs without external
bioinformatics tools.

Additional feature families require their corresponding executables,
R packages, model assets, or network services.

### Option 2: Conda bioinformatics environment

For analyses requiring FIMO, DNAshapeR, or genomic sequence processing:

```bash
CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
conda activate seqfeat-dev
python -m pip install --no-deps .
```

The supplied environment defines the required Python dependencies and
the following validated bioinformatics components:

| Component | Version |
|---|---|
| SAMtools | 1.24 |
| BEDTools | 2.31.1 |
| MEME Suite / FIMO | 5.5.9 |
| R | 4.3.3 |
| DNAshapeR | 1.30.0 |
| Biostrings | 2.70.1 |

On HPC systems, preloaded software modules or inherited Python paths
may override the active Conda environment. If this occurs, isolate
the environment before installation and execution:

```bash
unset PYTHONPATH
export PYTHONNOUSERSITE=1
export PATH="$CONDA_PREFIX/bin:$PATH"
hash -r
```

### Optional local Sei inference

Install the additional Python dependencies for local Sei inference:

```bash
python -m pip install ".[sei-local]"
```

For GPU inference, select a PyTorch build compatible with the target
hardware and CUDA runtime. The full-feature development environment
used PyTorch 2.3.1 with CUDA 12.1, h5py 3.10.0, and SciPy 1.17.1.
This is a previously used configuration rather than a requirement
for all installations.

DeepBind, motif databases, reference genomes, and local Sei model
files are managed separately from the Python package. Their
availability and usage terms depend on the selected feature families
and external resources.

### Verify installation

```bash
python -m pip check
seqfeat --help
seqfeat run --help
seqfeat audit --help
```

For development and regression testing:

```bash
python -m pip install ".[dev]"
python -m pytest -q
```

## Quick start

### Single FASTA

```bash
seqfeat run \
    --input1 sequences.fa \
    --features gc,kmer,polyrun \
    --outdir out \
    --prefix single_demo \
    --executor serial
```

### Paired FASTA

```bash
seqfeat run \
    --input1 ref.fa \
    --input2 alt.fa \
    --mode paired \
    --features gc,kmer,polyrun \
    --outdir out \
    --prefix paired_demo \
    --executor local \
    --jobs 4
```

Paired input files must contain corresponding records in the same order.

Side-specific columns are labeled `input1` and `input2`. Differential features are calculated as `input2 - input1` for compatible numeric features. For reference/alternate sequences, providing REF as input1 and ALT as input2 therefore produces ALT-minus-REF differences.

### Reproducible installation smoke test

The following example requires no external models, databases, or
genomic reference files.

```bash
mkdir -p smoke_test
cd smoke_test

printf '>a\nAAAA\n>b\nCCCC\n>c\nACGT\n' > ref.fa
printf '>a\nCCCC\n>b\nAAAA\n>c\nACGT\n' > alt.fa

seqfeat run \
    --mode single \
    --input1 ref.fa \
    --features gc \
    --executor serial \
    --prefix single \
    --outdir single_out \
    --no-auto-download \
    --strict

seqfeat run \
    --mode paired \
    --input1 ref.fa \
    --input2 alt.fa \
    --features gc \
    --executor serial \
    --prefix paired \
    --outdir paired_out \
    --no-auto-download \
    --strict
```

Expected values in `single_out/single.features.tsv`:

| seq_id | gc.gc_content | gc.gc_count | gc.length |
|---|---:|---:|---:|
| seq0 | 0.0 | 0 | 4 |
| seq1 | 1.0 | 4 | 4 |
| seq2 | 0.5 | 2 | 4 |

Expected values in `paired_out/paired.features.diff.tsv`:

| seq_id | gc.diff.gc_content | gc.diff.gc_count | gc.diff.length |
|---|---:|---:|---:|
| seq0 | 1 | 4 | 0 |
| seq1 | -1 | -4 | 0 |
| seq2 | 0 | 0 | 0 |

These values verify sequence-level GC calculations and the
ALT-minus-REF differential convention. Sequence identifiers are
normalized to zero-based IDs in the feature tables.

## Supported input formats

| Format | Single mode | Paired mode | Requires --genome |
|---|---|---|---|
| FASTA | Yes | Yes | No |
| BED | Yes | No | Yes |
| VCF-style TSV | Yes | Internally generated REF/ALT | Yes |

VCF-style TSV inputs generate REF and ALT sequences internally and do not require `--input2`.

See [Input Formats](docs/INPUT_FORMATS.md) for details.

## Feature families

| Feature | Description | External dependency |
|---|---|---|
| `polyrun` | Maximum homopolymer run lengths | None specific to this feature |
| `gc` | GC composition and canonical-base counts | None specific to this feature |
| `kmer` | K-mer counts | None specific to this feature |
| `fimo` | Motif scanning and significant-hit summaries | MEME Suite FIMO and motif databases |
| `dnashape` | Position-specific DNA shape | R, DNAshapeR and Biostrings |
| `deepbind` | Protein-binding predictions | DeepBind executable and model assets |
| `deepsea` | Regulatory sequence predictions | HumanBase API or local Sei assets and runtime |

Multiple feature families can be requested together:

```bash
--features polyrun,gc,kmer,fimo,dnashape,deepbind,deepsea
```

### K-mer features

The default k-mer size is 5.

```bash
seqfeat run \
    --input1 sequences.fa \
    --features kmer \
    --kmer-k 6 \
    --outdir out \
    --prefix kmer6
```

Windows containing non-ACGT bases are excluded from canonical k-mer counting.

### FIMO motif scanning

```bash
seqfeat run \
    --input1 sequences.fa \
    --features fimo \
    --motif-db CIS_BP,ENCODE \
    --motif-species Homo_sapiens \
    --fimo-q-cutoff 0.05 \
    --outdir out \
    --prefix motifs
```

FIMO produces sequence-level motif summaries and motif-specific significant-hit counts and mean scores. The significance threshold is controlled by `--fimo-q-cutoff`, which defaults to 0.05.

For large datasets, use:

```bash
--no-write-fimo-side-tables
```

This suppresses bulky top-level FIMO side tables without removing FIMO-derived columns from the authoritative feature and differential matrices.

### DNA shape

DNA shape features are generated using DNAshapeR through Rscript. Position-specific features require consistent sequence lengths.

For datasets containing longer sequences, a fixed window can be applied specifically to DNAshape:

```bash
seqfeat run \
    --input1 sequences.fa \
    --features dnashape \
    --dnashape-window-size 200 \
    --dnashape-center-policy middle \
    --outdir out \
    --prefix shape
```

Sequences longer than the requested window are center-truncated. Shorter sequences are not padded by this option.

In paired mode, the default center policy assumes that the variant is located at the sequence midpoint. Other feature families continue to use the full input sequence.

A 200-bp window is recommended when a consistent positional feature schema is needed across datasets whose sequences are at least 200 bp long.

### DeepBind

```bash
seqfeat run \
    --input1 sequences.fa \
    --features deepbind \
    --outdir out \
    --prefix binding
```

DeepBind uses its executable, model identifiers, and associated parameter files. SeqFeat supports automatic asset initialization and validation, including checking that selected model IDs have corresponding parameter files.

Non-ACGT nucleotide symbols are converted to N for DeepBind input only. Other feature families retain their own input-handling behavior.

Explicit asset configuration is supported through:

- `--deepbind-dir`
- `--deepbind-exe`
- `--deepbind-ids`
- `--deepbind-zenodo-record`

### DeepSEA and Sei

The `deepsea` feature family supports two backends:

| Backend | Description |
|---|---|
| `api` | HumanBase API submission |
| `sei_local` | Local Sei inference |

The default backend is `api`, and the default model is `sei`.

#### HumanBase API

```bash
seqfeat run \
    --input1 sequences.fa \
    --features deepsea \
    --deepsea-backend api \
    --deepsea-model sei \
    --deepsea-assembly hg38 \
    --outdir out \
    --prefix regulatory_api
```

API submission requires network access. SeqFeat validates returned sequence IDs against submitted records.

#### Local Sei

```bash
seqfeat run \
    --input1 sequences_4096bp.fa \
    --features deepsea \
    --deepsea-backend sei_local \
    --deepsea-model sei \
    --sei-input-mode exact \
    --sei-device auto \
    --sei-batch-size 128 \
    --outdir out \
    --prefix regulatory_local
```

Local Sei requires the corresponding model assets and a compatible inference environment. The default required model input length is 4096 bp.

Input-length handling is configurable through:

- `--sei-input-mode`
- `--sei-short-policy`
- `--sei-require-len`

Padding shorter sequences is a modeling choice and should be selected deliberately rather than treated as equivalent to using complete genomic sequence context.

## Execution modes

| Executor | Behavior |
|---|---|
| `serial` | Execute tasks sequentially |
| `local` | Execute tasks using parallel local workers |
| `slurm` | Submit independent feature-chunk jobs to Slurm |

### Local execution

```bash
seqfeat run \
    --input1 sequences.fa \
    --features gc,kmer \
    --executor local \
    --jobs 4 \
    --chunk-size 10000 \
    --outdir out \
    --prefix local_demo
```

`--jobs` controls the number of parallel local workers. `--threads` controls threads within individual feature tasks.

### Slurm execution

```bash
seqfeat run \
    --input1 sequences.fa \
    --features gc,kmer \
    --executor slurm \
    --chunk-size 10000 \
    --slurm-max-jobs 20 \
    --slurm-sbatch-args "--cpus-per-task=1 --mem=8G --time=04:00:00" \
    --outdir out \
    --prefix slurm_demo
```

The SeqFeat wrapper must run in an environment where the required Slurm commands and child-job runtime are available. Cluster-specific partition, account, QoS, and resource settings should be supplied as appropriate.

## Feature-specific resource profiles

Feature families have different computational and memory requirements. SeqFeat therefore supports independent chunk grids and feature-specific resource profiles.

A small example resource profile:

```yaml
features:
  gc:
    chunk_size: 100000
    child_cpus: 1
    child_mem: 4G
    child_time: "01:00:00"
    max_inflight: 2

  kmer:
    chunk_size: 10000
    child_cpus: 1
    child_mem: 8G
    child_time: "02:00:00"
    max_inflight: 4
```

Use the profile with:

```bash
--resource-profile resources.yaml
```

Supported resource settings include:

- `chunk_size`
- `child_cpus`
- `child_mem`
- `child_time`
- `max_inflight`
- `sbatch_args`
- `merge_mem`
- `merge_time`

The repository includes an all-feature example profile under `seqfeat_all_features_sample_scripts/`.

Resource values should be adjusted for the input size, sequence length, feature schema, cluster limits, and available memory.

## Streaming integration and separate merge jobs

SeqFeat integrates independent feature-chunk tables using memory-efficient, validated streaming procedures.

For large Slurm workloads, a separate merge job can be requested with:

```bash
--submit-merge-job
```

Merge resources can be specified explicitly:

```bash
--merge-sbatch-args "--mem=128G --time=08:00:00"
```

Alternatively, chunk computation and integration can be performed in separate stages:

- `--no-final-merge`: compute feature chunks without final integration.
- `--merge-only`: merge existing feature chunks without recomputing them.

A merge-only invocation must retain the original input, feature, and relevant configuration arguments so that the run plan can be reconstructed.

## Resume and recovery

Resume is enabled by default. SeqFeat validates existing chunk outputs before reusing them, rather than blindly trusting completion markers.

Validated chunk outputs can be reused using:

```bash
--resume
```

To disable resume:

```bash
--no-resume
```

When changing sequence inputs, feature definitions, model assets, or output schemas, using a new prefix or output directory is recommended to avoid mixing incompatible cached outputs.

For Slurm execution, selected recoverable job failures can be retried automatically. Default retry settings:

```bash
--slurm-max-retries 1 \
--slurm-retry-on PREEMPTED,NODE_FAIL
```

Failure reports can also provide resource-aware recommendations for investigating OOM and TIMEOUT events.

## Output contract

### Authoritative data tables

| Output | Purpose |
|---|---|
| `{prefix}.features.tsv` | Final sequence-level feature matrix |
| `{prefix}.features.diff.tsv` | Differential feature matrix for paired analyses |
| `{prefix}.features.schema.tsv` | Ordered feature matrix column schema |
| `{prefix}.features.diff.schema.tsv` | Ordered differential matrix column schema |
| `{prefix}.features_categories.tsv` | Feature column data dictionary |

Differential outputs are generated where applicable.

### Execution and validation metadata

| Output | Purpose |
|---|---|
| `{prefix}.run_plan.json` | Run configuration, assets, resources, and planned chunks |
| `{prefix}.merge_report.tsv` | Feature integration and sequence-ID validation |
| `logs/{prefix}.chunk_status.tsv` | Chunk execution, failure, and retry records |
| `logs/{prefix}.seqfeat.log` | Detailed execution log |
| `logs/{prefix}.audit.tsv` | Structural audit report generated by `seqfeat audit` |

The user-facing progress log location can be configured using `--log-file`.

### Optional exports

The following optional output controls reduce unnecessary storage, I/O, and memory overhead:

| Option | Default |
|---|---|
| `--write-per-feature-tables` | Disabled |
| `--write-side-tables` | Disabled |
| `--write-fimo-side-tables` | Enabled |

Global paired side tables can be enabled with `--write-side-tables`. Per-feature convenience tables can be enabled with `--write-per-feature-tables`.

These optional tables do not replace the authoritative merged feature matrices.

### Internal chunk structure

Independent feature-chunk artifacts are organized under:

```text
.out/chunks/{prefix}/{feature}/chunk_0000/
```

These directories contain chunk feature tables, validation metadata, completion markers, and intermediate artifacts.

Retain these directories when resume, merge-only execution, or chunk-level auditing is required.

## Audit completed runs

Run the structural audit after final integration finishes:

```bash
seqfeat audit \
    --outdir out \
    --prefix paired_demo
```

The audit validates:

- Existence of expected final tables and planned chunks.
- Exact sequence ID identity and order.
- Expected row counts.
- TSV row widths.
- Column names and order against recorded schemas.
- Chunk schema hashes and validation metadata.
- Planned chunk row coverage.
- Differential table integrity for paired analyses.

The audit streams through tables without loading the entire feature matrix into memory. The report is written to:

```text
logs/{prefix}.audit.tsv
```

Exit codes:

| Code | Meaning |
|---|---|
| 0 | Structural audit passed |
| 1 | Structural integrity failure detected |
| 2 | Audit could not be performed |

The audit requires the run plan, normalized primary FASTA, final table schemas, and expected chunk artifacts.

It is a structural integrity check, not an independent recalculation of feature values, a complete numerical correctness assessment, or a comprehensive Slurm diagnostic.

## Example scripts

The directory `seqfeat_all_features_sample_scripts/` provides example workflows for:

- Generating toy paired FASTA inputs.
- Running all feature families locally.
- Submitting single and paired Slurm workloads.
- Configuring feature-specific resources.
- Checking generated outputs.

Consult its README before running the examples.

## Testing

Run the automated test suite from the repository root:

```bash
python -m pytest -q
```

Tests cover feature computation, input handling, asset validation, chunk processing, streaming integration, Slurm lifecycle and recovery, logging, and structural auditing.

## Documentation

- [Input Formats](docs/INPUT_FORMATS.md)
- [Output Contract](docs/OUTPUTS.md)
- [Development Log](docs/DEVLOG.md)
- [Roadmap](ROADMAP.md)
- [Example Workflows](seqfeat_all_features_sample_scripts/README.md)
