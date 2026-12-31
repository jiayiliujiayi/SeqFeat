# SeqFeat all-feature sample scripts for Amarel

This directory contains portable smoke-test and production-style templates for running SeqFeat on Rutgers Amarel with the full feature set in both local and Slurm execution modes.

The scripts are intended to work for any Amarel user who has:

1. a working SeqFeat checkout,
2. a conda environment with SeqFeat runtime dependencies,
3. SeqFeat assets available under the repository `assets/` directory or another path supplied with `ASSET_DIR`, and
4. access to the Slurm partitions used in the resource profile.

No user-specific path is required. By default, the scripts infer the SeqFeat repository as the parent directory of this sample-script folder. You may override that with `SEQFEAT_REPO=/path/to/SeqFeat`.

## Feature set

All examples use:

```text
polyrun,gc,kmer,dnashape,fimo,deepbind,deepsea
```

Default full-schema settings:

```text
--motif-db CIS_BP,ENCODE
--dnashape-window-size 200
--dnashape-center-policy middle
--deepsea-backend sei_local
--deepsea-model sei
--sei-input-mode pad
--sei-short-policy padN
--no-write-fimo-side-tables
```

`--no-write-fimo-side-tables` suppresses bulky top-level FIMO side-table deliverables while retaining FIMO-derived columns in the final `features.tsv` and paired-mode `features.diff.tsv` outputs. Internal FIMO intermediates under `.out/fimo_internal_side_tables/` and `.out/fimo_raw_by_db/` are expected and are used for merge/resume behavior.

## Files

```text
00.make_toy_fastas.py
01.run_single_all_features_local.sh
02.run_paired_all_features_local.sh
03.submit_single_all_features_slurm.sh
04.submit_paired_all_features_slurm.sh
05.check_seqfeat_outputs.sh
seqfeat_all_features.resources.yaml
README.md
```

## User-customizable environment variables

The scripts are designed to be controlled through environment variables rather than editing hard-coded paths.

Common variables:

```bash
SEQFEAT_REPO=/path/to/SeqFeat                 # default: parent directory of this sample folder
SEQFEAT_CONDA_ENV=seqfeat-dev                 # default: seqfeat-dev
ASSET_DIR=/path/to/SeqFeat/assets             # default: $SEQFEAT_REPO/assets
PROFILE=/path/to/seqfeat_all_features.resources.yaml
```

Input/output variables:

```bash
INPUT_FA=/path/to/input.fa                    # single mode
REF_FA=/path/to/ref.fa                        # paired mode input1
ALT_FA=/path/to/alt.fa                        # paired mode input2
OUTDIR=/path/to/output_directory
PREFIX=my_seqfeat_prefix
```

Slurm variables:

```bash
WRAPPER_PARTITION=mem
WRAPPER_MEM=128G
WRAPPER_TIME=2-00:00:00
MERGE_SBATCH_ARGS="--partition=mem --cpus-per-task=4 --mem=512G --time=1-00:00:00"
```

For production jobs, confirm that `main`, `mem`, and any project-specific partitions in `seqfeat_all_features.resources.yaml` are valid for your Amarel account. If not, edit the YAML `sbatch_args` fields and `MERGE_SBATCH_ARGS` accordingly.

## 1. Generate toy FASTA inputs

Run this from the sample-script directory:

```bash
python 00.make_toy_fastas.py
```

Expected inputs:

```text
toy_inputs/toy.single.fa
toy_inputs/toy.ref.fa
toy_inputs/toy.alt.fa
```

The scripts resolve toy input paths relative to the sample-script directory, not relative to the SeqFeat repository. This avoids failures when scripts `cd` into `$SEQFEAT_REPO` before invoking SeqFeat.

## 2. Local all-feature smoke tests

Single mode:

```bash
bash 01.run_single_all_features_local.sh
```

Paired mode:

```bash
bash 02.run_paired_all_features_local.sh
```

If your SeqFeat repository is not the parent directory of this sample folder, provide it explicitly:

```bash
SEQFEAT_REPO=/path/to/SeqFeat \
SEQFEAT_CONDA_ENV=seqfeat-dev \
bash 01.run_single_all_features_local.sh

SEQFEAT_REPO=/path/to/SeqFeat \
SEQFEAT_CONDA_ENV=seqfeat-dev \
bash 02.run_paired_all_features_local.sh
```

Validated local output directories:

```text
seqfeat_out_single_all_features_local/
seqfeat_out_paired_all_features_local/
```

Expected local output dimensions:

```text
seqfeat_out_single_all_features_local/toy_single_all_features.features.tsv
  rows including header: 21
  columns: 48368

seqfeat_out_paired_all_features_local/toy_paired_all_features.features.tsv
  rows including header: 21
  columns: 96735

seqfeat_out_paired_all_features_local/toy_paired_all_features.features.diff.tsv
  rows including header: 21
  columns: 48368
```

## 3. Slurm all-feature smoke tests

Single-mode Slurm wrapper:

```bash
bash 03.submit_single_all_features_slurm.sh
```

Paired-mode Slurm wrapper:

```bash
bash 04.submit_paired_all_features_slurm.sh
```

With explicit repository/environment settings:

```bash
SEQFEAT_REPO=/path/to/SeqFeat \
SEQFEAT_CONDA_ENV=seqfeat-dev \
bash 03.submit_single_all_features_slurm.sh

SEQFEAT_REPO=/path/to/SeqFeat \
SEQFEAT_CONDA_ENV=seqfeat-dev \
bash 04.submit_paired_all_features_slurm.sh
```

Monitor jobs:

```bash
squeue -u "$USER" -o "%.18i %.45j %.12P %.10T %.10M %.10l %.6D %.25R" \
  | grep -E 'single_all_features|paired_all_features|seqfeat'
```

Check accounting after completion:

```bash
sacct -S today \
  --format=JobID,JobName%45,State,ExitCode,Elapsed,ReqMem,MaxRSS,AllocCPUS,NodeList%20 \
  | grep -E 'single_all_features|paired_all_features|seqfeat'
```

Validated Slurm output directories:

```text
seqfeat_out_single_all_features/
seqfeat_out_paired_all_features/
```

Default Slurm prefixes:

```text
single Slurm prefix: single_all_features
paired Slurm prefix: paired_all_features
```

Expected Slurm output dimensions:

```text
seqfeat_out_single_all_features/single_all_features.features.tsv
  rows including header: 21
  columns: 48368

seqfeat_out_paired_all_features/paired_all_features.features.tsv
  rows including header: 21
  columns: 96735

seqfeat_out_paired_all_features/paired_all_features.features.diff.tsv
  rows including header: 21
  columns: 48368
```

## 4. Output checks

Check the default local and Slurm outputs:

```bash
bash 05.check_seqfeat_outputs.sh
```

Check a specific single-mode output:

```bash
OUTDIR=seqfeat_out_single_all_features \
PREFIX=single_all_features \
MODE=single \
bash 05.check_seqfeat_outputs.sh
```

Check a specific paired-mode output:

```bash
OUTDIR=seqfeat_out_paired_all_features \
PREFIX=paired_all_features \
MODE=paired \
bash 05.check_seqfeat_outputs.sh
```

Manual dimension check:

```bash
for f in \
  seqfeat_out_single_all_features/single_all_features.features.tsv \
  seqfeat_out_paired_all_features/paired_all_features.features.tsv \
  seqfeat_out_paired_all_features/paired_all_features.features.diff.tsv
do
  echo
  echo "$f"
  awk -F'\t' 'NR==1{print "columns=" NF} END{print "rows including header=" NR}' "$f"
  ls -lh "$f"
done
```

Expected dimensions:

```text
single features.tsv:        48368 columns
paired features.tsv:        96735 columns
paired features.diff.tsv:   48368 columns
```

## 5. Production-style Slurm templates

Single-mode production-style run:

```bash
SEQFEAT_REPO=/path/to/SeqFeat \
SEQFEAT_CONDA_ENV=seqfeat-dev \
INPUT_FA=/path/to/input.fa \
OUTDIR=/path/to/seqfeat_out/single_all_features \
PREFIX=my_single_all_features \
PROFILE=$PWD/seqfeat_all_features.resources.yaml \
MERGE_SBATCH_ARGS="--partition=mem --cpus-per-task=4 --mem=512G --time=1-00:00:00" \
bash 03.submit_single_all_features_slurm.sh
```

Paired-mode production-style run:

```bash
SEQFEAT_REPO=/path/to/SeqFeat \
SEQFEAT_CONDA_ENV=seqfeat-dev \
REF_FA=/path/to/ref.fa \
ALT_FA=/path/to/alt.fa \
OUTDIR=/path/to/seqfeat_out/paired_all_features \
PREFIX=my_paired_all_features \
PROFILE=$PWD/seqfeat_all_features.resources.yaml \
MERGE_SBATCH_ARGS="--partition=mem --cpus-per-task=4 --mem=512G --time=1-00:00:00" \
bash 04.submit_paired_all_features_slurm.sh
```

For EMVAR/MPRALN/MPRAVarDB-compatible full schema, keep:

```text
--motif-db CIS_BP,ENCODE
```

Using only `CIS_BP` will produce fewer FIMO columns and therefore a smaller schema.

## 6. Notes for Amarel users

### Repository location

If this sample folder is inside the SeqFeat repository, no `SEQFEAT_REPO` override is needed. Otherwise, set:

```bash
SEQFEAT_REPO=/path/to/SeqFeat
```

### Conda environment

The scripts source `~/.bashrc` and activate:

```bash
conda activate "$SEQFEAT_CONDA_ENV"
```

Default:

```bash
SEQFEAT_CONDA_ENV=seqfeat-dev
```

If your environment has another name, run for example:

```bash
SEQFEAT_CONDA_ENV=my-seqfeat-env bash 01.run_single_all_features_local.sh
```

### Slurm partitions

The bundled resource profile uses Amarel-style partitions:

```text
main
mem
```

Before production use, confirm availability:

```bash
sinfo -s
```

If your lab uses a project partition, edit:

```text
seqfeat_all_features.resources.yaml
MERGE_SBATCH_ARGS
WRAPPER_PARTITION
```

### Memory and walltime

The toy smoke tests are small. Production runs may require larger FIMO walltime, merge memory, or feature-specific chunk tuning. Long sequences can make FIMO slow because runtime scales with approximately:

```text
number of sequences × sequence length × number of motifs
```

For long MPRAVarDB-style sequences, consider increasing FIMO walltime from `08:00:00` to `12:00:00` or more.

### Top-level versus internal FIMO files

With `--no-write-fimo-side-tables`, top-level user-facing FIMO side tables are suppressed. Internal files may still appear under `.out/`, including:

```text
.out/fimo_internal_side_tables/
.out/fimo_raw_by_db/
```

This is expected.

## 7. Smoke-test pass criteria

The all-feature sample is considered passed when these files exist and have the expected dimensions:

```text
local single features.tsv:      48368 columns
local paired features.tsv:      96735 columns
local paired features.diff.tsv: 48368 columns
Slurm single features.tsv:      48368 columns
Slurm paired features.tsv:      96735 columns
Slurm paired features.diff.tsv: 48368 columns
```

The test also passes if no top-level FIMO side tables are written while final FIMO-derived columns are retained in the merged feature tables.
