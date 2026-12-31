#!/bin/bash
#SBATCH --job-name=seqfeat_paired_all_features_wrapper
#SBATCH --partition=mem
#SBATCH --cpus-per-task=2
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_paired_all_features/logs/paired_all_features.wrapper.%j.out
#SBATCH --error=/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_paired_all_features/logs/paired_all_features.wrapper.%j.err

set -euo pipefail

cd "/projectsp/f_ak1833_1/jliu/SeqFeat"
source ~/.bashrc
conda activate seqfeat-dev

python -m py_compile seqfeat/cli.py seqfeat/pipeline.py seqfeat/model_types.py

python - <<PY
from pathlib import Path

def ids(p):
    out = []
    with Path(p).open() as f:
        for line in f:
            if line.startswith(">"):
                out.append(line[1:].strip().split()[0])
    return out
ref = ids("/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/toy_inputs/toy.ref.fa")
alt = ids("/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/toy_inputs/toy.alt.fa")
if ref != alt:
    raise SystemExit("[FAIL] REF/ALT FASTA IDs differ or are not in the same order")
print(f"[OK] REF/ALT IDs match: n={len(ref)}")
PY

seqfeat run \
  --mode paired \
  --input1 "/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/toy_inputs/toy.ref.fa" \
  --input2 "/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/toy_inputs/toy.alt.fa" \
  --features polyrun,gc,kmer,dnashape,fimo,deepbind,deepsea \
  --motif-db CIS_BP,ENCODE \
  --outdir "/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_paired_all_features" \
  --prefix "paired_all_features" \
  --asset-dir "/projectsp/f_ak1833_1/jliu/SeqFeat/assets" \
  --executor slurm \
  --resource-profile "/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_all_features.resources.yaml" \
  --slurm-max-jobs 80 \
  --slurm-poll-every 60 \
  --slurm-max-retries 2 \
  --slurm-retry-on PREEMPTED,NODE_FAIL \
  --kmer-k 5 \
  --dnashape-window-size 200 \
  --dnashape-center-policy middle \
  --deepsea-backend sei_local \
  --deepsea-model sei \
  --sei-input-mode pad \
  --sei-short-policy padN \
  --sei-batch-size 128 \
  --submit-merge-job \
  --merge-sbatch-args "--partition=mem --cpus-per-task=4 --mem=512G --time=1-00:00:00" \
  --no-write-per-feature-tables \
  --no-write-side-tables \
  --no-write-fimo-side-tables \
  --resume
