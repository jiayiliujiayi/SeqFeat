#!/bin/bash
#SBATCH --job-name=seqfeat_stress_500k_400bp_wrapper
#SBATCH --partition=p_ak1833_1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=5-00:00:00
#SBATCH --output=/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_stress_500k_400bp/logs/stress_500k_400bp.wrapper.%j.out
#SBATCH --error=/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_stress_500k_400bp/logs/stress_500k_400bp.wrapper.%j.err

set -euo pipefail

cd "/projects/f_ak1833_1/jliu/SeqFeat"
source ~/.bashrc
conda activate seqfeat-dev

python -m py_compile seqfeat/cli.py seqfeat/pipeline.py seqfeat/model_types.py

seqfeat run \
  --mode single \
  --input1 "/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/stress_inputs/stress_500k_400bp.fa" \
  --features polyrun,gc,kmer,dnashape,fimo,deepbind,deepsea \
  --motif-db CIS_BP,ENCODE \
  --outdir "/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_stress_500k_400bp" \
  --prefix "stress_500k_400bp" \
  --asset-dir "/projects/f_ak1833_1/jliu/SeqFeat/assets" \
  --executor slurm \
  --resource-profile "/projects/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_stress_500k_400bp.resources.yaml" \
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
  --merge-sbatch-args "--partition=mem --cpus-per-task=2 --mem=64G --time=2-00:00:00" \
  --no-write-per-feature-tables \
  --no-write-side-tables \
  --no-write-fimo-side-tables \
  --resume
