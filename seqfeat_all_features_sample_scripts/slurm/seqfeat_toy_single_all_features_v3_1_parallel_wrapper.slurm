#!/bin/bash
#SBATCH --job-name=seqfeat_toy_single_all_features_v3_1_parallel_wrapper
#SBATCH --partition=mem
#SBATCH --cpus-per-task=2
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_single_all_features_v3_1_parallel_toy/logs/toy_single_all_features_v3_1_parallel.wrapper.%j.out
#SBATCH --error=/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_single_all_features_v3_1_parallel_toy/logs/toy_single_all_features_v3_1_parallel.wrapper.%j.err

set -euo pipefail

cd "/projectsp/f_ak1833_1/jliu/SeqFeat"
source ~/.bashrc
conda activate seqfeat-dev

python -m py_compile seqfeat/cli.py seqfeat/pipeline.py seqfeat/model_types.py

seqfeat run \
  --mode single \
  --input1 "/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/toy_inputs/toy.single.fa" \
  --features polyrun,gc,kmer,dnashape,fimo,deepbind,deepsea \
  --motif-db CIS_BP,ENCODE \
  --outdir "/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_single_all_features_v3_1_parallel_toy" \
  --prefix "toy_single_all_features_v3_1_parallel" \
  --asset-dir "/projectsp/f_ak1833_1/jliu/SeqFeat/assets" \
  --executor slurm \
  --resource-profile "/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_all_features.v3_parallel_toy.resources.yaml" \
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
