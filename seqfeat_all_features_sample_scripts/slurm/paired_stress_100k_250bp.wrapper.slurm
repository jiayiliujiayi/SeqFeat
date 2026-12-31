#!/usr/bin/env bash
#SBATCH --job-name=seqfeat_paired_stress_100k_250bp_wrapper
#SBATCH --partition=p_ak1833_1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --output=/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_paired_stress_100k_250bp/slurm/paired_stress_100k_250bp.wrapper.%j.out
#SBATCH --error=/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts/seqfeat_out_paired_stress_100k_250bp/slurm/paired_stress_100k_250bp.wrapper.%j.err

set -euo pipefail

echo "============================================================"
echo "SeqFeat paired stress wrapper"
echo "============================================================"
echo "Host       : $(hostname)"
echo "Job ID     : ${SLURM_JOB_ID:-NA}"
echo "Start      : $(date)"
echo "SEQFEAT_REPO: ${SEQFEAT_REPO}"
echo "REF_FA     : ${REF_FA}"
echo "ALT_FA     : ${ALT_FA}"
echo "OUTDIR     : ${OUTDIR}"
echo "PREFIX     : ${PREFIX}"
echo "PROFILE    : ${PROFILE}"
echo "============================================================"

# ------------------------------------------------------------
# Environment
# ------------------------------------------------------------

source ~/.bashrc
conda activate seqfeat-dev

export PYTHONPATH="${SEQFEAT_REPO}:${PYTHONPATH:-}"

cd "$SEQFEAT_REPO"

echo
echo "Python:"
which python
python --version

echo
echo "SeqFeat:"
which seqfeat
seqfeat --help >/dev/null

echo
echo "Input records:"
printf "REF: "
grep -c '^>' "$REF_FA"
printf "ALT: "
grep -c '^>' "$ALT_FA"

echo
echo "Disk state before run:"
du -sh "$OUTDIR" 2>/dev/null || true
quota -s 2>/dev/null || true

echo
echo "============================================================"
echo "Launching SeqFeat"
echo "============================================================"

seqfeat run \
    --input1 "$REF_FA" \
    --input2 "$ALT_FA" \
    --mode paired \
    --features polyrun,gc,kmer,dnashape,fimo,deepbind,deepsea \
    --motif-db CIS_BP,ENCODE \
    --outdir "$OUTDIR" \
    --prefix "$PREFIX" \
    --executor slurm \
    --resource-profile "$PROFILE" \
    --slurm-max-jobs 80 \
    --slurm-max-retries 2 \
    --slurm-retry-on PREEMPTED,NODE_FAIL \
    --dnashape-window-size 200 \
    --deepsea-backend sei_local \
    --deepsea-model sei \
    --sei-short-policy padN \
    --sei-input-mode pad \
    --submit-merge-job \
    --merge-sbatch-args "--partition=p_ak1833_1 --cpus-per-task=4 --mem=256G --time=12:00:00" \
    --resume

rc=$?

echo
echo "============================================================"
echo "SeqFeat wrapper finished"
echo "============================================================"
echo "Return code : ${rc}"
echo "End         : $(date)"
echo "============================================================"

exit "$rc"
