#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# SeqFeat paired stress test
# 100,000 REF/ALT pairs
# 250 bp sequences
# ============================================================

BASE="/projectsp/f_ak1833_1/jliu/SeqFeat/seqfeat_all_features_sample_scripts"
SEQFEAT_REPO="/projectsp/f_ak1833_1/jliu/SeqFeat"

REF_FA="${BASE}/stress_inputs/paired_stress_100k_250bp.ref.fa"
ALT_FA="${BASE}/stress_inputs/paired_stress_100k_250bp.alt.fa"

OUTDIR="${BASE}/seqfeat_out_paired_stress_100k_250bp"
PREFIX="paired_stress_100k_250bp"

PROFILE="${BASE}/seqfeat_paired_stress_100k_250bp.resources.yaml"

SLURM_DIR="${OUTDIR}/slurm"
WRAPPER="${BASE}/slurm/paired_stress_100k_250bp.wrapper.slurm"

# ------------------------------------------------------------
# Validate inputs
# ------------------------------------------------------------

for f in \
    "$REF_FA" \
    "$ALT_FA" \
    "$PROFILE" \
    "$WRAPPER" \
    "${SEQFEAT_REPO}/seqfeat/pipeline.py"
do
    if [[ ! -e "$f" ]]; then
        echo "[ERROR] Missing required file: $f" >&2
        exit 1
    fi
done

mkdir -p "$OUTDIR" "$SLURM_DIR"

echo "============================================================"
echo "SeqFeat paired stress test submission"
echo "============================================================"
echo "REF      : $REF_FA"
echo "ALT      : $ALT_FA"
echo "OUTDIR   : $OUTDIR"
echo "PREFIX   : $PREFIX"
echo "PROFILE  : $PROFILE"
echo "REPO     : $SEQFEAT_REPO"
echo "============================================================"

# ------------------------------------------------------------
# Submit lightweight orchestration wrapper
# ------------------------------------------------------------

JOB_ID="$(
    sbatch \
        --parsable \
        --export=ALL,\
SEQFEAT_REPO="${SEQFEAT_REPO}",\
REF_FA="${REF_FA}",\
ALT_FA="${ALT_FA}",\
OUTDIR="${OUTDIR}",\
PREFIX="${PREFIX}",\
PROFILE="${PROFILE}" \
        "$WRAPPER"
)"

echo
echo "[OK] Submitted SeqFeat wrapper job: ${JOB_ID}"
echo
echo "Monitor:"
echo "  squeue -j ${JOB_ID}"
echo
echo
echo "Wrapper stdout:"
echo "  ${SLURM_DIR}/${PREFIX}.wrapper.${JOB_ID}.out"
echo
echo "Wrapper stderr:"
echo "  ${SLURM_DIR}/${PREFIX}.wrapper.${JOB_ID}.err"
