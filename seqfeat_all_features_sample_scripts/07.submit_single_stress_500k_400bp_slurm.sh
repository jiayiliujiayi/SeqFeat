#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SEQFEAT_REPO="${SEQFEAT_REPO:-$(cd "${SCRIPT_DIR}/.." && pwd)}"
INPUT_FA="${INPUT_FA:-${SCRIPT_DIR}/stress_inputs/stress_500k_400bp.fa}"
OUTDIR="${OUTDIR:-${SCRIPT_DIR}/seqfeat_out_stress_500k_400bp}"
PREFIX="${PREFIX:-stress_500k_400bp}"
PROFILE="${PROFILE:-${SCRIPT_DIR}/seqfeat_stress_500k_400bp.resources.yaml}"

WRAPPER_PARTITION="${WRAPPER_PARTITION:-p_ak1833_1}"
WRAPPER_MEM="${WRAPPER_MEM:-32G}"
WRAPPER_TIME="${WRAPPER_TIME:-5-00:00:00}"
MERGE_SBATCH_ARGS="${MERGE_SBATCH_ARGS:---partition=mem --cpus-per-task=2 --mem=64G --time=2-00:00:00}"

for p in "$INPUT_FA" "$PROFILE" "${SCRIPT_DIR}/03.submit_single_all_features_slurm.sh"; do
  [[ -e "$p" ]] || { echo "[ERROR] Missing $p" >&2; exit 1; }
done

echo "[INFO] FASTA:"
ls -lh "$INPUT_FA"
echo "[INFO] sequences=$(grep -c '^>' "$INPUT_FA")"
echo "[INFO] filesystem:"
df -h "$SCRIPT_DIR"

SEQFEAT_REPO="$SEQFEAT_REPO" INPUT_FA="$INPUT_FA" OUTDIR="$OUTDIR" PREFIX="$PREFIX" PROFILE="$PROFILE" WRAPPER_PARTITION="$WRAPPER_PARTITION" WRAPPER_MEM="$WRAPPER_MEM" WRAPPER_TIME="$WRAPPER_TIME" MERGE_SBATCH_ARGS="$MERGE_SBATCH_ARGS" bash "${SCRIPT_DIR}/03.submit_single_all_features_slurm.sh"
