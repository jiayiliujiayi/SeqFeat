#!/bin/bash
set -euo pipefail

# Submit one Slurm wrapper for a production single-mode all-feature run.
# Edit INPUT_FA, OUTDIR, PREFIX, and optionally MERGE_SBATCH_ARGS.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SEQFEAT_REPO="${SEQFEAT_REPO:-/projectsp/f_ak1833_1/jliu/SeqFeat}"
WORKDIR="${WORKDIR:-$SCRIPT_DIR}"
INPUT_FA="${INPUT_FA:-$WORKDIR/toy_inputs/toy.single.fa}"
OUTDIR="${OUTDIR:-$WORKDIR/seqfeat_out_single_all_features}"
PREFIX="${PREFIX:-single_all_features}"
PROFILE="${PROFILE:-$WORKDIR/seqfeat_all_features.resources.yaml}"
ASSET_DIR="${ASSET_DIR:-${SEQFEAT_REPO}/assets}"
WRAPPER_MEM="${WRAPPER_MEM:-128G}"
WRAPPER_TIME="${WRAPPER_TIME:-2-00:00:00}"
WRAPPER_PARTITION="${WRAPPER_PARTITION:-mem}"
MERGE_SBATCH_ARGS="${MERGE_SBATCH_ARGS:---partition=mem --cpus-per-task=4 --mem=512G --time=1-00:00:00}"

mkdir -p "$OUTDIR/logs" "$WORKDIR/slurm"
SLURM="$WORKDIR/slurm/seqfeat_${PREFIX}_wrapper.slurm"

cat > "$SLURM" <<EOF
#!/bin/bash
#SBATCH --job-name=seqfeat_${PREFIX}_wrapper
#SBATCH --partition=${WRAPPER_PARTITION}
#SBATCH --cpus-per-task=2
#SBATCH --mem=${WRAPPER_MEM}
#SBATCH --time=${WRAPPER_TIME}
#SBATCH --output=${OUTDIR}/logs/${PREFIX}.wrapper.%j.out
#SBATCH --error=${OUTDIR}/logs/${PREFIX}.wrapper.%j.err

set -euo pipefail

cd "${SEQFEAT_REPO}"
source ~/.bashrc
conda activate seqfeat-dev

python -m py_compile seqfeat/cli.py seqfeat/pipeline.py seqfeat/model_types.py

seqfeat run \\
  --mode single \\
  --input1 "${INPUT_FA}" \\
  --features polyrun,gc,kmer,dnashape,fimo,deepbind,deepsea \\
  --motif-db CIS_BP,ENCODE \\
  --outdir "${OUTDIR}" \\
  --prefix "${PREFIX}" \\
  --asset-dir "${ASSET_DIR}" \\
  --executor slurm \\
  --resource-profile "${PROFILE}" \\
  --slurm-max-jobs 80 \\
  --slurm-poll-every 60 \\
  --slurm-max-retries 2 \\
  --slurm-retry-on PREEMPTED,NODE_FAIL \\
  --kmer-k 5 \\
  --dnashape-window-size 200 \\
  --dnashape-center-policy middle \\
  --deepsea-backend sei_local \\
  --deepsea-model sei \\
  --sei-input-mode pad \\
  --sei-short-policy padN \\
  --sei-batch-size 128 \\
  --submit-merge-job \\
  --merge-sbatch-args "${MERGE_SBATCH_ARGS}" \\
  --no-write-per-feature-tables \\
  --no-write-side-tables \\
  --no-write-fimo-side-tables \\
  --resume
EOF

chmod +x "$SLURM"
echo "[INFO] Submitting: $SLURM"
sbatch "$SLURM"
