#!/bin/bash
set -euo pipefail

# Submit one Slurm wrapper for a production paired-mode all-feature run.
# Edit REF_FA, ALT_FA, OUTDIR, PREFIX, and optionally MERGE_SBATCH_ARGS.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SEQFEAT_REPO="${SEQFEAT_REPO:-/projectsp/f_ak1833_1/jliu/SeqFeat}"
WORKDIR="${WORKDIR:-$SCRIPT_DIR}"
REF_FA="${REF_FA:-$WORKDIR/toy_inputs/toy.ref.fa}"
ALT_FA="${ALT_FA:-$WORKDIR/toy_inputs/toy.alt.fa}"
OUTDIR="${OUTDIR:-$WORKDIR/seqfeat_out_paired_all_features}"
PREFIX="${PREFIX:-paired_all_features}"
PROFILE="${PROFILE:-$WORKDIR/seqfeat_all_features.resources.yaml}"
ASSET_DIR="${ASSET_DIR:-${SEQFEAT_REPO}/assets}"
WRAPPER_MEM="${WRAPPER_MEM:-128G}"
WRAPPER_TIME="${WRAPPER_TIME:-2-00:00:00}"
WRAPPER_PARTITION="${WRAPPER_PARTITION:-mem}"
MERGE_SBATCH_ARGS="${MERGE_SBATCH_ARGS:---partition=mem --cpus-per-task=2 --mem=64G --time=1-00:00:00}"

mkdir -p "$OUTDIR/logs" "$WORKDIR/slurm"
SLURM="$WORKDIR/slurm/seqfeat_${PREFIX}_wrapper.slurm"

cat > "$SLURM" <<EOF
#!/bin/bash
#SBATCH --job-name=seqfeat_${PREFIX}_wrapper
#SBATCH --partition=p_ak1833_1
#SBATCH --cpus-per-task=2
#SBATCH --mem=${WRAPPER_MEM}
#SBATCH --time=7-00:00:00
#SBATCH --output=${OUTDIR}/logs/${PREFIX}.wrapper.%j.out
#SBATCH --error=${OUTDIR}/logs/${PREFIX}.wrapper.%j.err

set -euo pipefail

cd "${SEQFEAT_REPO}"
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
ref = ids("${REF_FA}")
alt = ids("${ALT_FA}")
if ref != alt:
    raise SystemExit("[FAIL] REF/ALT FASTA IDs differ or are not in the same order")
print(f"[OK] REF/ALT IDs match: n={len(ref)}")
PY

seqfeat run \\
  --mode paired \\
  --input1 "${REF_FA}" \\
  --input2 "${ALT_FA}" \\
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
