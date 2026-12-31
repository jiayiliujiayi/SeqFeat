#!/bin/bash
set -euo pipefail

# Local smoke/small run: all SeqFeat feature families on matched REF/ALT FASTAs.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SEQFEAT_REPO="${SEQFEAT_REPO:-/projectsp/f_ak1833_1/jliu/SeqFeat}"
REF_FA="${REF_FA:-${SCRIPT_DIR}/toy_inputs/toy.ref.fa}"
ALT_FA="${ALT_FA:-${SCRIPT_DIR}/toy_inputs/toy.alt.fa}"
OUTDIR="${OUTDIR:-${SCRIPT_DIR}/seqfeat_out_paired_all_features_local}"
PREFIX="${PREFIX:-toy_paired_all_features}"
ASSET_DIR="${ASSET_DIR:-${SEQFEAT_REPO}/assets}"
JOBS="${JOBS:-4}"

cd "$SEQFEAT_REPO"
source ~/.bashrc
conda activate seqfeat-dev

python -m py_compile seqfeat/cli.py seqfeat/pipeline.py seqfeat/model_types.py
mkdir -p "$OUTDIR"

seqfeat run \
  --mode paired \
  --input1 "$REF_FA" \
  --input2 "$ALT_FA" \
  --features polyrun,gc,kmer,dnashape,fimo,deepbind,deepsea \
  --motif-db CIS_BP,ENCODE \
  --outdir "$OUTDIR" \
  --prefix "$PREFIX" \
  --asset-dir "$ASSET_DIR" \
  --executor local \
  --jobs "$JOBS" \
  --chunk-size 1000 \
  --kmer-k 5 \
  --dnashape-window-size 200 \
  --dnashape-center-policy middle \
  --deepsea-backend sei_local \
  --deepsea-model sei \
  --sei-input-mode pad \
  --sei-short-policy padN \
  --sei-batch-size 128 \
  --no-write-per-feature-tables \
  --no-write-side-tables \
  --no-write-fimo-side-tables \
  --resume

printf '\n[DONE] Final outputs:\n%s\n%s\n' \
  "$OUTDIR/${PREFIX}.features.tsv" \
  "$OUTDIR/${PREFIX}.features.diff.tsv"
