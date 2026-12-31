#!/bin/bash
set -euo pipefail

# Local smoke/small run: all SeqFeat feature families on one FASTA.
# Heavy features require their runtime dependencies/assets:
#   FIMO/MEME, R + DNAshapeR/Biostrings, DeepBind, and local Sei/PyTorch.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SEQFEAT_REPO="${SEQFEAT_REPO:-/projectsp/f_ak1833_1/jliu/SeqFeat}"
INPUT_FA="${INPUT_FA:-${SCRIPT_DIR}/toy_inputs/toy.single.fa}"
OUTDIR="${OUTDIR:-${SCRIPT_DIR}/seqfeat_out_single_all_features_local}"
PREFIX="${PREFIX:-toy_single_all_features}"
ASSET_DIR="${ASSET_DIR:-${SEQFEAT_REPO}/assets}"
JOBS="${JOBS:-4}"

cd "$SEQFEAT_REPO"
source ~/.bashrc
conda activate seqfeat-dev

python -m py_compile seqfeat/cli.py seqfeat/pipeline.py seqfeat/model_types.py
mkdir -p "$OUTDIR"

seqfeat run \
  --mode single \
  --input1 "$INPUT_FA" \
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

printf '\n[DONE] Final output:\n%s\n' "$OUTDIR/${PREFIX}.features.tsv"
