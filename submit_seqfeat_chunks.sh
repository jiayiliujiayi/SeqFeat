#!/usr/bin/env bash
set -euo pipefail

# Generic helper: submit chunked SeqFeat run as a Slurm array.
# Edit resource flags as needed.
#
# Usage:
#   ./submit_seqfeat_chunks.sh <NCHUNKS> "<SEQFEAT_CMD_BASE>"
#
# Example:
#   ./submit_seqfeat_chunks.sh 12 "seqfeat run --input1 locs.fasta --outdir out --prefix demo --chunk-size 1000 --features fimo --motif-db motifs.meme"

NCHUNKS="${1:?missing NCHUNKS}"
CMD_BASE="${2:?missing CMD_BASE}"

sbatch \
  --job-name=seqfeat_chunks \
  --cpus-per-task=1 \
  --mem=8G \
  --time=02:00:00 \
  --array=0-$((NCHUNKS-1)) \
  --output=out/.out/log/seqfeat.chunk_%a.out \
  --error=out/.out/log/seqfeat.chunk_%a.err \
  --wrap "${CMD_BASE} --chunk-id ${SLURM_ARRAY_TASK_ID}"
