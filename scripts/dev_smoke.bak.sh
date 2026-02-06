#!/usr/bin/env bash
set -euo pipefail

OUTDIR="${1:-out}"
ASSETDIR="${2:-assets}"
MOTIFDB="${3:-CIS_BP}"   # or ENCODE, or /path/to/motifs.meme
CHUNKSIZE="${4:-1000}"
TEST_FASTA="${5:-tests/data/locs.fasta}"
TEST_VCF_TSV="${6:-tests/data/vars.tsv}"

seqfeat --help >/dev/null
seqfeat run --help >/dev/null

mkdir -p "$OUTDIR"

# ----------------------------
# FASTA: dryrun + chunked run
# ----------------------------
if [ -f "$TEST_FASTA" ]; then
  echo "[FASTA] dryrun"
  seqfeat run --dryrun \
    --features fimo \
    --motif-db "$MOTIFDB" \
    --input1 "$TEST_FASTA" \
    --outdir "$OUTDIR" --prefix smoke_fa

  test -f "$OUTDIR/smoke_fa.run_plan.json"

  echo "[FASTA] chunked serial run"
  seqfeat run \
    --features fimo \
    --motif-db "$MOTIFDB" \
    --input1 "$TEST_FASTA" \
    --outdir "$OUTDIR" --prefix smoke_fa_chunked \
    --chunk-size "$CHUNKSIZE" \
    --executor serial --resume

  test -f "$OUTDIR/smoke_fa_chunked.run_plan.json"
  test -f "$OUTDIR/smoke_fa_chunked.features.tsv"
  # At least one chunk dir should exist
  test -d "$OUTDIR/.out/chunks/smoke_fa_chunked/chunk_0000"
fi

# ----------------------------
# VCF TSV: dryrun + chunked run
# ----------------------------
if [ -f "$TEST_VCF_TSV" ]; then
  echo "[VCF TSV] dryrun"
  seqfeat run --dryrun \
    --features fimo \
    --motif-db "$MOTIFDB" \
    --input1 "$TEST_VCF_TSV" \
    --genome hg19 --asset-dir "$ASSETDIR" --flank 150 \
    --outdir "$OUTDIR" --prefix smoke_vcf

  test -f "$OUTDIR/smoke_vcf.run_plan.json"

  echo "[VCF TSV] chunked serial run"
  seqfeat run \
    --features fimo \
    --motif-db "$MOTIFDB" \
    --input1 "$TEST_VCF_TSV" \
    --genome hg19 --asset-dir "$ASSETDIR" --flank 150 \
    --outdir "$OUTDIR" --prefix smoke_vcf_chunked \
    --chunk-size "$CHUNKSIZE" \
    --executor serial --resume

  test -f "$OUTDIR/smoke_vcf_chunked.run_plan.json"
  test -f "$OUTDIR/smoke_vcf_chunked.features.tsv"
  test -d "$OUTDIR/.out/chunks/smoke_vcf_chunked/chunk_0000"
fi

# ----------------------------
# Optional: local parallel run (portable, no Slurm)
# Only runs if user explicitly requests by setting EXEC_LOCAL=1
# ----------------------------
if [ "${EXEC_LOCAL:-0}" = "1" ] && [ -f tests/data/locs.fasta ]; then
  echo "[FASTA] chunked local parallel run (EXEC_LOCAL=1)"
  seqfeat run \
    --features fimo \
    --motif-db "$MOTIFDB" \
    --input1 "$TEST_FASTA" \
    --outdir "$OUTDIR" --prefix smoke_fa_local \
    --chunk-size "$CHUNKSIZE" \
    --executor local --jobs 2 --resume

  test -f "$OUTDIR/smoke_fa_local.features.tsv"
fi

echo "OK"
