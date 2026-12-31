#!/usr/bin/env bash
set -euo pipefail

OUTDIR="${OUTDIR:-seqfeat_out_stress_500k_400bp}"
PREFIX="${PREFIX:-stress_500k_400bp}"
EXPECTED_SEQS="${EXPECTED_SEQS:-500000}"

FEATURES="${OUTDIR}/${PREFIX}.features.tsv"
STATUS="${OUTDIR}/logs/${PREFIX}.chunk_status.tsv"
MERGE_REPORT="${OUTDIR}/${PREFIX}.merge_report.tsv"

for f in "$FEATURES" "$STATUS" "$MERGE_REPORT"; do
  [[ -e "$f" ]] || { echo "[ERROR] Missing $f" >&2; exit 1; }
  ls -lh "$f"
done

rows=$(wc -l < "$FEATURES")
expected=$((EXPECTED_SEQS + 1))
cols=$(awk -F'\t' 'NR==1{print NF; exit}' "$FEATURES")

echo "[INFO] rows including header: $rows"
echo "[INFO] expected rows including header: $expected"
echo "[INFO] columns: $cols"

[[ "$rows" -eq "$expected" ]] || { echo "[ERROR] Row-count mismatch" >&2; exit 1; }

echo "[INFO] recent status:"
tail -n 50 "$STATUS"

echo "[INFO] final size:"
du -h "$FEATURES"

echo "[OK] Stress-test final row-count validation passed."
