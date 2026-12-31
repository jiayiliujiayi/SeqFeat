#!/bin/bash
set -euo pipefail

OUTDIR="${OUTDIR:?Set OUTDIR}"
PREFIX="${PREFIX:?Set PREFIX}"
MODE="${MODE:-single}"   # single or paired

features="$OUTDIR/${PREFIX}.features.tsv"
diff="$OUTDIR/${PREFIX}.features.diff.tsv"
schema="$OUTDIR/${PREFIX}.features.schema.tsv"
cats="$OUTDIR/${PREFIX}.features_categories.tsv"
report="$OUTDIR/${PREFIX}.merge_report.tsv"
plan="$OUTDIR/${PREFIX}.run_plan.json"
chunk_status="$OUTDIR/logs/${PREFIX}.chunk_status.tsv"

for f in "$features" "$schema" "$cats" "$plan" "$report"; do
  if [[ -s "$f" ]]; then
    ls -lh "$f"
  else
    echo "[WARN] Missing/empty: $f"
  fi
done

if [[ "$MODE" == "paired" ]]; then
  if [[ -s "$diff" ]]; then
    ls -lh "$diff"
  else
    echo "[FAIL] Missing paired diff table: $diff" >&2
    exit 1
  fi
fi

if [[ -s "$features" ]]; then
  echo "[INFO] features rows including header: $(wc -l < "$features")"
  echo "[INFO] features columns: $(head -1 "$features" | awk -F'\t' '{print NF}')"
fi

if [[ "$MODE" == "paired" && -s "$diff" ]]; then
  echo "[INFO] diff rows including header: $(wc -l < "$diff")"
  echo "[INFO] diff columns: $(head -1 "$diff" | awk -F'\t' '{print NF}')"
fi

if [[ -s "$chunk_status" ]]; then
  echo "[INFO] Recent chunk status:"
  tail -20 "$chunk_status"
fi

# Check that bulky top-level FIMO side tables were suppressed when --no-write-fimo-side-tables was used.
if compgen -G "$OUTDIR/${PREFIX}.fimo_*" >/dev/null; then
  echo "[WARN] Found top-level FIMO side tables:"
  ls -lh "$OUTDIR/${PREFIX}.fimo_*"
else
  echo "[OK] No top-level FIMO side tables found."
fi
