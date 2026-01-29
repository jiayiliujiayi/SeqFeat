#!/usr/bin/env bash
set -euo pipefail
OUTDIR="${1:-out}"
ASSETDIR="${2:-assets}"

seqfeat --help >/dev/null
seqfeat run --help >/dev/null

if [ -f tests/data/locs.fasta ]; then
  seqfeat run --dryrun --features fimo --input1 tests/data/locs.fasta --outdir "$OUTDIR" --prefix smoke_fa
  test -f "$OUTDIR/smoke_fa.run_plan.json"
fi

if [ -f tests/data/vars.tsv ]; then
  seqfeat run --dryrun --features fimo --input1 tests/data/vars.tsv --genome hg19 --asset-dir "$ASSETDIR" --flank 150 --outdir "$OUTDIR" --prefix smoke_vcf
  test -f "$OUTDIR/smoke_vcf.run_plan.json"
fi

echo "OK"
