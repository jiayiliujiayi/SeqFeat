#!/usr/bin/env python3
import argparse
import random
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("--output", type=Path, default=Path("stress_inputs/stress_500k_400bp.fa"))
p.add_argument("--n-sequences", type=int, default=500000)
p.add_argument("--length", type=int, default=400)
p.add_argument("--seed", type=int, default=20260825)
args = p.parse_args()

args.output.parent.mkdir(parents=True, exist_ok=True)
rng = random.Random(args.seed)
alphabet = "ACGT"

with args.output.open("w", encoding="ascii", newline="\n") as fh:
    for i in range(args.n_sequences):
        seq = "".join(rng.choices(alphabet, k=args.length))
        fh.write(f">stress_{i:07d}\n{seq}\n")
        if (i + 1) % 50000 == 0:
            print(f"[INFO] wrote {i+1:,}/{args.n_sequences:,}")

print(f"[OK] {args.output}")
print(f"[OK] sequences={args.n_sequences:,} length={args.length} seed={args.seed}")
