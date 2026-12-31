#!/usr/bin/env python3
"""Create small single/paired FASTA inputs for SeqFeat smoke tests."""
from pathlib import Path
import random

out = Path("toy_inputs")
out.mkdir(parents=True, exist_ok=True)
rng = random.Random(1)
DNA = "ACGT"

def seq(n: int) -> str:
    return "".join(rng.choice(DNA) for _ in range(n))

n = 20
length = 220
single = out / "toy.single.fa"
ref = out / "toy.ref.fa"
alt = out / "toy.alt.fa"

with single.open("w") as fs, ref.open("w") as fr, alt.open("w") as fa:
    for i in range(n):
        s = seq(length)
        sid = f"seq_{i:04d}"
        fs.write(f">{sid}\n{s}\n")
        fr.write(f">{sid}\n{s}\n")
        # One centered SNV-like change, keeping ref/alt same length and same IDs/order.
        mid = length // 2
        choices = [b for b in DNA if b != s[mid]]
        alt_s = s[:mid] + choices[i % len(choices)] + s[mid + 1:]
        fa.write(f">{sid}\n{alt_s}\n")

print(f"Wrote: {single}")
print(f"Wrote: {ref}")
print(f"Wrote: {alt}")
