# seqfeat/features/kmer.py
from __future__ import annotations

import logging
from dataclasses import dataclass
from itertools import product

import pandas as pd

from .base import FeatureContext

log = logging.getLogger("seqfeat.features.kmer")


def _iter_fasta(path: str):
    """Minimal FASTA iterator yielding (seq_id, seq_str)."""
    name = None
    seq_chunks = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq_chunks)
                name = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if name is not None:
        yield name, "".join(seq_chunks)


def _all_kmers(k: int) -> list[str]:
    return ["".join(p) for p in product("ACGT", repeat=k)]


def _count_kmers(seq: str, k: int, kmers: list[str]) -> dict[str, int]:
    """
    Count all A/C/G/T kmers of length k in seq.
    Windows containing non-ACGT are skipped.
    """
    s = seq.upper()
    counts = {kmer: 0 for kmer in kmers}
    if k <= 0 or len(s) < k:
        return counts

    valid = set("ACGT")
    for i in range(0, len(s) - k + 1):
        w = s[i : i + k]
        if all(ch in valid for ch in w):
            counts[w] += 1
    return counts


@dataclass
class KmerCountsFeature:
    """
    K-mer counts per sequence.

    Output columns returned from compute() (pipeline will namespace to kmer.*):
      - seq_id
      - k  (the k used)
      - n_windows (number of valid A/C/G/T windows considered)
      - k{K}_{KMER}  for each kmer in lex order, e.g. k5_AAAAA, k5_AAAAC, ...

    Default k is read from config.kmer_k (if present), else 5.
    """
    name: str = "kmer"

    def check_deps(self, ctx: FeatureContext) -> None:
        if not ctx.fasta1 and not (ctx.extra or {}).get("input_fasta_deferred", False):
            raise RuntimeError("FASTA input (fasta1) is required for kmer counts.")

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        assert ctx.fasta1 is not None
        k = int(getattr(ctx.config, "kmer_k", 5) or 5)
        if k <= 0:
            raise ValueError(f"kmer_k must be positive; got {k}")
        if k > 8:
            # pragmatic guardrail: 4^9=262k columns gets silly fast
            raise ValueError(f"kmer_k too large ({k}). Use <= 8 unless you really know what you're doing.")

        kmers = _all_kmers(k)
        rows = []

        for sid, seq in _iter_fasta(ctx.fasta1):
            counts = _count_kmers(seq, k, kmers)
            n_windows = sum(counts.values())
            row = {"seq_id": sid, "k": k, "n_windows": n_windows}
            prefix = f"k{k}_"
            for kk in kmers:
                row[prefix + kk] = int(counts[kk])
            rows.append(row)

        df = pd.DataFrame(rows)
        log.info("kmer counts computed for %d sequences (k=%d, %d columns)", len(df), k, len(df.columns))
        return df
