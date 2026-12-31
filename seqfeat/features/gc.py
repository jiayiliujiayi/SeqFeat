# seqfeat/features/gc.py
from __future__ import annotations

import logging
from dataclasses import dataclass

import pandas as pd

from .base import FeatureContext

log = logging.getLogger("seqfeat.features.gc")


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


def _gc_content(seq: str) -> tuple[int, int, float]:
    """
    Returns (length_acgt, gc_count, gc_fraction).
    - length_acgt counts only A/C/G/T (ignores N/other)
    - gc_fraction is in [0, 1]
    """
    s = seq.upper()
    length = 0
    gc = 0
    for ch in s:
        if ch in ("A", "C", "G", "T"):
            length += 1
            if ch in ("G", "C"):
                gc += 1
    frac = (gc / length) if length > 0 else 0.0
    return length, gc, frac


@dataclass
class GCContentFeature:
    """
    GC content per sequence.

    Output columns (pipeline will namespace as gc.*):
      - seq_id
      - length  (ACGT-only length)
      - gc_count
      - gc_content  (fraction in [0, 1])
    """
    name: str = "gc"

    def check_deps(self, ctx: FeatureContext) -> None:
        if not ctx.fasta1 and not (ctx.extra or {}).get("input_fasta_deferred", False):
            raise RuntimeError("FASTA input (fasta1) is required for GCContentFeature but was not provided/found.")

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        assert ctx.fasta1 is not None
        rows = []
        for sid, seq in _iter_fasta(ctx.fasta1):
            length, gc, frac = _gc_content(seq)
            rows.append(
                {
                    "seq_id": sid,
                    "length": length,
                    "gc_count": gc,
                    "gc_content": frac,
                }
            )
        df = pd.DataFrame(rows)
        log.info("GC computed for %d sequences", len(df))
        return df
