from __future__ import annotations

import logging
from dataclasses import dataclass

import pandas as pd

from .base import FeatureContext

log = logging.getLogger("seqfeat.features.polyrun")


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


def _max_run(seq: str, base: str) -> int:
    """Maximum consecutive run length of base in seq (case-insensitive)."""
    b = base.upper()
    m = 0
    cur = 0
    for ch in seq.upper():
        if ch == b:
            cur += 1
            if cur > m:
                m = cur
        else:
            cur = 0
    return m


@dataclass
class PolyRunFeature:
    """
    Max homopolymer run lengths per sequence: polyA/polyT/polyC/polyG.

    Outputs columns:
      - seq_id
      - max_polyA_len
      - max_polyT_len
      - max_polyC_len
      - max_polyG_len
    """
    name: str = "polyrun"

    def check_deps(self, ctx: FeatureContext) -> None:
        if not ctx.fasta1 and not (ctx.extra or {}).get("input_fasta_deferred", False):
            raise RuntimeError("FASTA input (fasta1) is required for PolyRunFeature but was not provided/found.")

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        assert ctx.fasta1 is not None
        rows = []
        for sid, seq in _iter_fasta(ctx.fasta1):
            rows.append(
                {
                    "seq_id": sid,
                    "max_polyA_len": _max_run(seq, "A"),
                    "max_polyT_len": _max_run(seq, "T"),
                    "max_polyC_len": _max_run(seq, "C"),
                    "max_polyG_len": _max_run(seq, "G"),
                }
            )
        df = pd.DataFrame(rows)
        log.info("PolyRun computed for %d sequences", len(df))
        return df
