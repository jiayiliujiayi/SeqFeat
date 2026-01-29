from __future__ import annotations

from pathlib import Path
from typing import Literal, Optional

import pandas as pd


InputType = Literal["fasta", "bed", "vcf"]


def detect_input_type(path: Path) -> InputType:
    p = Path(path)
    suf = "".join(p.suffixes).lower()  # handles .fa.gz later if you want
    name = p.name.lower()

    if name.endswith((".fa", ".fasta", ".fna")) or suf.endswith((".fa", ".fasta", ".fna")):
        return "fasta"
    if name.endswith(".bed") or suf.endswith(".bed"):
        return "bed"
    if name.endswith(".vcf") or suf.endswith(".vcf"):
        return "vcf"

    # Your current “VCF” is often a 5-col TSV. Allow .tsv/.txt as vcf-like only if user intends it.
    if name.endswith((".tsv", ".txt")) or suf.endswith((".tsv", ".txt")):
        # Heuristic: treat as vcf-like if first row has 5 columns
        first = Path(path).read_text().splitlines()[0].split("\t")
        if len(first) == 5:
            return "vcf"

    raise ValueError(f"Cannot infer input type from filename: {path}")


def read_fasta(path: Path) -> pd.DataFrame:
    """
    Robust FASTA parser (supports wrapped/multiline sequences).
    Returns columns: orig_id, sequence
    """
    path = Path(path)
    orig_ids = []
    seqs = []

    curr_id: Optional[str] = None
    curr_seq_parts = []

    with path.open("r") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                # flush previous
                if curr_id is not None:
                    orig_ids.append(curr_id)
                    seqs.append("".join(curr_seq_parts).upper())
                header = line[1:].strip()
                # Keep header as-is (no whitespace splitting) to preserve weird names
                curr_id = header
                curr_seq_parts = []
            else:
                curr_seq_parts.append(line.strip())

    if curr_id is not None:
        orig_ids.append(curr_id)
        seqs.append("".join(curr_seq_parts).upper())

    return pd.DataFrame({"orig_id": orig_ids, "sequence": seqs})


def read_bed(path: Path) -> pd.DataFrame:
    """
    Supports:
      - 3-column BED: chr, start, end
      - 4+ columns: chr, start, end, name, ...
    Returns at least: chr, start, end, orig_id
    """
    path = Path(path)
    df = pd.read_csv(path, sep="\t", header=None, comment="#", dtype={0: str})
    if df.shape[1] < 3:
        raise ValueError(f"BED must have >=3 columns: {path}")

    df = df.rename(columns={0: "chr", 1: "start", 2: "end"})
    df["start"] = pd.to_numeric(df["start"], errors="raise")
    df["end"] = pd.to_numeric(df["end"], errors="raise")

    if df.shape[1] >= 4:
        df = df.rename(columns={3: "orig_id"})
        df["orig_id"] = df["orig_id"].astype(str)
    else:
        df["orig_id"] = df.apply(lambda r: f"{r['chr']}:{int(r['start'])}-{int(r['end'])}", axis=1)

    return df[["chr", "start", "end", "orig_id"]]


def read_vcf_like_tsv(path: Path) -> pd.DataFrame:
    """
    Your current 'VCF' is a 5-col TSV:
      chr, pos, name, ref, alt
    Returns: chr, pos, orig_id, ref, alt
    """
    path = Path(path)
    df = pd.read_csv(path, sep="\t", header=None, comment="#", dtype=str, keep_default_na=False)
    if df.shape[1] < 5:
        raise ValueError(f"VCF-like TSV must have 5 columns: chr pos name ref alt: {path}")

    df = df.iloc[:, :5].copy()
    df.columns = ["chr", "pos", "orig_id", "ref", "alt"]
    df["pos"] = pd.to_numeric(df["pos"], errors="raise").astype(int)
    return df

