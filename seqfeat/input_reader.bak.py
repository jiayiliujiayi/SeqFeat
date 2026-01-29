from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import List, Literal, Optional, Union

import pandas as pd

log = logging.getLogger("seqfeat.input_reader")

Format = Literal["fasta", "bed", "vcf_tsv"]


@dataclass(frozen=True)
class Record:
    """In-memory representation of a FASTA record."""
    name: str
    seq: str


def detect_format(path: Union[str, Path]) -> Format:
    """
    Detect input format from filename extension (with a light content sniff for .vcf).

    - .fa/.fasta/.fna => fasta
    - .bed => bed
    - .tsv/.txt => vcf_tsv (your 5-column TSV)
    - .vcf => try to sniff: if it's a real VCF (starts with '#'), it's unsupported here.
              if it looks like 5-col TSV, treat as vcf_tsv.
    """
    p = Path(path)
    suf = p.suffix.lower()

    if suf in {".fa", ".fasta", ".fna"}:
        return "fasta"
    if suf == ".bed":
        return "bed"
    if suf in {".tsv", ".txt"}:
        return "vcf_tsv"

    if suf == ".vcf":
        # Sniff first non-empty line.
        try:
            with p.open("r") as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    if line.startswith("#"):
                        # Standard VCF header
                        break
                    fields = line.split("\t")
                    if len(fields) >= 5 and fields[1].isdigit():
                        return "vcf_tsv"
                    break
        except OSError:
            pass

        # Default: treat as vcf_tsv if user insists, but log a warning.
        log.warning("File has .vcf extension but does not look like 5-col TSV; treating as vcf_tsv may fail.")
        return "vcf_tsv"

    # Default fallback: assume fasta (most common in early dev)
    log.warning("Unknown extension '%s'; defaulting to fasta detection.", suf)
    return "fasta"


def read_fasta(path: Union[str, Path]) -> List[Record]:
    """
    Read a FASTA file into a list[Record].

    Notes:
    - Supports multi-line sequences (concatenates lines until next header).
    - Does not auto-sanitize headers; sanitization is handled in sanitize.py.
    """
    p = Path(path)
    records: List[Record] = []
    name: Optional[str] = None
    seq_chunks: List[str] = []

    with p.open("r") as f:
        for raw in f:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append(Record(name=name, seq="".join(seq_chunks)))
                name = line[1:].strip()
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())

    if name is not None:
        records.append(Record(name=name, seq="".join(seq_chunks)))

    return records


def read_bed(path: Union[str, Path]) -> pd.DataFrame:
    """
    Read a BED file:
    - Accepts 3-column (chr, start, end)
    - or 4-column (chr, start, end, name)
    """
    p = Path(path)

    # Read first non-empty line to infer columns
    ncols = None
    with p.open("r") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            ncols = len(line.split("\t"))
            break

    if ncols is None:
        raise ValueError(f"Empty BED file: {p}")

    if ncols >= 4:
        names = ["chr", "start", "end", "name"]
        df = pd.read_csv(p, sep="\t", header=None, comment="#", usecols=[0, 1, 2, 3], names=names, dtype={0: str, 1: int, 2: int, 3: str})
    else:
        names = ["chr", "start", "end"]
        df = pd.read_csv(p, sep="\t", header=None, comment="#", usecols=[0, 1, 2], names=names, dtype={0: str, 1: int, 2: int})

    return df


def read_vcf_tsv(path: Union[str, Path]) -> pd.DataFrame:
    """
    Read your 5-column TSV (VCF-like, but not a real VCF):

        chr    pos    name    ref    alt    [optional extra columns...]

    Requirements:
    - tab-delimited
    - pos is 1-based (VCF-like)
    - accepts NF >= 5; ignores extra columns
    - ignores lines starting with '#'

    Returns a DataFrame with columns: chr, pos, name, ref, alt
    """
    p = Path(path)

    # Use python engine to tolerate ragged rows and extra columns.
    df = pd.read_csv(
        p,
        sep="\t",
        header=None,
        comment="#",
        dtype=str,
        engine="python",
        keep_default_na=False,
    )

    if df.shape[0] == 0:
        raise ValueError(f"Empty VCF TSV: {p}")

    if df.shape[1] < 5:
        raise ValueError(
            f"VCF TSV must have >= 5 tab-separated columns (chr,pos,name,ref,alt). "
            f"Found {df.shape[1]} columns in {p}."
        )

    if df.shape[1] > 5:
        log.warning(
            "VCF TSV has %d columns; ignoring extra columns beyond the first 5: %s",
            df.shape[1],
            p,
        )
        df = df.iloc[:, :5]

    df.columns = ["chr", "pos", "name", "ref", "alt"]

    # Normalize basic types/strings
    df["chr"] = df["chr"].astype(str).str.strip()
    df["name"] = df["name"].astype(str).str.strip()
    df["ref"] = df["ref"].astype(str).str.strip().str.upper()
    df["alt"] = df["alt"].astype(str).str.strip().str.upper()

    # pos -> numeric
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce")
    bad_pos = df["pos"].isna()
    if bad_pos.any():
        # 1-based line number estimate: +1 because pandas is 0-based, +1 to match file line-ish
        bad_idx = bad_pos[bad_pos].index.tolist()[:10]
        raise ValueError(
            f"VCF TSV has non-numeric pos values at rows (0-based indices): {bad_idx}. File: {p}"
        )
    df["pos"] = df["pos"].astype(int)

    # Handle missing/empty names: keep '.' for downstream mapping or sanitize will assign seq ids
    df.loc[df["name"].eq("") | df["name"].isna(), "name"] = "."

    # Minimal validation for alleles
    bad_ref = df["ref"].eq("") | df["ref"].isna()
    bad_alt = df["alt"].eq("") | df["alt"].isna()
    if bad_ref.any() or bad_alt.any():
        bad_rows = sorted(set(df.index[bad_ref].tolist()[:5] + df.index[bad_alt].tolist()[:5]))
        raise ValueError(f"VCF TSV has empty ref/alt at rows: {bad_rows}. File: {p}")

    return df

# Backward-compatible alias (older modules may import FastaRecord)
FastaRecord = Record
