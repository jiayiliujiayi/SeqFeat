from __future__ import annotations

from pathlib import Path
from typing import Tuple

import pandas as pd

from .input_reader import FastaRecord


def make_seq_ids(n: int) -> list[str]:
    return [f"seq{i}" for i in range(n)]


def write_id_map(df_map: pd.DataFrame, outdir: Path, prefix: str, kind: str) -> Path:
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    p = outdir / f"{prefix}.id_map.{kind}.tsv"
    df_map.to_csv(p, sep="\t", index=False)
    return p


def sanitize_fasta(records: list[FastaRecord], outdir: Path, prefix: str, sanitize: bool) -> Tuple[list[FastaRecord], pd.DataFrame | None]:
    if not sanitize:
        return records, None

    seq_ids = make_seq_ids(len(records))
    df_map = pd.DataFrame({
        "seq_id": seq_ids,
        "row_index": list(range(len(records))),
        "orig_id": [r.name for r in records],
    })
    out_records = [FastaRecord(name=seq_ids[i], seq=records[i].seq) for i in range(len(records))]
    return out_records, df_map


def sanitize_bed(df_bed: pd.DataFrame, outdir: Path, prefix: str, sanitize: bool) -> Tuple[pd.DataFrame, pd.DataFrame | None, bool]:
    """
    - If name column exists: export conversion table.
    - If not: create it and log info in caller.
    Always return df with a 'name' column if sanitize=True (for bedtools -name).
    """
    has_name = "name" in df_bed.columns

    if not sanitize:
        return df_bed, None, has_name

    seq_ids = make_seq_ids(len(df_bed))
    orig = df_bed["name"].astype(str).tolist() if has_name else [""] * len(df_bed)

    df_map = pd.DataFrame({
        "seq_id": seq_ids,
        "row_index": list(range(len(df_bed))),
        "orig_id": orig,
    })

    df2 = df_bed.copy()
    df2["name"] = seq_ids
    return df2, df_map, has_name


def sanitize_vcf_tsv(df_vcf: pd.DataFrame, outdir: Path, prefix: str, sanitize: bool) -> Tuple[pd.DataFrame, pd.DataFrame | None, bool]:
    """
    For your 5-col TSV, 'name' is the ID column.
    """
    has_id = "name" in df_vcf.columns and df_vcf["name"].astype(str).str.len().gt(0).any()

    if not sanitize:
        return df_vcf, None, has_id

    seq_ids = make_seq_ids(len(df_vcf))
    orig = df_vcf["name"].astype(str).tolist() if "name" in df_vcf.columns else [""] * len(df_vcf)

    df_map = pd.DataFrame({
        "seq_id": seq_ids,
        "row_index": list(range(len(df_vcf))),
        "orig_id": orig,
    })

    df2 = df_vcf.copy()
    df2["name"] = seq_ids
    return df2, df_map, has_id

