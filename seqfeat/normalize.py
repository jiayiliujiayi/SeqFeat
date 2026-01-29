from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path
from typing import Tuple

import pandas as pd

from .input_reader import FastaRecord, read_fasta

log = logging.getLogger("seqfeat.normalize")


def _write_bed(df: pd.DataFrame, path: Path, with_name: bool = True) -> None:
    cols = ["chr", "start", "end"] + (["name"] if with_name else [])
    df[cols].to_csv(path, sep="\t", header=False, index=False)


def write_fasta(records: list[FastaRecord], path: Path) -> None:
    with open(path, "w") as f:
        for r in records:
            f.write(f">{r.name}\n{r.seq}\n")


def bed_resize_to_target(df: pd.DataFrame, target_len: int) -> pd.DataFrame:
    """
    Resize intervals around center; for even lengths center is right-of-center due to integer math.
    """
    df2 = df.copy()
    mid = (df2["start"] + df2["end"]) // 2
    front = target_len // 2
    back = target_len - front
    df2["start"] = (mid - front).clip(lower=0).astype(int)
    df2["end"] = (mid + back).astype(int)
    return df2


def bed_to_fasta(
    df_bed: pd.DataFrame,
    genome_fa: Path,
    outdir: Path,
    prefix: str,
    tag: str,
    target_len: int | None = None,
) -> Tuple[Path, int]:
    """
    Expects df_bed has 'name' column (seq_id). Produces FASTA with seq_id headers.
    If target_len is provided, resize all intervals to that length (centered).
    Returns (fasta_path, used_target_len).
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if len(df_bed) == 0:
        raise ValueError("BED input contains 0 records.")

    lengths = (df_bed["end"] - df_bed["start"]).astype(int)
    max_len = int(lengths.max())
    min_len = int(lengths.min())

    used_len = int(target_len) if target_len is not None else max_len

    df2 = df_bed
    if min_len != max_len or target_len is not None:
        log.info("BED intervals resize: min=%d max=%d -> target_len=%d.", min_len, max_len, used_len)
        df2 = bed_resize_to_target(df_bed, used_len)

    bed_path = outdir / f"{prefix}.{tag}.sanitized.resized.bed"
    fa_path = outdir / f"{prefix}.{tag}.sanitized.fa"
    _write_bed(df2, bed_path, with_name=True)

    bedtools = shutil.which("bedtools")
    if not bedtools:
        raise RuntimeError("bedtools not found in PATH. Install via conda (bioconda).")

    cmd = [bedtools, "getfasta", "-fi", str(genome_fa), "-bed", str(bed_path), "-fo", str(fa_path), "-name"]
    subprocess.run(cmd, check=True)

    # Clean headers: strip ::chr:start-end if present
    records = read_fasta(fa_path)
    cleaned = [FastaRecord(name=r.name.split("::")[0], seq=r.seq) for r in records]
    write_fasta(cleaned, fa_path)

    return fa_path, used_len


def vcf_tsv_to_bed(df_vcf: pd.DataFrame, flank: int) -> pd.DataFrame:
    """
    df_vcf has chr,pos,name,ref,alt where pos is 1-based.
    Produce 0-based half-open bed interval of fixed length 2*flank+1 around the variant base.
    """
    if flank < 0:
        raise ValueError("--flank must be >= 0")

    df = df_vcf.copy()
    pos0 = df["pos"].astype(int) - 1
    df["start"] = (pos0 - flank).clip(lower=0).astype(int)
    df["end"] = (pos0 + flank + 1).astype(int)
    return df[["chr", "start", "end", "name", "ref", "alt", "pos"]]


def apply_alt_to_window(seq: str, flank: int, ref: str, alt: str, indel_policy: str) -> str | None:
    """
    Given a reference window sequence centered at the variant base (length 2*flank+1),
    apply ref->alt at the center position.
    - SNV: substitute base.
    - Indels: policy controls behaviour:
        skip -> return None
        pad  -> keep fixed length by trimming/padding with Ns
        allow-> allow variable length output
    """
    center = flank  # index of variant base in the window

    ref = ref.upper()
    alt = alt.upper()

    if len(ref) == 1 and len(alt) == 1:
        # SNV
        return seq[:center] + alt + seq[center + 1 :]

    # indels
    if indel_policy == "skip":
        return None

    # naive application at center (best-effort)
    new_seq = seq[:center] + alt + seq[center + len(ref) :]

    if indel_policy == "allow":
        return new_seq

    if indel_policy == "pad":
        target = len(seq)
        if len(new_seq) > target:
            extra = len(new_seq) - target
            left_trim = extra // 2
            right_trim = extra - left_trim
            new_seq = new_seq[left_trim : len(new_seq) - right_trim]
        elif len(new_seq) < target:
            new_seq = new_seq + ("N" * (target - len(new_seq)))
        return new_seq

    raise ValueError(f"Unknown indel_policy: {indel_policy}")


def vcf_to_ref_alt_fastas(
    df_vcf: pd.DataFrame,
    genome_fa: Path,
    outdir: Path,
    prefix: str,
    flank: int,
    indel_policy: str,
) -> Tuple[Path, Path, bool, dict]:
    """
    df_vcf: sanitized VCF TSV with columns chr,pos,name,ref,alt where name==seq_id.
    Produces two FASTAs:
      - ref windows: {prefix}.ref.sanitized.fa
      - alt windows: {prefix}.alt.sanitized.fa

    Returns:
      (ref_fa_path, alt_fa_path, dnashape_eligible, stats)
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if len(df_vcf) == 0:
        raise ValueError("VCF TSV input contains 0 records.")

    df_bedlike = vcf_tsv_to_bed(df_vcf, flank=flank)
    df_bed = df_bedlike[["chr", "start", "end", "name"]].copy()

    bed_path = outdir / f"{prefix}.vcf_window.bed"
    ref_fa_path = outdir / f"{prefix}.ref.sanitized.fa"
    alt_fa_path = outdir / f"{prefix}.alt.sanitized.fa"

    df_bed.to_csv(bed_path, sep="\t", header=False, index=False)

    bedtools = shutil.which("bedtools")
    if not bedtools:
        raise RuntimeError("bedtools not found in PATH. Install via conda (bioconda).")

    # Extract ref windows
    cmd = [bedtools, "getfasta", "-fi", str(genome_fa), "-bed", str(bed_path), "-fo", str(ref_fa_path), "-name"]
    subprocess.run(cmd, check=True)

    # Clean headers + load
    ref_records_raw = read_fasta(ref_fa_path)
    ref_records = [FastaRecord(name=r.name.split("::")[0], seq=r.seq) for r in ref_records_raw]
    write_fasta(ref_records, ref_fa_path)

    if len(ref_records) != len(df_vcf):
        raise RuntimeError(
            f"bedtools getfasta returned {len(ref_records)} records but VCF TSV has {len(df_vcf)} rows. "
            "Check chromosome names and coordinates."
        )

    # Build alt records by applying variants to ref windows
    skipped_indels = 0
    ref_mismatch = 0
    alt_records: list[FastaRecord] = []

    for i, r in enumerate(ref_records):
        row = df_vcf.iloc[i]
        ref = str(row["ref"])
        alt = str(row["alt"])

        # ref mismatch tracking for SNVs
        if len(ref) == 1 and len(alt) == 1:
            if r.seq[flank].upper() != ref.upper():
                ref_mismatch += 1

        alt_seq = apply_alt_to_window(r.seq, flank=flank, ref=ref, alt=alt, indel_policy=indel_policy)
        if alt_seq is None:
            skipped_indels += 1
            # keep row alignment stable: use ref window as alt window for skipped indels
            alt_seq = r.seq

        alt_records.append(FastaRecord(name=r.name, seq=alt_seq))

    write_fasta(alt_records, alt_fa_path)

    # DNAshape eligibility: fixed-length required
    dn_ok = (indel_policy != "allow")

    stats = {
        "n": int(len(ref_records)),
        "window_len": int(2 * flank + 1),
        "ref_mismatch": int(ref_mismatch),
        "skipped_indels": int(skipped_indels),
        "indel_policy": indel_policy,
    }
    return ref_fa_path, alt_fa_path, dn_ok, stats


# ---- Backward-compatible alias (so older pipeline imports won't crash) ----
def vcf_to_fasta(
    df_vcf: pd.DataFrame,
    genome_fa: Path,
    outdir: Path,
    prefix: str,
    tag: str = "vcf",
    flank: int = 150,
    indel_policy: str = "skip",
):
    """
    Deprecated compatibility wrapper.
    Your pipeline should move to vcf_to_ref_alt_fastas().
    Returns (ref_fa_path, alt_fa_path, dnashape_eligible, stats).
    """
    # 'tag' kept for older call sites; not used in filenames now.
    return vcf_to_ref_alt_fastas(
        df_vcf=df_vcf,
        genome_fa=genome_fa,
        outdir=outdir,
        prefix=prefix,
        flank=flank,
        indel_policy=indel_policy,
    )

