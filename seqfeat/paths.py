from __future__ import annotations

from pathlib import Path


def genome_fasta_path(asset_dir: Path, genome: str) -> Path:
    """
    Convention:
      {asset_dir}/genome/hg19.fa
      {asset_dir}/genome/hg38.fa
    """
    return Path(asset_dir) / "genome" / f"{genome}.fa"


def require_genome_fasta(asset_dir: Path, genome: str) -> Path:
    fa = genome_fasta_path(asset_dir, genome)
    fai = Path(str(fa) + ".fai")

    if not fa.exists():
        raise FileNotFoundError(
            f"Missing reference genome FASTA: {fa}\n"
            f"Required to convert BED/VCF inputs to sequences.\n"
            f"Put {genome}.fa under: {Path(asset_dir) / 'genome'}/"
        )
    if not fai.exists():
        raise FileNotFoundError(
            f"Missing FASTA index: {fai}\n"
            f"Create it via: samtools faidx {fa}\n"
            f"(or provide {genome}.fa.fai alongside the FASTA)"
        )
    return fa

