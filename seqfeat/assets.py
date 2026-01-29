from __future__ import annotations

import gzip
import logging
import shutil
from pathlib import Path

import requests
import subprocess

log = logging.getLogger("seqfeat.assets")

ASSET_SOURCES = {
    "hg19": {
        "fa_gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/latest/hg19.fa.gz",
        "chrom_sizes": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/latest/hg19.chrom.sizes",
    },
    "hg38": {
        "fa_gz": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/latest/hg38.fa.gz",
        "chrom_sizes": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/latest/hg38.chrom.sizes",
    },
}

def _download(url: str, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    log.info("Downloading: %s -> %s", url, out_path)
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(out_path, "wb") as f:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)


def _gunzip(in_gz: Path, out_fa: Path) -> None:
    log.info("Gunzip: %s -> %s", in_gz, out_fa)
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(in_gz, "rb") as f_in, open(out_fa, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)


def _faidx(fa: Path) -> None:
    samtools = shutil.which("samtools")
    if not samtools:
        raise RuntimeError("samtools not found in PATH. Install via conda (bioconda).")
    log.info("Indexing FASTA with samtools faidx: %s", fa)
    subprocess.run([samtools, "faidx", str(fa)], check=True)


def ensure_genome_fasta(genome: str, asset_dir: Path, auto_download: bool = True) -> Path:
    """
    Ensures {asset_dir}/genome/{genome}.fa and {genome}.fa.fai exist.
    If missing and auto_download=True, fetches {genome}.fa.gz from Zenodo, gunzips, and faidx.
    """
    asset_dir = Path(asset_dir)
    fa = asset_dir / "genome" / f"{genome}.fa"
    fai = asset_dir / "genome" / f"{genome}.fa.fai"
    fa_gz = asset_dir / "genome" / f"{genome}.fa.gz"

    if fa.exists() and fai.exists():
        return fa

    if not auto_download:
        raise RuntimeError(f"Missing genome FASTA assets: {fa} and/or {fai}. Enable auto-download or run assets setup.")

    if genome not in ASSET_SOURCES or "fa_gz" not in ASSET_SOURCES[genome]:
        raise RuntimeError(f"No Zenodo URL configured for genome={genome}. Please set ASSET_SOURCES[...] in seqfeat/assets.py")

    # Download gz if not present
    if not fa_gz.exists():
        _download(ASSET_SOURCES[genome]["fa_gz"], fa_gz)

    # Gunzip if needed
    if not fa.exists():
        _gunzip(fa_gz, fa)

    # Index
    if not fai.exists():
        _faidx(fa)

    return fa

