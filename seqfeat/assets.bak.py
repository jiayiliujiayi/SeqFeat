from __future__ import annotations

import gzip
import logging
import shutil
import tarfile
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
    "motifs": {
        # MEME Suite bundle containing many motif DBs, including CIS-BP_2.00.
        "meme_bundle_tgz": "https://meme-suite.org/meme/meme-software/Databases/motifs/motif_databases.12.27.tgz",
        # Factorbook MEME ChIP-seq motif catalog (MEME format, gzipped).
        "encode_factorbook_meme_gz": "https://downloads.wenglab.org/factorbook_chip_seq_meme_motif_catalog.meme.gz",
    },
}


def _download(url: str, out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    log.info("Downloading: %s -> %s", url, out_path)
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(out_path, "wb") as f:
            for chunk in r.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    f.write(chunk)


def _gunzip(in_gz: Path, out_path: Path) -> None:
    log.info("Gunzip: %s -> %s", in_gz, out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(in_gz, "rb") as f_in, open(out_path, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)


def _faidx(fa: Path) -> None:
    samtools = shutil.which("samtools")
    if not samtools:
        raise RuntimeError("samtools not found in PATH. Install via conda (bioconda).")
    log.info("Indexing FASTA with samtools faidx: %s", fa)
    subprocess.run([samtools, "faidx", str(fa)], check=True)


def ensure_genome_fasta(genome: str, asset_dir: Path, auto_download: bool = True) -> Path:
    asset_dir = Path(asset_dir)
    fa = asset_dir / "genome" / f"{genome}.fa"
    fai = asset_dir / "genome" / f"{genome}.fa.fai"
    fa_gz = asset_dir / "genome" / f"{genome}.fa.gz"

    if fa.exists() and fai.exists():
        return fa
    if not auto_download:
        raise RuntimeError(f"Missing genome FASTA assets: {fa} and/or {fai}. Enable auto-download or run assets setup.")
    if genome not in ASSET_SOURCES or "fa_gz" not in ASSET_SOURCES[genome]:
        raise RuntimeError(f"No URL configured for genome={genome}. Please set ASSET_SOURCES[...] in seqfeat/assets.py")

    if not fa_gz.exists():
        _download(ASSET_SOURCES[genome]["fa_gz"], fa_gz)
    if not fa.exists():
        _gunzip(fa_gz, fa)
    if not fai.exists():
        _faidx(fa)
    return fa


def ensure_motif_db(
    motif_db: str,
    asset_dir: Path,
    *,
    auto_download: bool = True,
    cisbp_species: str = "Homo_sapiens",
) -> Path:
    """
    Ensures a motif database exists under {asset_dir}/motifs/.

    Supported motif_db values:
      - CIS_BP: extracts CIS-BP_*/<cisbp_species>.meme from MEME Suite motif bundle
      - ENCODE: downloads Factorbook MEME ChIP-seq motif catalog (gz) and gunzips

    Returns: local .meme file path.
    """
    asset_dir = Path(asset_dir)
    mdir = asset_dir / "motifs"
    mdir.mkdir(parents=True, exist_ok=True)

    key = motif_db.strip().upper()

    if key in {"CISBP", "CIS_BP", "CIS-BP"}:
        out_meme = mdir / f"cisbp.{cisbp_species}.meme"
        if out_meme.exists():
            return out_meme
        if not auto_download:
            raise RuntimeError(f"Missing motif DB: {out_meme}. Enable auto-download or install under assets/motifs/.")

        bundle_url = ASSET_SOURCES["motifs"]["meme_bundle_tgz"]
        bundle_tgz = mdir / "motif_databases.bundle.tgz"
        if not bundle_tgz.exists():
            _download(bundle_url, bundle_tgz)

        # The bundle uses CIS-BP_2.00/ (and potentially other versions). We search for:
        #   .../CIS-BP*/Homo_sapiens.meme
        with tarfile.open(bundle_tgz, "r:gz") as tf:
            members = tf.getmembers()

            # Find all candidates that match species
            candidates = [m.name for m in members if "/CIS-BP" in m.name and m.name.endswith(f"/{cisbp_species}.meme")]
            if not candidates:
                # helpful preview
                cisbp_members = [m.name for m in members if "/CIS-BP" in m.name and m.name.endswith(".meme")]
                preview = ", ".join(cisbp_members[:10])
                raise RuntimeError(
                    f"Could not find CIS-BP motif file for species='{cisbp_species}' in bundle. "
                    f"Expected something like '.../CIS-BP_2.00/{cisbp_species}.meme'. "
                    f"First CIS-BP entries include: {preview}{' ...' if len(cisbp_members) > 10 else ''}"
                )

            # Prefer highest CIS-BP version if multiple exist
            # Example: motif_databases/CIS-BP_2.00/Homo_sapiens.meme
            def _version_key(name: str) -> tuple:
                # extract after CIS-BP_ ; fallback 0
                import re
                m = re.search(r"CIS-BP[_-]([0-9]+(?:\.[0-9]+)*)", name)
                if not m:
                    return (0,)
                parts = tuple(int(x) for x in m.group(1).split(".") if x.isdigit())
                return parts

            candidates.sort(key=_version_key, reverse=True)
            candidate = candidates[0]

            log.info("Extracting %s from %s", candidate, bundle_tgz)
            fh = tf.extractfile(candidate)
            if fh is None:
                raise RuntimeError(f"Failed to extract {candidate} from {bundle_tgz}")
            out_meme.write_bytes(fh.read())

        return out_meme

    if key in {"ENCODE", "ENCODE_MOTIFS", "ENCODE-MOTIFS"}:
        out_meme = mdir / "encode.factorbook_chipseq.meme"
        if out_meme.exists():
            return out_meme
        if not auto_download:
            raise RuntimeError(f"Missing motif DB: {out_meme}. Enable auto-download or install under assets/motifs/.")

        gz_url = ASSET_SOURCES["motifs"]["encode_factorbook_meme_gz"]
        gz_path = mdir / "encode.factorbook_chipseq.meme.gz"
        if not gz_path.exists():
            _download(gz_url, gz_path)
        _gunzip(gz_path, out_meme)
        return out_meme

    raise RuntimeError(
        f"Unknown motif_db '{motif_db}'. Supported: CIS_BP, ENCODE. "
        f"You can also pass a direct path in --motif-db."
    )


def ensure_motif_db_multi(
    motif_db: str,
    asset_dir: Path,
    *,
    auto_download: bool = True,
    cisbp_species: str = "Homo_sapiens",
) -> list[Path]:
    """
    Resolve one or more motif DBs.

    Accepts:
      - single key: 'CIS_BP' or 'ENCODE'
      - comma-separated list: 'CIS_BP,ENCODE'
      - direct path to a .meme file
      - comma-separated list of paths/keys

    Returns:
      List of local .meme Paths, one per entry, preserving input order.
    """
    items = [x.strip() for x in str(motif_db).split(",") if x.strip()]
    out: list[Path] = []
    for item in items:
        p = Path(item)
        if p.exists():
            out.append(p)
        else:
            out.append(
                ensure_motif_db(
                    item,
                    asset_dir=asset_dir,
                    auto_download=auto_download,
                    cisbp_species=cisbp_species,
                )
            )
    return out
