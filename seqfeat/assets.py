from __future__ import annotations

import os
import stat
import zipfile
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
    "deepbind": {
        "zip": "https://zenodo.org/records/18573851/files/jiayiliujiayi/deepbind-1.0.zip?download=1",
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
    """Resolve one or more motif DBs (comma-separated keys/paths).

    Examples:
      - 'CIS_BP'
      - 'ENCODE'
      - 'CIS_BP,ENCODE'
      - '/path/a.meme,/path/b.meme'

    Returns:
      list[Path] of resolved .meme files.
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

def _unzip(in_zip: Path, out_dir: Path) -> None:
    log.info("Unzip: %s -> %s", in_zip, out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(in_zip, "r") as z:
        z.extractall(out_dir)


def _is_executable(p: Path) -> bool:
    return p.exists() and os.access(str(p), os.X_OK)


def _chmod_x(p: Path) -> None:
    try:
        p.chmod(p.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    except Exception:
        pass

def _find_deepbind_bundle_root(parent: Path) -> Path:
    """
    Find the directory containing:
      - deepbind (executable)
      - db/db.tsv
    It may be parent itself or a nested extracted folder.
    """
    candidates = [parent] + [p for p in parent.iterdir() if p.is_dir()]
    for d in candidates:
        exe = d / "deepbind"
        db_tsv = d / "db" / "db.tsv"
        if exe.exists() and db_tsv.exists():
            return d

    # broader search (handles deeper nesting)
    for exe in parent.rglob("deepbind"):
        d = exe.parent
        db_tsv = d / "db" / "db.tsv"
        if db_tsv.exists():
            return d

    raise RuntimeError(
        f"DeepBind install failed: could not locate bundle root under {parent} "
        f"(expected deepbind + db/db.tsv)."
    )


def ensure_deepbind_bundle(
    asset_dir: Path,
    *,
    auto_download: bool = True,
    zenodo_record: str = "18573851",
) -> Path:
    """
    Ensure DeepBind is installed under:
      {asset_dir}/deepbind/zenodo_{zenodo_record}/

    The Zenodo zip currently extracts into a nested folder like:
      jiayiliujiayi-deepbind-714d552/
        deepbind
        db/db.tsv
        ...

    This function returns the *actual bundle root* (which may be nested).
    """
    asset_dir = Path(asset_dir)
    parent = asset_dir / "deepbind" / f"zenodo_{zenodo_record}"
    marker = parent / ".EXTRACTED_OK"
    parent.mkdir(parents=True, exist_ok=True)

    # If already extracted, locate real root
    if marker.exists():
        root = _find_deepbind_bundle_root(parent)
        exe = root / "deepbind"
        if not _is_executable(exe):
            _chmod_x(exe)
        return root

    # Try to locate (manual install case)
    try:
        root = _find_deepbind_bundle_root(parent)
        exe = root / "deepbind"
        if not _is_executable(exe):
            _chmod_x(exe)
        marker.write_text("ok\n")
        return root
    except Exception:
        pass

    if not auto_download:
        raise RuntimeError(
            f"Missing DeepBind assets under {parent}. Enable auto-download or install the DeepBind bundle there."
        )

    zip_url = ASSET_SOURCES["deepbind"]["zip"]
    zip_path = parent / "deepbind-1.0.zip"
    if not zip_path.exists():
        _download(zip_url, zip_path)

    _unzip(zip_path, parent)

    # Now locate real bundle root inside extracted contents
    root = _find_deepbind_bundle_root(parent)
    exe = root / "deepbind"
    if not _is_executable(exe):
        _chmod_x(exe)

    # sanity
    if not exe.exists():
        raise RuntimeError(f"DeepBind install failed: missing executable at {exe}")
    if not (root / "db" / "db.tsv").exists():
        raise RuntimeError(f"DeepBind install failed: missing db.tsv under {root}/db/")

    marker.write_text("ok\n")
    return root



def _species_code_to_name(code: str) -> str:
    code = (code or "").strip().lower()
    if code in {"hs", "hsa", "human"}:
        return "Homo sapiens"
    # allow passing full Species string directly
    return code


def ensure_deepbind_ids(
    asset_dir: Path,
    *,
    auto_download: bool = True,
    zenodo_record: str = "18573851",
    species: str = "hs",
    tech: str = "ChIP-seq,SELEX",
) -> Path:
    """
    Create (and cache) a DeepBind IDS file by filtering deepbind db/db.tsv AND requiring
    that db/params/<ID>.txt exists.

    IMPORTANT: validates an existing cached ids file; if any ID lacks a param file,
    it will regenerate (prevents stale/broken caches like D00290.001).
    """
    root = ensure_deepbind_bundle(asset_dir, auto_download=auto_download, zenodo_record=zenodo_record)
    root = Path(root)

    db_tsv = root / "db" / "db.tsv"
    params_dir = root / "db" / "params"

    if not db_tsv.exists():
        raise RuntimeError(f"DeepBind db.tsv not found: {db_tsv}")
    if not params_dir.exists():
        raise RuntimeError(f"DeepBind params dir not found: {params_dir}")

    species_name = _species_code_to_name(species)
    tech_tokens = [t.strip() for t in str(tech).split(",") if t.strip()]
    tech_key = "_".join([t.replace(" ", "_") for t in tech_tokens]) if tech_tokens else "ALL"

    ids_dir = root / "ids"
    ids_dir.mkdir(parents=True, exist_ok=True)
    ids_path = ids_dir / f"deepbind.{species}.tech_{tech_key}.ids"

    # --- Validate cached IDS if present ---
    if ids_path.exists() and ids_path.stat().st_size > 0:
        existing: list[str] = []
        with ids_path.open("r", encoding="utf-8", errors="replace") as f:
            for line in f:
                mid = line.strip()
                if mid:
                    existing.append(mid)

        missing = [mid for mid in existing if not (params_dir / f"{mid}.txt").exists()]
        if not missing:
            return ids_path

        log.warning(
            "DeepBind: cached IDS has %d IDs missing param files (e.g. %s). Regenerating %s",
            len(missing),
            missing[0],
            ids_path.name,
        )
        # fall through to regenerate

    # --- Parse db.tsv (skip leading '#' comment block), filter species + tech ---
    with db_tsv.open("r", encoding="utf-8", errors="replace") as f:
        header = None
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            header = line.split("\t")
            break

        if not header:
            raise RuntimeError(f"DeepBind db.tsv appears empty or malformed: {db_tsv}")

        try:
            idx_id = header.index("ID")
            idx_species = header.index("Species")
            idx_experiment = header.index("Experiment")
        except ValueError as e:
            raise RuntimeError(f"DeepBind db.tsv missing expected columns. header={header}") from e

        candidates: list[str] = []
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) <= max(idx_id, idx_species, idx_experiment):
                continue

            sp = parts[idx_species].strip()
            if sp != species_name:
                continue

            exp = parts[idx_experiment].strip().lower()
            if tech_tokens:
                if not any(t.lower() in exp for t in tech_tokens):
                    continue

            mid = parts[idx_id].strip()
            if mid:
                candidates.append(mid)

    if not candidates:
        raise RuntimeError(
            f"No DeepBind model IDs found after filtering species='{species_name}' tech={tech_tokens}. "
            f"Check db/db.tsv under {root}."
        )

    # --- Prune to IDs with actual param files ---
    kept: list[str] = []
    for mid in candidates:
        if (params_dir / f"{mid}.txt").exists():
            kept.append(mid)

    if not kept:
        raise RuntimeError(
            f"DeepBind: after filtering species/tech, none of the IDs have param files under {params_dir}. "
            f"(candidates={len(candidates)})"
        )

    # Optional: stable/deterministic ordering + dedup (db.tsv should already be stable, but safe)
    seen = set()
    kept_unique: list[str] = []
    for mid in kept:
        if mid not in seen:
            seen.add(mid)
            kept_unique.append(mid)

    ids_path.write_text("\n".join(kept_unique) + "\n", encoding="utf-8")
    log.info("DeepBind: wrote %d model IDs to %s", len(kept_unique), ids_path)
    return ids_path
