from __future__ import annotations

import os
import stat
import hashlib
import fcntl
import tempfile
from contextlib import contextmanager
import zipfile
import gzip
import logging
import shutil
import tarfile
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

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
    "sei": {
        "model_tar_gz": "https://zenodo.org/records/4906997/files/sei_model.tar.gz?download=1",
        "resources_tar_gz": "https://zenodo.org/records/4906962/files/sei_framework_resources.tar.gz?download=1",
    },
}


@dataclass(frozen=True)
class SeiModelAssets:
    root: Path
    model_py: Path
    weights: Path
    targets: Path
    seqclass_names: Optional[Path] = None


@dataclass(frozen=True)
class SeiResourceAssets:
    root: Path
    hg19_fa: Optional[Path] = None
    hg38_fa: Optional[Path] = None
    reference_fasta: Optional[Path] = None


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

        with tarfile.open(bundle_tgz, "r:gz") as tf:
            members = tf.getmembers()
            candidates = [m.name for m in members if "/CIS-BP" in m.name and m.name.endswith(f"/{cisbp_species}.meme")]
            if not candidates:
                cisbp_members = [m.name for m in members if "/CIS-BP" in m.name and m.name.endswith(".meme")]
                preview = ", ".join(cisbp_members[:10])
                raise RuntimeError(
                    f"Could not find CIS-BP motif file for species='{cisbp_species}' in bundle. "
                    f"Expected something like '.../CIS-BP_2.00/{cisbp_species}.meme'. "
                    f"First CIS-BP entries include: {preview}{' ...' if len(cisbp_members) > 10 else ''}"
                )

            def _version_key(name: str) -> tuple:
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
    """Resolve one or more motif DBs (comma-separated keys/paths)."""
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


def _untar_gz(in_tgz: Path, out_dir: Path) -> None:
    log.info("Untar: %s -> %s", in_tgz, out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(in_tgz, "r:gz") as tf:
        tf.extractall(out_dir)


def _is_executable(p: Path) -> bool:
    return p.exists() and os.access(str(p), os.X_OK)


def _ensure_executable(p: Path, *, label: str = "executable") -> None:
    """Ensure that a downloaded asset can be executed.

    Some archive tools and mounted filesystems, especially Docker bind mounts
    from macOS/Windows hosts, may drop executable bits during extraction.
    DeepBind ships as a binary named ``deepbind`` inside the downloaded
    bundle, so SeqFeat should repair the mode automatically instead of
    requiring users to run chmod manually.
    """
    p = Path(p)
    if not p.exists():
        raise RuntimeError(f"Missing {label}: {p}")
    if not p.is_file():
        raise RuntimeError(f"Expected {label} to be a file, but found: {p}")

    mode = p.stat().st_mode
    desired = mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH
    if desired != mode:
        try:
            p.chmod(desired)
            log.info("Set executable bit on %s: %s", label, p)
        except Exception as e:
            raise RuntimeError(
                f"Could not set executable bit on {label}: {p}. "
                f"This may happen on a read-only or permission-restricted filesystem. "
                f"Original error: {type(e).__name__}: {e}"
            ) from e

    if not os.access(str(p), os.X_OK):
        raise RuntimeError(
            f"{label} exists but is not executable after chmod: {p}. "
            f"If this path is inside a Docker bind mount, the mount may be noexec. "
            f"Use an executable asset directory inside the container, for example /opt/seqfeat_assets, "
            f"or remount the directory without noexec."
        )


def _chmod_x(p: Path) -> None:
    """Backward-compatible wrapper; prefer _ensure_executable for new code."""
    _ensure_executable(p)


def _find_deepbind_bundle_root(parent: Path) -> Path:
    candidates = [parent] + [p for p in parent.iterdir() if p.is_dir()]
    for d in candidates:
        exe = d / "deepbind"
        db_tsv = d / "db" / "db.tsv"
        if exe.exists() and db_tsv.exists():
            return d

    for exe in parent.rglob("deepbind"):
        d = exe.parent
        db_tsv = d / "db" / "db.tsv"
        if db_tsv.exists():
            return d

    raise RuntimeError(
        f"DeepBind install failed: could not locate bundle root under {parent} "
        f"(expected deepbind + db/db.tsv)."
    )


@contextmanager
def _deepbind_asset_lock(lock_path: Path):
    """Serialize cooperating DeepBind asset writers across processes."""
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a+b") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _deepbind_atomic_write_text(path: Path, text: str) -> None:
    """Publish complete text files without exposing partial writes."""
    fd, name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
    )
    tmp = Path(name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def ensure_deepbind_bundle(
    asset_dir: Path,
    *,
    auto_download: bool = True,
    zenodo_record: str = "18573851",
) -> Path:
    asset_dir = Path(asset_dir).resolve()
    lock = asset_dir / "deepbind" / f".zenodo_{zenodo_record}.lock"
    with _deepbind_asset_lock(lock):
        return _ensure_deepbind_bundle_unlocked(
            asset_dir,
            auto_download=auto_download,
            zenodo_record=zenodo_record,
        )


def _ensure_deepbind_bundle_unlocked(
    asset_dir: Path,
    *,
    auto_download: bool = True,
    zenodo_record: str = "18573851",
) -> Path:
    asset_dir = Path(asset_dir)
    parent = asset_dir / "deepbind" / f"zenodo_{zenodo_record}"
    marker = parent / ".EXTRACTED_OK"
    parent.mkdir(parents=True, exist_ok=True)

    if marker.exists():
        root = _find_deepbind_bundle_root(parent)
        exe = root / "deepbind"
        _ensure_executable(exe, label="DeepBind executable")
        return root

    try:
        root = _find_deepbind_bundle_root(parent)
        exe = root / "deepbind"
        _ensure_executable(exe, label="DeepBind executable")
        _deepbind_atomic_write_text(marker, "ok\n")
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

    root = _find_deepbind_bundle_root(parent)
    exe = root / "deepbind"
    _ensure_executable(exe, label="DeepBind executable")

    if not exe.exists():
        raise RuntimeError(f"DeepBind install failed: missing executable at {exe}")
    if not (root / "db" / "db.tsv").exists():
        raise RuntimeError(f"DeepBind install failed: missing db.tsv under {root}/db/")

    _deepbind_atomic_write_text(marker, "ok\n")
    return root


def _species_code_to_name(code: str) -> str:
    code = (code or "").strip().lower()
    if code in {"hs", "hsa", "human"}:
        return "Homo sapiens"
    return code


def ensure_deepbind_ids(
    asset_dir: Path,
    *,
    auto_download: bool = True,
    zenodo_record: str = "18573851",
    species: str = "hs",
    tech: str = "ChIP-seq,SELEX",
) -> Path:
    asset_dir = Path(asset_dir).resolve()
    lock = asset_dir / "deepbind" / f".zenodo_{zenodo_record}.lock"
    with _deepbind_asset_lock(lock):
        return _ensure_deepbind_ids_unlocked(
            asset_dir,
            auto_download=auto_download,
            zenodo_record=zenodo_record,
            species=species,
            tech=tech,
        )


def _ensure_deepbind_ids_unlocked(
    asset_dir: Path,
    *,
    auto_download: bool = True,
    zenodo_record: str = "18573851",
    species: str = "hs",
    tech: str = "ChIP-seq,SELEX",
) -> Path:
    root = _ensure_deepbind_bundle_unlocked(
        asset_dir,
        auto_download=auto_download,
        zenodo_record=zenodo_record,
    )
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

    if ids_path.exists():
        existing = ids_path.read_text(encoding="utf-8").split()

        if not existing:
            raise RuntimeError(
                f"DeepBind established IDS cache is empty: {ids_path}. "
                "Explicit cache repair is required."
            )

        if len(existing) != len(set(existing)):
            raise RuntimeError(
                f"DeepBind established IDS cache contains duplicate IDs: {ids_path}. "
                "Explicit cache repair is required."
            )

        missing = [
            mid for mid in existing
            if not (params_dir / f"{mid}.txt").is_file()
        ]

        if missing:
            raise RuntimeError(
                f"DeepBind established IDS cache references {len(missing)} "
                f"missing/inaccessible parameter files "
                f"(e.g. {params_dir / (missing[0] + '.txt')}). "
                f"Cache preserved unchanged: {ids_path}"
            )

        return ids_path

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
            if tech_tokens and not any(t.lower() in exp for t in tech_tokens):
                continue

            mid = parts[idx_id].strip()
            if mid:
                candidates.append(mid)

    if not candidates:
        raise RuntimeError(
            f"No DeepBind model IDs found after filtering species='{species_name}' tech={tech_tokens}. "
            f"Check db/db.tsv under {root}."
        )

    kept: list[str] = []
    for mid in candidates:
        if (params_dir / f"{mid}.txt").exists():
            kept.append(mid)

    if not kept:
        raise RuntimeError(
            f"DeepBind: after filtering species/tech, none of the IDs have param files under {params_dir}. "
            f"(candidates={len(candidates)})"
        )

    seen = set()
    kept_unique: list[str] = []
    for mid in kept:
        if mid not in seen:
            seen.add(mid)
            kept_unique.append(mid)

    _deepbind_atomic_write_text(
        ids_path, "\n".join(kept_unique) + "\n"
    )
    log.info("DeepBind: wrote %d model IDs to %s", len(kept_unique), ids_path)
    return ids_path


def validate_resolved_deepbind_assets(
    descriptor: dict,
    *,
    check_parameters: bool = True,
) -> dict:
    """Validate parent-resolved DeepBind assets without modifying them."""
    if not isinstance(descriptor, dict):
        raise RuntimeError("Invalid DeepBind asset descriptor")

    required = {
        "root", "exe", "ids_file",
        "model_ids", "ids_sha256",
    }

    if not required.issubset(descriptor):
        raise RuntimeError("Incomplete DeepBind asset descriptor")

    root = Path(descriptor["root"])
    exe = Path(descriptor["exe"])
    ids_file = Path(descriptor["ids_file"])

    for path in (root, exe, ids_file):
        if not path.is_absolute():
            raise RuntimeError(
                f"Resolved DeepBind path must be absolute: {path}"
            )

    if not root.is_dir():
        raise RuntimeError(
            f"Resolved DeepBind bundle missing: {root}"
        )

    if not exe.is_file() or not os.access(exe, os.X_OK):
        raise RuntimeError(
            f"Resolved DeepBind executable missing/inaccessible: {exe}"
        )

    if not ids_file.is_file():
        raise RuntimeError(
            f"Resolved DeepBind IDS file missing: {ids_file}"
        )

    expected = descriptor["model_ids"]

    if (
        not isinstance(expected, list)
        or not expected
        or not all(
            isinstance(mid, str)
            and mid
            and Path(mid).name == mid
            and mid not in {".", ".."}
            and not any(ch.isspace() for ch in mid)
            for mid in expected
        )
        or len(expected) != len(set(expected))
    ):
        raise RuntimeError(
            "Invalid ordered model IDs in DeepBind asset descriptor"
        )

    data = ids_file.read_bytes()
    observed_hash = hashlib.sha256(data).hexdigest()
    observed_ids = data.decode("utf-8").split()

    if observed_hash != descriptor["ids_sha256"]:
        raise RuntimeError(
            f"Resolved DeepBind IDS fingerprint mismatch: {ids_file}"
        )

    if observed_ids != expected:
        raise RuntimeError(
            f"Resolved DeepBind model ordering mismatch: {ids_file}"
        )

    if check_parameters:
        params = root / "db" / "params"

        for mid in expected:
            path = params / f"{mid}.txt"

            try:
                with path.open("rb") as handle:
                    if not handle.read(1):
                        raise RuntimeError(
                            f"Resolved DeepBind parameter empty: {path}"
                        )
            except OSError as exc:
                raise RuntimeError(
                    f"Resolved DeepBind parameter missing/inaccessible: {path}"
                ) from exc

    return {
        "root": str(root),
        "exe": str(exe),
        "ids_file": str(ids_file),
        "model_ids": list(expected),
        "ids_sha256": observed_hash,
    }


def resolve_deepbind_assets(
    asset_dir: Path,
    *,
    auto_download: bool = True,
    zenodo_record: str = "18573851",
    species: str = "hs",
    tech: str = "ChIP-seq,SELEX",
) -> dict:
    """Initialize and fingerprint DeepBind assets under the shared lock."""
    asset_dir = Path(asset_dir).resolve()
    lock = asset_dir / "deepbind" / f".zenodo_{zenodo_record}.lock"

    with _deepbind_asset_lock(lock):
        root = _ensure_deepbind_bundle_unlocked(
            asset_dir,
            auto_download=auto_download,
            zenodo_record=zenodo_record,
        ).resolve()

        ids_file = _ensure_deepbind_ids_unlocked(
            asset_dir,
            auto_download=auto_download,
            zenodo_record=zenodo_record,
            species=species,
            tech=tech,
        ).resolve()

        data = ids_file.read_bytes()

        descriptor = {
            "root": str(root),
            "exe": str((root / "deepbind").resolve()),
            "ids_file": str(ids_file),
            "model_ids": data.decode("utf-8").split(),
            "ids_sha256": hashlib.sha256(data).hexdigest(),
        }

        return validate_resolved_deepbind_assets(descriptor)


def _choose_first_existing(candidates: list[Path]) -> Optional[Path]:
    for p in candidates:
        if p.exists():
            return p
    return None


def _find_matching_files(root: Path, patterns: list[str]) -> list[Path]:
    hits: list[Path] = []
    for pat in patterns:
        hits.extend(sorted(root.rglob(pat)))
    uniq: list[Path] = []
    seen = set()
    for p in hits:
        rp = str(p.resolve()) if p.exists() else str(p)
        if rp not in seen:
            seen.add(rp)
            uniq.append(p)
    return uniq


def _pick_sei_weights(root: Path) -> Path:
    exact = _choose_first_existing([
        root / "best.sei.model.pth.tar",
        root / "sei.pth",
        root / "model" / "best.sei.model.pth.tar",
        root / "model" / "sei.pth",
    ])
    if exact is not None:
        return exact

    hits = _find_matching_files(root, ["*.pth.tar", "*.pth", "*.pt"])
    if not hits:
        raise RuntimeError(f"Could not locate Sei weights under {root}")
    hits.sort(key=lambda p: (len(p.parts), str(p)))
    return hits[0]


def _find_sei_model_root(parent: Path) -> Path:
    candidates = [parent] + [p for p in parent.iterdir() if p.is_dir()]
    for d in candidates:
        model_py = d / "model" / "sei.py"
        targets = d / "model" / "target.names"
        if model_py.exists() and targets.exists():
            _pick_sei_weights(d)
            return d

    for model_py in parent.rglob("model/sei.py"):
        d = model_py.parent.parent
        targets = d / "model" / "target.names"
        if targets.exists():
            _pick_sei_weights(d)
            return d

    raise RuntimeError(
        f"Sei install failed: could not locate model root under {parent} "
        f"(expected model/sei.py, model/target.names, and checkpoint weights)."
    )


def ensure_sei_model_assets(
    asset_dir: Path,
    *,
    sei_dir: str | None = None,
    model_py: str | None = None,
    weights: str | None = None,
    targets: str | None = None,
    seqclass_names: str | None = None,
    zenodo_record: str = "4906997",
    auto_download: bool = True,
) -> SeiModelAssets:
    asset_dir = Path(asset_dir)

    explicit_model_py = Path(model_py).expanduser() if model_py else None
    explicit_weights = Path(weights).expanduser() if weights else None
    explicit_targets = Path(targets).expanduser() if targets else None
    explicit_seqclass = Path(seqclass_names).expanduser() if seqclass_names else None

    explicit_root = Path(sei_dir).expanduser() if sei_dir else None
    managed_parent = asset_dir / "sei" / "model" / f"zenodo_{zenodo_record}"
    managed_parent.mkdir(parents=True, exist_ok=True)
    marker = managed_parent / ".EXTRACTED_OK"

    if explicit_root is not None:
        root = explicit_root
    else:
        if not marker.exists():
            try:
                _find_sei_model_root(managed_parent)
                marker.write_text("ok\n")
            except Exception:
                if not auto_download:
                    raise RuntimeError(
                        f"Missing Sei model assets under {managed_parent}. Enable auto-download or install them there."
                    )
                tgz_url = ASSET_SOURCES["sei"]["model_tar_gz"]
                tgz_path = managed_parent / "sei_model.tar.gz"
                if not tgz_path.exists():
                    _download(tgz_url, tgz_path)
                _untar_gz(tgz_path, managed_parent)
                marker.write_text("ok\n")
        root = _find_sei_model_root(managed_parent)

    if explicit_root is not None and not root.exists():
        raise RuntimeError(f"Sei directory does not exist: {root}")

    root = _find_sei_model_root(root)
    resolved_model_py = explicit_model_py if explicit_model_py else (root / "model" / "sei.py")
    resolved_targets = explicit_targets if explicit_targets else (root / "model" / "target.names")
    resolved_weights = explicit_weights if explicit_weights else _pick_sei_weights(root)
    resolved_seqclass = explicit_seqclass if explicit_seqclass else _choose_first_existing([
        root / "model" / "seqclass.names",
        root / "seqclass.names",
    ])

    for p, label in [
        (resolved_model_py, "model/sei.py"),
        (resolved_targets, "model/target.names"),
        (resolved_weights, "Sei weights"),
    ]:
        if p is None or not p.exists():
            raise RuntimeError(f"Missing required Sei asset: {label}: {p}")

    return SeiModelAssets(
        root=root,
        model_py=resolved_model_py,
        weights=resolved_weights,
        targets=resolved_targets,
        seqclass_names=resolved_seqclass if (resolved_seqclass and resolved_seqclass.exists()) else None,
    )


def _find_reference_fasta(root: Path, genome: str) -> Optional[Path]:
    genome = str(genome).lower()
    names = [f"{genome}.fa", f"{genome}.fasta", f"{genome}.fa.gz", f"{genome}.fasta.gz"]
    direct = _choose_first_existing([root / n for n in names])
    if direct is not None:
        return direct

    hits = _find_matching_files(root, names)
    if not hits:
        return None
    hits.sort(key=lambda p: (len(p.parts), str(p)))
    return hits[0]


def ensure_sei_resources(
    asset_dir: Path,
    *,
    resources_dir: str | None = None,
    reference_fasta: str | None = None,
    zenodo_record: str = "4906962",
    auto_download: bool = True,
) -> SeiResourceAssets:
    asset_dir = Path(asset_dir)
    explicit_ref = Path(reference_fasta).expanduser() if reference_fasta else None

    if explicit_ref is not None:
        if not explicit_ref.exists():
            raise RuntimeError(f"Sei reference FASTA does not exist: {explicit_ref}")
        root = explicit_ref.parent
        hg19 = explicit_ref if "hg19" in explicit_ref.name.lower() else None
        hg38 = explicit_ref if "hg38" in explicit_ref.name.lower() else None
        return SeiResourceAssets(root=root, hg19_fa=hg19, hg38_fa=hg38, reference_fasta=explicit_ref)

    if resources_dir:
        root = Path(resources_dir).expanduser()
        if not root.exists():
            raise RuntimeError(f"Sei resources directory does not exist: {root}")
    else:
        root = asset_dir / "sei" / "resources" / f"zenodo_{zenodo_record}"
        marker = root / ".EXTRACTED_OK"
        root.mkdir(parents=True, exist_ok=True)
        if not marker.exists():
            try:
                if _find_reference_fasta(root, "hg19") or _find_reference_fasta(root, "hg38"):
                    marker.write_text("ok\n")
                else:
                    raise RuntimeError("No hg19/hg38 fasta found")
            except Exception:
                if not auto_download:
                    raise RuntimeError(
                        f"Missing Sei resources under {root}. Enable auto-download or install them there."
                    )
                tgz_url = ASSET_SOURCES["sei"]["resources_tar_gz"]
                tgz_path = root / "sei_framework_resources.tar.gz"
                if not tgz_path.exists():
                    _download(tgz_url, tgz_path)
                _untar_gz(tgz_path, root)
                marker.write_text("ok\n")

    hg19 = _find_reference_fasta(root, "hg19")
    hg38 = _find_reference_fasta(root, "hg38")
    if hg19 is None and hg38 is None:
        raise RuntimeError(f"Could not locate hg19 or hg38 FASTA under Sei resources root: {root}")
    return SeiResourceAssets(root=root, hg19_fa=hg19, hg38_fa=hg38, reference_fasta=None)
