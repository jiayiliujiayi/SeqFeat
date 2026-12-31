from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
from pathlib import Path
from typing import Any, Dict, Iterable, Optional

from .fimo_streaming import summarize_fimo_sig_hits_sparse


def _slug(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").lower() or "db"


def _alias_db(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").upper() or "DB"


def _safe_col_token(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_") or "NA"


def _norm_col(name: str) -> str:
    return str(name).strip().lstrip("#").strip().lower().replace(" ", "_").replace("-", "_")


def _read_fasta_ids(path: Path) -> list[str]:
    out: list[str] = []
    with Path(path).open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                out.append(line[1:].strip().split()[0])
    return out


def _discover_chunk_inputs(cdir: Path, chunk_prefix: str) -> tuple[Path, Optional[Path]]:
    cfg_path = cdir / f"{chunk_prefix}.slurm_config.json"
    if cfg_path.exists():
        raw = json.loads(cfg_path.read_text())
        p1 = Path(raw["input1"]) if raw.get("input1") else None
        p2 = Path(raw["input2"]) if raw.get("input2") else None
        if p1 is not None and p1.exists():
            return p1, p2 if p2 is not None and p2.exists() else None

    candidates1 = [
        cdir / f"{chunk_prefix}.input1.sanitized.fa",
        cdir / f"{chunk_prefix}.input1.fa",
        cdir / f"{chunk_prefix}.ref.sanitized.fa",
        cdir / f"{chunk_prefix}.ref.fa",
    ]
    p1 = next((p for p in candidates1 if p.exists()), None)
    if p1 is None:
        raise FileNotFoundError(f"Could not locate chunk input1 FASTA for {chunk_prefix} in {cdir}")

    candidates2 = [
        cdir / f"{chunk_prefix}.input2.sanitized.fa",
        cdir / f"{chunk_prefix}.input2.fa",
        cdir / f"{chunk_prefix}.alt.sanitized.fa",
        cdir / f"{chunk_prefix}.alt.fa",
    ]
    p2 = next((p for p in candidates2 if p.exists()), None)
    return p1, p2


def discover_fimo_source(cdir: Path, chunk_prefix: str, db: str, side: str) -> tuple[Optional[Path], str, bool]:
    """Return (source_path, source_kind, needs_db_filter)."""
    db_slug = _slug(db)
    cdir = Path(cdir)

    normalized = cdir / ".out" / "fimo" / chunk_prefix / f"fimo.{side}.tsv"
    if normalized.exists():
        return normalized, "normalized", True

    direct_candidates = [
        cdir / ".out" / "fimo" / chunk_prefix / f"{chunk_prefix}.{side}.{db_slug}" / "fimo.tsv",
        cdir / ".out" / "fimo" / chunk_prefix / f"{chunk_prefix}.{side}.{db_slug}" / "fimo.txt",
        cdir / ".out" / "fimo" / f"{chunk_prefix}.fimo" / f"{chunk_prefix}.fimo.{side}.{db_slug}" / "fimo.tsv",
        cdir / ".out" / "fimo" / f"{chunk_prefix}.fimo" / f"{chunk_prefix}.fimo.{side}.{db_slug}" / "fimo.txt",
    ]
    for candidate in direct_candidates:
        if candidate.exists():
            return candidate, "direct", False

    token_needles = [side.lower(), db_slug.lower()]
    for candidate in sorted(list(cdir.rglob("fimo.tsv")) + list(cdir.rglob("fimo.txt"))):
        candidate_s = str(candidate).lower()
        if all(x in candidate_s for x in token_needles):
            return candidate, "rglob", False

    return None, "missing", False


def _resolve_columns(fieldnames: Iterable[str]) -> Dict[str, str]:
    mapping: Dict[str, str] = {}
    for c in fieldnames:
        key = _norm_col(c)
        if key in {"pattern_name", "motif", "motif_name", "motif_id"} and "motif_id" not in mapping:
            mapping["motif_id"] = c
        elif key in {"motif_alt_id", "motif_alt", "alt_id"} and "motif_alt_id" not in mapping:
            mapping["motif_alt_id"] = c
        elif key in {"sequence_name", "sequence", "seq_id"} and "sequence_name" not in mapping:
            mapping["sequence_name"] = c
        elif key == "score" and "score" not in mapping:
            mapping["score"] = c
        elif key in {"q_value", "qvalue"} and "q-value" not in mapping:
            mapping["q-value"] = c
        elif key in {"motif_db", "motif_database", "database", "db", "source_db"} and "db" not in mapping:
            mapping["db"] = c
    return mapping


def stream_normalize_filter_fimo(
    source_path: Path,
    out_path: Path,
    *,
    db: str,
    needs_db_filter: bool,
) -> tuple[int, int]:
    """Normalize one FIMO source to the five-column summary schema using constant memory."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_name(out_path.name + ".tmp")

    n_in = 0
    n_out = 0
    db_slugs = {_slug(db), _slug(_alias_db(db))}

    with Path(source_path).open("r", encoding="utf-8", errors="replace", newline="") as src:
        reader = csv.DictReader(src, delimiter="\t")
        fieldnames = reader.fieldnames or []
        cols = _resolve_columns(fieldnames)
        required = {"motif_id", "sequence_name", "score", "q-value"}
        if not required.issubset(cols):
            missing = sorted(required.difference(cols))
            raise RuntimeError(f"FIMO source lacks required columns {missing}: {source_path}")

        with tmp_path.open("w", encoding="utf-8", newline="") as dst:
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            writer.writerow(["motif_id", "motif_alt_id", "sequence_name", "score", "q-value"])
            for row in reader:
                n_in += 1
                if needs_db_filter and "db" in cols:
                    if _slug(row.get(cols["db"], "")) not in db_slugs:
                        continue
                motif_id = row.get(cols["motif_id"], "")
                motif_alt = row.get(cols.get("motif_alt_id", cols["motif_id"]), "") or motif_id
                sequence_name = row.get(cols["sequence_name"], "")
                score = row.get(cols["score"], "")
                qvalue = row.get(cols["q-value"], "")
                writer.writerow([motif_id, motif_alt, sequence_name, score, qvalue])
                n_out += 1

    tmp_path.replace(out_path)
    return n_in, n_out


def _sig_path(outdir: Path, prefix: str, db: str, side: str, cid: int) -> Path:
    return outdir / ".out" / "fimo_sig_by_db" / f"{prefix}.fimo_{_alias_db(db)}_sig_hits_score.{side}.chunk_{cid:04d}.tsv"


def _raw_path(outdir: Path, prefix: str, db: str, side: str, cid: int) -> Path:
    return outdir / ".out" / "fimo_raw_by_db" / f"{prefix}.fimo_{_alias_db(db)}.{side}.chunk_{cid:04d}.tsv"



def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _cache_fingerprint(
    *, source, fasta, db, side, q_cutoff, expected_motifs
):
    return {
        "version": 1,
        "source_sha256": _file_sha256(source),
        "fasta_sha256": _file_sha256(fasta),
        "db": db,
        "side": side,
        "q_cutoff": q_cutoff,
        "expected_motifs": [list(x) for x in expected_motifs],
        "postprocessor_sha256": _file_sha256(Path(__file__)),
        "summarizer_sha256": _file_sha256(
            Path(__file__).with_name("fimo_streaming.py")
        ),
    }


def _read_cache_records(status_path: Path) -> dict:
    try:
        payload = json.loads(status_path.read_text())
        return {
            (r["db"], r["side"]): r
            for r in payload["results"]
            if r.get("status") in {"OK", "SKIP_EXISTING"}
        }
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return {}


def _valid_sig_cache(record, sig_path, fingerprint) -> bool:
    if not record or record.get("fingerprint") != fingerprint:
        return False
    try:
        return (
            sig_path.is_file()
            and sig_path.stat().st_size > 0
            and record.get("sig_sha256") == _file_sha256(sig_path)
        )
    except OSError:
        return False



def validate_manifest_chunk_cache(manifest_path: Path, chunk_id: int) -> bool:
    """Verify all expected FIMO-sig outputs without modifying files."""
    try:
        manifest = json.loads(Path(manifest_path).read_text())
        prefix = manifest["prefix"]
        mode = manifest["mode"]
        outdir = Path(manifest["outdir"])
        q_cutoff = float(manifest["fimo_q_cutoff"])
        motif_dbs = manifest["motif_dbs"]
        expected = manifest["expected_motifs_by_db"]

        chunk = next(
            ch for ch in manifest["chunks"]
            if int(ch["chunk_id"]) == int(chunk_id)
        )

        cdir = Path(chunk["dir"])
        chunk_prefix = f"{prefix}.fimo.chunk_{chunk_id:04d}"
        fa1, fa2 = _discover_chunk_inputs(cdir, chunk_prefix)

        status_path = (
            outdir / ".out" / "fimo_sig_by_db" / "status"
            / f"chunk_{chunk_id:04d}.json"
        )
        cached = _read_cache_records(status_path)

        sides = ["input1", "input2"] if mode == "paired" else ["input1"]

        if not motif_dbs:
            return False

        for db in motif_dbs:
            expected_motifs = [tuple(x) for x in expected[db]]

            for side in sides:
                fasta = fa1 if side == "input1" else fa2

                if fasta is None or not Path(fasta).is_file():
                    return False

                source, _, _ = discover_fimo_source(
                    cdir, chunk_prefix, db, side
                )

                if source is None:
                    return False

                fingerprint = _cache_fingerprint(
                    source=source,
                    fasta=fasta,
                    db=db,
                    side=side,
                    q_cutoff=q_cutoff,
                    expected_motifs=expected_motifs,
                )

                sig_path = _sig_path(
                    outdir, prefix, db, side, chunk_id
                )

                if not _valid_sig_cache(
                    cached.get((db, side)),
                    sig_path,
                    fingerprint,
                ):
                    return False

        return True

    except (OSError, ValueError, KeyError, TypeError,
            AttributeError, StopIteration, RuntimeError):
        return False


def process_manifest_chunk(manifest_path: Path, chunk_id: int) -> Dict[str, Any]:
    manifest = json.loads(Path(manifest_path).read_text())
    chunks = {int(x["chunk_id"]): x for x in manifest["chunks"]}
    if chunk_id not in chunks:
        raise IndexError(f"chunk_id={chunk_id} not present in manifest")

    ch = chunks[chunk_id]
    cdir = Path(ch["dir"])
    prefix = str(manifest["prefix"])
    mode = str(manifest["mode"])
    outdir = Path(manifest["outdir"])
    chunk_prefix = f"{prefix}.fimo.chunk_{chunk_id:04d}"
    q_cutoff = float(manifest["fimo_q_cutoff"])
    motif_dbs = list(manifest["motif_dbs"])
    expected = manifest["expected_motifs_by_db"]

    fa1, fa2 = _discover_chunk_inputs(cdir, chunk_prefix)
    seq_ids_by_side: Dict[str, list[str]] = {"input1": _read_fasta_ids(fa1)}
    if mode == "paired":
        if fa2 is None:
            raise FileNotFoundError(f"Missing paired input2 FASTA for {chunk_prefix}")
        seq_ids_by_side["input2"] = _read_fasta_ids(fa2)
        if len(seq_ids_by_side["input1"]) != len(seq_ids_by_side["input2"]):
            raise RuntimeError(f"Paired chunk row mismatch for {chunk_prefix}")

    status_dir = outdir / ".out" / "fimo_sig_by_db" / "status"
    status_path = status_dir / f"chunk_{chunk_id:04d}.json"
    cached = _read_cache_records(status_path)

    results: list[Dict[str, Any]] = []
    sides = ["input1", "input2"] if mode == "paired" else ["input1"]
    for db in motif_dbs:
        expected_motifs = [tuple(x) for x in expected.get(db, [])]
        for side in sides:
            sig_path = _sig_path(outdir, prefix, db, side, chunk_id)
            raw_path = _raw_path(outdir, prefix, db, side, chunk_id)
            source, source_kind, needs_db_filter = discover_fimo_source(cdir, chunk_prefix, db, side)

            if source is not None:
                fingerprint = _cache_fingerprint(
                    source=source,
                    fasta=fa1 if side == "input1" else fa2,
                    db=db,
                    side=side,
                    q_cutoff=q_cutoff,
                    expected_motifs=expected_motifs,
                )

                record = cached.get((db, side))
                if _valid_sig_cache(record, sig_path, fingerprint):
                    results.append({**record, "status": "SKIP_EXISTING"})
                    continue

                n_in, n_out = stream_normalize_filter_fimo(
                    source, raw_path, db=db, needs_db_filter=needs_db_filter
                )
                raw_for_summary: Optional[Path] = raw_path
                status = "OK"
            else:
                raise RuntimeError(
                    "Missing FIMO computational result: "
                    f"chunk={chunk_id:04d} db={db} side={side} "
                    f"directory={cdir}"
                )

            summarize_fimo_sig_hits_sparse(
                raw_fimo_db_tsv=raw_for_summary,
                out_sig_tsv=sig_path,
                db_alias=_alias_db(db),
                q_cutoff=q_cutoff,
                expected_motifs=expected_motifs,
                seq_ids=seq_ids_by_side[side],
                safe_col_token=_safe_col_token,
            )
            results.append({
                "db": db,
                "side": side,
                "status": status,
                "source_kind": source_kind,
                "source_path": str(source) if source else "",
                "raw_path": str(raw_path) if source else "",
                "sig_path": str(sig_path),
                "n_input_rows": n_in,
                "n_filtered_rows": n_out,
                "n_sequences": len(seq_ids_by_side[side]),
                "fingerprint": fingerprint,
                "sig_sha256": _file_sha256(sig_path),
            })

    status_dir = outdir / ".out" / "fimo_sig_by_db" / "status"
    status_dir.mkdir(parents=True, exist_ok=True)
    status_path = status_dir / f"chunk_{chunk_id:04d}.json"
    tmp = status_path.with_name(status_path.name + ".tmp")
    tmp.write_text(json.dumps({"chunk_id": chunk_id, "results": results}, indent=2) + "\n")
    tmp.replace(status_path)
    return {"chunk_id": chunk_id, "results": results}


def main(argv: Optional[list[str]] = None) -> int:
    p = argparse.ArgumentParser(description="SeqFeat per-chunk FIMO significant-hit postprocessor")
    p.add_argument("--manifest", required=True, type=Path)
    p.add_argument("--chunk-id", type=int, default=None)
    args = p.parse_args(argv)
    chunk_id = args.chunk_id
    if chunk_id is None:
        raw = os.environ.get("SLURM_ARRAY_TASK_ID")
        if raw is None:
            raise SystemExit("--chunk-id or SLURM_ARRAY_TASK_ID is required")
        chunk_id = int(raw)
    result = process_manifest_chunk(args.manifest, chunk_id)
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
