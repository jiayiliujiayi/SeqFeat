from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List

import pandas as pd

from .base import FeatureContext
from ..assets import ensure_motif_db_multi

log = logging.getLogger("seqfeat.features.fimo")


def _slug(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").lower() or "db"


def _normalize_motif_db(motif_db) -> list[str]:
    """
    Accept motif_db as:
      - None
      - str (comma-separated)
      - list/tuple[str] (repeatable Typer option), each entry may itself contain commas
    Return: unique list preserving order.
    """
    if motif_db is None:
        return []
    toks: list[str] = []
    if isinstance(motif_db, str):
        toks = [p.strip() for p in motif_db.split(",") if p.strip()]
    else:
        for x in motif_db:
            if x is None:
                continue
            for p in str(x).split(","):
                p = p.strip()
                if p:
                    toks.append(p)
    seen = set()
    out: list[str] = []
    for t in toks:
        if t not in seen:
            seen.add(t)
            out.append(t)
    return out


def _resolve_fimo_db_specs(ctx: FeatureContext) -> list[tuple[str, Path]]:
    """
    Return a list of (db_label, db_path) pairs for FIMO.

    Priority:
      1. Use ctx.extra["motif_db_paths"] if pipeline already resolved them.
      2. Fall back to resolving from ctx.config.motif_db.

    db_label is used for output column naming / logging.
    db_path is the actual .meme file to run.
    """
    motif_dbs = _normalize_motif_db(getattr(ctx.config, "motif_db", None))
    if not motif_dbs:
        raise RuntimeError("--motif-db is required for feature fimo (e.g., --motif-db CIS_BP).")

    resolved_paths = None
    if ctx.extra and isinstance(ctx.extra, dict):
        resolved_paths = ctx.extra.get("motif_db_paths")

    if resolved_paths:
        resolved_paths = [Path(p) for p in resolved_paths]
    else:
        species = getattr(ctx.config, "motif_species", "Homo_sapiens")
        resolved_paths = ensure_motif_db_multi(
            ",".join(motif_dbs),
            ctx.config.asset_dir,
            auto_download=(not ctx.config.no_auto_download),
            cisbp_species=species,
        )

    if len(resolved_paths) != len(motif_dbs):
        raise RuntimeError(
            f"Resolved motif DB count mismatch: got {len(resolved_paths)} paths for "
            f"{len(motif_dbs)} requested motif DB entries."
        )

    out: list[tuple[str, Path]] = []
    for label, path in zip(motif_dbs, resolved_paths):
        out.append((label, Path(path)))
    return out


def _parse_fimo_tsv(path: Path) -> pd.DataFrame:
    """Parse FIMO output across MEME Suite versions.

    Newer MEME/FIMO versions may write fimo.tsv with columns like:
      motif_id, motif_alt_id, sequence_name

    Older MEME/FIMO versions may write fimo.txt with columns like:
      #pattern name, sequence name, p-value, q-value, matched sequence

    This parser normalizes both to the schema expected by SeqFeat.
    """
    path = Path(path)

    if not path.is_file():
        raise FileNotFoundError(f"Missing native FIMO output: {path}")

    if path.stat().st_size == 0:
        raise RuntimeError(f"Zero-byte native FIMO output: {path}")

    # Locate the first actual table header without loading the full file.
    header_line = None
    recognized_metadata = False

    with path.open("r", encoding="utf-8") as fh:
        for line_number, line in enumerate(fh):
            stripped = line.strip()
            if not stripped:
                continue

            lower = stripped.lower()

            if lower.startswith("# fimo (find individual motif occurrences)"):
                recognized_metadata = True

            if stripped.startswith("#"):
                if lower.startswith(
                    ("#pattern name\t", "#pattern_name\t", "#motif_id\t")
                ):
                    header_line = line_number
                    break
                continue

            header_line = line_number
            break

    if header_line is None:
        if recognized_metadata:
            return pd.DataFrame()
        raise RuntimeError(
            f"Native FIMO output contains neither a table nor recognized metadata: {path}"
        )

    # Read the header separately to preserve legacy commented headers.
    with path.open("r", encoding="utf-8") as fh:
        for _ in range(header_line):
            next(fh)
        header = next(fh).strip().lstrip("#").strip().split("\t")

        # The file handle now points to the first data row.
        # pandas reads directly from disk and ignores metadata comments.
        df = pd.read_csv(
            fh,
            sep="\t",
            header=None,
            names=header,
            comment="#",
            dtype=str,
            engine="c",
        )

    # Strip leading "#" and surrounding spaces from header names.
    df.columns = [str(c).strip().lstrip("#").strip() for c in df.columns]

    rename = {
        "pattern name": "motif_id",
        "pattern_name": "motif_id",
        "motif name": "motif_id",
        "motif_id": "motif_id",

        "motif alt id": "motif_alt_id",
        "motif_alt_id": "motif_alt_id",

        "sequence name": "sequence_name",
        "sequence_name": "sequence_name",

        "matched sequence": "matched_sequence",
        "matched_sequence": "matched_sequence",

        "p_value": "p-value",
        "pvalue": "p-value",

        "q_value": "q-value",
        "qvalue": "q-value",
    }

    df = df.rename(columns={c: rename.get(c, c) for c in df.columns})

    required = {"motif_id", "sequence_name", "score", "p-value", "q-value"}
    missing = required - set(df.columns)
    if missing:
        raise RuntimeError(
            f"Invalid native FIMO schema in {path}: missing {sorted(missing)}"
        )

    # Older FIMO files may not include motif_alt_id.
    # Use an empty alt ID so downstream code can still build stable labels.
    if "motif_alt_id" not in df.columns:
        insert_at = 1 if "motif_id" in df.columns else 0
        df.insert(insert_at, "motif_alt_id", "")

    for col in ["start", "stop", "score", "p-value", "q-value"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    return df

def _summarize_hits(df: pd.DataFrame) -> Dict[str, float]:
    out: Dict[str, float] = {}
    if df is None or df.empty:
        out["n_hits"] = 0
        out["min_pvalue"] = float("nan")
        out["min_qvalue"] = float("nan")
        out["max_score"] = float("nan")
        return out

    out["n_hits"] = int(df.shape[0])
    out["min_pvalue"] = float(df["p-value"].min()) if "p-value" in df.columns else float("nan")
    out["min_qvalue"] = float(df["q-value"].min()) if "q-value" in df.columns else float("nan")
    out["max_score"] = float(df["score"].max()) if "score" in df.columns else float("nan")
    return out


@dataclass
class FimoFeature:
    name: str = "fimo"

    def check_deps(self, ctx: FeatureContext) -> None:
        if not ctx.fasta1 and not (ctx.extra or {}).get("input_fasta_deferred", False):
            raise RuntimeError("FASTA input (fasta1) is required for FIMO but was not provided/found.")

        fimo_bin = os.environ.get("FIMO_BIN") or "fimo"
        if not shutil.which(fimo_bin) and not Path(fimo_bin).exists():
            raise RuntimeError("fimo not found in PATH (or FIMO_BIN). Install meme-suite or set FIMO_BIN.")

        db_specs = _resolve_fimo_db_specs(ctx)
        for db_label, db_path in db_specs:
            if not Path(db_path).exists():
                raise RuntimeError(f"Resolved motif DB does not exist: {db_path} (from {db_label})")

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        assert ctx.fasta1 is not None

        db_specs = _resolve_fimo_db_specs(ctx)

        seq_ids: List[str] = []
        with open(ctx.fasta1, "r") as f:
            for line in f:
                if line.startswith(">"):
                    seq_ids.append(line[1:].split()[0])

        outdf = pd.DataFrame({"seq_id": seq_ids})
        fimo_bin = os.environ.get("FIMO_BIN") or "fimo"

        fimo_root = None
        if ctx.extra and isinstance(ctx.extra, dict):
            fimo_root = ctx.extra.get("fimo_outdir")
        if not fimo_root:
            fimo_root = Path(ctx.config.outdir) / ".out" / "fimo" / ctx.config.prefix
        fimo_root = Path(fimo_root)
        fimo_root.mkdir(parents=True, exist_ok=True)

        input_tag = "input1"
        if ctx.extra and isinstance(ctx.extra, dict):
            input_tag = str(ctx.extra.get("input_tag", "input1"))

        raw_dfs: List[pd.DataFrame] = []

        for db_label, motif_path in db_specs:
            db_slug = _slug(db_label)

            db_out = fimo_root / f"{ctx.config.prefix}.{input_tag}.{db_slug}"
            db_out.mkdir(parents=True, exist_ok=True)

            cmd = [
                str(fimo_bin),
                "--oc",
                str(db_out),
                "--verbosity",
                "1",
                str(motif_path),
                str(ctx.fasta1),
            ]
            log.info("Running FIMO (%s -> %s, %s): %s", db_label, motif_path, input_tag, " ".join(cmd))
            subprocess.run(cmd, check=True)

            # MEME/FIMO output filename differs across MEME Suite versions.
            # Some versions write fimo.tsv; others write fimo.txt.
            fimo_candidates = [
                db_out / "fimo.tsv",
                db_out / "fimo.txt",
            ]
            fimo_tsv = next((x for x in fimo_candidates if x.exists()), None)

            if fimo_tsv is None:
                existing = sorted(x.name for x in db_out.iterdir()) if db_out.exists() else []
                raise RuntimeError(
                    "Expected FIMO output not found. Tried: "
                    + ", ".join(str(x) for x in fimo_candidates)
                    + f". Existing files in {db_out}: {existing}"
                )

            hits = _parse_fimo_tsv(fimo_tsv)
            if hits is None or hits.empty:
                for m in ["n_hits", "min_pvalue", "min_qvalue", "max_score"]:
                    outdf[f"fimo.{db_slug}.{m}"] = [0 if m == "n_hits" else float("nan")] * len(seq_ids)
                continue

            if "sequence_name" not in hits.columns:
                raise RuntimeError(f"FIMO output missing 'sequence_name' column: {fimo_tsv}")

            hits2 = hits.copy()
            hits2.insert(0, "motif_db", db_label)
            hits2.insert(1, "input_tag", input_tag)
            raw_dfs.append(hits2)

            grp = hits.groupby("sequence_name", sort=False)
            summaries: Dict[str, Dict[str, float]] = {}
            for sid, sub in grp:
                summaries[str(sid)] = _summarize_hits(sub)

            for m in ["n_hits", "min_pvalue", "min_qvalue", "max_score"]:
                col = f"fimo.{db_slug}.{m}"
                outdf[col] = [summaries.get(sid, {}).get(m, 0 if m == "n_hits" else float("nan")) for sid in seq_ids]

        raw_out = fimo_root / f"fimo.{input_tag}.tsv"
        if raw_dfs:
            pd.concat(raw_dfs, axis=0, ignore_index=True).to_csv(raw_out, sep="\t", index=False)
        else:
            pd.DataFrame(columns=[
                "motif_db", "input_tag", "motif_id", "motif_alt_id",
                "sequence_name", "start", "stop", "strand",
                "score", "p-value", "q-value", "matched_sequence",
            ]).to_csv(raw_out, sep="\t", index=False)
        log.info("Wrote chunk raw FIMO hits (%s): %s", input_tag, raw_out)

        return outdf