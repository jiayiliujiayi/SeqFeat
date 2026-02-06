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
from ..assets import ensure_motif_db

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


def _parse_fimo_tsv(p: Path) -> pd.DataFrame:
    if not p.exists() or p.stat().st_size == 0:
        return pd.DataFrame()
    return pd.read_csv(p, sep="\t", comment="#")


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
        if not ctx.fasta1:
            raise RuntimeError("FASTA input (fasta1) is required for FIMO but was not provided/found.")

        motif_dbs = _normalize_motif_db(getattr(ctx.config, "motif_db", None))
        if not motif_dbs:
            raise RuntimeError("--motif-db is required for feature fimo (e.g., --motif-db CIS_BP).")

        fimo_bin = os.environ.get("FIMO_BIN") or "fimo"
        if not shutil.which(fimo_bin) and not Path(fimo_bin).exists():
            raise RuntimeError("fimo not found in PATH (or FIMO_BIN). Install meme-suite or set FIMO_BIN.")

        species = getattr(ctx.config, "motif_species", "Homo_sapiens")
        for db in motif_dbs:
            _ = ensure_motif_db(
                db,
                ctx.config.asset_dir,
                auto_download=(not ctx.config.no_auto_download),
                cisbp_species=species,
            )

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        assert ctx.fasta1 is not None

        motif_dbs = _normalize_motif_db(getattr(ctx.config, "motif_db", None))
        species = getattr(ctx.config, "motif_species", "Homo_sapiens")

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

        raw_dfs: List[pd.DataFrame] = []

        for db in motif_dbs:
            db_slug = _slug(db)
            motif_path = ensure_motif_db(
                db,
                ctx.config.asset_dir,
                auto_download=(not ctx.config.no_auto_download),
                cisbp_species=species,
            )

            db_out = fimo_root / f"{ctx.config.prefix}.{db_slug}"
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
            log.info("Running FIMO (%s): %s", db, " ".join(cmd))
            subprocess.run(cmd, check=True)

            fimo_tsv = db_out / "fimo.tsv"
            if not fimo_tsv.exists():
                raise RuntimeError(f"Expected FIMO output not found: {fimo_tsv}")

            hits = _parse_fimo_tsv(fimo_tsv)
            if hits is None or hits.empty:
                for m in ["n_hits", "min_pvalue", "min_qvalue", "max_score"]:
                    outdf[f"fimo.{db_slug}.{m}"] = [0 if m == "n_hits" else float("nan")] * len(seq_ids)
                continue

            if "sequence_name" not in hits.columns:
                raise RuntimeError(f"FIMO output missing 'sequence_name' column: {fimo_tsv}")

            hits2 = hits.copy()
            hits2.insert(0, "motif_db", db)
            raw_dfs.append(hits2)

            grp = hits.groupby("sequence_name", sort=False)
            summaries: Dict[str, Dict[str, float]] = {}
            for sid, sub in grp:
                summaries[str(sid)] = _summarize_hits(sub)

            for m in ["n_hits", "min_pvalue", "min_qvalue", "max_score"]:
                col = f"fimo.{db_slug}.{m}"
                outdf[col] = [summaries.get(sid, {}).get(m, 0 if m == "n_hits" else float("nan")) for sid in seq_ids]

        raw_out = fimo_root / "fimo.tsv"
        if raw_dfs:
            pd.concat(raw_dfs, axis=0, ignore_index=True).to_csv(raw_out, sep="\t", index=False)
        else:
            pd.DataFrame().to_csv(raw_out, sep="\t", index=False)
        log.info("Wrote chunk raw FIMO hits: %s", raw_out)

        return outdf
