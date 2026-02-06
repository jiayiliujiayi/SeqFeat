from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

import pandas as pd

from .base import FeatureContext
from ..assets import ensure_motif_db

log = logging.getLogger("seqfeat.features.fimo")


def _slug(s: str) -> str:
    s = s.strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").lower() or "db"


def _parse_fimo_tsv(p: Path) -> pd.DataFrame:
    # FIMO outputs a comment header (#...) then a TSV with header line.
    # pandas can read with comment='#'
    return pd.read_csv(p, sep="\t", comment="#")


def _summarize_hits(df: pd.DataFrame) -> Dict[str, float]:
    # expected columns include: sequence_name, p-value, score, q-value
    out: Dict[str, float] = {}
    if df.empty:
        out["n_hits"] = 0
        out["min_pvalue"] = float("nan")
        out["min_qvalue"] = float("nan")
        out["max_score"] = float("nan")
        return out
    out["n_hits"] = int(df.shape[0])
    if "p-value" in df.columns:
        out["min_pvalue"] = float(df["p-value"].min())
    else:
        out["min_pvalue"] = float("nan")
    if "q-value" in df.columns:
        out["min_qvalue"] = float(df["q-value"].min())
    else:
        out["min_qvalue"] = float("nan")
    if "score" in df.columns:
        out["max_score"] = float(df["score"].max())
    else:
        out["max_score"] = float("nan")
    return out


@dataclass
class FimoFeature:
    name: str = "fimo"

    def check_deps(self, ctx: FeatureContext) -> None:
        if not ctx.fasta1:
            raise RuntimeError("FASTA input (fasta1) is required for FIMO but was not provided/found.")
        if not (ctx.config.motif_db and len(ctx.config.motif_db) > 0):
            raise RuntimeError("--motif-db is required for feature fimo (e.g., --motif-db CIS_BP).")
        fimo = os.environ.get("FIMO_BIN") or "fimo"
        if not shutil.which(fimo):
            # allow absolute path
            if not Path(fimo).exists():
                raise RuntimeError("fimo not found in PATH (or FIMO_BIN). Install meme-suite (conda) or set FIMO_BIN.")
        # Validate motif assets resolvable
        for db in ctx.config.motif_db:
            _ = ensure_motif_db(db, ctx.config.motif_species, ctx.config.asset_dir, auto_download=(not ctx.config.no_auto_download))

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        import shutil
        assert ctx.fasta1 is not None

        motif_dbs = ctx.config.motif_db or []
        if not motif_dbs:
            return pd.DataFrame({"seq_id": []})

        # Load sequences to know all ids (for outer merge)
        seq_ids: List[str] = []
        with open(ctx.fasta1, "r") as f:
            for line in f:
                if line.startswith(">"):
                    seq_ids.append(line[1:].split()[0])

        # Prepare outputs
        all_rows = {"seq_id": seq_ids}
        outdf = pd.DataFrame(all_rows)

        fimo_bin = os.environ.get("FIMO_BIN") or "fimo"

        # Directory for raw outputs inside this run/chunk
        run_out = Path(ctx.config.outdir) / ".out" / "fimo" / ctx.config.prefix
        run_out.mkdir(parents=True, exist_ok=True)

        raw_concat: List[pd.DataFrame] = []

        for db in motif_dbs:
            db_slug = _slug(db)
            motif_path = ensure_motif_db(
                db,
                ctx.config.motif_species,
                ctx.config.asset_dir,
                auto_download=(not ctx.config.no_auto_download),
            )

            db_out = run_out / f"{ctx.config.prefix}.{db_slug}"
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

            # add db column and keep for raw concat
            hits2 = hits.copy()
            hits2.insert(0, "motif_db", db)
            raw_concat.append(hits2)

            # summarize per sequence_name
            if "sequence_name" not in hits.columns:
                raise RuntimeError(f"FIMO output missing 'sequence_name' column: {fimo_tsv}")

            grp = hits.groupby("sequence_name", sort=False)
            summaries = {}
            for sid, sub in grp:
                summaries[sid] = _summarize_hits(sub)

            # fill into outdf
            metrics = ["n_hits", "min_pvalue", "min_qvalue", "max_score"]
            for m in metrics:
                col = f"fimo.{db_slug}.{m}"
                outdf[col] = [summaries.get(sid, {}).get(m, 0 if m=="n_hits" else float("nan")) for sid in seq_ids]

        # Write per-chunk raw concatenated hits with motif_db column (optional; pipeline will concatenate)
        if raw_concat:
            raw_df = pd.concat(raw_concat, axis=0, ignore_index=True)
            raw_out = run_out / "fimo.tsv"
            raw_df.to_csv(raw_out, sep="\t", index=False)
            log.info("Wrote chunk raw FIMO hits: %s", raw_out)

        return outdf
