from __future__ import annotations

import json
import logging
import os
import random
import re
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from .assets import ensure_genome_fasta, ensure_motif_db_multi
from .features.base import FeatureContext
from .features.registry import resolve_features
from .input_reader import detect_format, read_bed, read_fasta, read_vcf_tsv
from .model_types import Config
from .normalize import bed_to_fasta, vcf_to_ref_alt_fastas
from .sanitize import sanitize_bed, sanitize_fasta, sanitize_vcf_tsv, write_id_map

log = logging.getLogger("seqfeat.pipeline")

# Default q-value cutoff for "significant" FIMO hits
FIMO_QVALUE_CUTOFF_DEFAULT = 0.05


# -----------------------------
# helpers: json + fasta writer
# -----------------------------
def _write_json(path: Path, obj: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, default=str))


def _write_run_plan(config: Config, extra: Dict[str, Any] | None = None) -> Path:
    plan = asdict(config)
    if extra:
        plan.update(extra)
    outdir = Path(config.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / f"{config.prefix}.run_plan.json"
    _write_json(out_path, plan)
    return out_path


def _write_fasta_records(out_fa: Path, records: Iterable[Any]) -> None:
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    with open(out_fa, "w") as f:
        for r in records:
            f.write(f">{r.name}\n")
            s = str(r.seq)
            for i in range(0, len(s), 60):
                f.write(s[i : i + 60] + "\n")


def _dnashape_eligible_from_fasta(records) -> bool:
    if not records:
        return False
    lens = {len(r.seq) for r in records}
    return len(lens) == 1


def _chunk_ranges(n: int, chunk_size: int) -> List[Tuple[int, int]]:
    if n <= 0:
        return []
    chunk_size = max(1, int(chunk_size))
    out: List[Tuple[int, int]] = []
    for start in range(0, n, chunk_size):
        end = min(n - 1, start + chunk_size - 1)
        out.append((start, end))
    return out


def _parse_seq_index(seq_id: str) -> int:
    try:
        if str(seq_id).startswith("seq"):
            return int(str(seq_id)[3:])
        return int(seq_id)
    except Exception:
        return 0


def _slug(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").lower() or "db"


def _alias_db(s: str) -> str:
    """Used in filenames/column labels: CIS_BP, ENCODE, etc."""
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").upper() or "DB"


def _safe_col_token(s: str) -> str:
    """Used for motif_id / motif_alt_id tokens in column names."""
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_") or "NA"


def _normalize_motif_db(motif_db) -> list[str]:
    """
    Accept motif_db as:
      - None
      - str (comma-separated)
      - list/tuple[str] (repeatable option), where each entry may itself contain commas
    Return unique list preserving order.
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


def _resolve_motif_db_paths(config: Config) -> Optional[list[Path]]:
    """
    Desired behaviour:
      - If motif DB exists under assets/motifs (or is given as a path): proceed
      - Else: download+extract (via assets.py), then proceed

    Implementation: ensure_motif_db_multi() already encapsulates:
      - local detection
      - download/extract when missing (unless no_auto_download)
    """
    motif_dbs = _normalize_motif_db(getattr(config, "motif_db", None))
    if not motif_dbs:
        return None
    motif_db_str = ",".join(motif_dbs)
    return ensure_motif_db_multi(
        motif_db_str,
        config.asset_dir,
        auto_download=(not config.no_auto_download),
        cisbp_species=getattr(config, "motif_species", "Homo_sapiens"),
    )

# -------------------------------
# helper to write top-level per-feature tables
# -------------------------------
def _write_top_level_feature_tables(outdir: Path, prefix: str, merged_features: pd.DataFrame) -> None:
    """
    Write convenience per-feature tables in outdir:
      - {prefix}_polyrun.tsv
      - {prefix}_gc.tsv
      - {prefix}_kmer.tsv
      - {prefix}_dnashape.tsv
    using columns from the final merged features matrix.
    """
    def _write_one(tag: str) -> None:
        cols = ["seq_id"] + [c for c in merged_features.columns if c.startswith(f"{tag}.")]
        if len(cols) <= 1:
            log.info("No %s.* columns found; skipping %s_%s.tsv", tag, prefix, tag)
            return

        df = merged_features.loc[:, cols].copy()

        if tag == "kmer":
            # Prefer to include k in filename (kmer.k is a scalar column)
            k = None
            if "kmer.k" in df.columns and len(df) > 0:
                try:
                    k = int(df["kmer.k"].iloc[0])
                except Exception:
                    k = None
            out_path = outdir / (f"{prefix}_kmer.k{k}.tsv" if k is not None else f"{prefix}_kmer.tsv")
        else:
            out_path = outdir / f"{prefix}_{tag}.tsv"

        df.to_csv(out_path, sep="\t", index=False)
        log.info("Wrote top-level %s table: %s", tag, out_path)

    _write_one("polyrun")
    _write_one("gc")
    _write_one("kmer")
    _write_one("dnashape")
    _write_one("deepbind")


# -----------------------------
# FIMO: concat per-DB raw across chunks (NO merged myrun.fimo.tsv)
# -----------------------------
def _concat_tsvs(out_tsv: Path, in_tsvs: list[Path]) -> None:
    """
    Concatenate TSVs with identical header.
    Keeps header from first file only. Skips leading comments ('#') in subsequent files.
    """
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if not in_tsvs:
        return

    with open(out_tsv, "w") as w:
        for i, p in enumerate(in_tsvs):
            if not p.exists():
                continue
            with open(p, "r") as r:
                if i == 0:
                    for line in r:
                        w.write(line)
                else:
                    header_skipped = False
                    for line in r:
                        if line.startswith("#"):
                            continue
                        if not header_skipped:
                            header_skipped = True
                            continue
                        w.write(line)


def _summarize_fimo_sig_hits_score(
    *,
    raw_fimo_db_tsv: Path,
    out_sig_tsv: Path,
    db_alias: str,
    q_cutoff: float,
) -> None:
    """
    Build a WIDE table (one row per seq_id) with:
      - fimo_n_<DB>_motif_id_<MID>_alt_id_<ALT>
      - fimo_score_<DB>_motif_id_<MID>_alt_id_<ALT>
    where "n" is count of significant hits (q-value <= q_cutoff),
    and "score" is mean(score) among those significant hits.

    Input raw FIMO columns expected (standard FIMO tsv):
      motif_id, motif_alt_id, sequence_name, score, q-value, ...
    """
    df = pd.read_csv(raw_fimo_db_tsv, sep="\t", engine="python")
    needed = {"motif_id", "motif_alt_id", "sequence_name", "score", "q-value"}
    missing = needed - set(df.columns)
    if missing:
        raise RuntimeError(f"Missing columns in {raw_fimo_db_tsv}: {sorted(missing)}")

    # Clean types
    df = df.copy()
    df["q-value"] = pd.to_numeric(df["q-value"], errors="coerce")
    df["score"] = pd.to_numeric(df["score"], errors="coerce")

    sig = df[(df["q-value"].notna()) & (df["q-value"] <= q_cutoff) & (df["score"].notna())].copy()
    if sig.empty:
        # Write minimal file with seq_id only
        out_sig_tsv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"seq_id": []}).to_csv(out_sig_tsv, sep="\t", index=False)
        return

    g = (
        sig.groupby(["sequence_name", "motif_id", "motif_alt_id"], sort=False)
        .agg(n_hits=("score", "size"), mean_score=("score", "mean"))
        .reset_index()
    )

    # Create a stable motif token
    g["motif_token"] = (
        "motif_id_" + g["motif_id"].map(_safe_col_token) + "_alt_id_" + g["motif_alt_id"].map(_safe_col_token)
    )

    # Pivot counts
    n_w = g.pivot(index="sequence_name", columns="motif_token", values="n_hits").fillna(0).astype(int)

    # Pivot mean scores (NaN for no hits, but by definition all pivot cols exist in g)
    s_w = (
    g.pivot(index="sequence_name", columns="motif_token", values="mean_score")
     .fillna(0.0)
     .astype(float)
)

    # Prefix columns with requested pattern
    n_w.columns = [f"fimo_n_{db_alias}_{c}" for c in n_w.columns]
    s_w.columns = [f"fimo_score_{db_alias}_{c}" for c in s_w.columns]

    wide = pd.concat([n_w, s_w], axis=1).reset_index().rename(columns={"sequence_name": "seq_id"})

    # Deterministic column order: seq_id, then sorted by motif_token within n then score
    cols = ["seq_id"] + sorted([c for c in wide.columns if c.startswith(f"fimo_n_{db_alias}_")]) + sorted(
        [c for c in wide.columns if c.startswith(f"fimo_score_{db_alias}_")]
    )
    wide = wide.loc[:, cols]

    out_sig_tsv.parent.mkdir(parents=True, exist_ok=True)
    wide.to_csv(out_sig_tsv, sep="\t", index=False)


# -----------------------------
# feature execution on a fasta
# -----------------------------
def _run_features_on_fasta(
    *,
    config: Config,
    fasta1: Optional[Path],
    fasta2: Optional[Path],
    dnashape_eligible: bool,
    dependency_errors: Dict[str, str],
    motif_db_paths: Optional[list[Path]],
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    feats = resolve_features(config.features)
    outdir = Path(config.outdir)

    # Base index table from fasta1 headers
    base_seq_ids: List[str] = []
    if fasta1 and fasta1.exists():
        with open(fasta1) as f:
            for line in f:
                if line.startswith(">"):
                    base_seq_ids.append(line[1:].strip().split()[0])
    base = pd.DataFrame({"seq_id": base_seq_ids})

    extra = {"dnashape_eligible": dnashape_eligible}
    if motif_db_paths is not None:
        extra["motif_db_paths"] = [str(p) for p in motif_db_paths]

    ctx = FeatureContext(
        config=config,
        fasta1=str(fasta1) if fasta1 else None,
        fasta2=str(fasta2) if fasta2 else None,
        extra=extra,
    )

    dep_failed = set(dependency_errors.keys())
    feature_meta: Dict[str, Any] = {"features": []}
    per_feature_tables: List[pd.DataFrame] = []

    for feat in feats:
        feat_name = getattr(feat, "name", feat.__class__.__name__)
        fm: Dict[str, Any] = {"name": feat_name, "status": "planned"}
        try:
            if feat_name in dep_failed:
                fm["status"] = "skipped"
                fm["reason"] = f"dependency_check_failed: {dependency_errors[feat_name]}"
                feature_meta["features"].append(fm)
                continue

            feat.check_deps(ctx)
            df = feat.compute(ctx)

            if df is None or len(df) == 0:
                fm["status"] = "ran"
                fm["note"] = "feature returned empty table"
                feature_meta["features"].append(fm)
                continue

            if "seq_id" not in df.columns:
                raise RuntimeError(f"Feature '{feat_name}' compute() must return column 'seq_id'.")
            if df["seq_id"].duplicated().any():
                raise RuntimeError(f"Feature '{feat_name}' returned duplicate seq_id rows.")

            feat_dir = outdir / ".out" / "features"
            feat_dir.mkdir(parents=True, exist_ok=True)
            table_path = feat_dir / f"{config.prefix}.{feat_name}.tsv"
            df.to_csv(table_path, sep="\t", index=False)

            fm["status"] = "ran"
            fm["table"] = str(table_path)
            feature_meta["features"].append(fm)

            # Avoid double-prefixing if a feature already returns namespaced columns
            rename: dict[str, str] = {}
            for c in df.columns:
                if c == "seq_id":
                    continue
                sc = str(c)
                if sc.startswith(f"{feat_name}."):
                    rename[c] = sc
                else:
                    rename[c] = f"{feat_name}.{sc}"
            per_feature_tables.append(df.rename(columns=rename))

        except Exception as e:
            fm["status"] = "failed"
            fm["error"] = str(e)
            feature_meta["features"].append(fm)
            if config.strict:
                raise
            log.warning("Feature '%s' failed: %s", feat_name, e)

    merged = base
    for df in per_feature_tables:
        merged = merged.merge(df, on="seq_id", how="left")

    merged["_seq_i"] = merged["seq_id"].map(_parse_seq_index)
    merged = merged.sort_values("_seq_i").drop(columns=["_seq_i"]).reset_index(drop=True)

    return merged, feature_meta


# -----------------------------
# outputs: features + categories (include sig tables)
# -----------------------------
def _build_features_and_categories(outdir: Path, prefix: str) -> None:
    """
    Write {prefix}.features_categories.tsv describing *sequence-level* columns
    that appear in:
      - {prefix}.features.tsv (authoritative final, already written from chunks)
      - {prefix}.fimo_summary.tsv (sequence-level)
      - {prefix}.fimo_*_sig_hits_score.tsv (sequence-level)

    Does NOT include hit-level columns from {prefix}.fimo_<DB>.tsv (raw FIMO hits).
    Does NOT rewrite {prefix}.features.tsv.
    """
    outdir = Path(outdir)

    features_path = outdir / f"{prefix}.features.tsv"
    if not features_path.exists():
        log.warning("No %s found; cannot build categories.", features_path)
        return

    # Categories / descriptions (lightweight + stable)
    FEATURE_CATEGORY = {
        "core": "core",
        "polyrun": "sequence_composition",
        "gc": "sequence_composition",
        "fimo": "motif_hits_summary",
        "fimo_sig": "motif_hits_sig",
        "fimo_sig_hit": "motif_hits_sig",
        "kmer": "sequence_composition",
        "dnashape": "dna_shape",
        "deepbind": "motif_models",
        
    }
    FEATURE_DESC = {
        "core": "Core identifier columns.",
        "polyrun": "Maximum homopolymer run lengths (polyA/polyT/polyC/polyG).",
        "gc": "GC content and related sequence composition metrics.",
        "fimo": "Motif scanning summary metrics (FIMO) per DB.",
        "fimo_sig": "Significant motif hit counts + mean scores per motif (q-value filtered).",
        "fimo_sig_hit": "Wide per-motif significant hit counts + mean scores (q-filtered).",
        "kmer": "k-mer counts (default 5-mers) across A/C/G/T windows.",
        "dnashape": "DNA shape features computed by DNAshapeR (per-position HelT/Roll/MGW/etc.; NA filled with 0).", 
        "deepbind": "DeepBind per-sequence binding model scores (one column per model ID).",
    }

    rows = []

    # 1) Always include seq_id
    rows.append(
        {
            "column": "seq_id",
            "feature": "core",
            "category": FEATURE_CATEGORY["core"],
            "level": "sequence",
            "description": "Sequence identifier (after sanitization).",
            "source_file": f"{prefix}.features.tsv",
        }
    )

    # 2) Include ALL columns that actually appear in final features.tsv (except seq_id)
    feat_cols = pd.read_csv(features_path, sep="\t", nrows=0, engine="python").columns.tolist()
    for c in feat_cols:
        if c == "seq_id":
            continue

        # Feature label heuristic based on column prefix
        # polyrun.max_polyA_len -> polyrun
        # fimo_*_... -> fimo (aliases)
        # fimo_n_<DB>_motif_id... -> fimo_sig
        feat = "unknown"
        if c.startswith("polyrun."):
            feat = "polyrun"
        elif c.startswith("gc."):
            feat = "gc"
        elif c.startswith("kmer."):
            feat = "kmer"
        elif c.startswith("dnashape."):
            feat = "dnashape"
        elif c.startswith("fimo_n_") or c.startswith("fimo_score_"):
            feat = "fimo_sig_hit"
        elif c.startswith("fimo_") or c.startswith("fimo."):
            feat = "fimo"
        elif c.startswith("deepbind."):
            feat = "deepbind"

        rows.append(
            {
                "column": c,
                "feature": feat,
                "category": FEATURE_CATEGORY.get(feat, "unknown"),
                "level": "sequence",
                "description": FEATURE_DESC.get(feat, ""),
                "source_file": f"{prefix}.features.tsv",
            }
        )

    cats = pd.DataFrame(rows).drop_duplicates(subset=["level", "column"], keep="first")
    out_cats = outdir / f"{prefix}.features_categories.tsv"
    cats.to_csv(out_cats, sep="\t", index=False)
    log.info("Wrote feature categories: %s", out_cats)



# -----------------------------
# main pipeline
# -----------------------------
def run_pipeline(config: Config) -> int:
    motif_dbs = _normalize_motif_db(getattr(config, "motif_db", None))

    random.seed(config.seed)
    np.random.seed(config.seed)
    log.info("Seed set to %d", config.seed)

    chunk_size = int(getattr(config, "chunk_size", 1000) or 1000)
    chunk_id = getattr(config, "chunk_id", None)
    executor = (getattr(config, "executor", "serial") or "serial").strip().lower()
    jobs = int(getattr(config, "jobs", 0) or 0)
    resume = bool(getattr(config, "resume", True))

    outdir = Path(config.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Motif DB resolution: detect in assets/motifs; else download+extract then proceed.
    motif_db_paths = _resolve_motif_db_paths(config)

    if not config.dummy and not config.input1:
        log.error("input1 is required unless --dummy")
        return 2

    fmt1 = detect_format(config.input1) if config.input1 else "fasta"
    fmt2 = detect_format(config.input2) if (config.mode == "paired" and config.input2) else None

    id_map_paths: Dict[str, str] = {}
    gate_extra: Dict[str, Any] = {"input_format_1": fmt1, "input_format_2": fmt2}

    rec1_s = None
    df1_s: Optional[pd.DataFrame] = None
    fasta1_path: Optional[Path] = None
    fasta2_path: Optional[Path] = None
    genome_fa: Optional[Path] = None
    dnashape_eligible: bool = True

    # ---- global sanitize (deterministic seq_id assignment) ----
    if fmt1 == "fasta":
        rec1 = read_fasta(config.input1)
        rec1_s, map1 = sanitize_fasta(rec1, config.outdir, config.prefix, config.sanitize)
        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            id_map_paths["input1"] = str(p)

        dnashape_eligible = _dnashape_eligible_from_fasta(rec1_s)
        if not dnashape_eligible:
            log.warning("FASTA (single) has mixed lengths; DNAshapeR will be skipped.")

        fasta1_path = outdir / f"{config.prefix}.input1.sanitized.fa"
        _write_fasta_records(fasta1_path, rec1_s)
        gate_extra["sanitized_fasta_1"] = str(fasta1_path)
        n_records = len(rec1_s)

    elif fmt1 == "bed":
        if not config.genome:
            log.error("--genome is required for BED input")
            return 2
        df1 = read_bed(config.input1)
        df1_s, map1, had_name = sanitize_bed(df1, config.outdir, config.prefix, config.sanitize)
        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            id_map_paths["input1"] = str(p)
        gate_extra["bed_name_existed"] = bool(had_name)

        genome_fa = ensure_genome_fasta(config.genome, config.asset_dir, auto_download=(not config.no_auto_download))
        dnashape_eligible = True
        n_records = int(df1_s.shape[0])

    elif fmt1 == "vcf_tsv":
        if config.mode == "paired":
            log.info("VCF TSV input detected: ignoring --mode paired; emits ref+alt from input1.")
        if config.input2 is not None:
            log.error("VCF TSV does not accept --input2.")
            return 2
        if not config.genome:
            log.error("--genome is required for VCF TSV input")
            return 2

        df1 = read_vcf_tsv(config.input1)
        df1_s, map1, had_id = sanitize_vcf_tsv(df1, config.outdir, config.prefix, config.sanitize)
        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            id_map_paths["input1"] = str(p)
        gate_extra["vcf_name_existed"] = bool(had_id)

        genome_fa = ensure_genome_fasta(config.genome, config.asset_dir, auto_download=(not config.no_auto_download))
        n_records = int(df1_s.shape[0])
        dnashape_eligible = True

    else:
        log.error("Unsupported input1 format: %s", fmt1)
        return 2

    if config.mode == "paired" and fmt1 in ("fasta", "bed"):
        log.error("Paired mode chunking is planned (P1). Not implemented in this pipeline.")
        return 2

    # ---- chunk plan ----
    ranges = _chunk_ranges(n_records, chunk_size)
    n_chunks = len(ranges)
    chunks_root = outdir / ".out" / "chunks" / config.prefix
    chunks_root.mkdir(parents=True, exist_ok=True)

    chunks = []
    for cid, (s, e) in enumerate(ranges):
        cdir = chunks_root / f"chunk_{cid:04d}"
        chunks.append({"chunk_id": cid, "row_start": s, "row_end": e, "dir": str(cdir), "status": "planned"})

    # ---- dependency checks (global) ----
    resolved_features: List[str] = []
    dependency_errors: Dict[str, str] = {}

    try:
        feats = resolve_features(config.features)
        ctx_dep = FeatureContext(
            config=config,
            fasta1=str(fasta1_path) if fasta1_path else None,
            fasta2=str(fasta2_path) if fasta2_path else None,
            extra={
                "dnashape_eligible": dnashape_eligible,
                "motif_db_paths": [str(p) for p in motif_db_paths] if motif_db_paths else None,
            },
        )

        for feat in feats:
            feat_name = getattr(feat, "name", feat.__class__.__name__)
            resolved_features.append(feat_name)
            try:
                feat.check_deps(ctx_dep)
            except Exception as e:
                dependency_errors[feat_name] = str(e)
                if config.strict:
                    raise
                log.warning("Dependency check failed for feature '%s' (will be skipped): %s", feat_name, e)

    except Exception as e:
        log.error("Feature dependency check failed: %s", e)
        return 2

    # ---- write plan always ----
    extra_plan = dict(gate_extra)
    extra_plan.update(
        {
            "sanitized_id_maps": id_map_paths,
            "normalized_fasta_1": str(fasta1_path) if fasta1_path else None,
            "normalized_fasta_2": str(fasta2_path) if fasta2_path else None,
            "dnashape_eligible": dnashape_eligible,
            "resolved_features": resolved_features,
            "dependency_errors": dependency_errors,
            "motif_db_resolved_paths": [str(p) for p in motif_db_paths] if motif_db_paths else None,
            "chunking": {
                "enabled": True,
                "chunk_size": chunk_size,
                "n_records": n_records,
                "n_chunks": n_chunks,
                "executor": executor,
                "jobs": jobs,
                "resume": resume,
            },
            "chunks": chunks,
            "fimo_sig_qvalue_cutoff": float(getattr(config, "fimo_q_cutoff", FIMO_QVALUE_CUTOFF_DEFAULT)),
        }
    )
    plan_path = _write_run_plan(config, extra=extra_plan)
    log.info("Wrote run plan: %s", plan_path)

    if config.dryrun:
        return 0

    # ---- chunk execution ----
    def done_marker(cdir: Path) -> Path:
        return cdir / "DONE"

    def run_one_chunk(cid: int) -> Path:
        s, e = ranges[cid]
        cdir = Path(chunks[cid]["dir"])
        cdir.mkdir(parents=True, exist_ok=True)

        if resume and done_marker(cdir).exists():
            log.info("Chunk %04d already done; skipping (resume).", cid)
            return cdir

        chunk_prefix = f"{config.prefix}.chunk_{cid:04d}"
        c_fa1: Optional[Path] = None
        c_fa2: Optional[Path] = None
        dn_ok = dnashape_eligible

        if fmt1 == "fasta":
            assert rec1_s is not None
            sub = rec1_s[s : e + 1]
            c_fa1 = cdir / f"{chunk_prefix}.input1.sanitized.fa"
            _write_fasta_records(c_fa1, sub)
            dn_ok = _dnashape_eligible_from_fasta(sub)

        elif fmt1 == "bed":
            assert df1_s is not None and genome_fa is not None
            subdf = df1_s.iloc[s : e + 1].copy()
            c_fa1, bed_stats = bed_to_fasta(subdf, genome_fa, cdir, chunk_prefix, tag="input1")
            dn_ok = True
            _write_json(cdir / "bed_stats.json", bed_stats)

        elif fmt1 == "vcf_tsv":
            assert df1_s is not None and genome_fa is not None
            subdf = df1_s.iloc[s : e + 1].copy()
            ref_fa, alt_fa, dn_ok, vcf_stats = vcf_to_ref_alt_fastas(
                subdf, genome_fa, cdir, chunk_prefix, flank=config.flank, indel_policy=config.indel_policy
            )
            c_fa1, c_fa2 = ref_fa, alt_fa
            _write_json(cdir / "vcf_stats.json", vcf_stats)
        else:
            raise RuntimeError(f"Unsupported format: {fmt1}")

        # Use an effective per-chunk config (Config is frozen; do not mutate in-place)
        chunk_cfg = replace(config, outdir=Path(cdir), prefix=chunk_prefix)

        feats_df, feat_meta = _run_features_on_fasta(
            config=chunk_cfg,
            fasta1=c_fa1,
            fasta2=c_fa2,
            dnashape_eligible=dn_ok,
            dependency_errors=dependency_errors,
            motif_db_paths=motif_db_paths,
        )
        chunk_feat_path = cdir / f"{chunk_prefix}.features.tsv"
        feats_df.to_csv(chunk_feat_path, sep="\t", index=False)
        _write_json(cdir / f"{chunk_prefix}.feature_meta.json", feat_meta)
        done_marker(cdir).write_text("done\n")
        return cdir

    # If single chunk requested
    if chunk_id is not None:
        cid = int(chunk_id)
        if cid < 0 or cid >= n_chunks:
            log.error("--chunk-id %s out of range (0..%d)", cid, n_chunks - 1)
            return 2
        run_one_chunk(cid)
        return 0

    # executor dispatch
    if executor == "local":
        from concurrent.futures import ThreadPoolExecutor, as_completed

        if jobs <= 0:
            jobs = min(8, os.cpu_count() or 1)

        try:
            with ThreadPoolExecutor(max_workers=jobs) as ex:
                futs = {ex.submit(run_one_chunk, cid): cid for cid in range(n_chunks)}
                for fut in as_completed(futs):
                    _ = fut.result()
        except Exception as e:
            log.warning("Local parallel execution failed (%s). Falling back to serial.", e)
            for cid in range(n_chunks):
                run_one_chunk(cid)
    elif executor == "slurm":
        # keep existing slurm helper in your original file if you want; omitted here for brevity
        log.error("executor=slurm helper not included in this version. Use serial/local for now.")
        return 2
    else:
        for cid in range(n_chunks):
            run_one_chunk(cid)

    # ---- Merge per-chunk feature tables into out/{prefix}.features.tsv (intermediate) ----
    all_paths: List[Path] = []
    for cid in range(n_chunks):
        cdir = Path(chunks[cid]["dir"])
        chunk_prefix = f"{config.prefix}.chunk_{cid:04d}"
        p = cdir / f"{chunk_prefix}.features.tsv"
        if p.exists():
            all_paths.append(p)

    merged_features: Optional[pd.DataFrame] = None
    if all_paths:
        dfs = [pd.read_csv(p, sep="\t", engine="python") for p in all_paths]
        merged_features = pd.concat(dfs, axis=0, ignore_index=True)
        merged_features["_seq_i"] = merged_features["seq_id"].map(_parse_seq_index)
        merged_features = (
            merged_features.sort_values("_seq_i").drop(columns=["_seq_i"]).reset_index(drop=True)
        )

        out_feat = outdir / f"{config.prefix}.features.tsv"
        merged_features.to_csv(out_feat, sep="\t", index=False)
        log.info("Wrote merged features: %s", out_feat)

    # ---- FIMO summary: write WITHOUT redundant duplicate columns ----
    # We will output ALIASES ONLY in {prefix}.fimo_summary.tsv
    if merged_features is not None:
        # canonical db-qualified columns should exist: fimo.cis_bp.n_hits, ...
        fimo_cols = ["seq_id"] + [c for c in merged_features.columns if c.startswith("fimo.")]
        if len(fimo_cols) > 1:
            df_sum = merged_features.loc[:, fimo_cols].copy()

            # Rename canonical -> alias (no duplication)
            rename_map = {}
            for db in motif_dbs:
                db_slug = _slug(db)
                db_alias = _alias_db(db)
                for metric in ["n_hits", "min_pvalue", "min_qvalue", "max_score"]:
                    canonical = f"fimo.{db_slug}.{metric}"
                    alias = f"fimo_{db_alias}_{metric}"
                    if canonical in df_sum.columns:
                        rename_map[canonical] = alias

            df_sum = df_sum.rename(columns=rename_map)

            out_fimo_sum = outdir / f"{config.prefix}.fimo_summary.tsv"
            df_sum.to_csv(out_fimo_sum, sep="\t", index=False)
            log.info("Wrote FIMO summary (aliases only): %s", out_fimo_sum)

    # ---- FIMO raw outputs: DO NOT create {prefix}.fimo.tsv ----
    # Instead, create per-DB concatenated raw files:
    #   {prefix}.fimo_CIS_BP.tsv, {prefix}.fimo_ENCODE.tsv, ...
    # Then create per-DB sig hits+score wide tables:
    #   {prefix}.fimo_CIS_BP_sig_hits_score.tsv, {prefix}.fimo_ENCODE_sig_hits_score.tsv
    per_db_raw_out: Dict[str, Path] = {}
    per_db_sig_out: Dict[str, Path] = {}


    if "fimo" in [f.lower() for f in resolved_features] and motif_dbs:
        # Collect per-chunk per-DB raw FIMO paths
        per_db_chunk_raw: Dict[str, List[Path]] = {db: [] for db in motif_dbs}

        for cid in range(n_chunks):
            cdir = Path(chunks[cid]["dir"])
            chunk_prefix = f"{config.prefix}.chunk_{cid:04d}"

            # FimoFeature writes:
            #   <chunk_outdir>/.out/fimo/<chunk_prefix>/<chunk_prefix>.<db_slug>/fimo.tsv
            for db in motif_dbs:
                db_slug = _slug(db)
                raw = cdir / ".out" / "fimo" / chunk_prefix / f"{chunk_prefix}.{db_slug}" / "fimo.tsv"
                if raw.exists():
                    per_db_chunk_raw[db].append(raw)

        # Concatenate per DB into top-level out/
        for db in motif_dbs:
            db_alias = _alias_db(db)
            out_db_raw = outdir / f"{config.prefix}.fimo_{db_alias}.tsv"
            raw_list = per_db_chunk_raw.get(db, [])
            if raw_list:
                _concat_tsvs(out_db_raw, raw_list)
                log.info("Wrote per-DB FIMO raw TSV: %s", out_db_raw)
                per_db_raw_out[db] = out_db_raw
            else:
                log.warning("No raw FIMO TSVs found for motif DB '%s' (db_slug=%s).", db, _slug(db))

        # Summarize significant motif hits + mean scores (per DB)
        q_cutoff = float(getattr(config, "fimo_q_cutoff", FIMO_QVALUE_CUTOFF_DEFAULT))
        for db, raw_path in per_db_raw_out.items():
            db_alias = _alias_db(db)
            out_sig = outdir / f"{config.prefix}.fimo_{db_alias}_sig_hits_score.tsv"
            _summarize_fimo_sig_hits_score(
                raw_fimo_db_tsv=raw_path,
                out_sig_tsv=out_sig,
                db_alias=db_alias,
                q_cutoff=q_cutoff,
            )
            log.info("Wrote per-DB FIMO significant hit summary: %s", out_sig)
            per_db_sig_out[db] = out_sig
        
    # Merge per-DB sig tables into merged_features and overwrite final features.tsv
    if merged_features is not None and per_db_sig_out:
        for _, sig_path in per_db_sig_out.items():
            if sig_path.exists():
                sig_df = pd.read_csv(sig_path, sep="\t", engine="python")
                if "seq_id" in sig_df.columns:
                    merged_features = merged_features.merge(sig_df, on="seq_id", how="left")
    if merged_features is not None:
        _write_top_level_feature_tables(outdir, config.prefix, merged_features)
    
    out_feat = outdir / f"{config.prefix}.features.tsv"
    merged_features.to_csv(out_feat, sep="\t", index=False)
    log.info("Wrote final features (incl. FIMO sig tables): %s", out_feat)
    

    # ---- Final combined outputs: features.tsv should include sig tables too ----
    # Easiest + robust: rebuild features.tsv by merging all seq-level tables in outdir.
    _build_features_and_categories(outdir, config.prefix)

    return 0
