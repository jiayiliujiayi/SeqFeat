from __future__ import annotations

import json
import logging
import os
import random
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from .assets import ensure_genome_fasta, ensure_motif_db
from .features.base import FeatureContext
from .features.registry import resolve_features
from .input_reader import detect_format, read_bed, read_fasta, read_vcf_tsv
from .normalize import bed_to_fasta, vcf_to_ref_alt_fastas
from .sanitize import sanitize_bed, sanitize_fasta, sanitize_vcf_tsv, write_id_map
from .model_types import Config

log = logging.getLogger("seqfeat.pipeline")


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
    """Write FASTA from records with attributes: name, seq."""
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    with open(out_fa, "w") as f:
        for r in records:
            f.write(f">{r.name}\n")
            s = str(r.seq)
            for i in range(0, len(s), 60):
                f.write(s[i : i + 60] + "\n")




def _concat_fimo_tsvs(out_tsv: Path, in_tsvs: list[Path]) -> None:
    """
    Concatenate chunk-level FIMO outputs into a single TSV.

    Keeps header/comment lines from the first file only. Subsequent files skip
    leading comment lines and the first non-comment line (header).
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
def _dnashape_eligible_from_fasta(records) -> bool:
    if not records:
        return False
    lens = {len(r.seq) for r in records}
    return len(lens) == 1


def _chunk_ranges(n: int, chunk_size: int) -> List[Tuple[int, int]]:
    if n <= 0:
        return []
    chunk_size = max(1, int(chunk_size))
    out = []
    for start in range(0, n, chunk_size):
        end = min(n - 1, start + chunk_size - 1)
        out.append((start, end))
    return out


def _parse_seq_index(seq_id: str) -> int:
    try:
        if seq_id.startswith("seq"):
            return int(seq_id[3:])
        return int(seq_id)
    except Exception:
        return 0


def _resolve_motif_db_pathss(config: Config) -> Optional[list[Path]]:
    """
    Resolve motif database(s) for FIMO.

    Accepts config.motif_db as:
      - None
      - "CIS_BP" / "ENCODE"
      - "CIS_BP,ENCODE"
      - ["CIS_BP", "ENCODE"] (Typer repeatable option)
      - direct filesystem path(s)

    Uses assets.ensure_motif_db_multi to auto-download into {asset_dir}/motifs when needed.

    Returns:
      - None if motif_db not provided
      - list[Path] of local .meme files otherwise
    """
    m = getattr(config, "motif_db", None)
    if not m:
        return None

    # Normalize list/str into a comma-separated string for ensure_motif_db_multi
    if isinstance(m, str):
        m_str = m
    else:
        parts: list[str] = []
        for x in m:
            if x is None:
                continue
            parts.extend([p.strip() for p in str(x).split(",") if p.strip()])
        m_str = ",".join(parts)

    # De-duplicate while preserving order
    toks: list[str] = []
    seen: set[str] = set()
    for t in [p.strip() for p in str(m_str).split(",") if p.strip()]:
        if t not in seen:
            seen.add(t)
            toks.append(t)
    m_str = ",".join(toks)

    from .assets import ensure_motif_db_multi

    return ensure_motif_db_multi(
        m_str,
        config.asset_dir,
        auto_download=(not config.no_auto_download),
        cisbp_species=getattr(config, "motif_species", "Homo_sapiens"),
    )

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
    motif_db_paths: Optional[Path],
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
        extra["motif_db"] = str(motif_db_paths[0])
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

            rename = {c: f"{feat_name}.{c}" for c in df.columns if c != "seq_id"}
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
# main pipeline: chunking + executors
# -----------------------------

def _build_features_and_categories(outdir: Path, prefix: str) -> None:
    """
    Build canonical outputs in {outdir}:

      1) {prefix}.features.tsv
         - sequence-level wide table (1 row per seq_id)
         - merged from all {prefix}*.tsv tables that contain 'seq_id'
         - excludes id maps and other bookkeeping tables

      2) {prefix}.features_categories.tsv
         - data dictionary for BOTH:
             - sequence-level columns (level='sequence')
             - hit-level columns from {prefix}.fimo.tsv (level='hit'), if present
         - hit-level tables are NOT merged into {prefix}.features.tsv.

    Notes
    - This function is safe to call multiple times; it overwrites the two outputs.
    """
    import pandas as pd

    outdir = Path(outdir)

    def _is_bookkeeping(p: Path) -> bool:
        n = p.name
        # id maps are seq_id-based but should not be merged into features
        if ".id_map." in n:
            return True
        if n.endswith(".run_plan.json"):
            return True
        if n in {f"{prefix}.features.tsv", f"{prefix}.features_categories.tsv"}:
            return True
        return False

    seq_tables: list[Path] = []
    for p in sorted(outdir.glob(f"{prefix}*.tsv")):
        if _is_bookkeeping(p):
            continue
        # header-only read; force python engine to avoid any regex-sep warnings
        cols = pd.read_csv(p, sep="\t", nrows=0, engine="python").columns.tolist()
        if "seq_id" in cols:
            seq_tables.append(p)

    if not seq_tables:
        log.info("No seq_id tables found for combined features build (prefix=%s).", prefix)
        return

    merged = None
    for p in seq_tables:
        df = pd.read_csv(p, sep="\t", engine="python")
        if merged is not None:
            dup = set(merged.columns).intersection(df.columns) - {"seq_id"}
            if dup:
                df = df.drop(columns=sorted(list(dup)))
        merged = df if merged is None else merged.merge(df, on="seq_id", how="outer")
    assert merged is not None

    def _seq_i(x) -> int:
        s = str(x)
        if s.startswith("seq"):
            try:
                return int(s[3:])
            except Exception:
                return 10**18
        return 10**18

    merged["_seq_i"] = merged["seq_id"].map(_seq_i)
    merged = merged.sort_values("_seq_i").drop(columns=["_seq_i"]).reset_index(drop=True)

    out_features = outdir / f"{prefix}.features.tsv"
    merged.to_csv(out_features, sep="\t", index=False)
    log.info("Wrote combined features: %s", out_features)

    FEATURE_CATEGORY = {
        "fimo": "motif_hits",
        "polyrun": "sequence_composition",
        "fimo_raw": "motif_hits_raw",
    }
    FEATURE_DESC = {
        "fimo": "Motif scanning summaries (MEME Suite FIMO).",
        "polyrun": "Maximum homopolymer run lengths (polyA/polyT/polyC/polyG).",
        "fimo_raw": "Raw FIMO hit table (concatenated across chunks).",
    }

    rows = [
        {
            "column": "seq_id",
            "feature": "core",
            "category": "core",
            "level": "sequence",
            "description": "Sequence identifier (after sanitization).",
            "source_file": "",
        }
    ]

    # sequence-level columns
    for p in seq_tables:
        cols = pd.read_csv(p, sep="\t", nrows=0, engine="python").columns.tolist()
        feat = p.name.removeprefix(prefix + ".").removesuffix(".tsv")
        if feat.endswith("_summary"):
            feat = feat[: -len("_summary")]
        feat = feat.split(".")[0].split("_")[0]

        for c in cols:
            if c == "seq_id":
                continue
            feat_use = feat
            if "." in c:
                pref = c.split(".", 1)[0]
                if pref in FEATURE_CATEGORY:
                    feat_use = pref

            rows.append(
                {
                    "column": c,
                    "feature": feat_use,
                    "category": FEATURE_CATEGORY.get(feat_use, "unknown"),
                    "level": "sequence",
                    "description": FEATURE_DESC.get(feat_use, ""),
                    "source_file": p.name,
                }
            )

    # hit-level raw fimo columns (if present)
    fimo_raw = outdir / f"{prefix}.fimo.tsv"
    if fimo_raw.exists():
        cols = pd.read_csv(fimo_raw, sep="\t", nrows=0, engine="python").columns.tolist()
        for c in cols:
            rows.append(
                {
                    "column": c,
                    "feature": "fimo_raw",
                    "category": FEATURE_CATEGORY["fimo_raw"],
                    "level": "hit",
                    "description": FEATURE_DESC["fimo_raw"],
                    "source_file": fimo_raw.name,
                }
            )

    cats = pd.DataFrame(rows).drop_duplicates(subset=["level", "column"], keep="first")
    out_cats = outdir / f"{prefix}.features_categories.tsv"
    cats.to_csv(out_cats, sep="\t", index=False)
    log.info("Wrote feature categories: %s", out_cats)

def _normalize_motif_db(motif_db) -> list[str]:
    """
    Accept motif_db as:
      - None
      - str (comma-separated)
      - list/tuple[str] (repeatable options), where each entry may itself contain commas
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

def run_pipeline(config: Config) -> int:
    motif_dbs = _normalize_motif_db(getattr(config, 'motif_db', None))
    random.seed(config.seed)
    np.random.seed(config.seed)
    log.info("Seed set to %d", config.seed)

    chunk_size = int(getattr(config, "chunk_size", 1000) or 1000)
    chunk_id = getattr(config, "chunk_id", None)
    executor = (getattr(config, "executor", "serial") or "serial").strip().lower()
    jobs = int(getattr(config, "jobs", 0) or 0)
    resume = bool(getattr(config, "resume", True))

    # Resolve motif DB (keyword -> assets/motifs/*.meme)
    try:
        motif_db_paths = _resolve_motif_db_pathss(config)
    except Exception as e:
        log.error("Motif DB resolution failed: %s", e)
        return 2

    if not config.dummy and not config.input1:
        log.error("input1 is required unless --dummy")
        return 2

    fmt1 = detect_format(config.input1) if config.input1 else "fasta"
    fmt2 = detect_format(config.input2) if (config.mode == "paired" and config.input2) else None

    outdir = Path(config.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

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
        dnashape_eligible = True  # per-chunk may vary

    else:
        log.error("Unsupported input1 format: %s", fmt1)
        return 2

    # Paired mode not implemented here (P1)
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

    # ---- build representative FASTA(s) for dependency checks (BED/VCF) ----
    # Some features (e.g., FIMO) require fasta1 to exist during check_deps(). For BED/VCF, the
    # normalized FASTA(s) are usually created per-chunk, so we materialize a tiny "depcheck" FASTA
    # from the first record/variant to enable robust dependency checks even in --dryrun.
    dep_fasta1: Optional[Path] = fasta1_path
    dep_fasta2: Optional[Path] = fasta2_path
    dep_dnashape: bool = dnashape_eligible

    try:
        dep_dir = outdir / ".out" / "depcheck"
        dep_dir.mkdir(parents=True, exist_ok=True)

        if fmt1 == "bed" and df1_s is not None and genome_fa is not None:
            subdf = df1_s.iloc[:1].copy()
            dep_fasta1, bed_stats = bed_to_fasta(
                subdf, genome_fa, dep_dir, f"{config.prefix}.depcheck", tag="input1"
            )
            dep_dnashape = True

        elif fmt1 == "vcf_tsv" and df1_s is not None and genome_fa is not None:
            subdf = df1_s.iloc[:1].copy()
            dep_ref, dep_alt, dep_ok, vcf_stats = vcf_to_ref_alt_fastas(
                subdf,
                genome_fa,
                dep_dir,
                f"{config.prefix}.depcheck",
                flank=config.flank,
                indel_policy=config.indel_policy,
            )
            dep_fasta1, dep_fasta2, dep_dnashape = dep_ref, dep_alt, dep_ok

    except Exception as e:
        log.warning("Could not prepare depcheck FASTA(s): %s", e)
        if config.strict:
            return 2

    # ---- dependency checks (global) ----
    resolved_features: List[str] = []
    dependency_errors: Dict[str, str] = {}

    try:
        feats = resolve_features(config.features)
        ctx_dep = FeatureContext(
            config=config,
            fasta1=str(dep_fasta1) if dep_fasta1 else None,
            fasta2=str(dep_fasta2) if dep_fasta2 else None,
            extra={
                "dnashape_eligible": dep_dnashape,
                "motif_db": str(motif_db_paths) if motif_db_paths else None,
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
            "motif_db_resolved": str(motif_db_paths) if motif_db_paths else None,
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

        # Temporarily route outputs into chunk directory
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
    if executor == "slurm":
        submit_dir = outdir / ".out" / "submit"
        submit_dir.mkdir(parents=True, exist_ok=True)
        submit_path = submit_dir / f"submit_{config.prefix}_chunks.sh"

        # Best-effort command line base; user may edit.
        cmd = f"seqfeat run --input1 {config.input1} --outdir {config.outdir} --prefix {config.prefix} --chunk-size {chunk_size}"
        if config.genome:
            cmd += f" --genome {config.genome}"
        if config.features:
            cmd += " --features " + " ".join(config.features)
        if getattr(config, "motif_db", None):
            cmd += f" --motif-db {config.motif_db}"
        cmd += " --strict" if config.strict else " --no-strict"
        if config.no_auto_download:
            cmd += " --no-auto-download"

        submit_path.write_text(
            "#!/usr/bin/env bash\n"
            "set -euo pipefail\n\n"
            f"NCHUNKS={n_chunks}\n\n"
            "sbatch \\\n"
            f"  --job-name=seqfeat_{config.prefix} \\\n"
            "  --cpus-per-task=1 \\\n"
            "  --mem=8G \\\n"
            "  --time=02:00:00 \\\n"
            f"  --array=0-$((NCHUNKS-1)) \\\n"
            f"  --output={outdir}/.out/log/{config.prefix}.chunk_%a.out \\\n"
            f"  --error={outdir}/.out/log/{config.prefix}.chunk_%a.err \\\n"
            f"  --wrap \"{cmd} --chunk-id $SLURM_ARRAY_TASK_ID\"\n"
        )
        os.chmod(submit_path, 0o755)
        log.info("Wrote Slurm submit helper: %s", submit_path)
        return 0

    if executor == "local":
        # Use threads instead of processes to avoid pickling issues with nested functions.
        # This is suitable because chunk work is mostly external-tool + I/O bound (e.g., FIMO).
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
    else:
        for cid in range(n_chunks):
            run_one_chunk(cid)

    # Merge per-chunk feature tables into a single features.tsv
    all_paths: List[Path] = []
    for cid in range(n_chunks):
        cdir = Path(chunks[cid]["dir"])
        chunk_prefix = f"{config.prefix}.chunk_{cid:04d}"
        p = cdir / f"{chunk_prefix}.features.tsv"
        if p.exists():
            all_paths.append(p)

    if all_paths:
        dfs = [pd.read_csv(p, sep="\t") for p in all_paths]
        merged = pd.concat(dfs, axis=0, ignore_index=True)
        merged["_seq_i"] = merged["seq_id"].map(_parse_seq_index)
        merged = merged.sort_values("_seq_i").drop(columns=["_seq_i"]).reset_index(drop=True)
        out_feat = outdir / f"{config.prefix}.features.tsv"
        merged.to_csv(out_feat, sep="\t", index=False)
        log.info("Wrote merged features: %s", out_feat)
        # Write per-feature sequence-level tables for convenience and for downstream combiners.
        # Convention:
        #   - fimo -> {prefix}.fimo_summary.tsv (already written above)
        #   - others -> {prefix}.{feature}.tsv (e.g., {prefix}.polyrun.tsv)
        for feat in resolved_features:
            feat_key = str(feat).strip().lower()
            if feat_key == "fimo":
                continue  # handled separately
            cols = ["seq_id"] + [c for c in merged.columns if c.startswith(f"{feat_key}.")]
            if len(cols) > 1:
                out_feat_tbl = outdir / f"{config.prefix}.{feat_key}.tsv"
                merged.loc[:, cols].to_csv(out_feat_tbl, sep="\t", index=False)
                log.info("Wrote %s table: %s", feat_key, out_feat_tbl)



        # Convenience outputs for FIMO:
        # 1) a summary table with only fimo.* columns (plus seq_id)
        fimo_cols = ["seq_id"] + [c for c in merged.columns if c.startswith("fimo.")]
        if len(fimo_cols) > 1:
            out_fimo_sum = outdir / f"{config.prefix}.fimo_summary.tsv"
            merged.loc[:, fimo_cols].to_csv(out_fimo_sum, sep="\t", index=False)
            log.info("Wrote FIMO summary: %s", out_fimo_sum)

        # 2) concatenate raw per-chunk fimo.tsv files (can be large!)
        raw_fimo_paths: List[Path] = []
        for cid in range(n_chunks):
            cdir = Path(chunks[cid]["dir"])
            chunk_prefix = f"{config.prefix}.chunk_{cid:04d}"
            raw = cdir / ".out" / "fimo" / chunk_prefix / "fimo.tsv"
            if raw.exists():
                raw_fimo_paths.append(raw)

        if raw_fimo_paths:
            out_fimo_raw = outdir / f"{config.prefix}.fimo.tsv"
            _concat_fimo_tsvs(out_fimo_raw, raw_fimo_paths)
            log.info("Wrote concatenated FIMO raw TSV: %s", out_fimo_raw)

        # Post-run: canonical combined outputs
        _build_features_and_categories(outdir, config.prefix)

    return 0
