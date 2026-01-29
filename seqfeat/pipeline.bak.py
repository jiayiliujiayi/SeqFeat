from __future__ import annotations

import json
import logging
import random
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, Optional

import numpy as np
import pandas as pd

from .model_types import Config
from .input_reader import detect_format, read_fasta, read_bed, read_vcf_tsv
from .sanitize import sanitize_fasta, sanitize_bed, sanitize_vcf_tsv, write_id_map
from .assets import ensure_genome_fasta
from .normalize import bed_to_fasta, vcf_to_ref_alt_fastas
from .features.registry import resolve_features
from .features.base import FeatureContext


log = logging.getLogger("seqfeat.pipeline")


def _write_run_plan(config: Config, extra: Dict[str, Any] | None = None) -> Path:
    plan = asdict(config)
    if extra:
        plan.update(extra)
    outdir = Path(config.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / f"{config.prefix}.run_plan.json"
    out_path.write_text(json.dumps(plan, indent=2, default=str))
    return out_path


def _fasta_len_stats(records) -> Dict[str, Any]:
    lens = [len(r.seq) for r in records]
    if not lens:
        return {"n": 0, "min_len": None, "max_len": None, "all_same_len": False}
    return {
        "n": int(len(lens)),
        "min_len": int(min(lens)),
        "max_len": int(max(lens)),
        "all_same_len": bool(min(lens) == max(lens)),
    }


def _dnashape_eligible_from_fasta(records) -> bool:
    s = _fasta_len_stats(records)
    return bool(s["n"]) and bool(s["all_same_len"])


def _paired_count_check(n1: int, n2: int, what: str) -> bool:
    if n1 != n2:
        log.error("Paired %s count mismatch: input1=%d input2=%d", what, n1, n2)
        return False
    return True


def _paired_fasta_dnashape(records1, records2) -> Dict[str, Any]:
    """
    Returns stats including dnashape eligibility for paired FASTA.
    Eligible if:
      - same number of records
      - each file is constant length
      - per-row lengths match
    """
    out: Dict[str, Any] = {"eligible": False, "mismatch_pairs": None}

    if len(records1) != len(records2):
        out["eligible"] = False
        out["mismatch_pairs"] = None
        return out

    mism = sum(len(records1[i].seq) != len(records2[i].seq) for i in range(len(records1)))
    out["mismatch_pairs"] = int(mism)

    s1 = _fasta_len_stats(records1)
    s2 = _fasta_len_stats(records2)
    if not (s1["all_same_len"] and s2["all_same_len"]):
        out["eligible"] = False
        return out

    out["eligible"] = (mism == 0)
    return out


def run_pipeline(config: Config) -> int:
    random.seed(config.seed)
    np.random.seed(config.seed)
    log.info("Seed set to %d", config.seed)

    if not config.dummy and not config.input1:
        log.error("input1 is required unless --dummy")
        return 2

    fmt1 = detect_format(config.input1) if config.input1 else "fasta"
    fmt2 = detect_format(config.input2) if (config.mode == "paired" and config.input2) else None

    id_map_paths: Dict[str, str] = {}
    fasta1_path: Optional[Path] = None
    fasta2_path: Optional[Path] = None
    dnashape_eligible: bool = True

    gate: Dict[str, Any] = {
        "input_format_1": fmt1,
        "input_format_2": fmt2,
    }

    # -----------------------
    # FASTA
    # -----------------------
    if fmt1 == "fasta":
        rec1 = read_fasta(config.input1)
        rec1_s, map1 = sanitize_fasta(rec1, config.outdir, config.prefix, config.sanitize)

        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            log.info("FASTA name map (input1) written: %s", p)
            id_map_paths["input1"] = str(p)

        gate["input1_stats"] = _fasta_len_stats(rec1_s)

        if config.mode == "single":
            dnashape_eligible = _dnashape_eligible_from_fasta(rec1_s)
            if not dnashape_eligible:
                log.warning("FASTA (single) has mixed lengths; DNAshapeR will be skipped.")
        else:
            if not config.input2:
                log.error("--input2 is required in paired mode for FASTA inputs")
                return 2
            if fmt2 != "fasta":
                log.error("Paired inputs must have the same format (got %s vs %s).", fmt1, fmt2)
                return 2

            rec2 = read_fasta(config.input2)
            rec2_s, map2 = sanitize_fasta(rec2, config.outdir, config.prefix, config.sanitize)

            if map2 is not None:
                p = write_id_map(map2, config.outdir, config.prefix, "input2")
                log.info("FASTA name map (input2) written: %s", p)
                id_map_paths["input2"] = str(p)

            gate["input2_stats"] = _fasta_len_stats(rec2_s)

            if not _paired_count_check(len(rec1_s), len(rec2_s), "FASTA"):
                return 2

            paired = _paired_fasta_dnashape(rec1_s, rec2_s)
            dnashape_eligible = bool(paired["eligible"])
            gate["paired_len_mismatch_pairs"] = paired["mismatch_pairs"]

            if not dnashape_eligible:
                log.warning(
                    "FASTA (paired) length constraints violated (mismatch_pairs=%s); DNAshapeR will be skipped.",
                    paired["mismatch_pairs"],
                )

            # Optional paired map file
            if config.sanitize and (map1 is not None) and (map2 is not None):
                paired_map = pd.DataFrame({
                    "seq_id": map1["seq_id"].tolist(),
                    "row_index": map1["row_index"].tolist(),
                    "orig_id_1": map1["orig_id"].tolist(),
                    "orig_id_2": map2["orig_id"].tolist(),
                })
                p = write_id_map(paired_map, config.outdir, config.prefix, "paired")
                log.info("Paired ID map written: %s", p)
                id_map_paths["paired"] = str(p)

    # -----------------------
    # BED
    # -----------------------
    elif fmt1 == "bed":
        if not config.genome:
            log.error("--genome is required for BED input")
            return 2

        genome_fa = ensure_genome_fasta(config.genome, config.asset_dir, auto_download=(not config.no_auto_download))

        df1 = read_bed(config.input1)
        df1_s, map1, had_name1 = sanitize_bed(df1, config.outdir, config.prefix, config.sanitize)

        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            log.info("BED name map (input1) written: %s", p)
            id_map_paths["input1"] = str(p)
            log.info("BED input1 name column existed=%s", had_name1)

        len1 = (df1_s["end"] - df1_s["start"]).astype(int)
        gate["input1_stats"] = {"n": int(len(df1_s)), "min_len": int(len1.min()), "max_len": int(len1.max())}

        if config.mode == "single":
            fasta1_path, used_len = bed_to_fasta(df1_s, genome_fa, config.outdir, config.prefix, tag="input1")
            gate["bed_target_len"] = int(used_len)
            dnashape_eligible = True  # normalized to fixed length
        else:
            if not config.input2:
                log.error("--input2 is required in paired mode for BED inputs")
                return 2
            if fmt2 != "bed":
                log.error("Paired inputs must have the same format (got %s vs %s).", fmt1, fmt2)
                return 2

            df2 = read_bed(config.input2)
            df2_s, map2, had_name2 = sanitize_bed(df2, config.outdir, config.prefix, config.sanitize)

            if map2 is not None:
                p = write_id_map(map2, config.outdir, config.prefix, "input2")
                log.info("BED name map (input2) written: %s", p)
                id_map_paths["input2"] = str(p)
                log.info("BED input2 name column existed=%s", had_name2)

            if not _paired_count_check(len(df1_s), len(df2_s), "BED"):
                return 2

            len2 = (df2_s["end"] - df2_s["start"]).astype(int)
            gate["input2_stats"] = {"n": int(len(df2_s)), "min_len": int(len2.min()), "max_len": int(len2.max())}

            target_len = int(max(len1.max(), len2.max()))
            gate["bed_target_len"] = target_len

            fasta1_path, _ = bed_to_fasta(df1_s, genome_fa, config.outdir, config.prefix, tag="input1", target_len=target_len)
            fasta2_path, _ = bed_to_fasta(df2_s, genome_fa, config.outdir, config.prefix, tag="input2", target_len=target_len)
            dnashape_eligible = True

            if config.sanitize and (map1 is not None) and (map2 is not None):
                paired_map = pd.DataFrame({
                    "seq_id": map1["seq_id"].tolist(),
                    "row_index": map1["row_index"].tolist(),
                    "orig_id_1": map1["orig_id"].tolist(),
                    "orig_id_2": map2["orig_id"].tolist(),
                })
                p = write_id_map(paired_map, config.outdir, config.prefix, "paired")
                log.info("Paired ID map written: %s", p)
                id_map_paths["paired"] = str(p)

    # -----------------------
    # VCF TSV (single input only -> emits ref+alt FASTA)
    # -----------------------
    elif fmt1 == "vcf_tsv":
        if config.input2 is not None:
            log.error("VCF TSV mode does not accept --input2. Provide a single TSV; tool will emit ref+alt FASTAs.")
            return 2

        if config.mode == "paired":
            log.info("VCF TSV input detected: ignoring --mode paired; emitting ref+alt FASTAs from input1.")

        if not config.genome:
            log.error("--genome is required for VCF TSV input")
            return 2

        df1 = read_vcf_tsv(config.input1)
        df1_s, map1, had_id = sanitize_vcf_tsv(df1, config.outdir, config.prefix, config.sanitize)

        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            log.info("VCF TSV ID map (input1) written: %s", p)
            id_map_paths["input1"] = str(p)
            log.info("VCF TSV input1 name existed=%s", had_id)

        genome_fa = ensure_genome_fasta(config.genome, config.asset_dir, auto_download=(not config.no_auto_download))

        ref_fa, alt_fa, dn_ok, vcf_stats = vcf_to_ref_alt_fastas(
            df1_s,
            genome_fa,
            config.outdir,
            config.prefix,
            flank=config.flank,
            indel_policy=config.indel_policy,
        )

        fasta1_path = ref_fa
        fasta2_path = alt_fa
        dnashape_eligible = bool(dn_ok)

        gate["vcf_stats"] = vcf_stats
        gate["vcf_flank"] = int(config.flank)
        gate["vcf_window_len"] = int(2 * config.flank + 1)

    else:
        log.error("Unsupported input1 format: %s", fmt1)
        return 2

    # Dryrun output
    if config.dryrun:
        out_path = _write_run_plan(config, extra={
            "sanitized_id_maps": id_map_paths,
            "normalized_fasta_1": str(fasta1_path) if fasta1_path else None,
            "normalized_fasta_2": str(fasta2_path) if fasta2_path else None,
            "dnashape_eligible": dnashape_eligible,
            "gatekeeper": gate,
        })
        log.info("Wrote run plan: %s", out_path)
        return 0

    log.error("Non-dryrun feature computation not implemented yet in this milestone.")
    return 2

