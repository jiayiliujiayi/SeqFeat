from __future__ import annotations

import json
import logging
import random
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, Optional

import numpy as np

from .assets import ensure_genome_fasta
from .features.base import FeatureContext
from .features.registry import resolve_features
from .input_reader import detect_format, read_bed, read_fasta, read_vcf_tsv
from .normalize import bed_to_fasta, vcf_to_ref_alt_fastas
from .sanitize import sanitize_bed, sanitize_fasta, sanitize_vcf_tsv, write_id_map
from .model_types import Config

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


def _dnashape_eligible_from_fasta(records) -> bool:
    """DNAshapeR requires equal-length sequences."""
    if not records:
        return False
    lens = {len(r.seq) for r in records}
    return len(lens) == 1


def run_pipeline(config: Config) -> int:
    # ---------------------------------------------------------------------
    # Seeds (reproducibility)
    # ---------------------------------------------------------------------
    random.seed(config.seed)
    np.random.seed(config.seed)
    log.info("Seed set to %d", config.seed)

    # ---------------------------------------------------------------------
    # Input validation
    # ---------------------------------------------------------------------
    if not config.dummy and not config.input1:
        log.error("input1 is required unless --dummy")
        return 2

    fmt1 = detect_format(config.input1) if config.input1 else "fasta"
    fmt2 = detect_format(config.input2) if (config.mode == "paired" and config.input2) else None

    # ---------------------------------------------------------------------
    # Gatekeeper outputs / bookkeeping
    # ---------------------------------------------------------------------
    id_map_paths: Dict[str, str] = {}
    dnashape_eligible: bool = True
    fasta1_path: Optional[Path] = None
    fasta2_path: Optional[Path] = None

    gate_extra: Dict[str, Any] = {
        "input_format_1": fmt1,
        "input_format_2": fmt2,
    }

    # ---------------------------------------------------------------------
    # Read + sanitize + normalize (single input1 path)
    # ---------------------------------------------------------------------
    if fmt1 == "fasta":
        rec1 = read_fasta(config.input1)
        rec1_s, map1 = sanitize_fasta(rec1, config.outdir, config.prefix, config.sanitize)

        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            log.info("FASTA name map (input1) written: %s", p)
            id_map_paths["input1"] = str(p)

        dnashape_eligible = _dnashape_eligible_from_fasta(rec1_s)
        if not dnashape_eligible:
            log.warning("FASTA (single) has mixed lengths; DNAshapeR will be skipped.")

    elif fmt1 == "bed":
        if not config.genome:
            log.error("--genome is required for BED input")
            return 2

        df1 = read_bed(config.input1)
        df1_s, map1, had_name = sanitize_bed(df1, config.outdir, config.prefix, config.sanitize)

        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            log.info("BED name map (input1) written: %s", p)
            id_map_paths["input1"] = str(p)
            log.info("BED input1 name existed=%s", bool(had_name))

        genome_fa = ensure_genome_fasta(
            config.genome,
            config.asset_dir,
            auto_download=(not config.no_auto_download),
        )
        fasta1_path, bed_stats = bed_to_fasta(df1_s, genome_fa, config.outdir, config.prefix, tag="input1")

        dnashape_eligible = True  # bed_to_fasta normalizes to fixed length
        gate_extra.update(
            {
                "bed_stats": bed_stats,
                "normalized_fasta_1": str(fasta1_path),
            }
        )

    elif fmt1 == "vcf_tsv":
        # VCF TSV is single-input only; it emits ref+alt FASTAs internally.
        if config.mode == "paired":
            log.info("VCF TSV input detected: ignoring --mode paired; will emit ref+alt FASTAs from input1.")
        if config.input2 is not None:
            log.error("VCF TSV does not accept --input2. Provide a single VCF TSV; tool will emit ref+alt FASTAs.")
            return 2
        if not config.genome:
            log.error("--genome is required for VCF TSV input")
            return 2

        df1 = read_vcf_tsv(config.input1)
        df1_s, map1, had_id = sanitize_vcf_tsv(df1, config.outdir, config.prefix, config.sanitize)

        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            log.info("VCF TSV ID map (input1) written: %s", p)
            id_map_paths["input1"] = str(p)
        log.info("VCF TSV input1 name existed=%s", bool(had_id))

        genome_fa = ensure_genome_fasta(
            config.genome,
            config.asset_dir,
            auto_download=(not config.no_auto_download),
        )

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
        dnashape_eligible = dn_ok

        gate_extra.update(
            {
                "vcf_stats": vcf_stats,
                "normalized_fasta_ref": str(ref_fa),
                "normalized_fasta_alt": str(alt_fa),
            }
        )

    else:
        log.error("Unsupported input1 format: %s", fmt1)
        return 2

    # ---------------------------------------------------------------------
    # Paired mode (FASTA/BED only) – not implemented yet (planned milestone)
    # ---------------------------------------------------------------------
    if config.mode == "paired" and fmt1 in ("fasta", "bed"):
        if not config.input2:
            log.error("--input2 is required in paired mode for FASTA/BED inputs")
            return 2
        if fmt2 != fmt1:
            log.error("Paired inputs must have the same format (got %s vs %s).", fmt1, fmt2)
            return 2

        # TODO: implement paired reading/sanitize/normalize mirror of above, then check counts/lengths.

    # ---------------------------------------------------------------------
    # Feature resolution + dependency checks (always run; compute later)
    # ---------------------------------------------------------------------
    resolved_features: list[str] = []
    dependency_errors: Dict[str, str] = {}

    try:
        feats = resolve_features(config.features)
        ctx = FeatureContext(
            config=config,
            fasta1=str(fasta1_path) if fasta1_path else None,
            fasta2=str(fasta2_path) if fasta2_path else None,
            extra={"dnashape_eligible": dnashape_eligible},
        )

        for feat in feats:
            feat_name = getattr(feat, "name", feat.__class__.__name__)
            resolved_features.append(feat_name)
            try:
                feat.check_deps(ctx)
            except Exception as e:
                dependency_errors[feat_name] = str(e)
                if config.strict:
                    raise
                log.warning("Dependency check failed for feature '%s' (will be skipped later): %s", feat_name, e)

    except Exception as e:
        log.error("Feature dependency check failed: %s", e)
        return 2

    # ---------------------------------------------------------------------
    # Dryrun: emit run plan + exit
    # ---------------------------------------------------------------------
    if config.dryrun:
        extra = dict(gate_extra)
        extra.update(
            {
                "sanitized_id_maps": id_map_paths,
                "normalized_fasta_1": str(fasta1_path) if fasta1_path else None,
                "normalized_fasta_2": str(fasta2_path) if fasta2_path else None,
                "dnashape_eligible": dnashape_eligible,
                "resolved_features": resolved_features,
                "dependency_errors": dependency_errors,
            }
        )
        out_path = _write_run_plan(config, extra=extra)
        log.info("Wrote run plan: %s", out_path)
        return 0

    log.error("Non-dryrun feature computation not implemented yet in this milestone.")
    return 2
