"""Fail-safe compatibility checks for SeqFeat cached runs."""

import hashlib
import json
from pathlib import Path
from dataclasses import asdict


GUARD_VERSION = 1

COMMON_OPTIONS = (
    "mode",
    "genome",
    "sanitize",
    "seed",
    "flank",
    "indel_policy",
    "threads",
    "batch_size",
    "asset_dir",
)

FEATURE_OPTIONS = {
    "kmer": (
        "kmer_k",
    ),
    "dnashape": (
        "dnashape_window_size",
        "dnashape_center_policy",
    ),
    "fimo": (
        "motif_db",
        "motif_species",
        "fimo_q_cutoff",
    ),
    "deepbind": (
        "deepbind_dir",
        "deepbind_exe",
        "deepbind_ids",
        "deepbind_zenodo_record",
    ),
    "deepsea": (
        "deepsea_model",
        "deepsea_backend",
        "deepsea_assembly",
        "deepsea_chunk_size",
        "sei_dir",
        "sei_model_py",
        "sei_weights",
        "sei_targets",
        "sei_seqclass_names",
        "sei_resources_dir",
        "sei_reference_fasta",
        "sei_model_zenodo_record",
        "sei_resources_zenodo_record",
        "sei_input_mode",
        "sei_short_policy",
        "sei_device",
        "sei_batch_size",
        "sei_require_len",
    ),
}


def file_digest(path):
    """Hash file contents without loading the file into memory."""
    path = Path(path)

    h = hashlib.sha256()
    size = 0

    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
            size += len(block)

    return {
        "sha256": h.hexdigest(),
        "size_bytes": size,
    }


def _signature_digest(value):
    data = json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
        default=str,
    ).encode("utf-8")

    return hashlib.sha256(data).hexdigest()


def _source_digest():
    """Conservatively fingerprint SeqFeat Python source files."""
    root = Path(__file__).resolve().parent

    files = {
        str(path.relative_to(root)): file_digest(path)["sha256"]
        for path in sorted(root.rglob("*.py"))
    }

    return _signature_digest(files)


def build_signature(config, features, chunk_sizes, formats):
    cfg = asdict(config)

    options = {
        key: cfg.get(key)
        for key in COMMON_OPTIONS
    }

    if options["asset_dir"] is not None:
        options["asset_dir"] = str(
            Path(options["asset_dir"]).resolve()
        )

    for feature in features:
        for key in FEATURE_OPTIONS.get(feature, ()):
            options[key] = cfg.get(key)

    inputs = {}

    for name in ("input1", "input2"):
        path = getattr(config, name)

        if path is not None:
            inputs[name] = {
                **file_digest(path),
                "format": formats.get(name),
            }

    signature = {
        "guard_version": GUARD_VERSION,
        "inputs": inputs,
        "features": list(features),
        "chunk_sizes": chunk_sizes,
        "options": options,
        "source_sha256": _source_digest(),
    }

    # Normalize values to JSON-compatible types.
    return json.loads(json.dumps(signature, default=str))


def guard_run(config, features, chunk_sizes, formats):
    outdir = Path(config.outdir)
    prefix = config.prefix

    manifest_path = (
        outdir / ".out" / "cache_compatibility" /
        f"{prefix}.json"
    )

    signature = build_signature(
        config, features, chunk_sizes, formats
    )

    fingerprint = _signature_digest(signature)

    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text())

        old_signature = previous["signature"]

        if previous["fingerprint"] != _signature_digest(old_signature):
            raise RuntimeError(
                f"Invalid cache compatibility record: {manifest_path}"
            )

        if previous["fingerprint"] != fingerprint:
            changed = [
                key
                for key in sorted(set(old_signature) | set(signature))
                if old_signature.get(key) != signature.get(key)
            ]

            raise RuntimeError(
                "Incompatible SeqFeat cached run. "
                f"Changed components: {', '.join(changed)}. "
                "Use a new prefix or output directory. "
                "Existing results have been preserved."
            )

        return fingerprint

    # Legacy caches cannot be proven compatible.
    prior_artifacts = [
        outdir / f"{prefix}.run_plan.json",
        outdir / f"{prefix}.features.tsv",
        outdir / f"{prefix}.features.diff.tsv",
        outdir / ".out" / "chunks" / prefix,
    ]

    if any(path.exists() for path in prior_artifacts):
        raise RuntimeError(
            "Existing SeqFeat output lacks a cache compatibility record. "
            "Its cached results cannot be safely verified. "
            "Use a new prefix or output directory."
        )

    manifest_path.parent.mkdir(parents=True, exist_ok=True)

    # Exclusive creation avoids overwriting an existing manifest.
    with manifest_path.open("x") as fh:
        json.dump(
            {
                "fingerprint": fingerprint,
                "signature": signature,
            },
            fh,
            indent=2,
            sort_keys=True,
        )
        fh.write("\n")

    return fingerprint


def guard_asset_group(config, feature, signature):
    """Verify the identity of assets used by one feature family."""

    outdir = Path(config.outdir)

    path = (
        outdir / ".out" / "cache_compatibility" /
        f"{config.prefix}.assets.{feature}.json"
    )

    fingerprint = _signature_digest(signature)

    if path.exists():
        previous = json.loads(path.read_text())

        if previous["fingerprint"] != _signature_digest(
            previous["signature"]
        ):
            raise RuntimeError(
                f"Invalid asset compatibility record: {path}"
            )

        if previous["fingerprint"] != fingerprint:
            raise RuntimeError(
                f"Incompatible cached {feature} assets. "
                "Asset contents have changed. "
                "Use a new prefix or output directory. "
                "Existing results have been preserved."
            )

        return fingerprint

    chunk_dir = (
        outdir / ".out" / "chunks" /
        config.prefix / feature
    )

    if feature == "reference_genome":
        chunk_dir = chunk_dir.parent

    if chunk_dir.exists() and any(
        chunk_dir.rglob("*.features.tsv")
    ):
        raise RuntimeError(
            f"Existing {feature} chunks lack an asset compatibility record."
        )

    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("x") as fh:
        json.dump(
            {
                "fingerprint": fingerprint,
                "signature": signature,
            },
            fh,
            indent=2,
            sort_keys=True,
        )
        fh.write("\n")

    return fingerprint


def fingerprint_fimo_assets(config, motif_dbs, motif_paths):
    """Fingerprint the selected motif database contents."""

    if len(motif_dbs) != len(motif_paths):
        raise RuntimeError("FIMO asset fingerprint count mismatch")

    signature = {
        "databases": [
            {
                "database": str(db),
                **file_digest(path),
            }
            for db, path in zip(motif_dbs, motif_paths)
        ],
    }

    return guard_asset_group(config, "fimo", signature)


def fingerprint_deepbind_assets(config, descriptor):
    """Fingerprint the resolved DeepBind executable and model panel."""

    root = Path(descriptor["root"])
    model_ids = descriptor["model_ids"]

    signature = {
        "executable": file_digest(descriptor["exe"]),
        "ids_file": file_digest(descriptor["ids_file"]),
        "model_ids": list(model_ids),
        "parameters": {
            mid: file_digest(root / "db" / "params" / f"{mid}.txt")
            for mid in model_ids
        },
    }

    return guard_asset_group(config, "deepbind", signature)


def fingerprint_reference_genome(config, genome_fasta):
    """Fingerprint the actual reference sequence file."""

    signature = {
        "genome": str(config.genome),
        "reference": file_digest(genome_fasta),
    }

    return guard_asset_group(
        config, "reference_genome", signature
    )


def fingerprint_sei_assets(config, assets):
    """Fingerprint the selected files used by local Sei inference."""

    signature = {
        "backend": "sei_local",
        "model_definition": file_digest(assets.model_py),
        "model_weights": file_digest(assets.weights),
        "targets": file_digest(assets.targets),
    }

    return guard_asset_group(config, "deepsea", signature)
