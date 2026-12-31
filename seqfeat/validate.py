from __future__ import annotations

from pathlib import Path

from .assets import ensure_sei_model_assets, ensure_sei_resources
from .input_reader import detect_format, read_fasta
from .model_types import Config
from .features.registry import resolve_feature_names


_VALID_EXECUTORS = {"serial", "local", "slurm"}
_VALID_MODES = {"single", "paired"}
_VALID_DEEPSEA_BACKENDS = {"api", "sei_local"}
_VALID_DEEPSEA_MODELS = {"sei", "deepsea"}
_VALID_SEI_INPUT_MODES = {"auto", "exact", "pad"}
_VALID_SEI_SHORT_POLICIES = {"error", "padn"}
_VALID_SEI_DEVICES = {"auto", "cpu", "cuda"}


def _has_feature(cfg: Config, name: str) -> bool:
    return name in resolve_feature_names(cfg.features)


def _require_positive(value: int, flag: str) -> None:
    if int(value) <= 0:
        raise RuntimeError(f"{flag} must be > 0, got {value}")


def _fasta_lengths(path: Path) -> list[int]:
    return [len(rec.seq) for rec in read_fasta(path)]


def validate_config(cfg: Config) -> None:
    mode = str(cfg.mode).strip().lower()
    if mode not in _VALID_MODES:
        raise RuntimeError(f"--mode must be one of {sorted(_VALID_MODES)}, got {cfg.mode!r}")

    executor = str(cfg.executor).strip().lower()
    if executor not in _VALID_EXECUTORS:
        raise RuntimeError(f"--executor must be one of {sorted(_VALID_EXECUTORS)}, got {cfg.executor!r}")

    deepsea_backend = str(getattr(cfg, "deepsea_backend", "api") or "api").strip().lower()
    if deepsea_backend not in _VALID_DEEPSEA_BACKENDS:
        raise RuntimeError(
            f"--deepsea-backend must be one of {sorted(_VALID_DEEPSEA_BACKENDS)}, got {cfg.deepsea_backend!r}"
        )

    deepsea_model = str(getattr(cfg, "deepsea_model", "sei") or "sei").strip().lower()
    if deepsea_model not in _VALID_DEEPSEA_MODELS:
        raise RuntimeError(
            f"--deepsea-model must be one of {sorted(_VALID_DEEPSEA_MODELS)}, got {cfg.deepsea_model!r}"
        )

    sei_input_mode = str(getattr(cfg, "sei_input_mode", "auto") or "auto").strip().lower()
    if sei_input_mode not in _VALID_SEI_INPUT_MODES:
        raise RuntimeError(
            f"--sei-input-mode must be one of {sorted(_VALID_SEI_INPUT_MODES)}, got {cfg.sei_input_mode!r}"
        )

    sei_short_policy = str(getattr(cfg, "sei_short_policy", "error") or "error").strip().lower()
    if sei_short_policy not in _VALID_SEI_SHORT_POLICIES:
        raise RuntimeError(
            f"--sei-short-policy must be one of ['error', 'padN'], got {cfg.sei_short_policy!r}"
        )

    sei_device = str(getattr(cfg, "sei_device", "auto") or "auto").strip().lower()
    if sei_device not in _VALID_SEI_DEVICES:
        raise RuntimeError(
            f"--sei-device must be one of {sorted(_VALID_SEI_DEVICES)}, got {cfg.sei_device!r}"
        )

    _require_positive(cfg.chunk_size, "--chunk-size")
    _require_positive(cfg.jobs, "--jobs")
    _require_positive(cfg.threads, "--threads")
    _require_positive(cfg.batch_size, "--batch-size")
    _require_positive(cfg.dummy_n, "--dummy-n")
    _require_positive(cfg.dummy_len, "--dummy-len")
    _require_positive(cfg.kmer_k, "--kmer-k")
    dnashape_window_size = getattr(cfg, "dnashape_window_size", None)
    if dnashape_window_size is not None:
        _require_positive(int(dnashape_window_size), "--dnashape-window-size")
    dnashape_center_policy = str(getattr(cfg, "dnashape_center_policy", "middle") or "middle").lower()
    if dnashape_center_policy != "middle":
        raise RuntimeError("--dnashape-center-policy currently supports only 'middle'")
    _require_positive(getattr(cfg, "deepsea_chunk_size", 100), "--deepsea-chunk-size")
    _require_positive(getattr(cfg, "deepsea_max_inflight", 2), "--deepsea-max-inflight")
    _require_positive(getattr(cfg, "deepsea_poll_every", 15), "--deepsea-poll-every")
    _require_positive(getattr(cfg, "deepsea_submit_timeout", 120), "--deepsea-submit-timeout")
    _require_positive(getattr(cfg, "deepsea_download_timeout", 600), "--deepsea-download-timeout")
    _require_positive(getattr(cfg, "deepsea_max_retries", 2), "--deepsea-max-retries")
    _require_positive(getattr(cfg, "deepsea_submit_spacing", 20), "--deepsea-submit-spacing")
    _require_positive(getattr(cfg, "sei_batch_size", 128), "--sei-batch-size")
    if int(getattr(cfg, "sei_num_workers", 0) or 0) < 0:
        raise RuntimeError("--sei-num-workers must be >= 0")
    _require_positive(getattr(cfg, "sei_require_len", 4096), "--sei-require-len")

    if not (0.0 <= float(cfg.fimo_q_cutoff) <= 1.0):
        raise RuntimeError(f"--fimo-q-cutoff must be between 0 and 1, got {cfg.fimo_q_cutoff}")

    if int(getattr(cfg, "chunk_size", 0) or 0) <= 0:
        raise RuntimeError("--chunk-size must be >= 1")

    chunk_id = getattr(cfg, "chunk_id", None)
    if chunk_id is not None and int(chunk_id) < 0:
        raise RuntimeError("--chunk-id must be >= 0")

    if int(getattr(cfg, "jobs", 0) or 0) < 0:
        raise RuntimeError("--jobs must be >= 0")

    if int(getattr(cfg, "slurm_max_jobs", 0) or 0) <= 0:
        raise RuntimeError("--slurm-max-jobs must be >= 1")

    if int(getattr(cfg, "slurm_poll_every", 0) or 0) <= 0:
        raise RuntimeError("--slurm-poll-every must be >= 1")

    if not cfg.features:
        raise RuntimeError("At least one feature must be provided via --features")

    if _has_feature(cfg, "fimo"):
        motif_dbs = cfg.motif_db or []
        if not motif_dbs:
            raise RuntimeError("Feature 'fimo' requires --motif-db (e.g. --motif-db CIS_BP,ENCODE)")

    if not cfg.dummy and cfg.input1 is None:
        raise RuntimeError("--input1 is required unless --dummy is used")

    if cfg.dummy:
        return

    assert cfg.input1 is not None
    input1 = Path(cfg.input1)
    if not input1.exists():
        raise RuntimeError(f"--input1 does not exist: {input1}")

    input2 = Path(cfg.input2) if cfg.input2 is not None else None
    if input2 is not None and not input2.exists():
        raise RuntimeError(f"--input2 does not exist: {input2}")

    fmt1 = detect_format(input1)
    fmt2 = detect_format(input2) if input2 is not None else None

    if fmt1 in {"bed", "vcf_tsv"} and not cfg.genome:
        raise RuntimeError(f"--genome is required for {fmt1} input")

    if mode == "paired":
        if input2 is None:
            raise RuntimeError("--input2 is required when --mode paired")

        if fmt2 is None:
            raise RuntimeError("Could not determine input2 format in paired mode")

        if fmt1 != fmt2:
            raise RuntimeError(f"Paired mode requires matching input formats: got {fmt1} vs {fmt2}")

        if fmt1 == "bed":
            raise RuntimeError("Paired BED mode is not implemented yet")

        if fmt1 == "vcf_tsv":
            raise RuntimeError("VCF TSV already defines ref/alt internally; do not use --mode paired with --input2")

    if fmt1 == "vcf_tsv" and input2 is not None:
        raise RuntimeError("VCF TSV input does not accept --input2")

    if _has_feature(cfg, "deepsea") and deepsea_backend == "sei_local":
        try:
            import torch  # noqa: F401
        except Exception as e:
            raise RuntimeError("Local Sei backend requires PyTorch to be importable") from e

        ensure_sei_model_assets(
            cfg.asset_dir,
            sei_dir=getattr(cfg, "sei_dir", None),
            model_py=getattr(cfg, "sei_model_py", None),
            weights=getattr(cfg, "sei_weights", None),
            targets=getattr(cfg, "sei_targets", None),
            seqclass_names=getattr(cfg, "sei_seqclass_names", None),
            zenodo_record=str(getattr(cfg, "sei_model_zenodo_record", "4906997")),
            auto_download=not bool(getattr(cfg, "no_auto_download", False)),
        )

        # Coordinate-based inputs are materialized as FASTA by the
        # pipeline. Their actual lengths are validated at inference time.
        if fmt1 == "fasta":
            require_len = int(getattr(cfg, "sei_require_len", 4096))

            for path, label in [(input1, "input1"), (input2, "input2")]:
                if path is None:
                    continue
                lengths = _fasta_lengths(path)
                if not lengths:
                    raise RuntimeError(f"{label} has no FASTA records")

                longer = sorted({L for L in lengths if L > require_len})
                if longer:
                    raise RuntimeError(
                        f"Local Sei currently does not support FASTA records longer than --sei-require-len={require_len}. "
                        f"{label} has lengths including: {longer[:10]}"
                    )

                shorter = sorted({L for L in lengths if L < require_len})
                if shorter:
                    if sei_input_mode == "exact" or sei_short_policy == "error":
                        uniq = sorted(set(lengths))
                        raise RuntimeError(
                            f"Local Sei requires FASTA length={require_len} unless --sei-short-policy padN is enabled. "
                            f"{label} lengths found: {uniq[:10]}"
                        )

        if sei_input_mode == "pad" and sei_short_policy != "padn":
            raise RuntimeError("--sei-input-mode pad requires --sei-short-policy padN")

        if getattr(cfg, "sei_resources_dir", None) or getattr(cfg, "sei_reference_fasta", None):
            ensure_sei_resources(
                cfg.asset_dir,
                resources_dir=getattr(cfg, "sei_resources_dir", None),
                reference_fasta=getattr(cfg, "sei_reference_fasta", None),
                zenodo_record=str(getattr(cfg, "sei_resources_zenodo_record", "4906962")),
                auto_download=not bool(getattr(cfg, "no_auto_download", False)),
            )
