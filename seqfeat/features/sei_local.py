from __future__ import annotations

import importlib.util
import json
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ..assets import SeiModelAssets, ensure_sei_model_assets
from ..input_reader import read_fasta
from ..model_types import Config

log = logging.getLogger("seqfeat.features.sei_local")

_BASE_TO_ROW = {"A": 0, "C": 1, "G": 2, "T": 3}


@dataclass(frozen=True)
class SeiCachePaths:
    h5_path: Path
    meta_path: Path


@dataclass(frozen=True)
class SeiBatchResult:
    seq_ids: list[str]
    preds: np.ndarray


@dataclass(frozen=True)
class FastaSeqRecord:
    seq_id: str
    seq: str



def read_fasta_records(path: Path) -> list[FastaSeqRecord]:
    return [FastaSeqRecord(seq_id=str(r.name).split()[0], seq=str(r.seq)) for r in read_fasta(path)]



def read_targets(path: Path) -> list[str]:
    targets: list[str] = []
    with Path(path).open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if line:
                targets.append(line)
    if not targets:
        raise RuntimeError(f"Sei targets file is empty: {path}")
    return targets



def resolve_sei_assets(cfg: Config) -> SeiModelAssets:
    return ensure_sei_model_assets(
        cfg.asset_dir,
        sei_dir=getattr(cfg, "sei_dir", None),
        model_py=getattr(cfg, "sei_model_py", None),
        weights=getattr(cfg, "sei_weights", None),
        targets=getattr(cfg, "sei_targets", None),
        seqclass_names=getattr(cfg, "sei_seqclass_names", None),
        zenodo_record=str(getattr(cfg, "sei_model_zenodo_record", "4906997")),
        auto_download=not bool(getattr(cfg, "no_auto_download", False)),
    )



def resolve_device(device: str) -> str:
    import torch

    device = str(device or "auto").strip().lower()
    if device == "auto":
        return "cuda" if torch.cuda.is_available() else "cpu"
    if device not in {"cpu", "cuda"}:
        raise RuntimeError(f"Unknown Sei device: {device}")
    if device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("--sei-device cuda requested but CUDA is not available")
    return device



def center_pad_n(seq: str, target_len: int) -> str:
    if len(seq) > target_len:
        raise ValueError(f"Sequence length {len(seq)} exceeds target_len={target_len}")
    left = (target_len - len(seq)) // 2
    right = target_len - len(seq) - left
    return ("N" * left) + seq + ("N" * right)



def normalize_seq_for_sei(
    seq: str,
    *,
    require_len: int,
    short_policy: str = "error",
) -> str:
    seq = str(seq).strip().upper()
    if len(seq) == require_len:
        return seq
    if len(seq) > require_len:
        raise ValueError(
            f"Sequence length {len(seq)} exceeds local Sei required length {require_len}. "
            "Cropping is not implemented; provide exact-length FASTA or a different input policy."
        )
    if str(short_policy).lower() == "padn":
        return center_pad_n(seq, require_len)
    raise ValueError(
        f"Sequence length {len(seq)} is shorter than required length {require_len}. "
        "Enable --sei-short-policy padN to allow centered N-padding."
    )



def one_hot_encode_batch(seqs: Sequence[str]) -> np.ndarray:
    if not seqs:
        return np.zeros((0, 4, 0), dtype=np.float32)
    n = len(seqs)
    L = len(seqs[0])
    arr = np.zeros((n, 4, L), dtype=np.float32)
    for i, s in enumerate(seqs):
        if len(s) != L:
            raise ValueError("All sequences in a Sei batch must have the same length")
        for j, b in enumerate(s):
            k = _BASE_TO_ROW.get(b)
            if k is not None:
                arr[i, k, j] = 1.0
    return arr



def load_sei_model_class(model_py: Path):
    spec = importlib.util.spec_from_file_location("seqfeat_vendor_sei_model", str(model_py))
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import Sei model module from {model_py}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "Sei"):
        raise RuntimeError(f"Sei model module does not define class 'Sei': {model_py}")
    return mod.Sei



def _extract_state_dict(ckpt) -> dict:
    if isinstance(ckpt, dict):
        for key in ["state_dict", "model_state_dict", "model", "net"]:
            if key in ckpt and isinstance(ckpt[key], dict):
                return ckpt[key]
        if all(hasattr(v, "shape") or isinstance(v, (int, float, str, bytes)) for v in ckpt.values()):
            return ckpt
    raise RuntimeError("Could not find a usable state_dict in the Sei checkpoint")


def load_sei_model(
    *,
    assets,
    device: str,
    n_targets: int,
    sequence_length: int = 4096,
):
    import torch

    import inspect

    Sei = load_sei_model_class(assets.model_py)

    # Be permissive across vendorized Sei implementations. The official Sei
    # class in the framework repo accepts both `sequence_length` and
    # `n_genomic_features`, but some forks may omit one of these kwargs.
    init_sig = inspect.signature(Sei.__init__)
    init_kwargs = {}
    if "sequence_length" in init_sig.parameters:
        init_kwargs["sequence_length"] = int(sequence_length)
    if "n_genomic_features" in init_sig.parameters:
        init_kwargs["n_genomic_features"] = int(n_targets)

    model = Sei(**init_kwargs).to(device)
    ckpt = torch.load(assets.weights, map_location=device)

    def _looks_like_state_dict(d):
        if not isinstance(d, dict) or not d:
            return False
        vals = list(d.values())[:5]
        return all(hasattr(v, "shape") for v in vals)

    # find the actual state dict
    state = None
    if _looks_like_state_dict(ckpt):
        state = ckpt
    elif isinstance(ckpt, dict):
        for key in [
            "state_dict",
            "model_state_dict",
            "model",
            "net",
            "network",
            "weights",
        ]:
            cand = ckpt.get(key)
            if _looks_like_state_dict(cand):
                state = cand
                break

        # fallback: scan nested dicts
        if state is None:
            for _, cand in ckpt.items():
                if _looks_like_state_dict(cand):
                    state = cand
                    break

    if state is None:
        top_keys = list(ckpt.keys())[:20] if isinstance(ckpt, dict) else []
        raise RuntimeError(
            f"Could not locate a PyTorch state_dict in checkpoint: {assets.weights}. "
            f"Top-level keys: {top_keys}"
        )

    def _strip_prefixes(sd):
        prefixes = [
            "module.model.",
            "model.",
            "module.",
            "net.",
            "network.",
        ]
        out = {}
        for k, v in sd.items():
            nk = k
            changed = True
            while changed:
                changed = False
                for p in prefixes:
                    if nk.startswith(p):
                        nk = nk[len(p):]
                        changed = True
            out[nk] = v
        return out

    clean = _strip_prefixes(state)

    missing, unexpected = model.load_state_dict(clean, strict=False)

    if missing or unexpected:
        # try one more helpful diagnostic before failing
        model_keys = set(model.state_dict().keys())
        ckpt_keys = set(clean.keys())
        shared = sorted(model_keys & ckpt_keys)

        raise RuntimeError(
            "Sei checkpoint/model mismatch after prefix normalization. "
            f"shared_keys={len(shared)} "
            f"missing={len(missing)} first_missing={list(missing)[:10]} "
            f"unexpected={len(unexpected)} first_unexpected={list(unexpected)[:10]}"
        )

    model.eval()
    return model



def predict_profiles(model, seqs: Sequence[str], *, batch_size: int, device: str) -> np.ndarray:
    import torch

    outs: list[np.ndarray] = []
    for start in range(0, len(seqs), max(1, int(batch_size))):
        batch = list(seqs[start : start + max(1, int(batch_size))])
        x = torch.from_numpy(one_hot_encode_batch(batch)).to(device)
        with torch.no_grad():
            y = model(x).detach().cpu().numpy()
        outs.append(y)
    if not outs:
        return np.zeros((0, 0), dtype=np.float32)
    return np.concatenate(outs, axis=0)



def build_prediction_df(seq_ids: Sequence[str], preds: np.ndarray, targets: Sequence[str]) -> pd.DataFrame:
    if preds.ndim != 2:
        raise RuntimeError(f"Expected 2D Sei predictions array, got shape={preds.shape!r}")
    if preds.shape[0] != len(seq_ids):
        raise RuntimeError(
            f"Sei predictions row count mismatch: rows={preds.shape[0]} seq_ids={len(seq_ids)}"
        )
    if preds.shape[1] != len(targets):
        raise RuntimeError(
            f"Sei predictions target count mismatch: cols={preds.shape[1]} targets={len(targets)}"
        )
    df = pd.DataFrame(preds, columns=[f"deepsea.{t}" for t in targets])
    df.insert(0, "seq_id", list(seq_ids))
    return df



def cache_paths(root: Path, *, prefix: str, input_tag: str, sub_idx: int) -> SeiCachePaths:
    return SeiCachePaths(
        h5_path=root / f"{prefix}.{input_tag}.sub_{sub_idx:04d}.predictions.h5",
        meta_path=root / f"{prefix}.{input_tag}.sub_{sub_idx:04d}.meta.json",
    )



def write_h5_cache(path: Path, *, seq_ids: Sequence[str], preds: np.ndarray, targets: Sequence[str]) -> None:
    import h5py

    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    string_dtype = h5py.string_dtype(encoding="utf-8")
    with h5py.File(tmp, "w") as h5:
        h5.create_dataset("preds", data=preds, compression="gzip")
        h5.create_dataset("seq_ids", data=np.asarray(list(seq_ids), dtype=object), dtype=string_dtype)
        h5.create_dataset("targets", data=np.asarray(list(targets), dtype=object), dtype=string_dtype)
    tmp.replace(path)



def load_h5_cache(path: Path) -> tuple[list[str], np.ndarray, list[str]]:
    import h5py

    with h5py.File(path, "r") as h5:
        preds = h5["preds"][()]
        seq_ids_raw = h5["seq_ids"][()]
        targets_raw = h5["targets"][()]
    seq_ids = [x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x) for x in seq_ids_raw]
    targets = [x.decode("utf-8") if isinstance(x, (bytes, bytearray)) else str(x) for x in targets_raw]
    return seq_ids, preds, targets



def write_meta_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    tmp.replace(path)



def cached_df_from_paths(paths: SeiCachePaths) -> pd.DataFrame:
    seq_ids, preds, targets = load_h5_cache(paths.h5_path)
    return build_prediction_df(seq_ids, preds, targets)



def infer_local_sei(
    *,
    cfg: Config,
    fasta_path: Path,
    input_tag: str,
    root: Path,
) -> pd.DataFrame:
    records = read_fasta_records(fasta_path)
    if not records:
        return pd.DataFrame({"seq_id": []})

    require_len = int(getattr(cfg, "sei_require_len", 4096))
    short_policy = str(getattr(cfg, "sei_short_policy", "error") or "error")
    input_mode = str(getattr(cfg, "sei_input_mode", "auto") or "auto").lower()

    if input_mode == "exact":
        short_policy = "error"

    for record in records:
        length = len(str(record.seq).strip())

        if length > require_len:
            raise ValueError(
                f"Sei input {record.seq_id} has length {length}; "
                f"maximum supported length is {require_len}"
            )

        if length < require_len and short_policy.lower() != "padn":
            raise ValueError(
                f"Sei input {record.seq_id} has length {length}; "
                f"expected {require_len} unless padN is enabled"
            )

    assets = resolve_sei_assets(cfg)
    targets = read_targets(assets.targets)
    batch_size = int(getattr(cfg, "sei_batch_size", 128) or 128)
    device = resolve_device(str(getattr(cfg, "sei_device", "auto") or "auto"))

    log.info(
        "sei_local: using assets root=%s weights=%s targets=%d device=%s require_len=%d short_policy=%s",
        assets.root,
        assets.weights,
        len(targets),
        device,
        require_len,
        short_policy,
    )

    model = load_sei_model(
        assets=assets,
        device=device,
        n_targets=len(targets),
        sequence_length=require_len,
    )

    subchunk_size = max(1, int(getattr(cfg, "deepsea_chunk_size", 100) or 100))
    finished_parts: list[pd.DataFrame] = []

    for sub_idx in range(0, len(records), subchunk_size):
        sub_records = records[sub_idx : sub_idx + subchunk_size]
        sub_num = sub_idx // subchunk_size
        paths = cache_paths(root, prefix=cfg.prefix, input_tag=input_tag, sub_idx=sub_num)

        if bool(getattr(cfg, "resume", True)) and paths.h5_path.exists() and paths.meta_path.exists():
            log.info("sei_local: reuse cached predictions (%s)", paths.h5_path.name)
            finished_parts.append(cached_df_from_paths(paths))
            continue

        seq_ids = [r.seq_id for r in sub_records]
        seqs = [
            normalize_seq_for_sei(r.seq, require_len=require_len, short_policy=short_policy)
            for r in sub_records
        ]
        preds = predict_profiles(model, seqs, batch_size=batch_size, device=device)
        df = build_prediction_df(seq_ids, preds, targets)

        if bool(getattr(cfg, "sei_write_h5_cache", True)):
            write_h5_cache(paths.h5_path, seq_ids=seq_ids, preds=preds, targets=targets)
        write_meta_json(
            paths.meta_path,
            {
                "backend": "sei_local",
                "input_tag": input_tag,
                "sub_idx": sub_num,
                "n_records": len(seq_ids),
                "weights": str(assets.weights),
                "targets": str(assets.targets),
                "require_len": require_len,
                "short_policy": short_policy,
                "device": device,
                "batch_size": batch_size,
            },
        )
        finished_parts.append(df)

    merged = pd.concat(finished_parts, axis=0, ignore_index=True) if finished_parts else pd.DataFrame({"seq_id": []})
    order_map = {r.seq_id: i for i, r in enumerate(records)}
    merged["_ord"] = merged["seq_id"].map(order_map)
    merged = merged.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)
    return merged
