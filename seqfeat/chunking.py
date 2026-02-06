from __future__ import annotations

import json
import os
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import pandas as pd


@dataclass(frozen=True)
class ChunkSpec:
    chunk_id: int
    row_start: int
    row_end: int  # inclusive
    dir: str      # chunk output directory


def chunk_bounds(n_rows: int, chunk_size: int) -> List[Tuple[int, int]]:
    if chunk_size <= 0:
        raise ValueError("chunk_size must be positive")
    bounds = []
    start = 0
    while start < n_rows:
        end = min(n_rows - 1, start + chunk_size - 1)
        bounds.append((start, end))
        start = end + 1
    return bounds


def make_chunks(prefix: str, outdir: Path, n_rows: int, chunk_size: int) -> List[ChunkSpec]:
    root = Path(outdir) / ".out" / "chunks" / prefix
    root.mkdir(parents=True, exist_ok=True)
    specs: List[ChunkSpec] = []
    for i, (s, e) in enumerate(chunk_bounds(n_rows, chunk_size)):
        cdir = root / f"chunk_{i:04d}"
        cdir.mkdir(parents=True, exist_ok=True)
        specs.append(ChunkSpec(chunk_id=i, row_start=s, row_end=e, dir=str(cdir)))
    return specs


def done_sentinel(chunk_dir: Path) -> Path:
    return Path(chunk_dir) / "DONE"


def mark_done(chunk_dir: Path) -> None:
    done_sentinel(chunk_dir).write_text("ok\n")


def is_done(chunk_dir: Path) -> bool:
    return done_sentinel(chunk_dir).exists()


def write_chunk_status(chunk_dir: Path, payload: Dict[str, Any]) -> None:
    (Path(chunk_dir) / "STATUS.json").write_text(json.dumps(payload, indent=2, default=str))


def read_id_map(path: Path) -> pd.DataFrame:
    # expected columns: seq_id, row_index, orig_id
    return pd.read_csv(path, sep="\t")


def slice_id_map(df_map: pd.DataFrame, row_start: int, row_end: int) -> pd.DataFrame:
    m = df_map[(df_map["row_index"] >= row_start) & (df_map["row_index"] <= row_end)].copy()
    # maintain stable order
    m = m.sort_values("row_index", kind="mergesort")
    return m


def executor_defaults_jobs() -> int:
    try:
        return max(1, min(8, os.cpu_count() or 1))
    except Exception:
        return 1
