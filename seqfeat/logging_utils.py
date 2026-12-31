from __future__ import annotations

import logging
import sys
import time
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Optional


class _MaxLevelFilter(logging.Filter):
    def __init__(self, max_level: int) -> None:
        super().__init__()
        self.max_level = max_level

    def filter(self, record: logging.LogRecord) -> bool:
        return record.levelno <= self.max_level


def _coerce_log_level(log_level: object, verbose: bool = True) -> int:
    if isinstance(log_level, int):
        return log_level
    if isinstance(log_level, str):
        value = getattr(logging, log_level.upper(), None)
        if isinstance(value, int):
            return value
    return logging.INFO if verbose else logging.WARNING


def init_logging(
    outdir: Path,
    prefix: str,
    *,
    log_file: Optional[Path] = None,
    verbose: bool = True,
    log_level: Optional[object] = None,
    **kwargs,
) -> tuple[Path, Path]:
    outdir = Path(outdir)
    log_dir = outdir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    verbose_log = log_dir / f"{prefix}.seqfeat.log"

    root = logging.getLogger()
    root.setLevel(logging.DEBUG)

    for h in list(root.handlers):
        root.removeHandler(h)
        try:
            h.close()
        except Exception:
            pass

    fmt = logging.Formatter("%(asctime)s %(levelname)s [%(name)s] %(message)s")

    fh = logging.FileHandler(verbose_log)
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)
    root.addHandler(fh)

    console_level = _coerce_log_level(log_level, verbose=verbose)
    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(console_level)
    ch.setFormatter(fmt)
    root.addHandler(ch)

    logging.info("Verbose logging initialized: %s", verbose_log)

    if log_file is not None:
        log_path = Path(log_file)
        if log_path.suffix:
            progress_path = log_path
            progress_path.parent.mkdir(parents=True, exist_ok=True)
        else:
            log_path.mkdir(parents=True, exist_ok=True)
            progress_path = log_path / f"{prefix}.progress.log"
    else:
        progress_dir = outdir / "progress_logs"
        progress_dir.mkdir(parents=True, exist_ok=True)
        progress_path = progress_dir / f"{prefix}.progress.log"

    logging.info("User progress log initialized: %s", progress_path)
    return progress_path, verbose_log

@dataclass
class ProgressLogger:
    path: Path
    total: int
    completed: int = 0
    started_at: float = field(default_factory=time.time)

    def _append(self, message: str) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.path, "a", encoding="utf-8") as fh:
            fh.write(message.rstrip() + "\n")

    def header(
        self,
        *,
        prefix: str,
        mode: str,
        n_records: int,
        executor: str,
        n_chunks: Optional[int] = None,
        n_features: Optional[int] = None,
        total_tasks: Optional[int] = None,
        n_chunk_pairs: Optional[int] = None,
        n_chunk_side_units: Optional[int] = None,
        **kwargs,
    ) -> None:
        started_str = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        total_tasks_val = total_tasks if total_tasks is not None else self.total

        self._append("SeqFeat progress report")
        self._append(f"Run started         : {started_str}")
        self._append(f"Prefix              : {prefix}")
        self._append(f"Mode                : {mode}")
        self._append(f"Sequences           : {n_records}")

        if n_chunk_pairs is not None:
            self._append(f"Chunk pairs         : {n_chunk_pairs}")
        elif n_chunks is not None:
            self._append(f"Chunks              : {n_chunks}")

        if n_chunk_side_units is not None:
            self._append(f"Chunk-side units    : {n_chunk_side_units}")

        if n_features is not None:
            self._append(f"Feature families    : {n_features}")

        self._append(f"Total tasks         : {total_tasks_val}")
        self._append(f"Executor            : {executor}")
        self._append("")

    def note(self, text: str) -> None:
        self._append(text)

    def feature_start(self, name: str, index: int) -> float:
        pct = 100.0 * (index - 1) / self.total if self.total else 100.0
        stamp = time.time()
        wall = datetime.now().strftime("%H:%M:%S")
        self._append(f"[{index}/{self.total} | {pct:5.1f}%] {wall} START    {name}")
        return stamp

    def feature_done(
        self,
        name: str,
        index: int,
        start_ts: float,
        detail: Optional[str] = None,
    ) -> None:
        self.completed += 1
        pct = 100.0 * self.completed / self.total if self.total else 100.0
        elapsed = time.time() - start_ts
        wall = datetime.now().strftime("%H:%M:%S")
        msg = f"[{index}/{self.total} | {pct:5.1f}%] {wall} FINISHED {name} ({elapsed:.1f}s)"
        if detail:
            msg += f" | {detail}"
        self._append(msg)

    def feature_skip(self, name: str, index: int, reason: str) -> None:
        self.completed += 1
        pct = 100.0 * self.completed / self.total if self.total else 100.0
        wall = datetime.now().strftime("%H:%M:%S")
        self._append(f"[{index}/{self.total} | {pct:5.1f}%] {wall} SKIPPED  {name} | {reason}")

    def feature_fail(
        self,
        name: str,
        index: int,
        start_ts: Optional[float],
        error: str,
    ) -> None:
        self.completed += 1
        pct = 100.0 * self.completed / self.total if self.total else 100.0
        wall = datetime.now().strftime("%H:%M:%S")
        if start_ts is not None:
            elapsed = time.time() - start_ts
            self._append(f"[{index}/{self.total} | {pct:5.1f}%] {wall} FAILED   {name} ({elapsed:.1f}s) | {error}")
        else:
            self._append(f"[{index}/{self.total} | {pct:5.1f}%] {wall} FAILED   {name} | {error}")

    def summary(self, *, status: str = "DONE") -> None:
        total_elapsed = time.time() - self.started_at
        finished_str = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        self._append("")
        self._append(f"Run status          : {status}")
        self._append(f"Run ended           : {finished_str}")
        self._append(f"Completed tasks     : {self.completed}/{self.total}")
        self._append(f"Elapsed             : {total_elapsed:.1f}s")
