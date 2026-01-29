from __future__ import annotations

import logging
from pathlib import Path


def init_logging(log_level: str, log_file: Path, outdir: Path, prefix: str) -> Path:
    """
    log_file default is ".out/log".
    If log_file looks like a directory (no suffix or ends with '/'), write to:
      {outdir}/{log_file}/{prefix}.log
    Otherwise treat as an explicit file path (relative to outdir if not absolute).
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Interpret log_file
    lf = Path(log_file)
    if not lf.is_absolute():
        lf = outdir / lf

    # Directory-like if: no suffix OR endswith 'log' but is intended as folder name.
    # We apply a simple rule: if path has no suffix, treat as dir.
    if lf.suffix == "":
        lf.mkdir(parents=True, exist_ok=True)
        lf = lf / f"{prefix}.log"
    else:
        lf.parent.mkdir(parents=True, exist_ok=True)

    # Configure root logger
    level = getattr(logging, log_level.upper(), logging.INFO)
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s [%(name)s] %(message)s",
        handlers=[
            logging.FileHandler(lf),
            logging.StreamHandler(),
        ],
    )
    logging.getLogger("seqfeat").setLevel(level)
    logging.getLogger().info("Logging initialized: %s", str(lf))
    return lf

