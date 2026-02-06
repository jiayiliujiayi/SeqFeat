from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Literal


Mode = Literal["single", "paired"]
Genome = Literal["hg19", "hg38"]
Executor = Literal["serial", "local", "slurm"]


@dataclass(frozen=True)
class Config:
    # Required (normal mode)
    mode: Mode
    genome: Optional[Genome]
    input1: Optional[Path]
    input2: Optional[Path]

    # Feature selection
    features: List[str]

    # Output control
    outdir: Path
    prefix: str

    # Execution controls
    dryrun: bool
    dummy: bool
    dummy_format: str
    dummy_n: int
    dummy_len: int
    dummy_seed: int
    dummy_outdir: Path
    dummy_paired: bool
    keep_dummy: bool

    # Sanitization
    sanitize: bool

    # Performance
    threads: int
    batch_size: int

    # Validation / strictness
    strict: bool

    # Assets
    asset_dir: Path
    no_auto_download: bool

    # Reproducibility
    seed: int

    # Logging
    log_level: str
    log_file: Path

    # flanking
    flank: int
    indel_policy: str

    # Chunking / execution backend (portable; Slurm optional)
    chunk_size: int = 1000
    chunk_id: Optional[int] = None
    executor: Executor = "serial"
    jobs: int = 0
    resume: bool = True

    # Feature assets
    motif_db: Optional[Path] = None
