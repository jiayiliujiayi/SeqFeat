from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Literal, Dict, Any


Mode = Literal["single", "paired"]
Genome = Literal["hg19", "hg38"]
Executor = Literal["serial", "local", "slurm"]
DeepSeaModel = Literal["sei", "deepsea"]
DeepSeaBackend = Literal["api", "sei_local"]
SeiInputMode = Literal["auto", "exact", "pad"]
SeiShortPolicy = Literal["error", "padN"]
SeiDevice = Literal["auto", "cpu", "cuda"]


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

    # VCF TSV normalization
    flank: int
    indel_policy: str

    # Final output control
    write_per_feature_tables: bool = False
    write_side_tables: bool = False
    write_fimo_side_tables: bool = True

    # Chunking / execution
    chunk_size: int = 1000
    chunk_id: Optional[int] = None
    executor: Executor = "serial"
    jobs: int = 1
    resume: bool = True

    # Slurm
    slurm_max_jobs: int = 100
    slurm_poll_every: int = 15
    slurm_sbatch_args: Optional[str] = None
    slurm_max_retries: int = 1
    slurm_retry_on: str = "PREEMPTED,NODE_FAIL"


    # Final merge / production hardening
    no_final_merge: bool = False
    merge_only: bool = False
    submit_merge_job: bool = False
    merge_sbatch_args: Optional[str] = None
    resource_profile: Optional[Path] = None
    resource_profile_data: Optional[Dict[str, Any]] = None

    # Motifs (for FIMO)
    motif_db: List[str] | None = None
    motif_species: str = "Homo_sapiens"
    fimo_q_cutoff: float = 0.05

    # kmer counts
    kmer_k: int = 5

    # DNAshape fixed-window preprocessing
    dnashape_window_size: Optional[int] = None
    dnashape_center_policy: str = "middle"

    # deepbind
    deepbind_dir: Optional[str] = None
    deepbind_exe: Optional[str] = None
    deepbind_ids: Optional[str] = None
    deepbind_zenodo_record: str = "18573851"

    # DeepSEA / Sei API backend (existing behavior)
    deepsea_model: DeepSeaModel = "sei"
    deepsea_assembly: Optional[Genome] = None
    deepsea_poll_every: int = 15
    deepsea_submit_timeout: int = 120
    deepsea_download_timeout: int = 600
    deepsea_resubmit_on_mismatch: bool = False
    deepsea_max_retries: int = 2
    deepsea_chunk_size: int = 100
    deepsea_max_inflight: int = 2
    deepsea_submit_spacing: int = 20

    # DeepSEA / Sei backend selection
    deepsea_backend: DeepSeaBackend = "api"

    # Local Sei asset overrides
    sei_dir: Optional[str] = None
    sei_model_py: Optional[str] = None
    sei_weights: Optional[str] = None
    sei_targets: Optional[str] = None
    sei_seqclass_names: Optional[str] = None
    sei_resources_dir: Optional[str] = None
    sei_reference_fasta: Optional[str] = None

    # Local Sei asset sources
    sei_model_zenodo_record: str = "4906997"
    sei_resources_zenodo_record: str = "4906962"

    # Local Sei runtime controls
    sei_input_mode: SeiInputMode = "auto"
    sei_short_policy: SeiShortPolicy = "error"
    sei_device: SeiDevice = "auto"
    sei_batch_size: int = 128
    sei_num_workers: int = 0
    sei_require_len: int = 4096
    sei_write_h5_cache: bool = True
