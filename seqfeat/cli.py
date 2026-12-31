import typer
from enum import Enum
from pathlib import Path
from typing import List, Optional

from .model_types import Config
from .pipeline import audit_seqfeat, run_pipeline
from .logging_utils import init_logging
from .validate import validate_config


class ModeEnum(str, Enum):
    single = "single"
    paired = "paired"


class ExecutorEnum(str, Enum):
    serial = "serial"
    local = "local"
    slurm = "slurm"


class IndelPolicyEnum(str, Enum):
    skip = "skip"
    pad = "pad"
    allow = "allow"


class DeepSeaModelEnum(str, Enum):
    sei = "sei"
    deepsea = "deepsea"


class DeepSeaBackendEnum(str, Enum):
    api = "api"
    sei_local = "sei_local"


class AssemblyEnum(str, Enum):
    hg19 = "hg19"
    hg38 = "hg38"


class SeiInputModeEnum(str, Enum):
    auto = "auto"
    exact = "exact"
    pad = "pad"


class SeiShortPolicyEnum(str, Enum):
    error = "error"
    padN = "padN"


class SeiDeviceEnum(str, Enum):
    auto = "auto"
    cpu = "cpu"
    cuda = "cuda"


app = typer.Typer(
    add_completion=False,
    help=(
        "SeqFeat: sequence featurization CLI for single or paired inputs. "
        "Supports local and Slurm execution and feature families including "
        "polyrun, gc, kmer, fimo, dnashape, deepbind, and deepsea."
    ),
)


def _parse_csv_tokens(tokens: List[str]) -> List[str]:
    out: List[str] = []
    for tok in tokens:
        out.extend([p.strip() for p in str(tok).split(",") if p.strip()])
    seen, uniq = set(), []
    for x in out:
        if x not in seen:
            seen.add(x)
            uniq.append(x)
    return uniq


@app.callback(invoke_without_command=True)
def main(ctx: typer.Context):
    if ctx.invoked_subcommand is None:
        typer.echo(ctx.get_help())
        raise typer.Exit(0)


@app.command("run")
def run_cmd(
    mode: ModeEnum = typer.Option(
        ModeEnum.single,
        "--mode",
        help="Input mode: single or paired. Use paired when --input1 and --input2 are matched sequence sets.",
    ),
    genome: Optional[str] = typer.Option(
        None,
        "--genome",
        help="Genome or assembly label used by selected workflows; also used as fallback for DeepSEA assembly.",
    ),
    input1: Optional[Path] = typer.Option(
        None,
        "--input1",
        help="Primary input path. Typically a FASTA; may also be another supported input type handled by the pipeline.",
    ),
    input2: Optional[Path] = typer.Option(
        None,
        "--input2",
        help="Secondary input path for paired mode. Must correspond record-for-record with --input1.",
    ),
    features: List[str] = typer.Option(
        ...,
        "--features",
        help=(
            "Feature set(s) to run. Comma-separated or repeated, for example "
            "--features gc,kmer,fimo or --features gc --features kmer."
        ),
    ),
    motif_db: List[str] = typer.Option(
        [],
        "--motif-db",
        help=(
            "Motif database(s) for FIMO. Comma-separated or repeated. "
            "Examples: CIS_BP, ENCODE. Required when using feature=fimo."
        ),
    ),
    fimo_q_cutoff: float = typer.Option(
        0.05,
        "--fimo-q-cutoff",
        help="Q-value cutoff used for FIMO significant-hit summary outputs.",
    ),
    motif_species: str = typer.Option(
        "Homo_sapiens",
        "--motif-species",
        help="Species key inside the motif bundle for FIMO resources. Default: Homo_sapiens.",
    ),
    outdir: Path = typer.Option(
        Path("./out"),
        "--outdir",
        help="Output directory for feature tables, logs, and chunk artifacts.",
    ),
    prefix: Optional[str] = typer.Option(
        None,
        "--prefix",
        help="Output filename prefix. Defaults to the input stem, or 'dummy' in dummy mode.",
    ),
    write_per_feature_tables: bool = typer.Option(
        False,
        "--write-per-feature-tables/--no-write-per-feature-tables",
        help=(
            "Write top-level per-feature tables such as <prefix>_gc.tsv, "
            "<prefix>_kmer.tsv, <prefix>_fimo.tsv, and per-feature paired side/diff tables. "
            "Default is disabled to reduce final I/O, memory copies, and storage usage."
        ),
    ),
    write_side_tables: bool = typer.Option(
        False,
        "--write-side-tables/--no-write-side-tables",
        help=(
            "Write global paired side tables <prefix>.features.input1.tsv and "
            "<prefix>.features.input2.tsv. Default is disabled to reduce final I/O and memory copies."
        ),
    ),
    write_fimo_side_tables: bool = typer.Option(
        True,
        "--write-fimo-side-tables/--no-write-fimo-side-tables",
        help=(
            "Write top-level FIMO raw and significant-hit side tables. "
            "Disabling this suppresses bulky FIMO side deliverables only; "
            "FIMO-derived columns are still constructed internally, fixed-schema "
            "zero-filled, and included in final features.tsv / features.diff.tsv."
        ),
    ),
    dryrun: bool = typer.Option(
        False,
        "--dryrun/--no-dryrun",
        help="Validate configuration and prepare the run without executing feature extraction.",
    ),
    dummy: bool = typer.Option(
        False,
        "--dummy/--no-dummy",
        help="Generate dummy input data for testing/demo runs.",
    ),
    dummy_format: str = typer.Option(
        "fasta",
        "--dummy-format",
        help="Format for generated dummy input data.",
    ),
    dummy_n: int = typer.Option(
        10,
        "--dummy-n",
        help="Number of dummy sequences/records to generate.",
    ),
    dummy_len: int = typer.Option(
        200,
        "--dummy-len",
        help="Length of each dummy sequence.",
    ),
    dummy_seed: int = typer.Option(
        1,
        "--dummy-seed",
        help="Random seed for dummy input generation.",
    ),
    dummy_outdir: Optional[Path] = typer.Option(
        None,
        "--dummy-outdir",
        help="Directory for generated dummy inputs. Defaults to <outdir>/_dummy_inputs.",
    ),
    dummy_paired: bool = typer.Option(
        False,
        "--dummy-paired/--no-dummy-paired",
        help="Generate paired dummy inputs for testing paired mode.",
    ),
    keep_dummy: bool = typer.Option(
        True,
        "--keep-dummy/--no-keep-dummy",
        help="Keep generated dummy inputs after the run finishes.",
    ),
    sanitize: bool = typer.Option(
        True,
        "--sanitize/--no-sanitize",
        help="Sanitize input sequence names/content as required by downstream tools.",
    ),
    threads: int = typer.Option(
        1,
        "--threads",
        help="Threads used inside individual feature tasks. This is not the same as --jobs.",
    ),
    batch_size: int = typer.Option(
        256,
        "--batch-size",
        help="Internal batch size for applicable feature computations.",
    ),
    strict: bool = typer.Option(
        True,
        "--strict/--no-strict",
        help="Enable stricter validation and paired feature consistency checks where applicable.",
    ),
    asset_dir: Path = typer.Option(
        Path("./assets"),
        "--asset-dir",
        help="Directory containing downloaded or bundled feature assets.",
    ),
    no_auto_download: bool = typer.Option(
        False,
        "--no-auto-download/--no-no-auto-download",
        help="Disable automatic downloading of required assets.",
    ),
    seed: int = typer.Option(
        1,
        "--seed",
        help="General random seed for reproducible pipeline behavior where applicable.",
    ),
    log_level: str = typer.Option(
        "INFO",
        "--log-level",
        help="Logging level, for example DEBUG, INFO, WARNING, or ERROR.",
    ),
    log_file: Path = typer.Option(
        Path(".out/log"),
        "--log-file",
        help="Log destination path passed to logging initialization. Used as the base path/output target for run logs.",
    ),
    flank: int = typer.Option(
        150,
        "--flank",
        help="Flank length for VCF/TSV window extraction workflows.",
    ),
    indel_policy: IndelPolicyEnum = typer.Option(
        IndelPolicyEnum.skip,
        "--indel-policy",
        help="Indel handling policy for VCF/TSV inputs.",
    ),
    chunk_size: int = typer.Option(
        1000,
        "--chunk-size",
        help="Global SeqFeat chunk size used to split inputs into work units.",
    ),
    chunk_id: Optional[int] = typer.Option(
        None,
        "--chunk-id",
        help="Run only a single chunk id. Intended for internal/advanced use.",
    ),
    executor: ExecutorEnum = typer.Option(
        ExecutorEnum.serial,
        "--executor",
        help="Execution backend: serial=one task at a time, local=parallel local workers, slurm=submit chunk-feature jobs to Slurm.",
    ),
    jobs: int = typer.Option(
        1,
        "--jobs",
        help="Number of parallel local workers when --executor local.",
    ),
    slurm_max_jobs: int = typer.Option(
        100,
        "--slurm-max-jobs",
        help="Maximum number of Slurm chunk-feature jobs allowed in flight at once.",
    ),
    slurm_poll_every: int = typer.Option(
        15,
        "--slurm-poll-every",
        help="Seconds between Slurm queue polls when --executor slurm.",
    ),
    slurm_sbatch_args: str = typer.Option(
        "",
        "--slurm-sbatch-args",
        help=(
            "Extra arguments appended to sbatch. Pass as one quoted string, for example: "
            "\"--partition=p_ak1833_1 --cpus-per-task=2 --mem=8G --time=04:00:00\"."
        ),
    ),
    slurm_max_retries: int = typer.Option(
        1,
        "--slurm-max-retries",
        help="Maximum automatic retries per chunk-feature job for recoverable Slurm states.",
    ),
    slurm_retry_on: str = typer.Option(
        "PREEMPTED,NODE_FAIL",
        "--slurm-retry-on",
        help="Comma-separated Slurm terminal states to retry automatically, default PREEMPTED,NODE_FAIL.",
    ),
    no_final_merge: bool = typer.Option(
        False,
        "--no-final-merge/--final-merge",
        help=(
            "Run chunk/feature computation but skip the final in-wrapper merge. "
            "Use this to keep the wrapper lightweight for large Slurm runs."
        ),
    ),
    merge_only: bool = typer.Option(
        False,
        "--merge-only/--no-merge-only",
        help=(
            "Do not recompute chunks. Merge existing chunk/feature outputs into final tables. "
            "This still needs the original input arguments so SeqFeat can reconstruct the run plan."
        ),
    ),
    submit_merge_job: bool = typer.Option(
        False,
        "--submit-merge-job/--no-submit-merge-job",
        help=(
            "After Slurm child jobs finish, submit a separate Slurm merge/finalize job instead "
            "of merging inside the wrapper."
        ),
    ),
    merge_sbatch_args: str = typer.Option(
        "",
        "--merge-sbatch-args",
        help=(
            "Extra sbatch arguments for the separate merge job. If omitted, SeqFeat uses "
            "merge settings from --resource-profile or falls back to --slurm-sbatch-args."
        ),
    ),
    resource_profile: Optional[Path] = typer.Option(
        None,
        "--resource-profile",
        help=(
            "YAML or JSON file containing feature-specific Slurm resource settings, including "
            "chunk_size, child_cpus, child_mem, child_time, max_inflight, merge_mem, and merge_time."
        ),
    ),
    resume: bool = typer.Option(
        True,
        "--resume/--no-resume",
        help="Reuse existing completed chunk/feature outputs when possible.",
    ),
    kmer_k: int = typer.Option(
        5,
        "--kmer-k",
        help="k value for the k-mer counts feature.",
    ),

    dnashape_window_size: Optional[int] = typer.Option(
        None,
        "--dnashape-window-size",
        help=(
            "DNAshape-only fixed window size. When set, sequences longer than this value "
            "are center-truncated before DNAshapeR. Other feature families still use the full input sequence. "
            "Recommended production value for fixed-width positional DNAshape columns: 200."
        ),
    ),
    dnashape_center_policy: str = typer.Option(
        "middle",
        "--dnashape-center-policy",
        help=(
            "Centering policy for --dnashape-window-size. Current supported value: middle. "
            "In paired mode this assumes the variant is at the middle of each ref/alt sequence; "
            "in single mode it uses the sequence midpoint."
        ),
    ),
    deepbind_dir: Optional[Path] = typer.Option(
        None,
        "--deepbind-dir",
        help="Path to the DeepBind folder containing the executable and IDS files. Only used for feature=deepbind.",
    ),
    deepbind_exe: Optional[Path] = typer.Option(
        None,
        "--deepbind-exe",
        help="Path to the DeepBind executable. Only used for feature=deepbind.",
    ),
    deepbind_ids: Optional[Path] = typer.Option(
        None,
        "--deepbind-ids",
        help="Path to a DeepBind IDS file, for example HomoSapiens_SELEX_ChIP.IDS. Only used for feature=deepbind.",
    ),
    deepbind_zenodo_record: str = typer.Option(
        "18573851",
        "--deepbind-zenodo-record",
        help="Zenodo record id for DeepBind assets.",
    ),
    deepsea_model: DeepSeaModelEnum = typer.Option(
        DeepSeaModelEnum.sei,
        "--deepsea-model",
        help="DeepSEA/HumanBase model name to use.",
    ),
    deepsea_backend: DeepSeaBackendEnum = typer.Option(
        DeepSeaBackendEnum.api,
        "--deepsea-backend",
        help="DeepSEA backend: api=HumanBase submission, sei_local=local Sei inference.",
    ),
    deepsea_assembly: Optional[AssemblyEnum] = typer.Option(
        None,
        "--deepsea-assembly",
        help="Assembly for HumanBase submission.",
    ),
    deepsea_poll_every: int = typer.Option(
        15,
        "--deepsea-poll-every",
        help="Seconds between HumanBase job status polls in API mode.",
    ),
    deepsea_submit_timeout: int = typer.Option(
        120,
        "--deepsea-submit-timeout",
        help="HTTP timeout in seconds for DeepSEA job submission in API mode.",
    ),
    deepsea_download_timeout: int = typer.Option(
        600,
        "--deepsea-download-timeout",
        help="HTTP timeout in seconds for downloading DeepSEA predictions in API mode.",
    ),
    deepsea_resubmit_on_mismatch: bool = typer.Option(
        False,
        "--deepsea-resubmit-on-mismatch/--no-deepsea-resubmit-on-mismatch",
        help="Resubmit when returned prediction IDs do not match submitted FASTA IDs.",
    ),
    deepsea_max_retries: int = typer.Option(
        2,
        "--deepsea-max-retries",
        help="Maximum number of resubmissions after a DeepSEA ID mismatch.",
    ),
    deepsea_chunk_size: int = typer.Option(
        100,
        "--deepsea-chunk-size",
        help="DeepSEA-specific internal chunk size. Global --chunk-size is ignored for DeepSEA feature execution.",
    ),
    deepsea_max_inflight: int = typer.Option(
        2,
        "--deepsea-max-inflight",
        help="Maximum number of DeepSEA internal jobs allowed in flight at once.",
    ),
    deepsea_submit_spacing: int = typer.Option(
        20,
        "--deepsea-submit-spacing",
        help="Minimum seconds between DeepSEA internal submissions.",
    ),
    sei_dir: Optional[Path] = typer.Option(
        None,
        "--sei-dir",
        help="Path to the local Sei bundle root. Only used when --deepsea-backend sei_local.",
    ),
    sei_model_py: Optional[Path] = typer.Option(
        None,
        "--sei-model-py",
        help="Path to Sei model/sei.py. Only used when --deepsea-backend sei_local.",
    ),
    sei_weights: Optional[Path] = typer.Option(
        None,
        "--sei-weights",
        help="Path to the trained Sei checkpoint. Only used when --deepsea-backend sei_local.",
    ),
    sei_targets: Optional[Path] = typer.Option(
        None,
        "--sei-targets",
        help="Path to Sei model/target.names. Only used when --deepsea-backend sei_local.",
    ),
    sei_seqclass_names: Optional[Path] = typer.Option(
        None,
        "--sei-seqclass-names",
        help="Path to Sei model/seqclass.names. Only used when --deepsea-backend sei_local.",
    ),
    sei_resources_dir: Optional[Path] = typer.Option(
        None,
        "--sei-resources-dir",
        help="Path to extracted Sei resources directory. Only used when --deepsea-backend sei_local.",
    ),
    sei_reference_fasta: Optional[Path] = typer.Option(
        None,
        "--sei-reference-fasta",
        help="Explicit hg19/hg38 FASTA path for future genomic-window mode. Only used when --deepsea-backend sei_local.",
    ),
    sei_model_zenodo_record: str = typer.Option(
        "4906997",
        "--sei-model-zenodo-record",
        help="Zenodo record id for Sei model assets.",
    ),
    sei_resources_zenodo_record: str = typer.Option(
        "4906962",
        "--sei-resources-zenodo-record",
        help="Zenodo record id for Sei resources assets.",
    ),
    sei_input_mode: SeiInputModeEnum = typer.Option(
        SeiInputModeEnum.auto,
        "--sei-input-mode",
        help="Input handling mode for local Sei inference.",
    ),
    sei_short_policy: SeiShortPolicyEnum = typer.Option(
        SeiShortPolicyEnum.error,
        "--sei-short-policy",
        help="Behavior for short local Sei inputs.",
    ),
    sei_device: SeiDeviceEnum = typer.Option(
        SeiDeviceEnum.auto,
        "--sei-device",
        help="Device for local Sei inference.",
    ),
    sei_batch_size: int = typer.Option(
        128,
        "--sei-batch-size",
        help="Batch size for local Sei inference.",
    ),
    sei_num_workers: int = typer.Option(
        0,
        "--sei-num-workers",
        help="Torch DataLoader workers for local Sei inference.",
    ),
    sei_require_len: int = typer.Option(
        4096,
        "--sei-require-len",
        help="Required input length for local Sei inference.",
    ),
    sei_write_h5_cache: bool = typer.Option(
        True,
        "--sei-write-h5-cache/--no-sei-write-h5-cache",
        help="Write local Sei subchunk predictions to HDF5 cache.",
    ),
):
    """
    Run SeqFeat on single or paired sequence inputs.

    Minimum usage:
      Single mode:
        seqfeat run --input1 <fa> --features <...> --outdir <dir>

      Paired mode:
        seqfeat run --input1 <fa1> --input2 <fa2> --mode paired --features <...> --outdir <dir>

    Execution modes:
      serial = one task at a time
      local  = parallel local workers controlled by --jobs
      slurm  = submit per-chunk/per-feature jobs to Slurm

    Examples:
      seqfeat run --input1 seqs.fa --features gc,kmer --outdir out --executor local --jobs 4

      seqfeat run --input1 alt.fa --input2 ref.fa --mode paired --features fimo,gc --motif-db CIS_BP --outdir out

      seqfeat run --input1 seqs.fa --features deepsea --outdir out --executor slurm --slurm-sbatch-args "--partition=mem --cpus-per-task=4 --mem=24G --time=04:00:00"
    """
    feats = _parse_csv_tokens(features)
    motif_dbs = _parse_csv_tokens(motif_db) if motif_db else []

    if prefix is None:
        prefix_ = "dummy" if dummy else (input1.stem if input1 else "run")
    else:
        prefix_ = prefix

    if dummy_outdir is None:
        dummy_outdir_ = outdir / "_dummy_inputs"
    else:
        dummy_outdir_ = dummy_outdir

    _init_result = init_logging(log_level=log_level, log_file=log_file, outdir=outdir, prefix=prefix_)
    if isinstance(_init_result, tuple) and len(_init_result) == 2:
        user_log_path, _verbose_log_path = _init_result
    else:
        user_log_path = log_file

    cfg = Config(
        mode=mode.value,
        genome=genome,
        input1=input1,
        input2=input2,
        features=feats,
        outdir=outdir,
        prefix=prefix_,
        write_per_feature_tables=write_per_feature_tables,
        write_side_tables=write_side_tables,
        write_fimo_side_tables=write_fimo_side_tables,
        dryrun=dryrun,
        dummy=dummy,
        dummy_format=dummy_format,
        dummy_n=dummy_n,
        dummy_len=dummy_len,
        dummy_seed=dummy_seed,
        dummy_outdir=dummy_outdir_,
        dummy_paired=dummy_paired,
        keep_dummy=keep_dummy,
        sanitize=sanitize,
        threads=threads,
        batch_size=batch_size,
        strict=strict,
        asset_dir=asset_dir,
        no_auto_download=no_auto_download,
        seed=seed,
        log_level=log_level,
        log_file=user_log_path,
        flank=flank,
        indel_policy=indel_policy.value,
        chunk_size=chunk_size,
        chunk_id=chunk_id,
        executor=executor.value,
        jobs=jobs,
        resume=resume,
        slurm_max_jobs=slurm_max_jobs,
        slurm_poll_every=slurm_poll_every,
        slurm_sbatch_args=(slurm_sbatch_args or None),
        slurm_max_retries=slurm_max_retries,
        slurm_retry_on=slurm_retry_on,
        no_final_merge=no_final_merge,
        merge_only=merge_only,
        submit_merge_job=submit_merge_job,
        merge_sbatch_args=(merge_sbatch_args or None),
        resource_profile=resource_profile,
        motif_db=motif_dbs if motif_dbs else None,
        motif_species=motif_species,
        fimo_q_cutoff=fimo_q_cutoff,
        kmer_k=kmer_k,
        dnashape_window_size=dnashape_window_size,
        dnashape_center_policy=dnashape_center_policy,
        deepbind_dir=str(deepbind_dir) if deepbind_dir else None,
        deepbind_exe=str(deepbind_exe) if deepbind_exe else None,
        deepbind_ids=str(deepbind_ids) if deepbind_ids else None,
        deepbind_zenodo_record=deepbind_zenodo_record,
        deepsea_model=deepsea_model.value,
        deepsea_backend=deepsea_backend.value,
        deepsea_assembly=deepsea_assembly.value if deepsea_assembly else None,
        deepsea_poll_every=deepsea_poll_every,
        deepsea_submit_timeout=deepsea_submit_timeout,
        deepsea_download_timeout=deepsea_download_timeout,
        deepsea_resubmit_on_mismatch=deepsea_resubmit_on_mismatch,
        deepsea_max_retries=deepsea_max_retries,
        deepsea_chunk_size=deepsea_chunk_size,
        deepsea_max_inflight=deepsea_max_inflight,
        deepsea_submit_spacing=deepsea_submit_spacing,
        sei_dir=str(sei_dir) if sei_dir else None,
        sei_model_py=str(sei_model_py) if sei_model_py else None,
        sei_weights=str(sei_weights) if sei_weights else None,
        sei_targets=str(sei_targets) if sei_targets else None,
        sei_seqclass_names=str(sei_seqclass_names) if sei_seqclass_names else None,
        sei_resources_dir=str(sei_resources_dir) if sei_resources_dir else None,
        sei_reference_fasta=str(sei_reference_fasta) if sei_reference_fasta else None,
        sei_model_zenodo_record=sei_model_zenodo_record,
        sei_resources_zenodo_record=sei_resources_zenodo_record,
        sei_input_mode=sei_input_mode.value,
        sei_short_policy=sei_short_policy.value,
        sei_device=sei_device.value,
        sei_batch_size=sei_batch_size,
        sei_num_workers=sei_num_workers,
        sei_require_len=sei_require_len,
        sei_write_h5_cache=sei_write_h5_cache,
    )
    validate_config(cfg)
    rc = run_pipeline(cfg)
    if rc:
        raise typer.Exit(code=rc)


@app.command("audit")
def audit_cmd(
    outdir: Path = typer.Option(
        ...,
        "--outdir",
        help="SeqFeat output directory to audit.",
    ),
    prefix: str = typer.Option(
        ...,
        "--prefix",
        help="Prefix of the SeqFeat run.",
    ),
):
    """Audit final tables and planned feature chunks."""
    from .audit import audit_run

    try:
        report, passed = audit_run(outdir, prefix)
    except Exception as exc:
        typer.echo(f"Audit error: {exc}", err=True)
        raise typer.Exit(code=2)

    typer.echo(f"Audit report: {report}")
    typer.echo(f"Overall status: {'PASS' if passed else 'FAIL'}")

    if not passed:
        raise typer.Exit(code=1)


if __name__ == "__main__":
    app()