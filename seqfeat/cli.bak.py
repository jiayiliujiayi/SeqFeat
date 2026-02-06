import typer
from pathlib import Path
from typing import List, Optional

from .model_types import Config
from .pipeline import run_pipeline
from .logging_utils import init_logging

app = typer.Typer(add_completion=False, help="seqfeat: sequence featurizer (Typer CLI)")

def _parse_features(tokens: List[str]) -> List[str]:
    out: List[str] = []
    for tok in tokens:
        out.extend([p.strip() for p in tok.split(",") if p.strip()])
    seen, uniq = set(), []
    for f in out:
        if f not in seen:
            seen.add(f)
            uniq.append(f)
    return uniq

@app.callback(invoke_without_command=True)
def main(ctx: typer.Context):
    # If user just runs `seqfeat`, show help
    if ctx.invoked_subcommand is None:
        typer.echo(ctx.get_help())
        raise typer.Exit(0)

@app.command("run")
def run_cmd(
    mode: str = typer.Option("single"),
    genome: Optional[str] = typer.Option(None),
    input1: Optional[Path] = typer.Option(None),
    input2: Optional[Path] = typer.Option(None),
    features: List[str] = typer.Option(..., "--features"),
    outdir: Path = typer.Option(Path("./out")),
    prefix: Optional[str] = typer.Option(None),

    # execution
    dryrun: bool = typer.Option(False),
    strict: bool = typer.Option(True, "--strict/--no-strict"),
    seed: int = typer.Option(1),
    log_level: str = typer.Option("INFO"),
    log_file: Path = typer.Option(Path(".out/log")),

    # chunking / executors (portable)
    chunk_size: int = typer.Option(1000, help="Number of entries per chunk (default: 1000)"),
    chunk_id: Optional[int] = typer.Option(None, help="Run a single chunk by id (0-based)"),
    executor: str = typer.Option("serial", help="Chunk executor: serial|local|slurm"),
    jobs: int = typer.Option(0, help="Parallel workers for executor=local (0 => auto)"),
    resume: bool = typer.Option(True, "--resume/--no-resume", help="Skip chunks with DONE marker"),

    # FIMO / motif assets
    motif_db: Optional[Path] = typer.Option(None, help="MEME motif database (.meme) path for FIMO"),

    # dummy
    dummy: bool = typer.Option(False),
    dummy_format: str = typer.Option("fasta"),
    dummy_n: int = typer.Option(10),
    dummy_len: int = typer.Option(200),
    dummy_seed: int = typer.Option(1),
    dummy_outdir: Optional[Path] = typer.Option(None),
    dummy_paired: bool = typer.Option(False),
    keep_dummy: bool = typer.Option(True, "--keep-dummy/--no-keep-dummy"),

    # preprocessing
    sanitize: bool = typer.Option(True, "--sanitize/--no-sanitize"),
    threads: int = typer.Option(1),
    batch_size: int = typer.Option(256),

    # assets
    asset_dir: Path = typer.Option(Path("./assets")),
    no_auto_download: bool = typer.Option(False),

    # VCF TSV normalization controls
    flank: int = typer.Option(150, help="Flank length for VCF TSV window extraction"),
    indel_policy: str = typer.Option("skip", help="Indel policy for VCF TSV: skip|pad|allow"),
):
    feats = _parse_features(features)

    if prefix is None:
        prefix_ = "dummy" if dummy else (input1.stem if input1 else "run")
    else:
        prefix_ = prefix

    if dummy_outdir is None:
        dummy_outdir_ = outdir / "_dummy_inputs"
    else:
        dummy_outdir_ = dummy_outdir

    init_logging(log_level=log_level, log_file=log_file, outdir=outdir, prefix=prefix_)

    # Normalize executor value (helpful when users pass 'LOCAL' etc.)
    executor_ = (executor or "serial").strip().lower()
    if executor_ not in {"serial", "local", "slurm"}:
        raise typer.BadParameter("executor must be one of: serial, local, slurm")

    cfg = Config(
        mode=mode,
        genome=genome,
        input1=input1,
        input2=input2,
        features=feats,
        outdir=outdir,
        prefix=prefix_,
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
        log_file=log_file,
        flank=flank,
        indel_policy=indel_policy,

        # new fields (your Config should add these; pipeline has getattr fallbacks)
        chunk_size=chunk_size,
        chunk_id=chunk_id,
        executor=executor_,
        jobs=jobs,
        resume=resume,
        motif_db=str(motif_db) if motif_db is not None else None,
    )

    raise typer.Exit(run_pipeline(cfg))
