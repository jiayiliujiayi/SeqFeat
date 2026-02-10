import typer
from pathlib import Path
from typing import List, Optional

from .model_types import Config
from .pipeline import run_pipeline
from .logging_utils import init_logging

app = typer.Typer(add_completion=False, help="seqfeat: sequence featurizer (Typer CLI)")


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
    mode: str = typer.Option("single"),
    genome: Optional[str] = typer.Option(None),
    input1: Optional[Path] = typer.Option(None),
    input2: Optional[Path] = typer.Option(None),
    features: List[str] = typer.Option(..., "--features", help="Comma-separated or repeated, e.g. --features fimo,polyrun"),
    motif_db: List[str] = typer.Option([], "--motif-db", help="Motif DB(s): CIS_BP, ENCODE. Comma-separated or repeated."),
    fimo_q_cutoff: float = typer.Option(
    0.05,
    "--fimo-q-cutoff",
    help="FIMO significant hit cutoff on q-value for *_sig_hits_score.tsv outputs.",
    ),
    motif_species: str = typer.Option("Homo_sapiens", "--motif-species", help="Species key inside motif bundle (default Homo_sapiens)"),
    outdir: Path = typer.Option(Path("./out")),
    prefix: Optional[str] = typer.Option(None),
    dryrun: bool = typer.Option(False, "--dryrun/--no-dryrun"),
    dummy: bool = typer.Option(False, "--dummy/--no-dummy"),
    dummy_format: str = typer.Option("fasta"),
    dummy_n: int = typer.Option(10),
    dummy_len: int = typer.Option(200),
    dummy_seed: int = typer.Option(1),
    dummy_outdir: Optional[Path] = typer.Option(None),
    dummy_paired: bool = typer.Option(False, "--dummy-paired/--no-dummy-paired"),
    keep_dummy: bool = typer.Option(True, "--keep-dummy/--no-keep-dummy"),
    sanitize: bool = typer.Option(True, "--sanitize/--no-sanitize"),
    threads: int = typer.Option(1),
    batch_size: int = typer.Option(256),
    strict: bool = typer.Option(True, "--strict/--no-strict"),
    asset_dir: Path = typer.Option(Path("./assets")),
    no_auto_download: bool = typer.Option(False, "--no-auto-download/--no-no-auto-download"),
    seed: int = typer.Option(1),
    log_level: str = typer.Option("INFO"),
    log_file: Path = typer.Option(Path(".out/log")),
    flank: int = typer.Option(150, help="Flank length for VCF TSV window extraction"),
    indel_policy: str = typer.Option("skip", help="Indel policy for VCF TSV: skip|pad|allow"),
    chunk_size: int = typer.Option(1000, "--chunk-size"),
    executor: str = typer.Option("serial", "--executor", help="serial|local|slurm"),
    jobs: int = typer.Option(1, "--jobs", help="Local parallel workers (executor=local)"),
    resume: bool = typer.Option(True, "--resume/--no-resume"),
    kmer_k: int = typer.Option(5, "--kmer-k", help="k for k-mer counts feature (default 5).",),
    deepbind_dir: Optional[Path] = typer.Option(None, "--deepbind-dir", help="Path to DeepBind folder (contains deepbind executable and *.IDS)."),
    deepbind_exe: Optional[Path] = typer.Option(None, "--deepbind-exe", help="Path to deepbind executable."),
    deepbind_ids: Optional[Path] = typer.Option(None, "--deepbind-ids", help="Path to DeepBind IDS file (e.g., HomoSapiens_SELEX_ChIP.IDS)."),
    deepbind_zenodo_record: str = typer.Option("18573851", "--deepbind-zenodo-record", help="Zenodo record id for DeepBind assets."),
    
):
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

    init_logging(log_level=log_level, log_file=log_file, outdir=outdir, prefix=prefix_)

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
        chunk_size=chunk_size,
        executor=executor,
        jobs=jobs,
        resume=resume,
        motif_db=motif_dbs if motif_dbs else None,
        motif_species=motif_species,
        fimo_q_cutoff=fimo_q_cutoff,
        kmer_k=kmer_k,
        deepbind_dir=str(deepbind_dir) if deepbind_dir else None,
        deepbind_exe=str(deepbind_exe) if deepbind_exe else None,
        deepbind_ids=str(deepbind_ids) if deepbind_ids else None,
        deepbind_zenodo_record=deepbind_zenodo_record,
    )

    raise typer.Exit(run_pipeline(cfg))
