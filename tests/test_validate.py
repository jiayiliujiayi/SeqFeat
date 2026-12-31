from __future__ import annotations

from dataclasses import fields
from pathlib import Path

import pytest
from typer.testing import CliRunner

from seqfeat.cli import app
from seqfeat.model_types import Config
from seqfeat.validate import validate_config


runner = CliRunner()


def _write_fasta(path: Path) -> Path:
    path.write_text(">seq1\nACGTACGTACGT\n")
    return path


def _write_bed(path: Path) -> Path:
    path.write_text("chr1\t100\t120\tpeak1\n")
    return path


def _write_vcf_tsv(path: Path) -> Path:
    path.write_text("chr1\t101\tvar1\tA\tG\n")
    return path


def _base_config_kwargs(tmp_path: Path) -> dict:
    """
    Build a config kwargs dict that adapts to the current Config dataclass.
    This keeps the tests resilient to small config-surface changes.
    """
    fasta = _write_fasta(tmp_path / "input.fa")
    outdir = tmp_path / "out"
    outdir.mkdir(exist_ok=True)

    values = {
        "mode": "single",
        "genome": None,
        "input1": fasta,
        "input2": None,
        "features": ["gc"],
        "outdir": outdir,
        "prefix": "testrun",
        "dryrun": False,
        "dummy": False,
        "dummy_format": "fasta",
        "dummy_n": 10,
        "dummy_len": 200,
        "dummy_seed": 1,
        "dummy_outdir": outdir / "_dummy_inputs",
        "dummy_paired": False,
        "keep_dummy": True,
        "sanitize": True,
        "threads": 1,
        "batch_size": 32,
        "strict": True,
        "asset_dir": tmp_path / "assets",
        "no_auto_download": True,
        "seed": 1,
        "log_level": "INFO",
        "log_file": Path(".out/log"),
        "flank": 150,
        "indel_policy": "skip",
        "chunk_size": 1000,
        "executor": "serial",
        "jobs": 1,
        "resume": True,
        "motif_db": None,
        "motif_species": "Homo_sapiens",
        "fimo_q_cutoff": 0.05,
        "kmer_k": 5,
        "deepbind_dir": None,
        "deepbind_exe": None,
        "deepbind_ids": None,
        "deepbind_zenodo_record": "18573851",
        "deepsea_model": "sei",
        "deepsea_assembly": None,
        "deepsea_poll_every": 15,
        "deepsea_submit_timeout": 120,
        "deepsea_download_timeout": 600,
        "deepsea_resubmit_on_mismatch": False,
        "deepsea_max_retries": 2,
    }

    valid_names = {f.name for f in fields(Config)}
    return {k: v for k, v in values.items() if k in valid_names}


def _make_config(tmp_path: Path, **overrides) -> Config:
    kwargs = _base_config_kwargs(tmp_path)
    kwargs.update(overrides)
    return Config(**kwargs)


def test_validate_config_accepts_minimal_single_fasta_gc(tmp_path: Path):
    cfg = _make_config(tmp_path, features=["gc"])
    validate_config(cfg)


def test_validate_config_requires_input2_for_paired_mode(tmp_path: Path):
    cfg = _make_config(tmp_path, mode="paired", input2=None)

    with pytest.raises(RuntimeError, match="--input2 is required when --mode paired"):
        validate_config(cfg)


def test_validate_config_requires_motif_db_for_fimo(tmp_path: Path):
    cfg = _make_config(tmp_path, features=["fimo"], motif_db=None)

    with pytest.raises(RuntimeError, match="requires --motif-db"):
        validate_config(cfg)


def test_validate_config_requires_genome_for_bed_input(tmp_path: Path):
    bed = _write_bed(tmp_path / "regions.bed")
    cfg = _make_config(tmp_path, input1=bed, genome=None, features=["gc"])

    with pytest.raises(RuntimeError, match="--genome is required for bed input"):
        validate_config(cfg)


def test_validate_config_rejects_vcf_tsv_with_input2(tmp_path: Path):
    vcf_tsv = _write_vcf_tsv(tmp_path / "vars.tsv")
    other = _write_vcf_tsv(tmp_path / "vars2.tsv")
    cfg = _make_config(
        tmp_path,
        input1=vcf_tsv,
        input2=other,
        genome="hg38",
        features=["gc"],
    )

    with pytest.raises(RuntimeError, match="VCF TSV input does not accept --input2"):
        validate_config(cfg)


def test_validate_config_rejects_paired_mismatched_formats(tmp_path: Path):
    fasta = _write_fasta(tmp_path / "a.fa")
    bed = _write_bed(tmp_path / "b.bed")
    cfg = _make_config(
        tmp_path,
        mode="paired",
        input1=fasta,
        input2=bed,
        genome="hg38",
        features=["gc"],
    )

    with pytest.raises(RuntimeError, match="Paired mode requires matching input formats"):
        validate_config(cfg)


def test_validate_config_rejects_paired_bed_mode(tmp_path: Path):
    bed1 = _write_bed(tmp_path / "a.bed")
    bed2 = _write_bed(tmp_path / "b.bed")
    cfg = _make_config(
        tmp_path,
        mode="paired",
        input1=bed1,
        input2=bed2,
        genome="hg38",
        features=["gc"],
    )

    with pytest.raises(RuntimeError, match="Paired BED mode is not implemented yet"):
        validate_config(cfg)


@pytest.mark.parametrize(
    "field_name,bad_value,expected_msg",
    [
        ("chunk_size", 0, "--chunk-size must be > 0"),
        ("jobs", 0, "--jobs must be > 0"),
        ("threads", 0, "--threads must be > 0"),
        ("batch_size", 0, "--batch-size must be > 0"),
        ("dummy_n", 0, "--dummy-n must be > 0"),
        ("dummy_len", 0, "--dummy-len must be > 0"),
        ("kmer_k", 0, "--kmer-k must be > 0"),
    ],
)
def test_validate_config_rejects_nonpositive_numeric_fields(
    tmp_path: Path,
    field_name: str,
    bad_value: int,
    expected_msg: str,
):
    cfg = _make_config(tmp_path, **{field_name: bad_value})

    with pytest.raises(RuntimeError, match=expected_msg):
        validate_config(cfg)


def test_validate_config_rejects_invalid_fimo_q_cutoff(tmp_path: Path):
    cfg = _make_config(tmp_path, fimo_q_cutoff=1.5)

    with pytest.raises(RuntimeError, match="--fimo-q-cutoff must be between 0 and 1"):
        validate_config(cfg)


def test_validate_config_rejects_invalid_executor(tmp_path: Path):
    cfg = _make_config(tmp_path, executor="bogus")

    with pytest.raises(RuntimeError, match="--executor must be one of"):
        validate_config(cfg)


def test_cli_fails_fast_on_missing_paired_input2(monkeypatch, tmp_path: Path):
    """
    Confirms validation is wired into the CLI before pipeline execution.
    """
    fasta = _write_fasta(tmp_path / "input.fa")
    outdir = tmp_path / "out"

    called = {"run_pipeline": False, "init_logging": False}

    def fake_run_pipeline(cfg):
        called["run_pipeline"] = True
        return 0

    def fake_init_logging(*args, **kwargs):
        called["init_logging"] = True

    monkeypatch.setattr("seqfeat.cli.run_pipeline", fake_run_pipeline)
    monkeypatch.setattr("seqfeat.cli.init_logging", fake_init_logging)

    result = runner.invoke(
        app,
        [
            "run",
            "--input1",
            str(fasta),
            "--mode",
            "paired",
            "--features",
            "gc",
            "--outdir",
            str(outdir),
        ],
    )

    assert result.exit_code != 0
    assert isinstance(result.exception, RuntimeError)
    assert "--input2 is required when --mode paired" in str(result.exception)
    assert called["init_logging"] is True
    assert called["run_pipeline"] is False