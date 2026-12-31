import json
import shutil

import pytest
from typer.testing import CliRunner

from seqfeat.audit import audit_run, _columns_hash
from seqfeat.cli import app


def make_run(root, paired=True):
    prefix = "demo"
    fasta = root / "demo.input1.sanitized.fa"
    fasta.write_text(">seq0\nACGT\n>seq1\nTGCA\n")

    plan = {
        "mode": "paired" if paired else "single",
        "normalized_fasta_1": str(fasta),
        "normalized_fasta_2": str(fasta) if paired else None,
        "chunking": {"n_records": 2},
        "feature_chunks": {
            "gc": [
                {"chunk_id": 0, "row_start": 0, "row_end": 0},
                {"chunk_id": 1, "row_start": 1, "row_end": 1},
            ]
        },
    }

    (root / "demo.run_plan.json").write_text(json.dumps(plan))

    def write_final(name):
        (root / f"demo.{name}.tsv").write_text(
            "seq_id\tgc.value\nseq0\t0.5\nseq1\t0.5\n"
        )
        (root / f"demo.{name}.schema.tsv").write_text(
            "column_index_1based\tcolumn\n"
            "1\tseq_id\n2\tgc.value\n"
        )

    write_final("features")

    if paired:
        write_final("features.diff")

    columns = ["seq_id", "gc.value"]

    for i in range(2):
        cdir = root / f".out/chunks/demo/gc/chunk_{i:04d}"
        cdir.mkdir(parents=True)

        task = f"demo.gc.chunk_{i:04d}"

        (cdir / f"{task}.features.tsv").write_text(
            f"seq_id\tgc.value\nseq{i}\t0.5\n"
        )

        (cdir / f"{task}.STATUS.json").write_text(
            json.dumps({
                "n_rows": 1,
                "n_cols": 2,
                "expected_rows": 1,
                "columns": columns,
                "columns_hash": _columns_hash(columns),
            })
        )

    return prefix


@pytest.mark.parametrize("paired", [False, True])
def test_audit_valid_run(tmp_path, paired):
    prefix = make_run(tmp_path, paired=paired)

    report, passed = audit_run(tmp_path, prefix)

    assert passed
    assert report.is_file()


@pytest.mark.parametrize("corruption", [
    "missing_chunk",
    "missing_diff",
    "incorrect_id",
    "malformed_row",
    "incorrect_schema",
    "missing_status",
])
def test_audit_detects_corruption(tmp_path, corruption):
    prefix = make_run(tmp_path)

    final = tmp_path / "demo.features.tsv"
    chunk = tmp_path / ".out/chunks/demo/gc/chunk_0000"

    if corruption == "missing_chunk":
        shutil.rmtree(chunk)

    elif corruption == "missing_diff":
        (tmp_path / "demo.features.diff.tsv").unlink()

    elif corruption == "incorrect_id":
        final.write_text(
            final.read_text().replace("seq0\t", "wrong_id\t", 1)
        )

    elif corruption == "malformed_row":
        final.write_text(
            "seq_id\tgc.value\nseq0\nseq1\t0.5\n"
        )

    elif corruption == "incorrect_schema":
        final.write_text(
            "seq_id\twrong_column\nseq0\t0.5\nseq1\t0.5\n"
        )

    elif corruption == "missing_status":
        (chunk / "demo.gc.chunk_0000.STATUS.json").unlink()

    report, passed = audit_run(tmp_path, prefix)

    assert not passed
    assert report.is_file()


def test_audit_cli_exit_codes(tmp_path):
    prefix = make_run(tmp_path)
    runner = CliRunner()

    args = [
        "audit",
        "--outdir", str(tmp_path),
        "--prefix", prefix,
    ]

    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.output

    (tmp_path / "demo.features.tsv").unlink()

    result = runner.invoke(app, args)
    assert result.exit_code == 1, result.output

    (tmp_path / "demo.run_plan.json").unlink()

    result = runner.invoke(app, args)
    assert result.exit_code == 2, result.output
