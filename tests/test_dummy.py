import json

import pytest
from typer.testing import CliRunner

from seqfeat.audit import audit_run
from seqfeat.cli import app
from seqfeat.pipeline import _read_seq_ids_from_fasta


runner = CliRunner()


def run_dummy(root, extra=()):
    return runner.invoke(app, [
        "run",
        "--dummy",
        "--dummy-n", "5",
        "--dummy-len", "20",
        "--features", "gc,kmer",
        "--chunk-size", "2",
        "--executor", "serial",
        "--outdir", str(root),
        "--prefix", "demo",
        "--log-file", str(root / "progress"),
        *extra,
    ])


@pytest.mark.parametrize("options,paired", [
    ([], False),
    (["--dummy-paired"], True),
    (["--mode", "paired"], True),
])
def test_dummy_execution(tmp_path, options, paired):
    result = run_dummy(tmp_path, options)

    assert result.exit_code == 0, result.output

    plan = json.loads(
        (tmp_path / "demo.run_plan.json").read_text()
    )

    assert plan["mode"] == ("paired" if paired else "single")
    assert plan["chunking"]["n_records"] == 5

    assert (tmp_path / "demo.features.tsv").is_file()

    assert (
        (tmp_path / "demo.features.diff.tsv").exists() == paired
    )

    files = sorted(
        (tmp_path / "_dummy_inputs").glob("*.fa")
    )

    assert len(files) == (2 if paired else 1)

    for path in files:
        assert len(_read_seq_ids_from_fasta(path)) == 5

    _, passed = audit_run(tmp_path, "demo")
    assert passed


def test_dummy_paired_central_substitution(tmp_path):
    result = run_dummy(tmp_path, ["--dummy-paired"])

    assert result.exit_code == 0, result.output

    root = tmp_path / "_dummy_inputs"

    ref = (root / "demo.ref.fa").read_text().splitlines()
    alt = (root / "demo.alt.fa").read_text().splitlines()

    for i in range(0, len(ref), 2):
        assert ref[i] == alt[i]

        r = ref[i + 1]
        a = alt[i + 1]

        assert len(r) == len(a) == 20
        assert set(r + a) <= set("ACGT")

        differences = [
            j for j, (x, y) in enumerate(zip(r, a))
            if x != y
        ]

        assert differences == [10]


def test_dummy_cleanup(tmp_path):
    result = run_dummy(
        tmp_path, ["--dummy-paired", "--no-keep-dummy"]
    )

    assert result.exit_code == 0, result.output

    assert not list(
        (tmp_path / "_dummy_inputs").glob("*.fa")
    )

    _, passed = audit_run(tmp_path, "demo")
    assert passed


def test_dummy_reproducibility(tmp_path):
    root1 = tmp_path / "first"
    root2 = tmp_path / "second"

    for root in [root1, root2]:
        result = run_dummy(
            root, ["--dummy-paired", "--dummy-seed", "123"]
        )

        assert result.exit_code == 0, result.output

    for name in ["demo.ref.fa", "demo.alt.fa"]:
        first = root1 / "_dummy_inputs" / name
        second = root2 / "_dummy_inputs" / name

        assert first.read_bytes() == second.read_bytes()


def test_dummy_no_incompatible_overwrite(tmp_path):
    result = run_dummy(tmp_path, ["--dummy-seed", "123"])
    assert result.exit_code == 0, result.output

    path = tmp_path / "_dummy_inputs/demo.fa"
    original = path.read_bytes()

    result = run_dummy(tmp_path, ["--dummy-seed", "456"])

    assert result.exit_code != 0
    assert isinstance(result.exception, FileExistsError)
    assert path.read_bytes() == original


def test_dummy_unsupported_format(tmp_path):
    result = run_dummy(tmp_path, ["--dummy-format", "bed"])

    assert result.exit_code != 0
    assert isinstance(result.exception, ValueError)


def test_dummy_deferred_merge_requires_retention(tmp_path):
    result = run_dummy(
        tmp_path,
        ["--no-keep-dummy", "--no-final-merge"],
    )

    assert result.exit_code != 0
    assert isinstance(result.exception, ValueError)
