import json

import pytest
from typer.testing import CliRunner

from seqfeat.cli import app


runner = CliRunner()


def run_demo(
    root,
    *,
    features="gc,kmer",
    k=2,
    chunk=1,
    executor="serial",
    extra=(),
):
    path = root / "input.fa"

    if not path.exists():
        path.write_text(">seq1\nAAAA\n>seq2\nATAT\n")

    return runner.invoke(app, [
        "run",
        "--input1", str(path),
        "--features", features,
        "--kmer-k", str(k),
        "--chunk-size", str(chunk),
        "--executor", executor,
        "--outdir", str(root / "out"),
        "--prefix", "demo",
        "--log-file", str(root / "progress"),
        *extra,
    ])


def manifest(root):
    return root / "out/.out/cache_compatibility/demo.json"


def assert_rejected(result, component):
    assert result.exit_code != 0
    assert isinstance(result.exception, RuntimeError)
    assert component in str(result.exception)


def test_unchanged_resume_and_executor_change(tmp_path):
    result = run_demo(tmp_path)
    assert result.exit_code == 0, result.output

    original = manifest(tmp_path).read_bytes()

    result = run_demo(
        tmp_path, executor="local",
        extra=["--jobs", "2"],
    )

    assert result.exit_code == 0, result.output
    assert manifest(tmp_path).read_bytes() == original


def test_changed_input_preserves_outputs(tmp_path):
    result = run_demo(tmp_path)
    assert result.exit_code == 0, result.output

    out = tmp_path / "out"

    paths = [
        out / "demo.features.tsv",
        out / "demo.run_plan.json",
        out / "demo.input1.sanitized.fa",
        manifest(tmp_path),
    ]

    original = {path: path.read_bytes() for path in paths}

    (tmp_path / "input.fa").write_text(
        ">seq1\nCCCC\n>seq2\nATAT\n"
    )

    result = run_demo(tmp_path)
    assert_rejected(result, "inputs")

    for path, content in original.items():
        assert path.read_bytes() == content


@pytest.mark.parametrize("modified,component", [
    ({"k": 3}, "options"),
    ({"features": "gc"}, "features"),
    ({"chunk": 2}, "chunk_sizes"),
])
def test_changed_configuration(tmp_path, modified, component):
    result = run_demo(tmp_path)
    assert result.exit_code == 0, result.output

    result = run_demo(tmp_path, **modified)

    assert_rejected(result, component)


def test_changed_paired_input(tmp_path):
    alt = tmp_path / "alt.fa"
    alt.write_text(">seq1\nAAAT\n>seq2\nATAC\n")

    options = ["--mode", "paired", "--input2", str(alt)]

    result = run_demo(tmp_path, extra=options)
    assert result.exit_code == 0, result.output

    alt.write_text(">seq1\nCAAT\n>seq2\nATAC\n")

    result = run_demo(tmp_path, extra=options)
    assert_rejected(result, "inputs")


def test_legacy_cache_rejected(tmp_path):
    result = run_demo(tmp_path)
    assert result.exit_code == 0, result.output

    manifest(tmp_path).unlink()

    result = run_demo(tmp_path)

    assert_rejected(result, "lacks a cache compatibility record")


def test_no_resume_does_not_override_guard(tmp_path):
    result = run_demo(tmp_path)
    assert result.exit_code == 0, result.output

    (tmp_path / "input.fa").write_text(
        ">seq1\nCCCC\n>seq2\nATAT\n"
    )

    result = run_demo(tmp_path, extra=["--no-resume"])

    assert_rejected(result, "inputs")


def test_source_change(tmp_path, monkeypatch):
    import seqfeat.resume_guard as guard

    result = run_demo(tmp_path)
    assert result.exit_code == 0, result.output

    monkeypatch.setattr(
        guard, "_source_digest", lambda: "modified-source"
    )

    result = run_demo(tmp_path)

    assert_rejected(result, "source_sha256")


def test_resource_profile_compatibility(tmp_path):
    profile = tmp_path / "resources.json"

    def write_profile(chunk_size, memory):
        profile.write_text(json.dumps({
            "features": {
                "gc": {
                    "chunk_size": chunk_size,
                    "child_mem": memory,
                },
            },
        }))

    write_profile(1, "4G")

    options = ["--resource-profile", str(profile)]

    result = run_demo(tmp_path, extra=options)
    assert result.exit_code == 0, result.output

    # Resource-only change must remain compatible.
    write_profile(1, "8G")

    result = run_demo(tmp_path, extra=options)
    assert result.exit_code == 0, result.output

    # A different effective chunk grid is incompatible.
    write_profile(2, "8G")

    result = run_demo(tmp_path, extra=options)
    assert_rejected(result, "chunk_sizes")
