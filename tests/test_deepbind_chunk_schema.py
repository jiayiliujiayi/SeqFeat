"""Regression tests for exact DeepBind chunk schemas."""

import pytest

from seqfeat.pipeline import (
    _expected_deepbind_chunk_header,
    _validate_deepbind_chunk_header,
)


DESCRIPTOR = {
    "model_ids": [
        "D00001.001",
        "D00002.001",
        "D00003.001",
    ]
}


def write_table(path, header):
    """Create a synthetic feature table with a valid row width."""
    row = ["seq1"] + ["0.25"] * (len(header) - 1)

    path.write_text(
        "\t".join(header) + "\n"
        + "\t".join(row) + "\n",
        encoding="utf-8",
    )

    return path


@pytest.mark.parametrize("mode", ["single", "paired"])
def test_expected_header_order(mode):
    models = DESCRIPTOR["model_ids"]

    if mode == "single":
        expected = ["seq_id"] + [
            f"deepbind.{mid}" for mid in models
        ]
    else:
        expected = ["seq_id"] + [
            f"deepbind.{side}.{mid}"
            for side in ("input1", "input2")
            for mid in models
        ]

    assert _expected_deepbind_chunk_header(
        DESCRIPTOR, mode
    ) == expected


@pytest.mark.parametrize("mode", ["single", "paired"])
def test_valid_chunk_accepted(tmp_path, mode):
    header = _expected_deepbind_chunk_header(
        DESCRIPTOR, mode
    )

    path = write_table(
        tmp_path / "valid.features.tsv",
        header,
    )

    ok, reason = _validate_deepbind_chunk_header(
        path, DESCRIPTOR, mode
    )

    assert ok, reason


@pytest.mark.parametrize("mode", ["single", "paired"])
@pytest.mark.parametrize(
    "corruption",
    [
        "missing_model",
        "additional_model",
        "substituted_model",
        "reordered_models",
        "duplicate_model",
        "incorrect_seq_id",
    ],
)
def test_corrupted_chunk_rejected(
    tmp_path, mode, corruption
):
    header = _expected_deepbind_chunk_header(
        DESCRIPTOR, mode
    )

    original_width = len(header)

    if corruption == "missing_model":
        header.pop()

    elif corruption == "additional_model":
        header.append("deepbind.D99999.001")

    elif corruption == "substituted_model":
        header[-1] = "deepbind.D99999.001"

    elif corruption == "reordered_models":
        header[1], header[2] = header[2], header[1]

    elif corruption == "duplicate_model":
        header[-1] = header[-2]

    elif corruption == "incorrect_seq_id":
        header[0] = "wrong_id"

    if corruption in {
        "substituted_model",
        "reordered_models",
        "duplicate_model",
        "incorrect_seq_id",
    }:
        assert len(header) == original_width

    path = write_table(
        tmp_path / f"{corruption}.features.tsv",
        header,
    )

    ok, reason = _validate_deepbind_chunk_header(
        path, DESCRIPTOR, mode
    )

    assert not ok
    assert "schema mismatch" in reason.lower()


@pytest.mark.parametrize("mode", ["single", "paired"])
def test_missing_chunk_rejected(tmp_path, mode):
    path = tmp_path / "nonexistent.features.tsv"

    ok, reason = _validate_deepbind_chunk_header(
        path, DESCRIPTOR, mode
    )

    assert not ok
    assert "unreadable" in reason.lower()
