from pathlib import Path
from tempfile import TemporaryDirectory

import pytest

from seqfeat.features.fimo import _parse_fimo_tsv


@pytest.mark.parametrize("version", ["5.5.2", "5.5.9"])
def test_native_fimo_comment_only_no_hits(version):
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "fimo.tsv"
        path.write_text(
            "\n"
            f"# FIMO (Find Individual Motif Occurrences): Version {version}\n"
            "# The format of this file is described at "
            "https://meme-suite.org/meme/doc/fimo-output-format.html.\n"
            "# fimo --oc output motif.meme input.fa\n"
        )

        result = _parse_fimo_tsv(path)

        assert result.empty, (
            "FIMO metadata must not be interpreted as motif hits"
        )


@pytest.mark.parametrize("raw_state", ["missing", "zero_byte", "whitespace_only"])
def test_native_fimo_invalid_input(tmp_path, raw_state):
    path = tmp_path / "fimo.tsv"

    if raw_state == "zero_byte":
        path.touch()
    elif raw_state == "whitespace_only":
        path.write_text("\n\n  \n")

    with pytest.raises((RuntimeError, FileNotFoundError, ValueError)):
        _parse_fimo_tsv(path)


@pytest.mark.parametrize("legacy", [False, True])
def test_native_fimo_hit_with_metadata(tmp_path, legacy):
    path = tmp_path / ("fimo.txt" if legacy else "fimo.tsv")

    if legacy:
        header = (
            "#pattern name\tsequence name\tstart\tstop\tstrand\t"
            "score\tp-value\tq-value\tmatched sequence\n"
        )
        hit = "M1\tseq1\t1\t4\t+\t10\t0.001\t0.01\tACGT\n"
    else:
        header = (
            "motif_id\tmotif_alt_id\tsequence_name\tstart\tstop\t"
            "strand\tscore\tp-value\tq-value\tmatched_sequence\n"
        )
        hit = "M1\tALT1\tseq1\t1\t4\t+\t10\t0.001\t0.01\tACGT\n"

    path.write_text(
        header + hit + "\n"
        "# FIMO (Find Individual Motif Occurrences): Version 5.5.9\n"
        "# fimo --oc output motif.meme input.fa\n"
    )

    df = _parse_fimo_tsv(path)

    assert len(df) == 1
    assert df.iloc[0]["motif_id"] == "M1"
    assert df.iloc[0]["sequence_name"] == "seq1"
    assert df.iloc[0]["score"] == 10
    assert df.iloc[0]["p-value"] == pytest.approx(0.001)
    assert df.iloc[0]["q-value"] == pytest.approx(0.01)
    assert df.iloc[0]["matched_sequence"] == "ACGT"
    assert df.iloc[0]["motif_alt_id"] == ("" if legacy else "ALT1")
