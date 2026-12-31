import pytest
from pathlib import Path

import pandas as pd

from seqfeat.fimo_streaming import summarize_fimo_sig_hits_sparse
from seqfeat.pipeline import _safe_col_token, _summarize_fimo_sig_hits_score
from seqfeat.streaming_merge import build_streaming_source, _iter_source_rows


def _write_raw(path: Path, rows: list[list[object]]) -> None:
    header = ["motif_id", "motif_alt_id", "sequence_name", "score", "q-value"]
    with path.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(map(str, row)) + "\n")


def test_sparse_fimo_matches_legacy_small_case(tmp_path: Path) -> None:
    raw = tmp_path / "raw.tsv"
    _write_raw(
        raw,
        [
            ["M1", "ALT1", "seq1", 10.0, 0.01],
            ["M1", "ALT1", "seq1", 14.0, 0.02],
            ["M2", "", "seq1", 5.0, 0.03],
            ["M2", "nan", "seq2", 7.0, 0.04],
            ["M3", "ALT3", "seq2", 100.0, 0.20],  # not significant
        ],
    )
    motifs = [("M1", "ALT1"), ("M2", "ALT2"), ("M3", "ALT3")]
    seq_ids = ["seq1", "seq2", "seq3"]

    legacy = tmp_path / "legacy.tsv"
    sparse = tmp_path / "sparse.tsv"

    _summarize_fimo_sig_hits_score(
        raw_fimo_db_tsv=raw,
        out_sig_tsv=legacy,
        db_alias="db",
        q_cutoff=0.05,
        expected_motifs=motifs,
        seq_ids=seq_ids,
    )
    summarize_fimo_sig_hits_sparse(
        raw_fimo_db_tsv=raw,
        out_sig_tsv=sparse,
        db_alias="db",
        q_cutoff=0.05,
        expected_motifs=motifs,
        seq_ids=seq_ids,
        safe_col_token=_safe_col_token,
    )

    a = pd.read_csv(legacy, sep="\t")
    b = pd.read_csv(sparse, sep="\t")
    assert list(a.columns) == list(b.columns)
    assert list(a["seq_id"]) == list(b["seq_id"])
    pd.testing.assert_frame_equal(
        a.drop(columns="seq_id").astype(float),
        b.drop(columns="seq_id").astype(float),
        check_dtype=False,
        rtol=1e-12,
        atol=1e-12,
    )


def test_different_significant_motifs_across_chunks_share_fixed_schema(tmp_path: Path) -> None:
    motifs = [("M1", "A1"), ("M2", "A2"), ("M3", "A3")]

    raw0 = tmp_path / "raw0.tsv"
    raw1 = tmp_path / "raw1.tsv"
    _write_raw(raw0, [["M1", "A1", "seq1", 4.0, 0.01]])
    _write_raw(raw1, [["M3", "A3", "seq2", 8.0, 0.01]])

    sig0 = tmp_path / "sig0.tsv"
    sig1 = tmp_path / "sig1.tsv"
    for raw, out, seq_ids in [
        (raw0, sig0, ["seq1"]),
        (raw1, sig1, ["seq2"]),
    ]:
        summarize_fimo_sig_hits_sparse(
            raw_fimo_db_tsv=raw,
            out_sig_tsv=out,
            db_alias="db",
            q_cutoff=0.05,
            expected_motifs=motifs,
            seq_ids=seq_ids,
            safe_col_token=_safe_col_token,
        )

    assert sig0.read_text().splitlines()[0] == sig1.read_text().splitlines()[0]

    source = build_streaming_source(name="fimo_sig", paths=[sig0, sig1])
    rows = list(_iter_source_rows(source))
    assert [r[0] for r in rows] == ["seq1", "seq2"]

    header = sig0.read_text().splitlines()[0].split("\t")
    row0 = dict(zip(header, sig0.read_text().splitlines()[1].split("\t")))
    row1 = dict(zip(header, sig1.read_text().splitlines()[1].split("\t")))

    assert float(row0["fimo_n_db_motif_id_M1_alt_id_A1"]) == 1.0
    assert float(row0["fimo_n_db_motif_id_M3_alt_id_A3"]) == 0.0
    assert float(row1["fimo_n_db_motif_id_M1_alt_id_A1"]) == 0.0
    assert float(row1["fimo_n_db_motif_id_M3_alt_id_A3"]) == 1.0


@pytest.mark.parametrize(
    "raw_state",
    ["missing", "zero_byte", "none", "invalid_schema", "header_only"],
)
def test_sparse_raw_input_validation(tmp_path, raw_state):
    raw = tmp_path / "raw.tsv"
    out = tmp_path / "sig.tsv"

    if raw_state == "zero_byte":
        raw.touch()
    elif raw_state == "invalid_schema":
        raw.write_text("invalid_column\n")
    elif raw_state == "header_only":
        raw.write_text(
            "motif_id\tmotif_alt_id\tsequence_name\tscore\tq-value\n"
        )
    elif raw_state == "none":
        raw = None

    kwargs = dict(
        raw_fimo_db_tsv=raw,
        out_sig_tsv=out,
        db_alias="db",
        q_cutoff=0.05,
        expected_motifs=[("M1", "ALT1")],
        seq_ids=["seq1", "seq2"],
        safe_col_token=_safe_col_token,
    )

    if raw_state != "header_only":
        with pytest.raises((RuntimeError, FileNotFoundError, ValueError)):
            summarize_fimo_sig_hits_sparse(**kwargs)
        assert not out.exists()
    else:
        summarize_fimo_sig_hits_sparse(**kwargs)
        df = pd.read_csv(out, sep="\t")
        assert df.shape == (2, 3)
        assert df["seq_id"].tolist() == ["seq1", "seq2"]
        assert (df.drop(columns="seq_id").astype(float) == 0).all().all()
