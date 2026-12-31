import csv
import pytest
import json
from pathlib import Path

from seqfeat.fimo_postprocess import process_manifest_chunk


def _read_tsv(path):
    with Path(path).open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_parallel_worker_filters_db_and_writes_fixed_schema(tmp_path):
    outdir = tmp_path / "out"
    cdir = outdir / ".out" / "chunks" / "toy" / "fimo" / "chunk_0000"
    chunk_prefix = "toy.fimo.chunk_0000"
    cdir.mkdir(parents=True)

    fa = cdir / f"{chunk_prefix}.input1.sanitized.fa"
    fa.write_text(">seq0\nAAAA\n>seq1\nCCCC\n")
    (cdir / f"{chunk_prefix}.slurm_config.json").write_text(json.dumps({"input1": str(fa), "input2": None}))

    norm_dir = cdir / ".out" / "fimo" / chunk_prefix
    norm_dir.mkdir(parents=True)
    normalized = norm_dir / "fimo.input1.tsv"
    normalized.write_text(
        "motif_db\tmotif_id\tmotif_alt_id\tsequence_name\tscore\tq-value\n"
        "CIS_BP\tM1\tALT1\tseq0\t10\t0.01\n"
        "ENCODE\tE1\tEALT1\tseq0\t20\t0.01\n"
        "CIS_BP\tM1\tALT1\tseq0\t14\t0.02\n"
        "ENCODE\tE1\tEALT1\tseq1\t30\t0.20\n"
    )

    manifest = {
        "version": 1,
        "prefix": "toy",
        "mode": "single",
        "outdir": str(outdir),
        "fimo_q_cutoff": 0.05,
        "motif_dbs": ["CIS_BP", "ENCODE"],
        "expected_motifs_by_db": {
            "CIS_BP": [["M1", "ALT1"]],
            "ENCODE": [["E1", "EALT1"]],
        },
        "chunks": [{"chunk_id": 0, "dir": str(cdir), "row_start": 0, "row_end": 1}],
    }
    manifest_path = tmp_path / "manifest.json"
    manifest_path.write_text(json.dumps(manifest))

    process_manifest_chunk(manifest_path, 0)

    cis = outdir / ".out" / "fimo_sig_by_db" / "toy.fimo_CIS_BP_sig_hits_score.input1.chunk_0000.tsv"
    enc = outdir / ".out" / "fimo_sig_by_db" / "toy.fimo_ENCODE_sig_hits_score.input1.chunk_0000.tsv"
    cis_rows = _read_tsv(cis)
    enc_rows = _read_tsv(enc)

    cis_n = "fimo_n_CIS_BP_motif_id_M1_alt_id_ALT1"
    cis_s = "fimo_score_CIS_BP_motif_id_M1_alt_id_ALT1"
    enc_n = "fimo_n_ENCODE_motif_id_E1_alt_id_EALT1"

    assert [r["seq_id"] for r in cis_rows] == ["seq0", "seq1"]
    assert cis_rows[0][cis_n] == "2"
    assert float(cis_rows[0][cis_s]) == 12.0
    assert cis_rows[1][cis_n] == "0"
    assert enc_rows[0][enc_n] == "1"
    assert enc_rows[1][enc_n] == "0"  # q=0.20 filtered by sparse summarizer

    status = outdir / ".out" / "fimo_sig_by_db" / "status" / "chunk_0000.json"
    assert status.exists()


def test_worker_resume_rejects_unverified_sig(tmp_path):
    outdir = tmp_path / "out"
    cdir = outdir / ".out" / "chunks" / "toy" / "fimo" / "chunk_0000"
    cdir.mkdir(parents=True)
    fa = cdir / "toy.fimo.chunk_0000.input1.sanitized.fa"
    fa.write_text(">seq0\nAAAA\n")
    (cdir / "toy.fimo.chunk_0000.slurm_config.json").write_text(json.dumps({"input1": str(fa)}))

    sig_dir = outdir / ".out" / "fimo_sig_by_db"
    sig_dir.mkdir(parents=True)
    sig = sig_dir / "toy.fimo_CIS_BP_sig_hits_score.input1.chunk_0000.tsv"
    sig.write_text("seq_id\tfimo_n_CIS_BP_motif_id_M1_alt_id_ALT1\tfimo_score_CIS_BP_motif_id_M1_alt_id_ALT1\nseq0\t0\t0\n")

    manifest = {
        "version": 1,
        "prefix": "toy",
        "mode": "single",
        "outdir": str(outdir),
        "fimo_q_cutoff": 0.05,
        "motif_dbs": ["CIS_BP"],
        "expected_motifs_by_db": {"CIS_BP": [["M1", "ALT1"]]},
        "chunks": [{"chunk_id": 0, "dir": str(cdir), "row_start": 0, "row_end": 0}],
    }
    mp = tmp_path / "manifest.json"
    mp.write_text(json.dumps(manifest))
    before = sig.read_text()

    with pytest.raises(RuntimeError, match="Missing FIMO computational result"):
        process_manifest_chunk(mp, 0)

    assert sig.read_text() == before
    assert not (sig_dir / "status" / "chunk_0000.json").exists()


@pytest.mark.parametrize("raw_state", ["missing", "header_only"])
def test_worker_missing_vs_empty_raw(tmp_path, raw_state):
    outdir = tmp_path / "out"
    prefix = "toy.fimo.chunk_0000"
    cdir = outdir / ".out" / "chunks" / "toy" / "fimo" / "chunk_0000"
    cdir.mkdir(parents=True)

    fa = cdir / f"{prefix}.input1.sanitized.fa"
    fa.write_text(">seq0\nAAAA\n>seq1\nCCCC\n")

    (cdir / f"{prefix}.slurm_config.json").write_text(
        json.dumps({"input1": str(fa), "input2": None})
    )

    norm_dir = cdir / ".out" / "fimo" / prefix
    norm_dir.mkdir(parents=True)

    if raw_state == "header_only":
        (norm_dir / "fimo.input1.tsv").write_text(
            "motif_db\tmotif_id\tmotif_alt_id\tsequence_name\tscore\tq-value\n"
        )

    manifest = {
        "version": 1,
        "prefix": "toy",
        "mode": "single",
        "outdir": str(outdir),
        "fimo_q_cutoff": 0.05,
        "motif_dbs": ["CIS_BP"],
        "expected_motifs_by_db": {
            "CIS_BP": [["M1", "ALT1"]]
        },
        "chunks": [{
            "chunk_id": 0,
            "dir": str(cdir),
            "row_start": 0,
            "row_end": 1,
        }],
    }

    mp = tmp_path / "manifest.json"
    mp.write_text(json.dumps(manifest))

    sig_dir = outdir / ".out" / "fimo_sig_by_db"
    sig = sig_dir / "toy.fimo_CIS_BP_sig_hits_score.input1.chunk_0000.tsv"
    status = sig_dir / "status" / "chunk_0000.json"

    if raw_state == "missing":
        with pytest.raises(RuntimeError, match="Missing FIMO computational result"):
            process_manifest_chunk(mp, 0)

        assert not sig.exists()
        assert not status.exists()

    else:
        result = process_manifest_chunk(mp, 0)

        assert result["results"][0]["status"] == "OK"
        assert sig.exists()
        assert status.exists()

        rows = _read_tsv(sig)
        assert [r["seq_id"] for r in rows] == ["seq0", "seq1"]

        for row in rows:
            assert len(row) == 3
            assert all(
                float(value) == 0
                for key, value in row.items()
                if key != "seq_id"
            )


@pytest.mark.parametrize(
    "mutation",
    ["none", "raw", "fasta", "q_cutoff", "motifs", "sig", "status"],
)
def test_worker_cache_fingerprint_validation(tmp_path, mutation):
    outdir = tmp_path / "out"
    prefix = "toy.fimo.chunk_0000"
    cdir = outdir / ".out" / "chunks" / "toy" / "fimo" / "chunk_0000"
    cdir.mkdir(parents=True)

    fa = cdir / f"{prefix}.input1.sanitized.fa"
    fa.write_text(">seq0\nAAAA\n")

    (cdir / f"{prefix}.slurm_config.json").write_text(
        json.dumps({"input1": str(fa)})
    )

    norm_dir = cdir / ".out" / "fimo" / prefix
    norm_dir.mkdir(parents=True)
    raw = norm_dir / "fimo.input1.tsv"

    raw.write_text(
        "motif_db\tmotif_id\tmotif_alt_id\tsequence_name\tscore\tq-value\n"
        "CIS_BP\tM1\tALT1\tseq0\t10\t0.01\n"
    )

    manifest = {
        "version": 1,
        "prefix": "toy",
        "mode": "single",
        "outdir": str(outdir),
        "fimo_q_cutoff": 0.05,
        "motif_dbs": ["CIS_BP"],
        "expected_motifs_by_db": {"CIS_BP": [["M1", "ALT1"]]},
        "chunks": [{
            "chunk_id": 0,
            "dir": str(cdir),
            "row_start": 0,
            "row_end": 0,
        }],
    }

    mp = tmp_path / "manifest.json"
    mp.write_text(json.dumps(manifest))

    first = process_manifest_chunk(mp, 0)["results"][0]
    assert first["status"] == "OK"

    assert validate_manifest_chunk_cache(mp, 0) is True

    sig = Path(first["sig_path"])
    status = sig.parent / "status" / "chunk_0000.json"
    original = sig.read_bytes()
    original_mtime = sig.stat().st_mtime_ns

    if mutation == "raw":
        raw.write_text(raw.read_text().replace("\t10\t", "\t20\t"))
    elif mutation == "fasta":
        fa.write_text(">seq0\nCCCC\n")
    elif mutation == "q_cutoff":
        manifest["fimo_q_cutoff"] = 0.001
    elif mutation == "motifs":
        manifest["expected_motifs_by_db"]["CIS_BP"].append(
            ["M2", "ALT2"]
        )
    elif mutation == "sig":
        sig.write_text("corrupted\n")
    elif mutation == "status":
        status.write_text("invalid JSON\n")

    mp.write_text(json.dumps(manifest))

    assert validate_manifest_chunk_cache(mp, 0) is (mutation == "none")

    second = process_manifest_chunk(mp, 0)["results"][0]

    if mutation == "none":
        assert second["status"] == "SKIP_EXISTING"
        assert sig.read_bytes() == original
        assert sig.stat().st_mtime_ns == original_mtime
    else:
        assert second["status"] == "OK"

    rows = _read_tsv(sig)
    assert len(rows) == 1
    assert rows[0]["seq_id"] == "seq0"

    n = "fimo_n_CIS_BP_motif_id_M1_alt_id_ALT1"
    s = "fimo_score_CIS_BP_motif_id_M1_alt_id_ALT1"

    assert int(rows[0][n]) == (0 if mutation == "q_cutoff" else 1)
    assert float(rows[0][s]) == (
        0 if mutation == "q_cutoff"
        else 20 if mutation == "raw"
        else 10
    )

    if mutation == "motifs":
        assert rows[0]["fimo_n_CIS_BP_motif_id_M2_alt_id_ALT2"] == "0"

    # Reconstructed or reused output must remain reusable.
    third = process_manifest_chunk(mp, 0)["results"][0]
    assert third["status"] == "SKIP_EXISTING"

    assert validate_manifest_chunk_cache(mp, 0) is True

from seqfeat.fimo_postprocess import validate_manifest_chunk_cache
