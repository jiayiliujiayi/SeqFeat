from pathlib import Path
import pytest

from seqfeat.input_reader import detect_format, read_vcf_tsv

def test_detect_format():
    assert detect_format(Path("x.fa")) == "fasta"
    assert detect_format(Path("x.fasta")) == "fasta"
    assert detect_format(Path("x.bed")) == "bed"
    assert detect_format(Path("x.tsv")) == "vcf_tsv"

def test_read_vcf_tsv_ignores_extra_columns(tmp_path):
    p = tmp_path / "vars.tsv"
    # line 2 has an extra column (NF=6) that should be ignored
    p.write_text(
        "chr1\t1000\tvar1\tA\tG\n"
        "chr1\t1001\tvar2\tC\tT\textra\n"
    )
    df = read_vcf_tsv(p)
    assert list(df.columns) == ["chr", "pos", "name", "ref", "alt"]
    assert df.shape == (2, 5)
    assert df.loc[1, "pos"] == 1001
    assert df.loc[1, "alt"] == "T"

def test_read_vcf_tsv_rejects_too_few_columns(tmp_path):
    p = tmp_path / "bad.tsv"
    p.write_text("chr1\t1000\tvar1\tA\n")  # only 4 columns
    with pytest.raises(ValueError):
        read_vcf_tsv(p)

def test_read_repo_fixture_vars_tsv():
    df = read_vcf_tsv(Path("tests/data/vars.tsv"))
    assert df.shape[1] == 5
