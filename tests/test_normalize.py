import pandas as pd
from seqfeat.normalize import vcf_tsv_to_bed

def test_vcf_window_len():
    df = pd.DataFrame({
        "chr": ["chr1"],
        "pos": [1000],
        "name": ["seq0"],
        "ref": ["A"],
        "alt": ["G"],
    })
    flank = 150
    bed = vcf_tsv_to_bed(df, flank=flank)
    assert int(bed.loc[0, "end"] - bed.loc[0, "start"]) == 2 * flank + 1
