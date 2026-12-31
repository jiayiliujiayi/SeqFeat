from pathlib import Path
import csv

from seqfeat.streaming_merge import build_streaming_source, stream_merge_feature_tables


def _write(path: Path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def _read(path: Path):
    with path.open(newline='', encoding='utf-8') as fh:
        return list(csv.reader(fh, delimiter='\t'))


def test_streaming_merge_different_chunk_grids_and_diff(tmp_path):
    # Feature A: 2 + 2 rows
    a0 = tmp_path / 'a0.tsv'
    a1 = tmp_path / 'a1.tsv'
    _write(a0, ['seq_id', 'gc.input1.gc', 'gc.input2.gc'], [
        ['seq0', '0.1', '0.2'],
        ['seq1', '0.3', '0.1'],
    ])
    _write(a1, ['seq_id', 'gc.input1.gc', 'gc.input2.gc'], [
        ['seq2', '0.5', '0.5'],
        ['seq3', '0.4', '0.8'],
    ])

    # Feature B: 3 + 1 rows (different chunk grid)
    b0 = tmp_path / 'b0.tsv'
    b1 = tmp_path / 'b1.tsv'
    _write(b0, ['seq_id', 'kmer.input1.AA', 'kmer.input2.AA'], [
        ['seq0', '1', '3'],
        ['seq1', '2', '4'],
        ['seq2', '5', '1'],
    ])
    _write(b1, ['seq_id', 'kmer.input1.AA', 'kmer.input2.AA'], [
        ['seq3', '7', '7'],
    ])

    out = tmp_path / 'features.tsv'
    diff = tmp_path / 'features.diff.tsv'
    header, diff_header, report = stream_merge_feature_tables(
        backbone_seq_ids=['seq0', 'seq1', 'seq2', 'seq3'],
        sources=[
            build_streaming_source(name='gc', paths=[a0, a1]),
            build_streaming_source(name='kmer', paths=[b0, b1]),
        ],
        out_features=out,
        out_diff=diff,
        strict=True,
        zero_columns=['fimo_sig.input1.n_X', 'fimo_sig.input2.n_X'],
    )

    assert header == [
        'seq_id',
        'fimo_sig.input1.n_X', 'fimo_sig.input2.n_X',
        'gc.input1.gc', 'gc.input2.gc',
        'kmer.input1.AA', 'kmer.input2.AA',
    ]
    assert diff_header == [
        'seq_id', 'fimo_sig.diff.n_X', 'gc.diff.gc', 'kmer.diff.AA'
    ]
    rows = _read(out)
    assert rows[1] == ['seq0', '0', '0', '0.1', '0.2', '1', '3']
    drows = _read(diff)
    assert drows[1] == ['seq0', '0', '0.1', '2']
    assert len(report) == 2
    assert all(r['join_type'] == 'verified_ordered_stream' for r in report)


def test_streaming_merge_rejects_sequence_order_mismatch(tmp_path):
    p = tmp_path / 'x.tsv'
    _write(p, ['seq_id', 'gc.x'], [['seq1', '1'], ['seq0', '2']])
    try:
        stream_merge_feature_tables(
            backbone_seq_ids=['seq0', 'seq1'],
            sources=[build_streaming_source(name='gc', paths=[p])],
            out_features=tmp_path / 'out.tsv',
        )
    except RuntimeError as exc:
        assert 'Sequence-order mismatch' in str(exc)
    else:
        raise AssertionError('expected sequence-order mismatch to fail')
