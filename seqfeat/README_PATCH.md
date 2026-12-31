# SeqFeat chunkwise sparse FIMO-significant aggregation patch

This patch is intended for the streaming-enabled SeqFeat checkout that already
contains `seqfeat/streaming_merge.py` and calls `stream_merge_feature_tables()`.

## Files

- `seqfeat/pipeline.py` — revised finalization orchestration.
- `seqfeat/fimo_streaming.py` — new line-by-line sparse FIMO significant-hit summarizer.
- `tests/test_fimo_streaming.py` — regression tests for legacy numerical equivalence, fixed cross-chunk schema, and zero-fill behavior.
- `tests/test_streaming_merge.py` — retained streaming-merge regression test for convenience; `streaming_merge.py` itself is unchanged.
- `pipeline_fimo_streaming.patch` — unified diff against the prior streaming-enabled `pipeline.py`.

## Behavioral changes

1. FIMO significant-hit matrices are summarized independently for each FIMO chunk.
2. The global feature schema comes from the motif DB (`expected_motifs_by_db`), not from the union of observed significant hits.
3. Significant hits are aggregated sparsely as `(seq_id, motif) -> count, score_sum`; only one dense output row is constructed at a time.
4. Internal run-level raw FIMO concatenation is removed when `write_fimo_side_tables` is false.
5. If FIMO side tables are explicitly requested, concatenated raw and significant-hit side outputs are still generated as user-facing deliverables.
6. The existing `stream_merge_feature_tables()` implementation is unchanged and consumes the ordered FIMO-significant chunk TSVs as one logical source.

## Apply to the live checkout

From `/projects/f_ak1833_1/jliu/SeqFeat`:

```bash
cp seqfeat/pipeline.py seqfeat/pipeline.py.pre_fimo_streaming_20260831
cp seqfeat/fimo_streaming.py seqfeat/fimo_streaming.py.pre_fimo_streaming_20260831 2>/dev/null || true

cp /path/to/patch/seqfeat/pipeline.py seqfeat/pipeline.py
cp /path/to/patch/seqfeat/fimo_streaming.py seqfeat/fimo_streaming.py
cp /path/to/patch/tests/test_fimo_streaming.py tests/test_fimo_streaming.py

source ~/.bashrc
conda activate seqfeat-dev
python -m py_compile seqfeat/pipeline.py seqfeat/fimo_streaming.py seqfeat/streaming_merge.py
PYTHONPATH=. pytest -q tests/test_fimo_streaming.py tests/test_streaming_merge.py
```

Expected regression result for the packaged tests: `5 passed`.
