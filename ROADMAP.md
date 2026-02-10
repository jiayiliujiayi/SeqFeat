
---

## `ROADMAP.md` (updated)

```md
# SeqFeat Roadmap

This roadmap is organized into phases. Items marked ✅ are implemented and working end-to-end.

## P1 — Core CLI + chunking ✅

- ✅ Typer-based CLI (`seqfeat run`)
- ✅ Chunking + resume (`DONE` markers; `--resume`)
- ✅ Feature registry + dependency checks
- ✅ Input autodetection for `--input1`:
  - ✅ FASTA
  - ✅ BED (requires `--genome`)
  - ✅ VCF-TSV (requires `--genome`; emits ref/alt internally; paired mode not fully implemented)

## P2 — Motifs / FIMO ✅

- ✅ FIMO motif scanning
- ✅ Multi motif-DB support (`--motif-db CIS_BP,ENCODE`)
- ✅ Asset auto-resolution:
  - detect under `assets/motifs/` or treat as path
  - else download+extract via `seqfeat/assets.py` (unless `--no-auto-download`)
- ✅ Output contract:
  - per-DB raw hit TSVs: `{prefix}.fimo_<DB>.tsv`
  - per-seq summary: `{prefix}.fimo_summary.tsv` (aliases-only)
  - per-DB significant wide tables: `{prefix}.fimo_<DB>_sig_hits_score.tsv`
- ✅ `--fimo-q-cutoff` controls sig-hit definition; run plan records the effective cutoff used

## P2.5 — Sequence composition features ✅

- ✅ `polyrun` — max homopolymer lengths
- ✅ `gc` — GC content (`gc.length`, `gc.gc_count`, `gc.gc_content`)
- ✅ `kmer` — k-mer counts (default 5-mers; configurable via `--kmer-k`)
- ✅ Convenience exports derived from final matrix:
  - `{prefix}_polyrun.tsv`
  - `{prefix}_gc.tsv`
  - `{prefix}_kmer.k<k>.tsv`

## P3 — Feature expansion ✅/WIP

- ✅ `dnashape` — DNAshapeR per-position shape features (uniform-length required; mixed-length detected and skipped)
- ✅ `deepbind` — DeepBind binding scores with asset auto-download + IDS generation
  - IDS is filtered by species/tech and pruned to models that have `db/params/<ID>.txt`
  - cached IDS is validated and regenerated if stale
- [ ] DeepSEA features
- [ ] Optional “summarized dnashape” mode (mean/max/std per shape) to reduce dimensionality
- [ ] Optional paired mode (ref/alt; seq1/seq2) across supported inputs

## P4 — Engineering / UX

- [ ] Strengthen test coverage (pytest) for:
  - presence of new feature columns in `features.tsv` (incl. deepbind, dnashape)
  - correctness of convenience exports (`*_deepbind.tsv` included)
  - categories exclude hit-level raw FIMO columns
  - `--kmer-k` changes output deterministically
  - deepbind IDS pruning: no IDs without `db/params/<ID>.txt`
- [ ] Improve `--resume` UX (warn if requested features differ from cached chunks)
- [ ] Add `seqfeat features list` and `seqfeat outputs describe` helpers (optional)
