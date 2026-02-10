# SeqFeat Input Formats

SeqFeat supports multiple input formats for `--input1`. Format is autodetected.

## 1) FASTA

- Input: a FASTA file, one record per sequence.
- Output rows: one row per FASTA record (`seq_id` derived from header, possibly sanitized).

Sanitization:
- FASTA record IDs may be sanitized into stable `seqN` IDs depending on `--sanitize`.
- If sanitization changes IDs, `{prefix}.id_map.input1.tsv` is written.

Sequence letters:
- Features generally assume DNA.
- `gc` and `kmer` treat only A/C/G/T as valid; `gc.length` counts A/C/G/T only, and `kmer` skips windows containing non-ACGT characters (e.g., `N`).

DNAshapeR compatibility:
- `dnashape` requires **uniform sequence length** within the FASTA being processed (per-chunk). Mixed-length inputs should be split by length or run without `dnashape`.
- SeqFeat detects mixed lengths and skips `dnashape` with a warning.

DeepBind compatibility:
- `deepbind` consumes the chunk FASTA via stdin (DeepBind supports FASTA input) and emits per-sequence model score columns.
- DeepBind does not require uniform length, but runtime scales with number of models selected.

## 2) BED (3–6 columns)

- Requires `--genome` to extract sequence from a reference FASTA.
- `name` column is used if present; otherwise IDs are generated.
- Output rows: one row per BED interval.
- Once intervals are converted to FASTA internally, features behave identically to FASTA mode (including `deepbind`).

## 3) VCF-TSV variant table

- Requires `--genome`.
- Input is a tab-delimited table representing variants.
- SeqFeat currently emits ref/alt sequences internally; paired mode is not fully implemented in this pipeline.

Expected columns (minimum):
- `chrom`, `pos`, `ref`, `alt`
Optional:
- an identifier column (e.g., `id`/`name`), depending on your input reader contract.

## Notes on paired mode

- Paired mode (`--mode paired`) is planned, but chunking+paired support is not implemented in this pipeline version.
