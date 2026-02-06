# SeqFeat — Input Formats

This document defines the supported input formats and the normalization rules applied before featurization.

---

## Supported formats

- FASTA (`.fa/.fasta/.fna`)
- BED (`.bed`; 3-column or 4-column with name)
- VCF TSV (VCF-like 5-column TSV): `chr, pos, name, ref, alt` (extra columns ignored)

Format detection is currently extension-based.

---

## FASTA

### Requirements
- Standard FASTA format:
  - header lines start with `>`
  - sequence lines follow headers (single-line sequences recommended)

### Sanitization
If `--sanitize` (default TRUE):
- Headers are replaced with `seq0..seqN-1`
- An ID map TSV is exported:
  - `seq_id`, `row_index`, `orig_id`

### Gatekeeper checks
- Single mode: if sequences have mixed lengths, DNAshapeR is marked ineligible (warn + skip later)

---

## BED

### Requirements
- 3 columns: `chr  start  end` (0-based, half-open)
- Optional 4th column: `name`
- Tab-delimited recommended.

### Sanitization
If `--sanitize`:
- If a name column exists, it is mapped; otherwise one is created.
- Output IDs become `seq0..seqN-1`
- ID map TSV is exported and the mapping path is logged.

### Normalization (requires reference genome)
BED is converted to FASTA using the reference genome FASTA (and a fixed-length resize policy).

Rules:
- Intervals are resized to a fixed target length before extraction:
  - Single mode: `target_len = max interval length within the file`

---

## VCF TSV (5-column)

### Definition
A **tab-delimited** file with **at least 5 columns**, interpreted as:

1. `chr`  (e.g., chr1)
2. `pos`  (1-based position; VCF-like)
3. `name` (variant ID; may be empty or '.')
4. `ref`
5. `alt`

**Extra trailing columns are ignored**. Lines starting with `#` are ignored.

### Sanitization
If `--sanitize`:
- `name` (if usable) is mapped; otherwise `seq0..seqN-1` assigned
- ID map TSV is exported:
  - `seq_id`, `row_index`, `orig_id`

### Normalization (requires reference genome)
VCF TSV is converted into **two FASTA files**:
- `ref` windows: `{prefix}.ref.sanitized.fa`
- `alt` windows: `{prefix}.alt.sanitized.fa`

Window definition:
- `--flank` bases on each side (default: 150)
- window length is `2*flank + 1`

Mode rules:
- VCF TSV is **single input only**:
  - `--input2` is invalid
  - `--mode paired` is ignored (pairing is internally ref vs alt)

---

## Reference genome requirements

BED and VCF TSV require a genome FASTA for sequence extraction:
- Provide `--genome hg19|hg38`
- Provide `--asset-dir` (default: `assets/`)

If the FASTA is missing, the tool can auto-download once unless disabled (`--no-auto-download`).

---

## Motif DB requirements (FIMO)

If you run feature `fimo`, you must provide `--motif-db`.

Accepted `--motif-db` values:
- `CIS_BP` (download MEME motif bundle → extract `CIS-BP_* / Homo_sapiens.meme`)
- `ENCODE` (download Factorbook motif catalog)
- a direct path to a local `.meme` file

Multiple DBs are supported (comma-separated or repeated flags):
```bash
--motif-db CIS_BP,ENCODE
# or
--motif-db CIS_BP --motif-db ENCODE
```

Motif assets are cached under `{asset_dir}/motifs/` unless `--no-auto-download` is set.

---

## Common pitfalls

- VCF TSV parsing errors often come from:
  - spaces instead of tabs
  - missing fields (`NF<5`)

Recommended validation:
```bash
awk -F'\t' 'NF<5 {{print NR, NF, $0}}' vars.tsv
```
