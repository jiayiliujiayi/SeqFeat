# SeqFeat — Input Formats

This document defines the supported input formats and the normalization rules applied before featurization.

---

## Supported formats

- FASTA
- BED (3-column or 4-column with name)
- VCF TSV (5-column TSV): chr, pos, name, ref, alt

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
- Paired mode:
  - `input1` and `input2` must have same number of records (else error)
  - per-row sequence lengths should match; otherwise DNAshapeR ineligible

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
BED is converted to FASTA using bedtools `getfasta`.

Rules:
- Intervals are resized to a fixed target length before extraction:
  - Single mode: target_len = max interval length within the file
  - Paired mode: target_len = max(max_len(input1), max_len(input2)) shared across both inputs

---

## VCF TSV (5-column)

### Definition
A **tab-delimited** file with **at least 5 columns**, interpreted as:

1. `chr`  (e.g., chr1)
2. `pos`  (1-based position; VCF-like)
3. `name` (variant ID; may be empty or '.')
4. `ref`
5. `alt`

Extra trailing columns may be ignored depending on reader strictness.

### Example
```tsv
chr1	100000	weird:0*<a>	A	G
chr1	100010	rsTest1	C	T
chr2	200000	.	G	A
chr3	300000	indel:del1	AT	A
```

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

Variant application:
- SNVs: substitute center base
- Indels: governed by `--indel_policy` (e.g., skip / pad / allow)
  - If skipping indels, the tool should preserve row alignment (implementation-defined; tracked in stats)

### Mode rules
- VCF TSV is **single input only**:
  - `--input2` is invalid
  - `--mode paired` is ignored (pairing is internally ref vs alt)

---

## Reference genome requirements

BED and VCF TSV require a genome FASTA for sequence extraction:
- Provide `--genome hg19|hg38`
- Provide `--asset-dir` (default: `assets/`)

If the FASTA is missing, the tool can auto-download once unless disabled.

---

## Common pitfalls

- VCF TSV parsing errors often come from:
  - extra tabs (creating >5 columns unexpectedly)
  - spaces instead of tabs
  - missing fields

Recommended validation:
```bash
awk -F'\t' 'NF<5 || NF>5 {print NR, NF, $0}' vars.tsv
```
