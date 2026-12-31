# SeqFeat input formats

SeqFeat autodetects the input format from `--input1` and produces a sequence-level feature matrix. The input format determines how sequences are obtained; each selected feature family may impose additional sequence requirements.

## Supported formats

| Format | Single mode | Paired mode | Requires `--genome` |
|---|---|---|---|
| FASTA | Yes | Yes, with two matched FASTA files | No |
| BED (3–6 columns) | Yes | No | Yes |
| VCF-style TSV | Yes | REF and ALT generated internally | Yes |

## 1. FASTA

Provide a FASTA file containing one record per sequence. Multiline sequence records are supported.

Example:

```fasta
>region_1
ACGTACGTACGT
>region_2
AACCGGTTAACC
```

Run a single-input analysis:

```bash
seqfeat run \
    --input1 sequences.fa \
    --features gc,kmer,polyrun \
    --outdir out \
    --prefix single_demo
```

Each input record corresponds to one output row.

### Sequence identifiers and normalization

SeqFeat supports input sanitization, enabled by default through `--sanitize`. Sequence identifiers may be normalized for compatibility with downstream tools. For example, original FASTA identifiers may be converted to internal identifiers such as `seq0`, `seq1`, and so on.

When identifier mappings are written, retain them to relate the output `seq_id` column to the original FASTA records:

- `{prefix}.id_map.input1.tsv`
- `{prefix}.id_map.input2.tsv` (paired analyses)

The normalized primary and secondary FASTA paths, when applicable, are recorded in `{prefix}.run_plan.json` under `normalized_fasta_1` and `normalized_fasta_2`. These normalized inputs are the relevant reference for verifying the identity and order of final output rows.

Do not assume that the final `seq_id` values exactly match the original FASTA headers. Use the identifier mappings and normalized FASTA records to interpret them.

### Paired FASTA

Paired mode accepts two corresponding sets of sequences:

```bash
seqfeat run \
    --mode paired \
    --input1 ref.fa \
    --input2 alt.fa \
    --features gc,kmer,polyrun \
    --outdir out \
    --prefix paired_demo
```

Requirements:

- Both files must contain the same number of records.
- Corresponding sequence pairs must appear in the same record order.
- Paired records are aligned using SeqFeat's normalized sequence identifiers.
- The two files must be prepared so that each record pair represents the intended biological comparison.

The authoritative merged feature matrix contains input-side-specific features. Compatible numeric features are also represented in the differential feature matrix, calculated as:

```text
input2 - input1
```

For ALT-minus-REF differences, provide REF sequences as `--input1` and ALT sequences as `--input2`.

The `--write-side-tables` and `--write-per-feature-tables` options enable optional convenience tables; they are disabled by default and are not required for paired differential outputs.

## 2. BED

BED inputs contain genomic intervals. SeqFeat requires `--genome` for interval-to-sequence conversion.

- BED files may contain 3–6 columns.
- When a BED name column is present, it is used as a source identifier; otherwise IDs are generated.
- Each interval produces one output row when successfully converted and processed.
- After sequence conversion, features are computed using the same feature-specific requirements as FASTA input.

Paired BED mode is not implemented. For an explicit paired analysis, prepare two corresponding FASTA files and use paired FASTA mode.

## 3. VCF-style TSV variant tables

SeqFeat accepts a tab-delimited variant table containing genomic positions and alleles. The minimum documented columns are:

| Column | Description |
|---|---|
| `chrom` | Chromosome |
| `pos` | Variant position |
| `ref` | Reference allele |
| `alt` | Alternate allele |

The precise reference/assembly configuration must be appropriate for the variant coordinates and the genome resources available to the SeqFeat installation.

- Supply `--genome`.
- Supply the variant table as `--input1`.
- Do not supply `--input2` or request explicit paired FASTA mode.
- SeqFeat generates reference and alternate sequences internally.
- `--flank` controls the flanking window length (default: 150).
- `--indel-policy` controls indel handling (`skip`, `pad`, or `allow`; default: `skip`).

Optional identifier columns depend on the input-reader contract.

## 4. Feature-specific sequence handling

The underlying input format does not guarantee that every requested feature can process the input. The following restrictions apply at the feature level.

| Feature | Input considerations |
|---|---|
| `polyrun` | Computes maximum homopolymer runs from DNA sequence. |
| `gc` | Counts canonical A/C/G/T bases toward `gc.length`. |
| `kmer` | Excludes k-mer windows containing non-ACGT characters. Default k = 5. |
| `fimo` | Requires compatible DNA sequences and selected motif databases. |
| `dnashape` | Requires uniform sequence lengths in the processed data; supports DNAshape-specific center truncation. |
| `deepbind` | Converts non-ACGT symbols to N only in DeepBind-specific inputs. |
| `deepsea` | Sequence requirements depend on the selected HumanBase API or local Sei backend. |

### DNAshape fixed-window preprocessing

DNAshape generates position-specific features, so feature schemas can differ when sequence lengths differ. Mixed-length inputs may cause the feature to be skipped if its uniform-length requirements are not satisfied.

To obtain a common positional schema for sufficiently long sequences, use:

```bash
--dnashape-window-size 200 --dnashape-center-policy middle
```

Behavior:

- Sequences longer than the requested window are center-truncated.
- Shorter sequences are not padded by this preprocessing option.
- In single mode, the window is centered on the sequence midpoint.
- In paired mode, the default policy assumes the variant is at the sequence midpoint.
- Only DNAshape receives the truncated sequence; other feature families use the full input sequence.

A 200-bp window is useful for combining DNAshape features across datasets with input lengths of at least 200 bp. It does not, by itself, ensure a common positional schema when some sequences are shorter than the requested window.

### DeepBind nucleotide handling

DeepBind-specific preprocessing converts every nucleotide symbol other than A, C, G, or T to N. This handling applies only to the sequences passed to DeepBind and does not alter the normalized parent FASTA or the inputs supplied to other feature families.

### DeepSEA / HumanBase API

With `--deepsea-backend api`, SeqFeat submits sequence inputs to HumanBase and checks the returned prediction IDs against the submitted FASTA identifiers.

The backend and model can be set using:

```bash
--deepsea-backend api --deepsea-model sei --deepsea-assembly hg38
```

Select the appropriate model and assembly for the input and confirm the service's applicable input requirements. API execution requires network access.

### Local Sei

With `--deepsea-backend sei_local`, SeqFeat uses locally available Sei model and resource assets.

The default required input length is 4096 bp. Input-length handling is controlled by:

| Option | Values or default |
|---|---|
| `--sei-input-mode` | `auto`, `exact`, `pad` (default: `auto`) |
| `--sei-short-policy` | `error`, `padN` (default: `error`) |
| `--sei-require-len` | 4096 by default |

For exact-length model inputs:

```bash
--deepsea-backend sei_local --deepsea-model sei --sei-input-mode exact
```

Do not assume that padding short sequences is equivalent to providing the surrounding genomic sequence context. Select padding only when scientifically appropriate.

## 5. Input preparation and validation checklist

Before starting a run:

- Confirm the input format and feature requirements.
- Confirm that sequence pairs are correctly aligned and ordered in paired FASTA analyses.
- Use the appropriate genome assembly for genomic coordinates.
- Check sequence lengths before requesting positional DNAshape features or local Sei inference.
- Choose the intended sign of paired differences by setting input1 and input2 accordingly.
- Use a new output directory or prefix when changing input sequences or incompatible run settings.

After the run completes, retain the normalized FASTA and identifier mappings alongside the run plan. They are important for establishing row identity, interpreting the output, resuming work, and structurally auditing completed analyses:

```bash
seqfeat audit --outdir out --prefix paired_demo
```

See [Outputs](OUTPUTS.md) and the [main README](../README.md) for the output contract, execution options, and audit requirements.
