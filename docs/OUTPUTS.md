# SeqFeat outputs

This document describes the output contract for SeqFeat runs. Paths are relative to the directory specified by `--outdir`, unless otherwise noted. Output names use the selected `--prefix`.

## 1. Output overview

| Output | Role | When generated |
|---|---|---|
| `{prefix}.features.tsv` | Authoritative sequence-level feature matrix | Completed final integration |
| `{prefix}.features.diff.tsv` | Differential feature matrix | Applicable paired analyses |
| `{prefix}.features.schema.tsv` | Ordered feature matrix schema | Completed final integration |
| `{prefix}.features.diff.schema.tsv` | Ordered differential matrix schema | Applicable paired analyses |
| `{prefix}.features_categories.tsv` | Feature column data dictionary | Completed final integration |
| `{prefix}.run_plan.json` | Run configuration and planned work | Run planning |
| `{prefix}.merge_report.tsv` | Feature integration and row-identity validation | Final integration |
| `{prefix}.id_map.input1.tsv` | Original-to-normalized identifier mapping | When written by input normalization |
| `{prefix}.id_map.input2.tsv` | Secondary identifier mapping | When written for paired inputs |
| `logs/{prefix}.chunk_status.tsv` | Chunk and job lifecycle records | During execution |
| `logs/{prefix}.seqfeat.log` | Detailed execution log | During execution |
| `logs/{prefix}.audit.tsv` | Structural integrity report | After running `seqfeat audit` |

The final feature and differential matrices are the primary data products. Other exports are convenience views, metadata, or intermediate artifacts.

Runs using `--no-final-merge` do not generate the final integrated tables in that stage. Complete the integration before downstream analysis or auditing.

## 2. Authoritative feature matrix

### `{prefix}.features.tsv`

The final feature matrix contains one row per processed sequence or sequence pair, with a `seq_id` column and columns produced by the selected feature families.

The exact schema depends on the requested features, the sequence lengths, feature settings, and the selected databases or model assets.

Representative single-input columns:

| Feature family | Representative column names |
|---|---|
| `polyrun` | `polyrun.max_polyA_len`, `polyrun.max_polyT_len` |
| `gc` | `gc.length`, `gc.gc_count`, `gc.gc_content` |
| `kmer` | `kmer.k`, `kmer.n_windows`, `kmer.k5_AAAAA` |
| `dnashape` | `dnashape.<shape>.nt<i>` |
| `fimo` | `fimo.<db_slug>.n_hits`, `fimo.<db_slug>.min_pvalue`, `fimo.<db_slug>.min_qvalue`, `fimo.<db_slug>.max_score` |
| FIMO significant-hit features | `fimo_n_<DB>_motif_id_<MID>_alt_id_<ALT>`, `fimo_score_<DB>_motif_id_<MID>_alt_id_<ALT>` |
| `deepbind` | `deepbind.<MODEL_ID>` |
| `deepsea` | `deepsea.<prediction_column>` |

Naming conventions:

- `<db_slug>` denotes the normalized database token used in feature columns.
- `<DB>` denotes the database token used in FIMO filenames and wide significant-hit column names.
- `<MODEL_ID>` denotes a DeepBind model identifier.
- The emitted schema files provide the exact column names and ordering for an individual run.

### Row identity

Final matrix rows follow the normalized sequence backbone used for the run. SeqFeat can normalize FASTA identifiers, so `seq_id` must not be assumed to equal an original FASTA header.

The identifier maps, normalized FASTA paths in the run plan, and final merge report provide the information needed to relate output rows to input sequences.

## 3. Paired outputs

Paired analyses produce side-specific features within the authoritative feature matrix, including columns such as:

- `gc.input1.gc_content`
- `gc.input2.gc_content`
- `kmer.input1.k5_AAAAA`
- `kmer.input2.k5_AAAAA`

The exact side-specific naming depends on the feature family.

### `{prefix}.features.diff.tsv`

Compatible numeric features are represented in a separate differential matrix using:

```text
difference = input2 - input1
```

For an ALT-minus-REF analysis, specify REF as `--input1` and ALT as `--input2`.

Example differential columns include:

- `gc.diff.gc_content`
- `gc.diff.gc_count`
- `kmer.diff.k5_AAAAA`

The differential matrix is not necessarily half the width of the full feature matrix: only compatible columns are represented, and the resulting schema depends on the selected feature families.

Wide FIMO significant-hit features are schema-aligned before differential computation. Absent motif-side significant hits are zero-filled where required by the fixed motif schema. This does not imply that arbitrary missing values in other feature families are zero-filled.

The authoritative feature and differential matrices use the same normalized row identities and ordering in a completed paired run.

### Optional global side tables

Use `--write-side-tables` to enable:

- `{prefix}.features.input1.tsv`
- `{prefix}.features.input2.tsv`

This option is disabled by default. Global side tables are convenience exports and are not required to obtain the paired differential matrix.

## 4. Schema files and data dictionary

### `{prefix}.features.schema.tsv`

Records the exact ordered column schema for the authoritative feature matrix.

### `{prefix}.features.diff.schema.tsv`

Records the exact ordered column schema for the differential matrix, when applicable.

Schema files have the following documented structure:

```tsv
column_index_1based	column
1	seq_id
2	gc.input1.gc_content
3	gc.input1.gc_count
```

These files allow column identity and order to be verified without loading the full feature matrix.

### `{prefix}.features_categories.tsv`

A row-per-column data dictionary for the sequence-level feature columns in the final feature matrix. It includes the selected feature families and wide FIMO significant-hit features.

Raw FIMO hit-level columns are not included because they are not sequence-level features.

When combining feature matrices generated by different runs, compare their exact schema rather than relying only on the feature-family names or the total number of columns. DNAshape window size, k-mer size, motif databases, and model selections can all change the schema.

## 5. FIMO outputs

FIMO contributes sequence-level summary statistics and motif-specific significant-hit features to the authoritative feature matrix.

The significance criterion is:

```text
q-value <= --fimo-q-cutoff
```

The default cutoff is 0.05.

Top-level FIMO side exports are enabled by default through `--write-fimo-side-tables`. They may include the following documented output families; exact files and side-specific naming depend on the run mode and FIMO configuration.

### Raw hit-level tables

`{prefix}.fimo_<DB>.tsv`

Examples for single-input analyses include:

- `{prefix}.fimo_CIS_BP.tsv`
- `{prefix}.fimo_ENCODE.tsv`

These are hit-level tables rather than sequence-level feature matrices. They can be much larger than their sequence-level summaries.

### Sequence-level FIMO summary

`{prefix}.fimo_summary.tsv`

Representative alias columns include:

- `fimo_<DB>_n_hits`
- `fimo_<DB>_min_pvalue`
- `fimo_<DB>_min_qvalue`
- `fimo_<DB>_max_score`

### Significant-hit counts and mean scores

`{prefix}.fimo_<DB>_sig_hits_score.tsv`

Representative columns:

| Column pattern | Meaning |
|---|---|
| `fimo_n_<DB>_motif_id_<MID>_alt_id_<ALT>` | Number of significant hits for the motif |
| `fimo_score_<DB>_motif_id_<MID>_alt_id_<ALT>` | Mean score of significant hits for the motif |

SeqFeat maintains a fixed motif-specific schema with zero-filled absent significant hits where applicable.

### Suppressing bulky FIMO side tables

Use:

```bash
--no-write-fimo-side-tables
```

This prevents the corresponding top-level FIMO side exports from being generated. FIMO-derived feature columns are still constructed internally and included in the authoritative feature and differential matrices.

The flags controlling FIMO side tables and optional per-feature convenience exports are distinct.

## 6. DeepBind and DeepSEA / Sei outputs

### DeepBind

DeepBind contributes sequence-level model-score columns such as:

```text
deepbind.<MODEL_ID>
```

The selected model panel determines the set of feature columns. SeqFeat resolves the DeepBind executable and model assets and validates the selected identifiers against available parameter files.

### DeepSEA / Sei

The `deepsea` feature family contributes regulatory prediction columns such as:

```text
deepsea.<prediction_column>
```

The schema depends on the selected model and backend. API and local Sei inference use different execution workflows and may produce backend-specific intermediate or cache artifacts.

DeepSEA API submission state and downloaded outputs may be retained under `.out/deepsea/{prefix}/` where applicable. Local Sei may write prediction HDF5 caches when `--sei-write-h5-cache` is enabled.

For downstream feature analysis, use the authoritative integrated tables rather than assuming that internal prediction cache formats are stable across backends.

## 7. Optional convenience exports

The following controls are independent:

| Option | Default | Purpose |
|---|---|---|
| `--write-per-feature-tables` | Disabled | Write convenience tables for individual feature families |
| `--write-side-tables` | Disabled | Write global paired side tables |
| `--write-fimo-side-tables` | Enabled | Write top-level FIMO raw/significant-hit side exports |

For applicable single-input runs, optional per-feature exports can include:

- `{prefix}_polyrun.tsv`
- `{prefix}_gc.tsv`
- `{prefix}_kmer.k<k>.tsv`
- `{prefix}_dnashape.tsv`
- `{prefix}_deepbind.tsv`
- `{prefix}_deepsea.tsv`
- `{prefix}_fimo.tsv`
- `{prefix}_fimo_sig.tsv`

Applicable paired per-feature exports can include:

- `{prefix}_<feature>.input1.tsv`
- `{prefix}_<feature>.input2.tsv`
- `{prefix}_<feature>.diff.tsv`

These exports are not the required primary data products. Their availability depends on the selected features and output flags.

For large-scale workflows, avoid enabling unnecessary convenience exports because they may increase memory usage, disk I/O, and storage requirements.

## 8. Run plan and normalized input artifacts

### `{prefix}.run_plan.json`

The run plan records run configuration and resolved execution metadata, including:

- Input paths, mode, selected features, and relevant configuration.
- Normalized FASTA paths and identifier mapping paths.
- Resolved feature and model assets.
- Dependency-check results.
- DNAshape preprocessing settings.
- Feature-specific chunk plans.
- Resource profile and effective Slurm resource settings.
- Final merge configuration.

The `chunking.per_feature` and `feature_chunks` entries describe independent chunk grids.

For each planned feature chunk, `feature_chunks` can record:

- `chunk_id`
- `feature`
- `chunk_size`
- `row_start`
- `row_end`
- `dir`
- `status`

The verified independent-chunk plan uses zero-based inclusive row boundaries. Expected chunk row counts are therefore calculated as:

```text
row_end - row_start + 1
```

The plan establishes expected work. The presence of a planned chunk entry does not by itself prove that the chunk succeeded.

### Identifier maps and normalized FASTA

Normalized input FASTA and identifier maps may be written using filenames such as:

- `{prefix}.input1.sanitized.fa`
- `{prefix}.input2.sanitized.fa`
- `{prefix}.id_map.input1.tsv`
- `{prefix}.id_map.input2.tsv`

Retain them to support input provenance, sequence-ID interpretation, and structural validation.

## 9. Internal feature-chunk outputs

SeqFeat organizes independent feature chunks under:

```text
.out/chunks/{prefix}/{feature}/chunk_0000/
```

For example:

```text
.out/chunks/demo/gc/chunk_0000/
├── demo.gc.chunk_0000.features.tsv
├── demo.gc.chunk_0000.STATUS.json
├── demo.gc.chunk_0000.feature_meta.json
├── demo.gc.chunk_0000.input1.sanitized.fa
├── DONE
└── .out/features/
```

Additional side-specific FASTA files, feature-specific intermediates, job scripts, or logs may be present depending on the execution mode and feature.

### Feature-chunk TSV

The chunk feature table is the feature-specific result used for final integration. Each feature can have its own chunk size, number of chunks, and column schema.

### `STATUS.json`

The verified validation metadata contains fields including:

- `table_path`
- `n_rows`
- `n_cols`
- `columns`
- `columns_hash`
- `expected_rows`
- `row_count_ok`

The ordered column hash supports detection of schema changes that would not be apparent from column counts alone.

### Completion markers and resume

Resume is enabled by default. SeqFeat validates relevant chunk outputs before reusing them rather than relying solely on the existence of a completion marker.

If input records, feature definitions, model panels, or schemas change, use a different prefix or output directory to avoid reusing incompatible cached results.

Keep the chunk directory tree if the run may require resume, merge-only execution, or chunk-level auditing.

## 10. Execution and validation reports

### `logs/{prefix}.chunk_status.tsv`

A machine-readable record of chunk and merge events. Fields can include:

- Feature, chunk identifier, job identifier, and event.
- Job state, exit code, and retry attempt.
- Expected and observed row and column counts.
- Slurm accounting fields when available.
- Failure classification, retryability, retry decisions, and recommended action.
- Effective sbatch arguments and job log paths.

Not every field is populated for every event or executor. For example, a serial run does not have a Slurm job ID.

The status log is an event history rather than simply a list of final states. A historical recoverable failure need not indicate an unsuccessful completed run if a subsequent retry succeeds.

### `{prefix}.merge_report.tsv`

Records feature-level integration outcomes and validation against the sequence backbone.

Verified columns include:

```text
feature
status
expected_rows
observed_rows
observed_columns
missing_vs_backbone
extra_vs_backbone
duplicated_seq_ids
join_type
path
message
```

A successful report should have no missing, extra, or duplicated sequence IDs in successfully integrated features.

### Execution logs

The detailed execution log is written to `logs/{prefix}.seqfeat.log`.

A separate user-facing progress log is produced using the configured log destination. The location can be controlled with `--log-file`.

## 11. Structural audit

After final integration completes, run:

```bash
seqfeat audit \
    --outdir out \
    --prefix demo
```

The audit uses the run plan, normalized primary FASTA, expected feature chunks, chunk status metadata, and exported final-table schemas.

It checks:

- Expected final table and chunk existence.
- Exact normalized sequence ID identity and order.
- Expected row count and physical TSV row widths.
- Column identity and order against recorded schemas.
- Chunk status metadata schema hashes.
- Coverage of planned chunk row ranges.
- Differential table structure for paired analyses.

The report is written to:

```text
logs/{prefix}.audit.tsv
```

The report contains these columns:

| Column | Description |
|---|---|
| `scope` | Final table, chunk, or plan finding |
| `feature` | Feature family or final table name |
| `chunk` | Chunk identifier, when applicable |
| `status` | OK, FAIL, or MISSING |
| `expected_rows` | Expected row count |
| `observed_rows` | Observed rows processed by the check |
| `observed_columns` | Observed column count |
| `path` | Audited artifact path |
| `message` | Validation result or failure reason |

When a table fails early, observed counts may be partial rather than full-table totals.

| CLI exit code | Meaning |
|---|---|
| 0 | Structural audit passed |
| 1 | Structural failure detected |
| 2 | Audit could not be performed |

The audit streams feature tables row by row. It does not independently recompute feature values, validate all numerical values, prove biological correctness, or provide comprehensive Slurm failure diagnostics.

Because the audit expects final matrices and planned chunks, run it after final integration and before removing internal artifacts.

## 12. Recommended downstream workflow

1. Confirm that the final integration stage has completed.
2. Examine the merge report and chunk status records for structural or execution problems.
3. Run `seqfeat audit` and check its exit code.
4. Retain the schema, run plan, and identifier maps with the final data.
5. Use the authoritative feature matrix or differential matrix for downstream analyses.
6. Perform feature-specific numerical and scientific validation appropriate to the intended analysis.

See the [main README](../README.md) and [Input Formats](INPUT_FORMATS.md) for configuration and input preparation.
