# SeqFeat Changelog

## 0.1.0b1

First formal beta release of SeqFeat.

### Features

- Seven integrated sequence-feature families.
- Single and paired sequence analysis.
- Serial, local parallel, and Slurm execution.
- Feature-specific chunking and Slurm resource profiles.
- Memory-efficient streaming feature integration.
- Resume compatibility and cache integrity validation.
- Automatic recovery from selected recoverable Slurm failures.
- Structural output auditing and machine-readable execution reports.
- Feature-scoped external asset initialization.
- Merge-only execution without unnecessary computational dependency checks.

### Installation and reproducibility

- Core Python installation and Conda-based bioinformatics environment.
- Optional local Sei CPU and GPU runtime dependencies.
- Reproducible single and paired usage examples.
- Validated wheel and source distribution packaging.
- GitHub Actions regression testing and distribution builds.
- MIT license and CFF software citation metadata.

### Validation

- 216 regression tests and 10 subtests passed.
- Fresh Python and Conda environment installation verified.
- Single and paired GC numerical smoke tests passed.
- FIMO, DNAshapeR, DeepBind and local Sei CPU execution verified.
- Distribution content and license inclusion audits passed.

### Limitations

- External executables, pretrained models, motif databases and reference
  genomes are not bundled with the Python distributions.
- Third-party resources remain subject to their respective usage terms.
- Fresh-environment GPU execution and independent asset provisioning
  have not been comprehensively validated.
