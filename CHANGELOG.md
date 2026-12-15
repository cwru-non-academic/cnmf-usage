# Changelog

All notable changes to `cnmf-usage` are documented here.

## [Unreleased]

## [0.1.1] - 2026-12-15

### Changed

- Expanded Python support to 3.12, 3.13, and 3.14.
- Extended CI testing to all supported Python versions.
- Updated installation instructions and README badges.
- Validated numerical reproducibility across supported Python versions without changing runtime dependency pins.


## [0.1.0] - 2026-10-08

### Added

- Fixed-reference cNMF program usage back-calculation from AnnData count layers.
- Human glioma myeloid K14 reference.
- Mouse glioma myeloid K14 ortholog reference.
- Human adult glioma all-cell K18 reference.
- Python API and command-line interface.
- Input validation for count matrices and gene identifiers.
- Per-cell and run-level QC.
- SHA-256 integrity verification for bundled reference spectra.
