<h1 align="center">cnmf-usage</h1>

<p align="center">
  <a href="https://pypi.org/project/cnmf-usage/"><img src="https://img.shields.io/pypi/v/cnmf-usage" alt="PyPI"></a>
  <a href="https://pypi.org/project/cnmf-usage/"><img src="https://img.shields.io/pypi/pyversions/cnmf-usage" alt="Python versions"></a>
  <a href="https://github.com/cwru-non-academic/cnmf-usage/actions/workflows/tests.yml"><img src="https://github.com/cwru-non-academic/cnmf-usage/actions/workflows/tests.yml/badge.svg?branch=main" alt="Tests"></a>
  <a href="https://codecov.io/gh/cwru-non-academic/cnmf-usage"><img src="https://codecov.io/gh/cwru-non-academic/cnmf-usage/graph/badge.svg" alt="Coverage"></a>
  <a href="https://github.com/astral-sh/ruff"><img src="https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json" alt="Ruff"></a>
  <a href="https://doi.org/10.3390/life16122061"><img src="https://img.shields.io/badge/publication-Life-blue" alt="Publication"></a>
  <a href="https://cnmf-usage.tymillerlab.org/"><img src="https://img.shields.io/badge/web_app-open-blue" alt="Web app"></a>
</p>

<p align="center"> Back-calculates per-cell cNMF program usage from fixed reference spectra using raw or corrected counts stored in an AnnData object </p>

## Scope

The bundled human reference programs were derived from single-cell RNA-seq of human adult diffuse gliomas. The source study included IDH-mutant and IDH-wild-type tumors, primary and recurrent tumors, and both low- and high-grade gliomas.
The references should be used when the species, cell population, and biological context of the input data are appropriate for the selected reference. They are not intended as general-purpose programs for unrelated tumor types.
The mouse K14 reference is an ortholog-mapped version of the human glioma myeloid K14 reference for use with mouse glioma myeloid data.

## Available references

| Reference | Species | Programs | Intended input |
| --- | --- | ---: | --- |
| `human_glioma_myeloid_k14` | Human | 14 | Adult diffuse glioma myeloid cells |
| `mouse_glioma_myeloid_k14_ortholog` | Mouse | 14 | Mouse glioma myeloid cells |
| `human_adult_glioma_allcell_k18` | Human | 18 | Adult diffuse glioma all-cell data |

Reference choice should match the species, cell population, and biological context of the dataset.
Program names are defined by each reference and are not necessarily identical between the human and mouse K14 references.

## Installation

Supports Python 3.12, 3.13, and 3.14. Installation in a dedicated Python environment is recommended. All supported Python versions use the same pinned runtime dependencies.

### Via pip

```bash
pip install cnmf-usage
```

### Via uv

```bash
uv venv --python 3.14
source .venv/bin/activate
uv pip install cnmf-usage
```

Python 3.12 or 3.13 can also be used to create the environment.

### Verify installation

```bash
cnmf-usage --version
```

## Input

Input is an AnnData `.h5ad` file with raw or corrected counts stored in a named layer.
For example:
```python
adata.layers["counts"]
```

Only the layer specified by `counts_layer` is used for back-calculation. `.X`, `.raw`, and other layers are not used as substitutes.
Normalized or log-transformed expression must not be supplied as the count layer. Input validation stops the run if the selected layer appears normalized or log-transformed, or if fewer than two cells are supplied.
`adata.var_names` must contain gene symbols that match the selected reference. Matching is exact and case-sensitive. Human references require human gene symbols, and the mouse reference requires mouse gene symbols.
Gene identifiers are not converted automatically. For example, Ensembl IDs are not converted to gene symbols.
A run with no shared genes fails validation.
All supplied cells are scaled and fitted together. Do not split cells that you want to compare into separate runs.

## Python usage

```python
import scanpy as sc

from cnmf_usage import add_usage_to_obs, calculate_usage

adata = sc.read_h5ad("sample.h5ad")

result = calculate_usage(
    adata,
    reference="human_glioma_myeloid_k14",
    counts_layer="counts",
)

print(result.usage.head())
print(result.cell_qc.head())

print("Shared genes:", result.run_qc["n_shared_genes"])
print("NMF converged:", result.run_qc["nmf_converged"])

add_usage_to_obs(adata, result)
```

`result.usage` contains per-cell program usage percentages.
For cells with non-zero fitted usage, each row sums to 100%. Cells with zero total fitted usage remain `NaN` and are flagged by `zero_usage_cell` in the per-cell QC output.
`add_usage_to_obs` explicitly adds the usage percentages to `adata.obs`.

## Command line

```bash
cnmf-usage run \
  --input sample.h5ad \
  --reference human_glioma_myeloid_k14 \
  --counts-layer counts \
  --output-dir cnmf_usage_output
```

Run:

```bash
cnmf-usage run --help
```

to see all available options.
The command stops if its result files already exist in the output directory. Use `--overwrite` to replace them.

The command writes:

- `usage_percent.tsv`: per-cell program usage percentages.
- `raw_w.tsv`: fitted non-negative program weights before percentage normalization.
- `cell_qc.tsv`: per-cell reference-gene and fit QC.
- `run_qc.json`: reference information, software versions, gene coverage, NMF convergence information, and run-level QC.

## Method

The package projects new expression data onto fixed cNMF programs:

```text
X ≈ W × H
```

where:

- `X` is the input expression matrix after fixed preprocessing.
- `H` is the fixed reference program matrix.
- `W` is the estimated program usage matrix.

The package does not learn new cNMF programs.
The workflow:

1. Matches shared genes using exact, case-sensitive gene symbols and preserves input gene order.
2. Subsets the count matrix to shared genes.
3. Scales each shared gene to unit variance across all supplied cells without centering.
4. Fits non-negative matrix factorization with the reference matrix `H` fixed.
5. Converts each cell's fitted program weights in `W` to percentages.

This package calculates per-cell usage of existing gene programs using fixed-reference non-negative matrix factorization (NMF).
The package does not perform library-size normalization, log transformation, highly variable gene selection, batch correction, gene-name conversion, or missing-gene imputation.
Gene matching, scaling, NMF settings, and usage normalization are fixed by the package to preserve reproducibility. Bundled reference files are verified against stored SHA-256 hashes when they are loaded to detect accidental modification of the reference spectra.

## Interpretation and QC

Program usage is relative within each cell.
Because scaling and fitting use all supplied cells together, usage estimates can change when the set of cells in a run changes. Cells that should be compared should therefore be analyzed in the same run.

Useful QC fields include:

- `n_shared_genes`: number of genes shared between the input and reference.
- `program_mass_retained`: fraction of each reference program's total weight represented by the shared genes. A low value indicates that a larger part of that reference program is represented by genes absent from the input.
- `nmf_converged`: whether the fixed-H NMF fit converged within the allowed iterations.
- `relative_fit_error`: per-cell reconstruction error; larger values indicate a poorer fit to the reference programs.
- `zero_usage_cell`: flags cells for which the fitted program weights sum to zero.

## Tutorial

See the [single-sample tutorial](examples/tutorial.ipynb) for an end-to-end example.

## License

The software source code is licensed under the [MIT License](LICENSE).
The bundled reference spectra are distributed under the Creative Commons Attribution 4.0 International License (CC BY 4.0). See the [reference spectra license](src/cnmf_usage/data/references/LICENSE) for attribution and modification information.

## Citation

Crane, A. J., Sathish Kumar, V., Patel, S., & Miller, T. E. (2026).
**Cross-Species Projection of Human Glioma Myeloid Programs Identifies Transcriptionally Conserved Immunomodulatory States in Murine Models.**
*Life*, 16(12), 2061.
https://doi.org/10.3390/life16122061

```bibtex
@article{crane2026cross,
  author  = {Crane, Alexander J. and
             Sathish Kumar, Vrishabhadev and
             Patel, Sita and
             Miller, Tyler E.},
  title   = {Cross-Species Projection of Human Glioma Myeloid Programs Identifies Transcriptionally Conserved Immunomodulatory States in Murine Models},
  journal = {Life},
  year    = {2026},
  volume  = {16},
  number  = {12},
  pages   = {2061},
  doi     = {10.3390/life16122061},
  url     = {https://doi.org/10.3390/life16122061}
}
```

Miller, T. E., El Farran, C. A., Couturier, C. P., et al. (2025).
**Programs, origins and immunomodulatory functions of myeloid cells in glioma.**
*Nature*, 640, 1072–1082.
https://doi.org/10.1038/s41586-025-08633-8

```bibtex
@article{miller2025programs,
  author  = {Miller, Tyler E. and
             El Farran, Chadi A. and
             Couturier, Charles P. and
             Chen, Zeyu and
             D'Antonio, Joshua P. and
             Verga, Julia and
             Villanueva, Martin A. and
             Gonzalez Castro, L. Nicolas and
             Tong, Yuzhou Evelyn and
             Al Saadi, Tariq and
             Chiocca, Andrew N. and
             Zhang, Yuanyuan and
             Fischer, David S. and
             Heiland, Dieter Henrik and
             Guerriero, Jennifer L. and
             Petrecca, Kevin and
             Suva, Mario L. and
             Shalek, Alex K. and
             Bernstein, Bradley E.},
  title   = {Programs, origins and immunomodulatory functions of myeloid cells in glioma},
  journal = {Nature},
  year    = {2025},
  volume  = {640},
  number  = {8060},
  pages   = {1072--1082},
  doi     = {10.1038/s41586-025-08633-8},
  url     = {https://doi.org/10.1038/s41586-025-08633-8}
}
```
