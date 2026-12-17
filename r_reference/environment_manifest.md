# Reference environment manifest: SCTransform v2

Milestone 2.1, recorded 2026-12-17. Regenerate the version tables with `Rscript r_reference/r/session_info.R` (add `--load` for a full `sessionInfo()`).

## 1. Status

**The reference source is identified exactly, and since 2026-12-17 a complete reference runtime exists** (section 1.1). At the time of the audit, neither existing R installation could run SCTransform v2 with the estimator the authors recommend:

| R installation | Seurat + sctransform | glmGamPoi | What `vst.flavor = "v2"` does |
|---|---|---|---|
| Primary: CRAN build, R 4.5.3 | yes | **not installed** | Falls back to `method = "nb_offset"` (`MASS::glm.nb`), announced only by a message |
| Secondary: conda environment, R 4.5.3 | not installed | 1.22.0 | Cannot run |

The secondary R also crashes (segmentation fault while loading Matrix) when it picks up the primary installation's user library. It loads glmGamPoi when that library is hidden with `R_LIBS_USER=/nonexistent`.

The fallback estimator gives different parameters, so this affects every later comparison. See [decision Q1](../docs/open_questions.md).

### 1.1 Reference library

A separate, self-contained R library, used with the primary R 4.5.3. The primary library was not changed (file checksums identical before and after).

| | |
|---|---|
| Location | `~/Library/R/arm64/4.5/sctransform-v2-reference` |
| Use it | `R_LIBS_USER=~/Library/R/arm64/4.5/sctransform-v2-reference Rscript <script>` |
| Contents | 108 packages with versions and commits: [reference_library_packages.csv](r/reference_library_packages.csv) |
| Copied unchanged from the primary R | 97, including Seurat 6.0.1, SeuratObject 5.4.0 and sctransform 0.4.3 |
| Newly installed, macOS arm64 binaries from Bioconductor 3.22 | 11: glmGamPoi 1.22.0 (commit `908cde9`, the one audited), beachmat, assorthead, DelayedMatrixStats, sparseMatrixStats, SingleCellExperiment, HDF5Array, h5mread, rhdf5, rhdf5filters, Rhdf5lib |
| glmGamPoi binary SHA-256 | `dd7b991aa01558881f538eaa17f85efc1602cd0f80aa4b8d67b5d7cbd5cc361a` |

Treat this library as frozen: do not update packages in it. Without `R_LIBS_USER`, R uses the primary library and silently returns to the fallback estimator, so every reference script must check that the recorded method is `glmGamPoi_offset`.

**Smoke test (2026-12-17).** `SCTransform(vst.flavor = "v2")` with defaults ran to completion on the matrix in section 6 and recorded `method = "glmGamPoi_offset"`. This shows that the environment works. Its output was discarded and is not a reference.

## 2. Pinned versions

Source kind: installed package metadata (`DESCRIPTION`) and release tags.

| Package | Version | Origin | Release commit or tag | Licence |
|---|---|---|---|---|
| R | 4.5.3 (2026-03-11), aarch64-apple-darwin20 | CRAN binary | release 4.5.3 | GPL-2 or GPL-3 (`unverified` here) |
| Seurat | 6.0.1 (2026-11-26) | CRAN | `satijalab/seurat` v6.0.1 = `540e547ad81282b12077fd512a31cac8e26d8da9` | MIT |
| SeuratObject | 5.4.0 (2026-04-11) | CRAN | `satijalab/seurat-object` v5.4.0 = `61b2d5c53ce7500c7df033b129f85f95749b8b42` | MIT |
| sctransform | 0.4.3 (2026-01-10) | CRAN | `satijalab/sctransform` v0.4.3 = `49e35b5aeb76a602910207cbfde1561093340be3` | GPL-3 |
| glmGamPoi (secondary R only) | 1.22.0 | Bioconductor 3.22 | Bioconductor commit `908cde9` (2025-10-29) | GPL-3 |

Commits were matched to releases **by tag name**. The CRAN tarballs were not compared byte for byte with the Git tags. The authority is the installed source, checked in section 3.

### Dependencies used on the v2 path

| Package | Primary R | Secondary R |
|---|---|---|
| Matrix | 1.7-6 | 1.7-6 |
| MASS | 7.3-66 | not installed |
| matrixStats | 1.5.0 | 1.5.0 |
| Rcpp / RcppArmadillo | 1.1.2 / 15.8.0-1 | 1.1.2 / 15.6.2-1 |
| RcppEigen / RcppThread | 0.5.0.1-1 / 2.4.0 | not installed |
| future / future.apply / parallelly | 1.83.0 / 1.21.0 / 1.50.0 | not installed |
| BiocGenerics / MatrixGenerics | 0.56.0 / 1.22.0 | same versions |
| S4Arrays / SparseArray / DelayedArray | 1.10.1 / 1.10.10 / 0.36.1 | same versions |
| SummarizedExperiment | 1.40.0 | 1.40.0 |
| DelayedMatrixStats | not installed | 1.32.0 |
| SingleCellExperiment / HDF5Array | not installed | 1.32.0 / 1.38.0 |
| beachmat / assorthead | not installed | 2.26.0 / 1.4.0 |

Random number generator in both: Mersenne-Twister / Inversion / Rejection. BLAS: R's reference BLAS in the primary R, OpenBLAS in the secondary.

## 3. Evidence that the source read is the source installed

The release tarballs were downloaded to a temporary directory outside the repository and were not installed.

| Tarball | SHA-256 |
|---|---|
| `sctransform_0.4.3.tar.gz` | `f07fdf1875eea9b89a2d7bedc4bd542bf7da836b1defc1aaf687018053377a50` |
| `Seurat_6.0.1.tar.gz` | `f6b6d1256310bab2fbaae08284b6dac40caf89d237f7ddce22e99be3ae50d8fd` |
| `SeuratObject_5.4.0.tar.gz` | `11a748f7845115312021ee4e1e4c88f5a37546aa7d066f61652f09d81908f256` |
| `glmGamPoi_1.22.0.tar.gz` | `3fb810f55964e14e11107630e3ed1c79bd5dcd84af8a081f1dcbfa4394f13ac5` |
| `R-4.5.3.tar.gz` | `aa5c1ed4293c7271ac513d654670356ac0e8a6ad5e42be014365d11150b5b8f2` |

Every R function defined in each tarball was parsed and compared with the installed one:

| Package | Identical functions | Notes |
|---|---|---|
| sctransform | 70 of 70 | |
| glmGamPoi | 91 of 91 | |
| Seurat | 782 of 784 | `L2Norm`, `FastSparseRowScale`: defined twice in the source, and the later definition is the one installed |
| SeuratObject | 506 of 507 | `FetchData.DimReduc`: also defined twice |

None of the three exceptions is on the SCTransform path.

**Limit.** Compiled code cannot be compared this way. Statements about C and C++ (Seurat's residual kernels, sctransform's row statistics, glmGamPoi's optimiser, R's `ksmooth` and bandwidth code) come from reading the source of the matching release, not from inspecting the installed binary.

## 4. Citation format in these documents

`package/path:line`, for example `sctransform/R/vst.R:109`, refers to the tarballs above. `R/src/...` refers to the R 4.5.3 tarball. Base R functions written in R (`bw.SJ`, `density.default`, `ksmooth`, `mad`) were read from the installed R and are cited by name.

## 5. Python

**Project environment, created 2026-12-17:** `sctransform-python`, with every package from conda-forge.

| Python | numpy | scipy | pandas | anndata | h5py | pytest | ruff |
|---|---|---|---|---|---|---|---|
| 3.11.18 | 2.4.6 | 1.17.1 | 2.3.3 | 0.12.19 | 3.16.0 | 9.2.0 | 0.17.7 |

`pyproject.toml` is still empty. Environments that existed at the time of the audit:

| Environment | Python | numpy | scipy | pandas | anndata | pytest |
|---|---|---|---|---|---|---|
| Default conda environment | 3.10.20 | 1.26.4 | 1.15.2 | 2.1.4 | no | no |
| Single-cell conda environment | 3.11.18 | 2.4.6 | 1.17.1 | 2.3.3 | 0.12.19 | 9.2.0 |

`ruff`, `mypy` and `hatchling` are in neither. The single-cell environment contains `pysctransform` 0.1.1, a third-party Python implementation. It was **not** used as a source for this audit: the reference is R.

## 6. Data availability

| Item | Status |
|---|---|
| Reference outputs in this repository | `tests/reference/`, two datasets with two runs each, made by [02_export_reference.R](r/02_export_reference.R) |
| Synthetic matrix | `tests/data/synthetic_counts.h5`, made by [01_make_synthetic_counts.R](r/01_make_synthetic_counts.R) |
| Chosen real matrix | `tests/data/filtered_mouse_matrix.h5` (not in Git), described below |
| Raw UMI count matrices on this machine | Available outside the repository: mouse single-nucleus series GEO GSE240803 (six samples) and a 10x Genomics E18 mouse brain matrix. Located, not modified |
| Seurat objects (`.rds`) on this machine | Candidate files exist outside the repository. Not opened, so their class and versions are `unverified` |
| Earlier SCTransform v2 output for 24,029 genes × 6,904 nuclei | Exists outside the repository, made with Seurat 6.0.1 and sctransform 0.4.3. It used the **native fallback**, lacks the full model object, and is not an approved reference |

### Chosen real matrix

| | |
|---|---|
| Dataset | 10x Genomics, "Fresh Embryonic E18 Mouse Brain (5k)", Multiome (RNA + ATAC), Cell Ranger ARC 2.0.0, mm10: [dataset page](https://www.10xgenomics.com/datasets/fresh-embryonic-e-18-mouse-brain-5-k-1-standard-2-0-0) |
| Licence | CC BY 4.0, as given in a web search result for that page. The page itself could not be opened, so confirm it before redistributing |
| File | 89,186,495 bytes, SHA-256 `2f4cde8500dcd4b68a839874dc4410d0c0ee174831f2a03b8b7671c4b79e02b2`; identical to the original 10x filtered matrix already on this machine |
| Content | 204,478 features × 4,878 nuclei: 32,285 **Gene Expression** and 172,193 **Peaks** (ATAC) |
| Use | Gene Expression rows only |
| RNA counts | Integers, no stored zeros, maximum 12,565. UMIs per nucleus: minimum 122, median 7,984.5, maximum 178,912 |
| Genes | 20,208 detected in at least 5 nuclei; 7,625 never detected; 40 repeated symbols, so use Ensembl IDs |
| Limits | One sample, no quality filtering beyond 10x cell calling. It has fewer than 5,000 nuclei, so Seurat's default never samples cells |

## 7. Repository state

As recorded at the start of the audit. Since then, `reference/` has been renamed `r_reference/`, and R results go to `tests/reference/`.


- Branch `main`, one commit (`207c1da`), clean before this milestone.
- `docs/`, `tests/`, `validation/`, `reference/r/` and `src/sctransform/` were empty, and `README.md` and `pyproject.toml` have zero bytes.
- `.gitignore` excludes `CLAUDE.md` and `.claude/`, so a fresh clone does not include the project rules.
- `.gitignore` also matches `*.log`, `*.manifest` and `lib/`. Future reference records must avoid those names.
