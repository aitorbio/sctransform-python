# Guide to the R scripts

These scripts run the original R SCTransform v2 and save its results, so that the Python port can be compared with them. This guide explains every part without assuming that you know R well.

| Script | What it does | Run it |
|---|---|---|
| [session_info.R](session_info.R) | Prints the R and package versions. Changes nothing | Any time |
| [01_make_synthetic_counts.R](01_make_synthetic_counts.R) | Invents a small count matrix for fast tests | Once |
| [02_export_reference.R](02_export_reference.R) | Runs SCTransform and saves every step | Once per dataset |

Run them from the repository root, always with the reference library:

```bash
export R_LIBS_USER=~/Library/R/arm64/4.5/sctransform-v2-reference
Rscript r_reference/r/01_make_synthetic_counts.R
Rscript r_reference/r/02_export_reference.R synthetic
Rscript r_reference/r/02_export_reference.R e18_mouse_brain
```

`export` sets the library for the current terminal window. Scripts 01 and 02 stop instead of overwriting an existing result. To repeat one, first delete what it made.

| Folder | Content |
|---|---|
| `r_reference/` | **How** the results were made: these scripts and the R versions |
| `tests/data/` | **Input** matrices. The mouse matrix is too large for Git |
| `tests/reference/` | **Expected results** from R, used by the Python tests |

## 1. The idea of SCTransform in five sentences

A cell sequenced more deeply shows more UMIs for every gene, even if its biology is the same. SCTransform predicts how many UMIs each gene *should* have in each cell, given only that cell's depth. The difference between the observed and expected count, divided by the expected spread, is the **Pearson residual**. A residual near 0 means "as expected from depth"; a large one means that the cell expresses more of the gene than depth explains. Genes whose residuals vary most are the **highly variable genes**.

The expected spread of a gene depends on a number called **θ (theta)**: variance = mean + mean²/θ. A small θ means a noisy gene. θ = infinity means no extra noise, which is called a Poisson gene.

## 2. R syntax you will see

| R | Meaning | Python equivalent |
|---|---|---|
| `x <- 5` | Assign a value | `x = 5` |
| `c(1, 2, 3)` | A vector of values | `[1, 2, 3]` |
| `1:100` | Whole numbers 1 to 100, **both included** | `range(1, 101)` |
| `list(a = 1, b = 2)` | Named collection | `{"a": 1, "b": 2}` |
| `x$a`, `x[["a"]]` | Take the item called `a` | `x["a"]` |
| `x@a` | Take a part ("slot") of a complex object | `x.a` |
| `m[rows, columns]` | Part of a table; an empty place means "all" | `m[rows, :]` |
| `package::f()` | Function `f` from that package | `package.f()` |
| `package:::f()` | Same, for a function the package keeps internal | `package._f()` |
| `a & b`, <code>a &#124; b</code>, `!a` | and, or, not, for each element | `a & b`, <code>a &#124; b</code>, `~a` |
| `NA` | Missing value | `nan` |
| `function(x) { ... }` | Define a function; the last line is its result | `def f(x): ...` |
| `lapply(items, f)` | Apply `f` to each item and collect the results | `[f(x) for x in items]` |
| `match(a, b)` | Position of each `a` inside `b`, or `NA` | |

R counts positions from **1**; Python counts from **0**.

## 3. Script 01: the synthetic matrix

| Step | What happens | Why |
|---|---|---|
| `set.seed()` | Fixes the random numbers | Everyone gets the same matrix |
| 1. Depth | Each cell gets a random depth | Depth is what SCTransform must correct |
| 2. Expression | Each gene gets an average, from very rare to abundant | Tests the whole range |
| 3. Groups | 100 genes with no noise beyond depth (only some end up flagged as Poisson), 30 marker genes, 10 silent genes, 560 ordinary genes | Each one exercises a different rule |
| 4. Expected counts | gene average × cell depth | This is the model SCTransform assumes |
| 5. Draw | Random counts around the expected value | Imitates real UMI counts |
| 6. Save | Same layout as a 10x `.h5` file | One reading function serves both datasets |

**Sparse matrix.** Most counts in single-cell data are zero. A sparse matrix stores only the others, in three vectors: `data` (the counts), `indices` (which gene each count belongs to) and `indptr` (where each cell starts).

## 4. Script 02: the reference results

### Part A. Settings

Two kinds of settings are at the top:

- **`run_settings`** can be changed: these values are passed to SCTransform.
- **`block_size`** and **`min_cells`** only *describe* what SCTransform does by default (blocks of 500 genes; genes detected in at least 5 cells). The script uses them to check the results. Changing them here does not change SCTransform, so a check fails.

Each dataset has two runs:

| Run | Purpose |
|---|---|
| `default` | SCTransform exactly as most people use it |
| `sampled` | Smaller limits, so that the random choice of cells really happens. The E18 matrix has 4,878 nuclei, below the default limit of 5,000, so the default run uses all of them |

### Part B. Helper functions

- `check()` stops the script if something we rely on is false. Otherwise it prints `ok`.
- `read_counts()` reads a 10x file and keeps the genes, leaving out the ATAC peaks.
- `write_table()` saves numbers with 17 digits, which is what a computer needs to recover exactly the same number.
- `write_matrices()` saves the two large results.

### Part C. One run, step by step

**C1. Run SCTransform as a user would.** This produces the official results. The check confirms that glmGamPoi was used and not the fallback method.

**C2. Run the inner function `vst()`.** `SCTransform()` belongs to Seurat. It calls `vst()` from the sctransform package to fit the model, then throws part of the information away. We call `vst()` ourselves with the same seed to keep it, and check that both give identical parameters.

**C3. Statistics per gene.** Mean, variance and geometric mean. The geometric mean is the average taken on a log scale, which a few very large counts affect less. A gene is Poisson if its variance is not larger than its mean, or if its mean is below 0.001.

**C4. Repeat the random choice.** Fitting every gene would be slow, so SCTransform fits up to 2,000. Most genes have low expression, so a plain random choice would pick few abundant ones. `density()` measures how crowded each expression level is, and the weight is 1 divided by that, so genes at sparse levels are chosen more often. We repeat the draw and check that the same cells and genes come out. If there is room for all of them, nothing is drawn.

**C5. Repeat the glmGamPoi fit.** For each chosen gene, glmGamPoi estimates:

- the **intercept**: how abundant the gene is, once depth is taken into account;
- the **overdispersion**: the extra noise, equal to 1/θ;
- the **dispersion trend**: the typical overdispersion of genes with similar expression.

glmGamPoi works in rounds: a rough dispersion, a first intercept, a better dispersion, the trend, and a final intercept. sctransform keeps only part of this, so we repeat the call, redo the first rounds, and check that both match. If Python differs one day, these values show in which round the difference begins. Genes go in blocks of 500 because the trend, and through it the intercept, depends on which genes are fitted together.

This step also records a bug in sctransform. θ should become infinite when the glmGamPoi estimate is more than 1,000 times larger than a rough estimate, but the code skips the gene when exactly one gene meets the rule. We **record it and change nothing**, because the reference is what R really does.

**C6. Values used for smoothing.** Estimates for single genes are noisy. SCTransform draws a smooth curve of θ and of the intercept against expression, and gives each gene the value on the curve. Poisson genes are the exception: they get θ = infinity and an intercept calculated directly from their mean. The **bandwidth** says how wide a neighbourhood is averaged. Outliers are left out of the curve. The **minimum variance** stops rare genes from getting enormous residuals.

**C7. Collect** the results in tables, and check that nothing is missing.

**C8. Save.**

### Part D. Run it

Checks the package versions, reads the matrix, performs the two runs, and records how the files were made: settings (`runs.csv`), file fingerprints (`checksums.csv`) and R versions (`session_info.txt`).

## 5. The result files

In `tests/reference/<dataset>/<run>/`:

**`genes.csv.gz`**, one row per modelled gene

| Column | Meaning |
|---|---|
| `gene`, `symbol` | Identifier (Ensembl for E18) and common name |
| `mean`, `variance`, `log10_gmean` | Statistics of the raw counts |
| `is_poisson` | No extra noise detected |
| `theta`, `intercept` | **Final** parameters: from the curve, or calculated directly for Poisson genes |
| `residual_mean`, `residual_variance` | Of the residuals, limited to ±√(number of cells) |
| `variable_rank` | 1 = most variable; `NA` = not selected |

**`cells.csv.gz`**, one row per cell: total UMIs (`umi`), their log10, and `step1_order`, the position among the cells used for estimation (`NA` = not used).

**`step1_genes.csv.gz`**, one row per gene used for estimation, in the order used

| Column | Meaning |
|---|---|
| `block` | Which group of 500 it was fitted with |
| `start_dispersion`, `first_intercept` | glmGamPoi's first two rounds |
| `theta_raw`, `dispersion_trend`, `intercept` | glmGamPoi's final estimates |
| `optimiser_message` | How the search for θ ended, for example `relative convergence (4)` |
| `theta` | After the 1,000-times rule |
| `missed_by_rule` | The rule should have applied but the bug skipped it |
| `is_outlier`, `is_smoothed` | Left out of, or used for, the curve |

**`eligible_genes.csv.gz`**: genes that could be chosen, and their `sampling_weight`. The weights matter only when there are more eligible genes than `n_genes`.

**`single_values.csv.gz`**: the two bandwidths, two depths, the minimum variance and the two limits for residuals.

**`matrices.h5`**: `corrected_counts` (all modelled genes, sparse) and `scale_data` (residuals of the variable genes, limited to ±√(cells/30), then centred, so a few values pass the limit slightly). For E18 this file is about 123 MB per run and stays on your computer only.

## 6. Three traps when reading from Python

1. **Use `float_precision="round_trip"`.** Without it, pandas may change the last digits:
   ```python
   pd.read_csv("genes.csv.gz", float_precision="round_trip")
   ```
2. **`scale_data` appears transposed.** R stores tables by column and Python by row, so in Python the shape is cells × genes. The sparse `corrected_counts` is genes × cells:
   ```python
   c = file["corrected_counts"]
   scipy.sparse.csc_matrix((c["data"][:], c["indices"][:], c["indptr"][:]), shape=c["shape"][:])
   ```

3. **Names come back as bytes.** `h5py` returns `b'gene101'`; use `.asstr()[:]` to get normal text.

## 7. What these files do not show

They record what R computes, on this computer, for one synthetic matrix and one mouse brain sample. They are not biological findings and do not show that any Python code is correct.

Some situations never occur in them and need separate small tests: genes with a mean below 0.001, and genes more abundant than every gene used for the curve. For nearly Poisson genes `theta_raw` is also numerically unstable: it can change a lot with tiny rounding differences, so compare those genes by likelihood, not by value.
