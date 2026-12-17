# Parameter mapping: `Seurat::SCTransform()` to `sctransform::vst()`

What each argument does, at which level it acts, and the value actually used in a default v2 call. Versions and the citation format are in the [environment manifest](../r_reference/environment_manifest.md).

**How to read the "Status" column**

- **Inherited:** Seurat does not touch it, so the `vst()` default applies. The user can still pass it through `...`.
- **Overridden:** Seurat or the v2 flavour replaces the `vst()` default.
- **Calculated:** depends on the data.
- **Seurat only / vst only:** exists at one level.

*n* is the number of cells in the matrix being modelled.

## 1. Pairs that are easy to confuse

| Seurat | `vst()` | Relationship |
|---|---|---|
| `ncells` | `n_cells` | Same role. Seurat always passes `n_cells = min(ncells, n)`, so the v2 default of 2,000 never applies through Seurat. Passing `n_cells` to Seurat through `...` has no effect: it is overwritten (confirmed by running it) |
| `variable.features.n` | `n_genes` | **Unrelated.** The first is how many genes to select at the end (3,000). The second is how many genes are used to estimate parameters (2,000) |
| `clip.range` | `res_clip_range` | Two different clips. `res_clip_range` (±√n) affects gene ranking; `clip.range` (±√(n/30)) affects the stored residuals |
| `vars.to.regress` | `latent_var_nonreg` | Two different models. The first is linear regression on residuals; the second adds covariates to the count model |
| `do.correct.umi` | `return_corrected_umi` | Seurat sets the second from the first, then turns it off on the default path and computes the counts itself |
| `return.only.var.genes` | none | Limits `scale.data` only. All modelled genes keep parameters and counts |
| `variable.features.rv.th` | none | Used **only** when `variable.features.n = NULL` |
| `do.center`, `do.scale` | none | Applied after the second clip |

## 2. Arguments of `Seurat::SCTransform()`

Defaults from `SCTransform.Seurat` (`Seurat/R/preprocessing.R:6376`) and `SCTransform.default` (`Seurat/R/preprocessing.R:5786`).

| Argument | Default | Value used in a default call | Status | Effect |
|---|---|---|---|---|
| `assay` | `"RNA"` | `"RNA"` | Seurat only | Source assay. "SCT" is replaced by "RNA" with a warning |
| `new.assay.name` | `"SCT"` | `"SCT"` | Seurat only | Name of the result, which becomes the default assay |
| `reference.SCT.model` | `NULL` | `NULL` | Seurat only | Use an existing model. Turns off count correction and own-mean centring |
| `do.correct.umi` | `TRUE` | `TRUE` | Seurat only | Store corrected counts. If FALSE, raw counts for **all** input genes are stored |
| `ncells` | 5000 | min(5000, *n*) | Calculated | Cells used for estimation |
| `residual.features` | `NULL` | `NULL` | Seurat only | Compute residuals only for these genes. Turns off count correction |
| `variable.features.n` | 3000 | min(3000, genes modelled) | Seurat only | Number of variable genes |
| `variable.features.rv.th` | 1.3 | not used | Seurat only | Residual-variance threshold, if `variable.features.n = NULL` |
| `vars.to.regress` | `NULL` | `NULL` | Seurat only | Linear regression on clipped, centred residuals |
| `do.scale` | `FALSE` | `FALSE` | Seurat only | Scale residuals to unit variance |
| `do.center` | `TRUE` | `TRUE` | Seurat only | Subtract each gene's mean residual |
| `clip.range` | ±√(*n*/30) | ±√(*n*/30) | Calculated | Second clip. With several layers, *n* is the total over layers |
| `vst.flavor` | `"v2"` | `"v2"` | Passed on | Model flavour. `"v1"` is passed as `NULL` |
| `conserve.memory` | `FALSE` | `FALSE` | Seurat only | Alternative code path. **Changes corrected counts** and forces `return.only.var.genes = TRUE` |
| `return.only.var.genes` | `TRUE` | `TRUE` | Seurat only | Rows of `scale.data` |
| `seed.use` | 1448145 | 1448145 | Seurat only | Seed set before sampling. `NULL` leaves the current state |
| `verbose` | `TRUE` | `TRUE` | Passed on | `vst()` receives `verbosity` 1 or 0 |
| `...` | | | Passed on | Extra `vst()` arguments |

`defer.residual.matrix` exists only in `SCTransform.default` and is internal to the v5 method.

## 3. Arguments of `sctransform::vst()`

Defaults from the signature (`sctransform/R/vst.R:109`). "Direct v2" means `vst(umi, vst.flavor = "v2")`.

| Argument | `vst()` default | Direct v2 | Through Seurat v2 | Status through Seurat |
|---|---|---|---|---|
| `umi` | required | input | sparse counts of one layer | Overridden |
| `cell_attr` | `NULL` | `NULL` | full object metadata | Overridden |
| `latent_var` | `"log_umi"` | `"log_umi"` | `"log_umi"` | Inherited |
| `batch_var` | `NULL` | `NULL` | `NULL` | Inherited |
| `latent_var_nonreg` | `NULL` | `NULL` | `NULL` | Inherited |
| `n_genes` | 2000 | 2000 | 2000 | Inherited |
| `n_cells` | `NULL` | 2000 | min(5000, *n*) | Calculated |
| `method` | `"poisson"` | `"glmGamPoi_offset"`, or `"nb_offset"` without glmGamPoi | same as direct | Overridden by v2, **always** |
| `do_regularize` | `TRUE` | `TRUE` | `TRUE` | Inherited |
| `theta_regularization` | `"od_factor"` | `"od_factor"` | `"od_factor"` | Inherited |
| `res_clip_range` | ±√*n* | ±√*n* | ±√*n* | Calculated |
| `bin_size` | 500 | 500 | 500 | Inherited |
| `min_cells` | 5 | 5 | 5 | Inherited |
| `residual_type` | `"pearson"` | `"pearson"` | `"none"` in the call; stored as `"pearson"` | Overridden |
| `return_cell_attr` | `FALSE` | `FALSE` | `TRUE` | Overridden |
| `return_gene_attr` | `TRUE` | `TRUE` | `TRUE` | Overridden, same value |
| `return_corrected_umi` | `FALSE` | `FALSE` | `FALSE` in the call; Seurat computes them | Overridden |
| `min_variance` | `-Inf` | `"umi_median"` | `"umi_median"`, then stored as a number on the default path | Overridden by v2 |
| `bw_adjust` | 3 | 3 | 3 | Inherited |
| `gmean_eps` | 1 | 1 | 1 | Inherited |
| `theta_estimation_fun` | `"theta.ml"` | not used | not used | Inherited |
| `theta_given` | `NULL` | not used | not used | Inherited |
| `exclude_poisson` | `FALSE` | `TRUE` | `TRUE` | Overridden by v2, **always** |
| `use_geometric_mean` | `TRUE` | `TRUE` | `TRUE` | Inherited |
| `use_geometric_mean_offset` | `FALSE` | `FALSE` | `FALSE` | Inherited |
| `fix_intercept`, `fix_slope` | `FALSE` | `FALSE` | `FALSE` | Inherited. The v2 slope is fixed inside the estimator, not through `fix_slope` |
| `scale_factor` | `NA` | `NA` | not used by the default path to set depth | Inherited; see section 5 |
| `vst.flavor` | `NULL` | `"v2"` | `"v2"` | Overridden |
| `verbosity` | 2 | 2 | 1 or 0 | Overridden |

Seurat ignores user values for `cell_attr`, `verbosity`, `return_cell_attr`, `return_gene_attr` and `return_corrected_umi`, with a warning.

## 4. What the main parameters do

| Parameter | Scientific effect | Source |
|---|---|---|
| `vst.flavor` | v2 fixes the slope, excludes Poisson genes from smoothing and sets a variance floor | `sctransform/R/vst.R:140` |
| `n_cells` / `ncells` | More cells give steadier estimates at higher cost. The mean and variance used for screening always use all cells | `sctransform/R/vst.R:218`, `Seurat/R/preprocessing.R:5879` |
| `n_genes` | Number of points behind the smoothed curves | `sctransform/R/vst.R:266` |
| `method` | Estimator. v2 **replaces any user value**, so it cannot be chosen while `vst.flavor = "v2"` | `sctransform/R/vst.R:140` |
| `exclude_poisson` | Genes without evidence of overdispersion get θ = ∞ and an analytic intercept | `sctransform/R/vst.R:734` |
| `min_variance` | Floor on the variance; limits residuals of very low-count genes | `sctransform/R/vst.R:353`, `Seurat/R/preprocessing.R:5986` |
| `theta_regularization` | Scale on which dispersion is smoothed | `sctransform/R/vst.R:804` |
| `res_clip_range` | Limits the pull of extreme cells on gene ranking | `Seurat/R/preprocessing.R:6007` |
| `clip.range` | Limits extreme values passed to PCA | `Seurat/R/preprocessing.R:6060` |
| `residual_type` | `"deviance"` switches Seurat off its default path and stops count correction | `Seurat/R/preprocessing.R:5882` |
| `bin_size` | Looks technical, but **slightly changes intercepts** with glmGamPoi | `sctransform/R/vst.R:467` |

## 5. Points to note for the port

1. `n_cells` differs between a direct call (2,000) and the wrapper (up to 5,000). A comparison must fix it explicitly.
2. `method` depends on installed packages, and a missing glmGamPoi produces a message, not an error. Every reference output must record the method used.
3. On the default path, `min_variance` is stored as a number in the Seurat model, with the original setting in `min_variance_original`. With `conserve.memory` or `residual.features` it stays `"umi_median"` and `min_variance_original` is absent (confirmed by running both).
4. `scale_factor` passed to Seurat is recorded in the model as `median_umi` (`Seurat/R/objects.R:3002`), but the default path still corrects counts to the median depth (`Seurat/R/preprocessing.R:6017`). On synthetic data, passing `scale_factor = 10000` left the counts unchanged and stored `median_umi = 10000`, so the model then misreports the depth used.
