# Implementation map: SCTransform v2 in R

Which function does what, in execution order, from `Seurat::SCTransform()` down to compiled code. The formulas are in [methodology.md](methodology.md), the arguments in [parameter_mapping.md](parameter_mapping.md), and the outputs in [output_contract.md](output_contract.md).

**Reference:** Seurat 6.0.1, SeuratObject 5.4.0, sctransform 0.4.3, glmGamPoi 1.22.0, R 4.5.3. Provenance and the `package/path:line` citation format are in the [environment manifest](../r_reference/environment_manifest.md).

**Evidence labels.** Statements are read from source unless marked *(probe)*, which means the behaviour was also seen by running R on a synthetic matrix (1,200 genes × 800 cells, seed 42, with the native fallback estimator). Probes show behaviour; they are not validation results.

## 1. Who is responsible for what

| Responsibility | Seurat wrapper | `sctransform::vst()` |
|---|---|---|
| Choose the assay and counts layers | yes | |
| Set the random seed | yes | |
| Cap the cells used for estimation | passes `n_cells = min(ncells, cells)` | samples them |
| Cell depth (`log_umi`) | passes the object metadata | computes it when absent |
| Filter genes | | yes, at least 5 cells |
| Select genes for estimation | | yes |
| Estimate and regularise parameters | | yes |
| Residuals, residual variance, corrected counts | **yes on the default path** (own C++ code) | yes when called directly |
| First clip (±√n) | applied in Seurat's C++ code | yes when called directly |
| Second clip (±√(n/30)) and centring | yes | |
| Select variable features | yes | |
| Regress out covariates (`vars.to.regress`) | yes, linear model on residuals | different feature: `latent_var_nonreg` |
| Build the assay, log-normalise, store the model | yes | |

**Version warning.** Seurat's changelog (`Seurat/NEWS.md`) dates the threaded C++ residual code and the deferred residual calculation to 5.6.0 (2026-10-03). Earlier Seurat versions took residuals and corrected counts from sctransform. On synthetic data both routes agreed to about 4e-14 in residual variance and exactly in corrected counts *(probe)*.

## 2. Call graph for the default call

`SCTransform(object)` on a v5 object with one counts layer:

```text
SCTransform.Seurat                         Seurat/R/preprocessing.R:6376
└─ SCTransform.StdAssay                    Seurat/R/preprocessing5.R:1194
   ├─ for each counts layer:
   │  SCTransform.default                  Seurat/R/preprocessing.R:5786
   │  ├─ vst(residual_type = "none")       sctransform/R/vst.R:109
   │  │  ├─ make_cell_attr                 sctransform/R/utils.R:3
   │  │  ├─ row_gmean, row_var             sctransform/R/utils.R:73, :94
   │  │  ├─ get_model_pars                 sctransform/R/vst.R:467
   │  │  │  └─ fit_glmGamPoi_offset        sctransform/R/fit.R:108
   │  │  │     └─ glm_gp                   glmGamPoi/R/glm_gp.R:218
   │  │  │     (or fit_nb_offset           sctransform/R/fit.R:179 → MASS::glm.nb)
   │  │  └─ reg_model_pars                 sctransform/R/vst.R:710
   │  │     └─ is_outlier, bw.SJ, ksmooth
   │  ├─ SCTResidualStatsAndCorrected      Seurat/src/sctransform.cpp:128
   │  └─ rank genes by residual variance
   ├─ CreateAssayObject; data = log1p(counts)
   ├─ PrepVSTResults                       Seurat/R/objects.R:3002
   ├─ FetchResiduals.SCTAssay              Seurat/R/preprocessing5.R:1569
   │  └─ FetchResidualSCTModel             Seurat/R/preprocessing5.R:1711
   │     └─ SCTPearsonResidualMatrix       Seurat/src/sctransform.cpp:381
   └─ VariableFeatures.SCTAssay            Seurat/R/objects.R:2099
```

## 3. Seurat layer

### 3.1 Entry point: `SCTransform.Seurat`

`Seurat/R/preprocessing.R:6376`

1. Sets the seed (default 1448145).
2. Extracts the `vars.to.regress` columns found in the metadata.
3. Uses assay "RNA". If asked for "SCT", it warns and uses "RNA".
4. Passes the **whole metadata table** down as `cell.attr`. This matters: `vst()` uses a metadata column named `log_umi`, if there is one, instead of computing depth from the counts *(probe)*.
5. Calls the method for the assay class.
6. Records the source assay, stores the result as a new assay ("SCT"), makes it the default assay and logs the command.

### 3.2 Assay methods

| Method | Input class | Location |
|---|---|---|
| `SCTransform.StdAssay` | v5 assay, one or more layers | `Seurat/R/preprocessing5.R:1194` |
| `SCTransform.Assay` | v3 assay | `Seurat/R/preprocessing.R:6277` |
| `SCTransform.IterableMatrix` | on-disk BPCells matrix | `Seurat/R/preprocessing5.R:1097` |

The v3 and v5 methods gave the same counts and variable features, and residuals within 2e-14 *(probe)*.

With several layers (for example after `split()`), the v5 method:

- fits one model per layer;
- keeps in `scale.data` the features selected in any layer that are also present in all layers (`Seurat/R/preprocessing5.R:1333`);
- picks consensus variable features (`Seurat/R/objects.R:2099`). With a fixed number, how many layers selected a gene decides whether it makes the cut; genes clearly above the cut are then ordered by median rank alone, followed by those tied at the cut. With `variable.features.n = NULL`, all selected genes are ordered by number of layers, then median rank.

### 3.3 Core: `SCTransform.default`

`Seurat/R/preprocessing.R:5786`

It converts the input to a sparse matrix, sets the `vst()` arguments, and takes one of four branches (`:5889`–`:5895`), in this order of priority:

| Branch | Trigger | Residuals from | Corrected counts from |
|---|---|---|---|
| `reference.model` | `reference.SCT.model` given | Seurat C++, centred by the reference means | none; raw counts kept |
| `residual.features` | `residual.features` given | `sctransform::get_residuals` | none; raw counts kept |
| `conserve.memory` | `conserve.memory = TRUE` | `sctransform::get_residuals` | `sctransform::correct_counts` |
| `default` | otherwise | Seurat C++ | Seurat C++ |

The default branch uses the C++ code only when residuals are Pearson, none of `batch_var`, `latent_var` and `latent_var_nonreg` is given, and `min_variance` is not `model_mean` or `model_median` (`:5882`). Otherwise it uses the residuals and corrected counts returned by `vst()`.

The `reference.model` branch clips in a different order: residuals at ±√n, minus the reference means, then clipped to the range stored in the reference (`:6126`, `:6203`).

Steps in the default branch:

1. Call `vst()` with `residual_type = "none"`: parameters only (`:5903`).
2. Keep the genes that were modelled.
3. Resolve the variance floor to a number and store it in the model (`:5986`, `:5998`).
4. Compute each gene's residual mean and variance, clipped at ±√n, plus corrected counts (`:6007`).
5. Rank genes by residual variance (`:6030`).
6. Compute the residual matrix for the selected genes, clipped at ±√(n/30) and centred (`:6060`). On v5 assays this is deferred until the layers are merged, provided `vars.to.regress`, `do.scale` and `reference.SCT.model` are unset and centring is on (`Seurat/R/preprocessing5.R:1241`).
7. If `vars.to.regress` or `do.scale` is set, pass the **already clipped and centred** residuals through `ScaleData` (`:6227`).

### 3.4 Assay construction and storage

| Step | Function | Location |
|---|---|---|
| Counts into a v3-style assay | `CreateAssayObject` | `SeuratObject/R/assay.R:101` |
| Log-normalised values: `log1p(counts)` | `SCTransform.StdAssay` | `Seurat/R/preprocessing5.R:1380` |
| Model tables for genes and cells | `PrepVSTResults` | `Seurat/R/objects.R:3002` |
| Class with the models attached | `SCTModel`, `SCTAssay` | `Seurat/R/objects.R:203`, `:236` |
| v3 path: move `vst` output out of `misc` | `setAs("Assay", "SCTAssay")` | `Seurat/R/objects.R:2714` |

## 4. `sctransform::vst()`

`sctransform/R/vst.R:109`

| # | Operation | Location | Data used |
|---|---|---|---|
| 1 | Apply the v2 overrides | `:140`–`:158` | |
| 2 | Cell attributes: total UMIs and log10 total | `:192` | all genes, all cells |
| 3 | Keep genes with a count ≥ 0.01 in ≥ `min_cells` cells | `:200`–`:202` | all cells |
| 4 | log10 geometric mean per gene | `:204` | all cells |
| 5 | Sample `n_cells` cells, only if there are more | `:218` | |
| 6 | Keep genes detected in ≥ `min_cells` **sampled** cells | `:225` | sampled cells |
| 7 | Drop genes with variance ≤ mean | `:245` | **all** cells |
| 8 | Sample `n_genes` genes, favouring sparse regions of expression | `:264`–`:266` | |
| 9 | Estimate parameters per gene | `:289` | sampled genes and cells |
| 10 | Raise any dispersion parameter θ below 1e-7 to 1e-7 | `:295` | |
| 11 | Regularise and predict for every gene | `:307` | |
| 12 | Residuals, unless `residual_type = "none"` | `:351`–`:390` | all genes, all cells |
| 13 | Corrected counts, if requested | `:428` | unclipped residuals |
| 14 | Clip residuals | `:434` | |
| 15 | Gene attributes | `:445` | |

Corrected counts are computed **before** clipping, so clipping never affects them.

### 4.1 `get_model_pars`: per-gene estimation

`sctransform/R/vst.R:467`

Genes are processed in blocks of `bin_size` (500), split further when several `future` workers are active (`:578`–`:580`). Each block goes to one estimator call. Afterwards, θ is set to infinity when the moment estimate is under one thousandth of the fitted one (`:657`–`:663`).

### 4.2 `reg_model_pars`: regularisation

`sctransform/R/vst.R:710`

1. Mark Poisson genes: variance ≤ mean, or mean < 0.001 (`:734`–`:738`).
2. Compute their analytic intercepts (`:768`).
3. Transform θ to the overdispersion factor (`:804`).
4. Flag outliers, and genes with infinite θ (`:815`, `:820`).
5. Remove outliers and Poisson genes.
6. Choose the bandwidth, three times `bw.SJ` (`:845`).
7. Clamp every gene's mean to the fitted range (`:848`).
8. Smooth dispersion and intercept with `ksmooth` (`:857`, `:863`).
9. Convert back to θ (`:912`).
10. Overwrite Poisson genes with their analytic values.

## 5. Estimator internals: glmGamPoi 1.22.0

| Step | Function | Location |
|---|---|---|
| Entry point | `glm_gp` | `glmGamPoi/R/glm_gp.R:218` |
| Sequence of steps | `glm_gp_impl` | `glmGamPoi/R/glm_gp_impl.R:22` |
| Starting dispersion by moments | `estimate_dispersions_by_moment` | `glmGamPoi/R/overdispersion.R:273` |
| Starting intercept | `estimate_betas_roughly_group_wise` | `glmGamPoi/R/estimate_betas.R:168` |
| Intercept by Newton-Raphson | `fitBeta_one_group` | `glmGamPoi/src/beta_estimation.cpp:335` |
| Dispersion by maximum likelihood | `conventional_overdispersion_mle` | `glmGamPoi/R/overdispersion.R:172` |
| Likelihood and derivatives | C++ functions | `glmGamPoi/src/overdispersion.cpp:70`, `:112`, `:203` |
| Dispersion trend across genes | `loc_median_fit` | `glmGamPoi/R/loc_median_fit.R:37` |
| Intercept again, using the trend | `estimate_betas_group_wise` | `glmGamPoi/R/estimate_betas.R:185` |

## 6. Conventions a port must respect

| Topic | Reference behaviour |
|---|---|
| Orientation | Genes in rows, cells in columns. AnnData uses the transpose |
| Types | Sparse column-compressed counts (`dgCMatrix`); dense residuals |
| Names | Gene and cell names are required. SeuratObject replaces `_` and `\|` in feature names with `-` |
| Gene order | Input order is kept for counts. `scale.data` rows follow the **count-matrix order**, not the variable-feature ranking *(probe)* |
| Ties in ranking | Keep their original order *(probe)* |
| Randomness | Two draws, cells then genes, after the seed is set. Skipped when there are too few cells or genes to need sampling |
| Threads | The C++ code is parallel but defaults to one thread (`Seurat/R/zzz.R:63`) |

## 7. Where documentation and code disagree

The code is the reference in every case.

| Documentation says | Code does |
|---|---|
| Seurat help: v2 uses `n_cells = 2000` | The wrapper always passes `min(ncells, cells)`, 5,000 by default, so the 2,000 default applies only when calling `vst()` directly |
| Seurat help: `misc` keeps `vst` output | `misc` is empty; the information is in `SCTModel.list` *(probe)* |
| Seurat help: `residual.features` become the variable features | True, but v5 assays re-rank them by variance while v3 assays keep the requested order *(probe)* |
| Seurat changelog 5.0.0: `FetchResiduals` calls `sctransform::get_residuals` | The default path uses Seurat's own C++ code |
| `vst` help: `do_regularize` defaults to FALSE | Defaults to TRUE |
| sctransform changelog 0.4.1: v2 messages need `verbosity > 1` | They appear with `verbosity > 0` |
| Paper (2022): corrected counts are rounded **down** | Rounded to the **nearest** integer, halves to even |
| Paper (2022): genes with mean < 0.001 are removed before regularisation | Done, but after per-gene estimation, so such genes can still be sampled |

## 8. Defects in the reference

### 8.1 A single flagged gene is missed

**What should happen.** θ measures how noisy a gene is: the larger, the less noisy. After glmGamPoi estimates θ, sctransform compares it with a rough estimate, mean² / (variance − mean). If glmGamPoi's value is more than 1,000 times larger, the gene shows practically no extra noise, so θ should be set to infinity. Genes with infinite θ are then left out of the smooth curve that gives every gene its final parameters.

**What goes wrong.** The genes are found with this line (`sctransform/R/vst.R:663`):

```r
diff_theta_index <- rownames(model_pars[model_pars[genes_step1, "diff_theta"] < 1e-3, ])
model_pars[diff_theta_index, 1] <- Inf
```

When R takes **one** row from a table, it turns the result into a plain list of numbers and drops the row name. `rownames()` then returns nothing, and the second line changes nothing, without any error:

| Genes that meet the rule | What the code does |
|---|---|
| 0 | Nothing, correctly |
| **1** | **Nothing, wrongly: θ stays finite** |
| 2 or more | Sets them all to infinity, correctly |

**The solution** is to tell R to keep the table as a table:

```r
diff_theta_index <- rownames(model_pars[model_pars[genes_step1, "diff_theta"] < 1e-3, , drop = FALSE])
```

**Effect on the E18 mouse data, default run.** One gene meets the rule: Zfp931 (ENSMUSG00000078861), with θ = 111,043. It stays in the smooth curve as a point with "no noise", which pulls the curve slightly for genes of similar expression. Compared with a run where the line above was corrected in memory:

| Result | With the bug, compared with the corrected run |
|---|---|
| θ of Zfp931, after smoothing | 0.1636 instead of 0.1627 |
| Final θ, 17,794 genes with finite θ | 3,477 genes change by more than 0.1%, none by more than 0.5%. Those 3,477 have geometric means of 0.015 to 0.064 |
| Final intercept | changes by at most 0.0014 |
| Corrected counts | 551 of 14,814,107 non-zero values change, each by 1, in 421 genes |
| Variable genes | same 3,000; 1,574 change position, by at most 14 places; the first 173 are unchanged |
| `scale.data` | changes by at most 0.033 |

This was measured on one dataset. How often exactly one gene meets the rule in other datasets is unknown. The other three reference runs had 24, 27 and 118 such genes, so the bug did not act there.

**In the Python port** the bug is reproduced on purpose, in one marked place, so that results can match the reference ([Q8](open_questions.md#q8-single-gene-defect)). It belongs to step 8 of the [roadmap](porting_roadmap.md) and is not written yet.

The same pattern occurs in `reg_model_pars`, but there the result is used only in a message.

## 9. Not covered

- `SCTransform.IterableMatrix` was located, not traced in detail.
- Downstream functions (`PrepSCTFindMarkers`, integration, reference mapping) are outside this milestone.
- `batch_var`, `latent_var_nonreg` and custom `latent_var` were read only far enough to see when they switch off the default path.
- SCTransform v1 is out of scope.
