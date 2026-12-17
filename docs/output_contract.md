# Output contract: SCTransform v2

What the two R levels return, with names, shapes and the conditions under which each item exists. This is the target for workflow equivalence. Versions and the citation format are in the [environment manifest](../r_reference/environment_manifest.md).

*G* = input genes, *G′* = modelled genes (detected in at least 5 cells), *C* = cells, *V* = variable genes. Matrices have genes in rows. *(probe)* marks behaviour also seen by running R on synthetic data.

## 1. `sctransform::vst()`

A named list (`sctransform/R/vst.R:409`).

| Element | Shape and type | Content | Present |
|---|---|---|---|
| `y` | *G′* × *C*, dense | Residuals, clipped to `res_clip_range`, **not centred** | Always; 0 × 0 if `residual_type = "none"` |
| `model_str` | string | `"y ~ log_umi"` | Always. The string is the same in v1, so it does not show that the slope was fixed |
| `model_pars` | step-1 genes × 3 | Estimates before smoothing: `theta`, `(Intercept)`, `log_umi` | Always |
| `model_pars_outliers` | logical, one per step-1 gene | Genes left out of smoothing, including θ = ∞ | Always |
| `model_pars_fit` | *G′* × 3 | Final parameters | Always |
| `model_str_nonreg`, `model_pars_nonreg` | string, matrix | Covariate model | Empty unless `latent_var_nonreg` is set |
| `arguments` | list | Values used, after v2 overrides. `set_min_var` holds the numeric floor only if residuals were computed | Always |
| `genes_log_gmean_step1` | named vector | Step-1 genes and their log10 geometric means | Always |
| `cells_step1` | character | Cells used for estimation | Always |
| `cell_attr` | *C* rows | Includes `umi` and `log_umi` | If `return_cell_attr = TRUE` |
| `umi_corrected` | *G′* × *C*, sparse | Corrected counts | If `return_corrected_umi = TRUE` and residuals are Pearson |
| `gene_attr` | *G′* rows | `detection_rate`, `gmean`, `amean`, `variance`; plus `residual_mean`, `residual_variance` if residuals were computed | If `return_gene_attr = TRUE` |
| `times` | list | Timestamps | Always; not reproducible |

In `model_pars_fit`, the `log_umi` column is ln(10) for every gene under v2. `theta` may be `Inf`.

## 2. `Seurat::SCTransform()`

Returns the input object with a new assay. The original assay is unchanged.

### 2.1 Changes to the object

| Change | Detail |
|---|---|
| New assay | Named `new.assay.name` ("SCT"), class `SCTAssay`, key `sct_` *(probe)*. It extends the **v3** assay class even when the input is v5 |
| Default assay | Set to the new assay |
| Metadata | `nCount_SCT` and `nFeature_SCT` are added when the assay is inserted. `nCount_SCT` equals the column sums of corrected counts *(probe)* |
| Command log | One entry, `SCTransform.RNA` *(probe)* |

### 2.2 Assay layers

| Layer | Shape and type | Content |
|---|---|---|
| `counts` | *G′* × *C*, sparse | Corrected UMI counts |
| `data` | same | `log1p(counts)`, natural logarithm, with **no** further depth normalisation |
| `scale.data` | *V* × *C*, dense | Pearson residuals, clipped to `clip.range`, then centred by gene |

- **Row order of `scale.data`** follows the count matrix, not the variable-gene ranking *(probe)*.
- **`VariableFeatures()`** returns names in decreasing order of residual variance.
- **Feature names** pass through SeuratObject, which replaces `_` and `|` with `-`.

### 2.3 Stored model

`SCTModel.list` has one `SCTModel` per layer, named `model1`, `model2`, and so on (`Seurat/R/objects.R:203`, `:3002`).

| Slot | Content |
|---|---|
| `feature.attributes` | *G′* rows: `detection_rate`, `gmean`, `variance`, `residual_mean`, `residual_variance`, `theta`, `(Intercept)`, `log_umi`, `genes_log_gmean_step1`, `step1_theta`, `step1_(Intercept)`, `step1_log_umi` |
| `cell.attributes` | *C* rows: `umi`, `log_umi`, `cells_step1` |
| `clips` | `vst` (±√*n*) and `sct` (±√(*n*/30)) |
| `umi.assay` | Source assay name |
| `model` | `"y ~ log_umi"` |
| `arguments` | `vst()` arguments plus `sct.clip.range`. On the default path, `min_variance` is numeric and `min_variance_original` is added; with `conserve.memory` or `residual.features` it stays `"umi_median"` *(probe)* |
| `median_umi` | Median cell depth, or `scale_factor` if one was passed |

Details that are easy to miss:

- `genes_log_gmean_step1` is **logical** here (was the gene used for estimation?), although the `vst()` element of that name is numeric.
- `step1_*` columns are `NA` for genes not used in estimation.
- `amean`, `model_pars_outliers` and `times` are **not** kept.
- `residual_mean` and `residual_variance` use the first clip, so they do not match the stored `scale.data`, which uses the second.
- `misc` is empty *(probe)*, although the help page says it holds `vst` output.

## 3. What is conditional

| Setting | `counts` | `scale.data` | Variable features |
|---|---|---|---|
| Default | Corrected, *G′* genes | *V* genes, centred | By residual variance |
| `do.correct.umi = FALSE` | **Raw, all *G* genes** *(probe)* | as default | as default |
| `return.only.var.genes = FALSE` | as default | All *G′* genes *(probe)* | as default |
| `conserve.memory = TRUE` | Corrected **without** the variance floor; values differ *(probe)* | *V* genes; same values in the probe, but the floor can differ | same in the probe |
| `residual.features` set | Raw, all *G* genes *(probe)* | Those genes | v5: re-ranked by variance; v3: requested order *(probe)* |
| `reference.SCT.model` set | Raw, all *G* genes | Centred by the **reference** means | Requested genes, or the reference's top genes |
| `vars.to.regress` set | unchanged *(probe)* | Residuals of a linear model on residuals | unchanged *(probe)* |
| `do.scale = TRUE` | as default | Unit variance; may exceed the clip *(probe)* | as default |
| Several counts layers | Layers joined by column | Genes selected in any layer and present in all | Consensus across layers |

Rows without *(probe)* were read from code only.

## 4. Proposed contract for the Python port

For approval with the roadmap. Nothing here is implemented.

**Level 1, equivalent to `vst()`:** fitted parameters, step-1 parameters, genes, cells and outliers, gene and cell attributes, the numeric variance floor, and every argument used.

**Level 2, equivalent to the wrapper:** corrected counts, `log1p` values, clipped and centred residuals, ordered variable genes, and the level 1 result.

Both levels should:

- state the orientation of every matrix;
- keep gene and cell names and their input order;
- record the estimator and seed;
- leave the input unchanged.

How these map onto AnnData is [open question Q9](open_questions.md).

## 5. Comparison rules

| Output | Comparison |
|---|---|
| Names, shapes, order | Exact |
| Corrected counts | Exact integers; report the number and size of mismatches. A value at a rounding boundary can flip from tiny floating-point differences |
| Variable genes | Same set and same order; report near-ties at the cut-off |
| θ | Compare infinite values as a category first, then finite values on the log scale |
| Intercept, residuals, residual variance | Maximum absolute and relative error |
| `times` | Not compared |
