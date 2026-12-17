# Methodology: SCTransform v2

What each statistical step does, as implemented in the pinned R source. Every formula is transcribed from code, with a paper cited where it states the same thing. Differences between paper and code are marked.

**Reference:** Seurat 6.0.1, sctransform 0.4.3, glmGamPoi 1.22.0, R 4.5.3. The citation format is in the [environment manifest](../r_reference/environment_manifest.md).

## Notation

| Symbol | Meaning |
|---|---|
| *y*₍gc₎ | UMI count of gene *g* in cell *c* |
| *n*₍c₎ | Total UMIs of cell *c*, over **all** input genes |
| *C* | Number of cells |
| μ₍gc₎ | Expected count |
| θ₍g₎ | Inverse overdispersion; θ = ∞ is the Poisson case |
| β₍g₎ | Intercept |
| *m̄*₍g₎, *s*²₍g₎ | Arithmetic mean and sample variance of the counts of gene *g* |
| *ḡ*₍g₎ | Geometric mean of gene *g* (section 2) |

## 1. Model

**Purpose.** Separate variation caused by sequencing depth from other variation.

$$y_{gc} \sim \mathrm{NB}(\mu_{gc}, \theta_g), \qquad \ln \mu_{gc} = \beta_g + \ln(10)\,\log_{10} n_c$$

$$\mathrm{Var}(y_{gc}) = \mu_{gc} + \frac{\mu_{gc}^2}{\theta_g}$$

Because ln(10)·log₁₀(*n*) = ln(*n*), this is the same as μ = e^β · *n*. The slope is **fixed, not estimated**: depth enters as an offset.

- **Source:** `fit_glmGamPoi_offset` (`sctransform/R/fit.R:108`), `fit_nb_offset` (`sctransform/R/fit.R:179`); variance in `sct_model_var` (`Seurat/src/sctransform.cpp:12`) and `pearson_residual` (`sctransform/R/utils.R:166`).
- **Estimated per gene:** β and θ. **Fixed:** the slope.
- **Assumption:** expected counts are proportional to total UMIs in every cell.
- **Literature:** Choudhary & Satija 2022 [2]; the fixed slope follows Lause et al. 2021 [3].

## 2. Summary statistics

**Purpose.** Place genes on an expression scale and screen for overdispersion.

$$\bar g_g = \exp\!\Big(\tfrac{1}{C}\sum_c \ln(y_{gc}+1)\Big) - 1, \qquad s_g^2 = \tfrac{1}{C-1}\sum_c (y_{gc}-\bar m_g)^2$$

- **Source:** `row_gmean`, `row_var` (`sctransform/R/utils.R:73`, `:94`), compiled in `sctransform/src/utils.cpp:88`, `:210`.
- **Parameter:** `gmean_eps = 1`.
- **Data:** always all cells, even when parameters are estimated on a sample.
- **Roles:** the geometric mean is the smoothing axis; the arithmetic mean and variance decide overdispersion.
- **Literature:** Hafemeister & Satija 2019 [1].

## 3. Gene filter

A gene is kept when at least `min_cells` (5) cells have a count ≥ 0.01 (`sctransform/R/vst.R:200`).

**Edge case.** Filtered genes still contribute to *n*₍c₎, because cell depth is computed first. Later, the Poisson intercept uses a depth computed **after** filtering (section 7).

## 4. Choosing cells and genes for estimation

**Purpose.** Reduce computation while covering the whole expression range.

1. **Cells:** uniform sample without replacement of `n_cells`, only when there are more cells than that.
2. **Genes:** among genes detected in at least 5 sampled cells **and** with *s*² > *m̄*, sample `n_genes` (2,000) without replacement, with weight

$$w_g = \frac{1}{\hat d(\log_{10}\bar g_g) + \varepsilon}$$

where *d̂* is a Gaussian kernel density estimate and ε is machine precision.

- **Source:** `sctransform/R/vst.R:218`, `:264`–`:266`.
- **Details that affect results:** the density uses bandwidth rule `nrd` and R's 512-point grid with linear interpolation. R's weighted sampler sorts the weights first (`R/src/main/random.c:407`), so reproducing a draw exactly means reproducing R's generator **and** its sort.
- **Edge case:** with 2,000 eligible genes or fewer, all are used and no draw is made.
- **Literature:** gene weighting, [1]; using 2,000 cells, [2].

## 5. Parameter estimation

The v2 flavour selects one of two estimators depending on what is installed (`sctransform/R/vst.R:140`–`:154`). **They are not numerically interchangeable.**

### 5.1 `glmGamPoi_offset`: the recommended estimator

`glm_gp` is called with an intercept-only design, offset ln(*n*₍c₎), no size factors and its other defaults. With α = 1/θ:

1. **Starting dispersion**, by moments, floored at 0 (`glmGamPoi/R/overdispersion.R:273`):

$$\alpha_0 = \frac{s^2 - \bar m / \overline{n}}{\bar m^2}$$

where *n̄* is the mean of *n*₍c₎ over the sampled cells, and *s*² and *m̄* are computed on those cells.

2. **Intercept** given α₀, by Newton-Raphson: tolerance 1e-8, at most 100 iterations, with a one-dimensional search as fallback (`glmGamPoi/src/beta_estimation.cpp:335`).

3. **Dispersion** given μ, maximising over ln α the adjusted log-likelihood

$$\ell(\alpha) - \tfrac{1}{2}\cdot 0.99 \cdot \ln \sum_c \frac{1}{1/\mu_{c} + \alpha}$$

The second term is the Cox-Reid adjustment for having estimated the intercept; the factor 0.99 is a constant in the code (`glmGamPoi/src/overdispersion.cpp:16`, `:70`). The optimiser is `nlminb`, bounded to [1e-16, 1e16]. It starts from (*s*² − *m̄*)/*m̄*², **not** from α₀, or from 0.5 if that value is not positive. If it fails to converge it is rerun without the analytic second derivative, then without the Cox-Reid term. If the slope of this function at α = 1e-8 is negative, α is set to 0, so θ = ∞ (`glmGamPoi/R/overdispersion.R:172`).

4. **Dispersion trend:** a weighted running median of α, over the genes in the same call ordered by mean fitted count (`glmGamPoi/R/loc_median_fit.R:37`):
   - Window size comes from max(0.1 × genes, 100), which gives 101 genes in a block of 500.
   - Weights are the normal density at evenly spaced points from −3 to 3.
   - The first and last computed values are extended to the ends.
   - With 100 genes or fewer, all genes receive one common weighted median. This can happen in a short last block.

5. **Intercept again**, using the trend value instead of the gene's own α (`glmGamPoi/R/glm_gp_impl.R:22`).

`sctransform` keeps θ = 1/α from step 3 and β from step 5.

**Consequence.** The intercept depends on which genes share the call, and so on `bin_size`, gene order and the number of parallel workers. θ does not. On synthetic data, changing the block size from 500 to 120 left θ identical and moved intercepts by at most 0.0022.

**Literature:** Ahlmann-Eltze & Huber 2021 [4]; only its abstract was read, so the algorithm above rests on the code.

### 5.2 `nb_offset`: the native fallback

`MASS::glm.nb(y ~ 1 + offset(ln n))` per gene, alternating between β and θ by plain maximum likelihood, **without** the Cox-Reid adjustment. If the fit fails, a Poisson model is used and θ = ∞ (`sctransform/R/fit.R:179`).

### 5.3 How far apart they are

On 500 synthetic genes, before regularisation:

| Quantity | Result |
|---|---|
| Genes given θ = ∞ | glmGamPoi 20, native 0 |
| θ ratio (native / glmGamPoi), median | 1.014 |
| θ ratio, 5th to 95th percentile | 0.0018 to 1.17 |
| Intercept difference, median and maximum | 0.0009 and 0.109 |

These numbers describe one synthetic dataset. The effect after regularisation, and on real data, was **not** measured.

### 5.4 Corrections after estimation

- **Implausible θ becomes infinite.** If (*m̄*² / (*s*² − *m̄*)) / θ̂ < 0.001, then θ = ∞ (`sctransform/R/vst.R:657`–`:663`). The mean and variance come from all cells, θ̂ from the sampled cells. See the defect in the [implementation map](implementation_map.md#8-defects-in-the-reference).
- **Very small θ** is raised to 1e-7 (`sctransform/R/vst.R:295`).

## 6. Regularisation

**Purpose.** Replace noisy per-gene estimates with a smooth function of expression.

**Transform.** θ is smoothed as the log overdispersion factor (`sctransform/R/vst.R:804`):

$$\delta_g = \log_{10}\!\Big(1 + \frac{\bar g_g}{\theta_g}\Big)$$

**Outliers.** For dispersion and intercept, genes are grouped in bins along log₁₀ *ḡ*, and each value is scored as (value − median)/MAD within its bin. The MAD is R's `mad`, which includes the factor 1.4826, plus machine epsilon. Scoring is repeated with bins shifted by half a width, and a value is an outlier when **both** absolute scores exceed 10 (`sctransform/R/utils.R:120`). A gene is removed if **either** parameter is an outlier. The bin width is the expression range times `bw.SJ` / 2. Genes with θ = ∞ are included when computing bin medians, then removed.

**Smoothing.** Nadaraya-Watson kernel regression with a Gaussian kernel (R's `ksmooth`):

$$\hat f(x) = \frac{\sum_i K\big((x - x_i)/h\big)\, f_i}{\sum_i K\big((x - x_i)/h\big)}, \qquad h = 0.3706506 \times 3 \times \texttt{bw.SJ}$$

- Points farther than 4*h* are ignored (`R/src/library/stats/src/ksmooth.c:32`).
- The factor 3 is `bw_adjust`.
- `bw.SJ` is the Sheather-Jones bandwidth. R finds it with a **loose** root-search tolerance, 1% of its upper search bound, so a more accurate solver gives a slightly different bandwidth. Above 500 points it also groups pairwise distances into 1,000 bins, which must be reproduced too.
- `bw.SJ` is computed **twice**: on all step-1 genes for the outlier bins, and on the genes left after removal for smoothing.

**Prediction.** Every gene's log₁₀ *ḡ* is clamped to the range of the fitted genes. Then θ̂ = *ḡ* / (10^δ̂ − 1), using the gene's own unclamped *ḡ* (`sctransform/R/vst.R:912`).

**Assumptions.** Genes with similar expression have similar dispersion and intercept.

**Edge cases.** With no fitted gene within 4*h*, `ksmooth` returns NA; the source has no handling for that. `bw.SJ` fails when the points are too sparse.

**Literature:** [1] for kernel regression, bandwidth rule and factor 3; [2] for the v2 changes. The outlier rule comes from the code; a text search of both main articles found no description of it.

## 7. Poisson genes

**Purpose.** Avoid fitting overdispersion where the data show none.

A gene is Poisson when *s*² ≤ *m̄* or *m̄* < 0.001 (`sctransform/R/vst.R:734`–`:738`). It is excluded from smoothing and receives

$$\theta_g = \infty, \qquad \beta_g = \ln \bar m_g - \ln \overline{n}^{\,*}$$

where *n̄*\* is the mean cell total over the genes that passed the filter (`sctransform/R/vst.R:768`). The model multiplies by *n*₍c₎, computed over **all** genes, so expected counts are slightly inflated when filtered genes hold a noticeable share of UMIs.

**Literature:** [2], which gives the same intercept formula without distinguishing the two totals.

## 8. Pearson residuals

**Purpose.** Standardised expression: how far a count is from its expectation, in standard deviations.

$$r_{gc} = \frac{y_{gc} - \mu_{gc}}{\sqrt{\max\big(\mu_{gc} + \mu_{gc}^2/\theta_g,\; v_{\min}\big)}}, \qquad v_{\min} = \Big(\frac{\mathrm{median}(y_{gc} : y_{gc} \neq 0)}{5}\Big)^2$$

- **Source:** default Seurat path `Seurat/src/sctransform.cpp:128`, `:381`; direct `vst()` `sctransform/R/utils.R:166`; floor at `sctransform/R/vst.R:353` and `Seurat/R/preprocessing.R:5986`.
- **Scope of the median:** one number per count matrix, over modelled genes. If the median is 1, the floor is 0.04 and a single UMI cannot score above 5.
- **Edge case:** the median is taken over *stored* entries, so explicit zeros in the sparse matrix are counted. Confirmed on a synthetic matrix: with most entries stored as zeros, the median, and therefore the floor, dropped to 0. A port should remove explicit zeros or reject them.
- **Literature:** [2].

**The floor can vary with the path.** With `conserve.memory = TRUE`, residual variance uses the median over all modelled genes, but the residual matrix uses the median over the selected genes only (`sctransform/R/utils.R:303`, `Seurat/R/preprocessing.R:6183`). With `residual.features`, only the requested genes are used (`Seurat/R/preprocessing.R:6161`). The floors agree only if the medians do.

## 9. Clipping

**Purpose.** Limit the influence of extreme counts.

| Clip | Range | Applied to | Source |
|---|---|---|---|
| First, `res_clip_range` | ±√*C* | Residual mean and variance, so variable-feature ranking | `sctransform/R/vst.R:434`, `Seurat/R/preprocessing.R:6007` |
| Second, `clip.range` | ±√(*C*/30) | Stored residuals in `scale.data` | `Seurat/R/preprocessing.R:5799`, `:6060` |

On the default path the second clip is applied to unclipped residuals, not on top of the first. Centring follows the second clip, so stored values can fall slightly outside the range (synthetic data: maximum 5.20 with a limit of 5.16).

With several layers, *C* is the layer's cell count for the first clip but the **total** for the second *(confirmed on synthetic data)*.

**Literature:** ±√*C*, [1]. No published source was found for √(*C*/30); it is a Seurat choice.

## 10. Highly variable genes

**Purpose.** Rank genes by variation that depth and the count model do not explain.

$$\mathrm{RV}_g = \frac{1}{C-1}\sum_c (\tilde r_{gc} - \bar{\tilde r}_g)^2$$

where *r̃* is the residual after the first clip. Genes are sorted by decreasing RV and the first `variable.features.n` (3,000) are kept. If that is NULL, genes with RV ≥ `variable.features.rv.th` (1.3) are kept.

- **Source:** `Seurat/R/preprocessing.R:6030`; `VariableFeatures.SCTModel` (`Seurat/R/objects.R:2081`).
- **Order matters:** RV is computed before `vars.to.regress`, so regressing covariates never changes the selected genes *(confirmed on synthetic data)*.
- **Literature:** [2]. Its printed formula for the mean residual omits the factor 1/*C*; the code divides by *C*.

## 11. Corrected UMI counts

**Purpose.** Counts as if every cell had the median depth *n*₀.

$$\mu^*_g = e^{\beta_g}\, n_0, \qquad y^*_{gc} = \max\Big(0,\ \mathrm{round}\big(\mu^*_g + r_{gc}\sqrt{\mu^*_g + \mu^{*2}_g/\theta_g}\big)\Big)$$

where log₁₀ *n*₀ is the median of log₁₀ *n*₍c₎, and *r* is **unclipped**. No floor is applied to the target variance.

**Two versions exist in the reference:**

| Function | *r* uses the variance floor | Used by |
|---|---|---|
| `SCTResidualStatsAndCorrected`, `sctransform::correct` | yes | Seurat default; direct `vst()` |
| `sctransform::correct_counts` | **no** | Seurat with `conserve.memory = TRUE` |

On synthetic data, 9,790 of 340,598 non-zero values differed between them, by up to 3 counts. A memory option therefore changes the result.

- **Source:** `Seurat/src/sctransform.cpp:128`; `sctransform/R/denoise.R:81`, `:165`.
- **Rounding:** nearest, halves to even. **The paper [2] says floor; the code does not.**
- **Single counts of rare genes can disappear.** The floor shrinks *r*, but the target variance has no floor, so a count can change even in a cell already at median depth. Example: with μ = 0.005, θ = ∞ and a floor of 0.04, a count of 1 becomes 0.36 and rounds to 0. On synthetic data, in cells within 2% of the median depth, this removed 23 of 23 single counts for genes with mean ≤ 0.01, 236 of 301 for means up to 0.1, and none above.
- **Interpretation:** these are model-based values, not observed molecules.

## 12. Optional covariate regression

`vars.to.regress` fits an ordinary linear model to each gene's clipped, centred residuals and keeps what is left (`ScaleData.default`, `Seurat/R/preprocessing.R:7293`). Corrected counts and variable features are unaffected.

This differs from `latent_var_nonreg` in `vst()`, which adds covariates to the negative binomial model. The second regression described in [1] corresponds to `latent_var_nonreg`.

## 13. Check of this specification

The formulas in sections 2, 3 and 6 to 11 were re-coded in a throwaway R script that calls no sctransform or Seurat function for those steps, then compared with the output of both packages. Per-gene estimates, and the cells and genes used for them, were taken from `vst()`. Data: one synthetic matrix, 1,200 genes × 800 cells, native fallback estimator, three settings of step-1 cells and genes.

| Quantity | Largest difference over three runs |
|---|---|
| Outlier flags; genes with θ = ∞; variable genes and their order | none |
| Corrected counts | 0 of 876,800 values |
| Finite θ (relative) | 8e-15 |
| Intercept (absolute) | 3e-14 |
| Residual variance (relative) | 4e-14 |
| `scale.data` (absolute) | 8e-14 |

This shows that the description of those steps is complete enough to reproduce the reference on this matrix. It is R compared with R: it does **not** validate any Python code. It does not cover the sampling rules (section 4) or the estimators (section 5), and it used R's own `bw.SJ`.

**Repeated with glmGamPoi and real data (2026-12-17).** The same check was run on the four exported [reference runs](../r_reference/r/README.md), reading only the saved files and the raw counts. Genes with θ = ∞, outliers and variable genes in order were identical. Corrected counts did not differ in any of 98,574,624 values per E18 run. Other differences were at most 6.5e-13 (`scale.data`) and 1e-13 (the rest). The saved bandwidths, step-1 estimates and thresholds were inputs, so sampling and estimation are again not covered here.

## 14. Kinds of equivalence

| Kind | Meaning here | Status |
|---|---|---|
| Mathematical | Same formulas, data subsets and order of operations | Specified in this document; nothing implemented |
| Numerical | Values agree within a justified tolerance on stated data | Not tested |
| Workflow | Same stored outputs, gene selection, metadata and naming | Specified in the [output contract](output_contract.md); not tested |

Evidence for one does not imply another.

## References

Retrieved through PubMed. All four are peer-reviewed research articles.

1. Hafemeister C, Satija R (2019). *Genome Biology* 20:296. [doi:10.1186/s13059-019-1874-1](https://doi.org/10.1186/s13059-019-1874-1). Access: full text retrieved, methods sections read.
2. Choudhary S, Satija R (2022). *Genome Biology* 23:27. [doi:10.1186/s13059-021-02584-9](https://doi.org/10.1186/s13059-021-02584-9). Access: full text retrieved, v2 results and methods sections read; supplement not read. The package citation file gives page 20 instead of 27.
3. Lause J, Berens P, Kobak D (2021). *Genome Biology* 22:258. [doi:10.1186/s13059-021-02451-7](https://doi.org/10.1186/s13059-021-02451-7). Access: abstract only; the slope result is cited as described in [2].
4. Ahlmann-Eltze C, Huber W (2021). *Bioinformatics* 36(24):5701–5702. [doi:10.1093/bioinformatics/btaa1009](https://doi.org/10.1093/bioinformatics/btaa1009). Access: abstract only.
