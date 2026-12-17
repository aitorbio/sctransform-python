# Porting roadmap: SCTransform v2

Order of work for the Python port, with a contract and acceptance criteria per step. Step 1 is implemented; the rest is a proposal, including module names, tolerances and signatures. Results are in the [validation record](validation_record.md).

Formulas are in [methodology.md](methodology.md), source locations in the [implementation map](implementation_map.md), and decisions marked Q1, Q2 and so on in [open_questions.md](open_questions.md).

## 1. Principles

1. **Port from the deterministic end backwards.** Residuals, corrected counts and gene ranking need only fitted parameters, which can be supplied from R. This isolates errors: each step is tested with R's inputs, not with the previous Python step's output.
2. **Inject randomness.** Step-1 cells and genes are function inputs, so every later step can be compared with R without reproducing R's sampler.
3. **One version only.** Everything v2-specific lives in `src/sctransform/_v2/`. No v1 switches.
4. **Internal orientation:** genes × cells, as in R. Conversion happens at the public boundary (Q9).

## 2. Needed before any R comparison

| Prerequisite | Why | Status |
|---|---|---|
| An R environment with Seurat, sctransform **and** glmGamPoi | The recommended estimator needs all three | **Done** 2026-12-17 (Q1) |
| Reference data and a script that exports intermediate values | Every comparison needs them | **Done** 2026-12-17 (Q2): [guide](../r_reference/r/README.md) |
| A Python environment and `pyproject.toml` | Development and installation | **Done** 2026-12-17 (Q10) |

Steps 1 to 6 can be written and unit-tested with hand-computed values before the reference outputs exist. They cannot be called R-validated until compared.

**Values to export from R, in order:** depth per cell; geometric mean, mean and variance per gene; modelled genes; step-1 cells and genes; raw step-1 parameters; outlier flags; bandwidth; smoothed parameters; variance floor; residual mean and variance; corrected counts; variable genes; `scale.data`.

## 3. Overview

| Step | Content | Depends on | Priority |
|---|---|---|---|
| 1 | Summary statistics, cell depth | none | **Done** 2026-12-17 |
| 2 | Gene filter and Poisson screen | 1 | High |
| 3 | Pearson residuals, floor, clips, residual variance | 1 | High |
| 4 | Corrected counts | 3 | High |
| 5 | Variable gene selection | 3 | High |
| 6 | Bandwidth, kernel smoother, outlier detection | none | High |
| 7 | Regularisation | 2, 6 | High |
| 8 | Dispersion and intercept estimation | 1 | High, highest risk |
| 9 | Step-1 sampling | 1, 2 | Medium |
| 10 | `vst`-level function | 1–9 | High |
| 11 | Wrapper-level outputs | 10 | High |
| 12 | Optional paths | 11 | Low, by decision |

## 4. Steps in detail

Tolerances are starting proposals. "Rel." is maximum relative error in double precision. Each must be confirmed by a numerical argument before use, and never widened just to pass.

### Step 1. Summary statistics and cell depth

| | |
|---|---|
| R source | `row_gmean`, `row_var`, `make_cell_attr`, `get_nz_median2`: `sctransform/R/utils.R:73`, `:94`, `:3`, `:428` |
| Purpose | Expression axis, overdispersion screen, depth offset, variance floor |
| Input → output | Sparse counts → one vector per gene or cell; one scalar |
| Dependencies | numpy, scipy.sparse |
| Module | `_v2/stats.py` |
| Unit tests | Hand-computed matrix; all-zero gene; single cell; explicit zeros; sparse equals dense; input unchanged |
| R comparison | Each vector on the same matrix |
| Acceptance | Mean and variance rel. ≤ 1e-12; geometric mean rel. ≤ 1e-12 on (*ḡ* + 1), using R's expression `exp(mean) - 1`; median exact |
| Uncertainty | Handling of explicit zeros and of a metadata column named `log_umi` (Q7). For very rare genes the geometric mean loses relative precision: `exp(x) - 1` and `expm1(x)` already differ by 1.5e-12 for 5 single counts in 50,000 cells |

### Step 2. Gene filter and Poisson screen

| | |
|---|---|
| R source | `vst`, `reg_model_pars`: `sctransform/R/vst.R:200`, `:245`, `:734`–`:738`, `:768` |
| Purpose | Decide which genes are modelled and which are treated as Poisson |
| Input → output | Counts and step 1 statistics → gene masks, analytic intercepts |
| Dependencies | Step 1 |
| Module | `_v2/genes.py` |
| Unit tests | Genes at exactly 4 and 5 cells; variance equal to mean; mean just below and above 0.001 |
| R comparison | Gene sets; intercepts |
| Acceptance | Sets identical; intercepts rel. ≤ 1e-12 |
| Uncertainty | None in the rule. Values where variance and mean are nearly equal depend on rounding |

### Step 3. Residuals and residual variance

| | |
|---|---|
| R source | `SCTResidualStatsAndCorrected`, `SCTPearsonResidualMatrix`: `Seurat/src/sctransform.cpp:128`, `:381`; `pearson_residual`: `sctransform/R/utils.R:166` |
| Purpose | Standardised expression and the gene ranking statistic |
| Input → output | Counts, θ, intercept, depth, floor, clip range → mean and variance per gene; dense matrix for chosen genes |
| Dependencies | Step 1 |
| Module | `_v2/residuals.py` |
| Unit tests | Hand-computed values; θ = ∞ equals Poisson; floor active and inactive; clip limits; block processing equals full computation |
| R comparison | With **R's** fitted parameters as input |
| Acceptance | Residuals: absolute ≤ 1e-10. Variance: rel. ≤ 1e-10 |
| Uncertainty | Memory: all genes × cells must be processed in blocks |

### Step 4. Corrected counts

| | |
|---|---|
| R source | `SCTResidualStatsAndCorrected`: `Seurat/src/sctransform.cpp:128`; `correct`: `sctransform/R/denoise.R:81` |
| Purpose | Counts at a common depth |
| Input → output | Counts, parameters, depth → sparse integer-valued matrix |
| Dependencies | Step 3 |
| Module | `_v2/correction.py` |
| Unit tests | Cell at the median depth: unchanged if the floor is inactive, altered if active (count 1, μ = 0.005, floor 0.04 gives 0); negative values become 0; exact halves round to even; result stays sparse |
| R comparison | With R's parameters |
| Acceptance | Exact, except values proven to lie within 1e-9 of a rounding boundary, listed one by one |
| Uncertainty | Which of the two R definitions (Q4). The default is proposed |

### Step 5. Variable gene selection

| | |
|---|---|
| R source | `SCTransform.default`, `VariableFeatures.SCTModel`: `Seurat/R/preprocessing.R:6030`, `Seurat/R/objects.R:2081` |
| Purpose | Choose informative genes |
| Input → output | Residual variance, number or threshold → ordered gene names |
| Dependencies | Step 3 |
| Module | `_v2/features.py` |
| Unit tests | Ties keep input order; more genes requested than exist; threshold mode |
| R comparison | Same residual variances as input |
| Acceptance | Same genes, same order |
| Uncertainty | None for one layer |

### Step 6. Smoothing tools

| | |
|---|---|
| R source | `stats::bw.SJ`, `stats::ksmooth` (`R/src/library/stats/src/ksmooth.c:32`); `is_outlier`: `sctransform/R/utils.R:120` |
| Purpose | Building blocks of regularisation |
| Input → output | Vectors → bandwidth; smoothed values; outlier flags |
| Dependencies | numpy, scipy |
| Module | `_v2/smoothing.py` |
| Unit tests | Constant function stays constant; points farther than 4*h* from all data give NaN (4*h* is about 1.48 times the `bandwidth` argument); one planted outlier; empty and single-member bins |
| R comparison | Same vectors |
| Acceptance | Smoother rel. ≤ 1e-12 **given R's bandwidth**; flags identical; bandwidth rel. ≤ 1e-8 |
| Uncertainty | R's bandwidth search stops at a loose tolerance, so matching it needs the same root-finding steps and, above 500 points, the same 1,000-bin grouping of distances (Q6). Bin edges follow R's `cut`, which is open on the left |

### Step 7. Regularisation

| | |
|---|---|
| R source | `reg_model_pars`: `sctransform/R/vst.R:710` |
| Purpose | Smooth parameters over expression and predict for all genes |
| Input → output | Step-1 parameters, gene statistics → final θ and intercept for every gene; outlier flags; bandwidth |
| Dependencies | Steps 2, 6 |
| Module | `_v2/regularize.py` |
| Unit tests | Poisson genes get analytic values; genes outside the fitted range are clamped; result does not depend on gene order |
| R comparison | With **R's** step-1 parameters **and bandwidth**; then once more with the Python bandwidth |
| Acceptance | With R's bandwidth: intercept absolute ≤ 1e-10, finite θ rel. ≤ 1e-8, infinite θ for exactly the same genes. With the Python bandwidth: limits derived from the step 6 bandwidth error |
| Uncertainty | θ is ill-conditioned when its overdispersion factor is near 1. Compare the factor as well |

### Step 8. Dispersion and intercept estimation

| | |
|---|---|
| R source | `fit_glmGamPoi_offset` (`sctransform/R/fit.R:108`) and the glmGamPoi functions in the [implementation map](implementation_map.md#5-estimator-internals-glmgampoi-1220) |
| Purpose | Per-gene θ and intercept |
| Input → output | Step-1 counts (genes × cells), depth, block size → θ and intercept |
| Dependencies | Step 1; scipy.special, scipy.optimize |
| Module | `_v2/dispersion.py` |
| Unit tests | Known parameters recovered from large simulations; Poisson data give θ that is infinite **or** very large (sampling noise often leaves it finite); underdispersed data give θ = ∞; trend with more and fewer than 100 genes; derivatives match finite differences; all-zero gene |
| R comparison | Same genes, cells and block order. Compare the log-likelihood at both optima as well as the estimates |
| Acceptance | Proposed: log-dispersion absolute ≤ 1e-4, log-likelihood difference ≤ 1e-6, same genes infinite apart from justified boundary cases. **To be set after measuring R's own optimiser precision** |
| Uncertainty | Different optimiser from `nlminb`; block-dependent dispersion trend (Q5); which estimator is the reference (Q1). Then apply the corrections in methodology 5.4, reproducing the single-gene defect (Q8) |

### Step 9. Step-1 sampling

| | |
|---|---|
| R source | `vst`: `sctransform/R/vst.R:218`, `:264`–`:266`; `R/src/main/random.c:407` |
| Purpose | Choose cells and genes for estimation |
| Order | Draw cells; keep genes detected in ≥ 5 **sampled** cells (`sctransform/R/vst.R:225`); drop non-overdispersed genes (step 2); draw genes |
| Input → output | Counts, overdispersion mask, log means, sizes, seed → cells and genes, in order |
| Dependencies | Steps 1, 2 |
| Module | `_v2/sampling.py` |
| Unit tests | Reproducible by seed; no duplicates; no draw when the sample covers everything; a gene detected in 5 cells overall but 4 sampled cells is excluded; sampled genes spread across expression |
| R comparison | Eligible genes given R's cells; density and weights; not the draw, unless Q3 decides otherwise |
| Acceptance | Eligible genes identical; weights rel. ≤ 1e-6, to be justified by R's density grid |
| Uncertainty | Q3 |

### Step 10. `vst`-level function

| | |
|---|---|
| R source | `vst`: `sctransform/R/vst.R:109` |
| Purpose | Run steps 1 to 9 in the reference order |
| Input → output | Counts and parameters → level 1 result of the [output contract](output_contract.md) |
| Dependencies | Steps 1–9 |
| Module | `_v2/vst.py` |
| Unit tests | Invalid input (negative, non-finite, missing names, empty cells); all options recorded |
| R comparison | End to end, with R's step-1 cells and genes |
| Acceptance | Each output meets its own step's criterion, or the propagated error is explained |
| Uncertainty | Error growth from step 8 |

### Step 11. Wrapper-level outputs

| | |
|---|---|
| R source | `SCTransform.default`, `SCTransform.StdAssay`, `PrepVSTResults`: `Seurat/R/preprocessing.R:5786`, `Seurat/R/preprocessing5.R:1194`, `Seurat/R/objects.R:3002` |
| Purpose | Seurat-equivalent results for one counts layer |
| Input → output | Counts → level 2 result of the output contract |
| Dependencies | Step 10 |
| Module | `_v2/wrapper.py` |
| Unit tests | Each row of the output contract within scope; default cell number is min(5000, cells) |
| R comparison | Every assay layer and model table |
| Acceptance | Workflow checklist complete; each difference explained |
| Uncertainty | AnnData layout (Q9) |

### Step 12. Optional paths

Only after step 11 is validated, and only those you select (Q4, Q11): covariate regression, several layers, reference models, the memory-saving path, batch and extra covariates.

## 5. Suggested first milestone

**Step 1, then step 3.** They are small, deterministic and use no random numbers or optimiser. Steps 2, 3, 8 and 9 build on step 1, and steps 4 and 5 on step 3. Step 3 also covers the calculation behind most of what users see.

Because step 3 takes fitted parameters as input, it can be compared with R as soon as any approved reference with stored parameters exists.
