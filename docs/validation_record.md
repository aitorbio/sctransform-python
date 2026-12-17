# Validation record

What has been compared with R, on which data, and with what result. Run it again with `python -m pytest`.

**Reference:** Seurat 6.0.1, sctransform 0.4.3, glmGamPoi 1.22.0, R 4.5.3 ([environment manifest](../r_reference/environment_manifest.md)). **Data:** the `default` runs of the two datasets described in the [guide](../r_reference/r/README.md): synthetic (613 modelled genes × 400 cells) and E18 mouse brain (20,208 modelled genes × 4,878 nuclei).

## Step 1. Summary statistics and cell depth (2026-12-17)

Python: `src/sctransform/_v2/stats.py`. Tests: `tests/unit/test_stats.py` (answers worked out by hand) and `tests/integration/test_stats_vs_r.py` (R).

| Python | R | Largest relative difference, synthetic | E18 |
|---|---|---|---|
| `cell_depth` | `colSums` in `make_cell_attr` | 0 | 0 |
| `log10_cell_depth` | `log10` in `make_cell_attr` | 0 | 0 |
| `gene_mean` | `rowMeans` | 0 | 0 |
| `gene_variance` | `row_var` | 3.2e-16 | 2.6e-16 |
| `gene_geometric_mean`, compared as value + 1 | `row_gmean` | 3.1e-16 | 4.3e-16 |
| `median_nonzero` | `median(umi@x)` | 0 | 0 |

**Tolerance:** 1e-12 relative; the depth and the median must be equal. Each result is a sum over at most 4,878 cells, and rounding in such a sum can reach about 5e-13. The geometric mean is compared before its final "− 1", because that subtraction removes most digits for rare genes.

**Deliberate differences from R**

- Zeros stored in a sparse matrix are ignored. In R they lower the median.
- Depth always comes from the counts. R uses a metadata column called `log_umi` if there is one.

**Status:** unit-tested, and numerically equal to R within the tolerance on these two matrices. The steps that use these values, and the complete workflow, are not validated.
