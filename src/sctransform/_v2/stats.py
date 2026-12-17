"""Summary statistics of a count matrix: the first step of SCTransform v2.

Ported from sctransform 0.4.3, file ``R/utils.R``: ``make_cell_attr``, ``row_var``,
``row_gmean`` and ``get_nz_median2``. Formulas: ``docs/methodology.md``, section 2.

Every function takes a matrix of counts with **genes in rows and cells in columns**,
sparse or dense, and never changes it.
"""

import numpy as np
import scipy.sparse as sp

__all__ = [
    "cell_depth",
    "gene_geometric_mean",
    "gene_mean",
    "gene_variance",
    "log10_cell_depth",
    "median_nonzero",
]


def _as_csc(counts) -> sp.csc_array:
    """Return the counts as a sparse matrix stored cell by cell, without stored zeros."""
    if np.ndim(counts) != 2:
        raise ValueError("counts must be a two-dimensional matrix, genes x cells")
    matrix = sp.csc_array(counts, dtype=np.float64)
    if not matrix.has_canonical_format or np.any(matrix.data == 0):
        matrix = matrix.copy()  # the next two lines work in place; protect the input
        matrix.sum_duplicates()
        matrix.eliminate_zeros()
    return matrix


def _sum_per_gene(matrix: sp.csc_array, values: np.ndarray) -> np.ndarray:
    """Add up one value per stored count, separately for each gene."""
    return np.bincount(matrix.indices, weights=values, minlength=matrix.shape[0])


def cell_depth(counts) -> np.ndarray:
    """Total number of UMIs in each cell."""
    return _as_csc(counts).sum(axis=0)


def log10_cell_depth(counts) -> np.ndarray:
    """log10 of the total number of UMIs in each cell.

    Raises ValueError if a cell has no counts, because log10(0) is not a number the
    model can use. R stops in the same situation.
    """
    depth = cell_depth(counts)
    empty = np.flatnonzero(depth == 0)
    if empty.size:
        raise ValueError(
            f"{empty.size} cell(s) have no counts; the first is at position {empty[0]}. "
            "Remove empty cells before running SCTransform."
        )
    return np.log10(depth)


def gene_mean(counts) -> np.ndarray:
    """Average count of each gene over all cells, zeros included."""
    matrix = _as_csc(counts)
    return _sum_per_gene(matrix, matrix.data) / matrix.shape[1]


def gene_variance(counts) -> np.ndarray:
    """Variance of each gene over all cells, dividing by (number of cells - 1).

    With a single cell the variance is undefined and the result is NaN, as in R.
    """
    matrix = _as_csc(counts)
    n_cells = matrix.shape[1]
    if n_cells < 2:
        return np.full(matrix.shape[0], np.nan)
    mean = gene_mean(matrix)
    # Non-zero counts: squared distance to the mean of their gene.
    squares = _sum_per_gene(matrix, (matrix.data - mean[matrix.indices]) ** 2)
    # Zeros are not stored, but each one is at distance `mean` from the mean.
    n_zeros = n_cells - _sum_per_gene(matrix, np.ones_like(matrix.data))
    return (squares + mean**2 * n_zeros) / (n_cells - 1)


def gene_geometric_mean(counts) -> np.ndarray:
    """exp(average of log(count + 1)) - 1, for each gene.

    An average on the log scale, which a few very large counts affect less. Adding 1
    avoids log(0); it is ``gmean_eps`` in R. Zeros contribute log(1) = 0 to the sum.
    """
    matrix = _as_csc(counts)
    log_sum = _sum_per_gene(matrix, np.log(matrix.data + 1))
    # Written as exp(...) - 1, as in R. numpy.expm1 is more accurate for rare genes,
    # but would not give R's digits.
    return np.exp(log_sum / matrix.shape[1]) - 1


def median_nonzero(counts) -> float:
    """Median of all non-zero counts in the matrix: a single number.

    The minimum variance of the model is (this / 5) squared.

    Difference from R: R also includes zeros that happen to be stored in a sparse
    matrix, so its result can depend on how the matrix was built. Here they are
    always ignored.
    """
    values = _as_csc(counts).data
    if values.size == 0:
        raise ValueError("the matrix has no non-zero counts")
    return float(np.median(values))
