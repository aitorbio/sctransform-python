"""Summary statistics, checked against answers worked out by hand."""

import numpy as np
import pytest
import scipy.sparse as sp

from sctransform._v2 import stats

# 3 genes (rows) x 3 cells (columns).
COUNTS = np.array(
    [
        [0, 1, 3],
        [0, 0, 0],  # never detected
        [7, 0, 0],
    ]
)

# The right answer of every function for COUNTS.
ANSWERS = {
    stats.cell_depth: [7, 1, 3],
    stats.log10_cell_depth: [0.8450980400142568, 0, 0.47712125471966244],
    stats.gene_mean: [4 / 3, 0, 7 / 3],
    # Gene 0: squared distances from 4/3 are 16/9, 1/9 and 25/9; their sum / 2 is 7/3.
    stats.gene_variance: [7 / 3, 0, 49 / 3],
    # Gene 0: (0+1)(1+1)(3+1) = 8, cube root 2, minus 1 is 1. Gene 2: (7+1) = 8, the same.
    stats.gene_geometric_mean: [1, 0, 1],
    stats.median_nonzero: 3,
}
each_function = pytest.mark.parametrize("function", ANSWERS, ids=lambda f: f.__name__)


def assert_right_answer(function, counts):
    np.testing.assert_allclose(function(counts), ANSWERS[function], rtol=1e-15, atol=1e-15)


@pytest.fixture
def counts():
    return sp.csc_array(COUNTS)


def with_stored_zeros():
    """The same matrix, but with its zeros written down instead of left out."""
    rows, columns = np.indices(COUNTS.shape)
    matrix = sp.csc_array((COUNTS.T.ravel(), rows.T.ravel(), [0, 3, 6, 9]), shape=COUNTS.shape)
    assert matrix.nnz == 9
    return matrix


@each_function
def test_hand_computed_answer(function, counts):
    assert_right_answer(function, counts)


def test_log10_cell_depth_rejects_an_empty_cell():
    with pytest.raises(ValueError, match="1 cell.*no counts.*position 1"):
        stats.log10_cell_depth(sp.csc_array([[2, 0], [1, 0]]))


def test_gene_variance_of_one_cell_is_nan_as_in_r():
    assert np.isnan(stats.gene_variance(sp.csc_array([[3], [0]]))).all()


def test_median_nonzero_of_an_even_number_of_values_is_the_midpoint():
    assert stats.median_nonzero(sp.csc_array([[1, 2], [0, 5], [4, 0]])) == 3


def test_median_nonzero_needs_at_least_one_count():
    with pytest.raises(ValueError, match="no non-zero counts"):
        stats.median_nonzero(sp.csc_array((2, 2)))


@each_function
@pytest.mark.parametrize(
    "other_form",
    [
        COUNTS,
        sp.csr_array(COUNTS),
        sp.csc_matrix(COUNTS),
        with_stored_zeros(),
    ],
    ids=["dense", "csr", "old_matrix_class", "stored_zeros"],
)
def test_storage_format_does_not_change_the_result(function, other_form):
    assert_right_answer(function, other_form)


@each_function
def test_repeated_entries_are_added_and_the_input_is_unchanged(function):
    # 3 stored as 1 + 2 in the same position, and rows out of order.
    split = sp.csc_array(
        ([7, 1, 1, 2], [2, 0, 0, 0], [0, 1, 2, 4]), shape=COUNTS.shape, dtype=np.int64
    )
    before = (split.data.copy(), split.indices.copy(), split.indptr.copy())

    assert_right_answer(function, split)

    for now, then in zip((split.data, split.indices, split.indptr), before, strict=True):
        np.testing.assert_array_equal(now, then)


@each_function
def test_one_dimensional_input_is_rejected(function):
    with pytest.raises(ValueError, match="genes x cells"):
        function(np.array([1, 2, 3]))
