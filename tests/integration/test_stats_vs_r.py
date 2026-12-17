"""Summary statistics, compared with the values saved by R.

Tolerance: every result is a sum over at most 4,878 cells. Adding n numbers in
double precision can lose about n x 1.1e-16 in relative terms, here 5e-13. The
limit of 1e-12 allows that and nothing more.
"""

import numpy as np

from sctransform._v2 import stats

RELATIVE_TOLERANCE = 1e-12


def modelled(reference):
    """The genes that R modelled, in R's order, and their counts."""
    genes = reference.table("genes")
    position = {name: i for i, name in enumerate(reference.gene_names)}
    rows = [position[name] for name in genes["gene"]]
    return genes, reference.counts[rows, :]


def test_cell_depth(r_reference):
    cells = r_reference.table("cells")
    np.testing.assert_array_equal(cells["cell"], r_reference.cell_names)
    np.testing.assert_array_equal(stats.cell_depth(r_reference.counts), cells["umi"])


def test_log10_cell_depth(r_reference):
    cells = r_reference.table("cells")
    np.testing.assert_allclose(
        stats.log10_cell_depth(r_reference.counts), cells["log10_umi"], rtol=RELATIVE_TOLERANCE
    )


def test_gene_mean(r_reference):
    genes, counts = modelled(r_reference)
    np.testing.assert_allclose(stats.gene_mean(counts), genes["mean"], rtol=RELATIVE_TOLERANCE)


def test_gene_variance(r_reference):
    genes, counts = modelled(r_reference)
    np.testing.assert_allclose(
        stats.gene_variance(counts), genes["variance"], rtol=RELATIVE_TOLERANCE
    )


def test_gene_geometric_mean(r_reference):
    # Compared as (geometric mean + 1), the quantity before the final subtraction.
    # For rare genes that subtraction removes most digits, in R and Python alike.
    genes, counts = modelled(r_reference)
    np.testing.assert_allclose(
        stats.gene_geometric_mean(counts) + 1,
        10 ** genes["log10_gmean"] + 1,
        rtol=RELATIVE_TOLERANCE,
    )


def test_median_nonzero(r_reference):
    # R saved (median / 5) squared, taken over the modelled genes.
    _, counts = modelled(r_reference)
    saved = r_reference.table("single_values").set_index("name")["value"]
    assert (stats.median_nonzero(counts) / 5) ** 2 == saved["min_variance"]
