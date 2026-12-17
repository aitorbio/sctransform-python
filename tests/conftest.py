"""Shared helpers: read the count matrices and the results that R saved.

How these files were made is explained in r_reference/r/README.md.
"""

from dataclasses import dataclass
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

TESTS = Path(__file__).parent

INPUT_FILES = {
    "synthetic": TESTS / "data" / "synthetic_counts.h5",
    "e18_mouse_brain": TESTS / "data" / "filtered_mouse_matrix.h5",
}


@dataclass
class RReference:
    """One input matrix and what R computed from it."""

    counts: sp.csc_array  # genes x cells
    gene_names: np.ndarray
    cell_names: np.ndarray
    folder: Path

    def table(self, name: str) -> pd.DataFrame:
        # round_trip: read back exactly the number that R wrote.
        return pd.read_csv(self.folder / f"{name}.csv.gz", float_precision="round_trip")


@pytest.fixture(scope="session", params=list(INPUT_FILES))
def r_reference(request) -> RReference:
    dataset = request.param
    file = INPUT_FILES[dataset]
    if not file.exists():
        pytest.skip(f"NOT COMPARED WITH R on {dataset}: {file.name} is not on this computer")
    with h5py.File(file) as h5:
        matrix = h5["matrix"]
        counts = sp.csc_array(
            (matrix["data"][:], matrix["indices"][:], matrix["indptr"][:]),
            shape=tuple(matrix["shape"][:]),
        )
        gene_names = matrix["features/id"].asstr()[:]
        is_gene = matrix["features/feature_type"].asstr()[:] == "Gene Expression"
        cell_names = matrix["barcodes"].asstr()[:]
    return RReference(
        counts=counts[is_gene, :],
        gene_names=gene_names[is_gene],
        cell_names=cell_names,
        folder=TESTS / "reference" / dataset / "default",
    )
