"""galerkin.core.solve.factor_dtype: the dtype of SuperLU's factor without reading ``lu.L``, whose first read copies
both factors into matrices SciPy keeps with the factor."""

import ast
from pathlib import Path

import numpy as np
import pytest
import scipy.sparse as sp
from scipy.sparse.linalg import splu

import galerkin
from galerkin.core.solve import factor_dtype


@pytest.mark.parametrize("dtype", ["i4", "i8", "f4", "f8", "c8", "c16"])
def test_it_is_the_dtype_of_the_factor(dtype):
    matrix = sp.csc_array(np.array([[4, 1, 0], [1, 4, 1], [0, 1, 4]], dtype=dtype))
    assert factor_dtype(matrix) == splu(matrix).L.dtype


def test_no_module_reads_a_factor_for_its_dtype():
    found = []
    for path in Path(galerkin.__file__).parent.rglob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if (isinstance(node, ast.Attribute) and node.attr == "dtype" and isinstance(node.value, ast.Attribute)
                    and node.value.attr in ("L", "U")):
                found.append(f"{path.name}:{node.lineno}")
    assert not found, found
