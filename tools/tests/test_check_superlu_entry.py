# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""tools/check_superlu_entry.py: every reach for SciPy's SuperLU outside galerkin.core.solve is found."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_superlu_entry as rule  # noqa: E402

REACHES = {
    "from scipy.sparse.linalg import LinearOperator, splu": 1,
    "from scipy.sparse.linalg import spsolve as solve_it": 1,
    "from scipy.sparse.linalg._dsolve.linsolve import factorized": 1,
    "import scipy.sparse.linalg as spla\nlu = spla.splu(a)": 1,
    "import scipy.sparse.linalg as spla\nf = spla.spilu": 1,
    "from scipy.sparse import linalg as la\nx = la.spsolve(a, b)": 1,
    "from scipy.sparse import linalg\nx = linalg.factorized(a)": 1,
    "import scipy.sparse.linalg\nlu = scipy.sparse.linalg.splu(a)": 1,
    "import scipy.sparse as sp\nlu = sp.linalg.splu(a)": 1,
    "from scipy import sparse\nlu = sparse.linalg.splu(a)": 1,
    "import scipy.sparse.linalg as spla\nf = getattr(spla, 'splu')": 1,
    "def f(a):\n    import scipy.sparse.linalg as spla\n    return spla.splu(a)": 1,
    "def f(a):\n    from scipy.sparse.linalg import splu\n    return splu(a)": 1,
    "import scipy as s\nlu = s.sparse.linalg.splu(a)": 1,
    "import scipy.sparse.linalg\nlu = scipy.sparse.linalg._dsolve.splu(a)": 1,
    "from scipy.sparse.linalg import *": 1,
    "from scipy.sparse.linalg import _dsolve\nlu = _dsolve.splu(a)": 1,
    "from scipy.sparse.linalg import _dsolve\nlu = _dsolve.linsolve.spsolve(a, b)": 1,
    "from scipy.sparse.linalg import eigsh\nw = eigsh(a, k=2, sigma=0.0)": 1,
    "import scipy.sparse.linalg as spla\nw = spla.eigs(a, 2, None, 1.5)": 1,
    "from scipy.sparse.linalg import eigsh\nw = eigsh(a, k=2, M=m, which='LA')": 1,
    "from scipy.sparse.linalg import eigsh\nw = arpack_search(eigsh, a, k=2, M=m, sigma=0.0)": 1,
    "import scipy.sparse as sp\nw = arpack_search(sp.linalg.eigsh, a, k=2, sigma=-1e-3)": 1,
    "from scipy.sparse.linalg import inv\nx = inv(a)": 1,
    "import scipy.sparse.linalg as spla\nx = spla.inv(a)": 1,
    "import scipy as s\nx = s.sparse.linalg.inv(a)": 1,
}
CLEAN = [
    "from scipy.sparse.linalg import LinearOperator, gmres, spsolve_triangular",
    "import scipy.sparse.linalg as spla\nx = spla.gmres(a, b)\ny = spla.eigsh(a)",
    "from galerkin.kernels import splu\nlu = splu(a)",
    "from .core.solve import spilu, splu",
    "lu = factor.splu(a)",                   # not SciPy's module
    "import numpy as np\nx = np.linalg.solve(a, b)",
    "from scipy.sparse.linalg import eigsh\nw = eigsh(a, k=2, sigma=0.0, OPinv=inverse)",
    "from scipy.sparse.linalg import eigsh\nw = eigsh(a, k=2, M=m, Minv=inverse)",
    "from scipy.sparse.linalg import eigsh\nw = eigsh(a, k=2, which='SA')",
    "from scipy.sparse.linalg import eigsh\nw = arpack_search(eigsh, a, k=2, M=m, sigma=0.0, OPinv=inverse)",
    "import scipy.sparse.linalg as spla\nw = spla.eigs(op, k=2, which='LM')",
    "import numpy as np\nx = np.linalg.inv(a)",
    "import scipy.linalg as la\nx = la.inv(a)",
    "from .core.solve import splu as s\nfrom scipy import sparse\nx = sparse.csr_matrix(a)",
]


@pytest.mark.parametrize("source", REACHES)
def test_a_reach_is_found(source):
    assert len(rule.reaches(source)) == REACHES[source]


@pytest.mark.parametrize("source", CLEAN)
def test_the_entry_and_other_functions_are_not_reaches(source):
    assert rule.reaches(source) == []


def _packages(tmp_path, files):
    for relative, source in files.items():
        path = tmp_path / "sources" / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(source, encoding="utf-8")
    return tmp_path / "sources"


def test_the_entry_itself_is_not_checked_and_others_are(tmp_path, capsys):
    packages = _packages(tmp_path, {
        "galerkin/src/galerkin/core/solve.py": "import scipy.sparse.linalg as spla\nlu = spla.splu(a)\n",
        "galerkin/src/galerkin/heat.py": "from .core.solve import splu\n",
        "simcase/src/simcase/run.py": "def f(a):\n    from scipy.sparse.linalg import spsolve\n    return spsolve(a, 1)\n",
    })
    assert rule.main(["--packages", str(packages)]) == 1
    out = capsys.readouterr().out
    assert "simcase/src/simcase/run.py:2: from scipy.sparse.linalg import spsolve" in out
    assert "core/solve.py" not in out and "heat.py" not in out
    assert out.strip().endswith("1 reaches for SciPy's SuperLU outside galerkin.core.solve")


def test_a_clean_tree_passes(tmp_path):
    packages = _packages(tmp_path, {"galerkin/src/galerkin/heat.py": "from .core.solve import splu\n"})
    assert rule.main(["--packages", str(packages)]) == 0
