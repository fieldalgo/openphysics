"""The nested-dissection factor of acoustic solves with a perfectly matched layer, and its way back to SciPy's
default ordering and partial pivoting (galerkin.acoustics3d._direct_factor)."""

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import acoustics3d as ac
from test_acoustics3d import K_TUBE, RHO_C, tube_solve
from test_acoustics3d_pml import FREQUENCY_C, pml_solve

CASES = [("a", 2, 1), ("c", 1, 1), ("c", 1, 2)]                          # (case, m, order)


def _options(monkeypatch, fail=None):
    """Record the ordering of every factor; ``fail`` spoils the dissected one."""
    seen = []

    class Wrong:
        def __init__(self, lu):
            self.lu, self.U = lu, lu.U

        def solve(self, b, trans="N"):
            return self.lu.solve(b, trans=trans)*(1 + 1e-6)

    def spy(matrix, **options):
        seen.append(options.get("permc_spec", "default"))
        if options and fail == "zero pivot":
            raise RuntimeError("Factor is exactly singular")
        lu = splu(matrix, **options)
        return Wrong(lu) if options and fail == "residual" else lu
    monkeypatch.setattr(ac, "splu", spy)
    return seen


def _default(monkeypatch, *case):
    with monkeypatch.context() as patch:
        patch.setattr(ac, "dissected_factor", lambda *args, **options: None)
        return pml_solve(*case, FREQUENCY_C)[1]


@pytest.mark.parametrize("case", CASES)
def test_the_pressure_is_that_of_the_default_ordering(case, monkeypatch):
    before = _default(monkeypatch, *case)
    seen = _options(monkeypatch)
    pressure = pml_solve(*case, FREQUENCY_C)[1]
    assert seen == ["NATURAL"]
    difference = np.max(np.abs(pressure - before))/np.max(np.abs(before))
    print(f"{case}: largest difference {difference:.1e} of the largest pressure")
    assert difference <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_factor_goes_back_to_the_default_ordering(fail, monkeypatch):
    before = _default(monkeypatch, *CASES[1])
    seen = _options(monkeypatch, fail)
    assert np.array_equal(pml_solve(*CASES[1], FREQUENCY_C)[1], before)
    assert seen == ["NATURAL", "default"]


def test_a_solve_without_a_layer_keeps_the_default_ordering(monkeypatch):
    seen = _options(monkeypatch)
    tube_solve(20, 1, K_TUBE, RHO_C)
    assert seen == ["default"]
