# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""No load factor is missed, and no more work is done than needed: the shifted search of the buckling solvers.

The criteria were registered before the search was written (docs/packages/galerkin/plate_shell_buckling.md, "Speed").
The number of factors is counted here with the tests' own factorization, not the solver's."""
import numpy as np
import pytest
import scipy.linalg as la
import scipy.sparse as sp

from galerkin import _plate_shell_pencil as pencil
from galerkin.mesh import Mesh, _structured, parametric_shell_mesh
from plate_shell_cases import EIGHTH, SIMPLE, WHOLE, eighth_cylinder, full, negative_pivots, whole_cylinder

LONG = 20.32 / 2.54, 6.35e-3 / 2.54             # length and thickness over the radius of the published long cylinder


def shell(mesh, held, thickness):
    """(K, -K_sigma, model) of a shell under a unit axial compression."""
    model = pencil.shell_model(mesh, held=held, held_vertices=None, isotropic=(1.0, 0.3, thickness, 5 / 6))
    f = model.geo.frame[:, None, :2, 0] * np.ones((1, 7, 1))
    unit = -np.stack([f[..., 0] ** 2, f[..., 1] ** 2, f[..., 0] * f[..., 1]], -1)
    return pencil.reduced(model, model.stiffness), -pencil.reduced(model, pencil.geometric_matrix(model, unit)), model


def long_cylinder(n):
    along = int(round(n * LONG[0] / np.pi))
    return parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                                 u_range=(0.0, LONG[0] / 2), v_range=(0.0, np.pi / 2), nx=along, ny=n)


def plate(force, n=12):
    nodes, triangles, edges = _structured(n, n)
    model, _ = pencil.plate_model(Mesh(nodes, triangles, {}, edges), supports=SIMPLE, youngs_modulus=1.0,
                                  poisson_ratio=0.3, thickness=0.01, shear_correction_factor=5 / 6)
    unit = np.broadcast_to(np.array(force, float), (len(triangles), 7, 3))
    return pencil.reduced(model, model.stiffness), -pencil.reduced(model, pencil.geometric_matrix(model, unit)), model


CASES = {"long": lambda: shell(long_cylinder(8), EIGHTH, LONG[1]),
         "eighth": lambda: shell(eighth_cylinder(12, 12, 2.0), EIGHTH, 0.05),
         "whole": lambda: shell(whole_cylinder(6, 24), WHOLE, 0.05),
         "shear": lambda: plate((0.0, 0.0, 1.0)), "shear reversed": lambda: plate((0.0, 0.0, -1.0)),
         "mixed": lambda: plate((-1.0, 4.0, 0.0), 18), "mixed reversed": lambda: plate((1.0, -4.0, 0.0))}


@pytest.fixture(scope="module")
def pencils():
    return {name: make() for name, make in CASES.items()}


@pytest.mark.parametrize("count", [1, 7, 20])
@pytest.mark.parametrize("name", CASES)
def test_q5_the_factors_returned_are_all_there_are(pencils, name, count, monkeypatch):
    k, g, model = pencils[name]
    monkeypatch.setattr(pencil, "_largest_magnitude", None)                    # the search from zero load is not used
    factor, x, reverse = pencil._shifted_load_factors(k, g, count)
    assert len(factor) == count and np.all(np.diff(factor) >= -1e-9 * factor[:-1])
    more = pencil._shifted_load_factors(k, g, count + 3)[0]
    np.testing.assert_allclose(more[:count], factor, rtol=1e-9)
    top = count + np.flatnonzero(np.diff(more[count - 1:]) > 1e-6 * factor[-1])[0]            # past copies of the last one
    assert negative_pivots(k - 0.5 * (more[top - 1] + more[top]) * g) == top
    assert np.isnan(reverse) == (negative_pivots(k + factor[0] * (1 + 1e-6) * g) == 0)
    if np.isfinite(reverse):
        assert negative_pivots(k - reverse * (1 - 1e-6) * g) == 0 and -reverse <= factor[0] * (1 + 1e-9)
        assert negative_pivots(k - reverse * (1 + 1e-6) * g) >= 1
    residual = np.linalg.norm(k @ x - (g @ x) * factor, axis=0) / np.linalg.norm(k @ x, axis=0)
    assert residual.max() <= 2e-6


class Small:
    """A pencil given as it is, for ``lowest_load_factors``."""
    def __init__(self, k):
        self.stiffness, self.basis = k, sp.identity(k.shape[0], format="csr")


@pytest.mark.parametrize("name", ["shear", "mixed", "mixed reversed", "eighth"])
def test_q6_every_factor_of_a_small_model_against_a_dense_solution(name):
    """Up to all but one of the positive factors, whichever of the two searches gives them."""
    k, g, _ = {"eighth": lambda: shell(eighth_cylinder(5, 5, 2.0), EIGHTH, 0.05), "shear": lambda: plate((0, 0, 1.0), 7),
               "mixed": lambda: plate((-1.0, 4.0, 0.0), 7), "mixed reversed": lambda: plate((1.0, -4.0, 0.0), 7)}[name]()
    theta = la.eigh(g.toarray(), k.toarray(), eigvals_only=True)
    exact = np.sort(1 / theta[theta > 1e-10 * np.abs(theta).max()])
    lowest = -1 / theta[0] if theta[0] < 0 else np.inf
    for count in (1, 4, min(40, len(exact) - 1)):
        factor, _, _, reverse = pencil.lowest_load_factors(Small(k), -g, count)
        np.testing.assert_allclose(factor, exact[:count], rtol=1e-9)
        if lowest <= exact[0] * (1 + 1e-9):
            assert reverse == pytest.approx(-lowest, rel=1e-9)
        else:
            assert np.isnan(reverse)
    with pytest.raises(ValueError, match="fewer than mode_count" if name != "eighth" else "must not exceed"):
        pencil.lowest_load_factors(Small(k), -g, len(exact) + 1 if name != "eighth" else k.shape[0] + 1)


def test_a_poor_first_estimate_is_corrected_by_the_count(pencils):
    """A shift above several factors: the count below it says so, and the search still returns the lowest ones."""
    k, g, _ = pencils["eighth"]
    factor = pencil._shifted_load_factors(k, g, 7)[0]
    for estimate in (factor[3], factor[6], 0.5 * factor[0]):
        found = pencil._lowest_shifted(g, k, estimate, 3, np.inf)
        assert found is None or np.allclose(found[0], factor[:3], rtol=1e-9, atol=0)
    assert pencil._lowest_shifted(g, k, factor[3], 3, np.inf) is not None


@pytest.mark.parametrize("n", [8, *full(16, 32)])
def test_the_work_does_not_double_with_the_mesh(n, monkeypatch):
    """The search from zero load took 108, 311 and 619 solves here (8, 16 and 32 cells around)."""
    calls, original = [0], pencil.splu

    class Counted:
        def __init__(self, *args, **options):
            self.lu = original(*args, **options)

        def __getattr__(self, name):
            return getattr(self.lu, name)

        def solve(self, b):
            calls[0] += 1
            return self.lu.solve(b)
    monkeypatch.setattr(pencil, "splu", Counted)
    k, g, _ = shell(long_cylinder(n), EIGHTH, LONG[1])
    assert pencil._shifted_load_factors(k, g, 1) is not None
    print(n, calls[0])
    assert calls[0] <= 230
