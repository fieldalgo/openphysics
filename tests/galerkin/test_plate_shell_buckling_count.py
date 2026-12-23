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


@pytest.mark.parametrize("count", [1, 20, *full(7)])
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


# -- added after the criteria, before a review: clusters, loads of both signs, sound pivots, refusal

def torsion(mesh, thickness, sign):
    """(K, -K_sigma) of a closed cylinder under a uniform shear flow, positive and negative factors in pairs."""
    model = pencil.shell_model(mesh, held=WHOLE, held_vertices=None, isotropic=(1.0, 0.3, thickness, 5 / 6))
    middle = model.geo.nodes3[model.geo.tri].mean(axis=1)
    around = np.stack([0 * middle[:, 0], -middle[:, 2], middle[:, 1]], 1)
    around /= np.linalg.norm(around, axis=1)[:, None]
    axis, turn = model.geo.frame[:, :2, 0], np.einsum("tac,tc->ta", model.geo.frame[:, :2], around)
    unit = sign * np.stack([2 * axis[:, 0] * turn[:, 0], 2 * axis[:, 1] * turn[:, 1],
                            axis[:, 0] * turn[:, 1] + axis[:, 1] * turn[:, 0]], -1)
    unit = np.repeat(unit[:, None], 7, axis=1)
    return pencil.reduced(model, model.stiffness), -pencil.reduced(model, pencil.geometric_matrix(model, unit))


@pytest.mark.parametrize("name", ["whole", "torsion"])
def test_the_shapes_of_a_cluster_span_the_dense_solutions_space(name):
    """Shapes of (nearly) equal factors may mix, so they are compared as a space, not one by one."""
    k, g = (shell(whole_cylinder(4, 14), WHOLE, 0.05)[:2] if name == "whole" else torsion(whole_cylinder(4, 14), 0.05, 1.0))
    theta, y = la.eigh(g.toarray(), k.toarray(), subset_by_index=[k.shape[0] - 12, k.shape[0] - 1])
    exact, y = 1 / theta[::-1], y[:, ::-1]
    cut = [i for i in range(1, 12) if exact[i] > exact[i - 1] * (1 + 1e-3)]
    count = cut[2]
    factor, x, _, _ = pencil.lowest_load_factors(Small(k), -g, count)
    x = x.T / np.sqrt(np.einsum("im,im->m", x.T, k @ x.T))
    np.testing.assert_allclose(factor, exact[:count], rtol=1e-9)
    assert any(b - a > 1 for a, b in zip([0, *cut], cut[:3]))                                      # there is a cluster
    for a, b in zip([0, *cut], cut[:3]):
        cosines = np.linalg.svd(y[:, a:b].T @ (k @ x[:, a:b]), compute_uv=False)
        assert cosines.min() >= 1 - 1e-8


def test_torsion_of_either_sense_and_tension():
    """The shift goes to the lowest positive factor when negative ones lie as near, and nowhere when there is none."""
    k, g = torsion(whole_cylinder(6, 24), 0.05, 1.0)
    one, _, _, back = pencil.lowest_load_factors(Small(k), -g, 3)
    other, _, _, again = pencil.lowest_load_factors(Small(k), g, 3)
    np.testing.assert_allclose(one, other, rtol=1e-6)
    assert np.all(one > 0) and (np.isfinite(back) or np.isfinite(again))
    for a in (one, other):
        assert negative_pivots(k - a[0] * (1 - 1e-6) * (g if a is one else -g)) == 0
    k, g, _ = shell(eighth_cylinder(8, 8, 2.0), EIGHTH, 0.05)
    with pytest.raises(ValueError, match="no positive load factor"):
        pencil.lowest_load_factors(Small(k), g, 1)                                 # the same cylinder pulled


def test_a_count_that_cannot_be_made_is_retried_and_then_refused(pencils, monkeypatch):
    k, g, _ = pencils["eighth"]
    factor = pencil.lowest_load_factors(Small(k), -g, 3)[0]
    original, asked = pencil._symmetric_factor, []

    def first_point_fails(matrix, trusted=None):
        asked.append(trusted)
        shifted = [a for a in asked if a is None]
        return None if trusted is None and len(shifted) == 1 else original(matrix, trusted)
    monkeypatch.setattr(pencil, "_symmetric_factor", first_point_fails)
    np.testing.assert_allclose(pencil.lowest_load_factors(Small(k), -g, 3)[0], factor, rtol=1e-9)
    assert len([a for a in asked if a is None]) >= 2

    monkeypatch.setattr(pencil, "_symmetric_factor", lambda a, trusted=None: original(a, trusted) if trusted else None)
    with pytest.raises(ValueError, match="cannot be confirmed"):
        pencil.lowest_load_factors(Small(k), -g, 3)

    def one_more(matrix, trusted=None):
        lu, below = original(matrix, trusted)
        return lu, below + (trusted is None)
    monkeypatch.setattr(pencil, "_symmetric_factor", one_more)
    with pytest.raises(ValueError, match="cannot be confirmed"):
        pencil.lowest_load_factors(Small(k), -g, 3)


def test_unsound_pivots_go_back_to_the_order_with_pivoting(pencils, monkeypatch):
    k, g, _ = pencils["eighth"]
    factor = pencil.lowest_load_factors(Small(k), -g, 3)[0]
    monkeypatch.setattr(pencil, "SOUND", 1e-30)
    used, original = [], pencil.splu
    monkeypatch.setattr(pencil, "splu", lambda a, **options: used.append(bool(options)) or original(a, **options))
    np.testing.assert_allclose(pencil.lowest_load_factors(Small(k), -g, 3)[0], factor, rtol=1e-9)
    assert False in used                                                            # the default order, with pivoting
