# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nested-dissection factor of the 3D magnetostatic cotree block, in the NumPy solve and in the solve that carries
the derivatives, where it is used, and its way back to the former factors (galerkin.magnetostatics3d)."""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import _magnetostatics3d_common as common
from galerkin import magnetostatics3d as ms
from galerkin.core import solve as core_solve
from galerkin.core.sparse import CooMatrix
from galerkin.magnetostatics import FrohlichBH
from galerkin.mesh3d import Mesh3D, box_mesh

FIELDS = ("vector_potential", "magnetic_flux_density", "magnetic_energy")
IRON = {"iron": FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=2.0)}


def _case(cells):
    """An iron block in an air box of side 1 m in a uniform field of 1 T held by the walls: mesh and arguments."""
    box = box_mesh(1.0, 1.0, 1.0, cells, cells, cells)
    iron = (np.abs(box.nodes[box.tets].mean(axis=1) - 0.5) < 0.2).all(axis=1)
    mesh = Mesh3D(box.nodes, box.tets, regions=iron.astype(int), region_names=["air", "iron"],
                  tagged_faces=box.tagged_faces)
    return mesh, iron, dict(current_density=np.zeros((len(mesh.tets), 3)),
                            flux_walls=("x0", "x1", "y0", "y1", "z0", "z1"))


def _wall(points):
    return 0.5*np.stack([-points[:, 1], points[:, 0], 0.0*points[:, 0]], axis=1)


def _solve(cells, **options):
    mesh, iron, arguments = _case(cells)
    if "magnetic_material" not in options:
        options["relative_permeability"] = np.where(iron, 50.0, 1.0)
    return ms.solve_magnetostatics_3d(mesh, wall_vector_potential=_wall, **arguments, **options)


def _watch(monkeypatch, fail=None):
    """Record the ordering of every factor and every order made; ``fail`` spoils the dissected factor."""
    seen, dissection = [], common.nested_dissection

    class Wrong:
        def __init__(self, lu):
            self.lu, self.U, self.shape = lu, lu.U, lu.shape

        def solve(self, b, trans="N"):
            return self.lu.solve(b, trans=trans)*(1 + 1e-6)

    def factor(matrix, **options):
        seen.append(options.get("permc_spec", "default"))
        if seen[-1] == "NATURAL" and fail == "zero pivot":
            raise RuntimeError("Factor is exactly singular")
        lu = splu(matrix, **options)
        return Wrong(lu) if seen[-1] == "NATURAL" and fail == "residual" else lu

    def order(*args):
        seen.append("order")
        return dissection(*args)
    monkeypatch.setattr(ms.spla, "splu", factor)
    monkeypatch.setattr(core_solve, "splu", factor)
    monkeypatch.setattr(common, "nested_dissection", order)
    return seen


def _former(monkeypatch, call):
    with monkeypatch.context() as patch:
        patch.setattr(common, "elimination_order", lambda matrix, points: None)
        return call()


def _difference(new, old):
    return max(np.max(np.abs(getattr(new, a) - getattr(old, a)))/np.max(np.abs(getattr(old, a))) for a in FIELDS)


def test_a_large_solve_agrees_with_the_former_factor(monkeypatch):
    before = _former(monkeypatch, lambda: _solve(11))
    seen = _watch(monkeypatch)
    difference = _difference(_solve(11), before)
    assert seen == ["order", "NATURAL"]
    print(f"linear: largest relative difference {difference:.1e}")
    assert difference <= 1e-10


def test_saturable_iron_agrees_and_orders_once(monkeypatch):
    before = _former(monkeypatch, lambda: _solve(11, magnetic_material=IRON))
    seen = _watch(monkeypatch)
    result = _solve(11, magnetic_material=IRON)
    assert seen[0] == "order" and set(seen[1:]) == {"NATURAL"} and len(seen) > 3
    assert len(result.newton_history) == len(before.newton_history)
    difference = _difference(result, before)
    print(f"saturable: largest relative difference {difference:.1e}")
    assert difference <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_factor_goes_back_to_the_former_one(fail, monkeypatch):
    before = _former(monkeypatch, lambda: _solve(11))
    seen = _watch(monkeypatch, fail)
    result = _solve(11)
    assert seen == ["order", "NATURAL", "MMD_AT_PLUS_A"]
    assert all(np.array_equal(getattr(result, a), getattr(before, a)) for a in FIELDS)


def test_a_small_mesh_keeps_the_former_factor(monkeypatch):
    seen = _watch(monkeypatch)
    _solve(6)
    assert seen == ["MMD_AT_PLUS_A"]


def _gradient(name, cells):
    """dW/d(mu_iron, mu_air, B0) of the block in the library ``name``."""
    mesh, iron, arguments = _case(cells)
    if name == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        xp, inputs = jax.numpy, jax.numpy.array([50.0, 1.0, 1.0])
    else:
        xp = pytest.importorskip("torch")
        inputs = xp.tensor([50.0, 1.0, 1.0], dtype=xp.float64, requires_grad=True)
    mask = xp.asarray(iron)

    def energy(p):
        return ms.solve_magnetostatics_3d(mesh, relative_permeability=xp.where(mask, p[0], p[1]),
                                          wall_vector_potential=lambda x: p[2]*xp.asarray(_wall(x)),
                                          **arguments).magnetic_energy
    if name == "jax":
        return np.asarray(jax.grad(energy)(inputs))
    energy(inputs).backward()
    return inputs.grad.numpy().copy()


@pytest.mark.parametrize("name", ["jax", "torch"])
def test_the_derivatives_agree_and_use_the_order_in_both_passes(name, monkeypatch):
    before = _former(monkeypatch, lambda: _gradient(name, 11))
    seen = _watch(monkeypatch)
    after = _gradient(name, 11)
    # the NumPy solve, then the live solve and its adjoint; JAX may evaluate its callback more than once
    assert seen[:4] == ["order", "NATURAL", "order", "NATURAL"] and set(seen[4:]) == {"NATURAL"}
    difference = np.max(np.abs(after - before))/np.max(np.abs(before))
    print(f"{name}: largest relative difference of the derivatives {difference:.1e}")
    assert difference <= 1e-10


@pytest.mark.parametrize("name", ["jax", "torch"])
def test_the_derivatives_go_back_to_the_former_factor(name, monkeypatch):
    before = _former(monkeypatch, lambda: _gradient(name, 11))
    seen = _watch(monkeypatch, "residual")
    assert np.array_equal(_gradient(name, 11), before)
    assert seen[:3] == ["order", "NATURAL", "MMD_AT_PLUS_A"] and seen[3:6] == ["order", "NATURAL", "default"]


@pytest.mark.parametrize("columns", [None, 3])
def test_core_solve_in_a_given_order(columns):
    """A symmetric matrix in any order of its unknowns: the values of the default solve."""
    n, rng = 40, np.random.default_rng(3)
    line = np.arange(n - 1)
    rows, cols = np.r_[np.arange(n), line, line + 1], np.r_[np.arange(n), line + 1, line]
    A = CooMatrix(rows, cols, np.r_[np.full(n, 2.5), np.full(2*n - 2, -1.0)], (n, n))
    b = rng.standard_normal(n if columns is None else (n, columns))
    np.testing.assert_allclose(core_solve.solve(A, b, rng.permutation(n)), core_solve.solve(A, b), rtol=1e-13)
