# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nested-dissection factors of 3D elasticity, buckling, hyperelasticity, structural harmonics, transient sound and transient
heat (galerkin._elimination): where they are used, that the answers agree, and the way back to the former factors."""
import dataclasses

import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import _elasticity3d, _elimination, _thermal3d, acoustics3d, buckling3d, hyperelasticity3d, structural_harmonic3d
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import box_mesh
from galerkin.transient_heat3d import solve_transient_heat_3d


def _end(mesh, side, value=0.0, components=(0, 1, 2)):
    return {(int(i), c): value for i in np.flatnonzero(mesh.nodes[:, 0] == side) for c in components}


def _hyperelastic(cells):
    mesh = box_mesh(1.0, 0.9, 0.8, cells, cells, cells)
    return hyperelasticity3d.solve_neo_hookean_3d(
        mesh, youngs_modulus=1e6, poisson_ratio=0.4, load_steps=1,
        prescribed_displacement={**_end(mesh, 0.0), **_end(mesh, 1.0, 0.1, (0,))})


def _harmonic(cells):
    mesh = box_mesh(1.0, 0.9, 0.8, cells, cells, cells)
    return structural_harmonic3d.solve_structural_harmonic_3d(
        mesh, youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7800.0, prescribed_displacement=_end(mesh, 0.0),
        frequency=[0.0, 1500.0], body_force_density=(0.0, 0.0, -1e4), stiffness_proportional_damping_coefficient=1e-6)


def _sound(cells):
    mesh = box_mesh(1.0, 0.9, 0.8, cells, cells, cells)
    return acoustics3d.solve_acoustic_transient_3d(
        mesh, mass_density=1.2, speed_of_sound=343.0, time=np.linspace(0.0, 1e-3, 6),
        initial_acoustic_pressure=np.cos(np.pi*mesh.nodes[:, 0]))


def _heat(cells):
    mesh = box_mesh(1.0, 0.9, 0.8, cells, cells, cells)
    return solve_transient_heat_3d(
        mesh, thermal_conductivity=2.0, volumetric_heat_capacity=1.0, time=[0.0, 0.01, 0.02, 0.05],
        initial_temperature=np.full(mesh.num_nodes, 300.0), heat_source_density=1e3,
        prescribed_temperature={int(i): 300.0 for i in np.flatnonzero(mesh.nodes[:, 0] == 0.0)})


def _static(cells):
    mesh = box_mesh(1.0, 0.9, 0.8, cells, cells, cells)
    return solve_elasticity_3d(mesh, youngs_modulus=2e11, poisson_ratio=0.3, prescribed_displacement=_end(mesh, 0.0),
                               body_force_density=(0.0, 0.0, -1e4))


def _buckling(cells):
    """The static solve of the prestress keeps its former factor, so that the eigensolve's is watched alone."""
    mesh = box_mesh(1.0, 0.9, 0.8, cells, cells, cells)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(_elasticity3d, "DISSECTION_COUPLINGS", np.inf)
        return buckling3d.solve_linear_buckling_3d(
            mesh, youngs_modulus=2e11, poisson_ratio=0.3, mode_count=2, prescribed_displacement=_end(mesh, 0.0),
            traction={"x1": (-1e6, 0.0, 0.0)})


#: solve, the module that factors and the name it uses, large and small cells per side, factors, the former ordering
CASES = {"static": (_static, _elasticity3d, "_scipy_splu", 10, 6, 1, "MMD_AT_PLUS_A"),
         "buckling": (_buckling, buckling3d, "splu", 10, 6, 1, "default"),
         "hyperelastic": (_hyperelastic, hyperelasticity3d, "splu", 10, 6, None, "default"),
         "harmonic": (_harmonic, structural_harmonic3d, "splu", 9, 6, 2, "default"),
         "sound": (_sound, acoustics3d, "splu", 17, 9, 1, "default"),
         "heat": (_heat, _thermal3d, "_scipy_splu", 23, 9, 2, "MMD_AT_PLUS_A")}


def _watch(monkeypatch, module, name, fail=None):
    """Record the ordering of every factor and every order made; ``fail`` spoils the dissected factor."""
    seen, dissection = [], _elimination.nested_dissection

    class Wrong:
        def __init__(self, lu):
            self.lu, self.U, self.shape, self.nnz = lu, lu.U, lu.shape, lu.nnz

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
    monkeypatch.setattr(module, name, factor)
    monkeypatch.setattr(_elimination, "nested_dissection", order)
    return seen


def _former(monkeypatch, solve, cells):
    with monkeypatch.context() as patch:
        patch.setattr(_elimination.Elimination, "__call__", lambda self, factor, matrix: None)
        return solve(cells)


def _arrays(result):
    named = ((f.name, getattr(result, f.name)) for f in dataclasses.fields(result))
    return {name: value for name, value in named if isinstance(value, np.ndarray) and value.dtype.kind in "fc"}


@pytest.mark.parametrize("name", CASES)
def test_a_large_solve_agrees_with_the_former_factor_and_orders_once(name, monkeypatch):
    solve, module, attribute, large, _small, factors, _ordering = CASES[name]
    before = _former(monkeypatch, solve, large)
    seen = _watch(monkeypatch, module, attribute)
    result = solve(large)
    assert seen[0] == "order" and set(seen[1:]) == {"NATURAL"} and len(seen) == 1 + (factors or len(seen) - 1)
    after, worst = _arrays(result), {}
    for key, old in _arrays(before).items():
        if key not in ("residual_force", "relative_residual", "residual_heat_rate"):            # rounding alone
            worst[key] = float(np.max(np.abs(after[key] - old))/max(np.max(np.abs(old)), 1e-300))
    print(name, {k: f"{v:.1e}" for k, v in sorted(worst.items(), key=lambda z: -z[1])[:3]})
    assert max(worst.values()) <= 1e-10
    if name == "hyperelastic":
        assert [len(h) for h in result.residual_history] == [len(h) for h in before.residual_history]


@pytest.mark.parametrize("name", CASES)
@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_factor_goes_back_to_the_former_one(name, fail, monkeypatch):
    solve, module, attribute, large, _small, _factors, ordering = CASES[name]
    before = _former(monkeypatch, solve, large)
    seen = _watch(monkeypatch, module, attribute, fail)
    after = _arrays(solve(large))
    assert seen[0] == "order" and seen[1:] == ["NATURAL", ordering]*(len(seen)//2)
    assert all(np.array_equal(after[key], old) for key, old in _arrays(before).items())


@pytest.mark.parametrize("name", CASES)
def test_a_small_mesh_keeps_the_former_factor(name, monkeypatch):
    solve, module, attribute, _large, small, _factors, ordering = CASES[name]
    seen = _watch(monkeypatch, module, attribute)
    solve(small)
    assert set(seen) == {ordering}
