# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nested-dissection factor of the 3D piezoelectric solves, where it is used, and its way back to SuperLU's
minimum-degree order with partial pivoting (galerkin.piezoelectric3d)."""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

import piezoelectric3d_cases as cases
from galerkin import piezoelectric3d as pz
from galerkin.mesh3d import box_mesh

FIELDS = ("displacement", "electric_potential", "reaction_force")
CLAMP = {"x0": (0.0, 0.0, 0.0)}


def _inputs(floating=False, **more):
    c, e, k = cases.pzt4()
    return dict(elasticity_tensor=c, piezoelectric_stress_coefficient=e, relative_permittivity=k,
                electrodes={"bottom": ("z0", 0.0), "top": ("z1", None if floating else 1.0)},
                prescribed_displacement=CLAMP, **more)


def _static(cells, order=1, floating=False):
    load = {"traction": {"x1": (0.0, 0.0, 1e3)}} if floating else {}
    return pz.solve_piezoelectric_3d(box_mesh(0.01, 0.01, 0.01, cells, cells, cells), element_order=order,
                                     **_inputs(floating, **load))


def _harmonic(cells, **losses):
    return pz.solve_piezoelectric_harmonic_3d(box_mesh(0.01, 0.01, 0.01, cells, cells, cells),
                                              mass_density=cases.DENSITY, frequency=[1e3, 1.1e5, 2.6e5],
                                              **_inputs(), **losses)


def _modes(cells):
    options = _inputs()
    options["electrodes"] = {"bottom": ("z0", 0.0), "top": ("z1", None)}
    return pz.solve_piezoelectric_modes_3d(box_mesh(0.01, 0.009, 0.008, cells, cells, cells),
                                           mass_density=cases.DENSITY, mode_count=4, **options)


def _watch(monkeypatch, fail=None):
    """Record the ordering of every factor and every order made; ``fail`` spoils the dissected factor."""
    seen, dissection = [], pz.nested_dissection

    class Wrong:
        def __init__(self, lu):
            self.lu, self.U = lu, lu.U

        def solve(self, b, trans="N"):
            return self.lu.solve(b, trans=trans)*(1 + 1e-6)

    def factor(matrix, **options):
        seen.append(options["permc_spec"])
        if seen[-1] == "NATURAL" and fail == "zero pivot":
            raise RuntimeError("Factor is exactly singular")
        lu = splu(matrix, **options)
        return Wrong(lu) if seen[-1] == "NATURAL" and fail == "residual" else lu

    def order(*args):
        seen.append("order")
        return dissection(*args)
    monkeypatch.setattr(pz, "splu", factor)
    monkeypatch.setattr(pz, "nested_dissection", order)
    return seen


def _former(monkeypatch, solve, *args, **options):
    with monkeypatch.context() as patch:
        patch.setattr(pz, "_dissects", lambda matrix, points: False)
        return solve(*args, **options)


def _difference(new, old, names):
    return max(np.max(np.abs(getattr(new, a) - getattr(old, a)))/np.max(np.abs(getattr(old, a))) for a in names)


@pytest.mark.parametrize("arguments", [(8, 1), (4, 2), (8, 1, True)])
def test_a_static_solve_agrees_with_the_former_factor(arguments, monkeypatch):
    before = _former(monkeypatch, _static, *arguments)
    seen = _watch(monkeypatch)
    result = _static(*arguments)
    assert seen == ["order", "NATURAL"]
    difference = _difference(result, before, FIELDS)
    print(f"{arguments}: largest relative difference {difference:.1e}")
    assert difference <= 1e-10


@pytest.mark.parametrize("losses", [{}, {"mechanical_loss_factor": 0.01, "loss_tangent": 0.02}])
def test_a_harmonic_solve_agrees_and_orders_once(losses, monkeypatch):
    before = _former(monkeypatch, _harmonic, 8, **losses)
    seen = _watch(monkeypatch)
    result = _harmonic(8, **losses)
    assert seen == ["order"] + ["NATURAL"]*3
    difference = _difference(result, before, FIELDS)
    print(f"{losses}: largest relative difference {difference:.1e}")
    assert difference <= 1e-10


def test_the_modes_agree(monkeypatch):
    before = _former(monkeypatch, _modes, 9)
    seen = _watch(monkeypatch)
    result = _modes(9)
    assert seen == ["MMD_AT_PLUS_A", "order", "NATURAL"]                      # the smaller potential block comes first
    assert np.max(np.abs(result.frequency/before.frequency - 1)) <= 1e-10
    assert np.max(result.relative_residual) <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_factor_goes_back_to_the_former_one(fail, monkeypatch):
    before = _former(monkeypatch, _static, 8)
    seen = _watch(monkeypatch, fail)
    result = _static(8)
    assert seen == ["order", "NATURAL", "MMD_AT_PLUS_A"]
    assert all(np.array_equal(getattr(result, a), getattr(before, a)) for a in FIELDS)


def test_a_small_mesh_keeps_the_former_factor(monkeypatch):
    seen = _watch(monkeypatch)
    _static(6)
    assert seen == ["MMD_AT_PLUS_A"]
