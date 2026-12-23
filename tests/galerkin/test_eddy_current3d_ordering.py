# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nested-dissection factor of the direct 3D eddy-current solve, where it is used, and its way back to SuperLU's
minimum-degree order (galerkin.eddy_current3d)."""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import eddy_current3d as ed
from galerkin.mesh3d import Mesh3D, box_mesh

WALLS = ("x0", "x1", "y0", "y1", "z0", "z1")
FIELDS = ("vector_potential", "electric_field", "magnetic_flux_density", "dissipated_power", "admittance")


def _solve(cells):
    """A copper bar from z0 to z1 in a box of side 1 m: a port column and a column driven by the walls' field."""
    box = box_mesh(1.0, 1.0, 1.0, cells, cells, cells)
    metal = (np.abs(box.nodes[box.tets].mean(axis=1)[:, :2] - 0.5) < 0.2).all(axis=1)
    mesh = Mesh3D(box.nodes, box.tets, regions=metal.astype(int), region_names=["air", "metal"],
                  tagged_faces=box.tagged_faces)
    ends = [np.asarray(mesh.tagged_faces[w]) for w in ("z0", "z1")]
    ends = [f[(np.abs(mesh.nodes[f].mean(axis=1)[:, :2] - 0.5) < 0.2).all(axis=1)] for f in ends]
    return ed.solve_eddy_current_3d(
        mesh, angular_frequency=300.0, electrical_conductivity=np.where(metal, 1e6, 0.0), flux_walls=WALLS,
        conductors=[ed.Conductor(["metal"], tuple(ends))],
        wall_vector_potential=lambda p: np.stack([-p[:, 1], p[:, 0], 0.0*p[:, 0]], axis=1))


def _watch(monkeypatch, fail=None):
    """Record the ordering of every factor; ``fail`` spoils the dissected one."""
    seen = []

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
    monkeypatch.setattr(ed.spla, "splu", factor)
    return seen


def _former(monkeypatch, cells):
    with monkeypatch.context() as patch:
        patch.setattr(ed, "_dissects", lambda matrix, points: False)
        return _solve(cells)


def test_a_large_solve_agrees_with_the_former_factor(monkeypatch):
    before = _former(monkeypatch, 10)
    seen = _watch(monkeypatch)
    result = _solve(10)
    assert "NATURAL" in seen
    difference = max(np.max(np.abs(getattr(result, a) - getattr(before, a)))/np.max(np.abs(getattr(before, a)))
                     for a in FIELDS)
    print(f"largest relative difference {difference:.1e}")
    assert difference <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_factor_goes_back_to_the_former_one(fail, monkeypatch):
    before = _former(monkeypatch, 10)
    seen = _watch(monkeypatch, fail)
    result = _solve(10)
    at = seen.index("NATURAL")
    assert seen[at + 1] == "MMD_AT_PLUS_A" and seen.count("NATURAL") == 1
    assert all(np.array_equal(getattr(result, a), getattr(before, a)) for a in FIELDS)


def test_a_small_mesh_keeps_the_former_factor(monkeypatch):
    seen = _watch(monkeypatch)
    _solve(8)
    assert "NATURAL" not in seen and "MMD_AT_PLUS_A" in seen
