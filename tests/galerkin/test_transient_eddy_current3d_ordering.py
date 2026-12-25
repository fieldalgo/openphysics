# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nested-dissection factor of the 3D transient eddy-current step matrices, where it is used, and its way back
to SuperLU's minimum-degree order with partial pivoting (galerkin.transient_eddy_current3d)."""
import numpy as np
import pytest
from scipy.sparse.linalg import splu

from galerkin import transient_eddy_current3d as te
from galerkin.eddy_current3d import Conductor
from galerkin.magnetostatics import FrohlichBH
from galerkin.mesh3d import Mesh3D, box_mesh

WALLS = ("x0", "x1", "y0", "y1", "z0", "z1")
FIELDS = ("vector_potential", "magnetic_flux_density", "electric_field", "joule_power", "magnetic_energy")


def _wall(points, t):
    return 50.0*t*np.stack([-points[:, 1], points[:, 0], 0.0*points[:, 0]], axis=1)


def _solve(cells, *, half=0.2, through=False, **options):
    """A copper block (or a bar from z0 to z1) in an air box of side 1 m, driven by its walls' field."""
    box = box_mesh(1.0, 1.0, 1.0, cells, cells, cells)
    offset = np.abs(box.nodes[box.tets].mean(axis=1) - 0.5)
    metal = (offset[:, :2] < half).all(axis=1) & (through | (offset[:, 2] < half))
    mesh = Mesh3D(box.nodes, box.tets, regions=metal.astype(int), region_names=["air", "metal"],
                  tagged_faces=box.tagged_faces)
    if through:
        ends = [np.asarray(mesh.tagged_faces[w]) for w in ("z0", "z1")]
        ends = [f[(np.abs(mesh.nodes[f].mean(axis=1)[:, :2] - 0.5) < half).all(axis=1)] for f in ends]
        options.update(conductors=[Conductor(["metal"], tuple(ends))])
    else:
        options.setdefault("wall_vector_potential", _wall)
    return te.solve_transient_eddy_current_3d(mesh, time=np.linspace(0.0, 0.02, 4), flux_walls=WALLS,
                                              electrical_conductivity=np.where(metal, 1e6, 0.0), **options)


def _watch(monkeypatch, fail=None):
    """Record the ordering of every factor and every order made; ``fail`` spoils the dissected factor."""
    seen, dissection = [], te.nested_dissection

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
    monkeypatch.setattr(te, "splu", factor)
    monkeypatch.setattr(te, "nested_dissection", order)
    return seen


def _former(monkeypatch, *args, **options):
    with monkeypatch.context() as patch:
        patch.setattr(te, "_dissects", lambda matrix, points: False)
        return _solve(*args, **options)


def _difference(new, old):
    return max(np.max(np.abs(getattr(new, a) - getattr(old, a)))/np.max(np.abs(getattr(old, a))) for a in FIELDS)


def test_a_large_solve_agrees_with_the_former_factor_and_orders_once(monkeypatch):
    before = _former(monkeypatch, 10)
    seen = _watch(monkeypatch)
    result = _solve(10)
    assert seen == ["order", "NATURAL"]                                       # BDF2's, which serves the backward-Euler step too
    difference = _difference(result, before)
    print(f"linear: largest relative difference {difference:.1e}")
    assert difference <= 1e-10


def test_saturable_iron_agrees_and_orders_once(monkeypatch):
    options = dict(magnetic_material={"metal": FrohlichBH(initial_relative_permeability=1000.0,
                                                          saturation_flux_density=2.0)})
    before = _former(monkeypatch, 10, **options)
    seen = _watch(monkeypatch)
    result = _solve(10, **options)
    assert seen[0] == "order" and set(seen[1:]) == {"NATURAL"} and len(seen) > 4
    assert np.array_equal(result.newton_iterations, before.newton_iterations)
    assert np.array_equal(result.newton_stop, before.newton_stop)
    difference = _difference(result, before)
    print(f"saturable: largest relative difference {difference:.1e}")
    assert difference <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_factor_goes_back_to_the_former_one(fail, monkeypatch):
    monkeypatch.setattr(te, "STEPS_WITHOUT_FACTOR", 0)                        # bit for bit only with a factor for each step
    before = _former(monkeypatch, 10)
    seen = _watch(monkeypatch, fail)
    result = _solve(10)
    assert seen == ["order"] + ["NATURAL", "MMD_AT_PLUS_A"]*2
    assert all(np.array_equal(getattr(result, a), getattr(before, a)) for a in FIELDS)


@pytest.mark.parametrize("steps", [1, 2])
def test_first_steps_with_the_factor_of_bdf2(steps, monkeypatch):
    """As accurate as with a factor of their own, for the time of some solves."""
    with monkeypatch.context() as patch:
        patch.setattr(te, "STEPS_WITHOUT_FACTOR", 0)
        seen = _watch(patch)
        before = _solve(10, backward_euler_steps=steps)
        assert seen == ["order", "NATURAL", "NATURAL"]
    result = _solve(10, backward_euler_steps=steps)
    assert _difference(result, before) <= 1e-12
    free = np.setdiff1d(result.gauge.cotree_edges, result.gauge.wall_edges)
    matrix = (result.stiffness + result.conductance/(result.time[1] - result.time[0])).tocsr()[free]
    left = [np.linalg.norm(matrix @ r.vector_potential[1])/np.linalg.norm(abs(matrix) @ np.abs(r.vector_potential[1]))
            for r in (result, before)]
    assert left[0] <= 2*left[1]


def test_first_steps_that_the_iteration_does_not_solve_get_their_factor(monkeypatch):
    before = _solve(10)
    seen = _watch(monkeypatch)
    monkeypatch.setattr(te, "cg", lambda matrix, b, **options: (0.9*b, 0))
    result = _solve(10)
    assert seen == ["order"] + ["NATURAL"]*3                                  # BDF2's is released for it, and made again
    assert _difference(result, before) <= 1e-12


def test_more_than_two_first_steps_get_their_factor(monkeypatch):
    seen = _watch(monkeypatch)
    _solve(10, backward_euler_steps=3)
    assert seen == ["order", "NATURAL"]                                       # all steps are backward Euler here
    seen.clear()
    monkeypatch.setattr(te, "STEPS_WITHOUT_FACTOR", 1)
    _solve(10, backward_euler_steps=2)
    assert seen == ["order", "NATURAL", "NATURAL"]


def test_circuit_rows_and_small_meshes_keep_the_former_factor(monkeypatch):
    seen = _watch(monkeypatch)
    _solve(10, through=True, conductor_current={0: 1.0})                      # its voltage borders the matrix
    _solve(8)
    assert seen == ["MMD_AT_PLUS_A"]*4
    _solve(10, through=True, conductor_voltage={0: 1.0})                      # known voltage: symmetric
    assert seen[4:] == ["order", "NATURAL"]


def test_a_step_starts_with_the_last_factor_of_the_step_before(monkeypatch):
    """Saturable iron: the first tangent of a step is the last one of the step before (from the third step on with
    BDF2, whose coefficient differs from the first step's), and reusing its factor changes no bit."""
    options = dict(magnetic_material={"metal": FrohlichBH(initial_relative_permeability=1000.0,
                                                          saturation_flux_density=2.0)})
    seen = _watch(monkeypatch)
    result = _solve(6, **options)
    reused, _ = len(seen), seen.clear()
    monkeypatch.setattr(te, "_same", lambda a, b: False)
    before = _solve(6, **options)
    assert len(seen) == reused + 1                                            # three steps: the third one reuses
    assert np.sum(result.newton_iterations) == len(seen)
    for name in FIELDS + ("newton_iterations", "newton_stop"):
        assert np.array_equal(getattr(result, name), getattr(before, name)), name
