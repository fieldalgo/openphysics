# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The nested-dissection factor of the 3D transient eddy-current step matrices, with and without circuit rows, where it
is used, and its way back to SuperLU's minimum-degree order with partial pivoting (galerkin.transient_eddy_current3d)."""
import numpy as np
import pytest
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

from galerkin import transient_eddy_current3d as te
from galerkin.eddy_current3d import Conductor, StrandedCoil
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import Mesh3D, box_mesh

WALLS = ("x0", "x1", "y0", "y1", "z0", "z1")
FIELDS = ("vector_potential", "magnetic_flux_density", "electric_field", "joule_power", "magnetic_energy")
CIRCUIT = ("conductor_voltage", "conductor_current", "coil_voltage", "coil_current")


def _wall(points, t):
    return 50.0*t*np.stack([-points[:, 1], points[:, 0], 0.0*points[:, 0]], axis=1)


def _turns(points):
    """The curl of this is a current of 1 A around the z axis between 0.35 m and 0.5 m from the centre."""
    offset = np.abs(points - 0.5)
    inside = np.clip((0.5 - offset[:, :2].max(axis=1))/0.15, 0.0, 1.0)*np.clip((0.5 - offset[:, 2])/0.15, 0.0, 1.0)
    return np.stack([0.0*inside, 0.0*inside, inside], axis=1)


def _solve(cells, *, half=0.2, through=False, coil=False, **options):
    """A copper block (or a bar from z0 to z1) in an air box of side 1 m, driven by its walls' field or its circuit.
    coil: the resistance (ohm) of a stranded coil around the block, which takes the walls' place."""
    box = box_mesh(1.0, 1.0, 1.0, cells, cells, cells)
    offset = np.abs(box.nodes[box.tets].mean(axis=1) - 0.5)
    metal = (offset[:, :2] < half).all(axis=1) & (through | (offset[:, 2] < half))
    mesh = Mesh3D(box.nodes, box.tets, regions=metal.astype(int), region_names=["air", "metal"],
                  tagged_faces=box.tagged_faces)
    if through:
        ends = [np.asarray(mesh.tagged_faces[w]) for w in ("z0", "z1")]
        ends = [f[(np.abs(mesh.nodes[f].mean(axis=1)[:, :2] - 0.5) < half).all(axis=1)] for f in ends]
        options.update(conductors=[Conductor(["metal"], tuple(ends))])
    elif coil:
        options.update(stranded_coils=[StrandedCoil(curl_current_density(mesh, _turns), coil)])
    else:
        options.setdefault("wall_vector_potential", _wall)
    return te.solve_transient_eddy_current_3d(mesh, time=np.linspace(0.0, 0.02, 4), flux_walls=WALLS,
                                              electrical_conductivity=np.where(metal, 1e6, 0.0), **options)


def _watch(monkeypatch, fail=None):
    """Record every order made and every factor: its ordering, or "pivoting" without the symmetric mode; ``fail`` spoils
    the factors in the symmetric mode."""
    seen, dissection = [], te.nested_dissection

    class Wrong:
        def __init__(self, lu):
            self.lu, self.U = lu, lu.U

        def solve(self, b, trans="N"):
            return self.lu.solve(b, trans=trans)*(1 + 1e-6)

    def factor(matrix, **options):
        diagonal = options.get("options", {}).get("SymmetricMode", False)
        seen.append(options["permc_spec"] if diagonal else "pivoting")
        if diagonal and fail == "zero pivot":
            raise RuntimeError("Factor is exactly singular")
        lu = splu(matrix, **options)
        return Wrong(lu) if diagonal and fail == "residual" else lu

    def order(*args):
        seen.append("order")
        return dissection(*args)
    monkeypatch.setattr(te, "splu", factor)
    monkeypatch.setattr(te, "nested_dissection", order)
    return seen


def _former(monkeypatch, *args, **options):
    """The solve with partial pivoting throughout."""
    with monkeypatch.context() as patch:
        patch.setattr(te, "_dissects", lambda *args: False)
        return _solve(*args, **options)


def _difference(new, old, names=FIELDS):
    return max(np.max(np.abs(getattr(new, a) - getattr(old, a)))/np.max(np.abs(getattr(old, a)))
               if np.any(getattr(old, a)) else np.max(np.abs(getattr(new, a)), initial=0.0) for a in names)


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
    assert seen == ["order"] + ["NATURAL", "pivoting"]*2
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


CIRCUITS = {"conductor": dict(through=True, conductor_current={0: 1.0}),
            "coil": dict(coil=1e-6, coil_voltage={0: 1e-3})}


@pytest.mark.parametrize("saturable", [False, True])
@pytest.mark.parametrize("drive", ["conductor", "coil"])
def test_a_large_solve_with_a_circuit_agrees_with_the_former_factor(drive, saturable, monkeypatch):
    """A conductor's unknown voltage or a coil's unknown current borders the matrix; it is eliminated last."""
    options = dict(CIRCUITS[drive])
    if saturable:
        options["magnetic_material"] = {"metal": FrohlichBH(initial_relative_permeability=1000.0,
                                                            saturation_flux_density=2.0)}
    before = _former(monkeypatch, 10, **options)
    seen = _watch(monkeypatch)
    monkeypatch.setattr(te, "CIRCUIT_UNKNOWNS", 0)
    result = _solve(10, **options)
    assert seen[0] == "order" and set(seen[1:]) == {"NATURAL"}
    assert np.array_equal(result.newton_iterations, before.newton_iterations)
    assert np.array_equal(result.newton_stop, before.newton_stop)
    difference = _difference(result, before, FIELDS + CIRCUIT)
    print(f"{drive}: largest relative difference {difference:.1e}")
    assert difference <= 1e-10


@pytest.mark.parametrize("fail", ["zero pivot", "residual"])
def test_a_failed_circuit_factor_goes_back_to_the_former_one(fail, monkeypatch):
    before = _former(monkeypatch, 10, **CIRCUITS["coil"])
    seen = _watch(monkeypatch, fail)
    monkeypatch.setattr(te, "CIRCUIT_UNKNOWNS", 0)
    result = _solve(10, **CIRCUITS["coil"])
    assert seen == ["order"] + ["NATURAL", "pivoting"]*2
    assert all(np.array_equal(getattr(result, a), getattr(before, a)) for a in FIELDS + CIRCUIT)


def test_small_meshes_and_plates_with_a_circuit_keep_the_former_factor(monkeypatch):
    seen = _watch(monkeypatch)
    _solve(8)
    for options in (CIRCUITS["conductor"], CIRCUITS["coil"]):
        _solve(10, **options)
    assert seen == ["pivoting"]*6
    _solve(10, through=True, conductor_voltage={0: 1.0})                      # known voltage: symmetric
    assert seen[6:] == ["order", "NATURAL"]
    for size, layers, dissected in ((12000, 20, True), (11999, 20, False), (12000, 19.9, False)):
        monkeypatch.setattr(te, "cross_section", lambda matrix, points, layers=layers: (layers, 10500))
        assert te._dissects(csc_matrix((size, size)), None, circuit=True) == dissected
        assert te._dissects(csc_matrix((size, size)), None)


@pytest.mark.parametrize("resistance", [1e-6, 1.0, 1e6])
def test_a_coil_keeps_the_circuit_factor_whatever_its_resistance(resistance, monkeypatch):
    """The circuit rows' scales follow a resistance far above the coil's coupling as well as one far below an edge's entry."""
    seen = _watch(monkeypatch)
    monkeypatch.setattr(te, "CIRCUIT_UNKNOWNS", 0)
    _solve(10, coil=resistance, coil_voltage={0: 1.0})
    assert seen == ["order", "NATURAL", "NATURAL"]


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
