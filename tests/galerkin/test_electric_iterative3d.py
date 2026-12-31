# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``solve_steady_electric_3d(preconditioner=...)``: the iteration's answers, when the factorization decides, and what is untouched."""
import numpy as np
import pytest

from galerkin import Mesh3D, _spd_solve, box_mesh, electric3d
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.core.dissection import elimination_work
from galerkin.electric3d import solve_steady_electric_3d
from test_electric_floating_conductors3d import loose_conductor

NAMES = ("electric_potential", "electric_field", "current_density", "joule_power_density")


def solved(n=23, ratio=1e6, island=False, **more):
    """A cube of ``n`` elements an edge between 6 V and 1 V: a good conductor beside, or inside, a poor one."""
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    good = np.all(np.abs(centre - 0.5) < 1/6, axis=1) if island else centre[:, 2] < 0.5
    return solve_steady_electric_3d(mesh, electrical_conductivity=np.where(good, ratio, 1.0),
                                    prescribed_electric_potential={"x0": 6.0, "x1": 1.0}, **more)


def same_bits(one, other):
    return (all(getattr(one, name).tobytes() == getattr(other, name).tobytes() for name in NAMES)
            and dict(one.inward_current) == dict(other.inward_current))


def factorized(**more):
    """``solved`` by the factorization, whatever the default is."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(electric3d, "DEFAULT_PRECONDITIONER", None)
        return solved(**more)


@pytest.fixture(scope="module")
def direct():
    return factorized()


@pytest.mark.parametrize("preconditioner", ["diagonal", "amg"])
def test_the_iteration_gives_the_answer_of_the_factorization(direct, preconditioner):
    if preconditioner == "amg":
        pytest.importorskip("pyamg")
    result = solved(preconditioner=preconditioner)
    assert np.max(np.abs(result.electric_potential - direct.electric_potential)) <= 1e-9 * 5
    for tag, current in direct.inward_current.items():
        assert result.inward_current[tag] == pytest.approx(current, rel=1e-9, abs=0)
    path = result.solver_path
    assert path["preconditioner"] == preconditioner and path["iterations"] > 0 and not path["factorized"]
    assert direct.solver_path == {"preconditioner": None, "iterations": 0, "factorized": True}


def test_the_default_iterates_a_large_system_and_a_small_one_keeps_its_bits():
    default = solved()
    assert same_bits(default, solved(preconditioner="diagonal")) and default.solver_path["preconditioner"] == "diagonal"
    assert not default.solver_path["factorized"]
    small = factorized(n=6)
    assert same_bits(solved(n=6), small) and same_bits(solved(n=6, preconditioner="diagonal"), small)


def coiled(mesh):
    """The bar ``mesh`` in eight turns round z, so that the box around it is wide in every direction."""
    along, out, up = mesh.nodes.T
    angle = along*(16*np.pi/along.max())
    nodes = np.stack([(8.0 + out)*np.sin(angle), (8.0 + out)*np.cos(angle), up + 1.6*angle], axis=1)
    return Mesh3D(nodes, mesh.tets, tagged_faces=mesh.tagged_faces)


@pytest.mark.parametrize("cells, iterates", [((60, 40, 5), False), ((60, 40, 6), True), ((90, 14, 9), False), ((70, 14, 14), True), ((80, 80, 1), False)])
def test_the_work_of_the_factorization_decides_without_a_preconditioner(cells, iterates):
    """On both sides of the limit: 21 and 33, 20 and 43 multiplications for each entry, level and solve, and a sheet with 2."""
    mesh = box_mesh(*map(float, cells), *cells)
    problem = dict(electrical_conductivity=2.0, prescribed_electric_potential={"x0": 1.0, "x1": 0.0})
    path = solve_steady_electric_3d(mesh, **problem).solver_path
    assert (path["iterations"] > 0) == iterates and path["factorized"] != iterates
    if cells == (80, 80, 1):
        assert solve_steady_electric_3d(mesh, preconditioner="diagonal", **problem).solver_path["iterations"] > 0


def test_a_coiled_wire_and_a_folded_sheet_are_as_thin_as_they_are():
    straight = box_mesh(400.0, 5.0, 5.0, 400, 5, 5)
    coil = coiled(straight)
    assert np.ptp(coil.nodes, axis=0).min() > 20
    assert elimination_work(assemble_stiffness_3d(coil, 1.0)) == elimination_work(assemble_stiffness_3d(straight, 1.0))
    path = solve_steady_electric_3d(coil, electrical_conductivity=2.0, prescribed_electric_potential={"x0": 1.0, "x1": 0.0}).solver_path
    assert path == {"preconditioner": None, "iterations": 0, "factorized": True}
    block = box_mesh(60.0, 40.0, 40.0, 60, 40, 40)                          # and two sheets of it, joined along an edge
    centre = block.nodes[block.tets].mean(axis=1)
    used, tets = np.unique(block.tets[(centre[:, 0] < 3) | (centre[:, 2] < 3)], return_inverse=True)
    sheets = assemble_stiffness_3d(Mesh3D(block.nodes[used], tets.reshape(-1, 4)), 1.0)
    assert sheets.shape[0] > _spd_solve.ITERATIVE_ABOVE and not electric3d._iterates(sheets, np.ones(1), 2)


def test_currents_below_the_smallest_numbers_are_left_to_the_factorization():
    """The iteration took their rounding for a current 1.7 times too large; the factorization refuses."""
    mesh = box_mesh(1.0, 1.0, 1.0, 24, 24, 24)
    with pytest.raises(ValueError, match="normalized free residual"):
        solve_steady_electric_3d(mesh, electrical_conductivity=1e-20, prescribed_electric_potential={"x0": 1e-300, "x1": 0.0})


def test_every_terminal_away_from_the_reference_counts_as_a_solve():
    """The cube's factorization is worth the iterations of 9 solves, not those of 13."""
    mesh = box_mesh(1.0, 1.0, 1.0, 23, 23, 23)
    top = mesh.tagged_faces["z1"]
    column = (mesh.nodes[top].mean(axis=1)[:, 0]*23).astype(int)           # every other strip of one element is a terminal
    named = {f"t{k}": top[column == 2*k] for k in range(12)}
    rest = np.vstack([top[column % 2 != 0], *(faces for name, faces in mesh.tagged_faces.items() if name not in ("z0", "z1"))])
    many = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={**named, "z0": mesh.tagged_faces["z0"], "rest": rest})
    for count, factorized_at_once in ((8, False), (12, True)):
        volts = {"z0": 0.0, **{name: 1.0 + k for k, name in enumerate(list(named)[:count])}}
        path = solve_steady_electric_3d(many, electrical_conductivity=1.0, prescribed_electric_potential=volts).solver_path
        assert (path["iterations"] == 0) == factorized_at_once


def test_an_iteration_that_stops_early_is_corrected_until_it_is_accepted(direct, monkeypatch):
    """Conjugate gradients to 1e-6 only: accepted by the first correction, the potential would be wrong by 2e-8."""
    monkeypatch.setattr(_spd_solve.pcg, "__defaults__", (*_spd_solve.pcg.__defaults__[:-1], 1e-6))
    result = solved()
    assert result.solver_path["iterations"] and np.max(np.abs(result.electric_potential - direct.electric_potential)) <= 1e-11


def test_the_factorization_decides_when_the_iteration_does_not(direct, monkeypatch):
    """After an iteration that is not accepted, and after an accepted one that the power balance refuses."""
    iterated = electric3d._iterated
    monkeypatch.setattr(electric3d, "_iterated", lambda *a: [v * (1 + 1e-6 * np.sin(np.arange(len(v)))) for v in iterated(*a)])
    result = solved(preconditioner="diagonal")
    assert same_bits(result, direct) and result.solver_path["factorized"] and result.solver_path["iterations"] > 0
    monkeypatch.setattr(electric3d, "_iterated", iterated)
    monkeypatch.setattr(_spd_solve, "iteration_cap", lambda n: 3)
    result = solved(preconditioner="diagonal")
    assert same_bits(result, direct) and result.solver_path["factorized"]


def test_a_conductor_that_no_terminal_touches_is_corrected_with_the_iteration():
    pytest.importorskip("pyamg")
    direct, amg = factorized(n=24, ratio=1e8, island=True), solved(n=24, ratio=1e8, island=True, preconditioner="amg")
    assert not amg.solver_path["factorized"]
    for name in ("electric_potential", "current_density"):
        one, other = getattr(amg, name), getattr(direct, name)
        assert np.max(np.abs(one - other)) <= 1e-8 * np.max(np.abs(other))


def test_a_nearly_loose_conductor_is_left_to_the_factorization():
    """Refused until 2026-12-25; now both routes give the limit of an infinitely good conductor."""
    mesh = box_mesh(1.0, 1.0, 1.0, 24, 24, 24)
    potential, current = loose_conductor(mesh, np.all(np.abs(mesh.nodes[mesh.tets].mean(axis=1) - 0.5) < 1/6, axis=1))
    direct, iterated = factorized(n=24, ratio=1e16, island=True), solved(n=24, ratio=1e16, island=True)
    for result in (direct, iterated):
        assert result.solver_path["factorized"]
        assert np.max(np.abs(result.electric_potential - potential)) <= 1e-10
        assert result.inward_current["x0"] == pytest.approx(current, rel=1e-10, abs=0)
    assert np.max(np.abs(iterated.current_density - direct.current_density)) <= 1e-9 * np.max(np.abs(direct.current_density))


def test_what_is_refused_stays_refused():
    """A body that touches no terminal and no other body: any potential of it would do."""
    one, count = box_mesh(1.0, 1.0, 1.0, 23, 23, 23), 24**3
    mesh = Mesh3D(np.vstack([one.nodes, one.nodes + [2.0, 0.0, 0.0]]), np.vstack([one.tets, one.tets + count]),
                  tagged_faces={**one.tagged_faces, **{tag + "b": faces + count for tag, faces in one.tagged_faces.items()}})
    for preconditioner in (None, "diagonal"):
        with pytest.raises(ValueError, match="each connected mesh component needs a prescribed electric potential"):
            solve_steady_electric_3d(mesh, electrical_conductivity=1.0, prescribed_electric_potential={"x0": 6.0, "x1": 1.0},
                                     preconditioner=preconditioner)
    for value in ("ilu", 1, True):
        with pytest.raises(ValueError, match="preconditioner must be"):
            solved(n=2, preconditioner=value)


def test_the_newton_method_keeps_its_factorizations(monkeypatch):
    """Its steps are factorized, and its electric solves with them; the Picard iteration takes the default."""
    from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
    from galerkin.temperature_joule_heating import ConductivityModel
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 100)
    monkeypatch.setattr(electric3d, "_iterates", lambda *a: True)
    mesh = box_mesh(1.0, 1.0, 1.0, 6, 6, 6)
    ends = {int(i): 300.0 for i in np.flatnonzero((mesh.nodes[:, 0] == 0) | (mesh.nodes[:, 0] == 1))}
    law = ConductivityModel(lambda T: 1e3/(1 + .004*(T - 300.0)), (250.0, 500.0))
    results = {method: solve_steady_temperature_joule_heat_3d(
        mesh, electrical_conductivity=law, prescribed_electric_potential={"x0": 0.0, "x1": 1.0}, thermal_conductivity=2.0,
        prescribed_temperature=ends, initial_temperature=300.0, temperature_tolerance=1e-8, relative_tolerance=1e-10,
        iteration_limit=50, method=method) for method in ("picard", "newton")}
    assert results["newton"].electric.solver_path == {"preconditioner": None, "iterations": 0, "factorized": True}
    assert results["picard"].electric.solver_path["iterations"] > 0 and not results["picard"].electric.solver_path["factorized"]
    np.testing.assert_allclose(results["picard"].heat.temperature, results["newton"].heat.temperature, rtol=0, atol=1e-6)
