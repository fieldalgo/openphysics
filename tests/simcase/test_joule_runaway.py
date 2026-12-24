# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-RUNAWAY`` of the steady Joule documents (docs/packages/simcase/electric_joule.md, "No steady state").

A bar between two cold ends whose resistivity falls as rho0 (1 - a theta) carries V = 2 (k rho0 / a)^(1/2) tanh(m L / 2) at the current
density J = m (k / (rho0 a))^(1/2): no voltage above 2 (k rho0 / a)^(1/2) has a steady state."""
import copy
import json
import math

import numpy as np
import pytest

from galerkin.temperature_joule_heating import JouleConvergenceError
from simcase import Document, joule_runaway, run
from simcase.cli import main

LENGTH, WIDTH, SIGMA, KAPPA, FALL = 0.1, 0.02, 1e5, 50.0, 0.002
LARGEST = 2 * math.sqrt(KAPPA / (SIGMA * FALL))
CODE = "W-THERMAL-RUNAWAY"


def law(coefficient, high):
    return {"model": "linear_resistivity", "reference_conductivity": f"{SIGMA!r} S/m", "reference_temperature": "300 K",
            "resistivity_temperature_coefficient": f"{coefficient!r} 1/K", "valid": {"temperature": ["250 K", f"{high!r} K"]}}


def bar(count, share, across=False, coefficient=-FALL, high=799.0, **iteration):
    """``share`` of the largest voltage; ``across``: the sides are cold instead of the ends."""
    cold = ("bottom", "top") if across else ("left", "right")
    return {"openphysics": "0.3", "name": "bar", "materials": {}, "study": {"type": "single"},
            "physics": {"bar": {
                "type": "joule.temperature2d", "electrical_conductivity": law(coefficient, high),
                "thermal_conductivity": f"{KAPPA!r} W/(m K)", "initial_temperature": "300 K",
                "prescribed_electric_potential": {"left": f"{share * LARGEST!r} V", "right": "0 V"},
                "prescribed_temperature": {side: "300 K" for side in cold},
                "iteration": {"temperature_tolerance": "1e-6 K", "method": "newton", **iteration}}},
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": LENGTH, "ymin": 0, "ymax": WIDTH}},
            "mesh": {"subdivision_count": [5, count] if across else [count, 2]}, "results": {"save_fields": False, "plots": False}}


def told(document):
    result = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == CODE]


def test_a_voltage_without_a_steady_state_is_told():
    """One element between the cold ends answers 3 % above the largest voltage of the closed form, and two between cold sides
    answer where a mesh of 24 finds nothing."""
    for document in (bar(1, 1.03), bar(2, 4.5, across=True)):
        _result, notes = told(document)
        assert len(notes) == 1 and notes[0].path == "physics.bar.prescribed_electric_potential"
        assert "probably has no steady state" in notes[0].message
    for document in (bar(24, 1.03), bar(24, 4.5, across=True)):
        with pytest.raises(JouleConvergenceError):
            told(document)


def test_a_conductivity_that_ends_below_the_temperature_is_named():
    """One element between two cold sides knows no rise at all; a mesh of 24 has 173 K. A conductivity given up to 60 K above the
    sides is the reason that is told, not the voltage; given further, there is a steady state."""
    assert float(told(bar(24, 3.5, across=True))[0].fields["temperature"].max()) == pytest.approx(472.7, abs=1.0)
    notes = told(bar(1, 3.5, across=True, high=360.0, method="picard"))[1]
    assert "may have no steady state" in notes[0].message
    assert "leaves the range of the electrical conductivity, 250 to 360 K" in notes[0].message
    assert not told(bar(1, 3.5, across=True))[1]


def test_a_bar_cooled_along_its_sides_ends_where_the_closed_form_does():
    """Insulated ends and a film h on both sides: theta (1 - a theta) = sigma0 E^2 W / (2 h), at most 1/(4 a), at theta = 1/(2 a)."""
    film = 20.0
    largest = LENGTH * math.sqrt(2 * film / WIDTH / (4 * FALL * SIGMA))

    def cooled(share):
        document = bar(4, 1.0, high=790.0)
        physics = document["physics"]["bar"]
        physics["prescribed_electric_potential"]["left"] = f"{share * largest!r} V"
        physics["prescribed_temperature"] = {}
        physics["convection"] = {side: {"heat_transfer_coefficient": f"{film} W/(m^2 K)", "ambient_temperature": "300 K"}
                                 for side in ("bottom", "top")}
        return told(document)
    result, notes = cooled(0.95)
    assert result.fields["temperature"].max() == pytest.approx(300 + (1 - math.sqrt(1 - 0.95 ** 2)) / (2 * FALL), rel=0.005) and not notes
    assert "the steady states end about 0." in cooled(0.996)[1][0].message
    with pytest.raises(JouleConvergenceError):
        cooled(1.02)


def test_two_cold_sides_under_one_name_are_told_as_under_two():
    """One element between them: an edge across the bar has both ends on the name, and its middle is free. Twelve find nothing."""
    def slab(count, volts, names):
        document = bar(1, 1.0, high=790.0)
        document["geometry"] = {"version": 1, "components": {"c": {
            "dimension": "2d", "length_unit": "mm", "depth": None, "domain": dict(xmin=0, xmax=100, ymin=0, ymax=20),
            "background": {"material": "m"}, "features": [], "selections": {"cold": {"boundary": {"any": ["top", "bottom"]}}}}}}
        physics = document["physics"]["bar"]
        document["materials"] = {"m": {key: physics.pop(key) for key in ("electrical_conductivity", "thermal_conductivity")}}
        physics.update(prescribed_temperature={name: "300 K" for name in names},
                       prescribed_electric_potential={"left": f"{volts} V", "right": "0 V"})
        document["mesh"] = {"element_size": f"{20 / count!r} mm"}
        result = run(Document.from_dict(document), verbose=False)
        return result.fields["temperature"].max(), {d.code: d.message for d in result.doc.diagnostics if d.severity == "warning"}
    one, two = slab(1, 4.5, ["cold"]), slab(1, 4.5, ["top", "bottom"])
    assert one == two and one[0] == 300.0 and {CODE, "W-SOURCE-RESOLUTION"} <= set(one[1])
    with pytest.raises(JouleConvergenceError):
        slab(12, 4.5, ["cold"])


def test_a_large_mesh_without_an_end_in_sight_has_no_infinite_distance(monkeypatch):
    monkeypatch.setattr(joule_runaway, "check", lambda *_a: ("unsure", np.inf, 0.5, None))
    message = told(bar(2, 0.9))[1][0].message
    assert "have no end in sight above this voltage" in message and "inf" not in message


def test_a_steady_bar_is_left_alone():
    for share in (0.5, 0.9):
        for count in (2, 24):
            assert not told(bar(count, share))[1]
    assert not told(bar(4, 0.9, coefficient=0.004))[1]


def test_a_current_without_a_steady_state_is_told():
    """A resistivity that rises as rho0 (1 + a theta) between cold ends: no steady state above J = (pi / L) (k / (rho0 a))^(1/2)."""
    def driven(count, share):
        document = bar(count, 1, coefficient=0.004, high=5000.0)
        physics = document["physics"]["bar"]
        physics["prescribed_electric_potential"] = {"right": "0 V"}
        physics["inward_current_density"] = {"left": f"{share * math.pi / LENGTH * math.sqrt(KAPPA * SIGMA / 0.004)!r} A/m^2"}
        return told(document)
    for count, share in ((2, 1.01), (2, 1.2), (4, 1.01)):
        notes = driven(count, share)[1]
        assert notes[0].path == "physics.bar.inward_current_density" and "this current probably has no" in notes[0].message
    for count in (2, 4, 24):
        assert not driven(count, 0.9)[1]
    # one element cannot hold the resistivity either, and is told of its coarseness only
    assert "W-SOURCE-RESOLUTION" in {d.code for d in driven(1, 1.05)[0].doc.diagnostics}


def test_the_problem_on_the_nodes_is_the_solve_itself():
    """The linear problem's fixed point is the answer that the document returned, with a current density and convection too."""
    document = bar(6, 0.8)
    physics = document["physics"]["bar"]
    physics["prescribed_electric_potential"] = {"right": "0 V"}
    physics["inward_current_density"] = {"left": "2e5 A/m^2"}
    physics["convection"] = {"top": {"heat_transfer_coefficient": "300 W/(m^2 K)", "ambient_temperature": "290 K"}}
    physics["inward_heat_flux"] = {"bottom": "500 W/m^2"}
    physics["iteration"]["temperature_tolerance"] = "1e-9 K"
    kept, make = [], joule_runaway.problem_of

    def keep(*arguments):
        kept.append(make(*arguments))
        return kept[-1]
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(joule_runaway, "problem_of", keep)
        patch.setattr(joule_runaway, "FEEDBACK", 0.0)
        result, _notes = told(document)
    problem = kept[0]
    assert problem.at(problem.start) == pytest.approx(result.fields["temperature"], abs=1e-6)


def test_the_derivatives_are_those_of_the_map():
    """dH/dT and d2H along a change, against differences of H at drives and states beside them."""
    document = bar(3, 0.7)
    kept, make = [], joule_runaway.problem_of
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(joule_runaway, "problem_of", lambda *a: kept.append(a) or make(*a))
        patch.setattr(joule_runaway, "FEEDBACK", 0.0)
        told(document)
    arguments = list(kept[0][:9])
    change = np.random.default_rng(0).uniform(-1, 1, make(*arguments).count) * 5

    def at(e):
        moved = list(arguments)
        moved[7] = [(nodes, value * math.exp(e)) for nodes, value in arguments[7]]
        problem = make(*moved)
        return problem.at(problem.start + e * change)
    problem = make(*arguments)
    middle = problem.at(problem.start)
    e = 1e-3
    first = problem.derivative(change) + problem.warmed(2 * problem.now["power"])
    assert (at(e) - at(-e)) / (2 * e) == pytest.approx(first, rel=1e-3, abs=1e-3 * np.abs(first).max())
    second = problem.second_order(change)
    assert (at(e) - 2 * middle + at(-e)) / e ** 2 == pytest.approx(second, rel=2e-2, abs=2e-2 * np.abs(second).max())


def test_the_distance_to_the_end_is_right_near_it():
    """The end for cold sides, found by raising the voltage on this mesh, against the distance at a voltage 1 % below it."""
    def steady(share):
        try:
            return told(bar(12, share, across=True, high=799.9))[0]
        except Exception:
            return None
    low, high = 0.5, 20.0
    for _ in range(16):
        middle = math.sqrt(low * high)
        low, high = (middle, high) if steady(middle) else (low, middle)
    kept, measure = [], joule_runaway.distance
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(joule_runaway, "distance", lambda p: kept.append(measure(p)) or kept[-1])
        told(bar(12, low * 0.99, across=True, high=799.9))
    assert kept[0][0] == "stable" and kept[0][1] == pytest.approx(0.01, rel=0.25)
    assert told(bar(12, low * 0.9985, across=True, high=799.9))[1]


def test_strict_stops_and_accept_passes_and_no_number_changes(tmp_path, monkeypatch):
    document = bar(2, 4.5, across=True)
    model = tmp_path / "m.json"
    model.write_text(json.dumps(document))
    assert main(["run", str(model), "-o", str(tmp_path / "a"), "--strict"]) == 3
    raised = {d.code: "seen" for d in told(document)[0].doc.diagnostics if d.severity == "warning"}
    accepted = copy.deepcopy(document)
    accepted["physics"]["bar"]["accept"] = raised
    model.write_text(json.dumps(accepted))
    assert CODE in raised and main(["run", str(model), "-o", str(tmp_path / "b"), "--strict"]) == 0
    with_it = told(document)[0]
    monkeypatch.setattr(joule_runaway, "flag", lambda *_a, **_k: None)
    without = told(document)[0]
    assert all(np.array_equal(with_it.fields[name], without.fields[name]) for name in without.fields)


def test_a_mesh_too_large_for_quadratic_elements_is_judged_by_its_own(monkeypatch):
    document = {"openphysics": "0.3", "name": "bar", "study": {"type": "single"}, "results": {"save_fields": False, "plots": False},
                "materials": {"m": {"electrical_conductivity": law(-FALL, 799.0), "thermal_conductivity": f"{KAPPA!r} W/(m K)"}},
                "geometry": {"version": 1, "components": {"c": {
                    "dimension": "3d", "length_unit": "mm", "domain": dict(xmin=0, xmax=100, ymin=0, ymax=20, zmin=0, zmax=20),
                    "background": {"material": None}, "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                        {"name": "body", "thickness": 20, "material": "m"}]}]}}},
                "physics": {"bar": {"type": "joule.steady3d", "initial_temperature": "300 K",
                                    "prescribed_electric_potential": {"left": f"{4.4 * LARGEST!r} V", "right": "0 V"},
                                    "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                                    "iteration": {"temperature_tolerance": "1e-6 K", "method": "newton"}}},
                "mesh": {"element_size": "10 mm"}}
    assert "probably has no steady state" in told(document)[1][0].message
    monkeypatch.setattr(joule_runaway, "LARGEST", 10)
    assert "too coarse to tell" in told(document)[1][0].message


def test_a_large_system_solved_by_iteration_is_the_same(monkeypatch):
    """The nodes' part and the edges' diagonal precondition the quadratic elements of a solid, two materials a million apart; where
    too few steps are allowed the whole matrix is factored."""
    from galerkin import box_mesh
    mesh = box_mesh(1.0, 1.0, 2.0, 4, 4, 6)
    size, nodes = len(mesh.nodes), np.asarray(mesh.nodes)
    ends = [(mesh.tagged_faces[tag], value) for tag, value in (("z0", 1.0), ("z1", 0.0))]
    lower = nodes[np.asarray(mesh.tets)].mean(axis=1)[:, 2] < 1
    monkeypatch.setattr(joule_runaway, "SPLIT_FROM", 0)
    problem = joule_runaway.problem_of(mesh, [(slice(None), lambda t: np.ones_like(t))], np.zeros(size), np.where(lower, 1e6, 1.0),
                                       ends, {"x1": (3.0, 0.5)}, {}, ends, {})
    split = problem.heat
    assert isinstance(split, joule_runaway.Split)
    right = np.random.default_rng(1).normal(size=split.matrix.shape[0])
    exact = joule_runaway.factored(split.matrix).solve(right)
    assert split.solve(right) == pytest.approx(exact, rel=1e-6, abs=1e-7 * np.abs(exact).max()) and split.whole is None
    monkeypatch.setattr(joule_runaway, "SPLIT_STEPS", 2)
    assert np.array_equal(split.solve(right), exact) and split.whole is not None
