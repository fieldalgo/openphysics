# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``artificial_viscosity`` of ``mechanics.explicit_dynamics3d`` documents: off by default, the engine's run when
given, refused outside its domain, its share of the stable step, and the note beside ``maximum_velocity``."""

import copy

import numpy as np
import pytest
from galerkin.explicit_dynamics3d import ArtificialViscosity, solve_explicit_dynamics_3d

import simcase
from simcase import DocumentError, mechanics_explicit3d as ex
from simcase.mechanics_explicit3d_examples import EXPLICIT_TAYLOR_BAR

KEY = "physics.impact.artificial_viscosity"


def bar(viscosity=None, contact=True, **more):
    """An elastic bar (4 x 4 x 40 mm, 2 mm cells) thrown at a rigid wall, or onto its own support."""
    tree = copy.deepcopy(EXPLICIT_TAYLOR_BAR)
    comp = tree["geometry"]["components"]["bar"]
    comp.pop("accept")
    comp["domain"] = {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 40}
    comp["background"] = {"material": "copper"}
    comp["features"] = []
    for key in ("yield_stress", "isotropic_hardening_modulus"):
        tree["materials"]["copper"].pop(key)
    entry = tree["physics"]["impact"]
    entry.pop("model")
    entry.pop("accept")
    entry["initial_velocity"] = {"background": ["0 m/s", "0 m/s", "-1 m/s"]}
    if not contact:
        entry.pop("contact")
        entry.pop("contact_step_limit")
        entry["supports"] = {"z0": "fixed"}
    tree["study"]["time"]["values"] = [0, 2, 4, 6, 8, 10, 12]
    tree["mesh"]["element_size"] = "2 mm"
    if viscosity is not None:
        entry["artificial_viscosity"] = viscosity
    entry.update(more)
    return tree


def run(tree):
    return simcase.run(simcase.Document.from_dict(tree), verbose=False)


@pytest.fixture(scope="module")
def runs():
    return {name: run(bar(v, c)) for name, v, c in (
        ("off", None, True), ("default", {}, True), ("strong", {"linear_bulk_viscosity_coefficient": 0.3}, True),
        ("held", {"linear_bulk_viscosity_coefficient": 0.3, "quadratic_bulk_viscosity_coefficient": 0}, False))}


@pytest.mark.parametrize("name, factors", [("default", (0.06, 1.2)), ("strong", (0.3, 1.2)), ("held", (0.3, 0.0))])
def test_the_run_is_the_engines(runs, name, factors):
    result = runs[name]
    run_mesh, kwargs, *_ = ex.explicit_inputs(result.doc, result.mesh, result.built)
    linear, quadratic = factors
    kwargs["artificial_viscosity"] = ArtificialViscosity(linear_bulk_viscosity_coefficient=linear,
                                                         quadratic_bulk_viscosity_coefficient=quadratic)
    direct = solve_explicit_dynamics_3d(run_mesh, **kwargs)
    assert direct.step_count == result.solved.step_count
    for key in ("displacement", "velocity", "reaction_force", "viscous_dissipated_energy", "energy_balance_error"):
        assert np.array_equal(getattr(direct, key), getattr(result.solved, key)), key
    assert direct.viscous_dissipated_energy[-1] > 0
    given = result.summary()["artificial_viscosity"]
    assert given["linear_bulk_viscosity_coefficient"]["value"] == linear
    assert given["quadratic_bulk_viscosity_coefficient"]["value"] == quadratic
    assert given["final_dissipated_energy"]["value"] == direct.viscous_dissipated_energy[-1]


def test_the_history_closes_its_books_with_the_viscous_work(runs):
    header, rows = runs["strong"].history_rows()
    assert header.index("viscous_dissipated_energy_J") == header.index("energy_balance_error_J") - 1
    assert all(len(row) == len(header) for row in rows)
    at = {name: float(rows[-1][header.index(name)]) for name in header if name.endswith("_J")}
    start = {name: float(rows[0][header.index(name)]) for name in header if name.endswith("_J")}
    stored = sum(at[k] for k in ("kinetic_energy_J", "strain_energy_J", "contact_energy_J",
                                 "viscous_dissipated_energy_J")) - start["kinetic_energy_J"]
    assert abs(stored - at["energy_balance_error_J"]) < 1e-9 * start["kinetic_energy_J"]
    assert "viscous_dissipated_energy_J" not in runs["off"].history_rows()[0]
    assert "artificial_viscosity" not in runs["off"].summary()


@pytest.mark.parametrize("name", ["off", "default", "strong", "held"])
def test_the_cost_gives_the_engines_stable_step(runs, name):
    cost, solved = runs[name].cost, runs[name].solved
    assert cost["stable_time_step"] == pytest.approx(float(solved.stable_time_step[0]), rel=1e-10)
    if name != "held":
        omega = solved.contact_step_product[1:] / solved.time_step[1:]       # the engine's own omega_c dt over dt
        assert np.allclose(omega, cost["contact_omega"], rtol=1e-10, atol=0)
    assert ("artificial_viscosity" in ex._cost_words(cost, None)) is (name != "off")


def test_the_step_is_smaller_by_the_viscous_factor(runs):
    c = 0.3
    factor = np.sqrt(1 + c * c) - c
    # without contact the ratio is the engine's factor; under contact the springs stiffen with the cut bound too
    assert runs["held"].cost["viscous_step_ratio"] == pytest.approx(factor, rel=1e-12)
    ratio = runs["strong"].cost["stable_time_step"] / runs["off"].cost["stable_time_step"]
    assert ratio == pytest.approx(runs["strong"].cost["viscous_step_ratio"], rel=1e-12)
    assert factor ** 2 < ratio < factor
    assert runs["strong"].solved.step_count > runs["default"].solved.step_count > runs["off"].solved.step_count


def test_a_fixed_step_above_the_cut_estimate_is_refused(runs):
    limits = [min(runs[n].cost["stable_time_step"], runs[n].cost["contact_step_cap"]) for n in ("strong", "off")]
    between = f"{np.sqrt(limits[0] * limits[1]):.9g} s"
    run(bar(time_step=between))
    with pytest.raises(DocumentError) as refused:
        run(bar({"linear_bulk_viscosity_coefficient": 0.3}, time_step=between))
    assert refused.value.path == "physics.impact.time_step" and refused.value.code == "E-DOMAIN"


@pytest.mark.parametrize("value, path", [
    ({"linear_bulk_viscosity_coefficient": -0.06}, ".linear_bulk_viscosity_coefficient"),
    ({"quadratic_bulk_viscosity_coefficient": -1}, ".quadratic_bulk_viscosity_coefficient"),
    ({"linear_bulk_viscosity_coefficient": float("inf")}, ".linear_bulk_viscosity_coefficient"),
    ({"quadratic_bulk_viscosity_coefficient": float("nan")}, ".quadratic_bulk_viscosity_coefficient"),
    ({"linear_bulk_viscosity_coefficient": "0.06 Pa s"}, ".linear_bulk_viscosity_coefficient"),
    ({"linear": 0.06}, ".linear"), (0.06, ""), (True, ""), ("0.06", "")])
def test_other_values_are_refused_before_the_solve(monkeypatch, value, path):
    import galerkin.explicit_dynamics3d as engine
    monkeypatch.setattr(engine, "solve_explicit_dynamics_3d", lambda *a, **k: pytest.fail("the engine was called"))
    with pytest.raises(DocumentError) as refused:
        run(bar(value))
    assert refused.value.path == KEY + path


def test_the_largest_speed_says_that_a_step_front_rings(runs):
    assert "maximum_velocity_note" in runs["held"].summary()        # thrown onto its own support
    off, on = (runs[k].summary()["maximum_velocity_note"] for k in ("off", "strong"))
    for words in (off, on):
        assert "11 to 53 %" in words and "within 5 % in 30 of 32 bars" in words and "artificial_viscosity" in words
        assert "23 to 48 %" in words and "within 2.2 %" in words
    assert "This run has artificial_viscosity" in on and "This run has" not in off
    tree = bar(contact=False)
    entry = tree["physics"]["impact"]
    entry.pop("supports")
    assert "maximum_velocity_note" not in run(tree).summary()       # the whole body at one speed, nothing in its way
    entry.pop("initial_velocity")
    ramp = {"waveform": "table", "time": {"unit": "us", "values": [0, 6, 12]},
            "values": {"unit": "m/s", "values": [0, 1, 1]}}
    entry["prescribed_velocity"] = {"z0": {"z": ramp}}
    assert "maximum_velocity_note" not in run(tree).summary()       # driven from rest without a jump
    entry["prescribed_velocity"] = {"z0": {"z": "1 m/s"}}
    assert "maximum_velocity_note" in run(tree).summary()           # driven at full speed from time[0]


def test_the_viscosity_lowers_the_ringing(runs):
    """The peak speed after the wall's wave has passed: 1 m/s without ringing."""
    peak = {}
    for name in ("off", "default", "strong"):
        tree = bar(None if name == "off" else {} if name == "default" else {"linear_bulk_viscosity_coefficient": 0.3})
        tree["study"]["time"]["values"] = list(np.linspace(0, 16, 161))
        # with a free side and nu > 0 the front of a rod rings in the continuum too (its lateral inertia): nu = 0 here
        tree["materials"]["copper"]["poisson_ratio"] = 0
        result = run(tree)
        end = np.isclose(result.mesh.nodes[:, 2], result.mesh.nodes[:, 2].max())
        peak[name] = result.solved.velocity[:, end, 2].mean(axis=1).max()
    print({k: round(float(v), 4) for k, v in peak.items()})
    assert peak["off"] > 1.3 and peak["strong"] < 1.1 and peak["strong"] < peak["default"] < peak["off"]


@pytest.mark.parametrize("value, on", [(None, False), ({}, True),
                                       ({"linear_bulk_viscosity_coefficient": 0,
                                         "quadratic_bulk_viscosity_coefficient": 0}, False)])
def test_the_plastic_shock_warning_says_whether_the_viscosity_is_on(value, on):
    tree = copy.deepcopy(EXPLICIT_TAYLOR_BAR)
    tree["study"]["time"]["values"] = [0, 0.5]
    if value is not None:
        tree["physics"]["impact"]["artificial_viscosity"] = value
    result = run(tree)
    assert "23 to 48 %" in result.summary()["plasticity"]["pressure_note"]
    found = [d.message for d in result.doc.diagnostics if d.code == "W-EXPLICIT-PLASTIC-SHOCK"]
    assert len(found) == 1
    assert ("does not remove it" in found[0]) is on and ("Without artificial_viscosity" in found[0]) is not on


def test_the_quickest_front_of_a_history():
    front = ex.quickest_front
    assert front([0, 9], [3, 3]) == 0.0                                          # on from the start
    assert front([0, 1, 9], [0, -2, -2]) == pytest.approx(0.8)                   # a ramp: its middle eight tenths
    assert front([0, 9, 20, 21, 30], [0, 2, 2, 0, 0]) == pytest.approx(0.8)      # it goes off faster than it came on
    assert front([0, 1, 2, 9], [0, 0.5, 1, 1]) == pytest.approx(1.6)             # a point on the way does not end it
    assert front([0, 4, 5, 9], [0, 1, -1, -1]) == pytest.approx(0.4)             # through zero to the other side
    t = np.linspace(0, 3, 3001)
    assert front(t, np.sin(2 * np.pi * t)) == front(t[:1001], 0.5 - 0.5 * np.cos(2 * np.pi * t[:1001])) == np.inf
    assert front([0, 1, 2], [0, 1, 0]) == np.inf                                 # they come and go without staying
    assert front([0, 9], [0, 0]) == np.inf


def test_the_front_of_a_history_that_comes_on_in_stages():
    front = ex.stepped_front
    assert front([0, 50, 50.1, 100], [0.8, 0.8, 1, 1]) == 0.0                    # most of it at once, the rest later
    assert front([0, 10, 40, 41, 80], [0, 0.4, 0.4, 1, 1]) == pytest.approx(0.8)  # slowly to a lower level, then at once
    assert front([0, 10, 40, 50, 90], [0, 0.4, 0.4, 1, 1]) == pytest.approx(8.0)
    assert front([0, 30, 60, 60.1, 90], [0, 1, 1, 1.05, 1.05]) == pytest.approx(24.0)     # a small step on a held load is not its front
    assert front([0, 1], [0, 0]) == np.inf


@pytest.mark.parametrize("factor, noted", [
    (None, True), ([[0, 0.2, 12], [0, 1, 1]], True), ([[0, 6, 12], [0, 1, 1]], False), ("slow sine", False),
    ([[0, 6, 9, 9.2, 12], [0, 1, 1, 0, 0]], True), ([[0, 9, 9.2, 12], [0.8, 0.8, 1, 1]], True)],
                         ids=["constant", "sudden", "ramp", "sine", "let go", "stages"])
def test_a_sudden_traction_has_the_note_and_a_slow_one_not(factor, noted):
    """A wave takes about 0.8 us along the longest edge of the 2 mm elements."""
    tree = bar(contact=False)
    entry = tree["physics"]["impact"]
    entry.pop("supports")
    entry.pop("initial_velocity")
    load = ["0 Pa", "0 Pa", "1 MPa"]
    if factor == "slow sine":
        load = {"value": load, "factor": {"waveform": "sine", "amplitude": 1, "frequency": "50 kHz"}}
    elif factor is not None:
        load = {"value": load, "factor": {"waveform": "table", "time": {"unit": "us", "values": factor[0]}, "values": {"values": factor[1]}}}
    entry["traction"] = {"z0": load}
    assert ("maximum_velocity_note" in run(tree).summary()) is noted
