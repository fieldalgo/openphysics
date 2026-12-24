# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TIME-STEP`` at ``results.fatigue``: study times so far apart that the fatigue life is wrong (docs/packages/simcase/
fatigue_life.md, "Study times far apart"). The reference is a bar between two walls that warms evenly, sigma = -E alpha (T - T0)."""
import copy
import math

import numpy as np
import pytest

from galerkin.fatigue import basquin_damage
from simcase import Document, fatigue_life, fatigue_time_error as fte, run

YOUNG, EXPANSION, CAPACITY = 120e9, 17e-6, 3.4e6
STRENGTH, EXPONENT = 500e6, -0.12
FILM, SIDE = 2000.0, 0.01                                              # W/(m^2 K), m
TAU = CAPACITY * SIDE / FILM                                           # 17 s
ON, RISE = TAU, 60.0


def bar(times, cooled=True, **fatigue):
    """A copper-like block 10 mm wide, heated until t = ON, cooled on z1 or not."""
    source = RISE * CAPACITY / (TAU * (1 - math.exp(-ON / TAU)) if cooled else ON)
    block = {"dimension": "3d", "length_unit": "mm",
             "domain": dict(xmin=0, xmax=10, ymin=0, ymax=10, zmin=0, zmax=10), "background": {"material": None},
             "features": [{"name": "s", "type": "layers", "z0": 0, "layers": [
                 {"name": "body", "thickness": 10, "material": "m"}]}]}
    return {
        "openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"bar": block}},
        "materials": {"m": {"thermal_conductivity": "40000 W/(m K)", "volumetric_heat_capacity": f"{CAPACITY!r} J/(m^3 K)",
                            "youngs_modulus": f"{YOUNG!r} Pa", "poisson_ratio": 0.3,
                            "linear_expansion_coefficient": f"{EXPANSION!r} 1/K",
                            "fatigue_strength_coefficient": f"{STRENGTH!r} Pa", "fatigue_strength_exponent": EXPONENT}},
        "physics": {"cycle": {
            "type": "mechanics.transient_thermoelastic3d", "initial_temperature": "300 K",
            "stress_free_temperature": "300 K", "heat_source_density": f"{source!r} W/m^3",
            "heat_source_window": ["0 s", f"{ON!r} s"],
            **({"convection": {"z1": {"heat_transfer_coefficient": f"{FILM!r} W/(m^2 K)", "ambient_temperature": "300 K"}}}
               if cooled else {}),
            "supports": {"left": "roller", "right": "roller", "bottom": "roller", "z0": "roller"}}},
        "study": {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in times]}},
        "results": {"fatigue": {"periodic": True, "equivalent_stress_measure": "signed_von_mises",
                                "mean_stress_correction": "none", **fatigue}},
        "mesh": {"element_size": "6 mm"}}


def even(steps):
    """``steps`` equal steps to the switch and as many over the two time constants after it."""
    return np.append(np.linspace(0, ON, steps + 1), ON + np.linspace(0, 2 * TAU, steps + 1)[1:])


def life(document):
    result = run(Document.from_dict(copy.deepcopy(document)), verbose=False)
    told = [d.message for d in result.doc.diagnostics if d.code == "W-TIME-STEP" and d.path == "results.fatigue"]
    return float(result.fatigue.repeats_to_failure.min()), told, result


def exact():
    """One cycle from no stress to the peak at the switch."""
    return 0.5 * (YOUNG * EXPANSION * RISE / 2 / STRENGTH) ** (1 / EXPONENT)


@pytest.mark.parametrize("steps", [2, 6])
def test_a_life_too_long_is_told_with_a_better_one_and_steps_that_give_it(steps):
    """2 steps: 2.9 times too long, 6 steps: 1.5 times. Both were silent."""
    found, told, result = life(bar(even(steps)))
    assert found / exact() > 1.4 and len(told) == 1
    assert "times too long" in told[0] and any("W-TIME-STEP" in line for line in result.log)
    said = float(told[0].split("put it near ")[1].split(" repeats")[0])
    assert said == pytest.approx(exact(), rel=0.06)
    parts = int(told[0].split("study.time into ")[1].split()[0])
    better, again, _result = life(bar(even(parts * steps)))
    assert better == pytest.approx(exact(), rel=0.25) and not again


def test_the_warning_can_be_accepted_in_the_physics_entry():
    """``simcase run --strict`` stops at a warning that is not accepted and says how to accept it."""
    document = bar(even(2))
    document["physics"]["cycle"]["accept"] = {"W-TIME-STEP": "only the order of the life is asked for"}
    told = [d for d in life(document)[2].doc.diagnostics if d.code == "W-TIME-STEP" and d.path == "results.fatigue"]
    assert [d.acknowledged for d in told] == ["only the order of the life is asked for"]


def test_lives_beyond_any_use_are_said_to_be_so():
    document = bar(even(2))
    assert "too long for the factor" not in life(document)[1][0]
    document["materials"]["m"]["fatigue_strength_coefficient"] = "20 GPa"
    found, told, _result = life(document)
    assert found > 1e18 and told[0].endswith("Both lives are above 1e+18 repeats, too long for the factor to matter")


def test_a_right_life_is_not_doubted():
    found, told, _result = life(bar(even(60)))
    assert found == pytest.approx(exact(), rel=0.17) and not told
    found, told, _result = life(bar(even(1), cooled=False))            # a linear rise is exact with any step
    assert found == pytest.approx(exact(), rel=1e-6) and not told


def test_the_run_is_solved_as_before(monkeypatch):
    with_it = life(bar(even(2)))[2]
    monkeypatch.setattr(fte, "add_note", lambda *_a: None)
    without = life(bar(even(2)))[2]
    for name in ("temperature", "displacement", "stress", "strain", "reaction_force"):
        assert np.array_equal(getattr(with_it, name), getattr(without, name)), name
    assert np.array_equal(with_it.fatigue.miner_sum, without.fatigue.miner_sum)


def jumping(times, **fatigue):
    """A flux through z0 from t = 0 into a poor conductor: the inside is pulled for a moment after the start."""
    document = bar(times, **fatigue)
    document["materials"]["m"]["thermal_conductivity"] = "10 W/(m K)"
    physics = document["physics"]["cycle"]
    del physics["heat_source_density"], physics["heat_source_window"], physics["supports"]["right"]
    physics["inward_heat_flux"] = {"z0": "100000 W/m^2"}
    document["mesh"]["element_size"] = "4 mm"
    return document


def test_a_peak_between_two_study_times_is_seen():
    """The stress peaks in the first step and has gone at its end; steps of 1/16 show it."""
    far = np.linspace(0, 340, 3)
    found, told, _result = life(jumping(far))
    fine = life(jumping(np.unique(np.concatenate([np.linspace(0, 170, 97), far]))))[0]
    assert found / fine > 1.4 and "too long" in told[0]
    assert float(told[0].split("put it near ")[1].split(" repeats")[0]) == pytest.approx(fine, rel=0.4)


def test_a_failed_estimate_is_told_and_the_result_kept(monkeypatch):
    def fails(*_a):
        raise ValueError("no convergence")
    monkeypatch.setattr(fte, "finer_temperature", fails)
    found, told, _result = life(bar(even(2)))
    assert np.isfinite(found) and "could not be estimated" in told[0] and "no convergence" in told[0]


def test_the_steps_are_cut_finer_after_a_sudden_change_and_all_halved():
    ends = fte.cut([0.0, 1.0, 3.0], sudden={0.0})
    assert ends[0].tolist() == [1 / 64, 1 / 32, 1 / 16, 1 / 8, 0.25, 0.5, 0.75, 1.0] and ends[1].tolist() == [1.5, 2.0, 2.5, 3.0]
    twice = fte.halved([0.0, 1.0, 3.0], ends)
    assert twice[0][:4].tolist() == [1 / 128, 1 / 64, 3 / 128, 1 / 32] and twice[1].tolist() == [
        1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0]


def test_the_heat_is_the_same_whatever_is_held_at_once():
    result = life(bar(even(3)))[2]
    ends = fte.cut(result.heat.time, {0.0, ON})
    whole = fte.finer_temperature(result.heat, ends, 10 ** 9)
    assert whole.shape == (1 + 8 + 8 + 4 * 4, result.mesh.num_nodes)
    assert np.allclose(fte.finer_temperature(result.heat, ends, 1), whole, rtol=1e-11, atol=0)


def test_the_worst_tetrahedra_include_those_with_the_highest_stress():
    """Smith-Watson-Topper damages a small pulled cycle and not a wide pressed one."""
    from types import SimpleNamespace
    count = fte.LOOKED_AT + 5
    history = np.zeros((3, count + 1))
    history[1, :count] = -100e6 - 1e6 * np.arange(count)
    history[1, count] = 10e6
    mesh = SimpleNamespace(regions=np.zeros(count + 1, dtype=int), region_names=("body",))
    document = Document.from_dict(bar(even(2), mean_stress_correction="swt"))
    document.validate()
    damage, = fte._worst_damage(document, mesh, {"body": "m"}, history)
    direct = basquin_damage(stress=history[:, count], periodic=True, mean_stress_correction="swt",
                            fatigue_strength_coefficient=STRENGTH, fatigue_strength_exponent=EXPONENT)
    assert np.max(damage.miner_sum) == direct.miner_sum > 0
    assert fatigue_life.requested(document)["mean_stress_correction"] == "swt"


def test_the_switch_of_the_source_is_a_sudden_change(monkeypatch):
    given, cut = [], fte.cut
    monkeypatch.setattr(fte, "cut", lambda time, sudden: given.append(sudden) or cut(time, sudden))
    life(bar(even(2)))
    assert given == [{0.0, ON}]


def test_the_named_steps_are_as_short_as_the_first_telling_time(monkeypatch):
    """The two lives agree, but the damage is done 1/128 into the first step."""
    monkeypatch.setattr(fte, "shortest_life", lambda *_a: (1.0, {1, 20}))
    assert life(bar(even(1)))[1][0].endswith("Cut every step of study.time into 128 where the temperature changes fast, first from "
                                             "0 to 17 s and from 17 to 51 s; everywhere it would be 257 times, and a document takes 200")


def test_the_times_beside_a_telling_one_are_solved_and_chosen_again(monkeypatch):
    _found, _told, result = life(bar(even(2)))
    document, table = result.doc, {name: "m" for name in result.mesh.region_names}
    known = [np.asarray(result.heat.temperature) - 300.0, np.asarray(result.stress)]
    found, rows = fte.telling_times(document, result.mesh, table, *known, known[0])
    assert found == {0, 2} and rows == [0, 1, 2, 3]
    asked = iter([({0}, [0, 1]), ({0}, [1, 4]), ({0}, [1, 4])])
    solved = []
    monkeypatch.setattr(fte, "telling_times", lambda *_a: next(asked))
    monkeypatch.setattr(fte, "_worst_damage", lambda *_a: [type("Damage", (), {"repeats_to_failure": np.array([len(solved)])})])
    stresses = {tuple(t): s for t, s in zip(np.asarray(result.heat.temperature), result.stress)}
    solve = lambda t: solved.append(t[0]) or stresses[tuple(t)]
    assert fte.shortest_life(document, result.mesh, table, np.asarray(result.heat.temperature), solve, 300.0, known) == (3, {0})
    assert len(known[0]) == len(known[1]) == 5 + 3
