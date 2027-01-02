# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The transient study of a multiphysics document: a current switched on and off, its heat in time and the thermal stress."""

import hashlib
import json

import numpy as np
import pytest

import chain3d_feedback_cases as steady
import simcase
import transient_chain3d_cases as cases
from simcase import multiphysics
from simcase.diagnostics import DocumentError

SIDES = ("left", "right", "bottom", "top")
FIELD = steady.VOLTS / cases.LENGTH


def solve(document, **more):
    return multiphysics.run(simcase.Document.from_dict(document), verbose=False, **more) if more else simcase.run(
        simcase.Document.from_dict(document), verbose=False)


def apart(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.abs(a - b).max() / np.abs(b).max())


def codes(result):
    return [d.code for d in result.doc.diagnostics if d.severity != "info"]


def thin(document, side):
    """The same bar with a square section of ``side``, m."""
    document["geometry"]["components"]["c"]["domain"].update(xmax=side, ymax=side)
    return document


# -- against the documents that solve parts of it ------------------------------------------------

def test_the_current_and_the_heat_are_those_of_joule_transient3d():
    t = np.linspace(0, cases.TAU, 9)
    for alpha in (None, 0.004):
        document = cases.chain(t, alpha=alpha, window=(t[0], t[4]), structure=False)
        chain, joule = solve(document), solve(cases.joule(document))
        kelvin = np.abs(chain.results["heat"].temperature - joule.temperature).max()
        power = apart(chain.results["dc"].joule_power(), joule.intervals()["joule_power"])
        assert joule.temperature.max() > 305
        if alpha is None:
            assert kelvin / (joule.temperature.max() - 300) < 1e-10 and power < 1e-10
            assert apart(chain.results["dc"].arrays()["electric_potential"], joule.arrays()["electric_potential"]) < 1e-10
        else:
            assert kelvin < 1e-6 and power < 1e-7
            assert chain.loops[0]["iterations_per_interval"][0] > 2


def test_the_stress_is_that_of_the_same_heat_given_as_a_source():
    t = np.linspace(0, cases.TAU, 9)
    document = cases.chain(t, window=(t[2], t[5]), nu=0.3)
    chain, alone = solve(document).results["structure"], solve(cases.stressed(document, cases.SIGMA * FIELD ** 2))
    for name in ("temperature", "displacement", "stress", "reaction_force"):
        assert apart(getattr(chain, name), getattr(alone, name)) < 1e-9, name
    assert chain.von_mises_stress.max() > 1e7


def _sha(values):
    return hashlib.sha256(np.ascontiguousarray(values, dtype=float).tobytes()).hexdigest()


def test_every_time_is_the_bits_of_the_solvers_called_one_by_one():
    from galerkin.electric3d import solve_steady_electric_3d
    from galerkin.thermoelasticity3d import solve_thermoelasticity_3d
    t = np.linspace(0, cases.TAU, 5)
    chain = solve(cases.chain(t, alpha=0.004, window=(t[0], t[2]), nu=0.3))
    dc, heat, structure = (chain.results[n] for n in ("dc", "heat", "structure"))
    for k, electric in enumerate(dc.electric):
        volts = {"z0": steady.VOLTS if k < 2 else 0.0, "z1": 0.0}
        again = solve_steady_electric_3d(dc.mesh, electrical_conductivity=electric.electrical_conductivity,
                                         prescribed_electric_potential=volts)
        assert _sha(again.joule_power_density) == _sha(electric.joule_power_density), k
    held = {(n, c): 0.0 for pairs in structure.supports.values() for n, c in pairs}
    for k, kelvin in enumerate(heat.temperature):
        again = solve_thermoelasticity_3d(
            structure.mesh, youngs_modulus={"bar": cases.E}, poisson_ratio={"bar": 0.3}, prescribed_displacement=held,
            temperature=kelvin, stress_free_temperature=300.0, linear_expansion_coefficient={"bar": cases.EXPANSION})
        assert _sha(again.stress) == _sha(structure.solids[k].stress), k
        assert _sha(again.displacement) == _sha(structure.displacement[k]), k


# -- against closed forms ------------------------------------------------------------------------

def test_a_plate_warmed_and_left_to_cool_follows_the_series():
    """z0 at 300 K, every face held along its normal: theta is a sine series, sigma_zz = -E EXPANSION mean(theta) (nu = 0)."""
    diffusivity, length = cases.K / cases.CAPACITY, cases.LENGTH
    step = 4 * length ** 2 / (np.pi ** 2 * diffusivity) / 160
    t = step * np.arange(0, 81)
    off = t[48]
    result = solve(thin(cases.chain(t, h=5e-4, window=(0, off), heat={"prescribed_temperature": {"z0": "300 K"}},
                                    supports={key: "roller" for key in ("z0", "z1", *SIDES)}, structure_time=t[::4]), 1e-3))
    heat, structure = result.results["heat"], result.results["structure"]
    wave = (2 * np.arange(300) + 1) * np.pi / (2 * length)
    rate, drive = diffusivity * wave ** 2, 2 * cases.SIGMA * FIELD ** 2 / (cases.CAPACITY * length * wave)
    share = np.array([drive * (1 - np.exp(-rate * min(s, off))) / rate * np.exp(-rate * max(s - off, 0)) for s in t])      # (S, M)
    z = heat.mesh.nodes[:, 2]
    assert apart(heat.temperature - 300, share @ np.sin(np.outer(wave, z))) < 2e-2
    share = share[::4]
    mean = share @ (1 / wave) / length
    moved = cases.EXPANSION * ((share / wave) @ (1 - np.cos(np.outer(wave, z))) - np.outer(mean, z))
    push = cases.E * cases.EXPANSION * mean
    assert apart(structure.displacement[:, :, 2], moved) < 2e-2
    assert apart(structure.stress[:, :, 2, 2], np.repeat(-push[:, None], structure.mesh.num_tets, axis=1)) < 5e-2
    assert apart(structure.reaction_force_by_support()["z0"][:, 2], push * 1e-6) < 2e-2


def test_the_resistance_of_an_insulated_bar_slows_its_heating_to_first_order_in_the_step():
    """theta + alpha theta^2 / 2 = sigma0 E^2 t / C, and the stress of the fully held bar is -E EXPANSION theta / (1 - 2 nu)."""
    alpha, end, errors = 0.004, 60.0, []
    for n in (49, 99, 199):
        t = np.linspace(0, end, n + 1)
        result = solve(cases.chain(t, alpha=alpha, heat={}, nu=0.3, h=0.01, structure_time=[t[n // 2], t[n]],
                                   supports={key: "roller" for key in ("z0", "z1", *SIDES)}))
        rise = (np.sqrt(1 + 2 * alpha * cases.SIGMA * FIELD ** 2 * t / cases.CAPACITY) - 1) / alpha
        errors.append(apart(result.results["heat"].temperature.mean(axis=1) - 300, rise))
        stress = -cases.E * cases.EXPANSION * rise[[n // 2, n]] / 0.4
        assert apart(result.results["structure"].stress[:, :, 2, 2].mean(axis=1), stress) < 1.2 * errors[-1]
    assert rise[-1] > 150 and errors[-1] < 1e-3
    for (coarse, n), (fine, m) in zip(zip(errors, (49, 99)), zip(errors[1:], (99, 199))):
        assert np.log(coarse / fine) / np.log(m / n) > 0.9


def _bar(alpha, off, end, cells, steps):
    """A finite-difference solve of the same bar in one dimension: ``(S, 4)`` of t, the highest rise, the current and the push on a
    wall, of a 10 x 5 mm section."""
    from scipy.linalg import solve_banded
    h, dt, rise, rows = cases.LENGTH / cells, end / steps, np.zeros(cells - 1), [(0.0, 0.0, 0.0, 0.0)]
    for i in range(steps):
        guess = rise
        for _ in range(60):
            resistivity = (1 + alpha * np.r_[0, guess, 0]) / cases.SIGMA
            j = steady.VOLTS / (h * (resistivity.sum() - 0.5 * (resistivity[0] + resistivity[-1]))) if (i + 0.5) * dt < off else 0.0
            bands = np.zeros((3, cells - 1))
            bands[0, 1:] = bands[2, :-1] = -cases.K / h ** 2
            bands[1] = cases.CAPACITY / dt + 2 * cases.K / h ** 2 - j * j * alpha / cases.SIGMA
            new = solve_banded((1, 1), bands, cases.CAPACITY / dt * rise + j * j / cases.SIGMA)
            change, guess = np.abs(new - guess).max(), new
            if change < 1e-9:
                break
        rise = guess
        rows.append(((i + 1) * dt, rise.max(), j * cases.AREA, cases.E * cases.EXPANSION * cases.AREA * rise.sum() * h / cases.LENGTH))
    return np.array(rows)


def test_a_bar_between_two_walls_follows_a_solve_in_one_dimension():
    end, errors = 2 * cases.TAU, []
    reference = _bar(0.004, end / 2, end, 400, 4800)
    for h, n in ((2.5e-3, 24), (1.25e-3, 48)):
        t, side = np.linspace(0, end, n + 1), 5e-3
        result = solve(thin(cases.chain(t, h=h, alpha=0.004, window=(0, t[n // 2])), side))
        exact, share = reference[::4800 // n], cases.AREA / side ** 2
        errors.append([apart(result.results["heat"].temperature.max(axis=1) - 300, exact[:, 1]),
                       apart(result.results["dc"].inward_current()["z0"] * share, np.where(np.arange(n) < n // 2, exact[1:, 2], 0)),
                       apart(result.results["structure"].reaction_force_by_support()["z0"][:, 2] * share, exact[:, 3])])
    assert all(fine < coarse for coarse, fine in zip(*errors)) and max(errors[-1]) < 2e-2


# -- balances and the steady end -----------------------------------------------------------------

def test_the_energy_of_the_source_is_the_heat_stored_and_let_out():
    t = np.linspace(0, 2 * cases.TAU, 21)
    for alpha in (None, 0.004):
        result = solve(cases.chain(t, alpha=alpha, window=(0, t[10]), structure=False))
        dc, heat, dt = result.results["dc"], result.results["heat"], np.diff(t)
        given = dt @ (dc.inward_current()["z0"] * steady.VOLTS * dc.electric_on)
        joule = dt @ dc.joule_power()
        kept = dt @ (np.asarray(heat.heat_storage_rate).sum(axis=1) + sum(heat.outward_heat_rate_by_boundary().values()))
        assert given > 50 and abs(given / joule - 1) < 1e-9 and abs(kept / joule - 1) < 1e-9
        assert np.count_nonzero(dc.joule_power()) == 10
        for record in result.couplings.values():
            assert record["max_abs_difference"]["value"] == 0 and (record["conservation_residual"] or 0) < 1e-12


def test_after_a_long_time_it_is_the_steady_chain():
    t = [0, *np.geomspace(1, 1000 * cases.TAU, 12)]
    result, end = solve(cases.chain(t, alpha=0.004, structure_time=t[-1:])), solve(steady.feedback(alpha=0.004))
    assert apart(result.results["heat"].temperature[-1] - 300, end.results["heat"].temperature - 300) < 1e-6
    assert apart(result.results["dc"].inward_current()["z0"][-1], end.results["dc"].inward_current["z0"]) < 1e-6
    assert apart(result.results["structure"].stress[-1], end.results["structure"].solid.stress) < 1e-6


# -- a maximum that the saved times miss ---------------------------------------------------------

def test_a_maximum_at_a_time_without_the_structure_is_found_and_told():
    t = np.linspace(0, 2 * cases.TAU, 25)
    full = solve(cases.chain(t, window=(0, t[12]), nu=0.3))
    sparse = solve(cases.chain(t, window=(0, t[12]), nu=0.3, structure_time=t[[0, 6, 18, 24]]))
    at_switch = solve(cases.chain(t, window=(0, t[12]), nu=0.3, structure_time=t[[0, 12, 24]]))
    highest = full.results["structure"].von_mises_stress.max(axis=1)
    assert highest.argmax() == 12
    found = sparse.results["structure"].summary()["peak_search"]
    largest = max(found["checked"], key=lambda c: c["maximum_von_mises_stress"]["value"])
    assert largest["time"]["value"] == t[12] and abs(largest["maximum_von_mises_stress"]["value"] / highest[12] - 1) < 1e-9
    (told,) = [d for d in sparse.doc.diagnostics if d.code == "W-PEAK-BETWEEN-TIMES"]
    assert told.path == "study.structure_time" and f"{t[12]:g} s" in told.message and "61.4 % more" in told.message
    assert "W-PEAK-BETWEEN-TIMES" not in codes(full) + codes(at_switch)
    assert found["study_times_without_the_structure"] == 21
    assert np.array_equal(sparse.results["structure"].stress, full.results["structure"].stress[[0, 6, 18, 24]])


def test_a_search_that_did_not_finish_says_so():
    """The model of the review: the largest stress comes at the last time, 3.5 times that of the two times asked for, and the extra
    solves do not reach it."""
    t = np.linspace(0, 21.7523, 39)
    parts = [(2130.0, 1.41, 1.98e6, 1.22e9, 2.12e-5), (18500.0, 0.367, 6.19e6, 1.9e7, 1.38e-6), (7.12e6, 57.6, 1.6e6, 3.93e7, 3.8e-6)]
    full, sparse = (solve(cases.three_parts(t, (t[6], t[12]), chosen, parts, (6, 2, 2))) for chosen in (t, t[[10, 14]]))
    highest = full.results["structure"].von_mises_stress.max(axis=1)
    structure = sparse.results["structure"]
    assert highest.argmax() == 38 and highest[38] > 3.4 * structure.peak()[0]
    assert all(highest[k] > 0 for k in structure.search.checked)             # none spent where the body is as it started
    search = structure.summary()["peak_search"]
    left = {entry["time"]["value"]: entry["upper_estimate"]["value"] for entry in search["not_excluded"]}
    assert not search["finished"] and left[t[38]] > highest[38]
    (told,) = [d.message for d in sparse.doc.diagnostics if d.code == "W-PEAK-BETWEEN-TIMES" and d.path == "study.structure_time"]
    assert "80.4 % more" in told and "A still larger one is not excluded at 24 study time(s)" in told
    # and where the extra solves found nothing larger
    from simcase.transient_chain_results import _Search
    rows = structure.search
    alone = _Search(t, [0, 1], rows.temperatures, [np.array([5.0]), np.array([5.0])], lambda k: np.array([1.0]), lambda T, line=None: 9.0, ())
    alone.tell(sparse.doc, "structure", 5.0)
    assert "a larger stress may have been missed" in sparse.doc.diagnostics[-1].message
    assert "W-PEAK-BETWEEN-TIMES" not in codes(full) and full.results["structure"].summary()["peak_search"]["finished"]


def test_a_maximum_between_study_times_is_estimated():
    off, end = 4.0, 40.0
    fine = solve(cases.late_peak(np.linspace(0, end, 81), off)).results["structure"]
    value, k, _tetrahedron = fine.peak()
    assert off < fine.time[k] < 12
    coarse = solve(cases.late_peak(np.linspace(0, end, 21), off))
    estimate, when, _t = coarse.results["structure"].search.apex
    assert abs(estimate / value - 1) < 2e-2 or "W-PEAK-BETWEEN-TIMES" in codes(coarse)
    assert abs(when - fine.time[k]) < 2
    # short steps up to the peak and a long one over it: the parabola passes above every study time
    gap = solve(cases.late_peak([*np.linspace(0, 6, 13), 12.0, 20.0], off))
    (told,) = [d for d in gap.doc.diagnostics if d.code == "W-PEAK-BETWEEN-TIMES"]
    assert told.path == "study.time" and 6 < gap.results["structure"].search.apex[1] < 12


# -- the document --------------------------------------------------------------------------------

def refused(document):
    with pytest.raises(DocumentError) as caught:
        simcase.Document.from_dict(document)
    return {(d.code, d.path): d.message for d in caught.value.diagnostics if d.severity == "error"}


def small(**more):
    return cases.chain([0, 1, 2], h=0.01, **more)


def test_what_a_transient_study_refuses():
    def changed(change, **more):
        document = small(**more)
        change(document)
        return refused(document)

    assert ("E-KEY-MISSING", "study.time") in changed(lambda d: d["study"].pop("time"))
    assert ("E-CONTRACT", "study.parameter") in changed(lambda d: d["study"].update(parameter="physics.dc.x"))
    assert ("E-CONTRACT", "study.time") in changed(lambda d: d["study"].update(type="single"))
    said = changed(lambda d: d["study"].update(type="single", time=None) or d["study"].pop("time"))
    assert 'write "study": {"type": "transient"' in said[("E-CONTRACT", "physics.heat.type")]
    said = changed(lambda d: d["physics"]["heat"].update(type="thermal.steady3d"))
    assert "write that type for heat, whose heat changes in time" in said[("E-CONTRACT", "study.type")]
    said = changed(lambda d: d["physics"].update(other={"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}))
    assert "thermal.steady3d takes no part in it" in said[("E-CONTRACT", "physics.other.type")]
    assert "is not a study time" in changed(lambda d: d["study"].update(structure_time={"unit": "s", "values": [0.5]}))[
        ("E-CONTRACT", "study.structure_time")]
    assert ("E-CONTRACT", "study.structure_time") in changed(
        lambda d: d["study"].update(structure_time={"unit": "s", "values": [2, 1]}))
    assert "no mechanics.thermoelastic3d" in changed(
        lambda d: d["study"].update(structure_time={"unit": "s", "values": [1]}), structure=False)[("E-CONTRACT", "study.structure_time")]
    window = ("E-CONTRACT", "physics.dc.electric_potential_window")
    assert "both ends of the window must be study times" in changed(lambda d: None, window=(0, 1.5))[window]
    assert ("E-VALUE-FORM", window[1]) in changed(lambda d: None, window=(1, 0))
    assert ("E-CONTRACT", "physics.structure.element_order") in changed(lambda d: d["physics"]["structure"].update(element_order=2))
    hot = {"prescribed_temperature": {"z0": "300 K"}, "radiation": {"z1": {"emissivity": 0.5, "ambient_temperature": "300 K"}}}
    assert ("E-CONTRACT", "physics.heat.radiation") in changed(lambda d: None, alpha=0.004, heat=hot)
    assert ("E-CONTRACT", "physics.heat.heat_source_density") in changed(
        lambda d: d["physics"]["heat"].update(heat_source_density="1 W/m^3"))
    assert ("E-COUPLING-CYCLE", "study.loops") in changed(lambda d: d["study"].pop("loops"), alpha=0.004)
    cold = changed(lambda d: d["physics"]["heat"].update(initial_temperature="150 K"), alpha=0.004, heat={})
    assert ("E-OUTSIDE-VALID", "physics.heat.initial_temperature") in cold


def test_the_window_belongs_to_a_transient_study():
    document = steady.feedback(h=0.01)
    document["physics"]["dc"]["electric_potential_window"] = ["0 s", "1 s"]
    assert ("E-KEY-UNKNOWN", "physics.dc.electric_potential_window") in refused(document)


def test_a_start_of_the_current_is_told_as_unused():
    document = small(alpha=0.004)
    document["physics"]["dc"]["initial_temperature"] = "400 K"
    found = [d for d in simcase.Document.from_dict(document).diagnostics if d.code == "I-UNUSED-PROPERTY"]
    assert [d.path for d in found] == ["physics.dc.initial_temperature"]
    assert np.array_equal(solve(document).results["heat"].temperature, solve(small(alpha=0.004)).results["heat"].temperature)


def test_an_interval_that_does_not_converge_or_leaves_the_range_is_named():
    with pytest.raises(DocumentError) as caught:
        solve(small(alpha=0.004, loop=steady.loop(1.0, "1e-9 K", 2)))
    assert caught.value.code == "E-LOOP-DIVERGED" and "in the interval from 0 to 1 s" in str(caught.value)
    document = cases.chain([0, 50, 100], h=0.01, alpha=0.004, heat={})
    document["materials"]["bar"]["electrical_conductivity"]["valid"]["temperature"] = ["200 K", "350 K"]
    with pytest.raises(DocumentError) as caught:
        solve(document)
    assert caught.value.code == "E-OUTSIDE-VALID" and "(in the interval from 0 to 50 s)" in str(caught.value)


def test_radiation_without_a_loop_and_a_heat_of_its_own():
    """Without the way back the heat may radiate; without the heat of the current the temperature alone sets the conductivity."""
    hot = {"prescribed_temperature": {"z0": "300 K"}, "radiation": {"z1": {"emissivity": 0.9, "ambient_temperature": "300 K"}}}
    assert solve(small(heat=hot)).results["heat"].result_format.endswith("-v3")
    document = small(alpha=0.004, heat={"prescribed_temperature": {"z0": "300 K", "z1": "300 K"}}, structure=False)
    del document["couplings"]["joule_heat"], document["study"]["loops"]
    document["physics"]["heat"]["heat_source_density"] = "1e7 W/m^3"
    result = solve(document)
    assert result.solve_order == [["heat"], ["dc"]] and result.loops == []
    current = result.results["dc"].inward_current()["z0"]
    assert current[1] < current[0] < cases.SIGMA * FIELD * cases.AREA


def test_a_heat_source_with_a_window_of_its_own_makes_a_corner_too():
    t = np.linspace(0, 6, 13)
    document = cases.chain(t, h=0.005, structure_time=t)
    del document["couplings"]["joule_heat"], document["physics"]["dc"], document["materials"]["bar"]["electrical_conductivity"]
    document["physics"]["heat"].update(heat_source_density="1e7 W/m^3", heat_source_window=["0 s", "3 s"])
    structure = solve(document).results["structure"]
    assert structure.time[structure.peak()[1]] == 3.0 and structure.search.apex is None


def test_the_folders_the_events_and_the_summary(tmp_path):
    events, handed = [], []
    result = solve(small(alpha=0.004, window=(0, 1), structure_time=[1, 2]), on_event=events.append,
                   on_result=lambda name, r: handed.append(name))
    result.save(tmp_path)
    assert handed == ["dc", "heat", "structure"]
    assert [e["interval"] for e in events if e["event"] == "interval_finished"] == [1, 2]
    assert [(e["event"], e["physics"]) for e in events if e["event"] != "interval_finished"] == [
        ("loop_started", ["dc", "heat"]), ("physics_preparing", "structure"), ("physics_preparing", "dc"), ("physics_preparing", "heat"),
        ("loop_finished", ["dc", "heat"]), ("physics_started", "structure"),
        ("physics_finished", "structure")]
    events.clear()
    solve(small(), on_event=events.append)
    assert [e["physics"] for e in events if e["event"] == "physics_preparing"] == ["structure", "dc", "heat"]
    assert [(e["event"], e["physics"]) for e in events if e["event"] != "physics_preparing"] == [(f"physics_{what}", name) for name in ("dc", "heat", "structure")
                                                            for what in ("started", "finished")]
    top = json.loads((tmp_path / "summary.json").read_text())
    assert top["study"]["structure_time"] == {"unit": "s", "values": [1.0, 2.0]} and len(top["loops"][0]["iterations_per_interval"]) == 2
    for name, layout in (("dc", "electric.steady3d-history-v1"), ("heat", "thermal.transient3d-result-v2"),
                         ("structure", "mechanics.thermoelastic3d-history-v1")):
        assert top["physics"][name]["result"] == layout
        with np.load(tmp_path / name / "fields.npz") as saved:
            for key, value in result.results[name].arrays().items():
                assert np.array_equal(saved[key], value), (name, key)
            assert json.loads((tmp_path / name / "summary.json").read_text())["field_shapes"] == {
                key: list(saved[key].shape) for key in result.results[name].arrays()}
    dc = json.loads((tmp_path / "dc" / "summary.json").read_text())
    assert dc["balance"]["electric_on"] == [1, 0] and dc["balance"]["joule_power"]["values"][1] == 0
    structure = json.loads((tmp_path / "structure" / "summary.json").read_text())
    assert len(structure["maximum_von_mises_stress"]["values"]) == 2
    # simcase evidence gives the largest over the times, not a list
    from simcase.result_evidence import evidence, render_text
    text = render_text(evidence(tmp_path))
    assert " A over 2 times" in text and " N over 2 times" in text and "loop dc, heat" in text and " K over 2 times" in text


def test_what_needs_no_temperature_is_refused_before_anything_is_solved(monkeypatch):
    from simcase import mechanics_transient3d, thermal_transient3d
    monkeypatch.setattr(thermal_transient3d, "_solve", lambda *a, **k: pytest.fail("the heat was solved"))
    with pytest.raises(DocumentError) as caught:
        solve(small(supports={"left": "roller"}))
    assert caught.value.path == "physics.structure.supports"
    monkeypatch.setattr(mechanics_transient3d, "MAXIMUM_SOLID_VALUES", 100)
    with pytest.raises(DocumentError, match="3 times"):
        solve(small())


def test_the_shipped_pulse():
    """A copper strap between two walls, 2 s of 60 mV: the largest stress at the switch-off, and the push is
    E EXPANSION mean(theta) A."""
    result = simcase.run(simcase.Document.load("examples/simcase/multiphysics_current_pulse3d.json"), verbose=False)
    heat, structure = result.results["heat"], result.results["structure"]
    _value, k, _tetrahedron = structure.peak()
    assert codes(result) == [] and structure.time[k] == 2.0
    assert abs(heat.temperature.max() - 328.27) < 0.05
    push = structure.reaction_force_by_support()["left"][k, 0]
    assert abs(push - 781.2) < 1
    rise = np.average(heat.temperature[k][heat.mesh.tets].mean(axis=1) - 300, weights=heat.mesh.volumes())
    assert abs(push / (120e9 * 1.65e-5 * rise * 20e-6) - 1) < 1e-3
    current = result.results["current"].inward_current()["left"]
    assert current[0] > current[24] > 1000 and np.all(current[25:] == 0)
