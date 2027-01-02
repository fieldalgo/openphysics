# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of the two plasticity types where the plastic strain stays small because the mesh locks."""
import functools
import json
from pathlib import Path

import pytest

from simcase import Document, run
from simcase.cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SMALL, FINITE = "mechanics.plasticity3d", "mechanics.finite_strain_plasticity3d"


def pad(kind, squeeze, **physics):
    """A 40 x 40 x 5 mm steel pad between rough platens, 5 mm cells: +68 % force at 0.03 mm against ten-node tetrahedra."""
    box = dict(xmin=0, xmax=40, ymin=0, ymax=40, zmin=0, zmax=5)
    return {"openphysics": "0.3", "name": "pad", "mesh": {"element_size": "5 mm"},
            "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa"}},
            "geometry": {"version": 1, "components": {"part": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "domain": box,
                "features": [{"name": "p", "type": "box", "material": "steel", **box}]}}},
            "physics": {"p": {"type": kind, "element_order": 1, "supports": {"p.z0": "fixed"}, "load_factors": {"values": [.25, .5, .75, 1]},
                              "prescribed_displacement": {"p.z1": {"x": "0 mm", "y": "0 mm", "z": f"-{squeeze} mm"}}, **physics}}}


def locking(data):
    return [d for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == "W-P1-LOCKING"]


@pytest.mark.parametrize("kind", [SMALL, FINITE])
def test_a_pad_below_ten_yield_strains(kind):
    for squeeze in (.02, .03):
        [found] = locking(pad(kind, squeeze))
        assert found.path == "physics.p.element_order" and "Use element_order 2" in found.message
        assert "exceed 10 yield strains" not in found.message
    summary = run(Document.from_dict(pad(kind, .03)), verbose=False).summary()["p1_locking"]
    assert summary["checked"] is True and .6 < summary["estimated_ratio"] < .9 and summary["acknowledged"] is None
    assert not locking(pad(kind, .003))
    [found] = locking(pad(kind, .02, accept={"W-P1-LOCKING": "a first look"}))
    assert found.acknowledged == "a first look"


@pytest.mark.parametrize("kind", [SMALL, FINITE])
def test_a_check_not_made_is_said_in_the_message_and_the_summary(kind, monkeypatch):
    from galerkin import plastic_locking
    monkeypatch.setattr(plastic_locking, "UNKNOWNS", 100)
    result = run(Document.from_dict(pad(kind, .02)), verbose=False)
    [found] = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert "with more than 100 unknowns this was not checked" in found.message
    summary = result.summary()["p1_locking"]
    assert summary["checked"] is False and summary["largest_checked"] == 100 and summary["unknowns"] > 100


def cantilever(material, model, bend, size="5 mm", **physics):
    """100 x 10 x 10 mm, held at x0 and bent by a prescribed displacement of x1."""
    box = dict(xmin=0, xmax=100, ymin=0, ymax=10, zmin=0, zmax=10)
    moved = {} if "load_cases" in physics else {"prescribed_displacement": {"b.x1": {"z": f"-{bend} mm"}}, "load_factors": {"values": [.2, .4, .6, .8, 1]}}
    return {"openphysics": "0.3", "name": "bar", "mesh": {"element_size": size}, "materials": {"m": {"poisson_ratio": 0.3, **material}},
            "geometry": {"version": 1, "components": {"part": {
                "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "domain": box,
                "features": [{"name": "b", "type": "box", "material": "m", **box}]}}},
            "physics": {"p": {"type": SMALL, "element_order": 1, "model": model, "supports": {"b.x0": "fixed"}, **moved, **physics}}}


STEEL = {"youngs_modulus": "200 GPa", "yield_stress": "250 MPa"}
CHABOCHE = {**STEEL, "back_stresses": [{"modulus": "60 GPa", "recovery": 400}, {"modulus": "5 GPa", "recovery": 50}]}
SOIL = {"youngs_modulus": "20 MPa", "friction_angle": "30 deg", "dilation_angle": "0 deg", "cohesion": "10 kPa"}


@pytest.mark.parametrize("material, model, bend", [(CHABOCHE, {"type": "chaboche"}, 3), (SOIL, {"type": "drucker_prager"}, .5)])
def test_a_bent_bar_of_the_other_models(material, model, bend):
    result = run(Document.from_dict(cantilever(material, model, bend)), verbose=False)
    [found] = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert "Use element_order 2" in found.message
    summary = result.summary()["p1_locking"]
    assert summary["checked"] is True and summary["estimated_ratio"] < .7
    assert not locking(cantilever(material, model, bend, element_order=2))


def test_load_cases_are_judged_or_said_not_to_be(monkeypatch):
    cases = {"pull": {"prescribed_displacement": {"b.x1": {"x": "0.05 mm"}}, "load_factors": {"values": [1, 1, 1]}},
             "bend": {"prescribed_displacement": {"b.x1": {"z": "-3 mm"}}, "load_factors": {"values": [0, .5, 1]}}}
    data = cantilever(STEEL, {"type": "j2"}, 0, load_cases=cases)
    [found] = locking(data)
    assert "too stiff along this load path" in found.message
    from galerkin import plastic_locking
    for ratio, bound, words in ((.93, 0.0, "7 % too stiff, is often far too mild"), (1.0, .5, "does not see tetrahedra whose four nodes")):
        monkeypatch.setattr(plastic_locking, "estimate_plastic_locking", _as(plastic_locking.estimate_plastic_locking, ratio, bound))
        result = run(Document.from_dict(data), verbose=False)
        [found] = [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]
        assert "could not be told" in found.message and words in found.message
        assert result.summary()["p1_locking"]["checked"] is False
    monkeypatch.setattr(plastic_locking, "estimate_plastic_locking", _as(plastic_locking.estimate_plastic_locking, .98, 0.0))
    assert not locking(data)
    assert not locking(pad(SMALL, .02))
    for kind in (SMALL, FINITE):                             # one load factor: only the cells without a free node
        for ratio, bound, count in ((.93, 0.0, 0), (1.0, .5, 1)):
            monkeypatch.setattr(plastic_locking, "estimate_plastic_locking", _as(plastic_locking.estimate_plastic_locking, ratio, bound))
            assert len(locking(pad(kind, .02))) == count


def test_too_few_load_factors():
    def steps(data):
        result = run(Document.from_dict(data), verbose=False)
        return [d for d in result.doc.diagnostics if d.code == "W-LOAD-STEPS"], result.summary().get("load_step_error")
    box = dict(xmin=0, xmax=10, ymin=0, ymax=10, zmin=0, zmax=10)

    def cube(count, **physics):
        ramp = [(k + 1)/count for k in range(count)]
        data = cantilever(STEEL, {"type": "j2"}, 0, element_order=2, load_cases={
            "pull": {"prescribed_displacement": {"b.x1": {"x": "0.05 mm"}}, "load_factors": {"values": ramp + [1.0]*count}},
            "shear": {"prescribed_displacement": {"b.x1": {"y": "0.1 mm"}}, "load_factors": {"values": [0.0]*count + ramp}}}, **physics)
        part = data["geometry"]["components"]["part"]
        part["domain"], part["features"] = box, [{"name": "b", "type": "box", "material": "m", **box}]
        return data
    [found], figures = steps(cube(1))
    assert found.path == "physics.p.load_cases" and "too few load factors" in found.message
    assert figures["checked"] is True and figures["reaction"] > .1 and figures["acknowledged"] is None
    [found], figures = steps(cube(1, accept={"W-LOAD-STEPS": "a first look"}))
    assert found.acknowledged == figures["acknowledged"] == "a first look"
    assert steps(cube(8)) == ([], None)


@pytest.mark.parametrize("factors, material, model, skipped", [
    ([.4, .6, .8, 1], "steel", "j2", True), ([.6, .8, 1], "steel", "j2", False), ([1], "steel", "j2", False), ([.01, .02, .03, 1], "steel", "j2", False),
    ([.4, .6, .8, 1, .5], "steel", "j2", False), ([.4, .6, .8, 1], "chaboche", "chaboche", False)])
def test_only_j2_plasticity_under_growing_loads_goes_without_the_second_solve(factors, material, model, skipped, monkeypatch):
    from galerkin import plastic_steps
    calls, estimate = [], plastic_steps.estimate_load_step_error

    def counted(*args, **options):
        calls.append(1)
        return estimate(*args, **options)
    monkeypatch.setattr(plastic_steps, "estimate_load_step_error", functools.wraps(estimate)(counted))
    data = cantilever({"steel": STEEL, "chaboche": CHABOCHE}[material], {"type": model}, 3, load_factors={"values": factors})
    found = run(Document.from_dict(data), verbose=False).summary().get("load_step_error")
    assert len(calls) == (not skipped)
    assert ((found or {}).get("skipped") is not None) == skipped


def test_steps_in_which_the_plastic_strain_grows():
    from simcase.mechanics_nonlinear3d import _plastic_steps
    assert _plastic_steps([[0, 0], [0, 1], [0, 1], [2, 1]]) == 2 and _plastic_steps([[1.0, 0]]) == 1 and _plastic_steps([[0.0]]) == 0


def test_growing_in_one_proportion():
    from simcase.mechanics_nonlinear3d import _only_grows
    assert _only_grows([.1, .5, 1]) and _only_grows([-.5, -1]) and _only_grows([[.5, .25], [1, .5]]) and _only_grows([1.0])
    assert not _only_grows([1, .5]) and not _only_grows([-.5, 1]) and not _only_grows([[1, 0], [1, 1]]) and not _only_grows([0.0])


def _as(function, ratio, bound):
    """``function`` with its arguments and this estimate."""
    from galerkin.plastic_locking import PlasticLocking
    return functools.wraps(function)(lambda *args, **options: PlasticLocking(ratio, ratio, bound))


def test_the_bar_cycle_is_silent():
    assert not locking(json.loads((EXAMPLES / "plasticity_bar_cycle.json").read_text(encoding="utf-8")))


def test_strict_counts_the_warnings_that_come_after_the_solve(tmp_path, capsys):
    roof = json.loads((EXAMPLES / "shell_scordelis_lo_roof.json").read_text(encoding="utf-8"))
    roof["mesh"]["subdivision_count"] = [12, 12]
    reason = roof["physics"]["roof"].pop("accept")
    file = tmp_path / "roof.json"
    file.write_text(json.dumps(roof), encoding="utf-8")
    assert main(["run", str(file), "--strict", "--out", str(tmp_path / "out")]) == 3
    assert "W-SMALL-STRAIN" in capsys.readouterr().err
    roof["physics"]["roof"]["accept"] = {**reason, "W-EDGE-STRESS": "the stress is not used here"}
    file.write_text(json.dumps(roof), encoding="utf-8")
    assert main(["run", str(file), "--strict", "--out", str(tmp_path / "out2")]) == 0
