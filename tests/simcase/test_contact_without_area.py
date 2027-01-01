# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``W-CONTACT-WITHOUT-AREA``: conductors that meet along an edge or at a point only, in the 3D documents that solve a current
and are not refused for it: ``electric.steady3d`` alone, in the chain to ``thermal.steady3d`` and in the loop back, and
``joule.steady3d``. The answers stay what they were.

The reference for how good a conductor must be against what lies around it: two squares of a checkerboard between two electrodes
conduct sqrt(s1 s2) times the thickness, exactly."""

import copy
import json

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, contact_without_area, examples, run  # noqa: E402

CODE = contact_without_area.CODE
PATH = "physics.current.prescribed_electric_potential"
GOOD = {"electrical_conductivity": "1e6 S/m", "thermal_conductivity": "50 W/(m K)"}


def box(name, x, y, z, material="good"):
    return {"name": name, "type": "box", "material": material, **{f"{a}{end}": v for a, span in zip("xyz", (x, y, z))
                                                                  for end, v in zip(("min", "max"), span)}}


def conduction(features, size, h, poor=None, potentials=None, kind="electric.steady3d", **entry):
    """Boxes in a component ``size`` mm, the rest of it void, or filled by drawing a box of the material ``poor`` first."""
    materials = {"good": dict(GOOD)}
    if poor is not None:
        materials["poor"] = {**GOOD, "electrical_conductivity": f"{poor!r} S/m"}
    return {"openphysics": "0.3", "name": "Contact", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": features,
        "domain": {f"{a}{end}": v for a, s in zip("xyz", size) for end, v in (("min", 0), ("max", s))}}}},
        "materials": materials, "mesh": {"element_size": f"{h!r} mm"},
        "physics": {"current": {"type": kind, "prescribed_electric_potential": potentials or {"x0": "1 mV", "x1": "0 V"}, **entry}}}


def checkerboard(ratio, h=0.25, **more):
    squares = [box("a", (0, 1), (0, 1), (0, 0.25)), box("b", (1, 2), (1, 2), (0, 0.25))]
    if ratio is not None:
        squares += [box("c", (1, 2), (0, 1), (0, 0.25), "poor"), box("d", (0, 1), (1, 2), (0, 0.25), "poor")]
    return conduction(squares, (2, 2, 0.25), h, None if ratio is None else 1e6 / ratio, **more)


def solved(document):
    return run(Document.from_dict(copy.deepcopy(document)), verbose=False)


def told(result):
    return [d for d in result.doc.diagnostics if d.code == CODE]


@pytest.mark.parametrize("ratio, warned", [(None, True), (1e6, True), (30, True), (10, False), (1, False)])
def test_a_corner_between_good_conductors_is_told_and_changes_no_answer(ratio, warned, monkeypatch):
    """None: nothing around the two. At 10 the current is off by 10 % on this mesh and converges to the exact one."""
    result = solved(checkerboard(ratio))
    found = told(result)
    assert len(found) == warned
    if warned:
        (note,) = found
        assert (note.path, note.severity) == (PATH, "warning")
        for words in ("the conductors a and b meet only along an edge or at a point near (0.001, 0.001, ",
                      "do not use the currents and the power of this answer", "overlap or share a face there, or leave a gap"):
            assert words in note.message
        assert CODE in [d["code"] for d in result.summary()["diagnostics"]]
    else:
        exact = 1e-3 * 1e6 / ratio**0.5 * 0.25e-3
        assert result.balance()["inward_current"]["x0"] == pytest.approx(exact, rel=0.11)
    monkeypatch.setattr(contact_without_area, "flag", lambda *a: None)
    silent = solved(checkerboard(ratio))
    for name, values in result.arrays().items():
        assert values.tobytes() == silent.arrays()[name].tobytes(), name


def test_the_current_over_such_a_contact_follows_the_mesh():
    """Why the answer is not to be used: with the corner it falls with every mesh, and a gap ends it."""
    currents = [solved(checkerboard(1e6, h)).balance()["inward_current"]["x0"] for h in (0.5, 0.25)]
    assert currents[0] > 1.1 * currents[1] > 100 * 1e-3 * 1e3 * 0.25e-3


def beside(poor, h=0.5):
    """A good bar, and beside it in a void three pads that touch each other and the bar along edges too."""
    return conduction([box("bar", (0, 4), (0, 1), (0, 1)), box("p1", (1, 2), (1, 2), (0, 1), "poor"),
                       box("p2", (2, 3), (2, 3), (0, 1), "poor"), box("p3", (2, 3), (1, 2), (1, 2), "poor")], (4, 3, 2), h, poor)


@pytest.mark.parametrize("poor, warned", [(1e-6, False), (1e3, False), (1e5, True)])
def test_a_contact_that_carries_nothing_is_not_told(poor, warned):
    """Added after review: insulators that touch along an edge change nothing, and the answer was called unusable. A pad that conducts
    a tenth as well as the bar takes 1.5 % of its current over the edge."""
    result = solved(beside(poor))
    off = result.balance()["inward_current"]["x0"] / 0.25 - 1
    assert len(told(result)) == warned and (off > 0.01 if warned else off < 1e-3)


def test_a_line_over_the_edge_of_an_oxide_runs_under_strict(tmp_path):
    """Added after review: the edge between a good line and an oxide that lies beside it, in a void. The current is the line's own,
    and a contact that does carry one still stops ``--strict``."""
    from simcase.cli import main
    line = conduction([box("plate", (0, 4), (0, 2), (0, 0.5), "poor"), box("wire", (0, 4), (2, 3), (0.5, 1))], (4, 3, 1), 0.5, 1e-10)
    line["materials"]["good"]["electrical_conductivity"] = "5.8e7 S/m"
    assert solved(line).balance()["inward_current"]["x0"] == pytest.approx(7.25, rel=1e-9)
    for name, document, code in (("line", line, 0), ("pads", beside(1e-6), 0), ("board", checkerboard(1e6), 3)):
        source = tmp_path / f"{name}.json"
        source.write_text(json.dumps(document), encoding="utf-8")
        assert main(["run", str(source), "--strict", "-o", str(tmp_path / name)]) == code, name


def _materials(document, **conductivities):
    for name, value in conductivities.items():
        document["materials"][name] = {**GOOD, "electrical_conductivity": f"{value!r} S/m"}
    return document


def test_a_contact_of_poor_conductors_in_series_is_told():
    """Added after review: two poor squares that meet at a corner carry the whole current between good ends."""
    result = solved(conduction([box("a", (0, 1), (0, 2), (0, 0.5)), box("b", (1, 2), (0, 1), (0, 0.5), "poor"),
                                box("c", (2, 3), (1, 2), (0, 0.5), "poor"), box("d", (3, 4), (0, 2), (0, 0.5))], (4, 2, 0.5), 0.5, 1.0))
    (note,) = told(result)
    assert "the conductors b and c meet only" in note.message


@pytest.mark.parametrize("heater", [1e6, 1e3])
def test_the_whole_current_over_an_edge_behind_a_heater_is_told(heater):
    """Added after the second review: the better the two conduct, the less heat is at their contact, while all the current goes over."""
    document = conduction([box("fill", (0, 6), (0, 2), (0, 1), "fill"), box("heater", (0, 4), (0, 1), (0, 1), "poor"),
                           box("a", (4, 5), (0, 1), (0, 1)), box("c", (5, 6), (1, 2), (0, 1))], (6, 2, 1), 0.5, heater,
                          {"heater.x0": "1 V", "c.x1": "0 V"})
    result = solved(_materials(document, fill=1e-6, good=5.8e7))
    (note,) = told(result)
    assert "the conductors a and c meet only" in note.message
    share = contact_without_area.weight(result.mesh, result.electric.electrical_conductivity, result.electric.current_density,
                                        result.terminals)[0]
    assert share == pytest.approx(1.0, abs=1e-6)


def test_two_conductors_at_the_same_potentials_are_not_told():
    """They share an edge along their whole length, and no current goes over it."""
    lines = conduction([box("low", (0, 4), (0, 1), (0, 1)), box("high", (0, 4), (1, 2), (1, 2))], (4, 2, 2), 0.5)
    result = solved(lines)
    assert not told(result) and result.balance()["inward_current"]["x0"] == pytest.approx(0.5, rel=1e-9)


def test_a_small_circuit_beside_a_large_one_is_measured_by_its_own_terminal():
    """A bar with 0.25 A and, at the same ground, two poor bars that meet along an edge with 16 uA."""
    document = conduction([box("big", (0, 4), (0, 1), (0, 1)), box("one", (0, 2), (2, 3), (0, 1), "poor"),
                           box("two", (2, 4), (3, 4), (0, 1), "poor")], (4, 4, 1), 0.5, 1e2,
                          {"big.x0": "1 mV", "one.x0": "1 mV", "x1": "0 V"})
    (note,) = told(solved(document))
    assert "the conductors one and two meet only" in note.message


def test_what_the_tetrahedra_bring_to_a_node_adds_up():
    """The balance that the share is read from: 0 at every node but the terminals', whose sums are the currents."""
    result = solved(checkerboard(100))
    brought = contact_without_area._nodal(result.mesh, result.electric.current_density)
    balance = np.bincount(np.sort(result.mesh.tets, axis=1).ravel(), weights=brought.ravel(), minlength=result.mesh.num_nodes)
    currents = result.balance()["inward_current"]
    free = np.ones(result.mesh.num_nodes, dtype=bool)
    for key, faces in result.terminals.items():
        nodes = np.unique(faces)
        free[nodes] = False
        assert abs(balance[nodes].sum()) == pytest.approx(abs(currents[key]), rel=1e-9)
    assert np.abs(balance[free]).max() <= 1e-9 * max(map(abs, currents.values()))


def test_the_joule_document_is_told_too():
    heated = checkerboard(1e6, kind="joule.steady3d", prescribed_temperature={"x0": "300 K", "x1": "300 K"})
    (note,) = told(solved(heated))
    assert note.path == PATH
    heated["physics"]["current"]["accept"] = {CODE: "checked by hand"}
    (note,) = told(solved(heated))
    assert note.acknowledged == "checked by hand"


def chain(loop):
    document = checkerboard(1e6)
    document["openphysics"] = "0.3/multiphysics.1"
    document["physics"]["heat"] = {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "300 K", "x1": "300 K"}}
    document["couplings"] = {"heating": {"from": "current.joule_power_density", "to": "heat.heat_source_density",
                                         "transfer": "same_mesh"}}
    if loop:
        document["couplings"]["back"] = {"from": "heat.temperature", "to": "current.temperature", "transfer": "same_mesh"}
        document["physics"]["current"]["initial_temperature"] = "300 K"
        document["materials"]["good"]["electrical_conductivity"] = {
            "model": "linear_resistivity", "reference_conductivity": "1e6 S/m", "reference_temperature": "300 K",
            "resistivity_temperature_coefficient": "4e-3 1/K", "valid": {"temperature": ["250 K", "500 K"]}}
        document["study"] = {"type": "single", "loops": [{
            "physics": ["current", "heat"], "method": "fixed_point", "max_iterations": 30, "relaxation": 1.0,
            "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-6 K"}}]}
    return document


@pytest.mark.parametrize("loop", [False, True], ids=["one way", "loop"])
def test_a_chain_is_told_once_and_its_saved_result_shows_it(loop, monkeypatch, tmp_path, capsys):
    from simcase.cli import main
    looks, weight = [], contact_without_area.weight
    monkeypatch.setattr(contact_without_area, "weight", lambda *a: looks.append(1) or weight(*a))
    result = run(document := Document.from_dict(chain(loop)), verbose=False)
    assert [d.path for d in document.diagnostics if d.code == CODE] == [PATH] and len(looks) == 1
    summary = result.summary()
    assert not loop or summary["loops"][0]["iterations"] > 1
    assert [d["code"] for d in summary["diagnostics"]].count(CODE) == 1
    result.save(tmp_path / "run")
    assert main(["evidence", str(tmp_path / "run")]) == 0
    assert CODE in capsys.readouterr().out


@pytest.mark.parametrize("h", [0.5, pytest.param(0.25, marks=pytest.mark.slow)])
def test_well_drawn_conductors_are_not_told(h):
    """Steps, half a face, a round pin through a poor plate, a thin poor film between two good blocks, and a poor bar whose ends
    sit on good ones along an edge that faces join."""
    filling = box("fill", (0, 4), (0, 2), (0, 1), "poor")
    pin = {"name": "pin", "type": "cylinder", "cx": 2, "cy": 1, "r": 0.4, "zmin": 0, "zmax": 1, "material": "good"}
    steps = [filling, box("low", (0, 2), (0, 2), (0, 0.5)), box("high", (1, 4), (0, 2), (0.5, 1))]
    half = [filling, box("first", (0, 2), (0, 1), (0, 1)), box("second", (2, 4), (0.5, 2), (0, 1))]
    film = [box("first", (0, 2), (0, 2), (0, 1)), box("film", (2, 2.25), (0, 2), (0, 1), "poor"),
            box("second", (2.25, 4), (0, 2), (0, 1))]
    for features, potentials in ((steps, None), (half, None), (film, None),
                                 ([filling, pin], {"z0": "1 mV", "z1": "0 V"})):
        document = conduction(features, (4, 2, 1), h, 1.0, potentials)
        assert not told(solved(document)), [f["name"] for f in features]


@pytest.mark.parametrize("name", ["electric_strip3d", "joule_strip3d", "multiphysics_joule_thermoelastic_bar3d"])
def test_the_examples_are_not_told(name):
    result = solved(examples.document(name))
    assert CODE not in json.dumps(result.summary())


def test_a_value_that_rounding_parts_is_one_conductor():
    """Regions whose conductivity follows a temperature have a mean each; an array of one value keeps one level."""
    from types import SimpleNamespace
    mesh = SimpleNamespace(regions=np.array([0, 1, 2]), region_names=["a", "b", "c"])
    levels = contact_without_area._levels(mesh, np.array([1.0, np.nextafter(1.0, 2), 1e-3]))
    assert [(j.tolist(), by.tolist()) for j, by in levels] == [([True, True, False], [True, True, False]),
                                                               ([True, True, True], [True, True, True])]
