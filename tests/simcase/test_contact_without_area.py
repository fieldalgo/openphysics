# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``W-CONTACT-WITHOUT-AREA``: conductors that meet along an edge or at a point only, in the documents that solve a current and are
not refused for it: ``electric.steady3d`` alone, in the chain to ``thermal.steady3d`` and in the loop back, ``joule.steady3d`` and
``joule.transient3d``, the two thermoelectric types, and ``electric.steady2d``, ``joule.steady2d`` and ``joule.temperature2d`` on
regions, where a contact is a point. One judgement serves them all. The answers stay what they were.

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
    share = contact_without_area.Contacts(result.mesh).weight(
        result.electric.electrical_conductivity, result.electric.current_density, result.terminals)[0]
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
    brought = contact_without_area.Contacts(result.mesh).nodal(result.electric.current_density)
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
    looks, weight = [], contact_without_area.Contacts.weight
    monkeypatch.setattr(contact_without_area.Contacts, "weight", lambda *a, **k: looks.append(1) or weight(*a, **k))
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


# ----------------------------------------------------------------------------- times

LINEAR = {"model": "linear_resistivity", "reference_conductivity": "1e6 S/m", "reference_temperature": "300 K",
          "resistivity_temperature_coefficient": "4e-3 1/K", "valid": {"temperature": ["250 K", "900 K"]}}


def _untold(document, monkeypatch):
    """The arrays of ``document`` with the look at its contacts taken out."""
    with monkeypatch.context() as quiet:
        quiet.setattr(contact_without_area.Contacts, "weight", lambda *a, **k: None)
        return solved(document).arrays()


def _through_times(document, values):
    document["study"] = {"type": "transient", "time": {"unit": "s", "values": values}}
    for record in document["materials"].values():
        record["volumetric_heat_capacity"] = "2e6 J/(m^3 K)"
    return document


def test_a_voltage_that_is_on_for_a_while_is_told_once(monkeypatch):
    """The first and the last interval carry nothing. Constant conductivities give one current, which is looked at once."""
    looks, weight = [], contact_without_area.Contacts.weight
    monkeypatch.setattr(contact_without_area.Contacts, "weight", lambda *a, **k: looks.append(1) or weight(*a, **k))
    warm = checkerboard(1e6, 0.5, kind="joule.transient3d", initial_temperature="300 K",
                        prescribed_temperature={"x0": "300 K", "x1": "300 K"}, electric_potential_window=["1 s", "3 s"],
                        iteration={"temperature_tolerance": "1e-6 K"})
    result = solved(_through_times(warm, [0, 1, 2, 3, 4]))
    (note,) = told(result)
    assert note.path == PATH and "study's times" not in note.message and len(looks) == 3        # off, on, off
    assert [float(abs(e.inward_current["x0"])) > 0 for e in result.solution.electric] == [False, True, True, False]
    silent = _untold(warm, monkeypatch)
    for name, values in result.arrays().items():
        assert values.tobytes() == silent[name].tobytes(), name


@pytest.mark.parametrize("shares, told_share, words", [
    ([None, 0.5, 0.2, None], 0.5, ". Of the study's times it is worst from 1 to 2 s"), ([None, 0.5, 0.48], 0.5, ""),
    ([0.001, 0.3], 0.3, ". Of the study's times it is worst from 1 to 2 s")])
def test_every_interval_is_looked_at_and_the_worst_is_told(shares, told_share, words, monkeypatch):
    """A conductivity that follows the temperature changes the share: no one time stands for the others."""
    result = solved(checkerboard(1e6, 0.5))
    given, said = iter(shares), []
    monkeypatch.setattr(contact_without_area.Contacts, "weight",
                        lambda *a, **k: None if (share := next(given)) is None else (share, "a", "b", np.zeros(3)))
    monkeypatch.setattr(contact_without_area, "_tell", lambda doc, found, when="": said.append((found[0], when)))
    e = result.electric
    steps = [(float(i), i + 1.0, lambda: e.electrical_conductivity, lambda i=i: np.asarray(e.current_density) * i)
             for i in range(len(shares))]
    contact_without_area.flag_history(result.doc, result.mesh, steps, result.terminals)
    assert said == [(told_share, words)]


# ----------------------------------------------------------------------------- a temperature difference

def thermoelectric(document, seebeck, warm=("300 K", "310 K"), transient=False, **terminals):
    for name, record in document["materials"].items():
        record.update(thermal_conductivity="2 W/(m K)", seebeck_coefficient=f"{seebeck[name]!r} V/K")
    document["physics"] = {"current": {
        "type": "thermoelectric.transient3d" if transient else "thermoelectric.steady3d", "initial_temperature": "300 K",
        "prescribed_temperature": dict(zip(("x0", "x1"), warm)), "iteration": {"temperature_tolerance": "1e-8 K"}, **terminals}}
    return _through_times(document, [0, 1, 3]) if transient else document


SHORTED = {"prescribed_electric_potential": {"x0": "0 V", "x1": "0 V"}}
DRIVEN = {"prescribed_electric_potential": {"x1": "0 V"}, "inward_current": {"x0": "1 mA"}}
S = {"good": 2e-4, "poor": 0.0}


@pytest.mark.parametrize("transient", [False, True], ids=["steady", "transient"])
@pytest.mark.parametrize("terminals", [SHORTED, DRIVEN], ids=["one voltage", "a given current"])
def test_a_thermoelectric_corner_is_told_and_changes_no_answer(terminals, transient, monkeypatch):
    """Between terminals at one voltage the temperature difference alone drives the current."""
    document = thermoelectric(checkerboard(1e6, 0.5), S, transient=transient, **terminals)
    result = solved(document)
    (note,) = told(result)
    assert note.path == PATH and "the conductors a and b meet only along an edge" in note.message
    for name, values in _untold(document, monkeypatch).items():
        assert values.tobytes() == result.arrays()[name].tobytes(), name


@pytest.mark.parametrize("warm, volts", [("300 K", "0 V"), ("317.3 K", "0.3 V"), ("317.3 K", "7.7 V")])
def test_a_body_at_one_temperature_and_one_voltage_is_not_told(warm, volts):
    """At 317.3 K the solve leaves current densities of 1e-314 A/m^2: taken for currents, they cross the corner with a share of 0.14
    to 0.27."""
    terminals = {"prescribed_electric_potential": {"x0": volts, **({"x1": volts} if volts == "7.7 V" else {})}}
    assert not told(solved(thermoelectric(checkerboard(1e6, 0.5), S, warm=(warm, warm), **terminals)))


def test_the_rounding_of_the_fields_is_no_current_and_a_small_current_is_one():
    """J is a difference of fields: 1e-15 of sigma (V + S T) / h is their last digits, 1e-9 of it a current, kept bit for bit."""
    from simcase.thermoelectric3d import _above_rounding
    mesh = solved(checkerboard(1e6, 0.5)).mesh
    cells, nodes = len(mesh.tets), mesh.num_nodes
    sigma, unit = np.full(cells, 1e6), 1e6 * (0.3 + 2e-4 * 300) / np.cbrt(mesh.volumes())
    current = np.outer(unit, [0.6, 0.0, 0.8])
    fields = sigma, np.full(cells, 2e-4), np.full(nodes, 0.3), np.full(nodes, 300.0)
    assert not _above_rounding(mesh, 1e-15 * current, *fields).any()
    assert np.array_equal(_above_rounding(mesh, 1e-9 * current, *fields), 1e-9 * current)


def _looks(document, monkeypatch):
    """What the judgement of ``document`` is asked with, what it finds, the mesh and the result."""
    asked, weight = [], contact_without_area.Contacts.weight

    def look(self, sigma, current, terminals, **more):
        asked.append(({key: set(np.ravel(nodes).tolist()) for key, nodes in terminals.items()}, more,
                      weight(self, sigma, current, terminals, **more), self.mesh))
        return asked[-1][2]
    monkeypatch.setattr(contact_without_area.Contacts, "weight", look)
    result = solved(document)
    (look,) = asked
    return *look, result


def test_the_faces_of_a_resistor_are_terminals_and_the_nodes_of_a_contact_are_passed_over(monkeypatch):
    """A current enters the body at both: what one side brings to such a node did not come over a corner."""
    bar = conduction([box("a", (0, 2), (0, 1), (0, 1)), box("b", (2, 4), (0, 1), (0, 1))], (4, 1, 1), 0.5)
    document = thermoelectric(bar, S, prescribed_electric_potential={"x0": "0 V"},
                              external_resistor={"boundaries": ["x0", "x1"], "resistance": "1 mOhm"},
                              contact={"joint": {"between": ["a", "b"], "electrical_contact_conductance": "1e9 S/m^2",
                                                 "thermal_contact_conductance": "1e5 W/(m^2 K)"}})
    terminals, more, _found, mesh, _result = _looks(document, monkeypatch)
    x = np.asarray(mesh.nodes)[:, 0]
    assert terminals == {name: set(np.flatnonzero(np.isclose(x, at)).tolist()) for name, at in (("x0", 0), ("x1", 4e-3))}
    assert set(more["skip"].tolist()) == set(np.flatnonzero(np.isclose(x, 2e-3)).tolist()) and more["rounds"]


def test_the_current_of_a_transient_is_the_engines():
    """The history holds the potential and the temperature; the current of an interval is made from them."""
    from simcase.thermoelectric3d import _fields_at
    document = thermoelectric(checkerboard(100, 0.5), {"good": 2e-4, "poor": -1e-4}, **SHORTED)
    document["materials"]["good"]["electrical_conductivity"] = LINEAR
    result = solved(document)
    sigma, current = _fields_at(result.mesh, result.inputs, result.electric_potential, result.temperature)
    solution = result.solution
    assert np.abs(sigma / solution.electrical_conductivity - 1).max() <= 1e-12
    assert np.abs(current - solution.current_density).max() <= 1e-9 * np.abs(solution.current_density).max()


@pytest.mark.parametrize("closed", [False, True], ids=["over an edge", "joined"])
def test_a_ring_of_two_thermoelectric_materials_without_a_current_at_its_terminal(closed, monkeypatch):
    """A current goes round in the ring and none through the terminal: it is measured by what goes round, the sum of |J| V over
    the length of the body, made here on its own."""
    boxes = [box("fill", (0, 3), (0, 2), (0, 2), "poor"), box("low", (0, 2), (0, 1), (0, 1)), box("bend", (0, 1), (0, 1), (1, 2)),
             box("high", (0, 2), (1, 2), (1, 2), "other"), box("end", (0, 1), (1, 2), (1, 2), "other")]
    boxes += [box("joint", (1, 2), (0, 1), (1, 2), "other")] if closed else []
    document = _materials(conduction(boxes, (3, 2, 2), 0.5, 1e-4), other=1e6)
    *_asked, found, mesh, result = _looks(thermoelectric(document, {"good": 2e-4, "other": -2e-4, "poor": 0.0},
                                                   prescribed_electric_potential={"x0": "0 V"}), monkeypatch)
    assert abs(result.solution.inward_current["x0"]) < 1e-9 and len(told(result)) == (not closed)
    if not closed:
        current = np.linalg.norm(result.solution.current_density, axis=1)
        ring = np.array([mesh.region_names[r] != "fill" for r in mesh.regions])
        round_it = (current * mesh.volumes())[ring].sum() / 2e-3
        # "low" and "high" share the line y = z = 1 mm beyond x = 1 mm: what the cells of "high" bring to its nodes came over it
        x, high = np.asarray(mesh.nodes), np.array([mesh.region_names[r] == "high" for r in mesh.regions])
        line = np.flatnonzero((x[:, 0] > 1.01e-3) & (x[:, 0] < 2.01e-3) & np.isclose(x[:, 1], 1e-3) & np.isclose(x[:, 2], 1e-3))
        brought = contact_without_area.Contacts(mesh).nodal(result.solution.current_density)[high]
        over = sum(abs(brought[np.sort(mesh.tets, axis=1)[high] == node].sum()) for node in line)
        assert len(line) and found[0] == pytest.approx(over / round_it, rel=1e-6) and 0.1 < found[0] < 1


# ----------------------------------------------------------------------------- 2D

def plane(shapes, size=(2, 2), poor=1.0, h=0.25, kind="electric.steady2d", potentials=None, **entry):
    """Rectangles ``(name, x, y, width, height, material)`` in mm on a ground of the poor material."""
    materials = {"good": dict(GOOD), "poor": {**GOOD, "electrical_conductivity": f"{poor!r} S/m"}}
    if kind == "electric.steady2d":
        materials = {name: {"electrical_conductivity": record["electrical_conductivity"]} for name, record in materials.items()}
    return {"openphysics": "0.3", "name": "Contact", "geometry": {"version": 1, "components": {"c": {
        "dimension": "2d", "length_unit": "mm", "depth": "1 mm", "background": {"material": "poor"},
        "domain": {"xmin": 0, "xmax": size[0], "ymin": 0, "ymax": size[1]},
        "features": [{"name": n, "type": "rect", "x": x, "y": y, "w": w, "h": v, "material": m} for n, x, y, w, v, m in shapes]}}},
        "materials": materials, "mesh": {"element_size": f"{h!r} mm"}, "physics": {"current": {
            "type": kind, "prescribed_electric_potential": potentials or {"left": "1 mV", "right": "0 V"}, **entry}}}


SQUARES = [("a", 0, 0, 1, 1, "good"), ("b", 1, 1, 1, 1, "good")]
HEATED = {"prescribed_temperature": {"left": "300 K", "right": "300 K"}}
FOLLOWS = {**HEATED, "initial_temperature": "300 K", "iteration": {"temperature_tolerance": "1e-6 K"}}


def _codes(result):
    return [d for d in result.summary()["diagnostics"] if d["code"] == CODE]


def _current(result):
    return abs(result.summary()["balance"]["outward_current_per_depth"]["right"]["value"])


@pytest.mark.parametrize("kind, entry", [("electric.steady2d", {}), ("joule.steady2d", HEATED), ("joule.temperature2d", FOLLOWS)])
def test_a_point_between_plane_conductors_is_told_and_changes_no_answer(kind, entry, monkeypatch):
    document = plane(SQUARES, kind=kind, **entry)
    if kind == "joule.temperature2d":
        for name, value in (("good", "1e6 S/m"), ("poor", "1 S/m")):
            document["materials"][name]["electrical_conductivity"] = {**LINEAR, "reference_conductivity": value}
    result = solved(document)
    (note,) = _codes(result)
    assert note["path"] == PATH and "the conductors a and b meet only at a point near (0.001, 0.001) m" in note["message"]
    assert "overlap or share a side there" in note["message"]
    monkeypatch.setattr(contact_without_area.Contacts, "weight", lambda *a, **k: None)
    silent = solved(document)
    assert not _codes(silent)
    for name, values in result.fields.items():
        assert np.asarray(values).tobytes() == np.asarray(silent.fields[name]).tobytes(), name


@pytest.mark.parametrize("ratio, warned, off", [(10, False, 0.089), (20, False, 0.235), (30, True, 0.376), (100, True, 1.14)])
def test_the_factor_of_20_holds_in_the_plane(ratio, warned, off):
    """Against the exact sqrt(s1 s2): the shares by which the current is too high are those of the tetrahedra."""
    result = solved(plane(SQUARES, poor=1e6 / ratio))
    exact = 1e-3 * 1e6 / ratio**0.5
    assert _current(result) / exact - 1 == pytest.approx(off, abs=0.03) and len(_codes(result)) == warned


@pytest.mark.parametrize("block, warned", [(1e5, True), (1e4, False)])
def test_the_share_of_1_percent_holds_in_the_plane(block, warned):
    """A bar with two lugs and a block that meets a corner of each: the exact current is the bar's without the block. It is 1.1 %
    off with a share of 5.7 %, and 0.12 % with one of 0.6 %."""
    lugs = [("bar", 0, 0, 4, 1, "good"), ("one", 0.5, 1, 0.5, 0.5, "good"), ("two", 2, 1, 0.5, 0.5, "good")]
    alone = plane(lugs, (4, 2.5), 1e-6)
    beside = plane([*lugs, ("block", 1, 1.5, 1, 0.5, "third")], (4, 2.5), 1e-6)
    beside["materials"]["third"] = {"electrical_conductivity": f"{block!r} S/m"}
    result = solved(beside)
    off = _current(result) / _current(solved(alone)) - 1
    assert len(_codes(result)) == warned and (off > 5e-3 if warned else off < 2e-3)


def test_a_given_current_behind_a_heater_is_told_in_the_plane(monkeypatch):
    document = plane([("heater", 0, 0, 4, 1, "third"), ("a", 4, 0, 1, 1, "good"), ("c", 5, 1, 1, 1, "good")], (6, 2), 1e-6,
                     potentials={"right": "0 V"}, inward_current_density={"left": "1e3 A/m^2"})
    document["materials"]["third"] = {"electrical_conductivity": "1e3 S/m"}
    terminals, _more, _found, mesh, result = _looks(document, monkeypatch)
    (note,) = _codes(result)
    assert "the conductors a and c meet only at a point" in note["message"]
    x = np.asarray(mesh.nodes)[:, 0]
    assert terminals["left"] == set(np.flatnonzero(x == 0).tolist())


def test_plane_conductors_that_are_well_drawn_or_carry_nothing_are_not_told():
    """A step, half a side, a line past the corner of an insulator, two conductors at one voltage, and insulators at a point."""
    line = [("wire", 0, 2, 4, 1, "good"), ("pad", 0, 0, 2, 1, "third"), ("other", 2, 1, 2, 1, "third")]
    for shapes, size, potentials in (
            ([("a", 0, 0, 2.5, 1, "good"), ("b", 2, 1, 2, 1, "good")], (4, 2), None),
            ([("a", 0, 0, 2, 1, "good"), ("b", 2, 0.5, 2, 1.5, "good")], (4, 2), None),
            (line, (4, 3), None), ([("a", 0, 0, 2, 1, "good"), ("b", 2, 1, 2, 1, "good")], (4, 2), {"bottom": "1 mV", "top": "1 mV"})):
        document = plane(shapes, size, 1e-9, potentials=potentials)
        document["materials"]["third"] = {"electrical_conductivity": "1e-6 S/m"}
        if not any(m == "third" for *_rest, m in shapes):
            del document["materials"]["third"]
        assert not _codes(solved(document)), shapes


def test_a_plane_chain_is_told_once_with_accept_strict_and_evidence(tmp_path, capsys):
    from simcase.cli import main
    document = plane(SQUARES, kind="joule.steady2d")
    del document["physics"]["current"]
    document["openphysics"] = "0.3/multiphysics.1"
    document["physics"] = {
        "current": {"type": "electric.steady2d", "prescribed_electric_potential": {"left": "1 mV", "right": "0 V"}},
        "heat": {"type": "thermal.steady2d", "prescribed_temperature": {"left": "300 K", "right": "300 K"}}}
    document["couplings"] = {"heating": {"from": "current.joule_power_density", "to": "heat.heat_source_density",
                                         "transfer": "same_mesh"}}
    source = tmp_path / "chain.json"
    source.write_text(json.dumps(document), encoding="utf-8")
    assert main(["run", str(source), "--strict", "-o", str(tmp_path / "strict")]) == 3
    result = run(Document.from_dict(document), verbose=False)
    assert [d["path"] for d in result.summary()["diagnostics"] if d["code"] == CODE] == [PATH]
    result.save(tmp_path / "run")
    capsys.readouterr()
    assert main(["evidence", str(tmp_path / "run")]) == 0 and CODE in capsys.readouterr().out
    document["physics"]["current"]["accept"] = {CODE: "checked by hand"}
    document["physics"]["heat"]["accept"] = {"W-SOURCE-RESOLUTION": "the heat is concentrated at the point"}
    source.write_text(json.dumps(document), encoding="utf-8")
    assert main(["run", str(source), "--strict", "-o", str(tmp_path / "accepted")]) == 0
