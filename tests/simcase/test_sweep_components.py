# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A sweep of one component of a vector: the inlet speed of a cooled plate, a traction, a prescribed displacement.

Pre-registered checks (fixed before the code; docs/packages/simcase/multiphysics_document.md):

- C1: every point equals the single document with that component written by hand, bit for bit.
- C2: a point differs from the document in that one leaf.
- C3: the cooled plate's heat: the net enthalpy outflow equals the heat that enters within 1e-3, and over rho c Q it
  is q A / (rho c U H W) within 5 % at 0.2 and 0.4 m/s (walls without loss, no conduction back through the inlet).
- C4: its push on the walls. Both ends are on rollers along x and one side only along y and z, so the volume integrals
  of sigma_yy, sigma_zz and eps_xx vanish and R = E alpha A (volume mean of the rise): 1e-8. Faster air: cooler, less R.
- C5: a traction t on the free end of the strip: u grows by t L (1 + nu)(1 - 2 nu)/(E (1 - nu)) in plane strain: 1e-8.
- C6: what is no component is refused before any mesh, in words that give the path to write.
- C8: sweep.csv, ``simcase evidence`` and Studio's check read such a sweep as any other.
- C9: ``sweep_point`` takes a component of a single-physics document.
- C10: an accepted warning stays accepted at every point, with the numbers of that point.
- C11: a speed at which the flow has no answer is refused and the other points are solved.
"""

import copy
import csv
import functools

import numpy as np
import pytest

from simcase import Document, DocumentError, multiphysics, run, sweep_point
from simcase.optimization import OptimizationError, _variables
from simcase.parameter_fit import FitError, _parameters
from simcase.result_evidence import EvidenceError, evidence, render_text
from simcase.sweep import about_a_vector
from simcase.uncertainty_analysis import UncertaintyError, _resolve

from test_multiphysics_sweep import _said, assert_same, read, strip, swept

INLET = 'physics.cooling.flow.prescribed_velocity["stack.air.domain.x0"]'
PULL = "physics.structure.traction.right"
HELD = "physics.structure.prescribed_displacement.left"
E, ALPHA, AREA = 69e9, 23.6e-6, 4e-3 * 1e-3               # the cold plate: Pa, 1/K, m^2 across x


def plate():
    tree = read("examples/simcase/multiphysics_cold_plate3d.json")
    tree["mesh"]["element_size"] = "1 mm"
    return tree


def pulled():
    tree = strip()
    tree["physics"]["structure"]["traction"] = {"right": ["0 Pa", "0 Pa"]}
    return tree


def by_hand(tree, keys, text):
    """The single document with one leaf written by hand, without ``simcase.sweep``."""
    tree = copy.deepcopy(tree)
    node = tree
    for key in keys[:-1]:
        node = node[key]
    assert isinstance(node[keys[-1]], str)
    node[keys[-1]] = text
    tree["study"] = {"type": "single"}
    return tree


def differences(a, b, path=()):
    if isinstance(a, dict) and isinstance(b, dict) and list(a) == list(b):
        return [d for k in a for d in differences(a[k], b[k], (*path, k))]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [d for i in range(len(a)) for d in differences(a[i], b[i], (*path, i))]
    return [] if type(a) is type(b) and a == b else [path]


SPEEDS = (0.1, 50, 0.2, 0.4)                               # m/s; the flow has no answer at 50 m/s on this mesh
SPEED_KEYS = ("physics", "cooling", "flow", "prescribed_velocity", "stack.air.domain.x0", 0)


@pytest.fixture(scope="module")
def cooled(tmp_path_factory):
    out = tmp_path_factory.mktemp("cooled") / "sweep"
    return multiphysics.run(Document.from_dict(swept(plate(), INLET + "[0]", "m/s", SPEEDS)), verbose=False, outdir=out), out


def test_c1_c11_the_speeds_that_have_an_answer_are_the_documents_written_by_hand(cooled, tmp_path):
    found, out = cooled
    assert [p["status"] for p in found.points] == ["done", "refused", "done", "done"]
    bad = found.points[1]
    assert (bad["authored"], bad["code"], bad["path"]) == ("50 m/s", "E-DOMAIN", "physics.cooling")
    assert "iteration does not converge" in bad["message"] and not (out / "point_0001").exists()
    for i in (0, 2, 3):
        tree = by_hand(plate(), SPEED_KEYS, f"{SPEEDS[i]} m/s")
        assert_same(out / f"point_{i:04d}", run(Document.from_dict(tree), verbose=False).save(tmp_path / str(i)))


def _volume_mean_rise(folder):
    with np.load(folder / "structure" / "fields.npz") as data:
        corners = data["node_coordinates"][data["tetrahedra"]]
        volume = np.abs(np.linalg.det(corners[:, 1:] - corners[:, :1])) / 6
        return float(np.average(data["temperature"][data["tetrahedra"]].mean(axis=1), weights=volume)) - 300.0


def test_c3_c4_the_heat_and_the_push_on_the_walls_follow_the_speed(cooled):
    _, out = cooled
    rises, pushes = [], []
    for i in (0, 2, 3):
        folder = out / f"point_{i:04d}"
        heat = read(folder / "cooling" / "summary.json")
        outflow = sum(v["value"] for v in heat["outward_enthalpy_flow"].values())
        assert outflow == pytest.approx(sum(v["value"] for v in heat["inward_heat_rate"].values()), rel=1e-3)
        if SPEEDS[i] >= 0.2:
            capacity = 1190.0 * SPEEDS[i] * 4e-3 * 2e-3    # W/K carried by the air
            assert outflow / capacity == pytest.approx(1000.0 * 10e-3 * 4e-3 / capacity, rel=0.05)
        rises.append(_volume_mean_rise(folder))
        push = read(folder / "structure" / "summary.json")["reaction_force_by_support"]
        pushes.append(push["left"]["values"][0])
        assert pushes[-1] == pytest.approx(E * ALPHA * AREA * rises[-1], rel=1e-8)
        assert push["right"]["values"][0] == pytest.approx(-pushes[-1], rel=1e-8)
    assert rises[0] > rises[1] > rises[2] > 0 and pushes[0] > pushes[1] > pushes[2]


def test_c8_c10_the_files_and_the_accepted_warnings_are_those_of_each_point(cooled):
    found, out = cooled
    rows = list(csv.reader((out / "sweep.csv").read_text(encoding="utf-8").splitlines()))
    assert rows[0][0] == "value [m/s]" and [r[:2] for r in rows[1:]] == [
        ["0.1", "done"], ["50.0", "refused"], ["0.2", "done"], ["0.4", "done"]]
    reason = plate()["physics"]["cooling"]["accept"]["W-TEMPERATURE-OUTSIDE-DATA"]
    words = set()
    for i in (0, 2, 3):
        (told,) = [d for d in read(out / f"point_{i:04d}" / "summary.json")["diagnostics"]
                   if d["code"] == "W-TEMPERATURE-OUTSIDE-DATA"]
        assert told["acknowledged"] == reason              # the reason written for one speed holds at all of them
        words.add(told["message"])
        assert told["message"] in " ".join(render_text(evidence(out / f"point_{i:04d}")).split())
    assert len(words) == 3                                 # and each point says its own numbers
    with pytest.raises(EvidenceError, match="holds a sweep"):
        evidence(out)


def test_c8_studio_checks_such_a_sweep_and_does_not_run_it():
    api = pytest.importorskip("simcase.studio.multiphysics_api")
    tree = swept(pulled(), PULL + "[0]", "MPa", [1, 2])
    reply = api.validation_payload(tree)
    assert reply["ok"] is True and reply["run_refusal"]


CASES = {
    "traction": (PULL + "[0]", "MPa", ("traction", "right", 0), ["0 MPa", "1 MPa", "2 MPa"]),
    "displacement": (HELD + ".x", "um", ("prescribed_displacement", "left", "x"), ["0 um", "1 um", "2 um"]),
}


@pytest.mark.parametrize("case", CASES)
def test_c1_c2_a_component_of_a_load_and_of_a_held_side(case, tmp_path):
    parameter, unit, keys, texts = CASES[case]
    tree = swept(pulled(), parameter, unit, [0, 1, 2])
    found = multiphysics.run(Document.from_dict(tree), verbose=False, outdir=tmp_path / "s")
    assert tree == swept(pulled(), parameter, unit, [0, 1, 2])
    base = {**pulled(), "study": {"type": "single"}}
    for i, text in enumerate(texts):
        assert set(found.points[i]["reused"]) == ({"dc", "heat"} if i else set())
        hand = by_hand(pulled(), ("physics", "structure", *keys), text)
        assert_same(tmp_path / "s" / f"point_{i:04d}", run(Document.from_dict(hand), verbose=False).save(tmp_path / str(i)))
        changed = differences(base, read(tmp_path / "s" / f"point_{i:04d}" / "model.json"))
        assert changed == [("physics", "structure", *keys)]


def test_c5_a_pull_moves_the_free_end_by_the_plane_strain_law(tmp_path):
    tree = swept(pulled(), PULL + "[0]", "MPa", [0, 1, 2])
    multiphysics.run(Document.from_dict(tree), verbose=False, outdir=tmp_path / "s")

    def end(i):
        with np.load(tmp_path / "s" / f"point_{i:04d}" / "structure" / "fields.npz") as a:
            x = a["node_coordinates"][:, 0]
            return a["displacement"][x == x.max(), 0]
    for i, pull in ((1, 1e6), (2, 2e6)):
        law = pull * 1e-3 * (1 + 0.25) * (1 - 2 * 0.25) / (1e10 * (1 - 0.25))
        assert end(i) - end(0) == pytest.approx(law, rel=1e-8)


def with_traction(value, name="right"):
    tree = strip()
    tree["physics"]["structure"]["traction"] = {name: value}
    return tree


REFUSED = [
    (plate, INLET, "is a vector, and a sweep varies one component; its components are numbered from 0: " + INLET + "[0] to [2]"),
    (plate, INLET + "[3]", "names no component of " + INLET + "; its components are numbered from 0: " + INLET + "[0] to [2]"),
    (plate, INLET + "[-1]", INLET + "[0] to [2]"),
    (plate, INLET + "[1.5]", INLET + "[0] to [2]"),
    (plate, INLET + ".x", INLET + "[0] to [2]"),
    (plate, "physics.cooling.flow.prescribed_velocity.stack.air.domain.x0[0]", "is written in quotes: " + INLET + "[0]"),
    (plate, "physics.cooling.inward_heat_flux.z0[0]", "is one value and has no components; sweep physics.cooling.inward_heat_flux.z0"),
    (pulled, PULL, PULL + "[0] to [1]"),
    (pulled, HELD, f"is a vector, and a sweep varies one component; the components given there are {HELD}.x"),
    (pulled, HELD + ".y", f"the components given there are {HELD}.x"),
    (pulled, HELD + "[0]", f"the components given there are {HELD}.x"),
    (lambda: with_traction({"unit": "Pa", "values": [0, 0]}), PULL + "[0]", "write it as a list of texts, each with its unit"),
    (lambda: with_traction({"unit": "Pa", "values": [0, 0]}), PULL + ".values[0]", "write it as a list of texts, each with"),
    (lambda: with_traction({"value": ["0 Pa", "0 Pa"], "accept": {"W-MAGNITUDE": "known"}}), PULL + "[0]",
     "its accept in physics.structure.accept"),
    (lambda: with_traction({"value": ["0 Pa", "0 Pa"], "accept": {"W-MAGNITUDE": "known"}}), PULL + ".value[0]",
     "its accept in physics.structure.accept"),
]


@pytest.mark.parametrize("tree, parameter, words", REFUSED)
def test_c6_what_is_no_component_is_refused_in_words(tree, parameter, words):
    unit = "m/s" if parameter.startswith("physics.cooling") else "Pa"
    code, where, message = _said(swept(tree(), parameter, unit, [1, 2]))
    assert (code, where) == ("E-CONTRACT", "study.parameter") and words in message, message


def test_c6_the_unit_is_that_of_the_vector():
    code, where, _ = _said(swept(plate(), INLET + "[0]", "Pa", [1, 2]))
    assert (code, where) == ("E-UNIT-DIMENSION", "study.values.unit")


ARM = "examples/simcase/elastic_arm3d.json"


@functools.lru_cache(maxsize=None)
def arm():
    tree = read(ARM)
    tree["mesh"]["element_size"] = "4 mm"
    return tree


def test_c9_sweep_point_takes_a_component_of_a_single_physics_document():
    tree = arm()
    name = next(iter(tree["physics"]))
    path = f"physics.{name}.traction.right[2]"
    point = sweep_point(tree, path, "-2 MPa")
    assert differences(tree, point) == [("physics", name, "traction", "right", 2)]
    hand = copy.deepcopy(tree)
    hand["physics"][name]["traction"]["right"][2] = "-2 MPa"
    assert point == hand
    one, two = (run(Document.from_dict(t), verbose=False).arrays() for t in (point, hand))
    assert all(np.asarray(one[k]).tobytes() == np.asarray(two[k]).tobytes() for k in one)
    with pytest.raises(DocumentError) as caught:
        sweep_point(tree, f"physics.{name}.traction.right", "-2 MPa")
    assert caught.value.path == "parameter" and f"{path[:-3]}[0] to [2]" in str(caught.value)
    with pytest.raises(DocumentError) as caught:
        sweep_point(tree, path, "-2 K")
    assert caught.value.code == "E-UNIT-DIMENSION"


def test_a_name_with_dots_takes_a_component_as_it_takes_a_value():
    """``physics.<entry>.<key>.<name>[<n>]``: everything between the key and the number is the name."""
    tree = arm()
    name = next(iter(tree["physics"]))
    tree = copy.deepcopy(tree)
    tree["physics"][name]["traction"] = {"arm.x1": ["0 Pa", "0 Pa", "0 Pa"], "arm.x1[0]": "never read"}
    for path in (f"physics.{name}.traction.arm.x1[1]", f'physics.{name}.traction["arm.x1"][1]'):
        point = sweep_point(tree, path, "1 Pa", check=False)
        assert differences(tree, point) == [("physics", name, "traction", "arm.x1", 1)]
    # a key that is the whole remainder is that key, as before
    from simcase.sweep import _spellings
    assert _spellings(tree, f"physics.{name}.traction.arm.x1[0]")[0][-1] == "arm.x1[0]"


def test_an_object_with_a_profile_is_no_vector_of_named_components():
    """``flow.transient_navier_stokes2d`` takes ``["1 m/s", "0 m/s"]`` or an object with a profile at an inlet."""
    tree = {"physics": {"f": {"type": "flow.transient_navier_stokes2d", "prescribed_velocity": {
        "left": {"profile": "uniform", "mean_velocity": ["1 m/s", "0 m/s"]}}}}}
    path = "physics.f.prescribed_velocity.left"
    for refused in (path, path + "[0]"):
        with pytest.raises(DocumentError) as caught:
            sweep_point(tree, refused, "1 m/s", check=False)
        assert f"is written as an object; a component in it is swept as {path}.mean_velocity[0]" in str(caught.value)
    point = sweep_point(tree, path + ".mean_velocity[0]", "2 m/s", check=False)
    assert differences(tree, point) == [("physics", "f", "prescribed_velocity", "left", "mean_velocity", 0)]


@pytest.mark.parametrize("tail", ["", "[3]"])
def test_the_drivers_refuse_a_vector_and_a_component_it_does_not_have_with_the_path_to_write(tail):
    tree = arm()
    path = f"physics.{next(iter(tree['physics']))}.traction.right{tail}"
    entry = {"name": "t", "path": path, "lower": "-2 MPa", "upper": "-1 MPa"}
    for error, call in ((OptimizationError, lambda: _variables({"variables": [entry]}, tree)),
                        (UncertaintyError, lambda: _resolve(tree, path, "inputs[0].path")),
                        (FitError, lambda: _parameters({"parameters": [entry]}, tree))):
        with pytest.raises(error, match=r"right\[0\] to \[2\]") as caught:
            call()
        assert caught.value.spec_path.endswith("[0].path")


def test_a_value_of_one_number_stays_one_where_a_list_may_stand():
    """``mechanics.random_vibration3d`` reads one damping ratio, or one per mode."""
    tree = {"physics": {"s": {"type": "mechanics.random_vibration3d", "modal_damping_ratio": 0.02}}}
    path = "physics.s.modal_damping_ratio"
    assert not about_a_vector(tree, path)
    assert _resolve(tree, path, "inputs[0].path")[1] == "modal_damping_ratio"


def held(component):
    """A held side under a name with dots, in a type that names its components."""
    return {"physics": {"s": {"type": "mechanics.plasticity3d", "prescribed_displacement": {"top.z1": component}}}}


def refusal(tree, path):
    with pytest.raises(DocumentError) as caught:
        sweep_point(tree, path, "1 mm", check=False)
    return str(caught.value)


def test_a_component_by_name_is_one_the_kind_has_and_one_that_is_given():
    top = 'physics.s.prescribed_displacement["top.z1"]'
    tree = held({"x": "0 mm", "q": "0 mm"})
    for path in ("physics.s.prescribed_displacement.top.z1.x", top + ".x"):      # the dotted name as well
        assert differences(tree, sweep_point(tree, path, "1 mm", check=False)) == [
            ("physics", "s", "prescribed_displacement", "top.z1", "x")]
    words = refusal(tree, top + ".q")                                            # no component of the kind
    assert f"names no component of {top}; the components given there are {top}.x" in words and "quotes" not in words
    for nothing in (None, True):
        assert f"the components given there are {top}.y" in refusal(held({"x": nothing, "y": "0 mm"}), top + ".x")


def test_the_bounds_of_a_range_are_no_components():
    tree = read("examples/simcase/joule_strip_warmup3d.json")
    (name,) = tree["physics"]
    path = f"physics.{name}.electric_potential_window"
    assert isinstance(tree["physics"][name]["electric_potential_window"], list)
    assert f"{path} is a range [lower, upper], not a vector with components" in refusal(tree, path + "[0]")
