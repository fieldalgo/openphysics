# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``W-CURRENT-RESOLUTION``: a steady current that turns or crowds faster than the elements can follow, in ``electric.steady2d``,
``joule.steady2d``, ``electric.steady3d`` and ``joule.steady3d`` and in the chains and loops of a multiphysics document.

Registered before the code: what is more than 5 % off is told, what is less than 1 % off is not, and no answer changes. The exact
answers, in squares of the sheet: a right-angled bend adds 1 - 2 ln(2)/pi = 0.55873 to its two arms; a step from width b to a b adds
((a^2 + 1)/a ln((1 + a)/(1 - a)) - 2 ln(4 a/(1 - a^2)))/pi (conformal maps)."""

import copy
import math
import re
from types import SimpleNamespace

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, contact_without_area, current_resolution, run  # noqa: E402

CODE = current_resolution.CODE
GOOD = {"electrical_conductivity": "1e6 S/m", "thermal_conductivity": "50 W/(m K)"}


def document(component, features, h, potentials, kind, **entry):
    return {"openphysics": "0.3", "name": "Current", "geometry": {"version": 1, "components": {"c": {
        "length_unit": "mm", "features": features, **component}}}, "materials": {"good": dict(GOOD)},
        "mesh": {"element_size": f"{h!r} mm"}, "physics": {"current": {"type": kind, "prescribed_electric_potential": potentials, **entry}}}


def plane(width, height, voids, h, potentials, kind="electric.steady2d", **entry):
    """A sheet ``width`` x ``height`` mm without the rectangles ``voids`` (x, y, w, h)."""
    features = [{"name": f"cut{i}", "type": "rect", "material": None, **dict(zip("xywh", v))} for i, v in enumerate(voids)]
    return document({"dimension": "2d", "depth": None, "domain": {"xmin": 0.0, "xmax": width, "ymin": 0.0, "ymax": height},
                     "background": {"material": "good"}, "finalize": "later_wins"}, features, h, potentials, kind, **entry)


def bend(h, **more):
    return plane(4.0, 4.0, [(0.0, 0.0, 3.0, 3.0)], h, {"left": "10 mV", "bottom": "0 V"}, **more)


def neck(h, **more):
    """0.2 mm of a sheet 2 mm wide, over 0.5 mm of its 8."""
    return plane(8.0, 2.0, [(3.75, 0.2, 0.5, 1.8)], h, {"left": "10 mV", "right": "0 V"}, **more)


def solid(boxes, size, h, potentials=None, kind="electric.steady3d", **entry):
    features = [{"name": name, "type": "box", "material": material, **{f"{a}{end}": v for a, span in zip("xyz", spans)
                                                                       for end, v in zip(("min", "max"), span)}}
                for name, material, *spans in boxes]
    return document({"dimension": "3d", "domain": {f"{a}{end}": v for a, s in zip("xyz", size) for end, v in (("min", 0), ("max", s))},
                     "background": {"material": None}}, features, h, potentials or {"x0": "10 mV", "x1": "0 V"}, kind, **entry)


def notched(h, **more):
    return solid([("bar", "good", (0, 6), (0, 1), (0, 2)), ("cut", None, (2.5, 3.5), (0, 1), (0.4, 2))], (6, 1, 2), h, **more)


def solved(given):
    return run(Document.from_dict(copy.deepcopy(given)), verbose=False)


def told(result):
    return [d for d in result.summary()["diagnostics"] if d["code"] == CODE]


def estimate(note):
    return float(re.search(r"off by an estimated ([\d.e+-]+) %", note["message"])[1]) / 100


def squares(result):
    """The resistance of a sheet, in squares: 10 mV over its current per metre of depth."""
    (terminal,) = {"bottom", "right"} & set(out := result.summary()["balance"]["outward_current_per_depth"])
    return 1e-2 * 1e6 / abs(out[terminal]["value"])


STEP = ((0.01 + 1) / 0.1 * math.log(1.1 / 0.9) - 2 * math.log(0.4 / 0.99)) / math.pi
BEND, NECK = 7 - 2 * math.log(2) / math.pi, 7.5 / 2 + 0.5 / 0.2 + 2 * STEP
COLD = {"prescribed_temperature": {"left": "300 K"}}


@pytest.mark.parametrize("given, exact, warned", [
    (neck(1.0), NECK, True), (neck(0.3, kind="joule.steady2d", **COLD), NECK, True), (neck(0.05), NECK, False),
    (bend(0.25), BEND, False), (bend(0.25, kind="joule.steady2d", **COLD), BEND, False)])
def test_the_estimate_is_near_the_exact_error(given, exact, warned):
    result = solved(given)
    error = exact / squares(result) - 1
    assert (error > 0.03) == warned and (error < 0.01) != warned
    notes = told(result)
    assert len(notes) == warned
    for note in notes:
        assert (note["path"], note["severity"]) == ("mesh.element_size", "warning")
        assert estimate(note) == pytest.approx(error, rel=0.35)


def test_the_advised_size_and_the_place():
    (note,) = told(solved(neck(0.8)))
    x, y = (float(v) for v in re.search(r"near \(([^,]+), ([^)]+)\) m", note["message"]).groups())
    assert 3e-3 < x < 5e-3 and y < 1e-3
    size = float(re.search(r"mesh.element_size of at most ([\d.e-]+) m", note["message"])[1])
    finer = solved(neck(size * 1e3))
    assert told(finer) == [] and abs(NECK / squares(finer) - 1) < 0.03


def test_a_bar_is_right_on_every_mesh():
    """A uniform current has no error, and a rectangle is asked for counts."""
    assert told(solved(solid([("bar", "good", (0, 6), (0, 1), (0, 1))], (6, 1, 1), 2.0))) == []
    rectangle = {"openphysics": "0.3", "name": "Rectangle", "materials": {}, "mesh": {"subdivision_count": [3, 2]},
                 "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0.0, "xmax": 1.0, "ymin": 0.0, "ymax": 1.0}},
                 "physics": {"current": {"type": "electric.steady2d", "electrical_conductivity": "2 S/m",
                                         "prescribed_electric_potential": {"left": "1 V", "right": "0 V"}}}}
    assert told(solved(rectangle)) == []
    rectangle["physics"]["current"].update(prescribed_electric_potential={"left": "0 V"}, inward_current_density={"bottom": "3 A/m^2"})
    (note,) = told(solved(rectangle))
    counts = [int(n) for n in re.search(r"at least \[(\d+), (\d+)\]", note["message"]).groups()]
    assert note["path"] == "mesh.subdivision_count" and counts[0] > 3 and counts[1] > 2
    rectangle["mesh"]["subdivision_count"] = counts
    assert told(solved(rectangle)) == []


def test_an_answer_far_off_is_not_given_a_number():
    """Added after review: a sheet 50 times as tall as wide said "4e+03 %" and asked for more triangles than a rectangle may have."""
    sheet = {"openphysics": "0.3", "name": "Sheet", "materials": {}, "mesh": {"subdivision_count": [2, 5]},
             "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0.0, "xmax": 0.02, "ymin": 0.0, "ymax": 1.0}},
             "physics": {"current": {"type": "electric.steady2d", "electrical_conductivity": "2 S/m",
                                     "prescribed_electric_potential": {"left": "0 V"}, "inward_current_density": {"bottom": "3 A/m^2"}}}}
    (note,) = told(solved(sheet))
    assert "more than 100 % by estimate" in note["message"]
    counts = [int(n) for n in re.search(r"at least \[(\d+), (\d+)\]", note["message"]).groups()]
    assert 2 * counts[0] * counts[1] <= 200_000
    doc = SimpleNamespace(si={"mesh": {"subdivision_count": [200, 300]}})
    path, words = current_resolution._advice(doc, None, 0, 2.0)
    most = [int(n) for n in re.search(r"up to \[(\d+), (\d+)\]", words).groups()]
    assert path == "mesh.subdivision_count" and "[400, 600]" in words and 120_000 < 2 * most[0] * most[1] <= 200_000


@pytest.mark.parametrize("sign", ["", "-"])
@pytest.mark.parametrize("kind", ["electric.steady2d", "joule.steady2d"])
def test_a_given_current_into_a_straight_strip_loses_nothing(kind, sign):
    """Added after review: the sign of a given current in the region documents."""
    given = plane(4.0, 1.0, [(1.0, 0.4, 0.2, 0.2)], 0.4, {"right": "0 V"}, kind, **({} if kind[0] == "e" else {"prescribed_temperature": {"right": "300 K"}}),
                  inward_current_density={"left": sign + "1e4 A/m^2"})
    given["geometry"]["components"]["c"]["features"][0]["material"] = "good"
    seen, shares = [], current_resolution.shares
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(current_resolution, "shares", lambda *a: seen.append(shares(*a)) or seen[-1])
        assert told(solved(given)) == []
    assert len(seen) == 1 and seen[0].sum() < 1e-20


def test_a_table_of_temperatures_is_not_judged(monkeypatch):
    """``joule.temperature2d`` on regions does not make this check, as its page says."""
    monkeypatch.setattr(current_resolution, "shares", lambda *a: pytest.fail("judged"))
    given = neck(1.0, kind="joule.temperature2d", prescribed_temperature={"left": "300 K", "right": "300 K"}, initial_temperature="300 K",
                 iteration={"relaxation_factor": 0.5, "temperature_tolerance": "1e-8 K", "relative_tolerance": 1e-10, "iteration_limit": 100})
    assert told(solved(given)) == []


def chain(loop):
    """The notched bar as the electric entry of a chain to its heat, and back where ``loop``."""
    given = notched(1.0)
    given["openphysics"] = "0.3/multiphysics.1"
    given["physics"]["heat"] = {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "300 K", "x1": "300 K"}}
    given["couplings"] = {"heating": {"from": "current.joule_power_density", "to": "heat.heat_source_density", "transfer": "same_mesh"}}
    if loop:
        given["couplings"]["back"] = {"from": "heat.temperature", "to": "current.temperature", "transfer": "same_mesh"}
        given["physics"]["current"]["initial_temperature"] = "300 K"
        given["materials"]["good"]["electrical_conductivity"] = {
            "model": "linear_resistivity", "reference_conductivity": "1e6 S/m", "reference_temperature": "300 K",
            "resistivity_temperature_coefficient": "4e-3 1/K", "valid": {"temperature": ["250 K", "500 K"]}}
        given["study"] = {"type": "single", "loops": [{
            "physics": ["current", "heat"], "method": "fixed_point", "max_iterations": 30, "relaxation": 1.0,
            "tolerance": {"port": "heat.temperature", "norm": "max_abs", "value": "1e-6 K"}}]}
    return given


@pytest.mark.parametrize("given", [notched(1.0), notched(1.0, kind="joule.steady3d", prescribed_temperature={"x0": "300 K"}), chain(False),
                                   chain(True)], ids=["electric", "joule", "chain", "loop"])
def test_solids_are_told_once_and_no_answer_changes(given, monkeypatch):
    result = solved(given)
    own = result.results["current"] if hasattr(result, "results") else result
    (note,) = told(own)
    assert estimate(note) > 0.05 and "'bar'" in note["message"]
    monkeypatch.setattr(current_resolution, "flag", lambda *a, **k: None)
    silent = solved(given)
    silent = silent.results["current"] if hasattr(silent, "results") else silent
    for name, values in own.arrays().items():
        assert values.tobytes() == silent.arrays()[name].tobytes(), name


def test_accept_and_a_contact_without_an_area():
    given = notched(1.0)
    given["physics"]["current"]["accept"] = {CODE: "a first look"}
    (note,) = told(solved(given))
    assert note["severity"] == "info" or note.get("acknowledged")
    corner = solved(solid([("a", "good", (0, 1), (0, 1), (0, 0.25)), ("b", "good", (1, 2), (1, 2), (0, 0.25))], (2, 2, 0.25), 0.5))
    codes = [d.code for d in corner.doc.diagnostics]
    assert contact_without_area.CODE in codes and CODE not in codes


def square(field, given=(), held=(0, 3), potential=None, conductivity=2.0):
    """``shares`` of two triangles of a unit square that hold the currents ``field``."""
    mesh = SimpleNamespace(num_nodes=4, nodes=np.array([[0.0, 0], [1, 0], [1, 1], [0, 1]]), triangles=np.array([[0, 1, 2], [0, 2, 3]]))
    return current_resolution.shares(mesh, conductivity, np.array(field, dtype=float), np.ones(4) if potential is None else potential, np.array(held), given)


def test_what_is_lost_at_the_sides():
    """By hand: a current of 1 A/m^2 along x leaves through the side x = 1, which is insulated, holds a potential or takes what is given."""
    along = [[1, 0], [1, 0]]
    assert square(along, held=(0, 1, 2, 3)).tolist() == [0, 0]
    assert square(along, [(np.array([[2, 1]]), -1.0)]).tolist() == pytest.approx([0, 0], abs=1e-15)
    # h j^2/sigma x length = 1/2, over 4 times the power 1/2
    assert square(along).tolist() == pytest.approx([0.25, 0])
    # the two meet at the diagonal: j = (1, 0) and (0, 0) lose 1/sqrt(2) a metre over sqrt(2) m, h = 1/sqrt(2), sigma 2 + 2
    lost = 0.5 * math.sqrt(2) * math.sqrt(0.5) / 4 / 2
    assert square([[1, 0], [0, 0]], held=(0, 1, 2, 3)).tolist() == pytest.approx([lost / (4 * 0.25)] * 2)
    # two materials: the sum of their conductivities counts, 2 + 6
    mixed = square([[1, 0], [0, 0]], held=(0, 1, 2, 3), conductivity=np.array([2.0, 6.0]))
    assert mixed.tolist() == pytest.approx([lost / 2 / (4 * 0.25)] * 2)
    # a field that is rounding of its potential is no current
    assert square([[1e-16, 0], [0, 1e-16]], potential=np.full(4, 1.0)).tolist() == [0, 0]
