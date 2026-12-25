# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SATURATION``: a constant permeability past the flux density where real iron is saturated (``simcase.saturation``)."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run
from simcase.saturation import CODE, largest_in_a_period, saturation_notes

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def solenoid(amperes, permeability=1000, unit=1.0):
    """A long iron rod in a coil, every side natural: H = I / length in the rod B = mu0 mu_r H."""
    side = {"dimension": "axisymmetric", "length_unit": "mm", "background": {"material": "air"},
            "domain": {"xmin": 0, "xmax": 6 * unit, "ymin": 0, "ymax": 10 * unit},
            "features": [{"name": "rod", "type": "rect", "x": 0, "y": 0, "w": 5 * unit, "h": 10 * unit, "material": "iron"},
                         {"name": "coil", "type": "rect", "x": 5 * unit, "y": 0, "w": unit, "h": 10 * unit, "material": "air"}]}
    return {"openphysics": "0.3", "name": "solenoid", "geometry": {"version": 1, "components": {"c": side}},
            "materials": {"air": {"relative_permeability": 1}, "iron": {"relative_permeability": permeability}},
            "physics": {"field": {"type": "em.magnetostatics2d", "conductors": {"coil": {"region": "coil", "current": f"{amperes * unit!r} A"}}}},
            "mesh": {"element_size": f"{unit / 4} mm"}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def told(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d for d in result.summary()["diagnostics"] if d["code"] == CODE]


@pytest.mark.parametrize("unit", [1e-3, 1.0, 1e4])
def test_a_rod_is_told_above_two_tesla_at_any_size(unit):
    """B = mu0 1000 I / 10 mm: 3.1 T at 25 A and 1.9 T at 15 A."""
    result, note = told(solenoid(25.0, unit=unit))
    assert [d["path"] for d in note] == ["materials.iron.relative_permeability"]
    size = np.linalg.norm(result.magnetic_flux_density, axis=1)
    assert size.max() == pytest.approx(4e-7 * np.pi * 1000 * 25 / 0.01, rel=0.03)
    assert f"up to {size.max():.3g} T" in note[0]["message"] and "100 % of region 'rod'" in note[0]["message"]
    assert "r = " in note[0]["message"] and "magnetic_material" in note[0]["message"]
    assert told(solenoid(15.0, unit=unit))[1] == []


def test_a_material_below_a_hundred_and_the_accept():
    assert told(solenoid(500.0, permeability=50))[1] == []
    data = solenoid(25.0)
    data["physics"]["field"]["accept"] = {CODE: "an iron-cobalt pole"}
    assert told(data)[1][0]["acknowledged"] == "an iron-cobalt pole"


def test_a_corner_is_not_a_saturated_region():
    field, volume = np.zeros((1000, 2)), np.ones(1000)
    field[:, 0] = 1.0
    field[:9] = 5.0
    given = dict(relative_permeability={"core": 500.0}, volume=volume, centers=np.zeros((1000, 2)), regions=np.zeros(1000, dtype=int),
                 region_names=["core"], region_materials={"core": "iron"}, axes=("x", "y"), advice="")
    assert saturation_notes(field, **given) == []
    field[:10] = 5.0
    assert len(saturation_notes(field, **given)) == 1


def test_the_iron_rod_example_in_3d():
    """H0 = 2e4 A/m: a constant 1000 gives 25 T where the example's curve gives 1.44 T."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    curve = json.loads((EXAMPLES / "magnetostatics_iron_rod_in_solenoid.json").read_text())
    constant = copy.deepcopy(curve)
    constant["materials"]["iron"] = {"relative_permeability": 1000}
    assert told(curve)[1] == []
    note, = told(constant)[1]
    assert note["path"] == "materials.iron.relative_permeability" and "Give the material its B-H curve" in note["message"]
    constant["physics"]["field"]["coils"]["solenoid"]["current"] = "0.5 A"
    assert told(constant)[1] == []


@pytest.mark.parametrize("change, words", [
    (lambda tree: tree["physics"]["field"]["coils"].update(second={
        **tree["physics"]["field"]["coils"]["solenoid"], "inner_radius": "2 mm", "outer_radius": "2.5 mm"}), "with 2 coils and conductors, only with one"),
    (lambda tree: tree["materials"].update(air={"relative_permeability": 1.05, "remanent_flux_density": ["0 T", "0 T", "0.1 T"]}),
     "beside permanent magnets")])
def test_no_curve_is_advised_where_the_document_would_be_refused(change, words):
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    tree = json.loads((EXAMPLES / "magnetostatics_iron_rod_in_solenoid.json").read_text())
    tree["materials"]["iron"] = {"relative_permeability": 1000}
    change(tree)
    note, = told(tree)[1]
    assert words in note["message"] and "Give the material" not in note["message"] and "at the field strength H" in note["message"]


def test_an_inrush_through_constant_iron_is_told_with_its_instant():
    """The example's curve gives 1.63 T and 20 A; a constant 1000 gave 14 T and 5.4 A without a word."""
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    tree = json.loads((EXAMPLES / "transient_eddy3d_saturable_rod_inrush.json").read_text())
    material, = [m for m, record in tree["materials"].items() if "bh_model" in record]
    del tree["materials"][material]["bh_model"]
    tree["materials"][material]["relative_permeability"] = 1000
    result, (note,) = told(tree)
    assert note["path"] == f"materials.{material}.relative_permeability" and "inrush" in note["message"]
    instant = float(note["message"].split("at t = ")[1].split(" s ")[0])
    assert instant in [pytest.approx(t, rel=1e-5) for t in result.time]
    # of the instants at which the whole rod is above 2 T, the one of the largest flux density
    largest = np.linalg.norm(result.magnetic_flux_density, axis=2).max()
    assert largest > 10 and f"up to {largest:.3g} T" in note["message"]


def test_a_moving_iron_plate_is_told():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    tree = json.loads((EXAMPLES / "moving_conductor3d_plate_under_coil.json").read_text())
    tree["mesh"]["element_size"] = "8 mm"
    assert told(tree)[1] == []
    tree["materials"]["aluminium"]["relative_permeability"] = 1000
    tree["physics"]["brake"]["coils"]["solenoid"]["current"] = "100000 A"
    tree["physics"]["brake"]["motion"]["plate"]["translation"]["velocity"] = ["0.1 m/s", "0 m/s", "0 m/s"]
    note, = told(tree)[1]
    assert note["path"] == "materials.aluminium.relative_permeability" and "em.moving_conductor3d takes no B-H curve" in note["message"]


def test_the_advised_constant_is_read_at_the_field_strength():
    """The rod of the solenoid: H stays 2.5e3 A/m, so the curve's own constant at H gives the curve's flux density at once."""
    curve = lambda h: 4e-7 * np.pi * h + 2.0 * h / (h + 800.0)
    first, _ = told(solenoid(25.0))
    h = np.linalg.norm(first.magnetic_field, axis=1)[np.asarray(first.mesh.regions) == list(first.mesh.region_names).index("rod")].mean()
    second, note = told(solenoid(25.0, permeability=curve(h) / (4e-7 * np.pi * h)))
    inside = np.asarray(second.mesh.regions) == list(second.mesh.region_names).index("rod")
    assert np.linalg.norm(second.magnetic_flux_density, axis=1)[inside].mean() == pytest.approx(curve(2.5e3), rel=0.03) and note == []


def ramp(data, amperes):
    """The solenoid with its current reached in two steps, and nothing that conducts."""
    data = copy.deepcopy(data)
    data["physics"] = {"field": {"type": "em.transient_eddy2d", "coils": {"coil": {"region": "coil", "turn_count": 100, "current": {
        "waveform": "table", "time": {"unit": "ms", "values": [0, 10, 20]}, "values": {"unit": "A", "values": [0, amperes / 100, 0]}}}}}}
    data["study"] = {"type": "transient", "time": {"unit": "ms", "values": [0, 5, 10, 15, 20]}}
    return data


def heated(data, amperes):
    """The solenoid at 1 Hz, whose rod hardly conducts."""
    data = copy.deepcopy(data)
    data["materials"]["iron"].update(electrical_conductivity="1 S/m", thermal_conductivity="50 W/(m K)")
    data["materials"]["air"]["thermal_conductivity"] = "0.03 W/(m K)"
    data["physics"] = {"field": {"type": "em.induction_heating_axisymmetric", "frequency": "1 Hz", "prescribed_temperature": {"right": "300 K"},
                                 "coils": {"coil": {"region": "coil", "turn_count": 1, "current": {"amplitude": f"{amperes} A"}}}}}
    return data


@pytest.mark.parametrize("change, when", [(ramp, " at t = 0.01 s"), (heated, ", the largest value in a period")])
def test_a_rod_is_told_in_time_and_at_a_frequency_as_at_rest(change, when):
    note, = told(change(solenoid(25.0), 25.0))[1]
    still, = told(solenoid(25.0))[1]
    assert note["path"] == "materials.iron.relative_permeability" and "takes no B-H curve" in note["message"]
    start = "100 % of region 'rod' is above 2 T"
    assert note["message"].startswith(start + when) and still["message"].startswith(start)
    peak = [message.split("(up to ")[1].split(" T")[0] for message in (note["message"], still["message"])]
    assert peak[0] == peak[1]
    assert told(change(solenoid(15.0), 15.0))[1] == []


@pytest.mark.parametrize("name, change, regions", [
    ("eddy_current_core_loss", lambda p: [c.update(current={"amplitude": "20 kA", **({"phase": "180 deg"} if i else {})})
                                          for i, c in enumerate(p["conductors"].values())], {"laminated"}),
    ("machine_cogging_12s8p", lambda p: [m.update(remanent_flux_density="5 T") for m in p["permanent_magnets"].values()], {"iron"}),
    ("machine_slotless_4pole", lambda p: [m.update(remanent_flux_density="5 T") for m in p["permanent_magnets"].values()], {"iron"})])
def test_the_planar_examples_are_told_only_when_driven_far_up(name, change, regions):
    tree = json.loads((EXAMPLES / f"{name}.json").read_text())
    assert told(tree)[1] == []
    change(next(iter(tree["physics"].values())))
    result, notes = told(tree)
    assert {d["path"].split(".")[1] for d in notes} == regions
    field = result.magnetic_flux_density
    sizes = largest_in_a_period(field) if name.startswith("eddy") else np.linalg.norm(field, axis=-1)
    assert all(2.0 < float(d["message"].split("(up to ")[1].split(" T")[0]) <= sizes.max() * 1.01 for d in notes)


def test_the_largest_value_in_a_period():
    rng = np.random.default_rng(1)
    t = np.linspace(0, 2 * np.pi, 3600, endpoint=False)
    for d in (2, 3):
        b = rng.normal(size=(50, d)) + 1j * rng.normal(size=(50, d))
        sampled = np.linalg.norm(np.real(b[None] * np.exp(-1j * t)[:, None, None]), axis=-1).max(axis=0)
        assert largest_in_a_period(b) == pytest.approx(sampled, rel=1e-5)


def test_the_worst_instant_is_found_across_blocks(monkeypatch):
    monkeypatch.setattr("simcase.saturation.BLOCK", 20)
    field = np.zeros((7, 10, 2))
    field[:, :, 0] = np.array([0, 1, 3, 2.5, 1, 2.9, 0])[:, None]
    note, = saturation_notes(field, {"core": 500.0}, np.ones(10), np.zeros((10, 2)), np.zeros(10, dtype=int), ["core"], {"core": "iron"},
                             axes=("x", "y"), advice="", moments=[f"t = {k} s" for k in range(7)])
    assert "at t = 2 s (up to 3 T" in note.message


@pytest.mark.parametrize("name", ["eddy_current_coaxial_line", "induction_rod_in_solenoid"])
def test_a_3d_body_at_a_frequency(name):
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")
    tree = json.loads((EXAMPLES / f"{name}.json").read_text())
    assert told(tree)[1] == []
    tree["materials"]["copper"]["relative_permeability"] = 500
    entry = next(iter(tree["physics"].values()))
    for source in (entry.get("coils") or entry.get("conductors")).values():
        source["current"] = "50 kA"
    notes = told(tree)[1]
    assert notes and all(d["path"] == "materials.copper.relative_permeability" and "largest value in a period" in d["message"] for d in notes)
