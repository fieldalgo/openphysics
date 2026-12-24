# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SATURATION``: a constant permeability past the flux density where real iron is saturated (``simcase.saturation``)."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run
from simcase.saturation import CODE, saturation_notes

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
