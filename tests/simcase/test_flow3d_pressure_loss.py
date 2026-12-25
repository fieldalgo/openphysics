# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mean_pressure`` and ``pressure_loss`` of the 3D flow documents (criteria PL-1 and PL-2 of 2026-12-24)."""
import numpy as np
import pytest

from simcase import Document, examples, flow2d, flow3d, run


def test_the_mean_over_uneven_faces_is_exact_for_a_linear_field():
    rng = np.random.default_rng(3)
    x, y = (np.concatenate([[0], np.sort(rng.uniform(0, 1, 6)), [1]]) for _ in "xy")
    nodes = np.array([(a, b, 0.3 * a - 0.7 * b) for a in x for b in y])              # a slanted rectangle, uneven triangles
    at = np.arange(64).reshape(8, 8)
    p, q, r, s = (at[i:i + 7, j:j + 7].ravel() for i, j in ((0, 0), (1, 0), (1, 1), (0, 1)))
    faces = np.concatenate([np.stack([p, q, r], 1), np.stack([p, r, s], 1)])
    field = 5 + nodes @ [2.0, -3.0, 0.4]
    assert flow3d.face_mean(nodes, faces, field) == pytest.approx(5 + 1.0 - 1.5 + 0.4 * (0.15 - 0.35), rel=1e-12)


def test_a_short_duct_between_two_sections():
    """400 um long, the whole loss is 1.6 % below the given 100 Pa: the ends. From 100 to 300 um it is that of the series."""
    duct = examples.document("flow_duct_stokes3d")
    component, flow = duct["geometry"]["components"]["duct"], duct["physics"]["flow"]
    component.update(length_unit="um", domain={"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 400})
    component["features"][0]["layers"][0]["thickness"] = 400
    del flow["prescribed_velocity"]["z0"]
    flow["traction"] = {"z0": ["0 Pa", "0 Pa", "100 Pa"], "z1": ["0 Pa", "0 Pa", "0 Pa"]}
    duct["mesh"]["element_size"] = "25 um"
    result = run(Document.from_dict(duct), verbose=False)
    assert result.pressure_loss["z0"]["z1"] == pytest.approx(98.4, abs=0.3)
    per_metre = flow2d.side_wall_factor(200e-6, 50e-6) * 12e-3 * result.volumetric_flow_rate["z1"] / (50e-6 * 200e-6**3)
    low, high = (result.section_mean_pressure((0, 0, z), (0, 0, 1)) for z in (100e-6, 300e-6))
    assert low - high == pytest.approx(per_metre * 200e-6, rel=4e-3)


def test_a_duct_under_a_given_pressure():
    """200 x 50 um, 1 mm long: the loss is the given 100 Pa within 1 %, the flow rate that of the exact series."""
    duct = examples.document("flow_duct_stokes3d")
    component, flow = duct["geometry"]["components"]["duct"], duct["physics"]["flow"]
    component.update(length_unit="um", domain={"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 50, "zmin": 0, "zmax": 1000})
    component["features"][0]["layers"][0]["thickness"] = 1000
    del flow["prescribed_velocity"]["z0"]
    flow["traction"] = {"z0": ["0 Pa", "0 Pa", "100 Pa"], "z1": ["0 Pa", "0 Pa", "0 Pa"]}
    duct["mesh"]["element_size"] = "25 um"
    result = run(Document.from_dict(duct), verbose=False)
    summary = result.summary()
    assert set(summary["mean_pressure"]) == {"z0", "z1"} and list(summary["pressure_loss"]) == ["z0"]
    loss = summary["pressure_loss"]["z0"]["z1"]
    assert loss["unit"] == "Pa" and loss["value"] == pytest.approx(100, rel=0.01)
    rate = summary["volumetric_flow_rate"]["z1"]["value"]
    assert flow2d.side_wall_factor(200e-6, 50e-6) * 12 * 1e-3 * 1e-3 * rate / (50e-6 * 200e-6**3) == pytest.approx(100, rel=0.01)
    assert any(line.startswith("pressure loss from 'z0' to 'z1': 99.") for line in result.log)


def test_a_closed_box_has_no_loss():
    box = examples.document("flow_duct_stokes3d")
    flow = box["physics"]["flow"]
    still = ["0 m/s"] * 3
    flow["prescribed_velocity"].update(z0=["1 mm/s", "0 m/s", "0 m/s"], z1=still)                  # a lid that slides
    del flow["traction"]
    box["geometry"]["components"]["duct"]["domain"]["zmax"] = box["geometry"]["components"]["duct"]["features"][0]["layers"][0]["thickness"] = 1
    summary = run(Document.from_dict(box), verbose=False).summary()
    assert summary["mean_pressure"] == {} and summary["pressure_loss"] == {}


def through(**flow):
    """The shipped duct, 1 x 1 x 2 mm on a coarse mesh."""
    duct = examples.document("flow_duct_stokes3d")
    component = duct["geometry"]["components"]["duct"]
    component["domain"]["zmax"] = component["features"][0]["layers"][0]["thickness"] = 2
    duct["mesh"]["element_size"] = "0.25 mm"
    duct["physics"]["flow"].update(flow)
    return duct


@pytest.mark.parametrize("force", [(0, 0, -9810), (0, 0, 9810)])
def test_the_weight_of_the_fluid_is_no_loss(force):
    """PF-1: against the same duct without the body force. The mean pressures are the solved ones."""
    bare, heavy = (run(Document.from_dict(through(**more)), verbose=False)
                   for more in ({}, {"body_force_density": [f"{f} N/m^3" for f in force]}))
    loss = bare.pressure_loss["z0"]["z1"]
    assert heavy.pressure_loss["z0"]["z1"] == pytest.approx(loss, rel=1e-6)
    mean = heavy.mean_pressure
    assert mean["z0"] - mean["z1"] == pytest.approx(loss - 2e-3 * force[2], rel=1e-6)
    line, = (x for x in heavy.log if x.startswith("pressure loss"))
    assert f"of which the body force makes {-2e-3 * force[2]:.6g} Pa" in line
    assert next(x for x in bare.log if x.startswith("pressure loss")).endswith("Pa (mean static pressures of the two faces)")


def test_no_loss_says_why():
    unnamed = through()
    del unnamed["physics"]["flow"]["traction"]
    result = run(Document.from_dict(unnamed), verbose=False)
    assert result.pressure_loss == {} and any("fluid leaves through a boundary without a name; name it in traction" in x for x in result.log)
    both = through()
    component, flow = both["geometry"]["components"]["duct"], both["physics"]["flow"]
    component["background"] = {"material": "water"}
    component["features"] = [{"name": "post", "type": "box", "material": None, "xmin": 0.25, "xmax": 0.75, "ymin": 0.25, "ymax": 0.75,
                              "zmin": 0.75, "zmax": 1.25}]
    component["boundary_tags"] = [{"tag": "ends", "select": {"boundary": {"any": ["z0", "z1"]}}}]
    still = ["0 m/s"] * 3
    flow["prescribed_velocity"] = {"ends": ["0 m/s", "0 m/s", "1 mm/s"], **dict.fromkeys(("x0", "x1", "y0", "y1", "post"), still)}
    del flow["traction"]
    result = run(Document.from_dict(both), verbose=False)
    assert result.pressure_loss == {} and any("as much fluid enters as leaves through 'ends'" in x for x in result.log)


def test_a_weight_across_the_duct_changes_the_flow_at_its_open_end_alone():
    """PF-1 was not met for an oblique force: the open end holds the pressure uniform over a face where the weight does not."""
    bare, heavy = (run(Document.from_dict(through(**more)), verbose=False)
                   for more in ({}, {"body_force_density": ["300 N/m^3", "-4000 N/m^3", "2000 N/m^3"]}))
    whole, inside = [], []
    for result, weight in ((bare, 0.0), (heavy, 2000 * 0.5e-3)):
        whole.append(result.pressure_loss["z0"]["z1"])
        first, second = (result.section_mean_pressure((0, 0, z), (0, 0, 1)) for z in (0.5e-3, 1e-3))
        inside.append(first - second + weight)
    assert 0.02 < whole[1] / whole[0] - 1 < 0.05 and inside[1] == pytest.approx(inside[0], rel=5e-3)


@pytest.mark.parametrize("length, told", [(1, True), (2, False)])
def test_a_flow_that_comes_back_through_the_outlet_is_told(length, told):
    """Behind a step half as high as the duct, at 80 mm/s, the eddy reaches an outlet 0.5 mm away and not one 1.5 mm away."""
    data = examples.document("flow_duct_navier_stokes3d")
    component, flow = next(iter(data["geometry"]["components"].values())), next(iter(data["physics"].values()))
    component["domain"]["zmax"] = length
    component["background"] = {"material": "water"}
    component["features"] = [{"name": "step", "type": "box", "material": None, "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.5, "zmin": 0, "zmax": 0.5}]
    still = ["0 m/s"] * 3
    flow["prescribed_velocity"] = {"z0": ["0 m/s", "0 m/s", "80 mm/s"], **dict.fromkeys(("x0", "x1", "y0", "y1", "step"), still)}
    data["mesh"]["element_size"] = "0.2 mm"
    result = run(Document.from_dict(data), verbose=False)
    assert "z1" in result.pressure_loss["z0"]
    assert any(line.startswith("fluid also enters through ") and "of the area of 'z1'" in line for line in result.log) is told
