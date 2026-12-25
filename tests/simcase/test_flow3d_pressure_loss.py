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
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    faces = np.unique(np.sort(np.concatenate([tets[:, f] for f in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])]), axis=1), axis=0)

    def section(z):
        return flow3d.face_mean(nodes, faces[np.all(np.abs(nodes[faces][:, :, 2] - z) < 1e-9, axis=1)], result.pressure)
    per_metre = flow2d.side_wall_factor(200e-6, 50e-6) * 12e-3 * result.volumetric_flow_rate["z1"] / (50e-6 * 200e-6**3)
    assert section(100e-6) - section(300e-6) == pytest.approx(per_metre * 200e-6, rel=4e-3)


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
