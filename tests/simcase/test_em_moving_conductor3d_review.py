"""em.moving_conductor3d: the fixes of an independent review, one failing case each.

- warnings under ``run --strict`` and ``accept`` in the physics entry;
- a uniform applied field the boundary cannot carry, refused;
- the sign of a DC coil's current;
- one motion region made of several bodies, and selecting a layer by its name.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, DocumentError, run
from simcase.cli import main

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
PLATE = EXAMPLES / "moving_conductor3d_plate_under_coil.json"
ALL_WALLS = ["left", "right", "bottom", "top", "z0", "z1"]


def plate_in_applied_field(walls=ALL_WALLS, field=("0 T", "0 T", "0.1 T"), size="10 mm"):
    data = json.loads(PLATE.read_text(encoding="utf-8"))
    p = data["physics"]["brake"]
    p.pop("coils")
    p["applied_flux_density"] = list(field)
    p["flux_walls"] = list(walls)
    data["mesh"]["element_size"] = size
    return data


def quiet_run(data):
    return run(Document.from_dict(data), verbose=False)


# ----------------------------------------------------------------------------- run --strict

def test_strict_counts_the_engine_warning_and_accept_acknowledges_it(tmp_path):
    data = plate_in_applied_field()          # the plate leaves through the left and right walls
    # the plate has one element through it (W-MOVING-THIN), acknowledged here: this test is about the engine's warning
    data["physics"]["brake"]["accept"] = {"W-MOVING-THIN": "one element through, not this test's subject"}
    (tmp_path / "exit.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "exit.json"), "-o", str(tmp_path / "a")]) == 3
    written = json.loads((tmp_path / "a" / "summary.json").read_text())
    assert [(d["code"], d["acknowledged"]) for d in written["diagnostics"] if d["severity"] == "warning"] == \
        [("W-MOVING-THIN", "one element through, not this test's subject"), ("W-MOVING-FLUX-WALL-EXIT", None)]
    data["physics"]["brake"]["accept"]["W-MOVING-FLUX-WALL-EXIT"] = "the walls are meant"
    (tmp_path / "accepted.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "accepted.json"), "-o", str(tmp_path / "b")]) == 0
    written = json.loads((tmp_path / "b" / "summary.json").read_text())
    assert [(d["code"], d["acknowledged"]) for d in written["diagnostics"] if d["severity"] == "warning"] == \
        [("W-MOVING-THIN", "one element through, not this test's subject"),
         ("W-MOVING-FLUX-WALL-EXIT", "the walls are meant")]


# ----------------------------------------------------------------------------- an applied field the boundary can carry

SPHERE = Path(__file__).with_name("moving_sphere_40mm.json")          # the shipped sphere at 40 mm throughout: the registered mesh


@pytest.mark.parametrize("walls", [["bottom", "top", "z0", "z1"], ["left", "right"]],
                         ids=["x faces natural", "only the x faces walls"])
def test_an_applied_field_at_an_angle_to_a_natural_face_is_refused(walls):
    with pytest.raises(DocumentError) as caught:
        quiet_run(plate_in_applied_field(walls=walls))
    assert caught.value.path == "physics.brake.flux_walls"
    assert "at an angle to applied_flux_density" in str(caught.value)


def test_with_every_face_a_wall_the_field_at_rest_is_the_one_written():
    data = plate_in_applied_field()
    data["physics"]["brake"]["motion"]["plate"]["translation"]["velocity"] = ["0 m/s", "0 m/s", "0 m/s"]
    r = quiet_run(data)
    B = np.asarray(r.magnetic_flux_density)
    assert np.abs(B - [0.0, 0.0, 0.1]).max() <= 1e-9 * 0.1


def test_the_rotating_body_in_a_transverse_field_needs_its_axial_faces_as_walls():
    data = json.loads(SPHERE.read_text(encoding="utf-8"))
    data["physics"]["spin"]["flux_walls"] = ["x0", "x1", "y0", "y1"]          # B along x, the z faces natural
    with pytest.raises(DocumentError) as caught:
        quiet_run(data)
    assert caught.value.path == "physics.spin.flux_walls" and "(0, 0, 1)" in str(caught.value)
    data["physics"]["spin"]["applied_flux_density"] = ["0 mT", "0 mT", "1 mT"]    # along the natural faces' normal
    r = quiet_run(data)
    # this field, along the spin axis, should give no loss at all: what the mesh makes of it is said
    assert [(w.code, w.path, bool(w.acknowledged)) for w in r.warnings] == [
        ("W-MOVING-RESOLUTION", "mesh.element_size", True),
        ("W-MOVING-AXIAL-FIELD", "physics.spin.motion.ball", False),
        ("W-MOVING-THIN", "physics.spin.motion.ball", True)]      # the false loss is the potential's error too
    from simcase.em_moving_conductor3d import axial_field_loss
    made = axial_field_loss(r.mesh, r.inputs.masks[0], r.inputs.electrical_conductivity, 0.6860126858,
                            np.array([0.0, 0.0, 1.0]), 1e-3)
    assert float(np.ravel(r.solved.body_loss)[0]) == pytest.approx(made, rel=0.03)


def test_the_exit_warning_with_an_applied_field_says_where_natural_faces_may_go():
    r = quiet_run(plate_in_applied_field())
    (found,) = [w for w in r.warnings if w.code == "W-MOVING-FLUX-WALL-EXIT"]
    assert "can be natural only where they are normal to the applied field" in found.message


# ----------------------------------------------------------------------------- the sign of a DC coil


def two_coils(left, right):
    data = json.loads(PLATE.read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = "8 mm"
    base = data["physics"]["brake"]["coils"]["solenoid"]
    coils = {}
    for name, x, current in (("left", "-20 mm", left), ("right", "20 mm", right)):
        coils[name] = {**copy.deepcopy(base), "center": [x, "0 mm"], "inner_radius": "4 mm", "outer_radius": "12 mm",
                       "current": current}
    data["physics"]["brake"]["coils"] = coils
    return data


def test_coils_of_opposite_current_make_a_brake_and_the_force_is_even_in_the_current():
    opposite = quiet_run(two_coils("1 A", "-1 A"))
    reversed_ = quiet_run(two_coils("-1 A", "1 A"))
    same = quiet_run(two_coils("1 A", "1 A"))
    assert np.array_equal(opposite.lorentz_force, reversed_.lorentz_force)
    assert opposite.lorentz_force[0, 0] < 0                    # it brakes
    assert not np.allclose(opposite.lorentz_force, same.lorentz_force, rtol=1e-3)


def test_a_zero_coil_current_is_refused():
    with pytest.raises(DocumentError) as caught:
        quiet_run(two_coils("1 A", "0 A"))
    assert caught.value.path == "physics.brake.coils.right.current" and "nonzero" in str(caught.value)


# ----------------------------------------------------------------------------- one region, several bodies


def two_plates(region):
    data = json.loads(PLATE.read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = "8 mm"
    stack = data["geometry"]["components"]["stack"]["features"][0]
    stack["layers"] = [{"name": "below", "thickness": 10, "material": "air"},
                       {"name": "lower", "thickness": 5, "material": "aluminium"},
                       {"name": "between", "thickness": 5, "material": "air"},
                       {"name": "upper", "thickness": 5, "material": "aluminium"},
                       {"name": "gap", "thickness": 5, "material": "air"},
                       {"name": "winding", "thickness": 10, "material": "air"},
                       {"name": "above", "thickness": 25, "material": "air"}]
    data["physics"]["brake"]["motion"]["plate"]["region"] = region
    return data


def test_a_material_of_two_layers_warns_and_a_layer_moves_alone():
    both = quiet_run(two_plates("aluminium"))
    (found,) = [w for w in both.warnings if w.code == "W-MOVING-BODIES"]
    assert found.path == "physics.brake.motion.plate.region" and "is 2 separate bodies" in found.message
    upper = quiet_run(two_plates("upper"))
    assert not [w for w in upper.warnings if w.code == "W-MOVING-BODIES"]
    assert upper.lorentz_force[0, 0] < 0 and upper.lorentz_force[0, 0] != both.lorentz_force[0, 0]
    z = np.asarray(upper.mesh.nodes)[np.asarray(upper.mesh.tets)][:, :, 2].mean(axis=1)
    speed = np.linalg.norm(np.asarray(upper.velocity).reshape(len(z), -1, 3), axis=2).max(axis=1)
    aluminium = np.asarray(upper.mesh.regions) == list(upper.mesh.region_names).index("aluminium")
    upper_tets, lower_tets = aluminium & (z > -0.005), aluminium & (z < -0.010)     # -5..0 mm, -15..-10 mm
    assert upper_tets.any() and lower_tets.any() and not (aluminium & ~upper_tets & ~lower_tets).any()
    assert np.all(speed[upper_tets] > 0) and np.all(speed[lower_tets] == 0)
    both_speed = np.linalg.norm(np.asarray(both.velocity).reshape(len(z), -1, 3), axis=2).max(axis=1)
    assert np.all(both_speed[aluminium] > 0)


def test_a_layer_of_a_material_that_does_not_conduct_is_refused():
    with pytest.raises(DocumentError) as caught:
        quiet_run(two_plates("between"))
    assert caught.value.path == "physics.brake.motion.plate.region" and "does not conduct" in str(caught.value)


# ----------------------------------------------------------------------------- what the numbers cover


def test_the_output_says_the_numbers_are_the_meshed_bodies(tmp_path):
    r = quiet_run(plate_in_applied_field())
    out = Path(r.save(tmp_path / "out"))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert "a model of part of a body" in summary["motions"]["plate"]["scope_note"]
    log = (out / "log.txt").read_text(encoding="utf-8")
    assert "forces, torques and losses are those of the meshed bodies" in log
    assert "13 to 22 % low" in summary["motions"]["plate"]["normal_force_note"]
    assert "note: the force normal to the velocity (a plate's lift) is not resolved" in log


# ----------------------------------------------------------------------------- motion not resolved


def test_fast_motion_warns_that_the_drag_may_be_high_and_strict_counts_it(tmp_path):
    data = plate_in_applied_field()
    data["physics"]["brake"]["motion"]["plate"]["translation"]["velocity"] = ["100 m/s", "0 m/s", "0 m/s"]
    data["physics"]["brake"]["accept"] = {"W-MOVING-FLUX-WALL-EXIT": "the walls are meant",
                                          "W-MOVING-THIN": "one element through, not this test's subject"}
    r = quiet_run(data)
    (found,) = [w for w in r.warnings if w.code == "W-MOVING-RESOLUTION"]
    pe = r.summary()["motion"]["peclet_max"]
    assert found.path == "mesh.element_size" and f"{pe:.3g}" in found.message and "+21.5 % at Peclet 0.70" in found.message and "+10.8 % at Peclet 0.38" in found.message
    (tmp_path / "fast.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "fast.json"), "-o", str(tmp_path / "a")]) == 3
    data["physics"]["brake"]["accept"]["W-MOVING-RESOLUTION"] = "a coarse look"
    (tmp_path / "accepted.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "accepted.json"), "-o", str(tmp_path / "b")]) == 0


def test_slow_motion_does_not_warn():
    r = quiet_run(plate_in_applied_field(size="10 mm"))
    assert r.summary()["motion"]["peclet_max"] < 0.25
    assert not [w for w in r.warnings if w.code == "W-MOVING-RESOLUTION"]


@pytest.mark.slow
def test_the_reviewed_case_223_m_per_s_on_5_mm_warns():
    # the case that had its drag 21.5 % high without a warning (Peclet 0.70, 2.24 skin cells)
    data = json.loads(PLATE.read_text(encoding="utf-8"))
    data["physics"]["brake"]["motion"]["plate"]["translation"]["velocity"] = ["223 m/s", "0 m/s", "0 m/s"]
    r = quiet_run(data)
    m = r.summary()["motion"]
    assert m["peclet_max"] == pytest.approx(0.70, abs=0.01) and m["skin_cells"] == pytest.approx(2.24, abs=0.01)
    assert [w.code for w in r.warnings] == ["W-MOVING-RESOLUTION"]


def test_either_of_two_layers_of_one_material_is_selected_by_name():
    lower = quiet_run(two_plates("lower"))
    z = np.asarray(lower.mesh.nodes)[np.asarray(lower.mesh.tets)][:, :, 2].mean(axis=1)
    speed = np.linalg.norm(np.asarray(lower.velocity).reshape(len(z), -1, 3), axis=2).max(axis=1)
    aluminium = np.asarray(lower.mesh.regions) == list(lower.mesh.region_names).index("aluminium")
    assert np.all(speed[aluminium & (z < -0.010)] > 0) and np.all(speed[aluminium & (z > -0.005)] == 0)
    assert not [w for w in lower.warnings if w.code == "W-MOVING-BODIES"]


# ----------------------------------------------------------------------------- the field along the spin axis

def test_the_loss_of_the_axial_field_on_one_tetrahedron_is_the_spread_of_its_points():
    """One tetrahedron: the best linear potential removes the mean of omega B r, and what is left is
    sigma (omega B)^2 V times the variance of r, r the vector from the axis; for the corners c_i that is
    sum_i |c_i - mean|^2 / 20 (uniform density in a simplex)."""
    from types import SimpleNamespace
    from simcase.em_moving_conductor3d import axial_field_loss
    corners = np.array([[0.3, 0.1, 0.0], [0.5, 0.0, 0.1], [0.2, 0.4, -0.1], [0.4, 0.2, 0.6]])
    mesh = SimpleNamespace(nodes=corners, tets=np.array([[0, 1, 2, 3]]))
    across = corners[:, :2] - corners[:, :2].mean(axis=0)
    volume = abs(np.linalg.det(corners[1:] - corners[0])) / 6.0
    expected = 3e7 * (20.0 * 0.4) ** 2 * volume * np.sum(across ** 2) / 20.0
    found = axial_field_loss(mesh, np.array([True]), np.array([3e7]), 20.0, np.array([0.0, 0.0, 1.0]), 0.4)
    assert found == pytest.approx(expected, rel=1e-12)


def test_an_applied_field_mostly_along_the_spin_axis_warns_and_can_be_accepted():
    data = json.loads(SPHERE.read_text(encoding="utf-8"))
    p = data["physics"]["spin"]
    p["applied_flux_density"] = ["1 mT", "0 mT", "3 mT"]
    p["accept"]["W-MOVING-AXIAL-FIELD"] = "to see the mesh loss"
    r = quiet_run(data)
    (found,) = [w for w in r.warnings if w.code == "W-MOVING-AXIAL-FIELD"]
    assert found.path == "physics.spin.motion.ball" and found.acknowledged == "to see the mesh loss"
    assert "Leave that part out of applied_flux_density" in found.message
    # without the axial part the example has 1.13e-4 W, so the share named is that of the rest of this loss
    total = float(np.ravel(r.solved.body_loss)[0])
    share = float(found.message.split("%")[0]) / 100.0
    assert total * (1.0 - share) == pytest.approx(1.13e-4, rel=0.04)


def test_the_axial_field_in_a_magnetic_body_is_the_solved_one():
    """In a sphere of relative permeability 10 the field is 3 mu_r / (mu_r + 2) = 2.5 times the applied one, and the loss that
    the mesh makes of its axial part 6.25 times that of a copper sphere: it was counted with the applied field."""
    from simcase.em_moving_conductor3d import _axial_field_in_body, axial_field_loss
    data = json.loads(SPHERE.read_text(encoding="utf-8"))
    copper = next(m for m in data["materials"].values() if "electrical_conductivity" in m)
    copper["relative_permeability"] = 10
    data["physics"]["spin"].update(applied_flux_density=["0 mT", "0 mT", "1.4 mT"], accept_peclet=True)
    r = quiet_run(data)
    axis, sigma = np.array([0.0, 0.0, 1.0]), r.inputs.electrical_conductivity
    field = _axial_field_in_body(r.mesh, r.inputs.masks[0], sigma, axis, r.solved)
    assert field == pytest.approx(2.5 * 1.4e-3, rel=0.1)                       # the walls are near: below the free sphere's
    made = axial_field_loss(r.mesh, r.inputs.masks[0], sigma, 0.6860126858, axis, field)
    assert float(np.ravel(r.solved.body_loss)[0]) == pytest.approx(made, rel=0.03)
    assert "W-MOVING-AXIAL-FIELD" in [w.code for w in r.warnings]
