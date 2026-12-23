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
    (tmp_path / "exit.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "exit.json"), "-o", str(tmp_path / "a")]) == 3
    written = json.loads((tmp_path / "a" / "summary.json").read_text())
    assert [(d["code"], d["acknowledged"]) for d in written["diagnostics"] if d["severity"] == "warning"] == \
        [("W-MOVING-FLUX-WALL-EXIT", None)]
    data["physics"]["brake"]["accept"] = {"W-MOVING-FLUX-WALL-EXIT": "the walls are meant"}
    (tmp_path / "accepted.json").write_text(json.dumps(data))
    assert main(["run", "--strict", str(tmp_path / "accepted.json"), "-o", str(tmp_path / "b")]) == 0
    written = json.loads((tmp_path / "b" / "summary.json").read_text())
    assert [(d["code"], d["acknowledged"]) for d in written["diagnostics"] if d["severity"] == "warning"] == \
        [("W-MOVING-FLUX-WALL-EXIT", "the walls are meant")]


# ----------------------------------------------------------------------------- an applied field the boundary can carry

SPHERE = EXAMPLES / "moving_conductor3d_rotating_sphere.json"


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
    assert quiet_run(data).summary()["warnings"] == []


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
