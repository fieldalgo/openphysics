"""W-MOVING-THIN of em.moving_conductor3d: a motion region with fewer than two elements through its thinnest
direction. On a 4 mm copper plate under a coil with 5 mm cells the drag was +12.2 % with one element through
it and +3.6 % with two, and before this warning nothing said so (the run exited 0 under --strict).
"""
import copy
import json

import pytest

meshloom = pytest.importorskip("meshloom")

from simcase import Document, run  # noqa: E402

PLATE = {"openphysics": "0.3", "name": "Copper plate under a coil",
         "geometry": {"version": 1, "components": {"stack": {
             "dimension": "3d", "length_unit": "mm",
             "domain": {"xmin": -30, "xmax": 30, "ymin": -30, "ymax": 30, "zmin": -20, "zmax": 40},
             "background": {"material": None},
             "features": [{"name": "layers", "type": "layers", "z0": -20, "layers": [
                 {"name": "below", "thickness": 16, "material": "air"},
                 {"name": "plate", "thickness": 4, "material": "copper"},
                 {"name": "gap", "thickness": 4, "material": "air"},
                 {"name": "winding", "thickness": 10, "material": "air"},
                 {"name": "above", "thickness": 26, "material": "air"}]}]}}},
         "materials": {"copper": {"electrical_conductivity": "5.8e7 S/m"}, "air": {}},
         "physics": {"brake": {"type": "em.moving_conductor3d",
                               "motion": {"plate": {"region": "copper",
                                                    "translation": {"velocity": ["0.01 m/s", "0 m/s", "0 m/s"]}}},
                               "coils": {"c": {"type": "solenoid", "center": ["0 mm", "0 mm"], "inner_radius": "6 mm",
                                               "outer_radius": "14 mm", "zmin": "4 mm", "zmax": "14 mm", "turns": 100,
                                               "current": "10 A"}},
                               "flux_walls": ["bottom", "top", "z0", "z1"]}},
         "mesh": {"element_size": "5 mm"}}


def _plate(sublayers=1):
    data = copy.deepcopy(PLATE)
    layers = data["geometry"]["components"]["stack"]["features"][0]["layers"]
    layers[1:2] = [{"name": f"plate{k}", "thickness": 4 / sublayers, "material": "copper"} for k in range(sublayers)]
    return data


def test_one_element_through_the_plate_warns_and_strict_refuses(tmp_path, capsys):
    result = run(Document.from_dict(_plate(1)), verbose=False)
    (found,) = [w for w in result.warnings if w.code == "W-MOVING-THIN"]
    assert found.path == "physics.brake.motion.plate"
    assert "'copper' is 4 mm thick along z" in found.message and "about 1 element(s) through its thickness" in found.message
    assert "fewer than 2" in found.message and "+12.2 % with one" in found.message
    from simcase.cli import main
    path = tmp_path / "plate.json"
    path.write_text(json.dumps(_plate(1)), encoding="utf-8")
    assert main(["run", "--strict", str(path), "--out", str(tmp_path / "out")]) == 3
    assert "W-MOVING-THIN" in capsys.readouterr().err


def test_two_elements_through_do_not_warn_and_accept_acknowledges_one():
    result = run(Document.from_dict(_plate(2)), verbose=False)
    assert "W-MOVING-THIN" not in [w.code for w in result.warnings]
    data = _plate(1)
    data["physics"]["brake"]["accept"] = {"W-MOVING-THIN": "a coarse first look"}
    (found,) = [w for w in run(Document.from_dict(data), verbose=False).warnings if w.code == "W-MOVING-THIN"]
    assert found.acknowledged == "a coarse first look"
