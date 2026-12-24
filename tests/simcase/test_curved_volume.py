# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CURVED-VOLUME``: a cylinder, a sphere or a hole that its mesh makes over 2 % smaller, against the volumes of the regions."""
import json
import math
import re
from pathlib import Path

import pytest

from simcase import Document, cli, thermal3d

pytest.importorskip("meshloom")
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
RADIUS, SIDE = 2.0, 8.0                                          # mm
EXACT = {"cylinder": math.pi * RADIUS ** 2 * 6, "sphere": 4 / 3 * math.pi * RADIUS ** 3}


def document(kind, size, material="b", beside=False, accept=None):
    """The body, or a hole (``material`` None), in a block of 8 x 8 x 6 mm; ``beside`` another block: no builder shape."""
    body = {"name": "body", "type": kind, "cx": 4, "cy": 4, "r": RADIUS, "material": material,
            **({"axis": "z", "zmin": 0, "zmax": 6} if kind == "cylinder" else {"cz": 3})}
    other = {"name": "other", "type": "box", "material": "b", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 6}
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": "a"}, "features": [*([other] if beside else []), body],
                 "domain": {"xmin": 0, "xmax": 8, "ymin": 0, "ymax": 8, "zmin": 0, "zmax": 6}, **({"accept": accept} if accept else {})}
    return {"openphysics": "0.3", "name": "t", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {m: {"thermal_conductivity": "1 W/(m K)"} for m in "ab"},
            "physics": {"p": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}},
            "mesh": {"element_size": f"{size} mm"}, "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def measured(data):
    """The share of the body's volume that the mesh misses, by the regions' volumes, and the warnings."""
    doc = Document.from_dict(data)
    mesh, route, built = thermal3d.build(doc)
    volumes, names = mesh.volumes() * 1e9, list(mesh.region_names)
    body = data["geometry"]["components"]["c"]["features"][-1]
    volume = volumes[mesh.regions == names.index("body")].sum() if body["material"] else SIDE * SIDE * 6 - volumes.sum()
    notes = [d for d in thermal3d.mesh_diagnostics(doc, mesh, route, built) if d.code == "W-CURVED-VOLUME"]
    return 1 - volume / EXACT[body["type"]], notes, route


@pytest.mark.parametrize("kind", ["cylinder", "sphere"])
@pytest.mark.parametrize("material, beside", [("b", False), ("b", True), (None, False)])
def test_the_loss_is_measured_and_the_advised_size_is_enough(kind, material, beside):
    routes = set()
    for size in (4, 1.8, 1.2):
        loss, notes, route = measured(document(kind, size, material, beside))
        routes.add(route)
        assert bool(notes) == (loss > 0.02)
        if notes:
            text = notes[0].message
            assert float(re.search(r"(\S+) % less", text)[1]) == pytest.approx(100 * loss, abs=0.1)
            assert ("the hole 'body'" in text) == (material is None)
    advised = float(re.search(r"size of (\S+) m", measured(document(kind, 4, material, beside))[1][0].message)[1])
    loss, notes, _route = measured(document(kind, f"{advised * 1e3:.6g}", material, beside))
    assert 0 < loss <= 0.02 and not notes
    assert routes == {"builder" if material and not beside else "meshloom"}


def test_like_bodies_share_one_warning():
    data = document("sphere", 1)
    component = data["geometry"]["components"]["c"]
    component["features"] = [{"name": f"s{i}", "type": "sphere", "cx": 1.3 + 2.6 * (i % 3), "cy": 2 + 4 * (i // 3), "cz": 3, "r": 0.8,
                              "material": "b"} for i in range(6)]
    doc = Document.from_dict(data)
    mesh, route, built = thermal3d.build(doc)
    note, = (d for d in thermal3d.mesh_diagnostics(doc, mesh, route, built) if d.code == "W-CURVED-VOLUME")
    assert "spheres 's0', 's1', 's2', 's3' and 2 more" in note.message and note.path.endswith("features[0]")


def test_accept_and_strict(tmp_path):
    for accept, code in ((None, 3), ({"W-CURVED-VOLUME": "a first look"}, 0)):
        (tmp_path / "d.json").write_text(json.dumps(document("sphere", 2.5, accept=accept)), encoding="utf-8")
        assert cli.main(["run", "--strict", str(tmp_path / "d.json"), "-o", str(tmp_path / f"o{code}")]) == code
        noted, = (d for d in json.loads((tmp_path / f"o{code}" / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
                  if d["code"] == "W-CURVED-VOLUME")
        assert bool(noted.get("acknowledged")) == (accept is not None)


def test_a_hole_whose_faces_the_solve_curves_is_judged_on_the_curved_faces():
    """20 curved faces lose 3.0 %, 80 lose 0.22 % where the flat ones lose 12.7 %; order 1 keeps the flat faces."""
    from simcase.mechanics_nonlinear3d import _finite_mesh_diagnostics
    data = json.loads((EXAMPLES / "finite_plasticity_cavity_block.json").read_text(encoding="utf-8"))
    for size, order, share in (("9 mm", 2, 3.0), ("8 mm", 2, None), ("8 mm", 1, 12.7)):
        data["mesh"]["element_size"], data["physics"]["pull"]["element_order"] = size, order
        doc = Document.from_dict(data)
        mesh, route, built = thermal3d.build(doc)
        found = [d.message for d in _finite_mesh_diagnostics(doc, mesh, route, built) if d.code == "W-CURVED-VOLUME"]
        assert len(found) == (share is not None), (size, order, found)
        if share:
            assert float(re.search(r"(\S+) % less", found[0])[1]) == pytest.approx(share, abs=0.05)
    from meshloom import builder

    from simcase import curved_volume
    hole = curved_volume.enough("sphere", 8e-3, curved=True)
    assert builder.sphere_frequency(8e-3, hole) == 2
