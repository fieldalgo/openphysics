# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CURVED-VOLUME``: a cylinder, a sphere or a hole that its mesh makes over 2 % smaller, against the volumes of the regions."""
import json
import math
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, cli, run, thermal3d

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
            assert ("the hole 'body'" in text) == ("not of the hole itself" in text) == (material is None)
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


def test_the_advised_size_of_aligned_rings():
    """A side of aligned rings is a prism: 2.55 % at 16 sides, where turned rings lose 1.92 %."""
    size = 4
    for share in (9.97, 2.55, None):
        data = document("cylinder", 1.2 if share == 2.55 else size, beside=True)
        data["mesh"]["cylinder_rings"] = "aligned"
        notes = [d.message for d in thermal3d.build_thermal3d_mesh(data).diagnostics if d.code == "W-CURVED-VOLUME"]
        assert len(notes) == (share is not None), (share, notes)
        if notes:
            assert float(re.search(r"(\S+) % less", notes[0])[1]) == pytest.approx(share, abs=0.01)
            size = f"{1e3 * float(re.search(r'size of (.+?) m', notes[0])[1]):.6g}"


def test_a_plain_run_prints_the_warning(tmp_path, capsys):
    (tmp_path / "d.json").write_text(json.dumps(document("sphere", 2.5)), encoding="utf-8")
    assert cli.main(["run", str(tmp_path / "d.json"), "-o", str(tmp_path / "o")]) == 0
    out = "".join(capsys.readouterr())
    assert "W-CURVED-VOLUME" in out and "sphere 'body'" in out and "An element size of" in out


def test_accept_and_strict(tmp_path):
    for accept, code in ((None, 3), ({"W-CURVED-VOLUME": "a first look"}, 0)):
        (tmp_path / "d.json").write_text(json.dumps(document("sphere", 2.5, accept=accept)), encoding="utf-8")
        assert cli.main(["run", "--strict", str(tmp_path / "d.json"), "-o", str(tmp_path / f"o{code}")]) == code
        noted, = (d for d in json.loads((tmp_path / f"o{code}" / "summary.json").read_text(encoding="utf-8"))["diagnostics"]
                  if d["code"] == "W-CURVED-VOLUME")
        assert bool(noted.get("acknowledged")) == (accept is not None)


def test_a_hole_whose_faces_the_solve_curves_is_judged_on_the_curved_faces():
    """20 curved faces lose 3.0 %, 80 lose 0.22 % where the flat ones lose 12.7 %; order 1 keeps the flat faces."""
    from simcase.mechanics_nonlinear3d import curved
    data = json.loads((EXAMPLES / "finite_plasticity_cavity_block.json").read_text(encoding="utf-8"))
    for size, order, share in (("9 mm", 2, 3.0), ("8 mm", 2, None), ("8 mm", 1, 12.7)):
        data["mesh"]["element_size"], data["physics"]["pull"]["element_order"] = size, order
        doc = Document.from_dict(data)
        mesh, route, built = thermal3d.build(doc)
        found = [d.message for d in thermal3d.mesh_diagnostics(doc, mesh, route, built, curved_holes=curved(doc)) if d.code == "W-CURVED-VOLUME"]
        assert len(found) == (share is not None), (size, order, found)
        if share:
            assert float(re.search(r"(\S+) % less", found[0])[1]) == pytest.approx(share, abs=0.05)
    from meshloom import builder

    from simcase import curved_volume
    hole = curved_volume.enough("sphere", 8e-3, curved=True)
    assert builder.sphere_frequency(8e-3, hole) == 2


def pipe(size, hexagon=False):
    """Stokes flow through a cylinder of radius 1 mm, or a hexagonal duct, in a void block."""
    body = {"name": "pipe", "type": "cylinder", "cx": 0, "cy": 0, "r": 1, "zmin": 0, "zmax": 4, "material": "a"}
    if hexagon:
        points = [[1, 0], [0.5, 0.75], [-0.5, 0.75], [-1, 0], [-0.5, -0.75], [0.5, -0.75]]
        body = {"name": "pipe", "type": "extrude", "profile": {"type": "polygon", "points": points}, "zmin": 0, "zmax": 4, "material": "a"}
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": [body],
                 "domain": {"xmin": -1.5, "xmax": 1.5, "ymin": -1.5, "ymax": 1.5, "zmin": 0, "zmax": 4}}
    still = ["0 m/s"] * 3
    return {"openphysics": "0.3", "name": "t", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"a": {"dynamic_viscosity": "1e-3 Pa s"}}, "mesh": {"element_size": f"{size} mm"}, "study": {"type": "single"},
            "physics": {"p": {"type": "flow.stokes3d", "traction": {"z1": ["0 Pa"] * 3},
                              "prescribed_velocity": {"z0": ["0 m/s", "0 m/s", "1 mm/s"], ("void" if hexagon else "pipe.side"): still}}}}


def warned(data):
    result = run(Document.from_dict(data), verbose=False)
    return result, [d.message for d in result.doc.diagnostics if d.code == "W-CURVED-VOLUME"]


def test_a_pipe_is_judged_by_its_flow_which_loses_twice_the_section():
    """At 1.92 % less volume the resistance is 4.5 % over 8 mu L / (pi R^4); at the advised size 1.9 %."""
    errors = []
    size = 0.5
    for expected in (True, False):
        result, found = warned(pipe(f"{size:.6g}"))
        z, flow = result.node_coordinates[:, 2], result.summary()["volumetric_flow_rate"]["z1"]["value"]
        inside = (z > 1.4e-3) & (z < 2.6e-3)
        slope = -np.polyfit(z[inside], result.pressure[inside], 1)[0]
        errors.append(slope / flow * math.pi * 1e-12 / (8 * 1e-3) - 1)
        assert bool(found) is expected
        if found:
            assert "The flow at a given pressure drop is short by about 3.8 %" in found[0] and "below 1 %" in found[0]
            size = 1e3 * float(re.search(r"size of (\S+) m", found[0])[1])
    assert 0.04 < errors[0] < 0.05 and 0 < errors[1] < 0.025


def test_a_hexagonal_duct_is_not_warned():
    assert not warned(pipe(1, hexagon=True))[1]


def test_a_body_with_induced_currents_is_judged_by_their_loss():
    """1.52 % less volume is 2.5 % less loss in a sphere: reported at 21 mm where currents are induced, not for heat; not at 17 mm."""
    data = json.loads((EXAMPLES / "moving_conductor3d_rotating_sphere.json").read_text(encoding="utf-8"))
    component = data["geometry"]["components"]["box"]
    component["features"] = component["features"][1:]
    del component["background"]["element_size"]
    component["domain"] = {k: math.copysign(120, v) for k, v in component["domain"].items()}
    heat = {**data, "physics": {"p": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}},
            "materials": {m: {"thermal_conductivity": "1 W/(m K)"} for m in ("copper", "air")}}
    for document_, size, share in ((data, 21, "2.5 %"), (heat, 21, None), (data, 17, None)):
        doc = Document.from_dict({**document_, "mesh": {"element_size": f"{size} mm"}})
        mesh, route, built = thermal3d.build(doc)
        found = [d.message for d in thermal3d.mesh_diagnostics(doc, mesh, route, built) if d.code == "W-CURVED-VOLUME"]
        assert len(found) == (share is not None), (size, found)
        if share:
            assert f"induced in it is short by up to about {share}" in found[0] and "below 1.2 %" in found[0]


def test_a_ball_that_focuses_rays_is_judged_by_its_focal_distance():
    """It goes as the radius: a third of the lost volume. The example's focus is 0.7 to 1.3 % short at 3.4 % less volume."""
    data = json.loads((EXAMPLES / "tracing_glass_ball_rays.json").read_text(encoding="utf-8"))
    for size, share in (("1.4 mm", None), ("4 mm", "4.2 %")):
        data["mesh"]["element_size"] = size
        doc = Document.from_dict(data)
        mesh, route, built = thermal3d.build(doc)
        found = [d.message for d in thermal3d.mesh_diagnostics(doc, mesh, route, built) if d.code == "W-CURVED-VOLUME"]
        assert len(found) == (share is not None), (size, found)
        if share:
            assert f"focuses rays is short by about {share}" in found[0] and "below 6 %" in found[0]


def test_a_bar_is_judged_by_its_bending_stiffness_and_an_inclusion_by_its_volume():
    """The second moment of the meshed section falls by twice the volume: 3.8 % for 1.92 %. Both shares are in the sentence."""
    data = document("cylinder", 1.2)
    data["physics"] = {"p": {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "traction": {"z1": ["0 Pa", "0 Pa", "1 MPa"]}}}
    data["materials"] = {m: {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3} for m in "ab"}
    for background, warns in ((None, True), ("a", False)):
        data["geometry"]["components"]["c"]["background"]["material"] = background
        if background is None:
            data["materials"].pop("a", None)
        else:
            data["materials"]["a"] = data["materials"]["b"]
        doc = Document.from_dict(data)
        mesh, route, built = thermal3d.build(doc)
        found = [d.message for d in thermal3d.mesh_diagnostics(doc, mesh, route, built) if d.code == "W-CURVED-VOLUME"]
        assert bool(found) is warns
        if warns:
            x, volumes = mesh.nodes[mesh.tets][:, :, 0] - 4e-3, mesh.volumes()
            moment = (volumes / 20 * ((x ** 2).sum(axis=1) + x.sum(axis=1) ** 2)).sum() / 6e-3
            lost = 100 * (1 - moment / (math.pi / 4 * (RADIUS * 1e-3) ** 4))
            assert lost == pytest.approx(3.8, abs=0.1)
            assert "bending and torsion is short by about 3.8 %, its axial stiffness and its mass by about 1.9 %" in found[0]


def solid(features, physics, material, size="1.2 mm", names="ab"):
    """A 10 x 10 x 6 mm empty domain with these features about the z axis; every named material has the same data."""
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": None}, "features": features,
                 "domain": {"xmin": -5, "xmax": 5, "ymin": -5, "ymax": 5, "zmin": 0, "zmax": 6}}
    data = {"openphysics": "0.3", "name": "t", "geometry": {"version": 1, "components": {"c": component}}, "physics": {"p": physics},
            "materials": {m: material for m in names}, "mesh": {"element_size": size}, "study": {"type": "single"}}
    doc = Document.from_dict(data)
    mesh, route, built = thermal3d.build(doc)
    return mesh, [d.message for d in thermal3d.mesh_diagnostics(doc, mesh, route, built) if d.code == "W-CURVED-VOLUME"]


def rod(name, radius, material):
    return {"name": name, "type": "cylinder", "cx": 0, "cy": 0, "r": radius, "zmin": 0, "zmax": 6, "material": material}


BLOCK = {"name": "block", "type": "box", "xmin": -4, "xmax": 4, "ymin": -4, "ymax": 4, "zmin": 0, "zmax": 6}
PULL = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "traction": {"z1": ["0 Pa", "0 Pa", "1 MPa"]}}
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}
STILL = {"type": "flow.stokes3d", "traction": {"z1": ["0 Pa"] * 3}, "prescribed_velocity": {"z0": ["0 m/s", "0 m/s", "1 mm/s"]}}
WATER = {"dynamic_viscosity": "1e-3 Pa s"}


@pytest.mark.parametrize("physics, material, words", [(PULL, STEEL, "bending and torsion"), (STILL, WATER, "at a given pressure drop")])
def test_a_cylinder_in_a_block_of_the_same_sort_is_neither_a_bar_nor_a_pipe(physics, material, words):
    """What lies behind its side decides, not the background: 1.92 % is reported for a free one alone."""
    assert [words in m for m in solid([rod("c", 2, "b")], physics, material, names="b")[1]] == [True]
    assert not solid([{**BLOCK, "material": "a"}, rod("c", 2, "b")], physics, material)[1]
    assert not solid([{**BLOCK, "material": "b"}, rod("c", 2, "b")], physics, material, names="b")[1]


@pytest.mark.parametrize("bore, size, bending, section", [(2, "2 mm", -3.1, -0.06), (2.4, "2.6 mm", -2.2, 1.2)])
def test_a_tube_is_judged_with_its_bore(bore, size, bending, section):
    """The bore shrinks too: the section of the first tube is right, and the second, with 8 sides inside and 16 outside, is heavier than drawn."""
    mesh, found = solid([rod("tube", 4, "a"), rod("bore", bore, None)], PULL, STEEL, size, "a")
    text, = (m for m in found if "with its bore" in m)
    x, volumes = mesh.nodes[mesh.tets][:, :, 0], mesh.volumes()
    moment = (volumes / 20 * ((x ** 2).sum(axis=1) + x.sum(axis=1) ** 2)).sum() / 6e-3 / (math.pi / 4 * (4 ** 4 - bore ** 4) * 1e-12)
    told = [float(v) for v in re.search(r"torsion by about (\S+) % and its axial stiffness and its mass by about (\S+) %", text).groups()]
    assert told == pytest.approx([bending, section], abs=0.06)
    assert told == pytest.approx([100 * (moment - 1), 100 * (volumes.sum() / (math.pi * (16 - bore ** 2) * 6e-9) - 1)], abs=0.1)
    advised = f"{1e3 * float(re.search(r'size of (\S+) m', text)[1]):.6g} mm"
    assert not [m for m in solid([rod("tube", 4, "a"), rod("bore", bore, None)], PULL, STEEL, advised, "a")[1] if "with its bore" in m]
