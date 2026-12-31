# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TOP-IS-A-SIDE``: in a stack of layers, ``top`` and ``bottom`` are sides along y, not its upper and lower face.

Registered before the code: a plate heated between ``bottom`` and ``top`` and a plate held at ``z0`` and loaded on ``top``
are reported once per key; the shipped examples are not; the answer is unchanged; every 3D kind of the route is covered
and other geometry is not; ``accept`` lets ``--strict`` pass.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run, stack_sides
from simcase.cli import main
from simcase.geometry_document import parse
from test_layer_stack_extent import component, document

HOT = {"type": "thermal.steady3d", "prescribed_temperature": {"bottom": "300 K", "top": "310 K"}}
AIR = {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "290 K"}
PRESSED = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "traction": {"top": ["0 Pa", "0 Pa", "-1 MPa"]}}
SLOTS = json.loads((Path(stack_sides.__file__).parent / "slot_table.json").read_text(encoding="utf-8"))["slots"]


def plate(physics):
    return document((0, 7), [(3, "a"), (4, "b")], physics=physics)


def found(data):
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    return [(d.path, d.acknowledged) for d in doc.diagnostics if d.code == stack_sides.CODE]


def test_a_plate_whose_sides_are_named_is_reported_at_the_key():
    assert found(plate(HOT)) == [("physics.p.prescribed_temperature", None)]
    assert found(plate(PRESSED)) == [("physics.p.traction", None)]
    doc = Document.from_dict(plate(HOT))
    (said,) = [d.message for d in doc.diagnostics if d.code == stack_sides.CODE]
    assert said == ("'bottom' is the side at y = 0 mm and 'top' is the side at y = 10 mm: the layers are stacked along z; write 'z0' "
                    "for its lower face and write 'z1' for its upper face. If the side is meant, write "
                    '"accept": {"W-TOP-IS-A-SIDE": "<reason>"} in geometry.components.c.')


@pytest.mark.parametrize("change", [
    {"prescribed_temperature": {"z0": "300 K", "z1": "310 K"}},
    {"prescribed_temperature": {"z0": "300 K"}, "convection": {k: AIR for k in ("left", "right", "bottom", "top", "z1")}},
    {"prescribed_temperature": {"z0": "300 K"}, "convection": {k: AIR for k in ("top", "z1")}},
    {"prescribed_temperature": {"z0": "300 K"}, "convection": {k: AIR for k in ("top", "bottom")}},
    {"prescribed_temperature": {"left": "300 K", "right": "310 K"}}])
def test_a_stack_whose_ends_are_named_is_not(change):
    assert found(plate({"type": "thermal.steady3d", **change})) == []


@pytest.mark.parametrize("names, side", [(("z0", "top"), "top"), (("bottom", "z1"), "bottom"), (("left", "right", "top", "z0"), "top")])
def test_a_key_in_which_one_of_the_two_names_was_mended_is_still_reported(names, side):
    """A plate cooled at its two faces, written with one side: 633 K for 550 K in the review's example, and no word."""
    data = plate({"type": "thermal.steady3d", "convection": {k: AIR for k in names}})
    assert found(data) == [("physics.p.convection", None)]
    (said,) = [d.message for d in Document.from_dict(data).diagnostics if d.code == stack_sides.CODE]
    assert said.startswith(f"{side!r} is the side at y = ") and said.count("is the side") == 1
    held = {"type": "thermal.steady3d", "prescribed_temperature": {k: "300 K" for k in names}}
    assert found(plate(held)) == [("physics.p.prescribed_temperature", None)]


def test_roller_supports_on_the_symmetry_planes_are_not_reported():
    assert found(plate({**PRESSED, "supports": {"z0": "roller", "bottom": "roller", "left": "roller"},
                        "traction": {"z1": ["0 Pa", "0 Pa", "-1 MPa"]}})) == []


def test_the_same_rollers_by_component_are_not_reported():
    held = {"z0": {"z": "0 mm"}, "bottom": {"y": "0 mm"}, "left": {"x": "0 mm"}}
    faces = stack_sides.side_warnings(parse(plate(HOT)), {"p": {"type": "mechanics.modes3d", "supports": {"z0": "fixed"},
                                                                "prescribed_displacement": {k: v for k, v in held.items() if k != "z0"}}})
    assert faces == []
    data = plate({"type": "mechanics.modes3d", "prescribed_displacement": held, "mode_count": 1})
    for record in data["materials"].values():
        record["mass_density"] = "1000 kg/m^3"
    assert found(data) == []
    del data["physics"]["p"]["prescribed_displacement"]["z0"]
    assert found(data) == [("physics.p.prescribed_displacement", None)]           # no end is named at all


def test_a_quarter_model_cooled_on_one_side_is_reported_and_accepted():
    """The documented false alarm: heat into z1 of a quarter of a block, whose other sides are planes of symmetry."""
    data = plate({"type": "thermal.steady3d", "convection": {k: AIR for k in ("z0", "right", "top")}, "heat_source_density": {"b": "1e6 W/m^3"}})
    assert found(data) == [("physics.p.convection", None)]
    component(data)["accept"] = {stack_sides.CODE: "a quarter model: top is the cooled outer side"}
    assert found(data) == [("physics.p.convection", "a quarter model: top is the cooled outer side")]


def test_one_accept_covers_a_key_added_later():
    """The documented limit of an accept on the component."""
    data = plate({"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}, "convection": {"top": AIR}})
    component(data)["accept"] = {stack_sides.CODE: "a fan blows on this side"}
    data["physics"]["p"]["prescribed_temperature"] = {"bottom": "300 K"}
    assert [reason for _path, reason in found(data)] == ["a fan blows on this side"] * 2


def test_supports_on_one_side_with_the_load_on_an_end_are_not_reported():
    """The documented limit: it is also a cantilever that a side holds."""
    assert found(plate({**PRESSED, "supports": {"bottom": "fixed"}, "traction": {"z1": ["0 Pa", "0 Pa", "-1 MPa"]}})) == []


def test_a_region_named_top_is_a_region():
    data = plate({"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}, "heat_source_density": {"top": "1 W/m^3"}})
    component(data)["features"][0]["layers"][1]["region"] = "top"
    assert found(data) == []
    melting = {"type": "thermal.phase_change3d", "prescribed_temperature": {"z0": "300 K"}, "initial_temperature": {"a": "300 K", "top": "310 K"}}
    assert stack_sides.side_warnings(parse(data), {"p": melting}) == []


def test_the_boundary_of_an_input_is_a_side_though_a_region_has_its_name():
    def said(own, *sides, **more):
        data = plate(HOT)
        for layer, name in zip(component(data)["features"][0]["layers"], own):
            layer["region"] = name
        inputs = {f"cooled {side}": {"boundary": side} for side in sides}
        entry = {"type": "thermal.state_space3d", "prescribed_temperature": {"z0": "300 K"}, "inputs": inputs, **more}
        return [d.path for _where, d in stack_sides.side_warnings(parse(data), {"p": entry})]
    assert said(("bottom", "top"), "bottom") == said(("a", "b"), "bottom") == ["physics.p.inputs.cooled bottom.boundary"]
    assert said(("bottom", "top"), outputs={"mean": {"region": "top"}}) == []
    # both sides, or a side with the face it may be meant as: silent, as two entries of one convection are
    assert said(("a", "b"), "bottom", "top") == said(("a", "b"), "top", "z1") == []


def test_only_a_stack_of_layers_is_looked_at():
    data = plate(HOT)
    box = {"name": "chip", "type": "box", "xmin": 1, "xmax": 3, "ymin": 1, "ymax": 3, "zmin": 1, "zmax": 3, "material": "a"}
    component(data)["features"].append(box)
    model = parse(data)
    assert stack_sides.side_warnings(model, data["physics"]) == []                # its sides are not named top and bottom
    flat = json.loads((Path(__file__).parents[2] / "examples/simcase/flow_channel_post.json").read_text(encoding="utf-8"))
    assert found(flat) == []


def test_the_answer_is_the_same_and_accept_lets_strict_pass(tmp_path, monkeypatch):
    data = plate(HOT)
    with_it = run(Document.from_dict(copy.deepcopy(data)), verbose=False).arrays()
    path = tmp_path / "plate.json"
    for reason, status in ((None, 3), ("heated from the sides", 0)):
        if reason:
            component(data)["accept"] = {stack_sides.CODE: reason}
            assert found(data) == [("physics.p.prescribed_temperature", reason)]
        path.write_text(json.dumps(data), encoding="utf-8")
        assert main(["run", str(path), "-q", "--strict", "-o", str(tmp_path / f"o{status}")]) == status
    monkeypatch.setattr(stack_sides, "side_warnings", lambda *a: [])
    assert found(plate(HOT)) == []
    without = run(Document.from_dict(plate(HOT)), verbose=False).arrays()
    assert with_it.keys() == without.keys() and all(np.array_equal(with_it[k], without[k]) for k in with_it)


def test_the_shipped_examples_are_not_reported():
    """The two rotating blades are held at the side ``bottom``, and the soil sample is pressed on its sides; they say so in their ``accept``."""
    seen, meant = 0, set()
    for path in sorted((Path(__file__).parents[2] / "examples" / "simcase").glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        solids = [c for c in ((data.get("geometry") or {}).get("components") or {}).values() if c.get("dimension") == "3d"]
        if any([f["type"] for f in c.get("features", [])] == ["layers"] for c in solids):
            seen += 1
            said = found(data) if stack_sides.side_warnings(parse(data), data["physics"]) else []
            assert all(reason for _path, reason in said), path.name
            meant |= {path.stem} if said else set()
    assert seen >= 25 and meant == {"plasticity_soil_triaxial", "verification_rotating_blade_edgewise", "verification_rotating_blade_flapwise"}


def faces_of_kinds():
    """``{3D kind of a component: the paths below its entry that take boundary names, a dict's keys or texts}``."""
    out = {}
    for slot in SLOTS:
        head, _, rest = slot["pattern"].partition("}.")
        kind = head.removeprefix("physics.*{")
        if not head.startswith("physics.*{") or "3d" not in kind or kind.startswith(("mechanics.frame", "mechanics.shell")):
            continue
        out.setdefault(kind, set())
        parts = rest.split(".")
        parts = parts[:2] if parts[0] == "wheel_traction" else parts     # below its face stand the numbers of the sectors
        out[kind] |= {tuple(parts[:i]) for i, x in enumerate(parts) if i and x == "*" and parts[i - 1] not in stack_sides.OWN_NAMES | stack_sides.WALLS}
        if slot["kind"] == "string" and not rest.endswith(".region"):
            out[kind].add((*parts[:-1], parts[-1].removesuffix("[]"), "text"))
    return out


#: the keys of the 3D kinds below which boundary names stand; a new one is added here or to ``stack_sides.OWN_NAMES``
BOUNDARY_KEYS = {
    "control_pattern", "convection", "electric_potential", "electrical_conductivity", "enclosure_radiation", "frame_mounting", "gauge_pressure", "inward_current",
    "inward_heat_flux", "load_pattern", "natural_convection", "outward_normal_velocity", "prescribed_acoustic_pressure", "prescribed_displacement",
    "prescribed_electric_potential", "prescribed_relative_humidity", "prescribed_temperature", "prescribed_velocity", "prestress_displacement", "prestress_supports", "radiation", "specific_acoustic_impedance",
    "supports", "surface_charge_density", "traction", "wall_sheet_conductance", "wheel_traction"}


def test_every_boundary_key_of_every_3d_kind_is_read():
    model, kinds = parse(plate(HOT)), faces_of_kinds()
    assert {p[-1] for paths in kinds.values() for p in paths} - {"text"} == BOUNDARY_KEYS
    without = {kind for kind, paths in kinds.items() if not paths}
    assert without == {"thermal.homogenization3d", "mechanics.homogenization3d", "em.rays3d"}  # periodic cells; walls only
    for kind, paths in kinds.items():
        for path in paths:
            *keys, last = path if path[-1] == "text" else (*path, {"top": "1"})
            value = "top" if last == "text" else last
            for key in reversed(keys):
                value = {key: value}
            (warned,) = stack_sides.side_warnings(model, {"p": {"type": kind, **value}})
            assert warned[0] == "geometry.components.c" and warned[1].path == ".".join(("physics.p", *keys)), (kind, path)


@pytest.mark.parametrize("gravity, reported", [(["0 m/s^2", "-9.80665 m/s^2", "0 m/s^2"], False),
                                               (["0 m/s^2", "0 m/s^2", "-9.80665 m/s^2"], True),
                                               (["1 m/s^2", "-9.80665 m/s^2", "0 m/s^2"], True)])
def test_gravity_along_y_makes_top_the_upper_face(gravity, reported):
    """thermal.buoyant3d states where up is: with gravity along y only, its convection on 'top' is the upper face."""
    entry = {"type": "thermal.buoyant3d", "gravitational_acceleration": gravity,
             "prescribed_temperature": {"left": "300 K"}, "convection": {"top": AIR},
             "flow": {"prescribed_velocity": {k: ["0 m/s"] * 3 for k in ("left", "right", "bottom", "top", "z0", "z1")}}}
    faces = [d.path for _where, d in stack_sides.side_warnings(parse(plate(HOT)), {"p": entry})]
    assert faces == (["physics.p.convection"] if reported else [])
