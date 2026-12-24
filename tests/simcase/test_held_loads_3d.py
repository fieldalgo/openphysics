# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A load of a 3D mechanical document on held faces is refused where it overlaps a support, and only there: a plate clamped on all four sides has
corner triangles with every node on a held side, and used to be refused on a coarse mesh."""
import json
from pathlib import Path

import pytest

from simcase import Document, DocumentError, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SIDES = ("left", "right", "bottom", "top")
#: kind: (example, load key, value, elements across the narrow side)
KINDS = {
    "mechanics.elasticity3d": ("harmonic_plate", "gauge_pressure", "1 Pa", 3),
    "mechanics.buckling3d": ("buckling_column", "gauge_pressure", "1 Pa", 3),
    "mechanics.harmonic3d": ("harmonic_plate", "gauge_pressure", "1 Pa", 3),
    "mechanics.transient3d": ("transient_plate", "gauge_pressure", "1 Pa", 3),
    "mechanics.plasticity3d": ("plasticity_bar_cycle", "gauge_pressure", "1 Pa", 3),
    "mechanics.finite_strain_plasticity3d": ("finite_plasticity_bar_stretch", "traction", ["0 Pa", "0 Pa", "-1 Pa"], 3),
    "mechanics.hyperelasticity3d": ("hyperelastic_block_stretch", "traction", ["0 Pa", "0 Pa", "-1 kPa"], 3),
    "mechanics.contact3d": ("contact_sphere_on_block", "gauge_pressure", "1 Pa", 4),
    "mechanics.topology3d": ("topology_cantilever3d", "traction", ["0 Pa", "0 Pa", "-1 Pa"], 3),
    "piezoelectric.static3d": ("piezoelectric_bimorph", "gauge_pressure", "1 Pa", 3)}


def clamped_plate(kind):
    """(document, its entry, load key, value, loaded face): the example's body held on its four sides."""
    name, key, value, across = KINDS[kind]
    d = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    (entry,), (component,) = d["physics"].values(), d["geometry"]["components"].values()
    if kind == "mechanics.elasticity3d":
        entry["type"] = kind
        for gone in [k for k in entry if k in ("frequency", "element_order") or "damping" in k]:
            del entry[gone]
    for gone in ("prescribed_displacement", "traction", "gauge_pressure"):
        entry.pop(gone, None)
    entry["supports"] = {side: "fixed" for side in SIDES}
    face = "z0" if kind == "mechanics.contact3d" else "z1"
    entry[key] = {face: value}
    box = component["domain"]
    d["mesh"] = {"element_size": f"{min(box['xmax'] - box['xmin'], box['ymax'] - box['ymin']) / across} {component['length_unit']}"}
    return d, entry, key, value, face


@pytest.mark.parametrize("kind", KINDS)
def test_a_clamped_plate_takes_a_pressure_on_a_coarse_mesh(kind):
    d, entry, key, value, face = clamped_plate(kind)
    run(Document.from_dict(d), verbose=False)
    entry["supports"][face] = "fixed"                                                      # a true overlap
    with pytest.raises(DocumentError, match=f"{key}.{face}: loads the z component of a face whose z displacement support '{face}' holds"):
        run(Document.from_dict(d), verbose=False)


def test_a_support_whose_nodes_its_neighbours_hold_still_refuses():
    """Two elements across: every node of the narrow side belongs to an earlier support or lies between two of them."""
    d, entry, key, _value, _face = clamped_plate("mechanics.elasticity3d")
    entry["supports"] = {"z0": "fixed", "z1": "fixed", "bottom": "fixed", "top": "fixed", "left": "fixed"}
    entry[key] = {"left": "1 Pa"}
    d["mesh"] = {"element_size": "20 mm"}
    with pytest.raises(DocumentError, match="gauge_pressure.left: loads the x component of a face whose x displacement support 'left' holds"):
        run(Document.from_dict(d), verbose=False)


def split_bar():
    """The bar of the impact example as two boxes, so that its faces can be selected; ``again`` is half of its far end."""
    d = json.loads((EXAMPLES / "explicit_bar_impact.json").read_text(encoding="utf-8"))
    (entry,), (component,) = d["physics"].values(), d["geometry"]["components"].values()
    box, layer = component["domain"], component["features"][0]["layers"][0]
    middle = (box["ymin"] + box["ymax"]) / 2
    component["features"] = [{"name": name, "type": "box", "xmin": box["xmin"], "xmax": box["xmax"], "ymin": low, "ymax": high, "zmin": box["zmin"],
                              "zmax": box["zmax"], "material": layer["material"]}
                             for name, low, high in (("low", box["ymin"], middle), ("high", middle, box["ymax"]))]
    component["selections"] = {"again": {"boundary": "low.x1"}}
    (speed,) = entry["initial_velocity"].values()
    entry["initial_velocity"] = {"low": speed, "high": speed}
    (contact,) = entry["contact"].values()
    contact["boundary"] = "x0"
    return d, entry, contact


def test_two_names_for_one_face_in_explicit_dynamics():
    """The later name used to take the shared faces, and the traction of the first was lost there."""
    push, nothing = ["1 GPa", "0 Pa", "0 Pa"], ["0 Pa", "0 Pa", "0 Pa"]
    for second in (push, nothing):
        d, entry, _contact = split_bar()
        entry["traction"] = {"x1": push, "again": second}
        with pytest.raises(DocumentError, match="'x1' and 'again' share [0-9]+ mesh faces and both carry a traction or a contact"):
            run(Document.from_dict(d), verbose=False)
    d, entry, contact = split_bar()
    entry["traction"], contact["boundary"] = {"x1": push}, "again"
    with pytest.raises(DocumentError, match="'x1' and 'again' share"):
        run(Document.from_dict(d), verbose=False)


@pytest.mark.parametrize("key, value", [("inward_heat_flux", "500 W/m^2"),
                                        ("convection", {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "350 K"})])
def test_a_heat_load_under_two_names_in_conjugate_heat_3d(key, value):
    for again, first in (({"boundary": "domain.z1"}, "walls"), ({"boundary": "domain.x0"}, "inlet")):
        d = json.loads((EXAMPLES / "conjugate_block_duct3d.json").read_text(encoding="utf-8"))
        (entry,), (component,) = d["physics"].values(), d["geometry"]["components"].values()
        component["selections"]["again"] = again
        entry[key] = {"again": value} if first == "inlet" else {"walls": value, "again": value}               # the inlet has a temperature
        with pytest.raises(DocumentError, match=f"shares mesh faces with '{first}'"):
            run(Document.from_dict(d), verbose=False)
