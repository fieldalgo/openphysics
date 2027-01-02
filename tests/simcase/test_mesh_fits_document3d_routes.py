# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A mesh given to a 3D solve is compared with the document's body on the routes other than the lone slab stack.

``test_mesh_fits_document3d.py`` is about that stack. On the other routes the gate compared the route and the component's name only, so
the mesh of another body gave an answer under the document's name. ``mesh_fit3d`` now compares the body:

- RM1: the document's own mesh, that mesh at another element size and that mesh read back pass on every route (plain meshloom, footprint
  sides on a slope, a hole, general cylinders and spheres, the builder shapes, a sector of a wheel), and the answer is ``simcase.run``'s.
- RM2: a mesh of another body is refused with ``E-CONTRACT`` at ``geometry.components.<name>``: moved, larger, another length unit, a part
  moved without a change of any volume, regions exchanged, another region name, a name on another face.
- RM3: the same body written differently (the features in another order, one box cut in two, other feature names) passes.
- RM4: the side of one layer of a ``thermal.conjugate3d`` stack needs the layer's ends on the mesh.
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from galerkin.mesh3d import Mesh3D, box_mesh
from simcase import Document, DocumentError, run
from simcase import mechanics_cyclic3d as cyclic
from simcase import thermal3d as t3

meshloom = pytest.importorskip("meshloom")
pytestmark = pytest.mark.skipif(not meshloom.kernel_available(), reason="meshloom's compiled kernel is not built")

WHERE = "geometry.components.c"
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def box(name, material, x, y, z, **more):
    return {"name": name, "type": "box", "xmin": x[0], "xmax": x[1], "ymin": y[0], "ymax": y[1], "zmin": z[0], "zmax": z[1],
            "material": material, **more}


def cylinder(name, material, cx, cy, r, z):
    return {"name": name, "type": "cylinder", "cx": cx, "cy": cy, "r": r, "zmin": z[0], "zmax": z[1], "material": material}


def sphere(name, material, c, r):
    return {"name": name, "type": "sphere", "cx": c[0], "cy": c[1], "cz": c[2], "r": r, "material": material}


def document(features, background="m", domain=(0, 10, 0, 10, 0, 10), unit="mm", size="3 mm", faces=("z0", "z1"), **component):
    comp = {"dimension": "3d", "length_unit": unit, "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), domain)),
            "background": {"material": background}, "features": copy.deepcopy(features), **component}
    names = {f["material"] for f in features} | {background}
    conductivity = {"m": "10 W/(m K)", "n": "400 W/(m K)", "o": "50 W/(m K)"}
    return {"openphysics": "0.3", "name": "routes", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {n: {"thermal_conductivity": conductivity[n]} for n in sorted(names - {None})},
            "mesh": {"element_size": size},
            "physics": {"h": {"type": "thermal.steady3d", "heat_source_density": "1e6 W/m^3",
                              "prescribed_temperature": {face: f"{300 + 50 * k} K" for k, face in enumerate(faces)}}}}


BLOCK = [box("block", "n", (2, 5), (2, 8), (3, 6))]
TWO = [box("p", "n", (1, 4), (2, 8), (3, 6), region="left"), box("q", "o", (6, 9), (2, 8), (3, 6), region="right")]
ROD = [cylinder("rod", "n", 5, 5, 2, (2, 8))]                 # it ends inside the box: the general curved route
VIA = [cylinder("via", "n", 5, 5, 2, (0, 10))]                # through the slab: a builder shape
BALL = [sphere("ball", "n", (5, 5, 5), 2)]                    # a builder shape
SHELL = [sphere("ball", "n", (5, 5, 5), 4), sphere("core", "o", (5, 5, 5), 2)]
#: label -> (document, the route)
OWN = {
    "a block in a box": (document(BLOCK), "meshloom"),
    "two blocks": (document(TWO), "meshloom"),
    "a hole": (document([box("hole", None, (2, 5), (2, 8), (3, 6))]), "meshloom"),
    "a rod that ends inside": (document(ROD), "meshloom"),
    "a void rod": (document([cylinder("rod", None, 5, 5, 2, (0, 10))]), "meshloom"),
    "a rod and a ball": (document([cylinder("rod", "n", 3, 5, 1.5, (0, 10)), sphere("ball", "o", (7, 5, 5), 1.5)]), "meshloom"),
    "a via": (document(VIA), "builder"),
    "a ball in a box": (document(BALL), "builder"),
    "a ball alone": (document(BALL, background=None, faces=("void",), size="1.4 mm"), "builder"),
    "nested balls": (document(SHELL, background=None, faces=("ball.surface",)), "builder"),
    "a hollow ball": (document([SHELL[0], {**SHELL[1], "material": None}], background=None, faces=("ball.surface", "core.surface")), "builder"),
}


def mesh_of(data):
    return simcase.build_mesh3d(copy.deepcopy(data))


def solve(data, mesh):
    return simcase.solve_thermal3d(Document.from_dict(copy.deepcopy(data)), mesh, verbose=False)


def refused(data, mesh, path=WHERE):
    with pytest.raises(DocumentError) as err:
        solve(data, mesh)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", path), (err.value.code, err.value.path, str(err.value))
    return str(err.value)


# ----------------------------------------------------------------------------- RM1

@pytest.mark.parametrize("label", list(OWN))
def test_rm1_the_own_mesh_passes_on_every_route_and_gives_the_runs_answer(label):
    data, route = OWN[label]
    mesh = mesh_of(data)
    back = simcase.mesh3d_from_arrays(simcase.mesh3d_to_arrays(mesh, data), data)
    finer = mesh_of({**data, "mesh": {"element_size": "1 mm"}})
    assert len(finer.mesh.tets) > len(mesh.mesh.tets)
    for given in (mesh, back, finer):
        assert t3._accept(Document.from_dict(copy.deepcopy(data)), given)[1:] == (route, given)
    whole = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    for given in (mesh, back):
        assert np.array_equal(solve(data, given).temperature, whole.temperature)


# ----------------------------------------------------------------------------- RM2

def named(features, **tags):
    return document(features, faces=("hot", "z1"), boundary_tags=[{"tag": tag, "select": select} for tag, select in tags.items()])


def columns(cells):
    """Upright bars of 1 mm on some cells of a 4 by 4 grid, one region."""
    return [box(f"bar{x}{y}", "n", (3 + x, 4 + x), (3 + y, 4 + y), (0, 10), region="bars") for x, y in cells]


#: two patterns whose faces have the same areas and centres in every plane
ONE = [(0, 0), (0, 3), (3, 0), (3, 3), (1, 1), (1, 2), (2, 1), (2, 2)]
OTHER = [(0, 1), (0, 2), (3, 1), (3, 2), (1, 0), (1, 3), (2, 0), (2, 3)]
#: label -> (the document, the document whose mesh is handed in, words the refusal has)
MISFITS = {
    "bars in another pattern of the same areas and centres": (document(columns(ONE)), document(columns(OTHER)), "another shape or place"),
    "a larger box": (document(BLOCK), document(BLOCK, domain=(0, 10, 0, 10, 0, 20)), "'background' of the mesh is made for a volume of"),
    "another length unit": (document(BLOCK), document(BLOCK, unit="um", size="3 um"), "is made for a volume of"),
    "a block moved": (document(BLOCK), document([box("block", "n", (4, 7), (2, 8), (3, 6))]), "another shape or place"),
    "a mirrored block of the same volumes": (document(BLOCK), document([box("block", "n", (5, 8), (2, 8), (3, 6))]), "another shape or place"),
    "two regions exchanged": (document(TWO), document([{**TWO[0], "region": "right"}, {**TWO[1], "region": "left"}]), "another shape or place"),
    "another region name": (document(BLOCK), document([{**BLOCK[0], "region": "brick"}]), "the mesh has region 'brick', which this component does not make"),
    "a region the mesh does not have": (document(TWO), document(TWO[:1]), "the mesh has no region 'right'"),
    "a hole left out": (document([box("hole", None, (2, 5), (2, 8), (3, 6))]), document([]
                        + [box("hole", None, (2, 5), (2, 8), (4, 7))]), "another shape or place"),
    "a rod moved": (document(ROD), document([cylinder("rod", "n", 6, 5, 2, (2, 8))]), "another shape or place"),
    "a thinner rod": (document(ROD), document([cylinder("rod", "n", 5, 5, 1.9, (2, 8))]), "is made for a volume of"),
    "a rod higher up": (document(ROD), document([cylinder("rod", "n", 5, 5, 2, (3, 9))]), "another shape or place"),
    "a ball moved beside a rod": (OWN["a rod and a ball"][0], document([cylinder("rod", "n", 3, 5, 1.5, (0, 10)), sphere("ball", "o", (7, 5, 6), 1.5)]),
                                  "another shape or place"),
    "a via moved": (document(VIA), document([cylinder("via", "n", 6, 5, 2, (0, 10))]), "cylinder 'via' of this component is a cylinder of radius 0.002 m"),
    "a thinner via": (document(VIA), document([cylinder("via", "n", 5, 5, 1.99, (0, 10))]), "nodes of the mesh are 1e-05 m off it"),
    "a via in a thicker slab": (document(VIA), document([cylinder("via", "n", 5, 5, 2, (0, 12))], domain=(0, 10, 0, 10, 0, 12)), "does not fit"),
    "a via in another unit": (document(VIA), document(VIA, unit="um", size="3 um"), "does not fit"),
    "a ball for a via": (document(VIA), document(BALL), "the mesh has region 'ball', which this component does not make"),
    "a larger ball": (document(BALL), document([sphere("ball", "n", (5, 5, 5), 2.5)]), "0.0005 m off it"),
    "a ball moved": (document(BALL), document([sphere("ball", "n", (5, 5, 6), 2)]), "off it"),
    "another ball alone": (OWN["a ball alone"][0], document([sphere("ball", "n", (5, 5, 5), 3)], background=None), "0.001 m off it"),
    "a larger core": (OWN["nested balls"][0], document([SHELL[0], {**SHELL[1], "r": 3}], background=None), "sphere 'core'"),
    "a larger hollow": (OWN["a hollow ball"][0], document([SHELL[0], {**SHELL[1], "r": 3, "material": None}], background=None), "sphere '"),
    "a full ball for a hollow one": (OWN["a hollow ball"][0], document(SHELL[:1], background=None), "the mesh has no face there"),
    "the regions of the shells exchanged": (document([{**SHELL[0], "region": "a"}, {**SHELL[1], "region": "b"}], background=None, faces=("ball.surface",)),
                                            document([{**SHELL[0], "region": "b"}, {**SHELL[1], "region": "a"}], background=None),
                                            "region 'b' of the mesh reaches 0.002 m out of it"),
    "one name on another face": (named(BLOCK, hot={"boundary": "domain.z0"}), named(BLOCK, hot={"boundary": "domain.x0"}), "the name 'hot' covers other faces"),
    "the names of two blocks exchanged": (
        document([{**TWO[0], "region": "pair"}, {**TWO[1], "region": "pair", "material": "n"}]),
        document([{**TWO[0], "name": "q", "region": "pair"}, {**TWO[1], "name": "p", "region": "pair", "material": "n"}]), "covers other faces"),
}


@pytest.mark.parametrize("label", list(MISFITS))
def test_rm2_the_mesh_of_another_body_is_refused(label):
    data, other, words = MISFITS[label]
    said = refused(data, mesh_of(other))
    assert said.startswith(f"{WHERE}: ") and words in said, said
    assert "Solve on the mesh build_thermal3d_mesh makes for this document" in said


def test_rm2_every_type_that_takes_a_mesh_asks():
    """A shipped example of each of several types, on the mesh of the same numbers in another length unit."""
    asked = 0
    for name, solver in {"magnetostatics_iron_rod_in_solenoid": simcase.solve_magnetic3d, "published_current_heated_wire": simcase.solve_joule3d,
                         "homogenization_copper_via3d": simcase.solve_homogenization3d, "motor_bracket_modes": simcase.solve_modes3d}.items():
        data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
        (label, comp), = data["geometry"]["components"].items()
        other = copy.deepcopy(data)
        comp = other["geometry"]["components"][label]
        number, unit = other["mesh"]["element_size"].split()
        assert comp["length_unit"] == unit
        comp["length_unit"], other["mesh"]["element_size"] = "cm", f"{number} cm"
        for control in other["mesh"].get("controls", []):
            control["element_size"] = control["element_size"].replace(unit, "cm")
        with pytest.raises(DocumentError) as err:
            solver(Document.from_dict(data), mesh_of(other))
        assert (err.value.code, err.value.path) == ("E-CONTRACT", f"geometry.components.{label}"), (name, str(err.value))
        asked += 1
    assert asked == 4


# ----------------------------------------------------------------------------- RM3

@pytest.mark.parametrize("label, one, other", [
    ("another order", document(TWO), document(TWO[::-1])),
    ("a box cut in two", document(BLOCK), document([box("low", "n", (2, 5), (2, 8), (3, 4), region="block"),
                                                    box("high", "n", (2, 5), (2, 8), (4, 6), region="block")])),
    ("another feature name", document(BLOCK), document([{**BLOCK[0], "name": "brick", "region": "block"}])),
    ("another ball name", document(BALL), document([{**BALL[0], "name": "bead", "region": "ball"}])),
    ("a rod of two pieces", document(ROD), document([{**cylinder("low", "n", 5, 5, 2, (2, 5)), "region": "rod"},
                                                     {**cylinder("high", "n", 5, 5, 2, (5, 8)), "region": "rod"}])),
    ("other materials", document(TWO), document([{**TWO[0], "material": "o"}, {**TWO[1], "material": "n"}])),
])
def test_rm3_the_same_body_written_differently_passes(label, one, other):
    mesh = mesh_of(other)
    assert t3._accept(Document.from_dict(copy.deepcopy(one)), mesh)[2] is mesh
    if label != "other materials":                                         # the regions take the document's own
        assert np.array_equal(solve(one, mesh).temperature, solve(other, mesh).temperature)


# ----------------------------------------------------------------------------- the sector of a wheel

def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def gate(data, mesh):
    kind = next(iter(data["physics"].values()))["type"]
    return cyclic.given_mesh(Document.from_dict(copy.deepcopy(data)), mesh, kind)


@pytest.mark.parametrize("name", ["cyclic_fan_blade_force", "cyclic_fan_modes", "cyclic_heated_ring_modes"])
def test_rm1_rm2_a_sector(name):
    data = example(name)
    mesh = simcase.build_cyclic_sector(copy.deepcopy(data))
    gate(data, mesh)
    number, unit = data["mesh"]["element_size"].split()
    gate(data, simcase.build_cyclic_sector({**data, "mesh": {"element_size": f"{1.4 * float(number)} {unit}"}}))
    where = f"geometry.components.{Document.from_dict(copy.deepcopy(data)).component.name}"
    nodes = np.asarray(mesh.nodes)
    turn = np.array([[np.cos(0.01), np.sin(0.01), 0], [-np.sin(0.01), np.cos(0.01), 0], [0, 0, 1]])

    def other(moved, regions=None):
        return Mesh3D(moved, mesh.tets, regions=mesh.regions, region_names=list(regions or mesh.region_names), tagged_faces=mesh.tagged_faces,
                      interfaces=mesh.interfaces)
    grown = nodes * [1.01, 1.01, 1.0]
    for wrong, words in ((grown, "the mesh"), (nodes * 1e-3, "the mesh"), (nodes * [1, 1, 1.05], "layers of this component put it"),
                         (nodes @ turn, "off this sector's cut plane")):
        with pytest.raises(DocumentError) as err:
            gate(data, other(wrong))
        assert (err.value.code, err.value.path) == ("E-CONTRACT", where) and words in str(err.value), str(err.value)
    r = np.hypot(*nodes[:, :2].T)
    cuts = {side: np.unique(mesh.tagged_faces[side]) for side in ("cut_low", "cut_high")}
    corner, bulge = nodes.copy(), nodes.copy()
    tip = cuts["cut_low"][r[cuts["cut_low"]] > r[cuts["cut_low"]].max() * (1 - 1e-9)]
    corner[tip, :2] *= 0.999                                            # it slides along the cut: the footprint's corner is gone
    sides = [np.unique(faces) for tag, faces in mesh.tagged_faces.items() if tag not in ("z0", "z1", "void", *cuts)]
    outer = np.setdiff1d(np.concatenate(sides), np.concatenate(list(cuts.values())))
    bulge[outer[:1], :2] *= 1.001
    for wrong, words in ((corner, "the footprint has a corner at"), (bulge, "off the footprint's curves")):
        with pytest.raises(DocumentError) as err:
            gate(data, other(wrong))
        assert err.value.code == "E-CONTRACT" and words in str(err.value), str(err.value)
    middle = nodes[mesh.tets].mean(axis=1)
    keep = np.linalg.norm(middle - middle.mean(axis=0), axis=1) > 0.2 * np.ptp(r)
    assert 0 < (~keep).sum() < len(keep)
    with pytest.raises(DocumentError, match="has an area of"):              # a hole inside
        gate(data, Mesh3D(nodes, mesh.tets[keep], regions=mesh.regions[keep], region_names=list(mesh.region_names), tagged_faces=mesh.tagged_faces,
                          interfaces=mesh.interfaces))
    with pytest.raises(DocumentError, match="which this component does not make"):
        gate(data, other(nodes, [f"{n}_" for n in mesh.region_names]))


# ----------------------------------------------------------------------------- RM4

def test_rm4_a_layers_side_needs_the_layers_ends_on_the_mesh():
    from simcase import conjugate_heat3d as ch
    data = example("conjugate_block_duct3d")
    comp = {"dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 3},
            "background": {"material": None},
            "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                {"name": "low", "thickness": 1, "material": "a"}, {"name": "top", "thickness": 2, "material": "a"}]}]}
    doc = Document.from_dict(copy.deepcopy(data))
    doc.geometry_model = simcase.geometry_document.parse({"openphysics": "0.3", "geometry": {"version": 1, "components": {"c": comp}}})

    def mesh(rows):
        made = box_mesh(4e-3, 2e-3, 3e-3, 4, 2, rows)
        return Mesh3D(made.nodes, made.tets, regions=made.regions, region_names=["a"], tagged_faces={"left": made.tagged_faces["x0"]})
    side = "stack.low.domain.x0"
    assert side in ch.layer_sides(doc)
    assert len(ch._boundary_faces(doc, mesh(3), None, side)) == 4        # one row of two squares
    with pytest.raises(DocumentError) as err:
        ch._boundary_faces(doc, mesh(2), None, side)                       # its rows meet at 1.5 mm
    assert (err.value.code, err.value.path) == ("E-CONTRACT", WHERE)
    assert "4 faces of the mesh cross that layer's end at z = 0.001 m" in str(err.value)
