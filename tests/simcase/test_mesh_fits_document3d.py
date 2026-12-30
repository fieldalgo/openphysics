# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""A mesh given to a 3D solve is compared with the layers of the document's component (the extrude route).

``solve_thermal3d(doc, mesh)`` and the other functions that take a mesh pass it through one gate
(``thermal3d._accept``). For a component holding only one ``layers`` feature the gate took any
``galerkin.Mesh3D``: the mesh of a bar twice as long gave twice the resistance under the document's name, a mesh in
other units an answer a thousand times off, and a mesh with other region names a Python ``KeyError``. The gate now
compares the mesh with the layers: the box of its nodes, its region names, and the height and volume of each region.

It does not test that the mesh is the one the document's builder makes. A mesh of the same box and slabs is taken
whatever its element size, and so is a hand-made one: other tests solve one document on several such meshes.

Checks fixed before the code:

- DM1: the document's own mesh passes in every shape this route takes (one layer, several layers and materials,
  ``region`` names, touching layers of one material, one region in two places, a background that fills height or
  is void, layers cut by the domain, the feature's own element size, metres and micrometres, a domain away from
  the origin, a thin plate, void layers), at its own element size, at half of it, and read back by
  ``mesh3d_from_arrays``. So does the own mesh of every shipped example on this route, by every public function of
  the example's type that takes a mesh.
- DM2: the solve on the own mesh and on the read-back equals ``simcase.run`` bit for bit, for five types.
- DM3: a mesh that does not fit is refused with ``E-CONTRACT`` at ``geometry.components.<name>``, in words that
  give the mesh's value and the component's in SI: a bar twice as long, twice as wide, twice as deep, a thousand
  times larger or smaller (another length unit), one that starts lower, another layer thickness, two layers the
  other way round, another region name, a box of another body with the right names, a mesh that covers a part of
  the box, a mesh moved, a layer left out. By the solves of five types and four check and support functions, with
  nothing solved first, and by every public function of a shipped example's type that takes a mesh.
- DM4: taken as before: the mesh of another element size, a hand-made mesh of the box (also where one material
  fills two touching layers), a mesh without the names of the faces.
- DM5: the limit from both sides: nodes off by 1e-12 of the box pass, by 1e-6 are refused; one tetrahedron
  missing is refused; just over the limit, where the values print alike, the words give the difference and the
  limit. A mesh of more tetrahedra than one block of the pass is compared whole.
"""

import copy
import hashlib
import inspect
import io
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from galerkin.mesh3d import Mesh3D, box_mesh
from simcase import Document, DocumentError, joule3d, mechanics3d, run
from simcase import thermal3d as t3

meshloom = pytest.importorskip("meshloom")
needs_kernel = pytest.mark.skipif(not meshloom.kernel_available(), reason="meshloom's compiled kernel is not built")

WHERE = "geometry.components.c"
ALL = {"electrical_conductivity": "1e5 S/m", "thermal_conductivity": "10 W/(m K)", "youngs_modulus": "200 GPa",
       "poisson_ratio": 0.3, "linear_expansion_coefficient": "1.2e-5 1/K"}
NEEDS = {"electric.steady3d": ("electrical_conductivity",),
         "joule.steady3d": ("electrical_conductivity", "thermal_conductivity"),
         "thermal.steady3d": ("thermal_conductivity",),
         "mechanics.elasticity3d": ("youngs_modulus", "poisson_ratio"),
         "mechanics.thermoelastic3d": ("thermal_conductivity", "youngs_modulus", "poisson_ratio",
                                       "linear_expansion_coefficient")}
PHYSICS = {
    "electric.steady3d": {"prescribed_electric_potential": {"z0": "0.1 V", "z1": "0 V"}},
    "joule.steady3d": {"prescribed_electric_potential": {"z0": "0.1 V", "z1": "0 V"},
                       "prescribed_temperature": {"z0": "300 K", "z1": "300 K"}},
    "thermal.steady3d": {"prescribed_temperature": {"z0": "300 K", "z1": "350 K"}},
    "mechanics.elasticity3d": {"supports": {"z0": "fixed"}, "traction": {"z1": ["0 MPa", "0 MPa", "-1 MPa"]}},
    "mechanics.thermoelastic3d": {"prescribed_temperature": {"z0": "300 K", "z1": "350 K"},
                                  "stress_free_temperature": "300 K", "supports": {"z0": "fixed"}},
}
SOLVE = {"electric.steady3d": (simcase.build_joule3d_mesh, simcase.solve_joule3d),
         "joule.steady3d": (simcase.build_joule3d_mesh, simcase.solve_joule3d),
         "thermal.steady3d": (simcase.build_thermal3d_mesh, simcase.solve_thermal3d),
         "mechanics.elasticity3d": (simcase.build_thermal3d_mesh, simcase.solve_elasticity3d),
         "mechanics.thermoelastic3d": (simcase.build_thermal3d_mesh, simcase.solve_thermoelastic3d)}


def layer(name, thickness, material, **more):
    return {"name": name, "thickness": thickness, "material": material, **more}


def geometry(layers, domain=(0, 10, 0, 5, 0, 20), unit="mm", z0=0, background=None, feature=None):
    comp = {"dimension": "3d", "length_unit": unit,
            "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), domain)),
            "background": {"material": background},
            "features": [{"name": "stack", "type": "layers", "z0": z0, "layers": copy.deepcopy(layers),
                          **(feature or {})}]}
    return {"version": 1, "components": {"c": comp}}


BAR = [layer("bar", 20, "a")]
TWO = [layer("l1", 12, "a"), layer("l2", 8, "b")]
#: every shape the route takes: name -> (geometry block, mesh.element_size, the faces that take the two fixed values)
SHAPES = {
    "one layer": (geometry(BAR), "2.5 mm"),
    "three layers, three materials": (geometry([layer("l1", 8, "a"), layer("l2", 4, "b"), layer("l3", 8, "c")]),
                                      "2.5 mm"),
    "two layers of one material with regions": (geometry([layer("l1", 12, "a", region="lower"),
                                                          layer("l2", 8, "a", region="upper")]), "2.5 mm"),
    "two touching layers of one material": (geometry([layer("l1", 12, "a"), layer("l2", 8, "a")]), "2.5 mm"),
    "one region in two places": (geometry([layer("l1", 6, "a"), layer("l2", 8, "b"), layer("l3", 6, "a")]), "2.5 mm"),
    "background fills below and above": (geometry([layer("mid", 10, "a")], z0=5, background="fill"), "2.5 mm"),
    "void background, layers shorter than the domain": (geometry([layer("mid", 10, "a")], z0=5), "2.5 mm"),
    "layers cut by the domain": (geometry([layer("l1", 15, "a"), layer("l2", 15, "b")]), "2.5 mm"),
    "the feature's own size": (geometry(BAR, feature={"element_size": "5 mm"}), "2.5 mm"),
    "metres": (geometry([layer("bar", 0.02, "a")], domain=(0, 0.01, 0, 0.005, 0, 0.02), unit="m"), "0.0025 m"),
    "micrometres": (geometry([layer("bar", 20000, "a")], domain=(0, 10000, 0, 5000, 0, 20000), unit="um"),
                    "2500 um"),
    "away from the origin": (geometry(BAR, domain=(-30, -20, 7, 12, 100, 120), z0=100), "2.5 mm"),
    "a thin wide plate": (geometry([layer("top", 0.3, "a"), layer("base", 0.7, "b")], domain=(0, 40, 0, 30, 0, 1)),
                          "5 mm"),
    "a void layer in the middle": (geometry([layer("l1", 8, "a"), layer("gap", 4, None), layer("l3", 8, "b")]),
                                   "2.5 mm"),
    "void layers at both ends": (geometry([layer("g0", 4, None), layer("mid", 12, "a"), layer("g1", 4, None)]),
                                 "2.5 mm"),
}
#: where a shape has no solid at z0 and z1, two sides take the fixed values
ENDS = {"void layers at both ends": {"z0": "left", "z1": "right"}}


def document(kind="thermal.steady3d", shape="one layer", size=None, block=None):
    block, own = (block, "2.5 mm") if block is not None else SHAPES[shape]
    comp = block["components"]["c"]
    names = {lay["material"] for lay in comp["features"][0]["layers"]} | {comp["background"]["material"]}
    physics = json.loads(json.dumps(PHYSICS[kind]))
    for old, new in ENDS.get(shape, {}).items():
        physics = {key: {new if face == old else face: v for face, v in table.items()} if isinstance(table, dict)
                   else table for key, table in physics.items()}
    return {"openphysics": "0.3", "name": shape, "geometry": copy.deepcopy(block),
            "materials": {n: {k: ALL[k] for k in NEEDS[kind]} for n in sorted(names - {None})},
            "physics": {"p": {"type": kind, **physics}}, "mesh": {"element_size": size or own}}


def read_back(mesh, data):
    buffer = io.BytesIO()
    np.savez(buffer, **simcase.mesh3d_to_arrays(mesh, data))
    buffer.seek(0)
    with np.load(buffer, allow_pickle=False) as arrays:
        return simcase.mesh3d_from_arrays(dict(arrays), data)


def digest(result):
    out = hashlib.sha256()
    for name, array in result.arrays().items():
        array = np.ascontiguousarray(array)
        out.update(name.encode() + str(array.dtype).encode() + str(array.shape).encode() + array.tobytes())
    return out.hexdigest()


def refused(call):
    with pytest.raises(DocumentError) as err:
        call()
    assert (err.value.code, err.value.path) == ("E-CONTRACT", WHERE), (err.value.code, err.value.path, str(err.value))
    return str(err.value)


def halved(size):
    number, unit = size.split()
    return f"{float(number) / 2!r} {unit}"


# ----------------------------------------------------------------------------- DM1

@pytest.mark.parametrize("shape", list(SHAPES))
def test_dm1_the_documents_own_mesh_passes_in_every_shape_of_the_route(shape):
    for size in (None, halved(SHAPES[shape][1])):
        data = document(shape=shape, size=size)
        doc = Document.from_dict(copy.deepcopy(data))
        assert t3.is_extrude_route(doc.component)
        mesh = simcase.build_thermal3d_mesh(copy.deepcopy(data))
        for given in (mesh, read_back(mesh, copy.deepcopy(data))):
            taken, route, built = t3._accept(doc, given)
            assert taken is given and route == "extrude" and built is None
    result = simcase.solve_thermal3d(Document.from_dict(document(shape=shape)),
                                     simcase.build_thermal3d_mesh(document(shape=shape)), verbose=False)
    assert float(np.ptp(result.temperature)) == pytest.approx(50.0, rel=1e-9)        # 300 K and 350 K are both there


def test_dm1_the_own_mesh_of_every_shipped_example_on_this_route_passes():
    folder = Path(__file__).resolve().parents[2] / "examples" / "simcase"
    passed, footprint = [], []
    for path in sorted(folder.glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        if "components" not in (data.get("geometry") or {}):  # a document of shapes, without a component to mesh
            continue
        doc = Document.from_dict(copy.deepcopy(data))
        comp = doc.component
        if getattr(comp, "dimension", None) != "3d" or not t3.is_extrude_route(comp):
            continue
        if t3._layer_slabs(doc) is None:                     # layers with a footprint: the cyclic kinds mesh them
            footprint.append({"cyclic" in str(entry.get("type")) for entry in data["physics"].values()})
            continue
        mesh = simcase.build_thermal3d_mesh(data, comp.name)
        assert t3._accept(doc, mesh)[0] is mesh, path.stem
        passed.append(path.stem)
    assert len(passed) >= 60 and "thermal_chip_stack3d" in passed and "electric_strip3d" in passed
    assert all(cyclic == {True} for cyclic in footprint), footprint


class _Taken(Exception):
    """The gate took the mesh; the call stops here, before anything is solved."""


class _Refused(Exception):
    """The gate refused the mesh."""


def _stop_after_the_gate(monkeypatch):
    real = t3._accept

    def gate(doc, mesh, builder="build_thermal3d_mesh"):
        try:
            real(doc, mesh, builder=builder)
        except DocumentError as refusal:
            raise _Refused(f"{refusal.code} {refusal.path}: {refusal}") from None
        raise _Taken
    monkeypatch.setattr(t3, "_accept", gate)


def _functions_that_take_a_mesh():
    """The public 3D functions that can be called with a document and a mesh alone."""
    out = {}
    for name in simcase.__all__:
        function = getattr(simcase, name)
        if callable(function) and "3d" in name and not inspect.isclass(function):
            parameters = list(inspect.signature(function).parameters.values())
            if [p.name for p in parameters][1:2] == ["mesh"] and all(p.default is not p.empty for p in parameters[2:]):
                out[name] = function
    return out


def test_dm1_dm3_every_public_function_of_a_shipped_examples_type_that_takes_a_mesh(monkeypatch):
    """The own mesh of each shipped example on this route is taken by every public function of its type that takes
    a mesh, and the same mesh stretched to twice its height is refused by each. The call stops when the gate has
    answered, so nothing is solved. A function of another type refuses the document for its type before the gate;
    a function that returns, or raises anything else, without asking the gate fails the test."""
    _stop_after_the_gate(monkeypatch)
    functions = _functions_that_take_a_mesh()
    folder = Path(__file__).resolve().parents[2] / "examples" / "simcase"
    of_type, reached = {}, set()
    for path in sorted(folder.glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        if "components" not in (data.get("geometry") or {}):
            continue
        doc = Document.from_dict(copy.deepcopy(data))
        comp = doc.component
        kinds = {str(entry.get("type")) for entry in data["physics"].values()}
        if getattr(comp, "dimension", None) != "3d" or not t3.is_extrude_route(comp) or len(kinds) != 1 \
                or t3._layer_slabs(doc) is None:
            continue
        kind = kinds.pop()
        mesh = simcase.build_thermal3d_mesh(data, comp.name)
        nodes = np.asarray(mesh.nodes)
        tall = Mesh3D(nodes * [1.0, 1.0, 2.0] - [0.0, 0.0, nodes[:, 2].min()], mesh.tets, regions=mesh.regions,
                      region_names=list(mesh.region_names), tagged_faces=mesh.tagged_faces)
        first = kind not in of_type
        for name in (functions if first else of_type[kind]):
            try:
                functions[name](Document.from_dict(copy.deepcopy(data)), mesh)
            except _Taken:
                if first:
                    of_type.setdefault(kind, []).append(name)
            except _Refused as refusal:
                pytest.fail(f"{path.stem}: {name} refuses the document's own mesh: {refusal}")
            except DocumentError as other:                      # a function of another type says so, at the type
                assert first and other.code == "E-CONTRACT" and (other.path == "physics" or other.path.endswith(".type")), \
                    (path.stem, name, other.path, str(other))
                continue
            else:
                pytest.fail(f"{path.stem}: {name} took the document and the mesh without asking the gate")
            with pytest.raises(_Refused) as refusal:
                functions[name](Document.from_dict(copy.deepcopy(data)), tall)
            said = str(refusal.value)
            assert said.startswith(f"E-CONTRACT geometry.components.{comp.name}: ") and "does not fit" in said, said
            reached.add(name)
        of_type.setdefault(kind, [])
    assert sum(bool(names) for names in of_type.values()) >= 30, of_type    # the other types have no such function
    assert {"solve_thermal3d", "solve_joule3d", "solve_transient_thermal3d", "solve_flow3d", "check_flow3d",
            "solve_elasticity3d", "check_elasticity3d", "solve_thermoelastic3d", "solve_acoustics3d"} <= reached
    assert len(reached) >= 60, sorted(reached)
    assert not {"solve_cyclic_modes3d", "solve_cyclic_elasticity3d"} & reached     # layers with a footprint: not here


# ----------------------------------------------------------------------------- DM2

@pytest.mark.parametrize("kind", list(SOLVE))
def test_dm2_the_solve_on_the_own_mesh_and_on_the_read_back_is_the_run_bit_for_bit(kind):
    data = document(kind, "three layers, three materials")
    build, solve = SOLVE[kind]
    whole = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    mesh = build(copy.deepcopy(data))
    for given in (mesh, read_back(mesh, copy.deepcopy(data))):
        result = solve(Document.from_dict(copy.deepcopy(data)), given, verbose=False)
        assert digest(result) == digest(whole)
        assert result.mesh is given


# ----------------------------------------------------------------------------- DM3

def mesh_of(block, size="2.5 mm"):
    return simcase.build_thermal3d_mesh(document(block=block, size=size))


def named_box(lengths, counts, origin=(0.0, 0.0, 0.0), region="a"):
    """galerkin's box mesh with the extrude route's names of the faces and one region."""
    faces = {"x0": "left", "x1": "right", "y0": "bottom", "y1": "top", "z0": "z0", "z1": "z1"}
    plain = box_mesh(*lengths, *counts)
    return Mesh3D(np.asarray(plain.nodes) + np.asarray(origin), plain.tets, regions=plain.regions, region_names=[region],
                  tagged_faces={faces[k]: v for k, v in plain.tagged_faces.items()})


def with_a_hole(mesh):
    """The mesh without the tetrahedra around its middle: the same box, a smaller volume."""
    nodes, tets = np.asarray(mesh.nodes), np.asarray(mesh.tets)
    centre = nodes[tets].mean(axis=1)
    middle = (nodes.min(axis=0) + nodes.max(axis=0)) / 2
    keep = np.linalg.norm(centre - middle, axis=1) > 0.2 * float(np.ptp(nodes, axis=0).max())
    assert 0 < keep.sum() < len(tets)
    return Mesh3D(nodes, tets[keep], regions=np.asarray(mesh.regions)[keep], region_names=list(mesh.region_names),
                  tagged_faces=mesh.tagged_faces)


def without_regions(mesh):
    return Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces)


def moved(mesh, by):
    return Mesh3D(np.asarray(mesh.nodes) + np.asarray(by), mesh.tets, regions=mesh.regions,
                  region_names=list(mesh.region_names), tagged_faces=mesh.tagged_faces)


#: label -> (the document's geometry block, the mesh handed in, words the refusal has)
MISFITS = {
    "twice as long": (geometry(BAR), lambda: mesh_of(geometry([layer("bar", 40, "a")], domain=(0, 10, 0, 5, 0, 40))),
                      ["its nodes span x 0 to 0.01 m, y 0 to 0.005 m, z 0 to 0.04 m",
                       "the component's layers span x 0 to 0.01 m, y 0 to 0.005 m, z 0 to 0.02 m"]),
    "twice as wide": (geometry(BAR), lambda: mesh_of(geometry(BAR, domain=(0, 20, 0, 5, 0, 20))),
                      ["its nodes span x 0 to 0.02 m", "layers span x 0 to 0.01 m"]),
    "twice as deep": (geometry(BAR), lambda: mesh_of(geometry(BAR, domain=(0, 10, 0, 10, 0, 20))),
                      ["its nodes span x 0 to 0.01 m, y 0 to 0.01 m, z 0 to 0.02 m", "y 0 to 0.005 m"]),
    "a mesh that starts lower": (
        geometry(BAR), lambda: mesh_of(geometry([layer("bar", 25, "a")], domain=(0, 10, 0, 5, -5, 20), z0=-5)),
        ["its nodes span x 0 to 0.01 m, y 0 to 0.005 m, z -0.005 to 0.02 m", "z 0 to 0.02 m"]),
    "a thousand times larger: metres for millimetres": (
        geometry(BAR), lambda: mesh_of(geometry(BAR, unit="m"), "2.5 m"),
        ["its nodes span x 0 to 10 m, y 0 to 5 m, z 0 to 20 m", "layers span x 0 to 0.01 m, y 0 to 0.005 m, z 0 to 0.02 m"]),
    "a thousand times smaller: micrometres for millimetres": (
        geometry(BAR), lambda: mesh_of(geometry(BAR, unit="um"), "2.5 um"),
        ["its nodes span x 0 to 1e-05 m, y 0 to 5e-06 m, z 0 to 2e-05 m", "layers span x 0 to 0.01 m"]),
    "a thinner layer": (geometry(BAR), lambda: mesh_of(geometry([layer("bar", 10, "a")], domain=(0, 10, 0, 5, 0, 10))),
                        ["z 0 to 0.01 m", "z 0 to 0.02 m"]),
    "a box of another body with the names": (geometry(BAR), lambda: named_box((0.3, 0.01, 0.005), (6, 2, 1)),
                                             ["its nodes span x 0 to 0.3 m, y 0 to 0.01 m, z 0 to 0.005 m"]),
    "a mesh moved": (geometry(BAR), lambda: moved(mesh_of(geometry(BAR)), (0.0, 0.0, 1e-3)),
                     ["z 0.001 to 0.021 m", "z 0 to 0.02 m"]),
    "another region name": (geometry(BAR), lambda: mesh_of(geometry([layer("bar", 20, "rod")])),
                            ["the mesh has 768 tetrahedra in region 'rod'", "they make a."]),
    "a region the document does not have": (
        geometry(BAR), lambda: mesh_of(geometry(TWO)),
        ["the mesh has 384 tetrahedra in region 'b', which the layers of this component do not make; they make a."]),
    "two layers the other way round": (
        geometry([layer("l1", 10, "a"), layer("l2", 10, "b")]),
        lambda: mesh_of(geometry([layer("l1", 10, "b"), layer("l2", 10, "a")])),
        ["region 'a' of the mesh spans z 0.01 to 0.02 m", "put it at z 0 to 0.01 m"]),
    "another thickness of the two layers": (
        geometry(TWO), lambda: mesh_of(geometry([layer("l1", 8, "a"), layer("l2", 12, "b")])),
        ["region 'a' of the mesh has a volume of 4e-07 m^3", "it has 6e-07 m^3 (5e-05 m^2 of the domain times 0.012 m of layers)"]),
    "one layer where the document has two": (
        geometry(TWO), lambda: mesh_of(geometry(BAR)),
        ["region 'a' of the mesh spans z 0 to 0.02 m", "put it at z 0 to 0.012 m"]),
    "a part of the box": (geometry(BAR), lambda: with_a_hole(mesh_of(geometry(BAR))),
                          ["region 'a' of the mesh has a volume of", "in this component it has 1e-06 m^3"]),
    "one region in two places, one of them missing": (
        geometry([layer("l1", 6, "a"), layer("l2", 8, "b"), layer("l3", 6, "a")]),
        lambda: mesh_of(geometry([layer("l1", 6, "a"), layer("l2", 14, "b")])),
        ["region 'a' of the mesh has a volume of 3e-07 m^3", "it has 6e-07 m^3"]),
    "one region in two places, at other heights": (
        geometry([layer("l1", 6, "a"), layer("l2", 8, "b"), layer("l3", 6, "a")]),
        lambda: mesh_of(geometry([layer("l1", 7.5, "a"), layer("l2", 5, "b"), layer("l3", 7.5, "a")])),
        ["region 'a' of the mesh spans z 0 to 0.02 m", "put it at z 0 to 0.006 m and z 0.014 to 0.02 m"]),
    "a region that reaches down into a void layer": (
        geometry([layer("l1", 5, "a"), layer("gap", 5, None), layer("l3", 10, "c")]),
        lambda: mesh_of(geometry([layer("l1", 5, "a"), layer("l3", 15, "c")])),
        ["region 'c' of the mesh spans z 0.005 to 0.02 m", "put it at z 0.01 to 0.02 m"]),
    "a layer left out of the mesh": (
        geometry([layer("l1", 8, "a"), layer("l2", 4, "b"), layer("l3", 8, "c")]),
        lambda: mesh_of(geometry([layer("l1", 8, "a"), layer("gap", 4, None), layer("l3", 8, "c")])),
        ["the mesh has no region 'b', which in this component has 2e-07 m^3 (5e-05 m^2 of the domain times 0.004 m "
         "of layers)."]),
    "the background and the layer beside it written as one region": (
        geometry([layer("mid", 10, "a")], z0=5, background="a"),            # background a below and above layer a
        lambda: mesh_of(geometry(BAR)),
        ["the mesh has no region 'background', which in this component has 5e-07 m^3"]),
    "a mesh without regions": (
        geometry(BAR), lambda: without_regions(mesh_of(geometry(BAR))),
        ["the mesh has no tetrahedra in named regions; the layers of this component make a."]),
}


@pytest.mark.parametrize("label", list(MISFITS))
def test_dm3_a_mesh_that_does_not_fit_is_refused_with_both_values(label, monkeypatch):
    block, mesh, words = MISFITS[label]
    monkeypatch.setattr(t3, "_solve", lambda *a, **k: pytest.fail("a mesh that does not fit was solved"))
    said = refused(lambda: simcase.solve_thermal3d(Document.from_dict(document(block=block)), mesh(), verbose=False))
    for expected in words:
        assert expected in said, said
    assert said.startswith(f"{WHERE}: ") and "build_thermal3d_mesh" in said


LONG = MISFITS["twice as long"][1]
RENAMED = MISFITS["another region name"][1]


@pytest.mark.parametrize("kind", list(SOLVE))
@pytest.mark.parametrize("mesh,words", [(LONG, "z 0 to 0.04 m"), (RENAMED, "in region 'rod'")], ids=["long", "renamed"])
def test_dm3_the_solves_of_five_types_refuse_it_before_anything_is_solved(kind, mesh, words, monkeypatch):
    for module, name in ((t3, "_solve"), (joule3d, "_solver"), (mechanics3d, "_solve"), (mechanics3d, "_solve_elastic")):
        monkeypatch.setattr(module, name, lambda *a, **k: pytest.fail("a mesh that does not fit reached the solve"))
    build, solve = SOLVE[kind]
    said = refused(lambda: solve(Document.from_dict(document(kind)), mesh(), verbose=False))
    assert words in said and build.__name__ in said


@pytest.mark.parametrize("check", ["elasticity3d_supports", "check_elasticity3d", "thermoelastic3d_supports",
                                   "check_thermoelastic3d_supports"])
def test_dm3_the_checks_that_take_a_mesh_refuse_it_too(check):
    kind = "mechanics.thermoelastic3d" if "thermoelastic" in check else "mechanics.elasticity3d"
    data = document(kind)
    taken = getattr(simcase, check)(Document.from_dict(copy.deepcopy(data)), simcase.build_thermal3d_mesh(data))
    assert taken == ({"z0": ("x", "y", "z")} if check.endswith("3d_supports") and not check.startswith("check") else None)
    for mesh, words in ((LONG, "z 0 to 0.04 m"), (RENAMED, "in region 'rod'")):
        given = mesh()
        assert words in refused(lambda: getattr(simcase, check)(Document.from_dict(copy.deepcopy(data)), given))


def test_dm3_a_component_in_which_nothing_fills_height_is_refused_and_not_a_python_error():
    for background in (None, "a"):                       # a background with a material has no height left to fill
        data = document(block=geometry([layer("g0", 10, None), layer("g1", 10, None)], background=background))
        data["materials"] = {"a": {"thermal_conductivity": "10 W/(m K)"}}
        said = refused(lambda: simcase.solve_thermal3d(Document.from_dict(data), mesh_of(geometry(BAR)), verbose=False))
        assert said == (f"{WHERE}: no layer of this component has a material and its background fills no height: it "
                        "has no body to solve on a mesh")


@needs_kernel
def test_dm3_the_refusals_of_today_come_first_and_keep_their_words():
    via = {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 20},
        "background": {"material": "a"},
        "features": [{"name": "plug", "type": "box", "xmin": 2, "xmax": 4, "ymin": 1, "ymax": 3, "zmin": 5, "zmax": 9,
                      "material": "b"}]}}}
    other_route = simcase.build_thermal3d_mesh({"openphysics": "0.3", "geometry": via, "mesh": {"element_size": "2.5 mm"}})
    said = refused(lambda: simcase.solve_thermal3d(Document.from_dict(document()), other_route, verbose=False))
    assert said == (f"{WHERE}: a component holding only one layers feature is solved on its meshine.extrude mesh "
                    "(build_thermal3d_mesh), not on a build_mesh3d result")


# ----------------------------------------------------------------------------- DM4

def test_dm4_a_mesh_of_another_element_size_is_taken_as_before():
    data = document()
    own = simcase.solve_thermal3d(Document.from_dict(copy.deepcopy(data)), simcase.build_thermal3d_mesh(data), verbose=False)
    coarse = simcase.build_thermal3d_mesh(document(size="5 mm"))
    result = simcase.solve_thermal3d(Document.from_dict(copy.deepcopy(data)), coarse, verbose=False)
    assert result.mesh is coarse and coarse.num_tets < own.mesh.num_tets
    assert float(np.ptp(result.temperature)) == pytest.approx(50.0, rel=1e-9)


def test_dm4_a_hand_made_mesh_of_the_box_is_taken_as_before():
    data = document()
    made = named_box((0.01, 0.005, 0.02), (2, 1, 4))
    result = simcase.solve_thermal3d(Document.from_dict(copy.deepcopy(data)), made, verbose=False)
    assert result.mesh is made
    z = np.asarray(made.nodes)[:, 2]
    assert np.allclose(result.temperature, 300.0 + 50.0 * z / 0.02, rtol=0, atol=1e-9)   # a linear field, exact on any mesh
    away = named_box((0.01, 0.005, 0.02), (2, 1, 4), origin=(-0.03, 0.007, 0.1))
    data = document(shape="away from the origin")
    assert simcase.solve_thermal3d(Document.from_dict(data), away, verbose=False).mesh is away


def test_dm4_where_one_material_fills_two_touching_layers_a_mesh_needs_no_level_between_them():
    data = document(shape="two touching layers of one material")                 # 12 mm and 8 mm of a
    for given in (named_box((0.01, 0.005, 0.02), (2, 1, 4)),                    # levels at 5, 10 and 15 mm, none at 12
                  mesh_of(geometry(BAR)), mesh_of(geometry(BAR), "5 mm")):        # the same body written as one layer
        result = simcase.solve_thermal3d(Document.from_dict(copy.deepcopy(data)), given, verbose=False)
        z = np.asarray(given.nodes)[:, 2]
        assert result.mesh is given and np.allclose(result.temperature, 300.0 + 50.0 * z / 0.02, rtol=0, atol=1e-9)
    apart = document(block=geometry([layer("l1", 12, "a"), layer("gap", 2, None), layer("l2", 6, "a")]))
    apart["physics"]["p"]["prescribed_temperature"] = {"left": "300 K", "right": "350 K"}
    said = refused(lambda: simcase.solve_thermal3d(Document.from_dict(apart), mesh_of(geometry(BAR)), verbose=False))
    assert "put it at z 0 to 0.012 m and z 0.014 to 0.02 m" in said            # layers that do not touch stay apart


def test_dm4_a_mesh_without_the_names_of_the_faces_passes_the_gate():
    data = document()
    mesh = simcase.build_thermal3d_mesh(copy.deepcopy(data))
    bare = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names))
    assert t3._accept(Document.from_dict(data), bare)[0] is bare          # what a kind does without a face is the kind's


# ----------------------------------------------------------------------------- DM5

def test_dm5_the_limit_from_both_sides():
    data = document()
    doc = Document.from_dict(copy.deepcopy(data))
    mesh = simcase.build_thermal3d_mesh(copy.deepcopy(data))
    assert t3.MESH_FIT == 1e-9

    def scaled(factor):
        return Mesh3D(np.asarray(mesh.nodes) * factor, mesh.tets, regions=mesh.regions,
                      region_names=list(mesh.region_names), tagged_faces=mesh.tagged_faces)
    for factor in (1.0 + 1e-12, 1.0 - 1e-12, 1.0 + 1e-10, 1.0 + 3e-10):       # the last: within 1e-9 of the longest
        assert t3._accept(doc, scaled(factor))[1] == "extrude"              # edge, not of the shortest
    for factor in (1.0 + 1e-6, 1.0 - 1e-6, 1.0 + 1e-8):
        off = scaled(factor)
        assert "does not fit this component" in refused(lambda: t3._accept(doc, off))
    tets = np.asarray(mesh.tets)
    inner = int(np.argmin(np.linalg.norm(np.asarray(mesh.nodes)[tets].mean(axis=1) - [0.005, 0.0025, 0.01], axis=1)))
    keep = np.arange(len(tets)) != inner
    short = Mesh3D(mesh.nodes, tets[keep], regions=np.asarray(mesh.regions)[keep], region_names=list(mesh.region_names),
                   tagged_faces=mesh.tagged_faces)
    said = refused(lambda: t3._accept(doc, short))
    assert "region 'a' of the mesh has a volume of" in said and "in this component it has 1e-06 m^3" in said


def test_dm5_a_mesh_of_more_tetrahedra_than_one_block_is_compared_whole():
    def three(first, second):
        return geometry([layer("l1", 5, first), layer("l2", 5, second), layer("l3", 10, "c")])
    doc = Document.from_dict(document(block=three("a", "b"), size="0.625 mm"))
    mesh = mesh_of(three("a", "b"), "0.625 mm")
    assert mesh.num_tets > 2 * t3._FIT_BLOCK and t3._accept(doc, mesh)[0] is mesh
    regions = np.asarray(mesh.regions)
    assert set(regions[-t3._FIT_BLOCK:].tolist()) == {list(mesh.region_names).index("c")}    # the last block is all c
    short = Mesh3D(mesh.nodes, np.asarray(mesh.tets)[:-1], regions=regions[:-1], region_names=list(mesh.region_names),
                   tagged_faces=mesh.tagged_faces)
    assert "region 'c' of the mesh has a volume of" in refused(lambda: t3._accept(doc, short))
    said = refused(lambda: t3._accept(doc, mesh_of(three("b", "a"), "0.625 mm")))    # wrong in the first blocks only
    assert "region 'a' of the mesh spans z 0.005 to 0.01 m" in said and "put it at z 0 to 0.005 m" in said


def test_dm5_a_node_that_is_not_a_number_is_refused():
    doc = Document.from_dict(document())
    for bad, words in ((np.nan, "y nan to nan m"), (np.inf, "y 0 to inf m")):
        mesh = mesh_of(geometry(BAR))
        mesh.nodes[5, 1] = bad
        assert words in refused(lambda: t3._accept(doc, mesh))


def test_dm5_just_over_the_limit_the_words_give_the_difference_and_the_limit():
    """Nine digits can print alike for a misfit just over the limit, so each refusal also says by how much."""
    def with_nodes(mesh, new):
        return Mesh3D(new, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names),
                      tagged_faces=mesh.tagged_faces)
    doc, mesh = Document.from_dict(document(block=geometry(TWO))), mesh_of(geometry(TWO))
    nodes = np.asarray(mesh.nodes)
    said = refused(lambda: t3._accept(doc, with_nodes(mesh, nodes * [1.0, 1.0, 1.0 + 2e-9])))
    assert "its nodes span x 0 to 0.01 m, y 0 to 0.005 m, z 0 to 0.02 m, and the component's layers span x 0 to 0.01 m, " \
           "y 0 to 0.005 m, z 0 to 0.02 m; they differ by up to 4e-11 m, and the limit is 2e-11 m." in said
    lifted = nodes.copy()
    lifted[np.isclose(nodes[:, 2], 0.012), 2] += 3e-11                           # the level between a and b, moved up
    said = refused(lambda: t3._accept(doc, with_nodes(mesh, lifted)))
    assert "region 'a' of the mesh spans z 0 to 0.012 m, and the layers of this component put it at z 0 to 0.012 m; " \
           "it is outside by up to 3e-11 m, and the limit is 2e-11 m." in said
    barely = nodes + [0.0, 0.0, 2.004e-11]                                       # 0.2 % over: three digits print alike
    said = refused(lambda: t3._accept(doc, with_nodes(mesh, barely)))
    assert "; they differ by up to 2.004e-11 m, and the limit is 2e-11 m." in said
    doc, mesh = Document.from_dict(document()), mesh_of(geometry(BAR))
    wider = np.asarray(mesh.nodes) * [1.0 + 6e-10, 1.0 + 6e-10, 1.0]            # each length within the limit
    said = refused(lambda: t3._accept(doc, with_nodes(mesh, wider)))
    assert "region 'a' of the mesh has a volume of 1e-06 m^3, and in this component it has 1e-06 m^3 (5e-05 m^2 of the " \
           "domain times 0.02 m of layers); they differ by 1.2e-09 of it, and the limit is 1e-09." in said
