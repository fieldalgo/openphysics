# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.driven3d``: a perfectly matched layer inside sides of the domain (``pml.pml_thickness``), and how much came back from it.

A guide that ends in the layer goes on for ever, so S11 is 0 for an empty one and that of the obstacle alone with one (mode matching
with 160 modes, no finite elements; 80 give the same to 5e-5). The cases, the elements through the layer, its strength and the bounds
0.02 on S11 and |S11 - exact| <= 2 returned + 0.01 were registered before the cases were solved.
"""

import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, DocumentError, em_driven3d, matched_layer, mesh3d_arrays, thermal3d  # noqa: E402
from simcase.geometry_document import GeometryError  # noqa: E402
from test_em_driven3d_conductors import box, edges, guide  # noqa: E402

IRIS = [box("iris", (12, 20), (0, 10), (20, 21))]                       # opening 0 to 12 mm in x


def ended(features=(), length=35, ratio=1.1, layer=None, **more):
    """The 20 x 10 mm guide with its port at z0 and a layer of 15 mm at the other end."""
    data = guide(list(features), length, ratio, size="5 mm", ports=("z0",), **more)
    data["physics"]["em1"]["pml"] = {"pml_thickness": layer or {"z1": "15 mm"}}
    return data


def run(data):
    return simcase.run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def refused(data):
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(data).validate()
    return caught.value


def meshed(data):
    doc = Document.from_dict(data)
    doc.validate()
    mesh, _route, built = thermal3d.build(doc)
    return em_driven3d.solver_call(doc, mesh, built)[:2]


@pytest.mark.parametrize("features, length, ratio, exact", [
    ((), 35, 1.1, 0.0), (IRIS, 41, 1.3, -0.77670 + 0.38719j)], ids=["empty", "iris 5 mm before the layer"])
def test_a_guide_that_ends_in_the_layer_goes_on_for_ever(features, length, ratio, exact):
    result = run(ended(features, length, ratio))
    error = abs(result.scattering_parameter[0, 0] - exact)
    assert error <= 0.02                                                # an absorbing face is 0.41 and 0.055 off
    assert error <= 2.0 * result.layer_return + 0.01
    assert "W-LAYER-RETURN" not in [d.code for d in result.doc.diagnostics]
    assert result.summary()["layer_return"] == result.layer_return
    assert any("came back from the matched layer" in line for line in result.log)


def test_what_comes_back_near_the_cutoff_is_measured_and_named():
    """At 1.01 times the cutoff the wave is so slow along the guide that an ideal layer returns 1e-8 ** 0.14 = 0.075 of it."""
    result = run(ended(ratio=1.01))
    returned = abs(result.scattering_parameter[0, 0])
    assert returned == pytest.approx(1e-8 ** np.sqrt(1 - 1 / 1.01 ** 2), abs=0.01)
    assert result.layer_return == pytest.approx(returned, rel=0.2)
    found = [d for d in result.doc.diagnostics if d.code == "W-LAYER-RETURN"]
    assert len(found) == 1 and found[0].path == "physics.em1.pml.pml_thickness"


def test_the_layer_has_its_own_regions_planes_and_elements():
    """An opening in a conducting plane: the plane goes through the layer, and two sides of the layer overlap at the box's edges."""
    data = ended([box("plate", (-20, 40), (-20, 30), (0, 10)), box("throat", (0, 20), (0, 10), (0, 10), "physmat:vacuum")],
                 layer={side: "9 mm" for side in ("x0", "x1", "y0", "y1", "z1")})
    component = data["geometry"]["components"]["g"]
    component["domain"].update(xmin=-20, xmax=40, ymin=-20, ymax=30)
    component["selections"] = {"port": {"boundary": "throat.z0"}}
    data["physics"]["em1"]["ports"] = ["port"]
    mesh, kwargs = meshed(data)
    lower, upper = (np.array(getattr(kwargs["pml"], f"{k}_corner_position")) for k in ("lower", "upper"))
    assert lower == pytest.approx([-0.011, -0.011, 0.0]) and upper == pytest.approx([0.031, 0.021, 0.026])
    corners, names = mesh.nodes[mesh.tets], np.array(mesh.region_names)[mesh.regions]
    inside = np.all((corners > lower - 1e-9) & (corners < upper + 1e-9), axis=(1, 2))
    beyond = np.any(np.all(corners < lower + 1e-9, axis=1) | np.all(corners > upper - 1e-9, axis=1), axis=1)
    assert np.all(inside ^ beyond)                                      # no tetrahedron crosses a face of the inner box
    assert np.array_equal(np.char.startswith(names, "pml:"), ~inside)
    assert kwargs["pml"].pml_thickness == pytest.approx({s: 0.009 for s in ("x0", "x1", "y0", "y1", "z1")})
    # exp(-2 rate d / (3 c)) = 1e-8 along the normal
    assert np.exp(-2 * kwargs["pml"].pml_absorption_rate["z1"] * 0.009 / (3 * 299792458.0)) == pytest.approx(1e-8, rel=1e-6)
    from simcase import geometry_engine3d as engine
    doc = Document.from_dict(data)
    comp = doc.component
    sizes = engine.region_sizes(thermal3d._plan(doc, em_driven3d.TYPE).complex, comp, engine._mesh_options(doc.data, comp))[0]
    assert sizes["background"] == 5 * 10 ** 9 and {sizes[r] for r in sizes if r.startswith("pml:")} == {3 * 10 ** 9}


@pytest.mark.parametrize("order, count", [(1, 6), (2, 3)])
def test_no_document_gets_a_layer_of_one_element(order, count):
    """A thin layer beside large elements, also where the document asks for large ones in it: its elements stay thickness / count."""
    from simcase import geometry_engine3d as engine
    data = ended(length=23, layer={"z1": "3 mm"}, order=order, controls=[{"select": "pml:z1", "element_size": "5 mm"}])
    data["geometry"]["components"]["g"]["background"]["element_size"] = "5 mm"
    doc = Document.from_dict(data)
    comp = doc.component
    sizes = engine.region_sizes(thermal3d._plan(doc, em_driven3d.TYPE).complex, comp, engine._mesh_options(doc.data, comp))[0]
    assert sizes["pml:z1"] == 3 * 10 ** 9 // count
    mesh, _kwargs = meshed(data)
    z = mesh.nodes[mesh.tets][np.array(mesh.region_names)[mesh.regions] == "pml:z1"][:, :, 2]
    extent = np.ptp(z, axis=1)                                          # the size is the mesher's target, not its bound
    assert np.mean(extent) <= 1.1 * 0.003 / count and np.max(extent) < 0.75 * 0.003     # none goes through the layer


def test_metal_in_the_layer_goes_through_it_along_its_direction():
    def said(z, y=(0, 4), **more):
        data = ended([box("post", (8, 12), y, z)])
        data["physics"]["em1"]["pml"]["pml_thickness"].update(more)
        return data
    for z in ((0, 35), (10, 20), (20, 35)):                             # a ridge; a body that ends, or begins, at the inner face
        Document.from_dict(said(z)).validate()
    for z, face in (((10, 25), "post.z1"), ((22, 30), "post.z0"), ((25, 35), "post.z0")):
        error = refused(said(z))
        assert error.path == "physics.em1.pml.pml_thickness.z1" and face in str(error)
    # where two sides of the layer overlap the rule holds along both: through z1, but its top ends inside y1
    wide = said((20, 35), (7, 10), y1="2 mm")
    wide["geometry"]["components"]["g"]["domain"]["ymax"] = 14
    wide["geometry"]["components"]["g"]["selections"] = {"port": {"boundary": "z0"}}
    wide["geometry"]["components"]["g"]["features"].insert(0, box("roof", (0, 20), (10, 14), (0, 15)))
    wide["physics"]["em1"]["ports"] = ["port"]
    Document.from_dict(wide).validate()                                 # the post ends at 10 mm, before y1 (12 to 14 mm)
    wide["geometry"]["components"]["g"]["features"][1]["ymax"] = 13
    error = refused(wide)
    assert error.path == "physics.em1.pml.pml_thickness.y1" and "post.y1" in str(error)


def test_a_sharp_edge_on_the_inner_face_is_graded_on_both_sides():
    data = ended([box("iris", (12, 20), (0, 10), (19, 20))], 35)
    assert ((12, 0, 20), (12, 10, 20)) in edges(data)
    mesh, _kwargs = meshed(data)
    corners = mesh.nodes[mesh.tets]
    size = np.linalg.norm(corners[:, 0] - corners[:, 1], axis=1)
    near = np.linalg.norm(corners.mean(axis=1)[:, [0, 2]] - (0.012, 0.020), axis=1) < 0.001
    behind = corners.mean(axis=1)[:, 2] > 0.020
    assert (near & behind).sum() > 5 and (near & ~behind).sum() > 5
    assert size[near & behind].max() < 0.002 and size[near & ~behind].max() < 0.002


def test_refusals():
    where = "physics.em1.pml.pml_thickness"
    cases = [({"z1": "35 mm"}, f"{where}.z1", "E-CONTRACT", "the layer takes all of the domain"),
             ({"z0": "20 mm", "z1": "15 mm"}, f"{where}.z0", "E-CONTRACT", "the layer takes all of the domain"),
             ({"z1": "0 mm"}, f"{where}.z1", "E-DOMAIN", "> 0"), ({"z1": 15}, f"{where}.z1", "E-UNIT-MISSING", "unit"),
             ({"left": "15 mm"}, f"{where}.left", "E-KEY-UNKNOWN", "z1"),
             ({"z0": "5 mm"}, "physics.em1.ports[0]", "E-CONTRACT", "'z0' reaches the layer on z0"),
             ({"x0": "5 mm", "z1": "15 mm"}, "physics.em1.ports[0]", "E-CONTRACT", "'z0' reaches the layer on x0")]
    for layer, path, code, words in cases:
        error = refused(ended(layer=layer))
        assert (error.path, error.code) == (path, code) and words in str(error), layer
    data = ended()
    data["physics"]["em1"]["pml"] = {"pml_thickness": {}}
    assert refused(data).code == "E-KEY-MISSING"
    data = ended()
    data["physics"]["em1"]["absorbing"] = ["z1"]
    assert "'z1' reaches the layer on z1" in str(refused(data))
    data = ended([box("slab", (0, 20), (0, 10), (10, 25), "glass")])
    data["materials"] = {"glass": {"relative_permittivity": 2.0}}
    error = refused(data)
    assert error.path == f"{where}.z1" and "'slab' puts 'glass' there" in str(error)
    data["materials"]["glass"]["relative_permittivity"] = 1.0
    Document.from_dict(data).validate()
    other = guide([], 35)
    other["physics"] = {"heat": {"type": "thermal.steady3d", "pml": {"pml_thickness": {"z1": "5 mm"}}}}
    with pytest.raises(DocumentError):
        Document.from_dict(other).validate()


def test_a_mesh_over_a_limit_names_the_thin_layer_that_makes_it():
    words = "The matched layer on z1 is 0.5 mm thick and takes 3 elements through it, so they are 0.166667 mm there: make the layer thicker"
    data = ended(length=22, layer={"z1": "0.5 mm"}, element_count_limit=1000)
    with pytest.raises(GeometryError) as caught:                        # before meshing
        thermal3d.build(Document.from_dict(data))
    assert caught.value.code == "E-MESH-ESTIMATE" and words in str(caught.value)
    data = ended(length=22)
    doc = Document.from_dict(data)
    doc.validate()
    mesh, _route, built = thermal3d.build(doc)
    mesh, kwargs, _tags = em_driven3d.solver_call(doc, mesh, built)
    with pytest.MonkeyPatch.context() as patch:                         # after meshing: the limit lowered instead of a large mesh
        patch.setitem(em_driven3d.MAXIMUM_UNKNOWNS, 2, 100)
        with pytest.raises(DocumentError) as caught:
            em_driven3d.check_size(mesh, kwargs, Document.from_dict(ended(length=22, layer={"z1": "0.5 mm"})))
        assert caught.value.code == "E-MESH-COUNT" and words in str(caught.value)
        with pytest.raises(DocumentError) as caught:                    # 15 mm / 3 is the element size: the layer is not the cause
            em_driven3d.check_size(mesh, kwargs, doc)
        assert "matched layer" not in str(caught.value) and "Use a larger mesh.element_size" in str(caught.value)


def test_the_layer_is_part_of_the_mesh_digest_and_of_no_other_document():
    layered, plain = ended(), ended()
    del plain["physics"]["em1"]["pml"]
    thicker, order = ended(layer={"z1": "14 mm"}), ended(order=1)
    assert len({mesh3d_arrays.mesh_digest(d) for d in (layered, plain, thicker, order)}) == 4
    first = copy.deepcopy(plain)
    first["physics"]["em1"]["element_order"] = 1
    assert mesh3d_arrays.mesh_digest(first) == mesh3d_arrays.mesh_digest(plain)
    assert matched_layer.written(plain) is None and Document.from_dict(plain).component.matched_layer is None


def test_a_lone_stack_of_layers_takes_the_layer_too():
    data = ended([{"name": "stack", "type": "layers", "z0": 0,
                   "layers": [{"name": "air", "thickness": 35, "material": "physmat:vacuum"}]}])
    mesh, kwargs = meshed(data)
    assert "pml" in kwargs and "pml:z1" in mesh.region_names
