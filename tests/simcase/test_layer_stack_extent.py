# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A 3D component of one ``layers`` feature is its domain: the layers are clipped to it and a background with a
material fills the height they leave.

Until 2026-12-23 the ``meshine.extrude`` route took the layers alone, so a domain lower or higher than the stack was
ignored without a word and the answer was that of another body. Fixed before the code: the heat through a clipped or
filled stack is the series resistance's within 1e-10; a document whose layers reach beyond the domain gives the arrays
of the same body written without that, bit for bit.
"""
import copy

import numpy as np
import pytest

from simcase import Document, DocumentError, build_mesh3d, build_thermal3d_mesh, estimate_mesh3d, run
from simcase.geometry_document import GeometryError
from simcase.stack import StackError, read_stack

K = {"a": 1.0, "b": 4.0, "c": 7.0}                                    # W/(m K)
ENDS = {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "310 K"}}


def document(z, layers, background=None, z0=0, physics=ENDS, size="2.5 mm"):
    """20 mm x 10 mm; ``layers`` as (thickness in mm, material) from ``z0``; ``z`` the domain's height."""
    return {"openphysics": "0.3", "name": "stack",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10, "zmin": z[0], "zmax": z[1]},
                "background": {"material": background},
                "features": [{"name": "s", "type": "layers", "z0": z0,
                              "layers": [{"name": f"l{i}", "thickness": t, "material": m} for i, (t, m) in enumerate(layers)]}]}}},
            "materials": {m: {"thermal_conductivity": f"{k} W/(m K)", "youngs_modulus": f"{k} GPa", "poisson_ratio": 0.3,
                              "electrical_conductivity": f"{k} S/m"} for m, k in K.items()},
            "physics": {"p": copy.deepcopy(physics)}, "mesh": {"element_size": size}}


def component(data):
    return data["geometry"]["components"]["c"]


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def heat(result):
    return result.summary()["reaction_heat_rate_by_boundary"]["z1"]["value"]


#: (domain, layers, background, z0) and the body it is, from below, as (thickness in mm, material)
BODIES = {
    "lower than the stack": ((0, 5), [(10, "a")], None, 0, [(5, "a")]),
    "higher, solid": ((0, 20), [(10, "a")], "a", 0, [(20, "a")]),
    "from below the stack, solid": ((-5, 10), [(10, "a")], "a", 0, [(15, "a")]),
    "higher, another solid": ((0, 20), [(10, "a")], "b", 0, [(10, "a"), (10, "b")]),
    "solid on both sides": ((-4, 16), [(10, "a")], "b", 0, [(4, "b"), (10, "a"), (6, "b")]),
    "cut inside the first and the last layer": ((1, 8), [(3, "a"), (3, "b"), (4, "c")], None, 0, [(2, "a"), (3, "b"), (2, "c")]),
    "cut below, solid above": ((2, 12), [(10, "a")], "c", 0, [(8, "a"), (2, "c")]),
    "a layer left out": ((0, 4), [(3, "a"), (4, "c")], None, -3, [(4, "c")]),
    "higher, void": ((-3, 20), [(10, "a")], None, 0, [(10, "a")]),
    "no layer inside, solid": ((0, 5), [(10, "a")], "b", 50, [(5, "b")])}


@pytest.mark.parametrize("case", BODIES)
def test_the_heat_is_that_of_the_body_in_the_domain(case):
    z, layers, background, z0, body = BODIES[case]
    result = solve(document(z, layers, background, z0))
    want = 2e-4 * 10 / sum(1e-3 * t / K[m] for t, m in body)
    assert heat(result) == pytest.approx(want, rel=1e-10)
    assert float(result.mesh.volumes().sum()) == pytest.approx(2e-4 * sum(t for t, _m in body) * 1e-3, rel=1e-12)


def test_the_general_route_gives_the_same_heat():
    """A small box of the layer's own material takes the document to meshloom, which always clipped."""
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("meshloom's kernel is not built")
    data = document((0, 5), [(10, "a")])
    boxed = copy.deepcopy(data)
    component(boxed)["features"].append({"name": "chip", "type": "box", "xmin": 1, "xmax": 3, "ymin": 1, "ymax": 3, "zmin": 1,
                                         "zmax": 3, "material": "a"})
    assert heat(solve(data)) == pytest.approx(heat(solve(boxed)), rel=1e-10)


KINDS = {
    "thermal.steady3d": ENDS,
    "mechanics.elasticity3d": {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}, "traction": {"z1": ["0 Pa", "1 kPa", "1 MPa"]}},
    "mechanics.modes3d": {"type": "mechanics.modes3d", "supports": {"z0": "fixed"}, "mode_count": 2},
    "joule.steady3d": {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                       "prescribed_temperature": {"z0": "300 K"}}}


@pytest.mark.parametrize("kind", KINDS)
def test_layers_beyond_the_domain_change_nothing(kind):
    data = document((0, 7), [(3, "a"), (4, "b")], physics=KINDS[kind])
    for record in data["materials"].values():
        record["mass_density"] = "1000 kg/m^3"
    longer = copy.deepcopy(data)
    stack = component(longer)["features"][0]
    stack["z0"] = -2
    stack["layers"][0]["thickness"], stack["layers"][1]["thickness"] = 5, 9
    one, other = solve(data).arrays(), solve(longer).arrays()
    assert one.keys() == other.keys() and all(one[k].tobytes() == other[k].tobytes() for k in one)


def test_a_filled_height_is_the_layer_it_stands_for():
    data = document((0, 7), [(3, "a"), (4, "b")])
    component(data)["features"][0]["layers"][1]["region"] = "top"
    filled = document((0, 7), [(3, "a")], "b")
    one, other = solve(data).arrays(), solve(filled).arrays()
    assert all(one[k].tobytes() == other[k].tobytes() for k in one)
    assert build_thermal3d_mesh(filled).region_names == ["a", "background"]


def test_every_layer_outside_a_void_domain_is_refused():
    with pytest.raises(DocumentError, match="'s': every layer lies outside the domain"):
        Document.from_dict(document((0, 5), [(10, "a")], None, 50))


def test_a_stack_that_ends_on_the_domain_up_to_rounding_is_taken_as_it_is():
    """Three layers of 1/3 mm end 1 pm below 1 mm: no layer of 1 pm is made of the background."""
    third = 0.333333333333
    data = document((0, 1), [(third, "a"), (third, "b"), (third, "c")], "a", size="1 mm")
    assert build_thermal3d_mesh(data).region_names == ["a", "b", "c"]
    component(data)["domain"]["zmax"] = 1.001                                     # a real gap of 1 um
    assert build_thermal3d_mesh(data).region_names == ["a", "b", "c", "background"]


def test_a_source_on_the_feature_is_in_its_layers_only():
    data = document((0, 20), [(10, "a")], "b")
    data["physics"]["p"].update(prescribed_temperature={"z0": "300 K"}, heat_source_density={"s": "1e6 W/m^3"})
    assert solve(data).summary()["generated_heat_rate"]["value"] == pytest.approx(1e6 * 2e-6, rel=1e-12)


@pytest.mark.parametrize("name", [{"region": "background"}, {}])
def test_a_layer_may_not_take_the_name_of_the_background_that_fills_the_rest(name):
    """Both would be one region, and a source on the feature heated the background too: 4 W where 2 W were asked."""
    material = "a" if name else "background"
    data = document((0, 20), [(10, material)], material)
    data["materials"]["background"] = data["materials"]["a"]
    component(data)["features"][0]["layers"][0].update(name)
    data["physics"]["p"].update(prescribed_temperature={"z0": "300 K"}, heat_source_density={"s": "1e6 W/m^3"})
    with pytest.raises((GeometryError, DocumentError), match="feature 's', layer 'l0': its cell is named 'background'.*give the layer another region"):
        solve(data)
    component(data)["domain"]["zmax"] = 10                                        # nothing to fill: the name is the layer's own
    assert solve(data).summary()["generated_heat_rate"]["value"] == pytest.approx(1e6 * 2e-6, rel=1e-12)


def test_a_source_on_the_feature_is_not_in_the_background_when_its_layer_of_that_name_is_left_out():
    data = document((0, 20), [(10, "a"), (5, "b")], "b", z0=5)
    component(data)["features"][0]["layers"][1]["region"] = "background"
    component(data)["domain"].update(zmin=0, zmax=15)
    data["physics"]["p"].update(prescribed_temperature={"z0": "300 K"}, heat_source_density={"s": "1e6 W/m^3"})
    assert solve(data).summary()["generated_heat_rate"]["value"] == pytest.approx(1e6 * 2e-6, rel=1e-12)


def notes(data):
    document = Document.from_dict(copy.deepcopy(data))
    document.validate()
    return [(d.path.rsplit(".", 1)[1], d.severity, d.message) for d in document.diagnostics if d.code == "I-LAYER-CLIPPED"]


def test_a_layer_that_the_domain_cuts_or_leaves_out_is_named():
    assert notes(document((0, 3), [(5, "a"), (5, "b")])) == [
        ("layers[0]", "info", "layer 'l0' (z = 0 to 5 mm) is cut to 3 mm: the domain is z = 0 to 3 mm."),
        ("layers[1]", "info", "layer 'l1' (z = 5 to 10 mm) is left out: the domain is z = 0 to 3 mm.")]
    assert notes(document((0, 10), [(5, "a"), (5, "b")])) == notes(document((-2, 12), [(5, "a"), (5, "b")], "c")) == []
    assert notes(document((6, 10), [(5, "a"), (5, "b")])) == [                    # a domain that starts above a layer
        ("layers[0]", "info", "layer 'l0' (z = 0 to 5 mm) is left out: the domain is z = 6 to 10 mm."),
        ("layers[1]", "info", "layer 'l1' (z = 5 to 10 mm) is cut to 4 mm: the domain is z = 6 to 10 mm.")]
    assert notes(document((0, 4.999997), [(5, "a")])) == [                        # 3 nm less, said as it is
        ("layers[0]", "info", "layer 'l0' (z = 0 to 5 mm) is cut to 4.999997 mm: the domain is z = 0 to 4.999997 mm.")]


def test_a_name_given_to_two_materials_names_the_second_layer():
    data = document((0, 10), [(5, "a"), (5, "b")])
    for lay in component(data)["features"][0]["layers"]:
        lay["region"] = "x"
    with pytest.raises((GeometryError, DocumentError), match="feature 's', layer 'l1': its cell name 'x' already has material 'a', not 'b'"):
        solve(data)


def test_a_message_names_the_layers_that_are_meshed():
    """A floating body is named by its layers: with one left out below, or a background below, the names were one off."""
    from simcase import thermal3d as t3
    for data, names in ((document((3, 10), [(3, "a"), (3, "b"), (4, "c")]), ["l1", "l2"]),
                        (document((-5, 6), [(3, "a"), (3, "b")], "c"), ["background", "l0", "l1"])):
        doc = Document.from_dict(data)
        doc.validate()
        mesh = build_thermal3d_mesh(data)
        z = np.asarray(mesh.nodes)[np.asarray(mesh.tets)][:, :, 2].mean(axis=1)
        cuts = {"l0": (0, 3e-3), "l1": (3e-3, 6e-3), "l2": (6e-3, 1e-2), "background": (-5e-3, 0)}
        assert [t3.body_label(doc, mesh, "extrude", (z > a) & (z < b)) for a, b in map(cuts.get, names)] == names


def test_the_smaller_size_of_layers_and_background_is_used_and_counted():
    data = document((0, 20), [(10, "a")], "b", size="5 mm")
    coarse = build_thermal3d_mesh(data).num_tets
    component(data)["background"]["element_size"] = "2.5 mm"
    mesh = build_thermal3d_mesh(data)
    assert mesh.num_tets > 4 * coarse and estimate_mesh3d(data).tetrahedra == mesh.num_tets
    component(data)["domain"]["zmax"] = 10                                        # no background is meshed: its size is not asked
    assert build_thermal3d_mesh(data).num_tets == coarse / 2


def test_the_stack_reader_gives_the_layers_of_the_mesh():
    layers = read_stack(document((1, 8), [(3, "a"), (3, "b"), (4, "c")])).layers
    assert [(x.material, x.z0, x.z1) for x in layers] == [("a", 1e-3, 3e-3), ("b", 3e-3, 6e-3), ("c", 6e-3, 8e-3)]
    assert [x.thickness for x in layers] == pytest.approx([2e-3, 3e-3, 2e-3], rel=1e-12)
    with pytest.raises(StackError, match="its background fills height"):
        read_stack(document((0, 20), [(10, "a")], "b"))


# ----------------------------------------------------------------------------- an element_size on a void, in 3D

def pierced():
    data = document((0, 10), [(10, "a")])
    component(data)["features"].append({"name": "hole", "type": "box", "xmin": 8, "xmax": 12, "ymin": 4, "ymax": 6, "zmin": 0,
                                        "zmax": 10, "material": None})
    return data


def test_an_element_size_on_a_void_is_refused_in_3d():
    if not pytest.importorskip("meshloom").kernel_available():
        pytest.skip("meshloom's kernel is not built")
    data = pierced()
    plain = build_mesh3d(data).mesh.num_tets
    data["mesh"]["controls"] = [{"select": "hole", "element_size": "0.5 mm"}]
    with pytest.raises(GeometryError, match='select "hole" is void, which is not meshed') as err:
        build_mesh3d(data)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "mesh.controls[0].element_size")
    with pytest.raises(GeometryError, match="is void"):
        estimate_mesh3d(data)
    data["mesh"]["controls"] = [{"select": {"any": ["hole", "a"]}, "element_size": "2 mm"}]          # partly meshed: taken
    assert build_mesh3d(data).mesh.num_tets > plain
    data["mesh"]["controls"] = [{"select": "hole", "near": "1 mm", "far": "2.5 mm", "refinement_distance": "3 mm"}]
    assert build_mesh3d(data).mesh.num_tets > plain                                                  # what the refusal advises
