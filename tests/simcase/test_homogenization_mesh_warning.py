# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CELL-MESH`` of the homogenization documents (docs/packages/simcase/homogenization.md#the-mesh-warning)."""
import copy
import math

import numpy as np
import pytest

from simcase import Document, _homogenization_error as mesh_error, run

SIZE = 10e-6


def cell(size, feature, inside, outside, kind="mechanics.homogenization2d", plane="strain", form="mirrored_quarter"):
    """A 10 um square cell with one feature, drawn as its lower quarter (20 um across) when mirrored."""
    def material(values):
        return ({"thermal_conductivity": f"{values} W/(m K)"} if kind.startswith("thermal") else
                {"youngs_modulus": f"{values[0]} GPa", "poisson_ratio": values[1]})
    entry = {"type": kind, "cell": form, **({"plane": plane} if kind == "mechanics.homogenization2d" else {})}
    domain = {f"{a}{e}": v for a in ("xyz" if kind.endswith("3d") else "xy") for e, v in (("min", 0), ("max", 10))}
    component = {"dimension": kind[-2:], "length_unit": "um", "domain": domain, "background": {"material": "m"},
                 "features": [{"name": "i", "material": "i", **feature}]}
    if kind.endswith("2d"):
        component["depth"] = None
    return {"openphysics": "0.3", "name": "cell", "geometry": {"version": 1, "components": {"c": component}},
            "materials": {"m": material(outside), "i": material(inside)}, "physics": {"h": entry},
            "mesh": {"element_size": f"{size} um"}}


def circle(r):
    return {"type": "circle", "cx": 10, "cy": 10, "r": r}


def solve(data):
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-CELL-MESH"]


def estimated(result, mirrored=True):
    """What each part adds to the diagonal entries, as shares of them, and the gap."""
    from simcase.homogenization import solver_arguments
    solution, shape, gap = mesh_error.estimate(result, result.doc.component, 1e-12, mirrored,
                                               solver_arguments(result.doc, result.region_materials))
    whole = np.diag(result.tensor)
    return np.diag(solution) / whole, np.diag(shape) / whole, gap


@pytest.mark.parametrize("feature, inside, outside", [
    (circle(6), (70, .22), (3, .45)), (circle(5), (.1, .2), (10, .3)),
    ({"type": "rect", "x": 4, "y": 3, "w": 6, "h": 7}, (.05, .3), (10, .3))])
def test_a_coarse_cell_is_told_by_how_much_and_the_named_size_helps(feature, inside, outside):
    coarse, said = solve(cell(4, feature, inside, outside))
    exact = np.diag(solve(cell(.35, feature, inside, outside))[0].tensor)
    wrong = max(np.diag(coarse.tensor) / exact - 1, key=abs)
    assert wrong > .05 and len(said) == 1 and said[0].path == "mesh.element_size"
    assert .5 < float(said[0].message.split("is about ")[1].split(" %")[0]) / 100 / wrong < 2
    size, unit = said[0].message.split("element_size of about ")[1].split(",")[0].split()
    finer, _said = solve(cell(float(size) * {"um": 1, "nm": 1e-3}[unit], feature, inside, outside))
    assert abs(max(np.diag(finer.tensor) / exact - 1, key=abs)) < .05


def test_a_fine_cell_and_exact_layers_are_not_doubted():
    assert not solve(cell(.5, circle(6), (70, .22), (3, .35)))[1]
    strip = {"type": "rect", "x": 0, "y": 6, "w": 10, "h": 4}
    result, said = solve(cell(4, strip, 100, 1, "thermal.homogenization2d"))
    np.testing.assert_allclose(np.diag(result.tensor), [.4 * 100 + .6, 1 / (.4 / 100 + .6)], rtol=1e-12)
    assert not said and np.abs(estimated(result)[0]).max() < 1e-20


def test_equal_materials_have_no_error():
    result, said = solve(cell(4, circle(6), (70, .3), (70, .3)))
    solution, shape, gap = estimated(result)
    assert not said and max(np.abs(solution).max(), np.abs(shape).max()) < 1e-20 and gap is None


@pytest.mark.parametrize("inside", [1e4, 1e-4])
def test_circles_that_nearly_touch_are_told(inside):
    """The flat faces widen the gap that carries, or blocks, most of the flux; the estimate alone is below the limit."""
    result, said = solve(cell(5, circle(9.97), inside, 1, "thermal.homogenization2d"))
    exact = np.diag(solve(cell(.3, circle(9.97), inside, 1, "thermal.homogenization2d"))[0].tensor)
    solution, shape, gap = estimated(result)
    assert abs(result.tensor[0, 0] / exact[0] - 1) > .1 > .03 > abs(solution + shape).max()
    assert gap == pytest.approx(60e-9) and "gap of 60 nm between two curved surfaces" in said[0].message
    assert estimated(solve(cell(5, circle(9.97), 3, 1, "thermal.homogenization2d"))[0])[2] is None      # three times apart


def row(first, second, x, r_first, r_second, size=2.5):
    """Circles on the cell's mid line: one in the middle, the other centred at x and its image."""
    data = cell(size, circle(r_first), first, 1, "thermal.homogenization2d")
    data["geometry"]["components"]["c"]["features"].append({"name": "j", "type": "circle", "cx": x, "cy": 10, "r": r_second,
                                                            "material": "j"})
    data["materials"]["j"] = {"thermal_conductivity": f"{second} W/(m K)"}
    return data


@pytest.mark.parametrize("first, second, told", [(1e3, 1e3, True), (1e-3, 1e-3, True), (1e3, 1e-3, False), (1e3, 2, False)])
def test_a_row_of_circles_counts_where_all_of_them_differ_alike(first, second, told):
    """Circles 50 nm apart from one cell to the next: the row carries, or blocks, only when both kinds do."""
    gap = estimated(solve(row(first, second, 0, 5, 4.95))[0])[2]
    assert gap == pytest.approx(50e-9, rel=1e-3) if told else gap is None


def test_circles_that_stand_close_but_reach_no_other_cell_are_not_doubted_for_their_gap():
    assert estimated(solve(row(1e3, 1e3, 4.55, 4, 1.4))[0])[2] is None


def test_links_between_cells_span_only_with_a_way_through():
    spans = mesh_error._spans
    assert not spans(2, []) and not spans(2, [(0, 1, (0, 0, 0))]) and not spans(2, [(0, 1, (1, 0, 0))])
    assert spans(1, [(0, 0, (0, 1, 0))]) and spans(2, [(0, 1, (0, 0, 0)), (0, 1, (-1, 0, 0))])
    ring = [(0, 1, (1, 0, 0)), (1, 2, (0, 1, 0)), (2, 0, (-1, -1, 0))]               # around and back: no way through
    assert not spans(3, ring) and spans(3, [*ring[:2], (2, 0, (-1, 0, 0))])


def test_a_nearly_incompressible_material_is_named():
    message = solve(cell(4, circle(6), (.1, .2), (10, .499)))[1][0].message
    assert "At a poisson_ratio of 0.499 linear cells stay too stiff" in message
    assert "poisson_ratio" not in solve(cell(4, circle(6), (.1, .2), (10, .3)))[1][0].message


def test_a_sphere_drawn_by_a_few_points_is_told():
    pytest.importorskip("meshloom")
    from meshloom import kernel_available
    if not kernel_available():
        pytest.skip("meshloom's kernel is not built")
    ball = {"type": "sphere", "cx": 5, "cy": 5, "cz": 5, "r": 4.4}
    result, said = solve(cell(2.5, ball, .006, 1, "thermal.homogenization3d", form="mirrored_octant"))
    solution, shape, _gap = estimated(result)
    share = 4 / 3 * math.pi * .44 ** 3
    dilute = (1 - share) / (1 + share / 2)                                      # Maxwell; exact to a few per cent here
    assert result.tensor[0, 0] / dilute - 1 > .1 and shape.min() > .02
    assert "flat faces stand for the curved surfaces" in said[0].message


# ----------------------------------------------------------------------------- the parts, against their definitions

def test_the_solution_part_against_its_definition():
    """Element by element, with another quadrature and the averages gathered by position across the cell's sides."""
    result, _said = solve(cell(4, circle(6), (70, .22), (3, .45)))
    mesh, plane = result.mesh, {"i": (70e9, .22), "m": (3e9, .45)}
    x, regions = np.asarray(mesh.nodes), [mesh.region_names[i] for i in mesh.regions]
    law = {}
    for region in set(regions):
        young, nu = plane[result.region_materials[region]]
        law[region] = np.array([[1 + nu, 0, 0], [0, 1 + nu, 0], [0, 0, 2 * (1 + nu)]]) / young
        law[region][:2, :2] -= nu * (1 + nu) / young
    area = np.asarray(mesh.areas())
    places = {}
    lo, span = x.min(axis=0), np.ptp(x, axis=0)
    where = [tuple(np.round((p - lo) / span, 9) % 1) for p in x]
    for t, tri in enumerate(mesh.triangles):
        for n in tri:
            places.setdefault((where[n], regions[t]), []).append(t)
    points = np.array([[4, 1, 1], [1, 4, 1], [1, 1, 4]]) / 6
    for load, got in enumerate(estimated(result)[0]):
        s = result.solution.stress[load]
        lost = whole = 0.0
        for t, tri in enumerate(mesh.triangles):
            nodal = [np.average(s[ts], axis=0, weights=area[ts]) for ts in (places[where[n], regions[t]] for n in tri)]
            off = points @ np.array(nodal) - s[t]
            lost += area[t] * np.einsum("pi,ij,pj->", off, law[regions[t]], off) / 3
            whole += area[t] * s[t] @ law[regions[t]] @ s[t]
        assert got == pytest.approx(lost / whole, rel=1e-9)


@pytest.mark.parametrize("dim, axis", [(2, None), (3, None), (3, 2)])
def test_the_slivers_add_up_to_what_the_flat_faces_miss(dim, axis):
    from scipy.spatial import ConvexHull
    rng, centre, r = np.random.default_rng(4), np.array([1., 2., 3.])[:dim], 2.5
    if axis is None:
        p = rng.normal(size=(40, dim))
        p = centre + r * p / np.linalg.norm(p, axis=1)[:, None]
        exact = math.pi * r ** 2 if dim == 2 else 4 / 3 * math.pi * r ** 3
        faces, rest = ConvexHull(p).simplices, 0.0
    else:
        turn = np.sort(rng.uniform(0, 2 * np.pi, 20))
        ring = centre[:2] + r * np.stack([np.cos(turn), np.sin(turn)], 1)
        p = np.vstack([np.column_stack([ring, np.full(20, z)]) for z in (0., 1.5)])
        faces = np.array([f for i in range(20) for f in ([i, (i + 1) % 20, i + 20], [(i + 1) % 20, i + 20, (i + 1) % 20 + 20])])
        exact, rest = math.pi * r ** 2 * 1.5, 0.0
    on, size, depth = mesh_error._slivers(p[faces], centre, r, axis)
    assert on.all() and size.sum() + rest == pytest.approx(exact - ConvexHull(p).volume, rel=1e-9) and (depth >= 0).all()
    assert not mesh_error._slivers(p[faces], centre, 1.01 * r, axis)[0].any()


def test_the_shape_part_is_the_change_of_the_tensor_with_the_radius():
    """The same mesh shrunk so that its polygon is the circle a little smaller: the change that the slivers foretell."""
    fine = cell(.5, circle(6), 20, 1, "thermal.homogenization2d")
    result, _said = solve(fine)
    shape = estimated(result)[1]
    regions = result.summary()["regions"]
    meshed = regions["i"]["fraction"]
    radius = 10 * math.sqrt(4 * meshed / math.pi)                          # the circle of the polygon's area
    other, _said = solve(cell(.5, circle(round(6 + (6 - radius), 5)), 20, 1, "thermal.homogenization2d"))
    change = result.tensor[0, 0] / other.tensor[0, 0] - 1                  # as much area lost as from circle to polygon
    assert shape[0] == pytest.approx(change, rel=.15) and shape[0] < 0


def test_the_warning_can_be_accepted():
    data = cell(4, circle(6), (70, .22), (3, .45))
    data["physics"]["h"]["accept"] = {"W-CELL-MESH": "a first look"}
    _result, said = solve(data)
    assert said[0].acknowledged == "a first look"


# ----------------------------------------------------------------------------- the moduli, and what stays the same

def test_thin_walls_are_told_by_a_shear_value():
    """Walls 1000 times as stiff as the filling, less than an element thick: the cell resists shear by bending them."""
    data = cell(1.6, {"type": "rect", "x": 0, "y": 0, "w": 10, "h": .67}, (3000, .3), (3, .35))
    data["geometry"]["components"]["c"]["features"].append({"name": "j", "material": "i", "type": "rect", "x": 0, "y": 0, "w": .67, "h": 10})
    walls, [found] = solve(data)
    data["mesh"]["element_size"] = "0.2 um"
    fine, none = solve(data)
    assert not none and walls.tensor[2, 2] > 1.1*fine.tensor[2, 2] and "xy" in found.message


def test_the_worst_value_can_be_a_modulus():
    tensor = np.array([[2., 1.9, 0], [1.9, 2., 0], [0, 0, 1.]])                            # nearly rigid in area, soft along one axis
    name, off = mesh_error.worst_value(tensor, np.diag([.02, .02, 0]), ("xx", "yy", "xy"), True)
    better = np.linalg.inv(tensor - np.diag([.02, .02, 0]))[0, 0]
    assert name.startswith("modulus along") and off == pytest.approx(np.linalg.inv(tensor)[0, 0]**-1*better - 1) and off > .05
    assert mesh_error.worst_value(tensor, tensor, ("xx", "yy", "xy"), True)[1] == 1


@pytest.mark.parametrize("data", [cell(4, circle(6), (70, .22), (3, .45)), cell(5, circle(9.97), 1e4, 1, "thermal.homogenization2d")])
def test_the_warning_changes_no_array(monkeypatch, data):
    after, said = solve(data)
    monkeypatch.setattr(mesh_error, "warn", lambda *args: None)
    before, none = solve(data)
    assert said and not none and before.arrays().keys() == after.arrays().keys()
    for name, value in before.arrays().items():
        assert np.array_equal(value, after.arrays()[name]), name


def test_an_elastic_cell_is_judged_by_its_conductivity_and_expansion_too():
    """A stiffness that hardly varies, beside a conductivity that varies 1,000 times."""
    from simcase import homogenization
    if not hasattr(homogenization, "THERMAL_KEYS"):
        pytest.skip("this simcase gives no thermal values of an elastic cell")
    box = {"type": "box", **{f"{a}{e}": v for a in "xyz" for e, v in (("min", 0), ("max", 8))}}
    d = cell(4, box, (3, .3), (3, .3), kind="mechanics.homogenization3d", form="mirrored_octant")
    assert solve(d)[1] == []
    for name, k in (("i", 1000), ("m", 1)):
        d["materials"][name].update(thermal_conductivity=f"{k} W/(m K)", linear_expansion_coefficient="1e-5 1/K")
    result, [said] = solve(d)
    assert "the effective conductivity in (" in said.message and "too high" in said.message
    exact = np.diag(solve({**d, "mesh": {"element_size": "2 um"}})[0].conductivity.thermal_conductivity)
    assert max(np.diag(result.conductivity.thermal_conductivity)/exact) > 1.02


def test_two_errors_that_cancel_are_told():
    """A stiff sphere on few elements: linear cells make it too stiff by about as much as its flat faces make it too soft. Second-order
    elements on a finer mesh, with the volume of the sphere kept, put the moduli 7 to 17 % lower."""
    _, [said] = solve(cell(4, {"type": "sphere", "cx": 5, "cy": 5, "cz": 5, "r": 2.61}, (23.5, .3), (1, .3), kind="mechanics.homogenization3d",
                           form="mirrored_octant"))
    assert "two errors of the effective stiffness" in said.message and "nearly cancel" in said.message


@pytest.mark.parametrize("size, warned", [(2.5, True), (1.5, False)])
def test_the_expansion_misses_what_flat_faces_cut_off_a_sphere(size, warned):
    """Two materials of one stiffness: the effective expansion is exactly their mean over the volume."""
    from simcase import homogenization
    if not hasattr(homogenization, "THERMAL_KEYS"):
        pytest.skip("this simcase gives no thermal values of an elastic cell")
    d = cell(size, {"type": "sphere", "cx": 5, "cy": 5, "cz": 5, "r": 4.6}, (3, .3), (3, .3), kind="mechanics.homogenization3d", form="mirrored_octant")
    for name, alpha in (("i", 8e-5), ("m", 5e-6)):
        d["materials"][name].update(thermal_conductivity="1 W/(m K)", linear_expansion_coefficient=f"{alpha} 1/K")
    result, said = solve(d)
    part = 4*math.pi/3*4.6**3/1000
    off = np.asarray(result.expansion.linear_expansion_coefficient)[:3]/(8e-5*part + 5e-6*(1 - part)) - 1
    given = {k: dict.fromkeys(result.mesh.region_names, v) for k, v in (("youngs_modulus", 3e9), ("poisson_ratio", .3))}
    estimated = mesh_error.thermal_values(result, given, mesh_error.curved_features(result.doc.component, 1e-12, True))
    assert [v for k, v in estimated.items() if "expansion" in k] == pytest.approx(off, rel=.05) and off.max() < -.02
    assert len(said) == warned and all("linear expansion along" in m.message and "too low" in m.message for m in said)
