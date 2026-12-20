# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.derived: probes, integrals, averages, extrema, fluxes and sections of saved results.

Synthetic saved results (galerkin box and rectangle meshes, their P2 lifts) carry polynomial fields whose probes,
integrals and fluxes have closed forms; real documents check curved domains, conservation and the summary.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import box_mesh
from simcase import derived
from simcase.derived import DerivedError, evaluate, from_arrays, load_result

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"
TET10 = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
TRI6 = ((0, 1), (1, 2), (2, 0))
L3 = (2.0, 1.5, 0.75)
L2 = (2.0, 1.25)


# ---- synthetic saved results ---------------------------------------------------------------------------------

def lift(nodes, elements, edges):
    """P2 elements: the corners, then the midpoints of ``edges`` in galerkin's order."""
    nodes = [tuple(p) for p in nodes]
    index = {}
    out = []
    for element in elements.tolist():
        row = list(element)
        for a, b in edges:
            key = tuple(sorted((element[a], element[b])))
            if key not in index:
                index[key] = len(nodes)
                nodes.append(tuple((np.array(nodes[key[0]]) + np.array(nodes[key[1]])) / 2))
            row.append(index[key])
        out.append(row)
    return np.array(nodes, dtype=float), np.array(out, dtype=np.int64)


def mesh3(order=1, n=(4, 3, 2), lengths=L3):
    mesh = box_mesh(*lengths, *n)
    nodes, tets = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64)
    if order == 2:
        nodes, tets = lift(nodes, tets, TET10)
    return nodes, tets


def mesh2(order=1, n=(4, 3), lengths=L2, offset=(0.0, 0.0)):
    mesh = rectangle_mesh(*lengths, *n)
    nodes = np.asarray(mesh.nodes, dtype=float) + np.asarray(offset)
    tris = np.asarray(mesh.triangles, dtype=np.int64)
    if order == 2:
        nodes, tris = lift(nodes, tris, TRI6)
    return nodes, tris


def saved(nodes, elements, fields=None, cells=None, *, regions=True, axisymmetric=False, layout="test-v1",
          units=None):
    """A saved result as ``fields.npz`` and ``summary.json`` hold it (in memory)."""
    dim = nodes.shape[1]
    key = "tetrahedra" if dim == 3 else "triangles"
    arrays = {"node_coordinates": nodes, key: elements, "field_layout": np.array(layout)}
    locations = {"node_coordinates": "nodes", key: f"{key[:-1]}_connectivity"}
    summary = {"field_layout": layout, "field_locations": locations, "field_units": dict(units or {})}
    if axisymmetric:
        summary["field_components"] = {"node_coordinates": ["r", "z"]}
    if regions:
        centroid_x = nodes[elements[:, :dim + 1]].mean(axis=1)[:, 0]
        mid = 0.5 * (nodes[:, 0].min() + nodes[:, 0].max())
        rkey = "tetrahedron_regions" if dim == 3 else "triangle_regions"
        arrays[rkey] = (centroid_x > mid).astype(np.int64)
        locations[rkey] = key
        summary["region_names"] = ["left", "right"]
    for name, values in (fields or {}).items():
        arrays[name] = np.asarray(values, dtype=float)
        locations[name] = "nodes"
    for name, values in (cells or {}).items():
        arrays[name] = np.asarray(values, dtype=float)
        locations[name] = key
    return from_arrays(arrays, summary)


def write(directory: Path, result) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(directory / "fields.npz", **result.arrays)
    (directory / "summary.json").write_text(json.dumps(result.summary), encoding="utf-8")
    return directory


def inside_points(rng, count, lengths, margin=1e-3):
    lo = np.full(len(lengths), margin)
    return lo + rng.random((count, len(lengths))) * (np.asarray(lengths) - 2 * margin)


def box_integral(powers, lengths, lower=None):
    """Integral of x^a y^b (z^c) over the box [lower, lengths]."""
    lower = lower or [0.0] * len(lengths)
    return math.prod((hi ** (p + 1) - lo ** (p + 1)) / (p + 1) for p, lo, hi in zip(powers, lower, lengths))


LINEAR3 = (0.7, -1.3, 2.1, 0.4)      # a + b x + c y + d z
LINEAR2 = (0.7, -1.3, 2.1)


def linear(points, coefficients):
    return coefficients[0] + points @ np.asarray(coefficients[1:])


def monomials(dim):
    return [p for p in np.ndindex(*(3,) * dim) if sum(p) <= 2]


def quadratic(points, coefficients):
    return sum(c * np.prod(points ** np.array(p), axis=1) for p, c in coefficients.items())


def quadratic_coefficients(dim, seed=3):
    rng = np.random.default_rng(seed)
    return {p: float(rng.uniform(-2, 2)) for p in monomials(dim)}


def run_doc(document: dict, directory: Path):
    from simcase import Document, run
    path = directory / "model.json"
    directory.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(document), encoding="utf-8")
    result = run(Document.load(path), False)
    out = result.save(directory / "results")
    return result, Path(out)


# ---- C1 P1 exactness -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim", [2, 3])
def test_c1_p1_probes_integrals_and_averages_are_exact(dim):
    nodes, elements = mesh3() if dim == 3 else mesh2()
    lengths, c = (L3, LINEAR3) if dim == 3 else (L2, LINEAR2)
    result = saved(nodes, elements, {"f": linear(nodes, c)})
    s = max(abs(v) for v in c) * max(lengths)
    points = inside_points(np.random.default_rng(1), 1000, lengths)
    probe = evaluate(result, [{"name": "p", "type": "probe", "field": "f", "points": points.tolist()}])["p"]
    assert np.max(np.abs(np.array(probe["value"]) - linear(points, c))) <= 1e-13 * s
    half = (lengths[0] / 2,) + tuple(lengths[1:])
    closed = {
        "all": sum(cf * box_integral(p, lengths) for cf, p in zip(c, np.eye(dim + 1, dim, -1, dtype=int))),
        "left": sum(cf * box_integral(p, half) for cf, p in zip(c, np.eye(dim + 1, dim, -1, dtype=int))),
    }
    closed["right"] = closed["all"] - closed["left"]
    volume = {"all": math.prod(lengths), "left": math.prod(half)}
    volume["right"] = volume["all"] - volume["left"]
    for key in ("all", "left", "right"):
        regions = None if key == "all" else [key]
        values = evaluate(result, [{"name": "i", "type": "integral", "field": "f", "regions": regions},
                                   {"name": "a", "type": "average", "field": "f", "regions": regions},
                                   {"name": "v", "type": "integral", "field": "1", "regions": regions}])
        assert values["i"]["value"] == pytest.approx(closed[key], rel=1e-13, abs=0)
        assert values["v"]["value"] == pytest.approx(volume[key], rel=1e-13, abs=0)
        assert values["a"]["value"] == pytest.approx(closed[key] / volume[key], rel=1e-13, abs=0)


# ---- C2 P2 exactness -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim", [2, 3])
def test_c2_p2_probes_and_integrals_are_exact(dim):
    nodes, elements = mesh3(order=2) if dim == 3 else mesh2(order=2)
    lengths = L3 if dim == 3 else L2
    c = quadratic_coefficients(dim)
    result = saved(nodes, elements, {"f": quadratic(nodes, c)})
    assert result.order == 2
    s = max(abs(v) for v in c.values()) * max(lengths) ** 2
    points = inside_points(np.random.default_rng(2), 1000, lengths)
    probe = evaluate(result, [{"name": "p", "type": "probe", "field": "f", "points": points.tolist()}])["p"]
    assert np.max(np.abs(np.array(probe["value"]) - quadratic(points, c))) <= 1e-13 * s
    closed = sum(cf * box_integral(p, lengths) for p, cf in c.items())
    value = evaluate(result, [{"name": "i", "type": "integral", "field": "f"}])["i"]["value"]
    assert value == pytest.approx(closed, rel=1e-13, abs=0)


# ---- C3 probes at nodes, element independence, the tie-break -----------------------------------------------------

@pytest.mark.parametrize("dim,order", [(2, 1), (3, 1), (2, 2), (3, 2)])
def test_c3_a_probe_at_every_node_is_the_nodal_value(dim, order):
    nodes, elements = (mesh3 if dim == 3 else mesh2)(order=order)
    c = quadratic_coefficients(dim, seed=5)
    values = quadratic(nodes, c)
    result = saved(nodes, elements, {"f": values})
    s = max(abs(v) for v in c.values()) * max(L3 if dim == 3 else L2) ** 2
    probe = evaluate(result, [{"name": "p", "type": "probe", "field": "f", "points": nodes.tolist()}])["p"]
    assert np.max(np.abs(np.array(probe["value"]) - values)) <= 1e-15 * s


@pytest.mark.parametrize("dim,order", [(2, 1), (3, 1), (2, 2), (3, 2)])
def test_c3_every_element_holding_a_shared_point_gives_the_same_value(dim, order):
    nodes, elements = (mesh3 if dim == 3 else mesh2)(order=order)
    c = quadratic_coefficients(dim, seed=6)
    values = quadratic(nodes, c)
    result = saved(nodes, elements, {"f": values})
    s = max(abs(v) for v in c.values()) * max(L3 if dim == 3 else L2) ** 2
    owner, opposite, local, neighbour = derived._faces(result)
    shared = np.flatnonzero(neighbour >= 0)
    face_nodes = result.corners[owner[shared][:, None], local[opposite[shared]]]
    rng = np.random.default_rng(7)
    weights = rng.dirichlet(np.ones(dim), len(shared))
    checks = [np.einsum("fk,fkj->fj", weights, nodes[face_nodes]),          # points inside shared faces
              nodes[face_nodes[:, 0]],                                        # shared vertices
              nodes[face_nodes[:, :2]].mean(axis=1)]                          # shared edges (3D) or vertices
    for points in checks:
        from_owner = derived._basis(order, dim, derived._barycentric(result, owner[shared], points))
        from_other = derived._basis(order, dim, derived._barycentric(result, neighbour[shared], points))
        a = np.einsum("pn,pn->p", from_owner, values[result.elements[owner[shared]]])
        b = np.einsum("pn,pn->p", from_other, values[result.elements[neighbour[shared]]])
        assert np.max(np.abs(a - b)) <= 1e-14 * s


@pytest.mark.parametrize("dim", [2, 3])
def test_c3_reversed_element_order_and_renumbered_nodes_change_nothing(dim):
    nodes, elements = (mesh3 if dim == 3 else mesh2)(order=2)
    lengths = L3 if dim == 3 else L2
    c = quadratic_coefficients(dim, seed=8)
    values = quadratic(nodes, c)
    vector = np.column_stack([values, 2 * values, -values][:dim])
    s = max(abs(v) for v in c.values()) * max(lengths) ** 2
    perm = np.random.default_rng(9).permutation(len(nodes))                 # new number of each old node
    inverse = np.argsort(perm)
    first = saved(nodes, elements, {"f": values, "v": vector})
    second = saved(nodes[inverse], perm[elements][::-1], {"f": values[inverse], "v": vector[inverse]})
    points = inside_points(np.random.default_rng(10), 300, lengths)
    requests = [{"name": "p", "type": "probe", "field": "f", "points": points.tolist()},
                {"name": "i", "type": "integral", "field": "f", "regions": ["left"]},
                {"name": "a", "type": "average", "field": "f"},
                {"name": "x", "type": "flux", "field": "v", "exterior": True},
                {"name": "b", "type": "flux", "field": "v", "region_boundary": "left"}]
    a, b = evaluate(first, requests), evaluate(second, requests)
    assert a["p"]["value"] == b["p"]["value"]
    for key in "iaxb":
        assert a[key]["value"] == b[key]["value"], key
    # points on shared faces: another element may hold them, the value agrees
    owner, opposite, local, neighbour = derived._faces(first)
    shared = np.flatnonzero(neighbour >= 0)[:200]
    on_faces = nodes[first.corners[owner[shared][:, None], local[opposite[shared]]]].mean(axis=1)
    request = [{"name": "p", "type": "probe", "field": "f", "points": on_faces.tolist()}]
    pa, pb = evaluate(first, request)["p"], evaluate(second, request)["p"]
    assert np.max(np.abs(np.array(pa["value"]) - pb["value"])) <= 1e-14 * s


def test_c3_the_tie_break_is_the_deepest_element_then_the_lowest_index():
    """Pins galerkin's locate rule from simcase's side: of the elements holding a point within 1e-12, the one the
    point is deepest in, then the lowest index; the cell field reports the chosen element."""
    from galerkin.coupling.transfer3d import EPS, SourceIndex, locate
    from galerkin.mesh3d import Mesh3D
    assert EPS == 1e-12
    for dim in (2, 3):
        nodes, elements = (mesh3 if dim == 3 else mesh2)()
        result = saved(nodes, elements, cells={"id": np.arange(len(elements))})
        owner, opposite, local, neighbour = derived._faces(result)
        shared = np.flatnonzero(neighbour >= 0)
        face_nodes = result.corners[owner[shared][:, None], local[opposite[shared]]]
        points = np.vstack([nodes[face_nodes].mean(axis=1), nodes])            # face centres, then every node
        probe = evaluate(result, [{"name": "p", "type": "probe", "field": "id", "points": points.tolist()}])["p"]
        chosen = np.array(probe["elements"])
        assert np.array_equal(np.array(probe["value"]), chosen.astype(float))
        corners = nodes[result.corners]
        for p, point in enumerate(points):
            bary = derived._barycentric(result, np.arange(len(elements)), np.repeat(point[None], len(elements), 0))
            depth = bary.min(axis=1)
            holding = np.flatnonzero(depth >= -1e-12)
            best = depth[holding].max()
            expected = holding[np.abs(depth[holding] - best) <= 1e-12].min()
            assert chosen[p] == expected, (dim, p)
        assert corners.shape[1] == dim + 1
        if dim == 3:
            mesh = Mesh3D(nodes, elements.copy())
            assert np.array_equal(np.asarray(locate(mesh, points, index=SourceIndex(mesh)).tet), chosen)


def test_c3_a_cell_field_probe_takes_the_holding_element():
    for dim in (2, 3):
        nodes, elements = (mesh3 if dim == 3 else mesh2)()
        result = saved(nodes, elements, cells={"id": np.arange(len(elements)) * 1.5})
        centres = nodes[result.corners].mean(axis=1)
        probe = evaluate(result, [{"name": "p", "type": "probe", "field": "id", "points": centres.tolist()}])["p"]
        assert probe["value"] == (np.arange(len(elements)) * 1.5).tolist()
        assert probe["elements"] == list(range(len(elements)))


# ---- C5 axisymmetric 2 pi r weighting ----------------------------------------------------------------------------

R1, R2, Z1, Z2 = 0.5, 1.25, -0.25, 0.5


@pytest.mark.parametrize("order", [1, 2])
def test_c5_axisymmetric_integrals_weight_by_2_pi_r(order):
    nodes, elements = mesh2(order=order, n=(5, 3), lengths=(R2 - R1, Z2 - Z1), offset=(R1, Z1))
    r, z = nodes[:, 0], nodes[:, 1]
    requests = [{"name": "one", "type": "integral", "field": "1"},
                {"name": "z", "type": "integral", "field": "z"},
                {"name": "r", "type": "average", "field": "r"}]
    axi = saved(nodes, elements, {"r": r, "z": z}, regions=False, axisymmetric=True)
    assert axi.axisymmetric
    values = evaluate(axi, requests)
    assert values["one"]["value"] == pytest.approx(math.pi * (R2 ** 2 - R1 ** 2) * (Z2 - Z1), rel=1e-13, abs=0)
    assert values["z"]["value"] == pytest.approx(math.pi * (R2 ** 2 - R1 ** 2) * (Z2 ** 2 - Z1 ** 2) / 2,
                                                 rel=1e-13, abs=0)
    assert values["r"]["value"] == pytest.approx(2 / 3 * (R2 ** 3 - R1 ** 3) / (R2 ** 2 - R1 ** 2), rel=1e-13, abs=0)
    assert values["one"]["unit"] == "m^3" and "per_depth" not in values["one"]
    planar = saved(nodes, elements, {"r": r, "z": z}, regions=False)
    assert not planar.axisymmetric
    values = evaluate(planar, requests)
    assert values["one"]["value"] == pytest.approx((R2 - R1) * (Z2 - Z1), rel=1e-13, abs=0)
    assert values["r"]["value"] == pytest.approx((R1 + R2) / 2, rel=1e-13, abs=0)
    assert values["one"]["unit"] == "m^2" and values["one"]["per_depth"] is True


def test_c5_a_p2_axisymmetric_quadratic_times_r_is_exact():
    nodes, elements = mesh2(order=2, n=(5, 3), lengths=(R2 - R1, Z2 - Z1), offset=(R1, Z1))
    c = quadratic_coefficients(2, seed=11)
    result = saved(nodes, elements, {"f": quadratic(nodes, c)}, regions=False, axisymmetric=True)
    closed = sum(cf * 2 * math.pi * box_integral((a + 1, b), (R2, Z2), (R1, Z1)) for (a, b), cf in c.items())
    value = evaluate(result, [{"name": "i", "type": "integral", "field": "f"}])["i"]["value"]
    assert value == pytest.approx(closed, rel=1e-13, abs=0)


def test_c5_axisymmetric_flux_weights_by_2_pi_r():
    """Post hoc addition: v = (r, 0) has divergence 2 in cylindrical coordinates, so its outward flux is 2 V."""
    nodes, elements = mesh2(order=1, n=(5, 3), lengths=(R2 - R1, Z2 - Z1), offset=(R1, Z1))
    result = saved(nodes, elements, {"v": np.column_stack([nodes[:, 0], 0 * nodes[:, 0]])}, regions=False,
                   axisymmetric=True)
    value = evaluate(result, [{"name": "q", "type": "flux", "field": "v", "exterior": True}])["q"]
    assert value["value"] == pytest.approx(2 * math.pi * (R2 ** 2 - R1 ** 2) * (Z2 - Z1), rel=1e-13, abs=0)
    assert value["unit"] == "m^2"


# ---- C6 flux identities -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("dim,order", [(2, 1), (3, 1), (2, 2), (3, 2)])
def test_c6_constant_fields_have_no_net_flux_and_the_parts_add_up(dim, order):
    nodes, elements = (mesh3 if dim == 3 else mesh2)(order=order)
    lengths = L3 if dim == 3 else L2
    constant = np.tile(np.array([0.3, -1.1, 0.7][:dim]), (len(nodes), 1))
    curved = np.column_stack([nodes[:, 0] ** 2, nodes[:, 0] * nodes[:, 1], nodes[:, -1] + 1][:dim])
    result = saved(nodes, elements, {"c": constant, "w": curved}, cells={"k": np.tile(constant[0], (len(elements), 1))})
    surface = 2 * sum(math.prod(lengths) / side for side in lengths)
    for field in ("c", "k"):
        for target in ({"exterior": True}, {"region_boundary": "left"}, {"region_boundary": "right"}):
            value = evaluate(result, [{"name": "q", "type": "flux", "field": field, **target}])["q"]["value"]
            assert abs(value) <= 1e-13 * np.linalg.norm(constant[0]) * surface, (field, target)
    values = evaluate(result, [{"name": "a", "type": "flux", "field": "w", "region_boundary": "left"},
                               {"name": "ab", "type": "flux", "field": "w", "interface": ["left", "right"]},
                               {"name": "ba", "type": "flux", "field": "w", "interface": ["right", "left"]},
                               {"name": "ea", "type": "flux", "field": "w", "exterior": True, "regions": ["left"]}])
    assert values["a"]["value"] == pytest.approx(values["ab"]["value"] + values["ea"]["value"], rel=1e-13, abs=0)
    assert values["ab"]["value"] == pytest.approx(-values["ba"]["value"], rel=1e-13, abs=0)
    # the interface x = Lx/2 carries w_x = x^2 = Lx^2/4 out of "left" through its area
    area = math.prod(lengths[1:])
    assert values["ab"]["value"] == pytest.approx(lengths[0] ** 2 / 4 * area, rel=1e-13, abs=0)


@pytest.mark.parametrize("dim", [2, 3])
def test_c6_divergence_theorem_and_plane_cuts(dim):
    nodes, elements = (mesh3 if dim == 3 else mesh2)()
    lengths = L3 if dim == 3 else L2
    volume = math.prod(lengths)
    x_only = np.column_stack([nodes[:, 0]] + [0 * nodes[:, 0]] * (dim - 1))
    every = nodes.copy()                                                     # v = x: divergence dim
    v = np.array([0.4, -0.9, 1.3][:dim])
    result = saved(nodes, elements, {"x": x_only, "all": every, "c": np.tile(v, (len(nodes), 1))})
    values = evaluate(result, [{"name": "x", "type": "flux", "field": "x", "exterior": True},
                               {"name": "all", "type": "flux", "field": "all", "exterior": True}])
    assert values["x"]["value"] == pytest.approx(volume, rel=1e-13, abs=0)
    assert values["all"]["value"] == pytest.approx(dim * volume, rel=1e-13, abs=0)
    area = volume / lengths[0]
    # an x = const plane between mesh planes, and one through the mesh faces at x = Lx / 2
    for x0 in (0.37, lengths[0] / 2):
        for sign in (1, -1):
            point = [x0] + [0.0] * (dim - 1)
            normal = [sign] + [0.0] * (dim - 1)
            value = evaluate(result, [{"name": "q", "type": "flux", "field": "c",
                                       "plane": {"point": point, "normal": normal}}])["q"]["value"]
            assert value == pytest.approx(sign * v[0] * area, rel=1e-13, abs=0), (x0, sign)
            one_side = evaluate(result, [{"name": "q", "type": "flux", "field": "c", "regions": ["left"],
                                          "plane": {"point": point, "normal": normal}}])["q"]["value"]
            assert one_side == pytest.approx(sign * v[0] * area, rel=1e-13, abs=0), (x0, sign)


# ---- C9 sections ----------------------------------------------------------------------------------------------

def read_section(path):
    """``read_vtu`` of a section: points, triangles and point data."""
    from simcase.export import read_vtu
    data = read_vtu(path)
    assert [kind for kind, _ in data.cells] == ["triangle"]
    return data.points, np.asarray(data.cells[0][1]), data.point_data


def test_c9_p1_sections_are_exact_and_take_faces_in_the_plane_once(tmp_path):
    pytest.importorskip("meshio")
    nodes, elements = mesh3()
    c = LINEAR3
    result = load_result(write(tmp_path / "r", saved(nodes, elements, {"f": linear(nodes, c)})))
    s = max(abs(v) for v in c) * max(L3)
    cases = {
        "between.vtu": ({"point": [0.37, 0, 0], "normal": [1, 0, 0]}, L3[1] * L3[2]),
        "faces.vtu": ({"point": [L3[0] / 2, 0, 0], "normal": [1, 0, 0]}, L3[1] * L3[2]),
        "faces_back.vtu": ({"point": [L3[0] / 2, 0, 0], "normal": [-1, 0, 0]}, L3[1] * L3[2]),
        "oblique.vtu": ({"point": [0.9, 0, 0], "normal": [1, 1, 0]}, 0.9 * math.sqrt(2) * L3[2]),
    }
    for output, (plane, area) in cases.items():
        entry = evaluate(result, [{"name": "s", "type": "section", "field": "f", "plane": plane,
                                   "output": output}])["s"]
        assert entry["area"] == pytest.approx(area, rel=1e-13, abs=0), output
        points, triangles, data = read_section(tmp_path / "r" / output)
        assert np.max(np.abs(np.asarray(data["f"]) - linear(points, c))) <= 1e-13 * s
        keys = {tuple(sorted(t)) for t in triangles.tolist()}
        assert len(keys) == len(triangles), output                          # no triangle twice
        assert len(np.unique(np.round(points, 12), axis=0)) == len(points)   # no point twice


def test_c9_p2_sections_are_exact_at_p2_nodes_and_linear_between(tmp_path):
    pytest.importorskip("meshio")
    nodes, elements = mesh3(order=2)
    fields = {"xx": nodes[:, 0] ** 2, "yy": nodes[:, 1] ** 2, "zz": nodes[:, 2] ** 2,
              "xy": nodes[:, 0] * nodes[:, 1]}
    second = {"xx": (0, 0), "yy": (1, 1), "zz": (2, 2), "xy": (0, 1)}
    result = load_result(write(tmp_path / "r", saved(nodes, elements, fields)))
    s = max(L3) ** 2
    sub_edges = set()
    for element in elements[:, derived.TET10_SUBTETS].reshape(-1, 4).tolist():
        for a in range(4):
            for b in range(a + 1, 4):
                sub_edges.add(tuple(sorted((element[a], element[b]))))
    sub_edges = np.array(sorted(sub_edges))
    for output, plane in {"a.vtu": {"point": [0.61, 0.2, 0.3], "normal": [1, 0.4, -0.3]},
                          "nodes.vtu": {"point": [L3[0] / 4, 0, 0], "normal": [1, 0, 0]}}.items():
        entry = evaluate(result, [{"name": "s", "type": "section", "plane": plane, "output": output}])["s"]
        assert "linear between" in entry["sampling"]
        points, _, data = read_section(tmp_path / "r" / output)
        at_node = np.min(np.linalg.norm(points[:, None, :] - nodes[None, :, :], axis=2), axis=1) <= 1e-14 * max(L3)
        assert at_node.any() or output == "a.vtu"
        for name, (i, j) in second.items():
            exact = points[:, i] * points[:, j]
            error = np.abs(np.asarray(data[name]) - exact)
            assert np.max(error[at_node], initial=0.0) <= 1e-13 * s, name
            for p in np.flatnonzero(~at_node):
                a, b = nodes[sub_edges[:, 0]], nodes[sub_edges[:, 1]]
                d = b - a
                t = np.einsum("ej,ej->e", points[p] - a, d) / np.einsum("ej,ej->e", d, d)
                gap = np.linalg.norm(a + t[:, None] * d - points[p], axis=1)
                on = np.flatnonzero((gap <= 1e-12 * max(L3)) & (t > -1e-12) & (t < 1 + 1e-12))
                assert len(on), p
                bound = min(abs(d[e, i] * d[e, j]) / 4 for e in on)
                assert error[p] <= bound + 1e-13 * s, (name, p)
        if output == "a.vtu":
            assert np.max(np.abs(np.asarray(data["xx"]) - points[:, 0] ** 2)) > 1e-6   # linear between
    import meshio
    again = meshio.read(tmp_path / "r" / "a.vtu")
    points, triangles, data = read_section(tmp_path / "r" / "a.vtu")
    assert np.array_equal(again.points, points)
    assert np.array_equal(again.cells_dict["triangle"], triangles)
    for name in fields:
        assert np.array_equal(again.point_data[name], data[name])


# ---- C11 refusals by name -------------------------------------------------------------------------------------

def refusal(result, request, *words):
    with pytest.raises(ValueError) as caught:
        evaluate(result, [request])
    text = str(caught.value)
    assert f"request {request.get('name')!r}" in text, text
    for word in words:
        assert word in text, (word, text)
    return text


def test_c11_requests_are_refused_by_name(tmp_path):
    nodes, elements = mesh3()
    vector = nodes.copy()
    result = saved(nodes, elements, {"f": nodes[:, 0], "v": vector}, cells={"k": np.ones(len(elements))})
    result.arrays["z"] = np.ones(len(nodes), dtype=complex)
    result.summary["field_locations"]["z"] = "nodes"
    result.arrays["fixed"] = np.arange(3)
    result.summary["field_locations"]["fixed"] = "prescribed_nodes"
    refusal(result, {"name": "out", "type": "probe", "field": "f", "points": [[0.1, 0.1, 0.1], [5, 0, 0]]},
            "point 1", "[5.0, 0.0, 0.0]", "outside")
    refusal(result, {"name": "u", "type": "integral", "field": "nope"}, "unknown field 'nope'", "'f'", "'v'")
    refusal(result, {"name": "loc", "type": "integral", "field": "fixed"}, "prescribed_nodes")
    refusal(result, {"name": "cx", "type": "integral", "field": "z"}, "complex")
    refusal(result, {"name": "reg", "type": "integral", "field": "f", "regions": ["middle"]}, "unknown region 'middle'")
    refusal(result, {"name": "itf", "type": "flux", "field": "v", "interface": ["left", "middle"]}, "'middle'")
    refusal(result, {"name": "same", "type": "flux", "field": "v", "interface": ["left", "left"]}, "two different")
    for kind in ("integral", "average", "maximum", "minimum"):
        refusal(result, {"name": kind, "type": kind, "field": "v"}, "component")
    refusal(result, {"name": "mag", "type": "integral", "field": "v", "component": "magnitude"}, "not a polynomial")
    refusal(result, {"name": "sc", "type": "flux", "field": "f", "exterior": True}, "vector field")
    refusal(result, {"name": "two", "type": "flux", "field": "v", "exterior": True, "region_boundary": "left"},
            "exactly one")
    refusal(result, {"name": "miss", "type": "flux", "field": "v", "plane": {"point": [9, 0, 0], "normal": [1, 0, 0]}},
            "cuts no element")
    refusal(result, {"name": "zero", "type": "flux", "field": "v", "plane": {"point": [1, 0, 0], "normal": [0, 0, 0]}},
            "normal is zero")
    refusal(result, {"name": "what", "type": "median", "field": "f"}, "'median'")
    times = saved(nodes, elements, regions=False)
    times.arrays["time"] = np.array([0.0, 1.0, 2.0])
    times.arrays["T"] = np.vstack([nodes[:, 0] * k for k in range(3)])
    times.summary["field_locations"]["T"] = "nodes"
    assert evaluate(times, [{"name": "t", "type": "maximum", "field": "T", "time_index": 1}])["t"]["value"] == L3[0]
    assert evaluate(times, [{"name": "t", "type": "maximum", "field": "T"}])["t"]["value"] == 2 * L3[0]
    refusal(times, {"name": "late", "type": "maximum", "field": "T", "time_index": 3}, "time_index 3", "0..2")
    flat_nodes, flat = mesh2()
    flat_result = saved(flat_nodes, flat, {"f": flat_nodes[:, 0]})
    refusal(flat_result, {"name": "cut", "type": "section", "field": "f",
                          "plane": {"point": [1, 0], "normal": [1, 0]}, "output": "x.vtu"}, "3D results only")
    with pytest.raises(ValueError, match="request 'p': the name is used twice"):
        evaluate(result, [{"name": "p", "type": "maximum", "field": "f"}, {"name": "p", "type": "minimum", "field": "f"}])


@pytest.mark.parametrize("layout", ["cavity3d-edge-v2", "em-driven3d-centroid-v1", "em-modes2d-p1-node-centroid-v2",
                                    "em-modes2d-subspace-raw-v2", "em-eddy-axisymmetric-z-v1",
                                    "em-tm0-axisymmetric-centroid-v1"])
def test_c11_edge_element_and_centroid_layouts_are_refused(layout):
    nodes, elements = mesh3()
    with pytest.raises(ValueError, match="edge-element or centroid-sample"):
        saved(nodes, elements, layout=layout)


def test_c11_unknown_keys_in_results_derived_are_document_errors(tmp_path):
    from simcase import Document, DocumentError
    document = json.loads((EXAMPLES / "thermal_slab.json").read_text(encoding="utf-8"))
    document["results"]["derived"] = [{"name": "a", "type": "maximum", "field": "temperature", "colour": "red"}]
    path = tmp_path / "m.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(DocumentError, match="E-KEY-UNKNOWN") as caught:
        Document.load(path)
    assert "colour" in str(caught.value)


# ---- request form (document units) -----------------------------------------------------------------------------

def test_requests_in_document_form_convert_lengths():
    resolved = derived.resolve_requests([
        {"name": "p", "type": "probe", "field": "f", "points": [["20 mm", "8 mm"], [0.5, "1 cm"]]},
        {"name": "q", "type": "flux", "field": "v", "plane": {"point": ["1 mm", 0, "2 km"], "normal": [1, 0, 0]}}])
    assert resolved[0]["points"] == [[0.02, 0.008], [0.5, 0.01]]
    assert resolved[1]["plane"] == {"point": [0.001, 0.0, 2000.0], "normal": [1.0, 0.0, 0.0]}
    with pytest.raises(DerivedError, match="unknown key 'colour'"):
        derived.resolve_requests([{"name": "a", "type": "maximum", "field": "f", "colour": 1}])
    with pytest.raises(DerivedError, match="time_index"):
        derived.resolve_requests([{"name": "a", "type": "maximum", "field": "f", "time_index": -1}])


def test_units_carry_the_length_power():
    assert derived._unit_times_length("K", 3) == "K*m^3"
    assert derived._unit_times_length("W/m^3", 2) == "W/m"
    assert derived._unit_times_length("W/m^3", 3) == "W"
    assert derived._unit_times_length("C/m^2", 2) == "C"
    assert derived._unit_times_length("W/m^2", 1) == "W/m"
    assert derived._unit_times_length("1", 2) == "m^2"
    assert derived._unit_times_length("V/m", 3) == "V*m^2"
    nodes, elements = mesh3()
    result = saved(nodes, elements, {"f": nodes[:, 0]}, units={"f": "K"})
    assert evaluate(result, [{"name": "i", "type": "integral", "field": "f"}])["i"]["unit"] == "K*m^3"
    assert evaluate(result, [{"name": "a", "type": "average", "field": "f"}])["a"]["unit"] == "K"


# ---- real documents: C4, C7, C8, C10, C12 -------------------------------------------------------------------------

def document(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def scaled(document_mm: dict) -> dict:
    """The 2D thermal regions document with its lengths in m instead of mm."""
    doc = json.loads(json.dumps(document_mm))
    geometry = doc["geometry"]
    geometry["length_unit"] = "m"
    for key in ("xmin", "xmax", "ymin", "ymax"):
        geometry["domain"][key] = geometry["domain"][key] / 1000
    for shape in geometry["shapes"]:
        for key in ("x", "y", "w", "h", "cx", "cy", "r"):
            if key in shape:
                shape[key] = shape[key] / 1000
    return doc


HEATER = {"name": "heater_out", "type": "flux", "field": "heat_flux", "region_boundary": "heater"}


def thermal_requests(unit):
    k = 1.0 if unit == "mm" else 1e-3
    return [{"name": "probe", "type": "probe", "field": "temperature",
             "points": [[f"{20 * k:g} {unit}", f"{8 * k:g} {unit}"], [f"{10 * k:g} {unit}", f"{15 * k:g} {unit}"]]},
            {"name": "tmax", "type": "maximum", "field": "temperature"},
            {"name": "tmin", "type": "minimum", "field": "temperature"},
            {"name": "plate", "type": "average", "field": "temperature", "regions": ["plate"]},
            {"name": "mid", "type": "flux", "field": "heat_flux",
             "plane": {"point": ["0 m", f"{4 * k:g} {unit}"], "normal": [0, -1]}},
            HEATER, {"name": "outer", "type": "flux", "field": "heat_flux", "exterior": True}]


def test_c8_c10_c12_thermal_regions_document(tmp_path, capsys):
    from simcase import cli
    from simcase.mcp_server import Workspace
    base = document("thermal_regions")
    values = {}
    for unit, doc in (("mm", base), ("m", scaled(base))):
        doc = json.loads(json.dumps(doc))
        doc["results"]["derived"] = thermal_requests(unit)
        result, out = run_doc(doc, tmp_path / unit)
        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        values[unit] = summary["derived"]
        assert result.derived == summary["derived"]
        # C8: the summary scalars of the same arrays, exactly
        assert summary["derived"]["tmax"]["value"] == summary["maximum_temperature"]["value"]
        assert summary["derived"]["tmin"]["value"] == summary["minimum_temperature"]["value"]
        assert summary["derived"]["heater_out"]["unit"] == "W/m"
        assert summary["derived"]["heater_out"]["per_depth"] is True
    # C10: the same SI values from mm and m documents
    for key, entry in values["mm"].items():
        a, b = np.atleast_1d(entry["value"]), np.atleast_1d(values["m"][key]["value"])
        assert np.allclose(a, b, rtol=1e-12, atol=0), key
    # C12: the CLI run output, simcase derive and the MCP tool give the same values
    doc = json.loads(json.dumps(base))
    doc["results"]["derived"] = thermal_requests("mm")
    (tmp_path / "cli").mkdir()
    (tmp_path / "cli" / "m.json").write_text(json.dumps(doc), encoding="utf-8")
    (tmp_path / "cli" / "req.json").write_text(json.dumps(thermal_requests("mm")), encoding="utf-8")
    capsys.readouterr()
    assert cli.main(["run", str(tmp_path / "cli" / "m.json"), "-o", str(tmp_path / "cli" / "out")]) == 0
    printed = capsys.readouterr().out
    assert "derived values:" in printed
    stored = json.loads((tmp_path / "cli" / "out" / "summary.json").read_text(encoding="utf-8"))["derived"]
    for line in derived.format_lines(stored):
        assert f"  {line}\n" in printed
    assert cli.main(["derive", "--json", str(tmp_path / "cli" / "out"), str(tmp_path / "cli" / "req.json")]) == 0
    assert json.loads(capsys.readouterr().out) == stored
    outcome = Workspace(tmp_path / "cli").call("simcase_derive", {"result": "out", "requests": "req.json",
                                                                  "json": True})
    assert outcome.exit_code == 0, outcome.stderr
    assert json.loads(outcome.stdout) == stored
    text = Workspace(tmp_path / "cli").call("simcase_derive", {"result": "out", "requests": "req.json"})
    assert text.stdout.decode("utf-8").splitlines() == derived.format_lines(stored)


def test_c12_documents_without_derived_write_the_same_summary(tmp_path):
    """Without results.derived the run path adds nothing: the summary bytes equal a run that skips the hook, but for
    the wall-clock timings, which differ between any two runs."""
    from simcase import Document, run
    from simcase import runner
    path = EXAMPLES / "thermal_slab.json"
    a = run(Document.load(path), False).save(tmp_path / "a")
    original = derived.attach
    try:
        derived.attach = lambda result, requests: None
        b = run(Document.load(path), False).save(tmp_path / "b")
    finally:
        derived.attach = original
    assert runner is not None
    texts = [(Path(p) / "summary.json").read_text(encoding="utf-8") for p in (a, b)]
    untimed = [json.dumps({k: v for k, v in json.loads(t).items() if k != "timing"}) for t in texts]
    assert untimed[0] == untimed[1]
    assert "derived" not in json.loads((Path(a) / "summary.json").read_text(encoding="utf-8"))


def test_c12_documents_refuse_derived_values_they_cannot_give(tmp_path):
    from simcase import Document
    doc = document("thermal_slab")
    doc["results"]["derived"] = [{"name": "t", "type": "maximum", "field": "temperature"}]
    doc["results"]["save_fields"] = False
    path = tmp_path / "m.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    with pytest.raises(DerivedError, match="save_fields"):
        derived.requests_of(Document.load(path))


def test_c12_the_mcp_tool_keeps_section_outputs_in_the_workspace(tmp_path):
    from simcase.mcp_server import Workspace
    (tmp_path / "r").mkdir()
    (tmp_path / "req.json").write_text(json.dumps([{"name": "s", "type": "section", "output": "../../x.vtu",
                                                    "plane": {"point": [0, 0, 0], "normal": [1, 0, 0]}}]),
                                       encoding="utf-8")
    outcome = Workspace(tmp_path).call("simcase_derive", {"result": "r", "requests": "req.json"})
    assert outcome.refusal is not None and "outside the workspace" in outcome.refusal
    outcome = Workspace(tmp_path).call("simcase_derive", {"result": "nope", "requests": "req.json"})
    assert outcome.refusal is not None and "not a folder" in outcome.refusal


def test_c8_joule_power_integral_matches_the_summary(tmp_path):
    result, out = run_doc(document("joule_rectangle"), tmp_path)
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    value = evaluate(out, [{"name": "p", "type": "integral", "field": "joule_power_density"}])["p"]
    total = summary["balance"]["joule_power_per_depth"]
    assert value["value"] == pytest.approx(total["value"], rel=1e-12, abs=0)
    assert value["unit"] == total["unit"] == "W/m" and value["per_depth"] is True


@pytest.fixture(scope="module")
def capacitors(tmp_path_factory):
    out = {}
    for size in ("1 mm", "0.5 mm"):
        doc = document("em_electrostatics3d_spherical_capacitor")
        doc["mesh"]["element_size"] = size
        _, out[size] = run_doc(doc, tmp_path_factory.mktemp("capacitor"))
    return out


CORE = {"name": "core", "type": "flux", "field": "electric_flux_density", "exterior": True,
        "points": [[0.005, 0.0, 0.0]]}


@pytest.mark.slow
def test_c4_c7_c8_spherical_capacitor(capacitors):
    r1, r2 = 0.005, 0.010
    exact_volume = 4 / 3 * math.pi * (r2 ** 3 - r1 ** 3)
    volume_error, charge_error = {}, {}
    for size, out in capacitors.items():
        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        values = evaluate(out, [{"name": "v", "type": "integral", "field": "1"}, CORE,
                                {"name": "e", "type": "maximum", "field": "electric_field", "component": "magnitude"},
                                {"name": "all", "type": "flux", "field": "electric_flux_density", "exterior": True}])
        volume_error[size] = abs(values["v"]["value"] - exact_volume) / exact_volume
        # the dielectric's outward flux over the inner surface is minus the charge flowing out of the core
        charge = summary["charge"]["core"]["value"]
        charge_error[size] = abs(-values["core"]["value"] - charge) / charge
        assert values["core"]["unit"] == "C"
        # C8: the summary's maximum field is the maximum over the same cell array
        assert values["e"]["value"] == summary["maximum_electric_field"]["value"]
    # C4: faceting converges at second order
    assert volume_error["0.5 mm"] <= 2e-2
    assert volume_error["1 mm"] / volume_error["0.5 mm"] >= 3.0
    # C7: the flux of the cell field converges to the conductor charge
    assert charge_error["0.5 mm"] <= 0.15
    assert charge_error["1 mm"] / charge_error["0.5 mm"] >= 1.6


@pytest.mark.slow
def test_c7_heater_flux_converges_to_the_generated_heat(tmp_path):
    errors = []
    for k, (size, heater) in enumerate((("2 mm", "0.5 mm"), ("1 mm", "0.25 mm"))):
        doc = document("thermal_regions")
        doc["mesh"]["element_size"] = size
        doc["geometry"]["shapes"][1]["element_size"] = heater
        doc["results"]["derived"] = [HEATER]
        _, out = run_doc(doc, tmp_path / str(k))
        summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
        generated = summary["generated_heat_rate_per_depth"]["value"]
        errors.append(abs(summary["derived"]["heater_out"]["value"] - generated) / generated)
    assert errors[0] / errors[1] >= 1.5, errors


def test_c12_transient_documents_take_a_time_index(tmp_path):
    """A transient result (a frozen result class) takes ``time_index``; a value that is not an index is refused."""
    from simcase import Document, DocumentError
    doc = document("transient_thermal_uniform")
    doc["results"]["derived"] = [{"name": "first", "type": "maximum", "field": "temperature", "time_index": 0},
                                 {"name": "last", "type": "maximum", "field": "temperature"}]
    result, out = run_doc(doc, tmp_path / "run")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    with np.load(out / "fields.npz") as fields:
        history = fields["temperature"]
    assert summary["derived"]["first"]["value"] == float(history[0].max())
    assert summary["derived"]["last"]["value"] == float(history[-1].max())
    assert result.derived == summary["derived"]
    for bad in ("2", -1, 1.5, True):
        doc["results"]["derived"][0]["time_index"] = bad
        path = tmp_path / "bad.json"
        path.write_text(json.dumps(doc), encoding="utf-8")
        with pytest.raises(DocumentError, match="time_index"):
            Document.load(path)


@pytest.mark.slow
def test_c10_spherical_capacitor_in_mm_and_m(tmp_path):
    """The same 3D document authored in mm and in m (1 mm elements) gives the same derived SI values."""
    values = {}
    for unit in ("mm", "m"):
        doc = document("em_electrostatics3d_spherical_capacitor")
        k = 1.0 if unit == "mm" else 1e-3
        if unit == "m":
            component = doc["geometry"]["components"]["capacitor"]
            component["length_unit"] = "m"
            component["domain"] = {key: value * k for key, value in component["domain"].items()}
            for feature in component["features"]:
                for key in ("cx", "cy", "cz", "r"):
                    feature[key] = feature[key] * k
        doc["results"]["derived"] = [
            {"name": "probe", "type": "probe", "field": "electric_potential",
             "points": [[f"{7 * k:g} {unit}", f"{0.5 * k:g} {unit}", f"{-1 * k:g} {unit}"]]},
            {"name": "volume", "type": "integral", "field": "1"},
            {"name": "core", "type": "flux", "field": "electric_flux_density", "exterior": True,
             "points": [[f"{5 * k:g} {unit}", "0 m", "0 m"]]},
            {"name": "cut", "type": "flux", "field": "electric_flux_density",
             "plane": {"point": [f"{2 * k:g} {unit}", "0 m", "0 m"], "normal": [1, 0, 0]}},
            {"name": "emax", "type": "maximum", "field": "electric_field", "component": "magnitude"}]
        _, out = run_doc(doc, tmp_path / unit)
        values[unit] = json.loads((out / "summary.json").read_text(encoding="utf-8"))["derived"]
    for key, entry in values["mm"].items():
        a, b = np.atleast_1d(entry["value"]), np.atleast_1d(values["m"][key]["value"])
        assert np.allclose(a, b, rtol=1e-12, atol=0), (key, a, b)
