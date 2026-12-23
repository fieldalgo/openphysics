# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mesh.element_type: "hexahedron"`` in mechanics.elasticity3d, .thermoelastic3d and .modes3d.

Registered 2026-12-23 before the implementation (D0 to D16):

- D1: a run equals galerkin.hexahedra called directly on a grid built here, bit for bit.
- D2, D3: region volumes, boundary-name areas and selections against the geometry engine's exact integers, 1e-12.
- D4: uniform strain and free expansion on boxes in boxes, 1e-10.
- D5: a cantilever 10 thicknesses long against Timoshenko, 2 %. D6: a strip of 40 against Euler-Bernoulli's first
  frequency, 1 %. D7: a three-layer strip against its exact curvature, 0.5 %.
- D8: a column under its own weight and its axial modes: orders 1.8 (8 nodes) and 3.5 (27), exact displacement with 27.
- D9: a layered wall against the series resistance, 1e-10. D10: reactions against loads, and um against m, 1e-9.
- D11, D12: what is refused, where, before any mesh. D13: free motions, as on tetrahedra. D14: the count.
- D15: Studio's check refuses thermal stress by name. D16: no meshloom is needed.

D0, that a document without the key gives the arrays it gave before, was checked against the base commit
(docs/packages/simcase/mechanics_elasticity3d.md, "Hexahedra") and is kept by the tetrahedral kinds' own tests.
"""
import copy
import json
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

import simcase
from galerkin.hexahedra import (HexMesh3D, QuadraticHexMesh3D, box_hex_mesh, solve_elasticity_hex_3d,
                                solve_steady_heat_hex_3d, solve_structural_modes_hex_3d, solve_thermoelasticity_hex_3d)
from refsol.bimetal import curvature
from simcase import Document, DocumentError, build_hexahedra3d, mesh3d_hexahedra as grid3, registry, run
from simcase.geometry_document import GeometryError, parse
from simcase.geometry_engine3d import evaluate3d
from simcase.resolve import resolve_tree

ELASTIC, THERMAL, MODES = "mechanics.elasticity3d", "mechanics.thermoelastic3d", "mechanics.modes3d"
EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}
ROLLERS = {"x0": "roller", "y0": "roller", "z0": "roller"}
ORDERS = pytest.mark.parametrize("order", [1, 2])


def box(name, x0, x1, y0, y1, z0, z1, material="steel", **more):
    return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1,
            "material": material, **more}


def layers(*rows):
    return [{"name": "stack", "type": "layers", "z0": 0,
             "layers": [{"name": n, "thickness": t, "material": m} for n, t, m in rows]}]


def document(kind, order, size, domain, features, physics, materials=None, *, unit="mm", background=None, **component):
    """``domain`` (x1, y1, z1) from the origin; ``size`` in ``unit``."""
    d = {f"{a}{m}": v for a, top in zip("xyz", domain) for m, v in (("min", 0), ("max", top))}
    return {"openphysics": "0.3", "name": "hexahedra", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": unit, "domain": d, "background": {"material": background},
        "features": features, **component}}}, "materials": materials or {"steel": STEEL},
        "physics": {"s": {"type": kind, "element_order": order, **physics}},
        "mesh": {"element_size": f"{size!r} {unit}", "element_type": "hexahedron"}}


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def refusal(data):
    with pytest.raises(DocumentError) as caught:
        solve(data)
    return caught.value


def on_plane(nodes, axis, value):
    return np.flatnonzero(np.isclose(nodes[:, axis], value, rtol=0, atol=1e-12 * np.ptp(nodes)))


def clamp(nodes, axis, value, comps=(0, 1, 2)):
    return {(int(n), c): 0.0 for n in on_plane(nodes, axis, value) for c in comps}


# ----------------------------------------------------------------------------- D1

HOT = {"steel": {**STEEL, "thermal_conductivity": "50 W/(m K)", "linear_expansion_coefficient": "12 ppm/K"},
       "copper": {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34, "thermal_conductivity": "400 W/(m K)",
                  "linear_expansion_coefficient": "17 ppm/K"}}


@ORDERS
@pytest.mark.parametrize("kind", [ELASTIC, THERMAL, MODES])
def test_d1_a_run_equals_the_direct_solve_bit_for_bit(kind, order, tmp_path):
    keys = {ELASTIC: ("youngs_modulus", "poisson_ratio"), THERMAL: tuple(HOT["steel"]),
            MODES: ("youngs_modulus", "poisson_ratio", "mass_density")}[kind]
    materials = {m: {k: {**v, "mass_density": "8000 kg/m^3"}[k] for k in keys} for m, v in HOT.items()}
    physics = {"supports": {"left": "fixed"}, **{
        ELASTIC: {"traction": {"right": ["1 MPa", "0 Pa", "-2 MPa"]}, "body_force_density": ["0 N/m^3", "0 N/m^3", "-1e5 N/m^3"]},
        THERMAL: {"stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "350 K"},
                  "convection": {"z1": {"heat_transfer_coefficient": "100 W/(m^2 K)", "ambient_temperature": "290 K"}},
                  "inward_heat_flux": {"right": "1000 W/m^2"}, "heat_source_density": "1e6 W/m^3"},
        MODES: {"mode_count": 3}}[kind]}
    result = solve(document(kind, order, 1.0, (4, 2, 1.5), layers(("a", 1, "steel"), ("b", 0.5, "copper")), physics, materials))

    # the same grid, written here: 4 x 2 x (1 + 1) cells
    box_ = box_hex_mesh(np.linspace(0, 4e-3, 5), np.linspace(0, 2e-3, 3), [0, 1e-3, 1.5e-3])
    outer = box_.outward_boundary_faces()
    ends = {"left": (0, 0.0), "right": (0, 4e-3), "bottom": (1, 0.0), "top": (1, 2e-3), "z0": (2, 0.0), "z1": (2, 1.5e-3)}
    faces = {k: outer[np.all(box_.nodes[outer][:, :, a] == v, axis=1)] for k, (a, v) in ends.items()}
    regions = (box_.nodes[box_.hexes][:, :, 2].mean(axis=1) > 1e-3).astype(int)
    mesh = HexMesh3D(box_.nodes, box_.hexes, regions=regions, region_names=["steel", "copper"], tagged_faces=faces)
    mesh = mesh if order == 1 else QuadraticHexMesh3D.from_mesh(mesh)
    young, nu = {"steel": 200e9, "copper": 120e9}, {"steel": 0.3, "copper": 0.34}
    common = dict(youngs_modulus=young, poisson_ratio=nu, prescribed_displacement=clamp(mesh.nodes, 0, 0.0))
    if kind == ELASTIC:
        want = solve_elasticity_hex_3d(mesh, traction={"right": (1e6, 0.0, -2e6)}, body_force_density=(0.0, 0.0, -1e5), **common)
    elif kind == MODES:
        want = solve_structural_modes_hex_3d(mesh, mass_density=8000.0, mode_count=3, **common)
    else:
        heat = solve_steady_heat_hex_3d(
            mesh, thermal_conductivity={"steel": 50.0, "copper": 400.0}, heat_source_density=1e6,
            prescribed_temperature={int(n): 350.0 for n in on_plane(mesh.nodes, 2, 0.0)},
            inward_heat_flux={"right": 1000.0}, convection={"z1": (100.0, 290.0)})
        np.testing.assert_array_equal(result.temperature, heat.temperature)
        np.testing.assert_array_equal(result.arrays()["heat_flux"], heat.heat_flux)
        want = solve_thermoelasticity_hex_3d(mesh, temperature=heat.temperature, stress_free_temperature=300.0,
                                             linear_expansion_coefficient={"steel": 12e-6, "copper": 17e-6}, **common)
    names = ("frequency", "mass_normalized_displacement") if kind == MODES else ("displacement", "stress", "strain", "reaction_force")
    np.testing.assert_array_equal(result.hexahedra, mesh.hexes)
    for name in names:
        np.testing.assert_array_equal(getattr(result, name), getattr(want, name), err_msg=name)

    folder = result.save(tmp_path / "out")
    saved, summary = np.load(Path(folder) / "fields.npz"), json.loads((Path(folder) / "summary.json").read_text())
    assert saved["hexahedra"].shape == (16, grid3.NODES[order]) and "tetrahedra" not in saved.files
    assert summary["mesh"]["hexahedra"] == 16 and summary["element_order"] == order
    assert summary["mesh_route"] == "hexahedra" and "tetrahed" not in json.dumps(summary)


# ----------------------------------------------------------------------------- D2, D3, D14

SHAPES = {
    "a box in a box": dict(domain=(10, 8, 6), features=[box("in", 2, 5, 3, 6, 1, 4, "copper")], background="steel"),
    "overlapping boxes": dict(domain=(10, 8, 6), background="steel", features=[
        box("a", 1, 6, 1, 5, 0, 3, "copper"), box("b", 4, 9, 3, 7, 2, 6, "tin"), box("c", 5, 6, 0, 8, 1, 5, "copper")]),
    "a void and a notch": dict(domain=(10, 8, 6), background="steel", features=[
        box("hole", 3, 7, 2, 6, 2, 4, None), box("notch", 0, 2.5, 0, 8, 5, 6, None)]),
    "vias in layers": dict(domain=(10, 8, 4), features=[
        *layers(("sub", 2, "steel"), ("oxide", 1, "tin"), ("top", 1, "steel")), box("v1", 1, 2, 1, 2, 2, 3, "copper"),
        box("v2", 6, 7.3, 4, 5, 1, 4, "copper")]),
    "an extrude over nothing": dict(domain=(10, 8, 6), features=[
        box("floor", 0, 10, 0, 8, 0, 1), {"name": "rib", "type": "extrude", "zmin": 1, "zmax": 5, "material": "copper",
                                          "profile": {"type": "rect", "x": 4, "y": 0, "w": 2, "h": 8}}])}
MATERIALS = {m: STEEL for m in ("steel", "copper", "tin")}


def shaped(name, size=1.7, supports=None, **more):
    shape = dict(SHAPES[name])
    return document(ELASTIC, 1, size, shape.pop("domain"), shape.pop("features"), {"supports": supports or {"z0": "fixed"}},
                    MATERIALS, **shape, **more)


def area(nodes, quads):
    x = nodes[quads]
    return np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 3] - x[:, 0]), axis=1).sum()


@pytest.mark.parametrize("name", SHAPES)
def test_d2_volumes_and_areas_are_the_geometrys_and_the_count_is_known_before(name):
    data = shaped(name)
    mesh = build_hexahedra3d(data)
    mesh.check()
    exact = evaluate3d(parse(data))
    volume = mesh.volumes()
    solid = {c.region for c in exact.cells if not c.void}
    assert set(mesh.region_names) == solid
    for i, region in enumerate(mesh.region_names):
        assert volume[mesh.regions == i].sum() == pytest.approx(exact.volume_of_region(region) * 1e-36, rel=1e-12)
    tags = {f.tag for f in exact.faces if f.exterior}
    assert set(mesh.tagged_faces) == tags
    for tag in tags:
        want = float(sum(Fraction(f.area) for f in exact.faces if f.exterior and f.tag == tag)) * 1e-24
        assert area(mesh.nodes, mesh.tagged_faces[tag]) == pytest.approx(want, rel=1e-12)
    assert np.ptp(mesh.nodes[mesh.hexes], axis=1).max() <= 1.7e-3 * (1 + 1e-12)
    doc = Document.from_dict(data)
    assert grid3.Blocks(doc).count() == mesh.num_hexes


@pytest.mark.parametrize("select, want", [
    ({"feature": "hole"}, 2 * (4 * 4 + 4 * 2 + 4 * 2)),
    ("hole.z1", 16.0),
    ({"any": ["hole.z1", "x1"]}, 16.0 + 48.0),
    ({"any": ["notch.x1", "notch.z0"]}, 8.0 + 20.0)])
def test_d3_selections_and_boundary_tags_take_their_exact_faces(select, want):
    data = shaped("a void and a notch", selections={"chosen": {"boundary": select}})
    grid = grid3.Grid(Document.from_dict(data))
    assert area(grid.linear.nodes, grid.faces[grid.select("chosen")]) == pytest.approx(want * 1e-6, rel=1e-12)
    data = shaped("a void and a notch", boundary_tags=[{"tag": "mine", "select": {"boundary": select}}])
    mesh = build_hexahedra3d(data)
    assert area(mesh.nodes, mesh.tagged_faces["mine"]) == pytest.approx(want * 1e-6, rel=1e-12)


def test_d14_too_many_cells_are_refused_before_any_is_built(monkeypatch):
    data = shaped("vias in layers", size=0.5)
    n = build_hexahedra3d(data).num_hexes
    data["mesh"]["element_count_limit"] = n
    solve(data)
    data["mesh"]["element_count_limit"] = n - 1
    monkeypatch.setattr("galerkin.hexahedra.box_hex_mesh", None)
    error = refusal(data)
    assert (error.code, error.path) == ("E-MESH-ESTIMATE", "mesh.element_count_limit") and f"{n:,} hexahedra" in str(error)


def test_nearly_coincident_faces_are_reported_with_their_coordinates():
    data = shaped("a box in a box")
    data["geometry"]["components"]["c"]["features"].append(box("slip", 5.0001, 7, 3, 6, 1, 4, "copper"))
    result = solve(data)
    found, = [d for d in result.doc.diagnostics if d.code == "W-MESH-ASPECT"]
    assert "x = 5 and 5.0001 mm" in found.message


# ----------------------------------------------------------------------------- D4

@ORDERS
def test_d4_uniform_tension_and_free_expansion_are_exact_on_boxes_in_boxes(order):
    shape = SHAPES["overlapping boxes"]
    result = solve(document(ELASTIC, order, 2.0, shape["domain"], shape["features"], {
        "supports": ROLLERS, "traction": {"x1": ["100 MPa", "0 Pa", "0 Pa"]}}, MATERIALS, background="steel"))
    x = result.node_coordinates
    want = 100e6 / 200e9 * x * [1, -0.3, -0.3]
    np.testing.assert_allclose(result.displacement, want, rtol=0, atol=1e-10 * np.abs(want).max())
    tension = np.zeros((3, 3))
    tension[0, 0] = 100e6
    np.testing.assert_allclose(result.stress, np.broadcast_to(tension, result.stress.shape), rtol=0, atol=1e-10 * 100e6)
    assert result.strain_energy == pytest.approx(0.5 * 100e6 ** 2 / 200e9 * 480e-9, rel=1e-10)

    result = solve(document(THERMAL, order, 2.0, shape["domain"], shape["features"], {
        "supports": ROLLERS, "stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "350 K"}},
        {m: HOT["steel"] for m in MATERIALS}, background="steel"))
    want = 12e-6 * 50 * x
    np.testing.assert_allclose(result.displacement, want, rtol=0, atol=1e-10 * want.max())
    assert np.abs(result.stress).max() <= 1e-10 * 200e9 * 12e-6 * 50


# ----------------------------------------------------------------------------- D5, D6, D7

@ORDERS
def test_d5_a_cantilever_deflects_as_timoshenkos(order):
    result = solve(document(ELASTIC, order, 0.5, (10, 1, 1), layers(("beam", 1, "steel")), {
        "supports": {"left": "fixed"}, "traction": {"right": ["0 Pa", "0 Pa", "-1 MPa"]}}))
    P, L, E, G, inertia, section = 1.0, 10e-3, 200e9, 200e9 / 2.6, 1e-12 / 12, 1e-6
    want = P * L ** 3 / (3 * E * inertia) + P * L / (5 / 6 * G * section)
    tip = -result.displacement[on_plane(result.node_coordinates, 0, L), 2].mean()
    print(f"D5 order {order}: {tip / want - 1:+.3%}")
    assert tip == pytest.approx(want, rel=0.02)
    # two cells across: of the cell-mean stress only (review 4)
    assert [d.code for d in result.doc.diagnostics if d.severity == "warning"] == ["W-CELL-MEAN-STRESS"]


@ORDERS
def test_d6_a_thin_strip_vibrates_as_euler_bernoullis(order):
    result = solve(document(MODES, order, 0.5, (40, 1, 1), layers(("strip", 1, "steel")), {
        "supports": {"left": "fixed"}, "mode_count": 2},
        {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0, "mass_density": "7850 kg/m^3"}}))
    want = 1.8751040687119611 ** 2 / (2 * np.pi * 40e-3 ** 2) * np.sqrt(200e9 * 1e-6 / (12 * 7850))
    print(f"D6 order {order}: {result.frequency / want - 1}")
    np.testing.assert_allclose(result.frequency, want, rtol=0.01)           # bending along y and along z


@ORDERS
def test_d7_a_strip_with_a_thin_layer_bends_to_its_exact_curvature(order):
    rows = (("a", 0.5, 170, 2.6), ("b", 0.02, 70, 23), ("c", 0.3, 120, 17))
    result = solve(document(THERMAL, order, 1.0, (20, 2, 0.82), layers(*((n, t, n) for n, t, *_ in rows)), {
        "supports": {"left": "fixed"}, "stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "350 K"}},
        {n: {"thermal_conductivity": "10 W/(m K)", "youngs_modulus": f"{e} GPa", "poisson_ratio": 0,
             "linear_expansion_coefficient": f"{a} ppm/K"} for n, _t, e, a in rows}))
    want = curvature(thickness=[t * 1e-3 for _n, t, *_ in rows], youngs_modulus=[e * 1e9 for *_, e, _a in rows],
                     linear_expansion_coefficient=[a * 1e-6 for *_, a in rows], temperature_change=50.0).curvature
    x, u = result.node_coordinates, result.displacement
    middle = (x[:, 2] == 0) & (x[:, 0] > 5e-3) & (x[:, 0] < 15e-3)
    fit = np.polyfit(x[middle, 0], u[middle, 2], 2)
    print(f"D7 order {order}: {abs(2 * fit[0]) / abs(want) - 1:+.3%}")
    assert abs(2 * fit[0]) == pytest.approx(abs(want), rel=0.005)


# ----------------------------------------------------------------------------- D8

COLUMN = {"z0": "fixed", "left": "roller", "right": "roller", "bottom": "roller", "top": "roller"}


def column(kind, order, size, **physics):
    steel = {"youngs_modulus": "200 GPa", "poisson_ratio": 0, **({"mass_density": "7850 kg/m^3"} if kind == MODES else {})}
    return solve(document(kind, order, size, (50, 50, 400), layers(("c", 400, "steel")), {"supports": COLUMN, **physics},
                          {"steel": steel}))


def test_d8_a_column_under_its_own_weight():
    errors = []
    for size in (100, 50, 25):
        r = column(ELASTIC, 1, size, body_force_density=["0 N/m^3", "0 N/m^3", "-77000 N/m^3"])
        cells = r.hexahedra
        z = r.node_coordinates[cells][:, :, 2].mean(axis=1)
        want = -77000 / 200e9 * (0.4 * z - z ** 2 / 2)
        errors.append(np.sqrt(np.mean((r.displacement[cells][:, :, 2].mean(axis=1) - want) ** 2)))
    orders = np.log2(np.array(errors[:-1]) / errors[1:])
    print("D8 weight, 8 nodes: orders", orders)
    assert orders.min() >= 1.8
    r = column(ELASTIC, 2, 100, body_force_density=["0 N/m^3", "0 N/m^3", "-77000 N/m^3"])
    z = r.node_coordinates[:, 2]
    want = -77000 / 200e9 * (0.4 * z - z ** 2 / 2)
    np.testing.assert_allclose(r.displacement[:, 2], want, rtol=0, atol=1e-10 * np.abs(want).max())


@pytest.mark.parametrize("order, least", [(1, 1.8), (2, 3.5)])
def test_d8_the_axial_modes_of_a_column(order, least):
    want = np.array([1, 3]) / (4 * 0.4) * np.sqrt(200e9 / 7850)
    errors = np.array([np.abs(column(MODES, order, size, mode_count=2).frequency / want - 1) for size in (100, 50, 25)])
    orders = np.log2(errors[:-1] / errors[1:])
    print(f"D8 modes, order {order}: errors {errors.tolist()}, orders {orders.tolist()}")
    assert orders.min() >= least


# ----------------------------------------------------------------------------- D9, D10

@ORDERS
@pytest.mark.parametrize("heated", ["fixed", "flux"])
def test_d9_a_layered_wall_carries_the_heat_of_its_series_resistance(order, heated):
    rows = (("a", 2, 0.5), ("b", 1, 200.0), ("c", 3, 10.0))
    base = {"prescribed_temperature": {"z0": "400 K"}} if heated == "fixed" else {"inward_heat_flux": {"z0": "3000 W/m^2"}}
    result = solve(document(THERMAL, order, 2.0, (4, 4, 6), layers(*((n, t, n) for n, t, _k in rows)), {
        "supports": {"z0": "fixed"}, "stress_free_temperature": "300 K", **base,
        "convection": {"z1": {"heat_transfer_coefficient": "250 W/(m^2 K)", "ambient_temperature": "300 K"}}},
        {n: {**HOT["steel"], "thermal_conductivity": f"{k} W/(m K)"} for n, _t, k in rows}))
    drops = np.array([0] + [t * 1e-3 / k for _n, t, k in rows])
    flux = 100 / (drops.sum() + 1 / 250) if heated == "fixed" else 3000.0
    hot = 300 + flux * (drops.sum() + 1 / 250)
    levels = np.array([0, 2, 3, 6]) * 1e-3
    want = np.interp(result.node_coordinates[:, 2], levels, hot - flux * np.cumsum(drops))
    np.testing.assert_allclose(result.temperature, want, rtol=1e-10)
    summary = result.summary()
    assert summary["outward_convective_heat_rate"]["value"] == pytest.approx(flux * 16e-6, rel=1e-10)
    if heated == "fixed":
        assert summary["reaction_heat_rate_by_boundary"]["z0"]["value"] == pytest.approx(flux * 16e-6, rel=1e-10)


@ORDERS
def test_d10_reactions_balance_the_loads_and_the_scale_does_not_matter(order):
    results = {}
    for unit in ("um", "m"):
        r = results[unit] = solve(document(ELASTIC, order, 2.0, (6, 4, 4), [box("block", 0, 6, 0, 4, 0, 4), box(
            "in", 2, 4, 0, 2, 2, 4, "copper")], {
            "supports": {"x0": "fixed", "y0": "fixed", "z0": "fixed"}, "gauge_pressure": {"z1": "3 MPa"},
            "traction": {"x1": ["1 MPa", "2 MPa", "0 Pa"]}}, MATERIALS, unit=unit))
        m = 1e-6 if unit == "um" else 1.0
        applied = np.array([16e6, 32e6, -72e6]) * m ** 2
        shares = r.reaction_force_by_support()
        np.testing.assert_allclose(sum(shares.values()), -applied, rtol=0, atol=1e-9 * 72e6 * m ** 2)
        force = r.solid.applied_force + r.reaction_force
        moment = np.cross(r.node_coordinates, force).sum(axis=0)
        assert np.abs(moment).max() <= 1e-9 * 72e6 * m ** 3 * 6
    a, b = results["um"], results["m"]
    np.testing.assert_allclose(a.stress, b.stress, rtol=0, atol=1e-9 * np.abs(b.stress).max())
    np.testing.assert_allclose(a.displacement * 1e6, b.displacement, rtol=0, atol=1e-9 * np.abs(b.displacement).max())


@ORDERS
def test_d10_names_that_share_an_edge_split_its_reaction_by_the_consistent_flux(order):
    """A nodal load made from a field linear over two faces that meet along an edge returns each face's integral."""
    mesh = box_hex_mesh([0, 1, 3], [0, 2], [0, 1, 1.5])
    outer = mesh.outward_boundary_faces()
    faces = {"x0": outer[np.all(mesh.nodes[outer][:, :, 0] == 0, axis=1)],
             "z0": outer[np.all(mesh.nodes[outer][:, :, 2] == 0, axis=1)]}
    named = np.any([np.all(np.isin(outer, f), axis=1) for f in faces.values()], axis=0)
    solver = HexMesh3D(mesh.nodes, mesh.hexes, tagged_faces={**faces, "rest": outer[~named]})
    solver = solver if order == 1 else QuadraticHexMesh3D.from_mesh(solver)
    field = lambda points, normals: np.outer(5 + points @ [1.0, 2.0, 3.0], [1.0, 0.0, 0.0])          # noqa: E731
    load = solve_elasticity_hex_3d(solver, youngs_modulus=1.0, poisson_ratio=0.0, traction={"x0": field, "z0": field},
                                   prescribed_displacement=clamp(solver.nodes, 0, 3.0)).applied_force[:, 0]
    got = grid3.shares_by_name(solver.nodes, {k: solver.tagged_faces[k] for k in faces}, load, order)
    # x0: 2 x 1.5 with mean 5 + 2 + 3 * 0.75; z0: 3 x 2 with mean 5 + 1.5 + 2
    assert got["x0"] == pytest.approx(3 * 9.25, rel=1e-12) and got["z0"] == pytest.approx(6 * 8.5, rel=1e-12)


# ----------------------------------------------------------------------------- D11, D12, D13

def cantilever(**mesh):
    data = document(ELASTIC, 2, 1.0, (4, 1, 1), [box("bar", 0, 4, 0, 1, 0, 1)], {"supports": {"x0": "fixed"}})
    data["mesh"].update(mesh)
    return data


ROUND = {"name": "via", "type": "cylinder", "cx": 2, "cy": 0.5, "r": 0.2, "zmin": 0, "zmax": 1, "material": "steel"}
UNFIT = {
    "cylinder": ROUND,
    "sphere": {"name": "ball", "type": "sphere", "cx": 2, "cy": 0.5, "cz": 0.5, "r": 0.2, "material": "steel"},
    "trapezoid": {"name": "rib", "type": "extrude", "zmin": 0, "zmax": 1, "material": "steel", "profile": {
        "type": "trapezoid", "cx": 2, "y": 0.2, "w": 1, "w_top": 0.5, "h": 0.6}},
    "polygon": {"name": "wedge", "type": "extrude", "zmin": 0, "zmax": 1, "material": "steel", "profile": {
        "type": "polygon", "points": [[1, 0.2], [2, 0.2], [1.5, 0.8]]}},
    "circle": {"name": "rod", "type": "extrude", "zmin": 0, "zmax": 1, "material": "steel", "profile": {
        "type": "circle", "cx": 2, "cy": 0.5, "r": 0.2}}}


@pytest.fixture
def no_meshing(monkeypatch):
    def stop(*args, **kwargs):
        raise AssertionError("meshed")
    monkeypatch.setattr("galerkin.hexahedra.box_hex_mesh", stop)
    monkeypatch.setattr("simcase.geometry_engine3d.build_mesh3d", stop)


@pytest.mark.parametrize("name", UNFIT)
def test_d11_a_shape_the_grid_cannot_follow_is_refused_by_name(name, no_meshing):
    data = cantilever()
    data["geometry"]["components"]["c"]["features"].append(UNFIT[name])
    error = refusal(data)
    assert (error.code, error.path) == ("E-3D-COMBINATION", "geometry.components.c.features[1]"), str(error)
    assert repr(UNFIT[name]["name"]) in str(error) and "Remove mesh.element_type" in str(error)


def test_d11_footprint_layers_are_refused_by_name(no_meshing):
    data = cantilever()
    components = data["geometry"]["components"]
    components["c"]["features"] = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "l", "thickness": 1, "material": "steel", "footprint": "plan"}]}]
    components["plan"] = {"dimension": "2d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 1},
                          "background": {"material": None}, "features": [
                              {"name": "r", "type": "rect", "x": 0, "y": 0, "w": 2, "h": 1, "material": "steel"}]}
    error = refusal(data)                                   # these kinds take one component, and a footprint is a second
    assert (error.code, error.path) == ("E-CONTRACT", "geometry")


@pytest.mark.parametrize("change, code, path", [
    (lambda d: d["physics"]["s"].pop("element_order"), "E-KEY-MISSING", "physics.s.element_order"),
    (lambda d: d["physics"]["s"].update(element_order=0), "E-VALUE-FORM", "physics.s.element_order"),
    (lambda d: d["physics"]["s"].update(element_order=3), "E-VALUE-FORM", "physics.s.element_order"),
    (lambda d: d["mesh"].pop("element_type"), "E-CONTRACT", "physics.s.element_order"),
    (lambda d: d["mesh"].update(element_type="tetrahedron"), "E-CONTRACT", "physics.s.element_order"),
    (lambda d: d["mesh"].update(element_type="wedge"), "E-VALUE-FORM", "mesh.element_type"),
    (lambda d: d["mesh"].update(controls=[{"select": "bar", "element_size": "0.5 mm"}]), "E-CONTRACT", "mesh.controls"),
    (lambda d: d.update(results={"derived": [{"name": "u", "type": "maximum", "field": "displacement"}]}), "E-CONTRACT",
     "results.derived"),
    (lambda d: d.update(results={"mesh_check": True}), "E-CONTRACT", "results.mesh_check"),            # ignored until 2026-12-24
    (lambda d: d["materials"].update(steel={"orthotropic": {
        "youngs_modulus": ["140 GPa", "10 GPa", "10 GPa"], "poisson_ratio": [0.3, 0.3, 0.4],
        "shear_modulus": ["5 GPa", "5 GPa", "3.5 GPa"]}}), "E-CONTRACT", "materials.steel.orthotropic"),
    (lambda d: d["geometry"]["components"]["c"]["features"][0].update(element_size="0.5 mm"), "E-CONTRACT",
     "geometry.components.c.features[0].element_size")])
def test_d11_what_the_key_does_not_go_with(change, code, path, no_meshing):
    data = cantilever()
    change(data)
    error = refusal(data)
    assert (error.code, error.path) == (code, path), (error.code, error.path, str(error))


def test_d12_every_other_registered_type_refuses_the_key_by_name():
    for kind in sorted(registry.physics_types()):
        data = {"physics": {"p": {"type": kind}}, "mesh": {"element_type": "hexahedron"}}
        if kind in grid3.KINDS:
            grid3.refuse_other_kinds(data)
            continue
        with pytest.raises(DocumentError) as caught:
            grid3.refuse_other_kinds(data)
        assert caught.value.path == "mesh.element_type" and kind in str(caught.value)


def test_d12_no_shipped_example_of_another_type_solves_with_the_key():
    tried = set()
    for path in sorted(EXAMPLES.glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        types = {p.get("type") for p in (data.get("physics") or {}).values() if isinstance(p, dict)}
        if data.get("openphysics") != "0.3" or not types or types <= set(grid3.KINDS):
            continue
        data.setdefault("mesh", {})["element_type"] = "hexahedron"
        with pytest.raises((DocumentError, ValueError)):
            Document.from_dict(data).validate()
        tried |= types
        # the type is named before a kind says that it does not know the key (review 4: rectangles, 3D meshes)
        found = resolve_tree(data).diagnostics.errors
        assert [d.path for d in found] == ["mesh.element_type"] and "does not solve on hexahedra" in found[0].message, path.name
    print(f"D12: {len(tried)} types tried through their examples")
    assert len(tried) >= 20


@pytest.mark.parametrize("name", ["free", "edge", "apart"])
def test_d13_free_motions_are_refused_as_on_tetrahedra(name):
    if name != "free":
        pytest.importorskip("meshloom")
    features, supports = {
        "free": (layers(("l", 1, "steel")), {"left": "roller"}),
        "edge": ([box("a", 0, 2, 0, 1, 0, 1), box("b", 2, 4, 1, 2, 0, 1)], {"x0": "fixed"}),
        "apart": ([box("a", 0, 1, 0, 1, 0, 1), box("b", 3, 4, 0, 1, 0, 1)], {"x0": "fixed"})}[name]
    data = document(ELASTIC, 1, 1.0, (4, 2, 1), features, {"supports": supports})
    hexahedra = refusal(data)
    del data["mesh"]["element_type"], data["physics"]["s"]["element_order"]
    tetrahedra = refusal(data)
    assert (hexahedra.code, hexahedra.path, str(hexahedra)) == (tetrahedra.code, tetrahedra.path, str(tetrahedra))
    assert hexahedra.path == "physics.s.supports"


def test_three_conductivities_are_refused_by_name():
    hot = {"steel": {**HOT["steel"], "thermal_conductivity": ["50 W/(m K)", "50 W/(m K)", "10 W/(m K)"]}}
    data = document(THERMAL, 1, 1, (4, 1, 1), layers(("bar", 1, "steel")), {
        "supports": {"left": "fixed"}, "stress_free_temperature": "300 K", "prescribed_temperature": {"left": "310 K"}}, hot)
    found = refusal(data)
    assert found.path == "materials.steel.thermal_conductivity" and "hexahedra take one value" in str(found)
    del data["mesh"]["element_type"]
    Document.from_dict(data).validate()                                     # tetrahedra take them


@ORDERS
def test_modes_take_supports_component_by_component(order):
    """``prescribed_displacement`` of modes3d: all three components at 0 are a fixed face, and the roller and one more
    component are neither."""
    steel = {"steel": {**STEEL, "mass_density": "7850 kg/m^3"}}

    def frequency(**held):
        return solve(document(MODES, order, 0.5, (4, 1, 1), layers(("bar", 1, "steel")), {**held, "mode_count": 2}, steel))
    zero = "0 mm"
    fixed = frequency(supports={"left": "fixed"})
    single = frequency(prescribed_displacement={"left": {"x": zero, "y": zero, "z": zero}})
    assert np.array_equal(fixed.frequency, single.frequency) and single.axes == {"left": (0, 1, 2)}
    assert single.summary()["prescribed_displacement"]["left"]["z"]["value"] == 0
    both = frequency(supports={"left": "roller"}, prescribed_displacement={"bottom": {"y": zero}, "z0": {"z": zero}})
    rollers = frequency(supports={"left": "roller", "bottom": "roller", "z0": "roller"})
    assert np.array_equal(both.frequency, rollers.frequency) and both.frequency[0] != pytest.approx(fixed.frequency[0], rel=0.01)
    data = document(MODES, order, 0.5, (4, 1, 1), layers(("bar", 1, "steel")), {
        "prescribed_displacement": {"left": {"x": "1 um", "y": zero, "z": zero}}, "mode_count": 1}, steel)
    assert refusal(data).path == "physics.s.prescribed_displacement.left.x"


# ----------------------------------------------------------------------------- review 4: stress, size

def bent(order, size, length=10, **more):
    data = document(ELASTIC, order, size, (length, 1, 1), layers(("l", 1, "steel")), {
        "supports": {"left": "fixed"}, "traction": {"right": ["0 Pa", "0 Pa", "-1 MPa"]}, **more})
    result = solve(data)
    return result, [d for d in result.doc.diagnostics if d.code == "W-CELL-MEAN-STRESS"]


@pytest.mark.parametrize("order, size, tolerance", [(1, 1.0, 0.12), (1, 0.5, 0.06), (2, 1.0, 0.015), (2, 0.5, 0.01)])
def test_the_corner_stress_keeps_the_bending_that_a_cell_mean_leaves_out(order, size, tolerance):
    """Halfway along the cantilever the bending stress is 30 MPa by beam theory. The tolerances were set after measuring
    (9 %, 5 %, 0.9 %, 0.3 %); the exact test is tests/galerkin/test_hexahedra.py's pure bending."""
    result, warned = bent(order, size)
    x = result.mesh.nodes[result.hexahedra[:, :8]][..., 0]
    halfway = np.isclose(x, 5e-3)
    assert result.corner_stress[halfway][:, 0, 0].max() == pytest.approx(30e6, rel=tolerance)
    assert result.von_mises_stress.max() < 0.55 * result.corner_von_mises_stress.max()
    found, = warned
    assert found.path == "mesh.element_size" and "corner_stress" in found.message
    s = result.summary()
    assert s["maximum_corner_von_mises_stress_by_region"]["steel"]["value"] == result.corner_von_mises_stress.max()
    assert s["field_locations"]["corner_stress"] == "hexahedron_corners" and s["field_units"]["corner_stress"] == "Pa"
    assert np.array_equal(result.arrays()["corner_stress"], result.corner_stress)


def test_the_cell_mean_warning_has_its_rule():
    assert not bent(1, 1 / 6)[1] and not bent(1, 0.5, length=1)[1]          # enough cells; a short body
    assert not bent(1, 1.0, supports={"z0": "fixed"}, traction={})[1]       # held over its base
    accepted, = bent(1, 0.5, accept={"W-CELL-MEAN-STRESS": "only the deflection is read"})[1]
    assert accepted.acknowledged == "only the deflection is read"
    modes = solve(document(MODES, 1, 0.5, (10, 1, 1), layers(("l", 1, "steel")), {"supports": {"left": "fixed"}, "mode_count": 1},
                           {"steel": {**STEEL, "mass_density": "7850 kg/m^3"}}))
    assert "W-CELL-MEAN-STRESS" not in {d.code for d in modes.doc.diagnostics}


@ORDERS
def test_the_nodes_are_counted_before_the_mesh_is_built(order, monkeypatch):
    several = [cantilever(), document(ELASTIC, order, 0.7, (4, 3, 2), layers(("a", 0.5, "steel"), ("b", 1.5, "steel")), {
        "supports": {"left": "fixed"}})]
    for features in ([box("a", 0, 2, 0, 1, 0, 1), box("b", 2, 4, 1, 2, 0, 1)], [box("a", 0, 4, 0, 3, 0, 2), box("hole", 1, 2, 1, 2, 0, 1, None)],
                     [box("a", 0, 1, 0, 1, 0, 1), box("b", 3, 4, 0, 1, 1, 2), box("c", 0, 4, 2, 3, 0, 2)]):
        several.append(document(ELASTIC, order, 0.7, (4, 3, 2), features, {"supports": {"x0": "fixed"}}))
    for data in several:
        doc = Document.from_dict(copy.deepcopy(data))
        grid = grid3.Grid(doc)
        assert grid.blocks.node_count(order) == grid.mesh(order).num_nodes
    monkeypatch.setattr(grid3, "Grid", None)                                # nothing may be built
    big = refusal(document(MODES, order, 0.05, (3, 3, 3), layers(("l", 3, "steel")), {"supports": {"left": "fixed"}, "mode_count": 1},
                           {"steel": {**STEEL, "mass_density": "7850 kg/m^3"}}))
    assert (big.code, big.path) == ("E-MESH-COUNT", "mesh.element_size")


# ----------------------------------------------------------------------------- D15, D16

def test_d15_tetrahedral_meshing_and_studio_refuse_the_document():
    """Studio takes elasticity3d and modes3d on hexahedra (test_studio_hexahedra3d.py); thermal stress it refuses."""
    data = cantilever()
    for call in (simcase.estimate_mesh3d, simcase.build_mesh3d, simcase.build_thermal3d_mesh):
        with pytest.raises(GeometryError, match="hexahedron") as caught:
            call(copy.deepcopy(data))
        assert caught.value.path == "mesh.element_type"
    data["physics"]["s"] = {"type": THERMAL, "element_order": 2, "supports": {"x0": "fixed"}, "stress_free_temperature": "300 K",
                            "prescribed_temperature": {"x0": "310 K"}}
    data["materials"] = {"steel": HOT["steel"]}
    from simcase.studio.model3d_api import check_view
    answer = json.dumps(check_view(copy.deepcopy(data)), default=str)
    assert "mesh.element_type" in answer and "simcase.run only" in answer


def test_d15_a_given_mesh_of_tetrahedra_is_refused():
    lone = document(ELASTIC, 1, 1.0, (4, 1, 1), layers(("l", 1, "steel")), {"supports": {"left": "fixed"}})
    plain = copy.deepcopy(lone)
    del plain["mesh"]["element_type"]
    mesh = simcase.build_thermal3d_mesh(plain)
    with pytest.raises(DocumentError, match="takes a mesh of tetrahedra"):
        simcase.solve_elasticity3d(Document.from_dict(lone), mesh, verbose=False)


def test_d16_boxes_need_no_meshloom(monkeypatch, capsys, tmp_path):
    monkeypatch.setitem(sys.modules, "meshloom", None)
    monkeypatch.setattr("importlib.util.find_spec", lambda name, *rest: None)
    data = cantilever()
    assert solve(data).maximum_displacement == 0.0
    from simcase.geometry_engine3d import mesher_missing
    assert mesher_missing(data) == []


def test_advice_names_hexahedra_only_where_the_shape_allows_them():
    data = cantilever(element_size="0.5 mm")
    del data["mesh"]["element_type"], data["physics"]["s"]["element_order"]
    data["geometry"]["components"]["c"]["features"] = layers(("l", 1, "steel"))
    data["physics"]["s"]["supports"] = {"left": "fixed"}
    data["physics"]["s"]["body_force_density"] = ["0 N/m^3", "0 N/m^3", "-1e5 N/m^3"]                       # it bends
    found, = [d for d in solve(data).doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert 'mesh.element_type "hexahedron"' in found.message
    comp = Document.from_dict({**cantilever()}).component
    assert grid3.fits(comp)


# ----------------------------------------------------------------------------- small-strain theory

def strip(order, pressure, supports=("x0", "x1"), size=1.0, **physics):
    """A steel strip of 60 x 10 x 1 mm, clamped at ``supports``, pressed on its top (Pa)."""
    return document(ELASTIC, order, size, (60, 10, 1), [box("strip", 0, 60, 0, 10, 0, 1)], {
        "supports": dict.fromkeys(supports, "fixed"), "traction": {"z1": ["0 Pa", "0 Pa", f"{-pressure!r} Pa"]}, **physics})


def small_strain(result):
    return [d for d in result.doc.diagnostics if d.code == "W-SMALL-STRAIN"]


@ORDERS
def test_a_strip_that_deflects_by_its_length_is_reported(order, tmp_path):
    """300 bar: 59.5 mm on a strip 60 mm long, silent until 2026-12-24. A strip of 0.99 mm stretches: w + 0.75 w^3 gives 0.74."""
    data = strip(order, 3e7)
    far = solve(data)
    assert far.maximum_displacement == pytest.approx(59.47e-3, rel=1e-3)
    (found,) = small_strain(far)
    assert found.path == "physics.s" and "turns by 3.1 rad" in found.message and found.acknowledged is None
    stretched = solve(strip(order, 5e5))
    (found,) = small_strain(stretched)
    assert "about 0.74 times this one: the body stiffens as it stretches" in found.message
    assert stretched.summary()["timing"]["wall_time"]["large_deflection_check"]["value"] > 0
    assert any("second linear solve checked for large deflection" in line for line in stretched.log)
    from simcase.cli import main
    for accept, code in ((None, 3), ({"W-SMALL-STRAIN": "only to see the message", "W-CELL-MEAN-STRESS": "not read"}, 0)):
        path = tmp_path / f"{code}.json"
        path.write_text(json.dumps(strip(order, 5e5, **({"accept": accept} if accept else {}))), encoding="utf-8")
        assert main(["run", "--strict", str(path), "-o", str(tmp_path / f"out{code}")]) == code


@ORDERS
def test_a_strip_that_deflects_little_is_quiet_and_its_answer_is_the_engine_s(order):
    for pressure, supports in ((1e4, ("x0", "x1")), (2e4, ("x0",))):
        assert not small_strain(solve(strip(order, pressure, supports)))


def test_the_large_deflection_check_that_is_not_made_is_said(monkeypatch):
    from galerkin import large_deflection
    monkeypatch.setattr(large_deflection, "UNKNOWNS", 100)
    (found,) = small_strain(solve(strip(1, 5e5)))
    assert "it was not checked" in found.message and "was skipped, with more than 100 unknowns" in found.message


def test_hexahedra_and_tetrahedra_judge_a_body_alike():
    """The same code or none. The ratios differ: linear tetrahedra bend too little (W-P1-LOCKING) and so stretch less."""
    pytest.importorskip("meshloom")
    ratio = r"about (\S+) times this one"
    for data, warns in ((strip(1, 2.5e6), True), (strip(1, 1e4), False)):
        tetrahedral = copy.deepcopy(data)
        del tetrahedral["mesh"]["element_type"], tetrahedral["physics"]["s"]["element_order"]
        texts = [[d.message for d in small_strain(solve(d))] for d in (data, tetrahedral)]
        assert [bool(t) for t in texts] == [warns, warns]
        if warns:
            a, b = (float(re.search(ratio, t[0])[1]) for t in texts)
            assert a < b < 1


@ORDERS
def test_a_heated_body_that_strains_far_is_reported(order):
    data = document(THERMAL, order, 5.0, (10, 10, 10), [box("block", 0, 10, 0, 10, 0, 10)], {
        "supports": ROLLERS, "stress_free_temperature": "300 K", "prescribed_temperature": {"z0": "900 K"}},
        {"steel": {**STEEL, "thermal_conductivity": "50 W/(m K)", "linear_expansion_coefficient": "1e-4 1/K"}})
    (found,) = small_strain(solve(data))
    assert "strains by 6 %" in found.message


# ----------------------------------------------------------------------------- convection beside a fixed temperature

def cooled(order, fixed="z0", cooled_side="x1", size=2.0, coefficient=5e4, accept=None, deep=10):
    """A 10 mm cube (``deep`` mm along y) of 1 W/(m K) at 293 K on one side, with convection to 400 K on another."""
    value = f"{coefficient!r} W/(m^2 K)"
    return document(THERMAL, order, size, (10, deep, 10), [box("block", 0, 10, 0, deep, 0, 10)], {
        "supports": {"z0": "fixed"}, "stress_free_temperature": "293 K", "prescribed_temperature": {fixed: "293 K"},
        "convection": {cooled_side: {"heat_transfer_coefficient": value if accept is None else {"value": value, "accept": accept},
                                     "ambient_temperature": "400 K"}}},
        {"steel": {**STEEL, "thermal_conductivity": "1 W/(m K)", "linear_expansion_coefficient": "1e-5 1/K"}})


def corner_warnings(result):
    return [d for d in result.doc.diagnostics if d.code == "W-CONVECTION-CORNER"]


def share(diagnostic):
    return float(re.search(r"heat, (\S+) % of the convective heat rate", diagnostic.message)[1])


@pytest.fixture(scope="module")
def fine_rate():
    """W through the fixed side of a slab 1 mm deep, on 27-node cells of 0.5 mm."""
    return abs(solve(cooled(2, size=0.5, deep=1)).heat_rates_by_boundary()["z0"])


@ORDERS
def test_convection_beside_a_fixed_temperature_is_judged(order, fine_rate):
    """The estimate was measured within 0.46 and 1.89 of the true share."""
    coarse = solve(cooled(order, deep=1))
    (found,) = corner_warnings(coarse)
    assert found.path == "physics.s.convection.x1.heat_transfer_coefficient" and "elements are too coarse" in found.message
    true = 1 - fine_rate / abs(coarse.heat_rates_by_boundary()["z0"])
    assert true > 0.05 and 0.4 * true < share(found) / 100 < 2.5 * true
    assert corner_warnings(solve(cooled(order, accept={"W-CONVECTION-CORNER": "only the far side is read"})))[0].acknowledged


@ORDERS
def test_the_corner_warning_does_not_depend_on_the_sides(order):
    """The cube is alike from every side: 24 pairs of neighbouring faces give one share."""
    told = [share(d) for a in "xyz" for i in "01" for b in "xyz" for j in "01" if a != b
            for d in corner_warnings(solve(cooled(order, a + i, b + j, 5.0)))]
    assert len(told) == 24 and max(told) <= 1.05 * min(told)


def test_mild_convection_is_quiet_on_hexahedra():
    assert not corner_warnings(solve(cooled(2, coefficient=20.0)))
