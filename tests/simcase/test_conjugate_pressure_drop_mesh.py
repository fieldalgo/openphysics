# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mesh_dependent_mean_pressure`` and ``W-PRESSURE-DROP-MESH``: the mean pressure of an inlet that meets a wall grows by the
same amount with every halving of the mesh (registration of 2026-12-24 with its two amendments, part 2)."""
import copy
import math

import numpy as np
import pytest

import simcase
from simcase import Document
from simcase.corner_pressure import corner_factor

RIGHT = 2 * (math.pi / 2) / (math.pi ** 2 / 4 - 1)                              # Taylor's scraper: r p / (mu U) = 2.1409


def channel(dimension=2, speed="2 mm/s", element="0.5 mm", model="stokes", lid=False, driven=False, height=2, length=10):
    """Water between two copper plates of 1 mm (2D), or in a 2 x 2 mm duct on one (3D)."""
    n = dimension
    if n == 2:
        block = {"dimension": "2d", "depth": None, "domain": {"xmin": 0, "xmax": length, "ymin": 0,
                                                              "ymax": height + (1 if lid else 2)},
                 "background": {"material": "copper"},
                 "features": [{"name": "duct", "type": "rect", "x": 0, "y": 1, "w": length, "h": height,
                               "material": "water"}],
                 "selections": {"entry": {"boundary": "duct.left"}, "exit": {"boundary": "duct.right"}}}
        entry, exit_ = "entry", "exit"
    else:
        block = {"dimension": "3d", "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 3},
                 "background": {"material": None}, "features": [{"name": "stack", "type": "layers", "z0": 0, "layers": [
                     {"name": "plate", "thickness": 1, "material": "copper"},
                     {"name": "duct", "thickness": 2, "material": "water"}]}]}
        entry, exit_ = "stack.duct.domain.x0", "stack.duct.domain.x1"
    still = ["0"] * (n - 1)
    flow = {"model": f"flow.{model}{n}d", "prescribed_velocity": {entry: [speed, *(f"{v} m/s" for v in still)]},
            "traction": {exit_: ["0 Pa"] * n}}
    if lid:
        flow["prescribed_velocity"]["top"] = [speed, "0 m/s"]
    if driven:
        flow["prescribed_velocity"] = {"wall": ["0 m/s", "0 m/s"]}
        block["selections"]["wall"] = {"boundary": "duct.top"}
        block["domain"]["ymax"] = height + 1
        flow["traction"][entry] = ["0.06 Pa", "0 Pa"]
    return {"openphysics": "0.3", "name": "channel between plates", "geometry": {
                "version": 1, "components": {"channel": {"length_unit": "mm", **block}}},
            "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                    "thermal_conductivity": "0.6 W/(m K)", "volumetric_heat_capacity": "4.18e6 J/(m^3 K)"},
                          "copper": {"thermal_conductivity": "400 W/(m K)"}},
            "physics": {"cooling": {"type": f"thermal.conjugate{n}d", "flow": flow,
                                    "prescribed_temperature": {entry: "300 K"}}},
            "mesh": {"element_size": element}}


def solved(tree):
    result = simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)
    return result, result.summary()["mesh_dependent_mean_pressure"], [
        d for d in result.doc.diagnostics if d.code == "W-PRESSURE-DROP-MESH"]


def test_the_factor_is_taylors_at_a_right_angle_and_mirrors():
    assert corner_factor(1, 0, math.pi / 2) == pytest.approx(RIGHT, rel=1e-14) and RIGHT == pytest.approx(2.1409, abs=5e-5)
    assert corner_factor(2, 0, math.pi / 2) == pytest.approx(2 * RIGHT, rel=1e-14)
    # a horizontal inlet velocity against a wall that rises at 30 degrees (the reviewer's independent value)
    assert corner_factor(math.cos(math.pi / 6), -math.sin(math.pi / 6), math.pi / 3) == pytest.approx(8.541, abs=5e-4)


@pytest.mark.parametrize("lid, corners", [(False, 2), (True, 1)])
def test_the_summary_gives_the_change_of_a_halving(lid, corners):
    _result, given, _found = solved(channel(lid=lid))
    assert set(given) == {"entry", "left"} and given["left"] == given["entry"]                # one inlet under two names
    assert given["entry"]["slow_flow_change_per_halving"] == {
        "value": pytest.approx(math.log(2) * corners * RIGHT * 1e-3 * 2e-3 / 2e-3, rel=1e-9), "unit": "Pa"}
    assert given["entry"]["cell_reynolds_number"] == 0                                       # Stokes: no inertia


def test_the_edges_of_a_3d_inlet_count_by_their_length():
    _result, given, found = solved(channel(3, element="1 mm", length=6))
    [entry] = given.values()
    assert entry["slow_flow_change_per_halving"]["value"] == pytest.approx(
        math.log(2) * RIGHT * 1e-3 * 2e-3 * 8e-3 / 4e-6, rel=1e-9)                           # four edges of 2 mm on 2 x 2 mm
    assert [d.path for d in found] == ["physics.cooling.flow.prescribed_velocity"]


def test_a_side_that_holds_the_named_inlet_does_not_halve_the_share():
    result, _given, _found = solved(channel())
    flows, corners = result.boundary_flows(), result.corner_pressures()
    share = result.pressure_drop_mesh_share(flows, corners)
    assert share == pytest.approx(corners["entry"]["estimate"] / result.pressure_drop(flows), rel=1e-9)


def test_a_flow_driven_by_tractions_has_none():
    _result, given, found = solved(channel(driven=True))
    assert given == {} and not found


def test_inertia_is_in_the_warning_and_the_cell_reynolds_number_in_the_summary():
    _result, given, found = solved(channel(speed="50 mm/s", model="navier_stokes", element="0.25 mm"))
    assert 8 < given["entry"]["cell_reynolds_number"] < 16                                   # U h / nu, h about 0.25 mm
    assert len(found) == 1 and "lower estimate" in found[0].message and "each further one again" in found[0].message


def uniform(document, h):
    """Squares of side h (mm) cut along alternating diagonals, with the regions and names of ``channel()``."""
    from galerkin.mesh import Mesh
    nx, ny = round(10 / h), round(4 / h)
    x, y = np.meshgrid(np.linspace(0, 10, nx + 1), np.linspace(0, 4, ny + 1), indexing="ij")
    at = np.arange((nx + 1) * (ny + 1)).reshape(nx + 1, ny + 1)
    triangles, regions = [], []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = at[i, j], at[i + 1, j], at[i + 1, j + 1], at[i, j + 1]
            triangles += [[a, b, c], [a, c, d]] if (i + j) % 2 else [[a, b, d], [b, c, d]]
            regions += [int(1 < (j + 0.5) * h < 3)] * 2
    low, high = round(1 / h), round(3 / h)
    lines = {"left": at[0], "right": at[-1], "bottom": at[:, 0], "top": at[:, -1], "entry": at[0, low:high + 1],
             "exit": at[-1, low:high + 1]}
    edges = {k: np.column_stack([v[:-1], v[1:]]) for k, v in lines.items()}
    return Mesh(np.column_stack([x.ravel(), y.ravel()]) * 1e-3, np.array(triangles),
                {k: np.unique(v) for k, v in edges.items()}, edges, np.array(regions), ["background", "duct"])


def test_the_solved_mean_pressure_grows_by_that_amount():
    """P1 of the registration on its two coarsest meshes: 0.980 of the predicted change (10 % allowed)."""
    document, pressure = Document.from_dict(channel()), []
    for h in (0.25, 0.125):
        result = simcase.solve_conjugate_heat2d(document, (uniform(document, h), {"background": "copper", "duct": "water"}))
        pressure.append(result.boundary_flows()["entry"]["mean_pressure"])
    predicted = result.corner_pressures()["entry"]["per_halving"]
    assert pressure[1] - pressure[0] == pytest.approx(predicted, rel=0.1)


def _at(degrees, turn=0.0):
    """r p / (mu U) on an inlet with a velocity along its normal; the fluid's angle to the wall is ``degrees``."""
    from simcase.corner_pressure import _corner
    a, t = math.radians(degrees), math.radians(turn)
    turned = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
    inlet, into_fluid = np.array([math.cos(a), math.sin(a)]), np.array([math.sin(a), -math.cos(a)])
    return _corner(turned @ into_fluid, turned @ [1.0, 0.0], turned @ inlet, turned @ [0.3, 1.0])


@pytest.mark.parametrize("degrees, value", [(90, 2.1409), (180, 2 / math.pi), (181, 0.6366), (225, 0.5934), (270, 0.4444)])
def test_the_angle_is_the_fluids_up_to_a_full_turn(degrees, value):
    """The reviewer's exact values; the frame does not matter."""
    for turn in (0, 17, 90, 200, 333):
        assert _at(degrees, turn) == pytest.approx(value, abs=6e-5)


@pytest.mark.parametrize("turn", [0, 25])
def test_a_slot_in_a_flat_wall_has_its_value(turn):
    """A jet 2 mm wide at 2 mm/s in the middle of a flat wall, also with the whole plane rotated: 2 / pi for each corner."""
    from simcase.conjugate_heat2d import _exterior_edges
    from simcase.corner_pressure import corners_2d
    from galerkin.mesh import Mesh
    h, nx, ny = 0.5, 20, 6
    x, y = np.meshgrid(np.arange(nx + 1) * h, np.arange(ny + 1) * h, indexing="ij")
    at = np.arange((nx + 1) * (ny + 1)).reshape(nx + 1, ny + 1)
    triangles = np.concatenate([np.column_stack([v.ravel() for v in c]) for c in (
        (at[:-1, :-1], at[1:, :-1], at[1:, 1:]), (at[:-1, :-1], at[1:, 1:], at[:-1, 1:]))])
    top = np.column_stack([at[:-1, -1], at[1:, -1]])
    edges = {"slot": top[8:12], "wall": np.concatenate([top[:8], top[12:]])}
    c, s = math.cos(math.radians(turn)), math.sin(math.radians(turn))
    nodes = np.column_stack([x.ravel(), y.ravel()]) @ np.array([[c, s], [-s, c]]) * 1e-3
    mesh = Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges, np.zeros(len(triangles), dtype=int), ["water"])
    velocity = {"wall": (0.0, 0.0), "slot": (2e-3 * s, -2e-3 * c)}
    found = corners_2d(mesh, _exterior_edges(triangles), velocity, lambda value, _point: np.array(value), {"water": 1e-3}, None)
    assert found["slot"]["per_halving"] == pytest.approx(math.log(2) * 2 * (2 / math.pi) * 1e-3 * 2e-3 / 2e-3, rel=1e-9)
    assert found["slot"]["per_halving"] == pytest.approx(8.83e-4, abs=5e-7)


def test_a_slot_jet_document_is_warned_about():
    tree = channel()
    block = tree["geometry"]["components"]["channel"]
    block["domain"] = {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 4}
    block["features"] = [{"name": n, "type": "rect", "x": x, "y": 1, "w": w, "h": 3, "material": "water", "region": "duct"}
                         for n, x, w in (("low", 0, 4), ("mid", 4, 2), ("high", 6, 4))]
    block["selections"] = {"slot": {"boundary": "mid.top"}, "one": {"boundary": "low.left"}, "two": {"boundary": "high.right"}}
    entry = tree["physics"]["cooling"]
    entry["flow"].update(prescribed_velocity={"slot": ["0 m/s", "-2 mm/s"]},
                         traction={"one": ["0 Pa", "0 Pa"], "two": ["0 Pa", "0 Pa"]})
    entry["prescribed_temperature"] = {"slot": "300 K"}
    result, given, found = solved(tree)
    assert given["slot"]["slow_flow_change_per_halving"]["value"] == pytest.approx(8.83e-4, abs=5e-7)
    assert len(found) == 1 and not any(d.code == "W-ENGINE" for d in result.doc.diagnostics)


def test_a_share_that_is_not_a_number_is_not_silence(monkeypatch):
    from simcase.conjugate_heat2d import ConjugateRunResult
    monkeypatch.setattr(ConjugateRunResult, "pressure_drop_mesh_share", lambda *_args: float("nan"))
    assert len(solved(channel())[2]) == 1


def test_a_3d_edge_takes_the_angle_of_the_fluid():
    """The blowing face of a cube-shaped hole: 270 degrees in the fluid at each of its four edges."""
    from galerkin.mesh3d import Mesh3D
    from simcase.corner_pressure import corners_3d
    at = np.arange(64).reshape(4, 4, 4)
    nodes = np.stack(np.meshgrid(*[np.arange(4.0)] * 3, indexing="ij"), axis=-1).reshape(-1, 3) * 1e-3
    tets = []
    for i, j, k in np.ndindex(3, 3, 3):
        if (i, j, k) == (1, 1, 1):
            continue
        for path in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            o, cell = [i, j, k], [at[i, j, k]]
            for axis in path:
                o[axis] += 1
                cell.append(at[tuple(o)])
            tets.append(cell)
    mesh = Mesh3D(nodes, np.array(tets), regions=np.zeros(len(tets), dtype=int), region_names=["water"])
    faces = mesh.outward_boundary_faces()
    mid = nodes[faces].mean(axis=1) * 1e3
    hole = np.all((mid > 0.9) & (mid < 2.1), axis=1)
    blow = hole & (np.abs(mid[:, 0] - 2) < 1e-9)
    mesh = Mesh3D(nodes, mesh.tets, regions=mesh.regions, region_names=["water"],
                  tagged_faces={"blow": faces[blow], "hole": faces[hole & ~blow], "far": faces[~hole]})
    found = corners_3d(mesh, {"hole": (0.0, 0.0, 0.0), "blow": (2e-3, 0.0, 0.0)}, {"water": 1e-3}, None)
    assert found["blow"]["per_halving"] == pytest.approx(math.log(2) * 0.4444 * 1e-3 * 2e-3 * 4e-3 / 1e-6, rel=2e-4)


def test_an_accepted_warning_of_a_3d_document_names_the_documents_boundary():
    tree = channel(3, element="1 mm", length=6)
    tree["physics"]["cooling"]["accept"] = {"W-PRESSURE-DROP-MESH": "only the temperatures are used"}
    _result, _given, [found] = solved(tree)
    assert found.acknowledged and "on 'stack.duct.domain.x0'" in found.message and "selection:" not in found.message
