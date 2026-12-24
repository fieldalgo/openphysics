# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's structure and natural frequency runs on hexahedra (registered 2026-12-23 before the implementation).

S1: a run equals simcase.run bit for bit. S2, S3: the drawn surface and the drawing tetrahedra against the exact shape, each
triangle on its own cell. S4: the probe is the cell's shape functions. S5, S6: the cut. S7: another element order is another
mesh. S8: refusals before a mesh, never tetrahedra instead. S10: the record. S13: a clamped plate against a Ritz solution of
thin-plate theory. S14: a cantilever against beam theory. S16: the drawn stress is ``corner_stress``. S0 and S15 (tetrahedral
documents and records unchanged) are the older fixture tests; S9 and S11 are studio_model3d_hexahedra.cjs and
tools/studio_browser/model3d_hexahedra_browser.mjs.
"""
import base64
import copy
import time
import types

import numpy as np
import pytest

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import Document, run  # noqa: E402
from simcase.studio import app, heat3d_slice, hexahedra3d_runs as hx, mesh3d_jobs, model3d_api, run_kinds  # noqa: E402

ELASTIC, MODES = "mechanics.elasticity3d", "mechanics.modes3d"
ORDERS = pytest.mark.parametrize("order", [1, 2])
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3"}


@pytest.fixture(scope="module")
def client():
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def box(name, x0, x1, y0, y1, z0, z1, material="steel"):
    return {"name": name, "type": "box", "xmin": x0, "xmax": x1, "ymin": y0, "ymax": y1, "zmin": z0, "zmax": z1,
            "material": material}


def document(kind, order, size, dims, features=None, **physics):
    L, W, t = dims
    features = features or [{"name": "bar", "type": "layers", "z0": 0, "layers": [{"name": "bar", "thickness": t, "material": "steel"}]}]
    steel = {k: v for k, v in STEEL.items() if kind == MODES or k != "mass_density"}
    loads = {"mode_count": 2} if kind == MODES else {"traction": {"right": ["0 Pa", "0 Pa", "-1 MPa"]}}
    return {"openphysics": "0.3", "name": "bar", "geometry": {"version": 1, "components": {"c": {
        "dimension": "3d", "length_unit": "mm", "domain": {"xmin": 0, "xmax": L, "ymin": 0, "ymax": W, "zmin": 0, "zmax": t},
        "background": {"material": None}, "features": features}}}, "materials": {"steel": steel},
        "physics": {"solid": {"type": kind, "element_order": order, "supports": {"left": "fixed"}, **loads, **physics}},
        "mesh": {"element_size": f"{size} mm", "element_type": "hexahedron"}}


def studio(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    rid, start = reply.json()["run"], time.monotonic()
    while (status := client.get(f"/api/model3d/runs/{rid}").json())["status"] == "running":
        assert time.monotonic() - start < 120
        time.sleep(0.05)
    assert status["status"] == "done", status["error"]
    return rid


def ask(client, rid, what, **body):
    reply = client.post(f"/api/model3d/runs/{rid}/{what}", json=body)
    assert reply.status_code == 200, reply.text
    return reply.json()


def get(client, rid, what, **query):
    reply = client.get(f"/api/model3d/runs/{rid}/{what}", params=query)
    assert reply.status_code == 200, reply.text
    return reply.json()


def floats(text, kind="<f4"):
    return np.frombuffer(base64.b64decode(text), dtype=kind)


@pytest.fixture(scope="module")
def runs(client):
    """``runs(kind, order)`` -> (document, run id) of the cantilever 10 x 1 x 1 mm, two cells across; solved again when the
    server has let the run go."""
    held = {}

    def of(kind, order):
        doc = document(kind, order, 0.5, (10, 1, 1))
        if held.get((kind, order)) not in model3d_api.runs.runs:
            held[kind, order] = studio(client, doc)
        return doc, held[kind, order]
    return of


# ----------------------------------------------------------------------------- S1, S13, S14

@ORDERS
@pytest.mark.parametrize("kind", [ELASTIC, MODES])
def test_s1_the_run_is_simcase_run(client, runs, kind, order):
    doc, rid = runs(kind, order)
    held, direct = model3d_api.runs.runs[rid].result, run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    a, b = held.arrays(), direct.arrays()
    assert list(a) == list(b) and all(np.array_equal(a[k], b[k]) for k in a)
    mesh = get(client, rid, "values")["mesh"]
    assert mesh["hexahedra"] == 80 and mesh["nodes_per_cell"] == {1: 8, 2: 27}[order] and "tetrahedra" not in mesh
    assert mesh["nodes"] == direct.mesh.num_nodes and mesh["route"] == "hexahedra"


@ORDERS
def test_s14_a_cantilever_against_beam_theory(client, runs, order):
    _doc, rid = runs(ELASTIC, order)
    values = get(client, rid, "values")
    inertia, shear = 1e-12 / 12, 200e9 / 2.6
    tip = 1e-6 * 1e6 * (1e-2 ** 3 / (3 * 200e9 * inertia) + 1e-2 / (5 / 6 * shear * 1e-6))
    u = np.array([ask(client, rid, "probe", point=[10, 0.5, 0.5])["displacement"]["value"]])
    assert -u[0, 2] == pytest.approx(tip, rel=0.02)
    halfway = ask(client, rid, "probe", point=[5, 0.5, 1])["stress"]["value"]["xx"]
    assert halfway == pytest.approx(30e6, rel={1: 0.06, 2: 0.01}[order])
    corner, mean = (values[f"maximum_{k}von_mises_stress_by_region"]["steel"]["value"] for k in ("", "cell_mean_"))
    assert corner > 1.9 * mean                                                  # what the mean leaves out


#: omega a^2 sqrt(rho h / D) of a thin plate clamped along one side, a/b = 2, nu 0.3: Ritz with 12 x 12 Legendre polynomials;
#: its frequency ratios are those of the Abaqus Benchmarks Guide, table 1.4.6-1, within 0.06 %
RITZ = 3.4395


@ORDERS
def test_s13_a_clamped_plate_against_thin_plate_theory(client, order):
    rid = studio(client, document(MODES, order, 1, (20, 10, 0.5), mode_count=1))
    want = RITZ / (2 * np.pi * 0.02 ** 2) * np.sqrt(200e9 * 0.5e-3 ** 2 / (12 * (1 - 0.3 ** 2) * 7850))
    got = get(client, rid, "values")["frequencies"][0]["frequency"]["value"]
    print(f"S13 order {order}: {got:.1f} Hz against {want:.1f} Hz")
    assert got == pytest.approx(want, rel=0.005)


# ----------------------------------------------------------------------------- S2, S3

HOLLOW = [box("block", 0, 4, 0, 3, 0, 2), box("hole", 1, 2, 1, 2, 0, 1, None), box("plug", 3, 4, 0, 1, 1, 2, "copper")]


@ORDERS
def test_s2_s3_the_drawing_is_the_shape_and_each_triangle_lies_on_its_cell(client, order):
    doc = document(ELASTIC, order, 1, (4, 3, 2), HOLLOW, supports={"x0": "fixed"}, traction={"x1": ["1 MPa", "0 Pa", "0 Pa"]})
    doc["materials"]["copper"] = {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34}
    rid = studio(client, doc)
    held = model3d_api.runs.runs[rid]
    mesh, surface = held.result.mesh, held.kept.surface
    p = mesh.nodes[mesh.tets]
    volume = np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0])) / 6
    assert volume.min() > 0 and volume.sum() == pytest.approx(23e-9, rel=1e-12)
    at = [mesh.region_names.index(n) for n in ("block", "plug")]
    np.testing.assert_allclose([volume[mesh.regions == j].sum() for j in at], [22e-9, 1e-9], rtol=1e-12)
    corner = mesh.nodes[surface["surface_nodes"]][surface["surface_triangles"]]
    area = np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1) / 2
    # outside 52 mm^2 with the open side of the hole for its top, its four sides, and three faces of the plug inside
    assert area.sum() == pytest.approx((52 + 4 + 3) * 1e-6, rel=1e-12)
    tets = held.result.mesh.cell[model3d_api.runs._tri_tets(held)]
    x = mesh.nodes[mesh.hexes[tets][:, :8]]
    low, high = x.min(axis=1)[:, None], x.max(axis=1)[:, None]
    assert np.all((corner >= low) & (corner <= high))
    assert np.all(np.any(np.all((corner == low) | (corner == high), axis=1), axis=1))               # on one face of it
    names = held.kept.answer["region_names"]
    colour = [names[r] for r in surface["surface_regions"]]
    assert [mesh.region_names[r] for r in np.asarray(held.result.result.mesh.regions)[tets]] == colour
    # the lines are the cells' edges: every one along an axis, 1 mm long at order 1, 0.5 mm at order 2
    edges = floats(held.kept.answer["edge_indices"], "<u4").reshape(-1, 2)
    ends = floats(held.kept.answer["positions"]).reshape(-1, 3)[edges]
    assert np.allclose(np.sort(np.abs(ends[:, 0] - ends[:, 1]), axis=1) * 1e3, [0, 0, 1 / order], atol=1e-6)


# ----------------------------------------------------------------------------- S4 to S6: a view on a made-up field

def view_of(order, size=1.0):
    doc = document(ELASTIC, order, size, (4, 3, 2))
    arrays, summary, whole = hx.mesh(doc, None, model3d_api.display_complex3d(model3d_api.parse_geometry(doc), None))
    kept = types.SimpleNamespace(nodes=arrays["nodes"], tetrahedra=arrays["tetrahedra"], mesh_arrays=whole,
                                 tetrahedron_regions=arrays["tetrahedron_regions"], region_names=summary["mesh_region_names"])
    inner = types.SimpleNamespace(mesh=types.SimpleNamespace(hexes=whole["hexahedra"], order=order))
    return hx.CellView(inner, kept)


def linear(p):
    return 1 + 2e3 * p[..., 0] - 3e3 * p[..., 1] + 5e2 * p[..., 2]


def quadratic(p):
    x, y, z = np.moveaxis(p * 1e3, -1, 0)
    return x * x - 2 * y * z + 0.5 * z * z + x * y - y + 3


@ORDERS
def test_s4_the_probe_uses_the_shape_functions_of_the_cell(order):
    view = view_of(order)
    exact = linear if order == 1 else quadratic
    values = exact(view.mesh.nodes)
    for p in np.random.default_rng(4).uniform(0, 1, (200, 3)) * [4e-3, 3e-3, 2e-3]:
        found = heat3d_slice.probe(view.mesh.nodes, view.mesh.tets, values, p)
        got = view.nodal_at(int(view.mesh.cell[found.tetrahedron]), p, values)
        assert got == pytest.approx(exact(p), rel=1e-12, abs=1e-12 * float(np.abs(values).max()))


@ORDERS
def test_s5_a_linear_field_is_cut_exactly(order):
    view = view_of(order)
    cut = heat3d_slice.cut(view.mesh.nodes, view.mesh.tets, linear(view.mesh.nodes), "x", 1.3e-3)
    np.testing.assert_allclose(cut.values, linear(cut.points), rtol=1e-12, atol=1e-12)
    corner = cut.points[cut.triangles]
    area = np.linalg.norm(np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]), axis=1).sum() / 2
    assert area == pytest.approx(6e-6, rel=1e-12)


@ORDERS
def test_s6_a_quadratic_field_is_cut_at_second_order(order):
    """The plane lies a third of a cell from a face at every size: the error depends on that place too."""
    errors = []
    for size in (1.0, 0.5, 0.25):
        view = view_of(order, size)
        cut = heat3d_slice.cut(view.mesh.nodes, view.mesh.tets, quadratic(view.mesh.nodes), "y", 4e-3 / 3)
        errors.append(np.abs(cut.values - quadratic(cut.points)).max())
    rates = np.log2(np.array(errors[:-1]) / errors[1:])
    print(f"S6 order {order}: rates {rates}")
    assert rates.min() >= 1.8


# ----------------------------------------------------------------------------- S7, S8

def test_s7_another_element_order_is_another_mesh(client):
    doc = document(ELASTIC, 1, 0.5, (3, 1, 1))
    first, second = studio(client, doc), studio(client, document(ELASTIC, 2, 0.5, (3, 1, 1)))
    a, b = (get(client, r, "values")["mesh"] for r in (first, second))
    assert (a["nodes_per_cell"], b["nodes_per_cell"]) == (8, 27) and a["key"] != b["key"] and a["digest"] != b["digest"]
    assert get(client, studio(client, doc), "values")["mesh"]["reused"]


ROUND = {"name": "via", "type": "cylinder", "cx": 2, "cy": 0.5, "r": 0.2, "zmin": 0, "zmax": 1, "material": "steel"}


@pytest.mark.parametrize("name", ["cylinder", "cells", "unknowns", "order", "thermoelastic3d", "heat"])
def test_s8_what_cannot_be_solved_is_refused_before_any_mesh(client, name):
    doc = document(ELASTIC, 1, 1, (4, 1, 1), [box("bar", 0, 4, 0, 1, 0, 1)], supports={"x0": "fixed"}, traction={})
    code, words = {"cylinder": ("E-3D-COMBINATION", "cylinder 'via'"), "cells": ("E-MESH-ESTIMATE", "hexahedra on a grid"),
                   "unknowns": ("E-MESH-COUNT", "the limit is 310,000"), "order": ("E-KEY-MISSING", "required with mesh.element_type"),
                   "thermoelastic3d": ("E-CONTRACT", "hexahedron"), "heat": ("E-CONTRACT", "does not solve on hexahedra")}[name]
    entry = doc["physics"]["solid"]
    if name == "cylinder":
        doc["geometry"]["components"]["c"]["features"].append(ROUND)
    elif name == "cells":
        doc["mesh"]["element_count_limit"] = 3
    elif name == "unknowns":
        doc["mesh"]["element_size"], entry["element_order"] = "0.04 mm", 2
    elif name == "order":
        del entry["element_order"]
    elif name == "heat":
        doc["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "300 K"}}}
        doc["materials"]["steel"] = {"thermal_conductivity": "50 W/(m K)"}
    else:
        entry["type"], entry["stress_free_temperature"], entry["prescribed_temperature"] = f"mechanics.{name}", "300 K", {"x0": "310 K"}
        del entry["traction"]
        doc["materials"]["steel"].update(thermal_conductivity="50 W/(m K)", linear_expansion_coefficient="12 ppm/K")
    started = model3d_api.jobs.processes_started
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 400 and words in reply.text and reply.json()["code"] == code, reply.text
    check = client.post("/api/model3d/check", json={"doc": doc}).text
    assert words in check
    assert model3d_api.jobs.processes_started == started


def test_the_check_answers_the_exact_count(client):
    doc = document(ELASTIC, 2, 0.5, (10, 1, 1))
    mesh = client.post("/api/model3d/check", json={"doc": doc}).json()["mesh"]
    assert mesh["ok"] and mesh["estimate"]["hexahedra"] == 80 and mesh["estimate"]["nodes_per_cell"] == 27
    assert "tetrahedra" not in mesh["estimate"] and mesh["key"] == mesh3d_jobs.reuse_key(doc)


def test_a_grid_that_cannot_be_made_leaves_the_model_in_view(client, monkeypatch):
    """The check names the failure as a mesh refusal, so the page can go back to tetrahedra it chose itself."""
    doc = document(ELASTIC, 1, 0.5, (10, 1, 1))
    ask_ = lambda: client.post("/api/model3d/check", json={"doc": doc}).json()          # noqa: E731
    assert ask_()["mesh"]["ok"]

    def broken(_doc):
        raise KeyError((None, 0))
    monkeypatch.setattr(hx.simcase, "build_hexahedra3d", broken)
    reply = ask_()
    assert reply["ok"] and reply["display"] and not reply["mesh"]["ok"]
    assert reply["mesh"]["path"] == "mesh.element_type" and "could not be made (KeyError: (None, 0))" in reply["mesh"]["refused"]
    del doc["mesh"]["element_type"]
    assert ask_()["mesh"]["ok"]


# ----------------------------------------------------------------------------- S10, S16

@ORDERS
def test_s10_the_record_holds_the_run(client, runs, order):
    for kind, name in ((ELASTIC, hx.STRUCTURE_RECORD), (MODES, hx.MODES_RECORD)):
        doc, rid = runs(kind, order)
        record = get(client, rid, "record")
        assert record["result"] == name and name not in {r.record for r in run_kinds.RUN_KINDS.values()}
        assert record["document"] == doc and record["values"] == get(client, rid, "values")
        held = model3d_api.runs.runs[rid]
        used = held.kept.surface["surface_nodes"]
        if kind == ELASTIC:
            u = floats(record["surface"]["displacement"]).reshape(-1, 3)
            assert np.array_equal(u, np.asarray(held.result.displacement)[used].astype(np.float32))
            assert [w["code"] for w in record["warnings"]] == ["W-CELL-MEAN-STRESS"]
        else:
            shapes = floats(record["surface"]["mode_shapes"]).reshape(2, -1, 3)
            assert np.array_equal(shapes, np.asarray(held.result.mass_normalized_displacement)[:, used].astype(np.float32))


@ORDERS
def test_s16_the_drawn_stress_is_the_corner_stress(client, runs, order):
    _doc, rid = runs(ELASTIC, order)
    held = model3d_api.runs.runs[rid]
    view, surface = held.result, held.kept.surface
    ids = surface["surface_nodes"][surface["surface_triangles"]]
    cells = view.mesh.cell[model3d_api.runs._tri_tets(held)]
    for field, (a, b) in (("stress_xx", (0, 0)), ("stress_xz", (0, 2))):
        answer = get(client, rid, "surface", field=field)
        drawn = floats(answer["values"]).reshape(-1, 3)
        assert answer["location"] == "triangle_corners" and drawn.shape == ids.shape
        seen = 0
        for t in range(len(ids)):
            for j in range(3):
                at = np.flatnonzero(view.mesh.hexes[cells[t], :8] == ids[t, j])
                if len(at):
                    seen += 1
                    want = np.float32(view.result.solid.corner_stress[cells[t], at[0], a, b])
                    assert drawn[t, j] == pytest.approx(want, abs=1e-6 * float(np.abs(drawn).max()))
        assert seen >= 0.75 * len(ids)                          # the other corners lie between two corners of a cell
    record = floats(get(client, rid, "record")["surface"]["von_mises_stress"])
    assert record.max() == np.float32(get(client, rid, "values")["maximum_von_mises_stress_by_region"]["steel"]["value"])
    cut = ask(client, rid, "cut", axis="y", at=0.5, field="stress_xx")
    p = floats(cut["positions"]).reshape(-1, 3)[floats(cut["indices"], "<u4")] + np.array(cut["origin_m"])
    values = floats(cut["values"])
    halfway = (np.abs(p[:, 0] - 5e-3) < 1e-8) & (np.abs(p[:, 2] - 1e-3) < 1e-8)
    assert cut["location"] == "triangle_corners" and values[halfway].max() == pytest.approx(30e6, rel={1: 0.06, 2: 0.01}[order])
    text = client.get(f"/api/model3d/runs/{rid}/export/surface.csv", params={"field": "stress_xx"}).text
    assert len([r for r in text.splitlines() if not r.startswith("#")]) == 1 + 3 * len(ids) and "neighbours are not averaged" in text
