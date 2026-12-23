# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.porous2d: flow.darcy2d, flow.darcy_transient2d and mechanics.poroelasticity2d documents.

Pre-registered (fixed before implementation; registration 2026-12-22 and its amendment 1):
K1 a document equals a hand-written engine call on the same mesh (every array within 1e-12 of its largest
magnitude); K2 the Terzaghi example against refsol.poroelasticity; K3 the sheet-pile example against Harr's flow;
K4 the drained layer against the diffusion series; K5 time tables; K7 named refusals; K8 determinism; K9 the
balances of every example. K6 is the shared test files (units closure, example tables, Studio units, registry,
slots, providers, result types, geometry document, batch equivalence).

The engine inputs of K1 are written here by hand in SI: the region mesh is built by this test from its own copy of
the document (the region mesher the kind uses), a rectangle by galerkin.rectangle_mesh, and the region tables,
tags and values are typed in, not taken from the converter.
"""
import copy
import functools
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.special as ss

from galerkin.mesh import rectangle_mesh
from galerkin.porous_flow import solve_darcy, solve_transient_darcy
from galerkin.poroelasticity import solve_poroelasticity
from refsol.poroelasticity import terzaghi_consolidation
from simcase import Document, DocumentError, run
from simcase.porous2d import mean_displacement, value_of
from simcase.thermal_regions import build_region_mesh_03

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
NAMES = ("porous_terzaghi_column", "porous_sheet_pile_seepage", "porous_drained_layer", "porous_drained_layer_step")


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


@functools.lru_cache(maxsize=None)
def example_run(name):
    """The run of a shipped example, solved once; the determinism check K8 solves its own."""
    return solved(example(name))


def region_mesh(data):
    return build_region_mesh_03(Document.from_dict(copy.deepcopy(data)))[0]


def assert_same(result, reference, names, record=None):
    """K1: every array within 1e-12 of its largest magnitude; returns whether all bytes are identical."""
    arrays = result.arrays()
    identical = True
    for name in names:
        a, b = np.asarray(arrays[name]), np.asarray(getattr(reference, name))
        assert a.shape == b.shape, (name, a.shape, b.shape)
        scale = max(float(np.max(np.abs(b))), np.finfo(float).tiny)
        assert np.max(np.abs(a - b)) <= 1e-12 * scale, (name, float(np.max(np.abs(a - b))) / scale)
        identical &= a.tobytes() == np.ascontiguousarray(b, dtype=float).tobytes()
    if record is not None:
        record("identical_bytes", identical)
    return identical


# -- K1 ------------------------------------------------------------------------------------------------------------

TERZAGHI = dict(youngs_modulus=1e7, poisson_ratio=0.25, biot_coefficient=1.0, storage_coefficient=2e-8,
                permeability=1e-13, dynamic_viscosity=1e-3)
H, SIGMA = 1.0, 1e4


def terzaghi_api():
    mesh = rectangle_mesh(0.125, 1.0, 2, 16)
    return solve_poroelasticity(
        mesh, **TERZAGHI, time=2.5 * np.arange(209),
        prescribed_displacement={("left", 0): 0.0, ("right", 0): 0.0, ("bottom", 0): 0.0, ("bottom", 1): 0.0},
        prescribed_pore_pressure={"top": 0.0}, traction={"top": (0.0, -1e4)})


BIOT_FIELDS = ("pore_pressure", "darcy_velocity", "displacement", "effective_stress", "total_stress",
               "volumetric_strain", "fluid_content")


def test_k1_terzaghi_document_equals_the_engine(record_property):
    result = example_run("porous_terzaghi_column")
    assert_same(result, terzaghi_api(), BIOT_FIELDS, record_property)


def test_k1_sheet_pile_document_equals_the_engine(record_property):
    data = example("porous_sheet_pile_seepage")
    mesh = region_mesh(data)
    assert set(mesh.region_names) == {"background"}
    api = solve_darcy(mesh, permeability={"background": 1e-11}, dynamic_viscosity={"background": 1e-3},
                      prescribed_pore_pressure={"upstream": 29430.0, "downstream": 0.0},
                      fluid_mass_density={"background": 1000.0}, gravitational_acceleration=(0.0, -9.81),
                      element_order=2)
    assert_same(solved(data), api, ("pore_pressure", "darcy_velocity"), record_property)


def layer_api(top):
    mesh = rectangle_mesh(0.0625, 1.0, 2, 32)
    return solve_transient_darcy(mesh, permeability=1e-13, dynamic_viscosity=1e-3, storage_coefficient=2e-8,
                                 time=0.1 * np.arange(401), initial_pore_pressure=1e4,
                                 prescribed_pore_pressure={"top": top}, element_order=1)


def test_k1_drained_layer_documents_equal_the_engine(record_property):
    assert_same(example_run("porous_drained_layer_step"), layer_api(0.0), ("pore_pressure", "darcy_velocity"))
    table = layer_api(lambda t: float(np.interp(t, [0.0, 20.0], [1e4, 0.0])))
    assert_same(example_run("porous_drained_layer"), table, ("pore_pressure", "darcy_velocity"), record_property)


def region_biot_document():
    """Two materials (one with a tensor permeability), gravity, a region source, tables on a pressure and on a
    traction component, an inward flux, a body force and an initial pressure."""
    return {"openphysics": "0.3", "name": "Two-region consolidation",
            "geometry": {"version": 1, "components": {"ground": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2}, "background": {"material": "clay"},
                "features": [{"name": "lens", "type": "rect", "x": 1, "y": 0.5, "w": 2, "h": 0.5,
                              "material": "sand"}]}}},
            "materials": {
                "clay": {"youngs_modulus": "20 MPa", "poisson_ratio": 0.3, "biot_coefficient": 0.9,
                         "storage_coefficient": "1e-9 1/Pa", "dynamic_viscosity": "0.001 Pa s",
                         "permeability": {"unit": "m^2", "values": [1e-14, 2e-15, 5e-16]},
                         "fluid_mass_density": "1000 kg/m^3"},
                "sand": {"youngs_modulus": "50 MPa", "poisson_ratio": 0.25, "biot_coefficient": 1,
                         "storage_coefficient": "5e-10 1/Pa", "dynamic_viscosity": "0.001 Pa s",
                         "permeability": "1e-12 m^2", "fluid_mass_density": "1000 kg/m^3"}},
            "physics": {"ground": {
                "type": "mechanics.poroelasticity2d",
                "prescribed_displacement": {"bottom": {"x": "0 m", "y": "0 m"}, "left": {"x": "0 m"},
                                            "right": {"x": "0 m"}},
                "prescribed_pore_pressure": {"top": {"waveform": "table", "time": {"unit": "s", "values": [0, 50]},
                                                     "values": {"unit": "kPa", "values": [0, 5]}}},
                "inward_volumetric_flux": {"right": "1e-9 m/s"},
                "traction": {"top": {"x": "0 Pa", "y": {"waveform": "table", "time": {"unit": "s", "values": [0, 100]},
                                                        "values": {"unit": "kPa", "values": [-20, -50]}}}},
                "body_force_density": ["0 N/m^3", "-18 kN/m^3"],
                "fluid_source_density": {"lens": "1e-9 1/s"},
                "gravitational_acceleration": ["0 m/s^2", "-9.81 m/s^2"],
                "initial_pore_pressure": "1 kPa"}},
            "mesh": {"element_size": "0.25 m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(range(0, 101, 5))}},
            "results": {"save_fields": True, "plots": False}}


def test_k1_region_biot_document_with_every_key_equals_the_engine(record_property):
    data = region_biot_document()
    mesh = region_mesh(data)
    assert set(mesh.region_names) == {"background", "lens"}
    clay_k = np.array([[1e-14, 5e-16], [5e-16, 2e-15]])
    api = solve_poroelasticity(
        mesh, youngs_modulus={"background": 2e7, "lens": 5e7}, poisson_ratio={"background": 0.3, "lens": 0.25},
        biot_coefficient={"background": 0.9, "lens": 1.0}, storage_coefficient={"background": 1e-9, "lens": 5e-10},
        permeability={"background": clay_k, "lens": 1e-12}, dynamic_viscosity={"background": 1e-3, "lens": 1e-3},
        time=5.0 * np.arange(21), time_integration="bdf2",
        prescribed_displacement={("bottom", 0): 0.0, ("bottom", 1): 0.0, ("left", 0): 0.0, ("right", 0): 0.0},
        prescribed_pore_pressure={"top": lambda t: float(np.interp(t, [0.0, 50.0], [0.0, 5000.0]))},
        inward_volumetric_flux={"right": 1e-9},
        traction={"top": lambda t: np.array([0.0, float(np.interp(t, [0.0, 100.0], [-2e4, -5e4]))])},
        body_force_density=(0.0, -18000.0), fluid_source_density={"background": 0.0, "lens": 1e-9},
        fluid_mass_density={"background": 1000.0, "lens": 1000.0}, gravitational_acceleration=(0.0, -9.81),
        initial_pore_pressure=1000.0)
    result = solved(data)
    assert_same(result, api, BIOT_FIELDS, record_property)
    s = result.summary()
    assert np.max(np.abs(s["fluid_balance_residual"]["values"])) <= 1e-10
    assert np.max(np.abs(s["force_balance_residual"]["values"])) <= 1e-10


def test_k1_region_transient_darcy_document_with_a_tensor_equals_the_engine():
    data = region_biot_document()
    p = data["physics"]["ground"]
    for key in ("prescribed_displacement", "traction", "body_force_density"):
        del p[key]
    p["type"] = "flow.darcy_transient2d"
    p["element_order"] = 2
    for m in data["materials"].values():
        for key in ("youngs_modulus", "poisson_ratio", "biot_coefficient"):
            del m[key]
    mesh = region_mesh(data)
    api = solve_transient_darcy(
        mesh, permeability={"background": np.array([[1e-14, 5e-16], [5e-16, 2e-15]]), "lens": 1e-12},
        dynamic_viscosity={"background": 1e-3, "lens": 1e-3}, storage_coefficient={"background": 1e-9, "lens": 5e-10},
        time=5.0 * np.arange(21), initial_pore_pressure=1000.0,
        prescribed_pore_pressure={"top": lambda t: float(np.interp(t, [0.0, 50.0], [0.0, 5000.0]))},
        inward_volumetric_flux={"right": 1e-9}, fluid_source_density={"background": 0.0, "lens": 1e-9},
        fluid_mass_density={"background": 1000.0, "lens": 1000.0}, gravitational_acceleration=(0.0, -9.81),
        element_order=2)
    assert_same(solved(data), api, ("pore_pressure", "darcy_velocity"))


# -- K2 ------------------------------------------------------------------------------------------------------------

def test_k2_terzaghi_document_against_the_closed_form(record_property):
    result = example_run("porous_terzaghi_column")
    p0 = terzaghi_consolidation([[0.0, 0.5]], time=0.0, length=H, traction=(0.0, -SIGMA), **TERZAGHI)
    tc = H**2 / p0.consolidation_coefficient
    top = result.summary()["mean_displacement"]["top"]["values"]
    out = {}
    for tv in (0.1, 0.5):
        k = int(np.argmin(np.abs(result.time - tv * tc)))
        ex = terzaghi_consolidation(result.node_coordinates, time=result.time[k], length=H, traction=(0.0, -SIGMA),
                                    **TERZAGHI)
        p_err = float(np.max(np.abs(result.pore_pressure[k] - ex.pore_pressure)) / p0.initial_pore_pressure)
        s_err = abs(-top[k][1] / float(ex.settlement) - 1)
        out[tv] = (p_err, s_err)
        assert p_err <= 3e-3 and s_err <= 1e-3, (tv, p_err, s_err)
    record_property("k2", out)


# -- K3 ------------------------------------------------------------------------------------------------------------

def pile_document(size=0.5, thickness=0.2):
    data = example("porous_sheet_pile_seepage")
    comp = data["geometry"]["components"]["ground"]
    a = thickness / 2
    comp["features"][0].update(x=-a, w=thickness)
    comp["features"][1]["points"] = [[-30, 10], [-a, 10]]
    comp["features"][2]["points"] = [[a, 10], [30, 10]]
    data["mesh"]["element_size"] = f"{size} m"
    data["results"]["save_fields"] = False
    return data


Q_HARR = 1e-11 / 1e-3 * 1000.0 * 9.81 * 3.0 * ss.ellipk(1 - 0.5) / (2 * ss.ellipk(0.5))


def pile_flow(data):
    s = solved(data).summary()
    flows = s["outward_volumetric_flow_rate_per_depth"]
    down, up = flows["downstream"]["value"], flows["upstream"]["value"]
    assert abs(down + up) <= 1e-10 * abs(down) and abs(s["balance_residual"]["value"]) <= 1e-10      # K3d
    return down / Q_HARR - 1


def test_k3a_sheet_pile_example_against_harr(record_property):
    assert math.isclose(Q_HARR, 1e-11 / 1e-3 * 1000.0 * 9.81 * 3.0 / 2, rel_tol=1e-14)
    offset = pile_flow(example("porous_sheet_pile_seepage"))
    record_property("k3a", offset)
    assert -0.04 <= offset <= -0.02, offset


@pytest.mark.slow
def test_k3b_sheet_pile_mesh_sequence(record_property):
    offsets = [pile_flow(pile_document(size)) for size in (1.0, 0.5, 0.25)]
    record_property("k3b", offsets)
    assert abs(offsets[1] - offsets[0]) <= 3e-3 and abs(offsets[2] - offsets[1]) <= 3e-3, offsets
    assert -0.04 <= offsets[2] <= -0.02, offsets


def test_k3c_thinner_pile_trends_to_harr(record_property):
    thick, thin = pile_flow(pile_document(0.5, 0.2)), pile_flow(pile_document(0.5, 0.1))
    record_property("k3c", (thick, thin, abs(thin) / abs(thick)))
    assert abs(thin) <= 0.65 * abs(thick), (thick, thin)


# -- K4 ------------------------------------------------------------------------------------------------------------

def series(xi, t, height, p0, c, terms=2000):
    m = (2 * np.arange(terms) + 1) * np.pi / 2
    return np.sum((2 * p0 / m * np.exp(-m**2 * c * t / height**2))[:, None] * np.sin(np.outer(m, xi / height)), axis=0)


def test_k4_drained_layer_against_the_series(record_property):
    result = example_run("porous_drained_layer_step")
    c = 1e-13 / (1e-3 * 2e-8)                     # 5e-3 m^2/s
    out = {}
    for tv, bound in ((0.05, 3e-3), (0.2, 1.5e-3)):
        k = int(np.argmin(np.abs(result.time - tv / c)))
        exact = series(1.0 - result.node_coordinates[:, 1], result.time[k], 1.0, 1e4, c)
        out[tv] = float(np.max(np.abs(result.pore_pressure[k] - exact)) / 1e4)
        assert out[tv] <= bound, (tv, out[tv])
    record_property("k4", out)


# -- K5 ------------------------------------------------------------------------------------------------------------

def test_k5_a_table_is_linear_and_held_at_both_ends():
    f = value_of({"waveform": "table", "time": [1.0, 3.0], "values": [10.0, 30.0]})
    assert [f(0.0), f(1.0), f(2.0), f(3.0), f(9.0)] == [10.0, 10.0, 20.0, 30.0, 30.0]
    assert value_of(2.5) == 2.5


def test_k5_a_constant_table_equals_the_constant():
    flat = example("porous_drained_layer_step")
    table = copy.deepcopy(flat)
    table["physics"]["layer"]["prescribed_pore_pressure"]["top"] = {
        "waveform": "table", "time": {"unit": "s", "values": [0, 1]}, "values": {"unit": "Pa", "values": [0, 0]}}
    a, b = solved(flat).arrays(), solved(table).arrays()
    assert a["pore_pressure"].tobytes() == b["pore_pressure"].tobytes()


# -- K7 ------------------------------------------------------------------------------------------------------------

def codes(data):
    with pytest.raises(DocumentError) as info:
        solved(data)
    exc = info.value
    return {getattr(exc, "code", None)} | {getattr(d, "code", None) for d in getattr(exc, "diagnostics", [])}, \
        str(exc)


def edited(name, edit):
    data = example(name)
    edit(data)
    return data


def _set(path, value):
    def edit(data):
        node = data
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = value
    return edit


def _drop(path):
    def edit(data):
        node = data
        for key in path[:-1]:
            node = node[key]
        del node[path[-1]]
    return edit


TABLE = {"waveform": "table", "time": {"unit": "s", "values": [0, 1]}, "values": {"unit": "Pa", "values": [0, 1]}}
COL = ("physics", "column")
LAYER = ("physics", "layer")
PILE = ("physics", "seepage")
REFUSALS = [
    ("unknown key", "porous_terzaghi_column", _set(COL + ("colour",), "red"), "E-KEY-UNKNOWN"),
    ("unit off the menu", "porous_terzaghi_column", _set(COL + ("permeability",), "1e-13 darcy"), "E-UNIT"),
    ("missing unit", "porous_terzaghi_column", _set(COL + ("permeability",), 1e-13), "E-UNIT-MISSING"),
    ("one-point table", "porous_drained_layer", _set(LAYER + ("prescribed_pore_pressure", "top", "time", "values"),
                                                     [0]), "E-VALUE-FORM"),
    ("table times not increasing", "porous_drained_layer",
     _set(LAYER + ("prescribed_pore_pressure", "top", "time", "values"), [10, 0]), "E-DOMAIN"),
    ("table lengths differ", "porous_drained_layer",
     _set(LAYER + ("prescribed_pore_pressure", "top", "values", "values"), [10, 5, 0]), "E-VALUE-FORM"),
    ("table in the steady kind", "porous_sheet_pile_seepage",
     _set(PILE + ("prescribed_pore_pressure", "downstream"), TABLE), "E-VALUE-FORM"),
    ("transient without study.time", "porous_drained_layer_step", _set(("study",), {"type": "transient"}),
     "E-KEY-MISSING"),
    ("bdf2 on a non-uniform grid", "porous_drained_layer_step",
     _set(("study", "time", "values"), [0, 1, 3]), "E-CONTRACT"),
    ("element_order in Biot", "porous_terzaghi_column", _set(COL + ("element_order",), 2), "E-CONTRACT"),
    ("plane stress", "porous_terzaghi_column", _set(COL + ("plane",), "stress"), "E-VALUE"),
    ("missing material property", "porous_sheet_pile_seepage", _drop(("materials", "sand", "permeability")),
     "E-KEY-MISSING"),
    ("non-SPD tensor", "porous_terzaghi_column",
     _set(COL + ("permeability",), {"unit": "m^2", "values": [1e-13, 1e-13, 2e-13]}), "E-DOMAIN"),
    ("pressure and flux on one tag", "porous_terzaghi_column",
     _set(COL + ("inward_volumetric_flux",), {"top": "1e-9 m/s"}), "E-CONTRACT"),
    ("not a boundary", "porous_terzaghi_column", _set(COL + ("prescribed_pore_pressure",), {"lid": "0 Pa"}),
     "E-SELECTION-UNKNOWN"),
    ("biot coefficient above 1", "porous_terzaghi_column", _set(COL + ("biot_coefficient",), 1.2), "E-DOMAIN"),
]


@pytest.mark.parametrize("label,name,edit,code", REFUSALS, ids=[r[0] for r in REFUSALS])
def test_k7_refusals(label, name, edit, code):
    found, message = codes(edited(name, edit))
    assert any(c and c.startswith(code) for c in found), (label, found, message)


# -- K8 ------------------------------------------------------------------------------------------------------------

def _saved(tmp, name):
    folder = example_run(name).save(tmp / name)
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    summary.pop("timing", None)
    with np.load(folder / "fields.npz", allow_pickle=False) as z:
        arrays = {k: z[k].tobytes() for k in z.files if k != "metadata_json"}
    return hashlib.sha256(json.dumps(summary, sort_keys=True).encode()).hexdigest(), \
        hashlib.sha256(b"".join(arrays[k] for k in sorted(arrays))).hexdigest()


def test_k8_determinism(tmp_path):
    first, second = _saved(tmp_path / "a", "porous_terzaghi_column"), _saved(tmp_path / "b", "porous_terzaghi_column")
    script = ("import sys, pathlib; sys.path.insert(0, %r); import test_porous2d as t; "
              "print(*t._saved(pathlib.Path(%r), 'porous_terzaghi_column'))" % (str(Path(__file__).parent),
                                                                              str(tmp_path / "c")))
    fresh = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=True).stdout.split()
    assert first == second == tuple(fresh)


# -- K9 ------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", NAMES)
def test_k9_balances_of_every_example(name):
    s = example_run(name).summary()
    if "balance_residual" in s:
        assert abs(s["balance_residual"]["value"]) <= 1e-10
    else:
        assert np.max(np.abs(s["fluid_balance_residual"]["values"])) <= 1e-10
    if "force_balance_residual" in s:
        assert np.max(np.abs(s["force_balance_residual"]["values"])) <= 1e-10


def test_mean_displacement_of_a_uniform_field_is_the_field():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    r = solve_poroelasticity(mesh, **TERZAGHI, time=[0.0, 1.0],
                             prescribed_displacement={(t, c): 0.0 for t in ("left", "right", "bottom", "top")
                                                      for c in (0, 1)},
                             prescribed_pore_pressure={"top": 0.0})
    u = np.ones((len(mesh.nodes) + len(r.edges), 2)) * np.array([2.0, -3.0])
    assert np.allclose(mean_displacement(mesh, r.edges, u, "top"), [2.0, -3.0], rtol=0, atol=1e-15)
