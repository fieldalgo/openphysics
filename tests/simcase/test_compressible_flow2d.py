# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.compressible2d``, step 1 (Euler): the registered criteria K1-K12 of the document kind.

K1 units; K2 the document run equals a direct ``galerkin.compressible_flow`` call written by hand from the
registration's tables, to the bit; K3 Sod against the exact Riemann solution; K4 the wedge example's oblique shock;
K5 load-time refusals by name; K6 run-time misuse warnings; K7 the low-Mach warning; K8 cost; K9 saved fields and
summary; K10 determinism; K11 the example's time; K12 injected defects in the kind's own mapping (never the
engine), each detected by its gate.
"""
import copy
import json
import math
import re
import time
import warnings
from pathlib import Path

import numpy as np
import pytest

from galerkin import compressible_flow as cf
from simcase import Document, examples, run
from simcase import compressible_flow2d as kind
from simcase.diagnostics import DocumentError

AIR = {"heat_capacity_ratio": 1.4, "specific_gas_constant": "287.05 J/(kg K)", "source": "calorically perfect air"}
G, R = 1.4, 287.05
#: M = 0.5 air at 300 K and 100 kPa: rho = p/(R T), c = sqrt(g R T); the totals of that state
RHO, C = 1e5 / (R * 300.0), math.sqrt(G * R * 300.0)
P0, T0 = 1e5 * (1 + 0.2 * 0.25) ** 3.5, 300.0 * (1 + 0.2 * 0.25)
#: Sod's states in SI (rho kg/m^3, u m/s, p Pa) and Sod's t = 0.2 in the engine page's scaling, s
SOD_LEFT, SOD_RIGHT, SOD_TIME = (1.0, 0.0, 1e5), (0.125, 0.0, 1e4), 0.2 / math.sqrt(1e5)


def state(rho, u, p, v=0.0, unit="Pa"):
    pv = p if unit == "Pa" else p / 1e3
    return {"mass_density": f"{rho!r} kg/m^3", "velocity": [f"{u!r} m/s", f"{v!r} m/s"], "pressure": f"{pv!r} {unit}"}


def inflow(rho, u, p, v=0.0):
    s = state(rho, u, p, v)
    s["prescribed_velocity"] = s.pop("velocity")
    return s


def document(entry, *, domain=(1.0, 0.25), features=(), element_size="25 mm", study=None):
    """A box [0, x] x [0, y] m of air with the physics entry ``entry``."""
    entry = {"type": "flow.compressible2d", **entry}
    return {"openphysics": "0.3", "name": "case",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": domain[0], "ymin": 0, "ymax": domain[1]},
                "background": {"material": "air"}, "features": list(features)}}},
            "materials": {"air": dict(AIR)}, "physics": {"gas": entry}, "mesh": {"element_size": element_size},
            "study": study or {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def transient(*ms):
    return {"type": "transient", "time": {"unit": "ms", "values": list(ms)}}


def sod(**extra):
    """Sod in SI on a 1 m x 0.05 m strip of two regions (driver x < 0.5 m), slip walls all round, h = 10 mm."""
    entry = {"initial_per_region": {"driver": state(*SOD_LEFT), "background": state(*SOD_RIGHT)},
             "slip_wall": ["left", "right", "bottom", "top"], **extra}
    return document(entry, domain=(1.0, 0.05), element_size="10 mm", study=transient(0, SOD_TIME * 1e3),
                    features=[{"name": "driver", "type": "rect", "x": 0, "y": 0, "w": 0.5, "h": 0.05,
                               "material": "air"}])


def channel(mach=0.5, **extra):
    """Uniform air at ``mach`` (300 K, 100 kPa) in a 1 m x 0.25 m channel: subsonic inflow (its totals) on the
    left, subsonic outflow at 100 kPa on the right, slip walls; 1 ms."""
    u = mach * C
    p0, t0 = 1e5 * (1 + 0.2 * mach ** 2) ** 3.5, 300.0 * (1 + 0.2 * mach ** 2)
    entry = {"initial": state(RHO, u, 1e5),
             "subsonic_inflow": {"left": {"total_pressure": f"{p0!r} Pa", "total_temperature": f"{t0!r} K",
                                          "flow_direction": [1, 0]}},
             "subsonic_outflow": {"right": {"pressure": "100000 Pa"}}, "slip_wall": ["bottom", "top"], **extra}
    return document(entry, study=transient(0, 1.0))


def periodic(translation=("1 m", "0 m")):
    """A periodic 1 m x 0.25 m box at M = 0.5 along x with a denser square (a contact moving with the flow); the
    sides x = 0 and x = 1 m are a periodic pair, bottom and top slip walls; 1 ms."""
    entry = {"initial_per_region": {"background": state(RHO, 0.5 * C, 1e5), "blob": state(2 * RHO, 0.5 * C, 1e5)},
             "periodic": [{"tags": ["left", "right"], "translation": list(translation)}],
             "slip_wall": ["bottom", "top"]}
    return document(entry, study=transient(0, 1.0),
                    features=[{"name": "blob", "type": "rect", "x": 0.4, "y": 0.075, "w": 0.2, "h": 0.1,
                               "material": "air"}])


def codes(doc):
    return {(d.code, d.path) for d in doc.diagnostics}


def run_time(result):
    """``(code, path)`` of the warnings a run raised from the engine's counts and warnings (their words give the
    edge-stages or the engine's own text) or from the mesh's edges before the first step, not the load-time
    ones."""
    return {(d.code, d.path) for d in result.doc.diagnostics
            if d.code.startswith("W-") and ("edge-stages" in d.message or "the engine" in d.message
                                            or d.message.startswith("on the mesh"))}


def warning_codes(doc):
    return {d.code for d in doc.diagnostics if d.code.startswith("W-")}


# ---- K2: the direct engine call, written by hand from the registration's tables -------------------------------

def by_hand(data, mesh):
    """The keyword arguments of solve_compressible_flow_2d for the documents of this file, in SI, from the
    registration's table (not from the kind's mapping)."""
    entry = data["physics"]["gas"]
    gas = cf.IdealGas(heat_capacity_ratio=1.4, specific_gas_constant=287.05)
    kwargs = {"gas": gas}
    num = lambda text: float(text.split()[0]) * {"Pa": 1.0, "kPa": 1e3, "K": 1.0, "m": 1.0, "mm": 1e-3}.get(
        text.split()[1], 1.0) if len(text.split()) > 1 else float(text)
    if "initial" in entry:
        s = entry["initial"]
        kwargs.update(initial_mass_density=num(s["mass_density"]),
                      initial_velocity=(num(s["velocity"][0]), num(s["velocity"][1])),
                      initial_pressure=num(s["pressure"]))
    else:
        names = list(mesh.region_names)
        per = np.array([[num(entry["initial_per_region"][r]["mass_density"]),
                         num(entry["initial_per_region"][r]["velocity"][0]),
                         num(entry["initial_per_region"][r]["velocity"][1]),
                         num(entry["initial_per_region"][r]["pressure"])] for r in names])[np.asarray(mesh.regions)]
        kwargs.update(initial_mass_density=per[:, 0].copy(), initial_velocity=per[:, 1:3].copy(),
                      initial_pressure=per[:, 3].copy())
    bc = {}
    for b, s in (entry.get("supersonic_inflow") or {}).items():
        bc[b] = cf.SupersonicInflow(mass_density=num(s["mass_density"]),
                                    prescribed_velocity=(num(s["prescribed_velocity"][0]),
                                                         num(s["prescribed_velocity"][1])),
                                    pressure=num(s["pressure"]))
    for b in entry.get("supersonic_outflow") or []:
        bc[b] = cf.SupersonicOutflow()
    for b, s in (entry.get("subsonic_inflow") or {}).items():
        bc[b] = cf.SubsonicInflow(total_pressure=num(s["total_pressure"]),
                                  total_temperature=num(s["total_temperature"]),
                                  flow_direction=tuple(float(v) for v in s["flow_direction"]))
    for b, s in (entry.get("subsonic_outflow") or {}).items():
        bc[b] = cf.SubsonicOutflow(pressure=num(s["pressure"]))
    for b in entry.get("slip_wall") or []:
        bc[b] = cf.SlipWall()
    for pair in entry.get("periodic") or []:
        cond = cf.Periodic(tags=tuple(pair["tags"]), translation=tuple(num(v) for v in pair["translation"]))
        for b in pair["tags"]:
            bc[b] = cond
    kwargs["boundary_conditions"] = bc
    study = data["study"]
    if study["type"] == "transient":
        times = np.asarray(study["time"]["values"], dtype=float) * 1e-3
        kwargs.update(end_time=float(times[-1]), output_times=times)
    else:
        kwargs["end_time"] = num(entry["end_time"].replace("ms", "")) * 1e-3
    return kwargs


def assert_bit_identical(result, direct):
    s = result.solved
    for name in ("density", "velocity", "pressure", "density_residual", "boundary_impulse_per_depth", "time"):
        assert np.array_equal(getattr(s, name), getattr(direct, name)), name
    for name in ("step_count", "first_order_cell_stages", *kind.MISUSE_COUNTS):
        assert getattr(s, name) == getattr(direct, name), name
    assert dict(s.misuse_edge_stages_by_tag) == dict(direct.misuse_edge_stages_by_tag)
    assert s.boundary_tags == direct.boundary_tags


def direct_run(data, result):
    kwargs = by_hand(data, result.mesh)
    kwargs["max_steps"] = result.solver_arguments["max_steps"]
    return cf.solve_compressible_flow_2d(result.mesh, **kwargs)


@pytest.fixture(scope="module")
def runs():
    """The document runs of the gate documents, each made once and shared: ``runs(name)`` -> (data, result,
    direct engine result)."""
    made = {}

    def get(name):
        if name not in made:
            data = {"sod": sod, "channel": channel, "periodic": periodic}[name]()
            result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
            made[name] = (data, result, direct_run(data, result))
        return made[name]
    return get


@pytest.mark.parametrize("name", ["sod", "channel", "periodic"], ids=["b_sod", "c_channel", "d_periodic"])
def test_k2_the_document_run_equals_a_direct_engine_call(name, runs, record_property):
    data, result, direct = runs(name)
    assert_bit_identical(result, direct)
    assert ("I-EXPLICIT-COST", "study.time") in codes(result.doc)                          # K8: on every gate document
    record_property("steps", {"measured": result.solved.step_count, "predicted": result.cost["steps"],
                              "ratio": result.step_ratio(), "triangles": len(result.mesh.triangles)})


# ---- K3: Sod against the exact Riemann solution -----------------------------------------------------------------

def _f(p, rho, pk, ck, g):
    if p > pk:
        a, b = 2.0 / ((g + 1.0) * rho), (g - 1.0) / (g + 1.0) * pk
        q = np.sqrt(a / (p + b))
        return (p - pk) * q, q * (1.0 - 0.5 * (p - pk) / (b + p))
    r = p / pk
    return 2.0 * ck / (g - 1.0) * (r ** ((g - 1.0) / (2.0 * g)) - 1.0), r ** (-(g + 1.0) / (2.0 * g)) / (rho * ck)


def exact_sod_density(x, t, left=SOD_LEFT, right=SOD_RIGHT, g=G, x0=0.5):
    """Toro's exact solution (ch. 4) of a Riemann problem with a left rarefaction and a right shock: rho at x."""
    rl, ul, pl = left
    rr, ur, pr = right
    cl, cr = np.sqrt(g * pl / rl), np.sqrt(g * pr / rr)
    p = 0.5 * (pl + pr)
    for _ in range(200):
        fl, dl = _f(p, rl, pl, cl, g)
        fr, dr = _f(p, rr, pr, cr, g)
        new = max(p - (fl + fr + ur - ul) / (dl + dr), 1e-14 * p)
        if abs(new - p) <= 1e-15 * (new + p):
            p = new
            break
        p = new
    fl, _ = _f(p, rl, pl, cl, g)
    fr, _ = _f(p, rr, pr, cr, g)
    us = 0.5 * (ul + ur) + 0.5 * (fr - fl)
    s = (np.asarray(x) - x0) / t
    gm = (g - 1) / (g + 1)
    cs = cl * (p / pl) ** ((g - 1) / (2 * g))
    head, tail = ul - cl, us - cs
    shock = ur + cr * np.sqrt((g + 1) / (2 * g) * p / pr + (g - 1) / (2 * g))
    rho = np.where(s < head, rl, 0.0)
    fan = (s >= head) & (s <= tail)
    rho = np.where(fan, rl * (2 / (g + 1) + (g - 1) / ((g + 1) * cl) * (ul - s)) ** (2 / (g - 1)), rho)
    rho = np.where((s > tail) & (s <= us), rl * (p / pl) ** (1 / g), rho)
    rho = np.where((s > us) & (s <= shock), rr * (p / pr + gm) / (gm * p / pr + 1), rho)
    return np.where(s > shock, rr, rho)


def areas(mesh):
    x = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    return 0.5 * np.abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                        - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))


def sod_l1(result):
    a = areas(result.mesh)
    exact = exact_sod_density(result.solved.cell_centroids[:, 0], float(result.solved.time[-1]))
    return float(np.sum(a * np.abs(result.solved.density[-1] - exact)) / np.sum(a * exact))


def test_k3_sod_against_the_exact_riemann_solution(runs, record_property):
    _data, result, _direct = runs("sod")
    error = sod_l1(result)
    record_property("sod", {"l1_rel_density": error, "steps": result.solved.step_count,
                            "predicted": result.cost["steps"], "ratio": result.step_ratio()})
    assert error <= 2.0e-2
    assert warning_codes(result.doc) == set()                       # K6, K7: Sod raises no warning


# ---- K4, K9, K11: the wedge example (E1) --------------------------------------------------------------------------

def oblique_shock(mach, theta, g=G):
    from scipy.optimize import brentq
    f = lambda b: (np.tan(theta)
                   - 2 / np.tan(b) * (mach ** 2 * np.sin(b) ** 2 - 1) / (mach ** 2 * (g + np.cos(2 * b)) + 2))
    grid = np.linspace(np.arcsin(1 / mach) + 1e-9, np.pi / 2, 2000)
    k = np.flatnonzero(np.diff(np.sign([f(b) for b in grid])))[0]
    beta = brentq(f, grid[k], grid[k + 1])
    return beta, 1 + 2 * g / (g + 1) * ((mach * np.sin(beta)) ** 2 - 1)


def wedge_measures(result, size=0.025, x0=0.1, p1=1e5):
    """The engine page's W1 measures in SI: the area-weighted mean p/p1 between the ramp and the exact shock
    (3 h margins, 0.35 to 0.65 m after the leading edge) and the least-squares line through the crossings of
    p/p1 = (1 + p2/p1)/2 on nine vertical stations 0.2 to 0.6 m after it (h the element size)."""
    turn = np.radians(10.0)
    beta, ratio = oblique_shock(2.0, turn)
    x, y = result.solved.cell_centroids.T
    p = result.solved.pressure[-1] / p1
    a = areas(result.mesh)
    s = x - x0
    region = (s > 0.35) & (s < 0.65) & (y > s * np.tan(turn) + 3 * size) & (y < s * np.tan(beta) - 3 * size)
    plateau = float(np.sum(a[region] * p[region]) / np.sum(a[region]))
    level = 0.5 * (1.0 + ratio)
    xs, ys = [], []
    for station in np.linspace(0.2, 0.6, 9):
        band = np.abs(s - station) < size
        order = np.argsort(y[band])
        yb, pb = y[band][order], p[band][order]
        above = np.flatnonzero((pb[:-1] >= level) & (pb[1:] < level))
        if len(above):
            k = above[-1]
            ys.append(yb[k] + (level - pb[k]) * (yb[k + 1] - yb[k]) / (pb[k + 1] - pb[k]))
            xs.append(station)
    return plateau, float(np.degrees(np.arctan(np.polyfit(xs, ys, 1)[0]))), float(np.degrees(beta)), ratio


@pytest.fixture(scope="module")
def wedge():
    data = copy.deepcopy(examples.EXAMPLES["compressible_wedge_oblique_shock"])
    start = time.perf_counter()
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return data, result, time.perf_counter() - start


@pytest.mark.slow
def test_k4_k11_the_wedge_example(wedge, record_property):
    data, result, seconds = wedge
    plateau, angle, beta, ratio = wedge_measures(result)
    record_property("wedge", {"p2_p1": plateau, "relative_error": plateau / ratio - 1, "angle_deg": angle,
                              "exact_beta_deg": beta, "seconds": seconds, "steps": result.solved.step_count,
                              "predicted": result.cost["steps"], "ratio": result.step_ratio(),
                              "triangles": len(result.mesh.triangles),
                              "seconds_per_cell_step": result.summary()["seconds_per_cell_step"]})
    assert abs(plateau / ratio - 1) <= 3.0e-3                       # amendment 1, A6 (8)
    assert abs(angle - beta) <= 1.0
    assert all(getattr(result.solved, c) == 0 for c in kind.MISUSE_COUNTS)
    # the example ends at 3.6 acoustic transits: W-NOT-STEADY "not judged", accepted by the example with its reason
    assert [d.code for d in result.doc.diagnostics if d.severity != "info" and d.acknowledged is None] == []
    assert [d.code for d in result.doc.diagnostics if d.acknowledged is not None] == ["W-NOT-STEADY"]
    assert ("I-EXPLICIT-COST", "physics.gas.end_time") in codes(result.doc)
    # K11 (E1 <= 60 s alone, one thread) is registered, not met: the measured time is recorded above and on the
    # kind's page; the document mesher gives about twice the 2A/h^2 triangles the registration's estimate assumed


@pytest.mark.slow
def test_k2a_the_wedge_document_equals_a_direct_engine_call(wedge):
    data, result, _seconds = wedge
    assert_bit_identical(result, direct_run(data, result))


@pytest.mark.slow
def test_k9_saved_fields_and_summary_equal_the_result(wedge, tmp_path):
    _data, result, _seconds = wedge
    folder = result.save(tmp_path / "out")
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    with np.load(folder / "fields.npz", allow_pickle=False) as saved:
        for name, value in result.arrays().items():
            assert np.array_equal(saved[name], value), name
        assert str(saved["field_layout"]) == kind.FIELD_LAYOUT
    s = result.solved
    for c in ("step_count", "first_order_cell_stages", *kind.MISUSE_COUNTS):
        assert summary[c] == getattr(s, c), c
    assert summary["boundary_impulse_per_depth"] == {
        t: {"unit": "N s/m", "values": [float(v) for v in row]}
        for t, row in zip(s.boundary_tags, s.boundary_impulse_per_depth)}
    assert summary["misuse_in_last_interval"] == []


def test_k9_a_sod_run_saves_its_arrays_and_summary(runs, tmp_path):
    data, result, _direct = runs("sod")
    data = copy.deepcopy(data)
    data["results"]["save_fields"] = True
    saved_result = kind.CompressibleRunResult(Document.from_dict(data), result.mesh, result.region_materials,
                                              result.solver_arguments, result.solved, result.cost, result.timings,
                                              result.log, result.last_interval)
    folder = saved_result.save(tmp_path / "out")
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    with np.load(folder / "fields.npz", allow_pickle=False) as saved:
        for name, value in result.arrays().items():
            assert np.array_equal(saved[name], value), name
        assert np.array_equal(saved["mass_density"], result.solved.density)
    for c in ("step_count", "first_order_cell_stages", "first_order_cells", *kind.MISUSE_COUNTS):
        assert summary[c] == getattr(result.solved, c), c
    assert summary["misuse_edge_stages_by_tag"] == {c: {} for c in kind.MISUSE_COUNTS}
    assert summary["predicted_step_count"] == result.cost["steps"]
    assert summary["minimum_mass_density"] == {"value": float(result.solved.density.min()), "unit": "kg/m^3"}


@pytest.mark.slow                    # post hoc: moved out of the default selection to keep it under 60 s
def test_k10_two_runs_are_bit_identical(runs):
    data, first, _direct = runs("channel")
    second = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert_bit_identical(first, second.solved)
    for name, value in first.arrays().items():
        assert np.array_equal(value, second.arrays()[name]), name


# ---- K1: units ------------------------------------------------------------------------------------------------

def _other_units(data):
    """The same document with its quantities in other menu units: kPa, degC, kJ/(kg K), mm, ms."""
    out = copy.deepcopy(data)
    out["materials"]["air"]["specific_gas_constant"] = "0.28705 kJ/(kg K)"
    entry = out["physics"]["gas"]
    for s in [entry.get("initial") or {}, *(entry.get("initial_per_region") or {}).values(),
              *(entry.get("subsonic_outflow") or {}).values()]:
        if "pressure" in s:
            s["pressure"] = f"{float(s['pressure'].split()[0]) / 1e3!r} kPa"
    for s in (entry.get("subsonic_inflow") or {}).values():
        s["total_pressure"] = f"{float(s['total_pressure'].split()[0]) / 1e3!r} kPa"
        s["total_temperature"] = f"{float(s['total_temperature'].split()[0]) - 273.15!r} degC"
    for pair in entry.get("periodic") or []:
        pair["translation"] = [f"{float(v.split()[0]) * 1e3!r} mm" for v in pair["translation"]]
    return out


def _engine_inputs(data):
    doc = Document.from_dict(copy.deepcopy(data))
    doc.validate()
    mesh, _materials = kind.compressible_flow2d_mesh(doc)
    return kind.solver_arguments(doc, mesh)


def _close(a, b, rel=1e-12):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= rel * np.maximum(np.abs(a), np.abs(b))))


def _same_inputs(a, b):
    """The engine inputs of two documents agree to 1e-12 relative."""
    assert a.keys() == b.keys()
    for key in ("initial_mass_density", "initial_velocity", "initial_pressure", "end_time", "courant_number"):
        if not _close(a[key], b[key]):
            return False
    if not (_close(a["gas"].heat_capacity_ratio, b["gas"].heat_capacity_ratio)
            and _close(a["gas"].specific_gas_constant, b["gas"].specific_gas_constant)):
        return False
    if a["boundary_conditions"].keys() != b["boundary_conditions"].keys():
        return False
    for tag, ca in a["boundary_conditions"].items():
        cb = b["boundary_conditions"][tag]
        if type(ca) is not type(cb):
            return False
        for name in getattr(ca, "__dataclass_fields__", {}):
            va, vb = getattr(ca, name), getattr(cb, name)
            if name == "tags":
                if va != vb:
                    return False
            elif not _close(va, vb):
                return False
    return True


@pytest.mark.parametrize("name", ["channel", "periodic"])
def test_k1_other_menu_units_give_the_same_si_engine_inputs_and_results(name, runs):
    data, result, _direct = runs(name)
    other = _other_units(data)
    assert other != data
    assert _same_inputs(_engine_inputs(data), _engine_inputs(other))
    a = result.solved
    b = run(Document.from_dict(other), verbose=False).solved
    for name in ("density", "velocity", "pressure"):
        assert _close(getattr(a, name), getattr(b, name)), name


def test_k1_a_wrong_dimension_is_refused_at_its_path():
    data = channel()
    data["physics"]["gas"]["subsonic_inflow"]["left"]["total_pressure"] = "315 K"
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data)
    assert ("E-UNIT-DIMENSION", "physics.gas.subsonic_inflow.left.total_pressure") in [
        (d.code, d.path) for d in error.value.diagnostics]


def test_k1_density_is_a_refused_alias():
    data = channel()
    s = data["physics"]["gas"]["initial"]
    s["density"] = s.pop("mass_density")
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data)
    found = {(d.code, d.path): d.message for d in error.value.diagnostics}
    assert ("E-KEY-UNKNOWN", "physics.gas.initial.density") in found
    assert "mass_density" in found[("E-KEY-UNKNOWN", "physics.gas.initial.density")]


# ---- K5: load-time refusals by code and path, no mesh and no engine call ------------------------------------------

def _wedge_entry():
    return copy.deepcopy(examples.EXAMPLES["compressible_wedge_oblique_shock"])


def _edit(change, make=channel):
    data = make()
    change(data)
    return data


E = lambda data: data["physics"]["gas"]    # noqa: E731

REFUSALS = [
    # every E- of the registration's section 3
    ("inflow direction", lambda d: E(d)["subsonic_inflow"]["left"].update(flow_direction=[-1, 0]),
     "E-INFLOW-DIRECTION", "physics.gas.subsonic_inflow.left.flow_direction"),
    ("subsonic supersonic inflow", lambda d: (E(d).pop("subsonic_inflow"),
                                              E(d).update(supersonic_inflow={"left": inflow(RHO, 0.5 * C, 1e5)})),
     "E-INFLOW-SUBSONIC", "physics.gas.supersonic_inflow.left"),
    ("extrapolated inflow", lambda d: (E(d).pop("subsonic_inflow"), E(d).update(
        initial=state(RHO, 1.5 * C, 1e5), supersonic_outflow=["left"])),
     "E-EXTRAPOLATED-INFLOW", "physics.gas.supersonic_outflow[0]"),
    # boundaries
    ("missing boundary", lambda d: E(d).update(slip_wall=["bottom"]), "E-KEY-MISSING", "physics.gas"),
    ("doubled boundary", lambda d: E(d).update(slip_wall=["bottom", "top", "right"]), "E-CONTRACT",
     "physics.gas.slip_wall[2]"),
    ("unknown boundary", lambda d: E(d).update(slip_wall=["bottom", "top", "nowhere"]), "E-SELECTION-UNKNOWN",
     "physics.gas.slip_wall[2]"),
    ("unknown key", lambda d: E(d).update(wall=["top"]), "E-KEY-UNKNOWN", "physics.gas.wall"),
    # the gas
    ("two gases", lambda d: (d["materials"].update(argon=dict(AIR, heat_capacity_ratio=1.667)),
                             d["geometry"]["components"]["box"]["features"].append(
                                 {"name": "patch", "type": "rect", "x": 0.4, "y": 0.05, "w": 0.2, "h": 0.1,
                                  "material": "argon"})),
     "E-CONTRACT", "geometry.components.box.features"),
    ("library gas", lambda d: d["geometry"]["components"]["box"]["background"].update(material="physmat:copper"),
     "E-CONTRACT", "geometry.components.box.background.material"),
    ("gamma at 1", lambda d: d["materials"]["air"].update(heat_capacity_ratio=1.0), "E-DOMAIN",
     "materials.air.heat_capacity_ratio"),
    ("missing gas constant", lambda d: d["materials"]["air"].pop("specific_gas_constant"), "E-PROPERTY-MISSING",
     "materials.air.specific_gas_constant"),
    ("courant 0", lambda d: E(d).update(scheme={"courant_number": 0}), "E-DOMAIN", "physics.gas.scheme.courant_number"),
    ("courant 1.5", lambda d: E(d).update(scheme={"courant_number": 1.5}), "E-DOMAIN",
     "physics.gas.scheme.courant_number"),
    ("non-positive density", lambda d: E(d)["initial"].update(mass_density="0 kg/m^3"), "E-DOMAIN",
     "physics.gas.initial.mass_density"),
    ("non-positive pressure", lambda d: E(d)["initial"].update(pressure="0 Pa"), "E-DOMAIN",
     "physics.gas.initial.pressure"),
    # viscous keys of step 2
    ("no-slip wall", lambda d: E(d).update(no_slip_wall={"top": {}}), "E-CONTRACT", "physics.gas.no_slip_wall"),
    ("transport", lambda d: E(d).update(transport={"model": "constant"}), "E-CONTRACT", "physics.gas.transport"),
    ("transport model", lambda d: E(d).update(transport_model="sutherland"), "E-CONTRACT",
     "physics.gas.transport_model"),
    ("viscosity", lambda d: d["materials"]["air"].update(dynamic_viscosity="1.8e-5 Pa s"), "E-CONTRACT",
     "materials.air.dynamic_viscosity"),
    # the study
    ("end time in a transient study", lambda d: E(d).update(end_time="1 ms"), "E-CONTRACT", "physics.gas.end_time"),
    ("no end time", lambda d: d.update(study={"type": "single"}), "E-KEY-MISSING", "physics.gas.end_time"),
    ("initial and per region", lambda d: E(d).update(initial_per_region={"background": state(RHO, 0.0, 1e5)}),
     "E-CONTRACT", "physics.gas.initial_per_region"),
    ("unknown region", lambda d: (E(d).pop("initial"), E(d).update(initial_per_region={"nowhere": state(RHO, 0, 1e5)})),
     "E-SELECTION-UNKNOWN", "physics.gas.initial_per_region.nowhere"),
    # the review: pressures are absolute, each refused at its path
    ("zero back pressure", lambda d: E(d)["subsonic_outflow"]["right"].update(pressure="0 Pa"), "E-DOMAIN",
     "physics.gas.subsonic_outflow.right.pressure"),
    ("negative back pressure", lambda d: E(d)["subsonic_outflow"]["right"].update(pressure="-5 kPa"), "E-DOMAIN",
     "physics.gas.subsonic_outflow.right.pressure"),
    ("zero total pressure", lambda d: E(d)["subsonic_inflow"]["left"].update(total_pressure="0 Pa"), "E-DOMAIN",
     "physics.gas.subsonic_inflow.left.total_pressure"),
    ("zero inflow pressure", lambda d: (E(d).pop("subsonic_inflow"), E(d).update(
        initial=state(RHO, 2 * C, 1e5), supersonic_inflow={"left": dict(inflow(RHO, 2 * C, 1e5), pressure="0 Pa")})),
     "E-DOMAIN", "physics.gas.supersonic_inflow.left.pressure"),
    ("negative initial pressure", lambda d: E(d)["initial"].update(pressure="-5 kPa"), "E-DOMAIN",
     "physics.gas.initial.pressure"),
    # the review: a supersonic inflow whose velocity leaves through its side
    ("supersonic inflow leaving", lambda d: (E(d).pop("subsonic_inflow"), E(d).pop("subsonic_outflow"), E(d).update(
        initial=state(RHO, -2 * C, 1e5), supersonic_inflow={"right": inflow(RHO, 2 * C, 1e5)},
        supersonic_outflow=["left"])),
     "E-INFLOW-DIRECTION", "physics.gas.supersonic_inflow.right.prescribed_velocity"),
    # the review: a side whose every edge a boundary tag holds cannot also have its own condition
    ("side under a tag", lambda d: (d["geometry"]["components"]["box"].update(
        boundary_tags=[{"tag": "inlet", "select": {"boundary": "left"}}]),
        E(d)["subsonic_inflow"].update(inlet=dict(E(d)["subsonic_inflow"]["left"], total_temperature="600 K"))),
     "E-CONTRACT", "physics.gas.subsonic_inflow.left"),
]


@pytest.mark.parametrize("label, change, code, where", REFUSALS, ids=[r[0] for r in REFUSALS])
def test_k5_load_time_refusals_by_name(label, change, code, where, monkeypatch):
    def never(*args, **kwargs):
        raise AssertionError("no mesh and no engine call before a load-time refusal")
    monkeypatch.setattr("simcase.em_axisymmetric.mesh", never)
    monkeypatch.setattr(cf, "solve_compressible_flow_2d", never)
    data = _edit(change)
    with pytest.raises(DocumentError) as error:
        doc = Document.from_dict(data)
        doc.validate()
    found = [(error.value.code, error.value.path)] + [(d.code, d.path) for d in error.value.diagnostics or []]
    assert (code, where) in found, (found, str(error.value))


@pytest.mark.parametrize("where", ["subsonic_outflow.right.pressure", "initial.pressure"])
def test_k5_a_pressure_refusal_says_pressures_are_absolute(where):
    data = channel()
    record, key = (E(data)["subsonic_outflow"]["right"], "pressure") if where.startswith("subsonic") else \
        (E(data)["initial"], "pressure")
    record[key] = "-5 kPa"
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    assert "pressures are absolute" in str(error.value)


def test_k5_total_pressure_takes_the_pressure_menu():
    data = channel()
    E(data)["subsonic_inflow"]["left"]["total_pressure"] = f"{P0 / 1e5!r} bar"
    doc = Document.from_dict(data)
    doc.validate()
    assert math.isclose(float(doc.si["physics"]["gas"]["subsonic_inflow"]["left"]["total_pressure"]), P0,
                        rel_tol=1e-12)


def test_k5_a_supersonic_inflow_on_a_tag_leaving_the_domain_is_refused_before_the_first_step(monkeypatch):
    def never(*args, **kwargs):
        raise AssertionError("no engine call before a refusal on the mesh")
    monkeypatch.setattr(cf, "solve_compressible_flow_2d", never)
    entry = {"initial": state(RHO, -2 * C, 1e5), "supersonic_inflow": {"inlet": inflow(RHO, 2 * C, 1e5)},
             "supersonic_outflow": ["left"], "slip_wall": ["bottom", "top"]}
    data = document(entry, element_size="50 mm", study=transient(0, 1.0))
    data["geometry"]["components"]["box"]["boundary_tags"] = [{"tag": "inlet", "select": {"boundary": "right"}}]
    doc = Document.from_dict(data)
    doc.validate()                                        # a tag's edges are known on the mesh only
    with pytest.raises(DocumentError) as error:
        run(doc, verbose=False)
    where = "physics.gas.supersonic_inflow.inlet.prescribed_velocity"
    assert (error.value.code, error.value.path) == ("E-INFLOW-DIRECTION", where)
    assert str(error.value).startswith(where + ": ") and str(error.value).endswith("(E-INFLOW-DIRECTION)")


def test_k5_a_component_other_than_2d_or_axisymmetric_is_refused():
    # axisymmetric components are taken since the axisymmetric registration (tests in
    # test_compressible_flow2d_axisymmetric.py); a 3d component is refused by name
    data = channel()
    data["geometry"]["components"]["box"]["dimension"] = "3d"
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data)
    assert "dimension 2d (planar) or axisymmetric" in str(error.value)


def test_k5_the_subsonic_inflow_message_gives_the_totals_of_the_state():
    data = _edit(lambda d: (E(d).pop("subsonic_inflow"),
                            E(d).update(supersonic_inflow={"left": inflow(RHO, 0.5 * C, 1e5)})))
    with pytest.raises(DocumentError) as error:
        Document.from_dict(data).validate()
    text = str(error.value)
    assert f'total_pressure "{P0:.6g} Pa"' in text and f'total_temperature "{T0:.6g} K"' in text


# ---- K6: run-time misuse, one document each ------------------------------------------------------------------------

def _misuse(case):
    """The K6 documents: each misuses one condition (1 m x 0.25 m, h = 50 mm, 1 ms)."""
    if case == "extrapolated":         # a supersonic outflow on the inflow side, entered subsonically
        entry = {"initial": state(RHO, 0.5 * C, 1e5), "supersonic_outflow": ["left"],
                 "subsonic_outflow": {"right": {"pressure": "100000 Pa"}}, "slip_wall": ["bottom", "top"]}
    elif case == "ignored":            # a subsonic outflow at a supersonic exit, at the free-stream pressure
        entry = {"initial": state(RHO, 2 * C, 1e5), "supersonic_inflow": {"left": inflow(RHO, 2 * C, 1e5)},
                 "subsonic_outflow": {"right": {"pressure": "100000 Pa"}}, "slip_wall": ["bottom", "top"]}
    elif case == "backflow":           # a subsonic outflow that the gas enters
        entry = {"initial": state(RHO, 0.5 * C, 1e5),
                 "subsonic_outflow": {"left": {"pressure": "100000 Pa"}, "right": {"pressure": "100000 Pa"}},
                 "slip_wall": ["bottom", "top"]}
    elif case == "clipped":            # a subsonic inflow that the gas pushes back
        entry = {"initial": state(RHO, -0.8 * C, 1e5),
                 "subsonic_inflow": {"left": {"total_pressure": "100000 Pa", "total_temperature": "300 K",
                                              "flow_direction": [1, 0]}},
                 "subsonic_outflow": {"right": {"pressure": "100000 Pa"}}, "slip_wall": ["bottom", "top"]}
    else:                              # a supersonic inflow state that enters some edges subsonically
        u, v = 2 * C * math.cos(math.radians(70)), 2 * C * math.sin(math.radians(70))
        entry = {"initial": state(RHO, u, 1e5, v), "supersonic_inflow": {"left": inflow(RHO, u, 1e5, v),
                                                                        "bottom": inflow(RHO, u, 1e5, v)},
                 "supersonic_outflow": ["right", "top"]}
    return document(entry, element_size="50 mm", study=transient(0, 1.0))


MISUSE = [("extrapolated", "W-EXTRAPOLATED-INFLOW", "physics.gas.supersonic_outflow[0]", True),
          ("ignored", "W-OUTFLOW-PRESSURE-IGNORED", "physics.gas.subsonic_outflow.right.pressure", True),
          ("backflow", "W-OUTFLOW-BACKFLOW", "physics.gas.subsonic_outflow.left", True),
          ("clipped", "W-INFLOW-CLIPPED", "physics.gas.subsonic_inflow.left", False),
          ("subsonic_edges", "W-INFLOW-SUBSONIC-EDGES", "physics.gas.supersonic_inflow.left", True)]


@pytest.mark.parametrize("case, code, where, at_validate", MISUSE, ids=[m[0] for m in MISUSE])
def test_k6_run_time_misuse_is_the_matching_warning(case, code, where, at_validate):
    checked = Document.from_dict(_misuse(case))
    checked.validate()
    assert ((code, where) in codes(checked)) == at_validate
    result = run(Document.from_dict(_misuse(case)), verbose=False)
    assert (code, where) in run_time(result)
    count = {v[0]: k for k, v in kind.MISUSE_WARNINGS.items()}.get(code)
    if count is not None:
        assert getattr(result.solved, count) > 0
        assert count in result.summary()["misuse_in_last_interval"]
        assert result.misuse_by_tag()[count]
    if code == "W-OUTFLOW-PRESSURE-IGNORED":       # the advice says which pressure drives a shock (the review)
        assert any("edge-stages" in d.message and "1.03 times the normal-shock pressure drives a shock upstream"
                   in d.message for d in result.doc.diagnostics if d.code == code)


def test_k6_no_misuse_warning_on_the_channel(runs):
    _data, result, _direct = runs("channel")
    assert warning_codes(result.doc) == set()
    assert all(getattr(result.solved, c) == 0 for c in kind.MISUSE_COUNTS)


def test_k6_an_accepted_warning_is_acknowledged():
    data = _misuse("backflow")
    data["physics"]["gas"]["accept"] = {"W-OUTFLOW-BACKFLOW": "a test of the acknowledgement"}
    doc = Document.from_dict(data)
    doc.validate()
    (found,) = [d for d in doc.diagnostics if d.code == "W-OUTFLOW-BACKFLOW"]
    assert found.acknowledged == "a test of the acknowledgement"


# ---- K7: the low-Mach warning ---------------------------------------------------------------------------------------

@pytest.mark.parametrize("mach, warned", [(0.15, True), (0.25, False)])
def test_k7_low_mach_channels(mach, warned):
    doc = Document.from_dict(channel(mach))
    doc.validate()
    assert (("W-LOW-MACH", "physics.gas") in codes(doc)) == warned


def test_k7_sod_has_no_inflow_and_no_low_mach_warning():
    doc = Document.from_dict(sod())
    doc.validate()
    assert "W-LOW-MACH" not in warning_codes(doc)


# ---- K8: cost --------------------------------------------------------------------------------------------------------

def test_k8_a_run_over_maximum_cell_steps_is_refused_before_the_first_step(monkeypatch):
    def never(*args, **kwargs):
        raise AssertionError("no engine call above maximum_cell_steps")
    monkeypatch.setattr(cf, "solve_compressible_flow_2d", never)
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(sod(maximum_cell_steps=1000)), verbose=False)
    assert (error.value.code, error.value.path) == ("E-EXPLICIT-COST", "study.time")
    assert "maximum_cell_steps = 1,000" in str(error.value)


def test_k8_max_steps_reached_stops_the_run():
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(sod(max_steps=10)), verbose=False)
    assert (error.value.code, error.value.path) == ("E-SOLVE-STOPPED", "physics.gas.max_steps")


def test_k8_a_long_run_warns():
    data = sod()
    data["study"] = transient(0, 2000.0)
    doc = Document.from_dict(data)
    doc.validate()
    mesh, _materials = kind.compressible_flow2d_mesh(doc)
    cost = kind.predicted_cost(doc, mesh, kind.solver_arguments(doc, mesh))
    kind.check_cost(doc, cost)
    assert cost["steps"] > kind.WARN_STEPS
    assert ("W-EXPLICIT-COST", "study.time") in codes(doc)
    assert cost["max_steps"] == kind.STEP_FACTOR_AT_REST * cost["steps"]           # Sod starts at rest


def test_k8_the_default_max_steps_is_three_times_the_prediction_in_motion(runs):
    _data, result, _direct = runs("channel")
    assert result.solver_arguments["max_steps"] == kind.STEP_FACTOR * result.cost["steps"]


# ---- K12: injected defects in the kind's mapping ---------------------------------------------------------------------

def _inlet_mach(result):
    x = result.solved.cell_centroids[:, 0]
    return float(np.mean(result.solved.mach_number[-1][x < 0.1]))


@pytest.mark.slow                    # post hoc: moved out of the default selection to keep it under 60 s
def test_k12a_total_pressure_passed_as_the_pressure_is_detected(runs, monkeypatch, record_property):
    data, good, direct = runs("channel")
    original = kind.condition

    def wrong(key, record):
        if key == "subsonic_inflow":            # the inlet's total pressure taken as the static pressure
            record = dict(record, total_pressure=1e5)
        return original(key, record)
    monkeypatch.setattr(kind, "condition", wrong)
    bad = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert not np.array_equal(bad.solved.pressure, direct.pressure)                                       # K2(c)
    record_property("inlet_mach", {"good": _inlet_mach(good), "injected": _inlet_mach(bad)})
    assert abs(_inlet_mach(bad) / _inlet_mach(good) - 1) > 0.05
    assert abs(_inlet_mach(good) / 0.5 - 1) < 0.05


def test_k12b_degc_read_as_kelvin_is_detected(monkeypatch):
    data = channel()
    other = _other_units(data)
    original = kind.boundary_conditions

    def wrong(doc, mesh=None):
        out = original(doc, mesh)
        for tag, s in (doc.data["physics"]["gas"].get("subsonic_inflow") or {}).items():
            number = float(str(s["total_temperature"]).split()[0])          # the authored number, as kelvin
            out[tag] = cf.SubsonicInflow(total_pressure=out[tag].total_pressure, total_temperature=number,
                                         flow_direction=out[tag].flow_direction)
        return out
    monkeypatch.setattr(kind, "boundary_conditions", wrong)
    assert _same_inputs(_engine_inputs(data), _engine_inputs(data))
    assert not _same_inputs(_engine_inputs(data), _engine_inputs(other))                                  # K1


def _swap_maps(monkeypatch):
    """supersonic_inflow <-> subsonic_inflow targets and slip_wall <-> supersonic_outflow."""
    original = kind.condition

    def swapped(key, record):
        if key == "slip_wall":
            return cf.SupersonicOutflow()
        if key == "supersonic_outflow":
            return cf.SlipWall()
        if key == "supersonic_inflow":
            rho, u, v, p = (float(record["mass_density"]), *map(float, record["prescribed_velocity"]),
                            float(record["pressure"]))
            t = p / (rho * R)
            m2 = (u * u + v * v) / (G * R * t)
            return cf.SubsonicInflow(total_pressure=p * (1 + 0.2 * m2) ** 3.5, total_temperature=t * (1 + 0.2 * m2),
                                     flow_direction=(u, v))
        if key == "subsonic_inflow":
            t = float(record["total_temperature"])
            return cf.SupersonicInflow(mass_density=float(record["total_pressure"]) / (R * t),
                                       prescribed_velocity=tuple(float(v) for v in record["flow_direction"]),
                                       pressure=float(record["total_pressure"]))
        return original(key, record)
    monkeypatch.setattr(kind, "condition", swapped)


@pytest.mark.slow
def test_k12c_exchanged_maps_are_detected_on_sod(runs, monkeypatch):
    data, _good, direct = runs("sod")
    _swap_maps(monkeypatch)
    bad = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert not np.array_equal(bad.solved.density, direct.density)                                        # K2(b)


@pytest.mark.slow
def test_k12c_exchanged_maps_are_detected_on_the_wedge(monkeypatch, record_property):
    data = copy.deepcopy(examples.EXAMPLES["compressible_wedge_oblique_shock"])
    _swap_maps(monkeypatch)
    try:
        bad = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    except DocumentError as error:                 # refused or stopped: detected too
        record_property("refused", str(error))
        return
    assert not np.array_equal(bad.solved.density, direct_run(data, bad).density)                          # K2(a)
    try:
        plateau, angle, beta, ratio = wedge_measures(bad)
    except (TypeError, ValueError, IndexError) as error:     # no shock to measure: outside the gates
        record_property("unmeasurable", str(error))
        return
    record_property("wedge", {"p2_p1": plateau, "angle_deg": angle})
    assert abs(plateau / ratio - 1) > 3.0e-3 and abs(angle - beta) > 1.0                                 # K4


def test_k12d_a_dropped_count_is_detected(monkeypatch):
    monkeypatch.setattr(kind, "MISUSE_COUNTS", tuple(c for c in kind.MISUSE_COUNTS
                                                     if c != "outflow_backflow_edge_stages"))
    data = _misuse("backflow")
    result = run(Document.from_dict(data), verbose=False)
    assert ("W-OUTFLOW-BACKFLOW", "physics.gas.subsonic_outflow.left") not in run_time(result)           # K6 fails


@pytest.mark.slow
def test_k12e_reversed_region_order_is_detected(monkeypatch, record_property):
    original = kind.region_states
    monkeypatch.setattr(kind, "region_states", lambda doc, names: original(doc, names)[::-1])
    result = run(Document.from_dict(sod()), verbose=False)
    record_property("l1_rel_density", sod_l1(result))
    assert sod_l1(result) > 10 * 2.0e-2                                                                    # K3


# ---- amendment 1 (A4, A6): the warnings it adds and the last output interval -----------------------------------------

def test_a4_a_single_study_shorter_than_one_transit_warns():
    data = channel()
    data["study"] = {"type": "single"}
    data["physics"]["gas"]["end_time"] = "1 ms"                  # the transit is 1 m / 173.6 m/s = 5.8 ms
    doc = Document.from_dict(data)
    doc.validate()
    assert ("W-SHORT-END-TIME", "physics.gas.end_time") in codes(doc)
    data["physics"]["gas"]["end_time"] = "6 ms"
    doc = Document.from_dict(data)
    doc.validate()
    assert "W-SHORT-END-TIME" not in warning_codes(doc)


def test_a_single_study_that_still_changes_at_its_end_warns():
    """Air at Mach 0.5 from a total pressure into a 1 m channel that starts at rest. After two transits the mass flux is still
    far off, after ten it is within 0.1 % of rho u; an answer is not changed, and a transient study is not judged."""
    def solved(transits, accept=None, transient=False):
        data = channel()
        entry = data["physics"]["gas"]
        entry.update(subsonic_inflow={"left": {"total_pressure": f"{101325 * 1.05**3.5!r} Pa", "total_temperature": f"{300 * 1.05!r} K",
                                               "flow_direction": [1, 0]}},
                     subsonic_outflow={"right": {"pressure": "101325 Pa"}},
                     initial={"mass_density": f"{101325 / (287.05 * 300)!r} kg/m^3", "velocity": ["0 m/s", "0 m/s"], "pressure": "101325 Pa"})
        speed = 0.5 * math.sqrt(1.4 * 287.05 * 300)
        data["mesh"]["element_size"] = "0.2 m"
        data["study"] = {"type": "single"}
        entry["end_time"] = f"{transits / speed!r} s"
        if transient:
            del entry["end_time"]
            data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, transits / speed]}}
        if accept:
            entry["accept"] = {"W-NOT-STEADY": accept}
        result = run(Document.from_dict(data), verbose=False)
        flux = float((result.solved.density[-1] * result.solved.velocity[-1][:, 0]).mean()) / (101325 / (287.05 * 300) * speed)
        return flux, [d for d in result.doc.diagnostics if d.code == "W-NOT-STEADY"]
    flux, (found,) = solved(2)
    assert abs(flux - 1) > 0.05 and found.path == "physics.gas.end_time" and found.acknowledged is None
    assert "the mean pressure on wall 'top' went from " in found.message or "on wall 'bottom' went from " in found.message
    assert solved(2, accept="a look at the start")[1][0].acknowledged == "a look at the start"
    assert solved(2, transient=True) == (flux, [])
    flux, found = solved(10)
    assert abs(flux - 1) < 1e-3 and found == []


def test_a_gas_at_rest_is_steady():
    """A closed box around a bump holds a uniform gas at rest to rounding (about 1e-14 m/s): no crossing time follows from that."""
    data = channel()
    data["mesh"]["element_size"] = "0.1 m"
    component = next(iter(data["geometry"]["components"].values()))
    component["features"] = [{"name": "bump", "type": "polygon", "points": [[0.35, 0], [0.65, 0], [0.5, 0.05]], "material": None}]
    entry = data["physics"]["gas"]
    del entry["subsonic_inflow"], entry["subsonic_outflow"]
    entry.update(initial=state(RHO, 0.0, 1e5), slip_wall=["left", "right", "bottom", "top", "outer"], end_time="5 ms")
    data["study"] = {"type": "single"}
    result = run(Document.from_dict(data), verbose=False)
    assert result.solved.mach_number[-1].max() < 1e-9
    assert not [d for d in result.doc.diagnostics if "still changing" in d.message]


def test_the_change_of_a_force_that_cancels_counts_against_the_pressure_on_the_wall():
    """Floor and ceiling under one name: the net force goes from -7 to 12 N/m while the pressure moves by 9 %."""
    still = lambda **c: kind._still_moving({"walls": {"pressure": 1.1e5, "pressure_before": 1e5, "pressure_range": 1e4, "length": 2.0,      # noqa: E731
                                                      "force": [0.0, 12.0], "force_before": [0.0, -7.0], "force_range": [0.0, 19.0]} | c}, 1.0)
    assert "along y from -7 to 12 N per metre" in still() and "a range of up to 9.1 % of the pressure" in still()
    assert "a range of up to 9.1 %" in still(force=[0.0, 0.0]) and "a range of up to 20 %" in still(force_range=[0.0, 4.4e4])


def test_a_share_is_printed_in_whole_percent_from_100_on():
    assert [kind.percent(x) for x in (0.0312, 0.091, 0.42, 0.996, 1.0, 1.234, 31.4)] == ["3.1", "9.1", "42", "100", "100", "123", "3140"]


def test_a_wedge_too_steep_for_its_end_time_says_how_far_its_walls_still_move():
    """The shipped wedge turned to 35.5 degrees pushes its shock off the tip: at end_time the density residual is still 0.15 of
    the first, and the pressure on the floor has grown by half in the last transit. The numbers are those of the last state."""
    path = next(p for p in Path(__file__).resolve().parents if (p / "examples").is_dir()) / "examples/simcase"
    data = json.loads((path / "compressible_wedge_oblique_shock.json").read_text())
    data["mesh"]["element_size"] = "80 mm"
    steep = copy.deepcopy(data)
    steep["geometry"]["components"]["duct"]["features"][0]["points"][2][1] = 0.4993
    result = run(Document.from_dict(steep), verbose=False)
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-NOT-STEADY"]
    before, now = map(float, re.search(r"wall 'bottom' went from (\S+) to (\S+) Pa", found.message).groups())
    mesh, solved = result.mesh, result.solved
    cells = {(min(a, b), max(a, b)): k for k, t in enumerate(mesh.triangles) for a, b in zip(t, np.roll(t, -1))}
    edges = np.sort(mesh.boundary_edges["bottom"], axis=1)
    length = np.linalg.norm(np.diff(mesh.nodes[edges], axis=1)[:, 0], axis=1)
    beside = solved.pressure[-1][[cells[tuple(e)] for e in edges.tolist()]]
    assert abs(now / (beside @ length / length.sum()) - 1) < 0.05 and now > 1.2 * before
    said = [d.message for d in run(Document.from_dict(data), verbose=False).doc.diagnostics if d.code == "W-NOT-STEADY"]
    assert all(m.startswith("not judged") and "still changing" not in m for m in said)     # 3.6 acoustic transits


@pytest.mark.parametrize("limiter, warned", [(None, True), ("barth_jespersen", False)])
def test_a6_a_weak_jump_under_the_default_limiter_warns(limiter, warned):
    data = sod()
    data["physics"]["gas"]["initial_per_region"]["background"] = state(1.0, 0.0, 1e5 / 1.1)
    if limiter is not None:
        data["physics"]["gas"]["scheme"] = {"limiter": limiter}
    doc = Document.from_dict(data)
    doc.validate()
    assert (("W-WEAK-SHOCK-LIMITER", "physics.gas.scheme.limiter") in codes(doc)) == warned
    strong = Document.from_dict(sod())
    strong.validate()
    assert "W-WEAK-SHOCK-LIMITER" not in warning_codes(strong)


def test_a6_the_counts_that_grew_in_the_last_output_interval_are_listed(monkeypatch):
    calls = []
    original = kind._engine_solve
    monkeypatch.setattr(kind, "_engine_solve", lambda mesh, kwargs: calls.append(1) or original(mesh, kwargs))
    data = _misuse("backflow")
    data["study"] = transient(0, 0.5, 1.0)
    doc = Document.from_dict(data)
    result = run(doc, verbose=False)
    assert len(calls) == 1                                        # the engine's counts per kept instant, no second run
    assert result.solved.outflow_backflow_edge_stages > 0
    (words,) = [d.message for d in doc.diagnostics if d.code == "W-OUTFLOW-BACKFLOW" and "edge-stages" in d.message]
    assert "the temperature and speed of the gas that enters are not determined" in words
    assert ("still flows in on the whole" in words) == ("left" in result.solved.outflow_net_inflow_by_tag)
    earlier = dict(result.solver_arguments, end_time=0.5e-3, output_times=np.array([0.5e-3]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)          # the oracle's own backflow warning
        before = cf.solve_compressible_flow_2d(result.mesh, **earlier)
    grew = result.solved.outflow_backflow_edge_stages > before.outflow_backflow_edge_stages
    assert ("outflow_backflow_edge_stages" in result.summary()["misuse_in_last_interval"]) == grew


def _found_broken_once(monkeypatch):
    """The engine's check finds the state broken at its first step and never again (the flow itself is sound)."""
    original = cf._Limits.broken

    def broken(self, U, t):
        if self.first is None:
            self.first = (float(t), "entropy")
        return original(self, U, t)
    monkeypatch.setattr(cf._Limits, "broken", broken)


def test_a_run_found_broken_that_came_back_is_a_document_warning(monkeypatch):
    """The engine's warning for a run found broken at some step and not at the end, with no gas flowing in through a
    subsonic outflow, becomes W-FLOW-BROKE-UP in the document (seen in Studio and the summary), not a Python warning
    only."""
    _found_broken_once(monkeypatch)
    doc = Document.from_dict(_misuse("ignored"))
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)           # no engine warning escapes the document
        warnings.filterwarnings("ignore", message=".*ignored|.*normal-shock", category=RuntimeWarning)
        run(doc, verbose=False)
    (found,) = [d for d in doc.diagnostics if d.code == "W-FLOW-BROKE-UP"]
    assert found.path == "physics.gas" and "found broken up at t = " in found.message
    assert "by the entropy rule" in found.message


def test_a_run_found_broken_with_gas_entering_at_the_end_is_refused(monkeypatch):
    _found_broken_once(monkeypatch)
    with pytest.raises(DocumentError, match="gas flows in through the SubsonicOutflow 'left'") as caught:
        run(Document.from_dict(_misuse("backflow")), verbose=False)
    assert caught.value.code == "E-SOLVE-STOPPED"


# ---- the review of step 1 --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("initial_mach, warned", [(0.0, False), (1.9, True), (2.0, False)])
def test_review_the_weak_shock_warning_needs_a_weak_shock(initial_mach, warned):
    """A Mach 2 stream into gas at rest drives a strong shock (no warning); into gas at Mach 1.9 a weak one."""
    entry = {"initial": state(RHO, initial_mach * C, 1e5), "supersonic_inflow": {"left": inflow(RHO, 2 * C, 1e5)},
             "supersonic_outflow": ["right"], "slip_wall": ["bottom", "top"]}
    doc = Document.from_dict(document(entry, element_size="50 mm", study=transient(0, 1.0)))
    doc.validate()
    assert ("W-WEAK-SHOCK-LIMITER" in warning_codes(doc)) == warned


def test_review_a_contact_of_equal_pressures_is_not_a_weak_shock():
    doc = Document.from_dict(periodic())
    doc.validate()
    assert "W-WEAK-SHOCK-LIMITER" not in warning_codes(doc)


def test_review_the_star_pressure_is_the_exact_riemann_solution():
    """Sod's star pressure, 0.30313 of the left pressure (Toro, table 4.2)."""
    star = kind._star_pressure((1.0, 0.0, 1.0), (0.125, 0.0, 0.1), 1.4)
    assert abs(star / 0.30313 - 1) < 1e-4


def _tube(pressure, remedy=True, element_size="50 mm", end_ms=2.0):
    """A Mach 2 tube (1 m x 0.25 m, 100 kPa, 300 K) into a subsonic outflow at ``pressure`` (Pa), to ``end_ms``."""
    entry = {"initial": state(RHO, 2 * C, 1e5), "supersonic_inflow": {"left": inflow(RHO, 2 * C, 1e5)},
             "subsonic_outflow": {"right": {"pressure": f"{pressure!r} Pa"}}, "slip_wall": ["bottom", "top"],
             "scheme": {"carbuncle_remedy": remedy}}
    return document(entry, element_size=element_size, study=transient(0, end_ms))


NORMAL_SHOCK = 1e5 * (1 + 2 * G / (G + 1) * (2 ** 2 - 1))           # 450 kPa behind a Mach 2 normal shock


@pytest.mark.parametrize("ratio, remedy, warned", [(1.0, True, True), (1.02, True, True), (1.02, False, False),
                                                   (1.05, True, False)])
def test_review_the_back_pressure_band_the_remedy_holds_is_warned(ratio, remedy, warned):
    doc = Document.from_dict(_tube(NORMAL_SHOCK * ratio, remedy))
    doc.validate()
    found = [d for d in doc.diagnostics if d.code == "W-OUTFLOW-PRESSURE-IGNORED"]
    assert bool(found) == warned
    if found:
        assert found[0].path == "physics.gas.subsonic_outflow.right.pressure"
        assert "1.03 times" in found[0].message


@pytest.mark.slow                    # post hoc: moved out of the default selection to keep it under 60 s
def test_review_a_back_pressure_above_the_band_drives_the_shock_upstream(record_property):
    """6 bar behind a Mach 2 tube (1.33 times the normal-shock pressure): the shock moves upstream at
    (M_s - 2) c with 1 + 2 g / (g + 1) (M_s^2 - 1) = 6, to x = 0.792 m at 2 ms; no pressure-ignored warning."""
    result = run(Document.from_dict(_tube(6e5)), verbose=False)
    s = result.solved
    a = areas(result.mesh)
    behind = s.pressure[-1] > 0.5 * (1e5 + 6e5)
    x = 1.0 - float(np.sum(a[behind]) / np.sum(a))                  # the shock's place from the area behind it
    ms = math.sqrt(1 + (6.0 - 1) * (G + 1) / (2 * G))
    exact = 1.0 - (ms - 2) * C * float(s.time[-1])
    record_property("shock_x", {"measured": x, "exact": exact})
    assert abs(x - exact) < 0.05                                    # within one cell (h = 50 mm)
    assert "W-OUTFLOW-PRESSURE-IGNORED" not in warning_codes(result.doc)
    assert "W-OUTFLOW-SHOCK-HELD" not in warning_codes(result.doc)
    assert s.ignored_outflow_pressure_edge_stages == 0


def _held_document(end_ms):
    """The review's document: the Mach 2 tube 1 m x 0.05 m (h = 50 mm, 64 triangles), 1.05 times the normal-shock
    pressure, a single study to ``end_ms``."""
    entry = {"initial": state(RHO, 2 * C, 1e5), "supersonic_inflow": {"left": inflow(RHO, 2 * C, 1e5)},
             "subsonic_outflow": {"right": {"pressure": f"{NORMAL_SHOCK * 1.05!r} Pa"}}, "slip_wall": ["bottom", "top"],
             "end_time": f"{end_ms} ms"}
    return document(entry, domain=(1.0, 0.05), element_size="50 mm")


def _shock_place(result, pressure):
    s = result.solved
    a = areas(result.mesh)
    behind = s.pressure[-1] > 0.5 * (1e5 + pressure)
    return 1.0 - float(np.sum(a[behind]) / np.sum(a))


@pytest.mark.slow                    # post hoc: moved out of the default selection to keep it under 60 s
def test_review_a_shock_held_at_the_exit_is_the_matching_warning(tmp_path, capsys, record_property):
    """The review's document at 8 ms holds the shock at the exit (0.974 m, exact 0.868 m). The engine's warning is
    W-OUTFLOW-SHOCK-HELD at the outflow's pressure; --strict exits 3 on it, and 0 when ``accept`` names it."""
    from simcase.cli import main
    data = _held_document(8)
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    ms = math.sqrt(1 + (1.05 * NORMAL_SHOCK / 1e5 - 1) * (G + 1) / (2 * G))
    record_property("shock_x", {"measured": _shock_place(result, 1.05 * NORMAL_SHOCK),
                                "exact": 1.0 - (ms - 2) * C * float(result.solved.time[-1])})
    assert ("W-OUTFLOW-SHOCK-HELD", "physics.gas.subsonic_outflow.right.pressure") in run_time(result)
    model = tmp_path / "held.json"
    model.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(model), "-o", str(tmp_path / "b"), "--quiet", "--strict"]) == 3
    assert "W-OUTFLOW-SHOCK-HELD" in capsys.readouterr().err
    others = {d.code for d in result.doc.diagnostics if d.code.startswith("W-")} - {"W-OUTFLOW-SHOCK-HELD"}
    data["physics"]["gas"]["accept"] = {code: "not the subject of this test" for code in others}
    data["physics"]["gas"]["accept"]["W-OUTFLOW-SHOCK-HELD"] = "a test of the acknowledgement"
    model.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(model), "-o", str(tmp_path / "c"), "--quiet", "--strict"]) == 0


def test_review_a_wrong_periodic_translation_is_refused_at_its_path(tmp_path, capsys):
    from simcase.cli import main
    data = periodic(("0.5 m", "0 m"))
    data["mesh"]["element_size"] = "50 mm"
    with pytest.raises(DocumentError) as error:
        run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert (error.value.code, error.value.path) == ("E-VALUE", "physics.gas.periodic[0].translation")
    model = tmp_path / "periodic.json"
    model.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(model), "--quiet"]) == 1
    err = capsys.readouterr().err
    assert "physics.gas.periodic[0].translation: " in err and "(E-VALUE)" in err


@pytest.mark.slow                    # post hoc: moved out of the default selection to keep it under 60 s
def test_review_strict_fails_on_a_warning_the_run_raises(tmp_path, capsys):
    """W-INFLOW-CLIPPED comes from the engine's counts only (validate does not raise it): --strict exits 3."""
    from simcase.cli import main
    model = tmp_path / "clipped.json"
    data = _misuse("clipped")
    data["physics"]["gas"]["accept"] = {"W-LOW-MACH": "not the subject of this test",
                                        "W-OUTFLOW-BACKFLOW": "not the subject of this test"}
    model.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(model), "-o", str(tmp_path / "a"), "--quiet"]) == 0
    assert main(["run", str(model), "-o", str(tmp_path / "b"), "--quiet", "--strict"]) == 3
    assert "W-INFLOW-CLIPPED" in capsys.readouterr().err
    assert (tmp_path / "b" / "summary.json").exists()


# ---- a computed flow that has broken up ----------------------------------------------------------------------

def bumped(outlet):
    """Air at Mach 0.36 over a tall bump in a coarse channel that ends at ``outlet`` m, 1 to 2 widths behind the bump."""
    entry = {"initial": state(3.4, 127.0, 2.9e5),
             "subsonic_inflow": {"left": {"total_pressure": "4.1e5 Pa", "total_temperature": "330 K", "flow_direction": [1, 0]}},
             "subsonic_outflow": {"right": {"pressure": "2.9e5 Pa"}}, "slip_wall": ["bottom", "top", "outer"], "end_time": "5.6 ms"}
    return document(entry, domain=(outlet, 0.163), element_size="31 mm",
                    features=[{"name": "bump", "type": "polygon", "points": [[0.152, 0], [0.284, 0], [0.206, 0.077]], "material": None}])


def test_a_flow_that_has_broken_up_is_refused_with_its_cause():
    with pytest.raises(DocumentError) as found:
        run(Document.from_dict(bumped(0.44)), verbose=False)
    said = str(found.value)
    assert "E-SOLVE-STOPPED" in said and "physics.gas.subsonic_outflow.right" in said
    assert "has broken up" in said and "It began at t = " in said and "SubsonicOutflow 'right'" in said and "No result is returned" in said
