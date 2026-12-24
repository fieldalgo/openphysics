# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: 2D variably saturated flow documents (simcase.richards2d) on galerkin.richards.

Registered before the implementation (the type's registration, with its rulings, on the engine after its amendment 2),
never loosened:

- K1: a document equals a hand-written engine call on the same mesh (the test's own rectangle_mesh or its own copy of
  the region mesh; soils, tables, callbacks and the initial head typed in SI): every array of the engine's result
  identical bytes, else within 1e-12 of its largest magnitude (the record says which). K1a the example, K1b a region
  document with every key, K1c the steady FD strip.
- K2: rain. K2a rain R on a flat top gives the bytes of inward_volumetric_flux R; K2b on a sloped top each name takes
  R times its horizontal extent (1e-12 relative), steady and over one step; K2c rain in mm/h and in m/s (the repr of
  the converted double) give the same bytes. A table is a TableFlux whose exact integral the engine takes as each
  step's flux.
- K3: the engine's FD case as a steady document (h = ln(0.5)/alpha to 1e-10 m, outflow = inflow to 1e-12) and its FDT
  case as a transient one (final h to 1e-6 m, outflow/inflow - 1 to 1e-6).
- K4: the engine's LAY case through the region route (max error <= 1e-4 m at element_size 0.025 m; LAY-W stored water
  to 1e-4 relative). The bounds were measured on structured strips only: a miss is "registered, not met" with its
  numbers, reported and not asserted (the repository's convention for gates not met).
- K5: the water balance in the summary: K5a the summary's arrays read back equal the engine's doubles; K5b the step
  identity from the summary alone (1e-12); K5c M1 and M2 (each <= 1e-9) on every transient document here; K5d the
  signs of the example's cumulative inflows.
- K6: the example in other units (cm, s, m/s) gives the same bytes and summary values.
- K7: every refusal R1-R50 with its code (or listed codes) and the path prefix; before the solve the engine is replaced
  by a function that fails. A RichardsConvergenceError is E-DOMAIN and any other engine ValueError E-CONTRACT, whatever
  its message says.
- K8: the example's stored check (richards2d_example_values.json, written once by richards2d_example_values.py
  --write) under its registered rules; K8e the cumulative rain on top: 0.04 m^2 per m at 120 min and 49/1200 m^2 per m
  from 125 min on (the step 120-125 min takes the table's mean, 5 mm/h; 1e-12 relative).
- K9: I-DEFAULT-BOUNDARY on exactly left and bottom of the example; W-RICHARDS-PONDING fires on rain above Ks into a
  column with a no-flow base, at its path, and says that the flux is still forced in, that the head there is not
  physical and that the water that could not enter is not estimated; silent on the example and for an upward flux
  through the bottom of a column holding a water table; W-RICHARDS-FRONT is withdrawn (the engine's amendment 3,
  15.10) and the summary text has a front note exactly when water enters unsaturated soil; I-RICHARDS-SUBSTEPS is present exactly when some interval has more
  than one substep (every transient run here and VG2D-D).
- G: determinism of the example and of K1b, twice in a process and once in a fresh process (one thread).

Iteration counts are reported, never asserted.
"""
import copy
import hashlib
import json
import math
import os
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from galerkin import richards as engine
from galerkin.mesh import rectangle_mesh
from galerkin.richards import (ExponentialGardner, RichardsConvergenceError, RichardsResult, SteadyRichardsResult,
                               VanGenuchtenMualem, solve_richards, solve_steady_richards)
from simcase import Document, DocumentError, richards2d, run
from simcase.thermal_regions import build_region_mesh_03

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXAMPLE = ROOT / "examples" / "simcase" / "richards_rain_ditch.json"
sys.path.insert(0, str(ROOT / "tests" / "galerkin"))
import richards_references as rr  # noqa: E402

sys.path.insert(0, str(HERE))
import richards2d_example_values as stored_values  # noqa: E402

TINY = 1e-300
DOWN = (0.0, -1.0)
#: 10 mm/h in m/s: the double nearest 1/360000, as the reader converts "10 mm/h"
RAIN = float(Fraction(1, 360000))
CELIA = dict(residual_water_content=0.102, saturated_water_content=0.368, van_genuchten_alpha=3.35,
             van_genuchten_exponent=2.0, saturated_hydraulic_conductivity=9.22e-5, pore_connectivity=0.5)
CELIA_DOC = {"type": "van_genuchten_mualem", "residual_water_content": 0.102, "saturated_water_content": 0.368,
             "van_genuchten_alpha": "3.35 1/m", "van_genuchten_exponent": 2, "pore_connectivity": 0.5,
             "saturated_hydraulic_conductivity": "9.22e-5 m/s"}
FD = dict(residual_water_content=0.06, saturated_water_content=0.40, gardner_alpha=1.0,
          saturated_hydraulic_conductivity=1e-5)
FD_DOC = {"type": "exponential_gardner", "residual_water_content": 0.06, "saturated_water_content": 0.40,
          "gardner_alpha": "1 1/m", "saturated_hydraulic_conductivity": "1e-5 m/s"}


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def report(record_property, key, value):
    record_property(key, value)
    print(f"{key}: {value}")


def table(unit, times, values_unit, values):
    return {"waveform": "table", "time": {"unit": unit, "values": list(times)},
            "values": {"unit": values_unit, "values": list(values)}}


def rectangle(name, width, height, counts, entry, times=None, length_unit="m"):
    """A rectangle document; ``times`` in s (None: steady)."""
    study = {"type": "single"} if times is None else {"type": "transient", "time": {"unit": "s", "values": list(times)}}
    return {"openphysics": "0.3", "name": name,
            "geometry": {"length_unit": length_unit, "depth": None,
                         "domain": {"xmin": 0, "xmax": width, "ymin": 0, "ymax": height}},
            "materials": {}, "physics": {"column": {"type": "flow.richards2d", **entry}},
            "mesh": {"subdivision_count": list(counts)}, "study": study,
            "results": {"save_fields": True, "plots": False}}


def compare(result, reference, record=None, key="identical_bytes"):
    """K1: every array of the engine's result (and each tag's array) identical bytes, else within 1e-12 of its largest
    magnitude (NaN at the same places); returns whether every byte was identical."""
    import dataclasses
    assert type(result) is type(reference)
    identical = True
    for f in dataclasses.fields(reference):
        a, b = getattr(result, f.name), getattr(reference, f.name)
        if f.name == "warnings":
            assert a == b, (a, b)
            continue
        pairs = ([(f"{f.name}.{k}", a[k], b[k]) for k in b] if hasattr(b, "keys") else [(f.name, a, b)])
        if hasattr(b, "keys"):
            assert set(a) == set(b), (f.name, sorted(a), sorted(b))
        for what, x, y in pairs:
            x, y = np.asarray(x), np.asarray(y)
            assert x.shape == y.shape and x.dtype == y.dtype, (what, x.shape, y.shape, x.dtype, y.dtype)
            if x.tobytes() == y.tobytes():
                continue
            identical = False
            xf, yf = x.astype(float), y.astype(float)
            assert np.array_equal(np.isnan(xf), np.isnan(yf)), what
            finite = ~np.isnan(yf)
            scale = max(float(np.max(np.abs(yf[finite]), initial=0.0)), TINY)
            gap = float(np.max(np.abs(xf[finite] - yf[finite]), initial=0.0))
            assert gap <= 1e-12 * scale, (what, gap / scale)
    if record is not None:
        report(record, key, identical)
    return identical


def summary_json(result, tmp_path):
    folder = result.save(tmp_path)
    return json.loads((folder / "summary.json").read_text(encoding="utf-8"))


def balances(summary):
    """(M1, M2) from the summary: the largest |fluid_balance_residual| and |W_end - W_0 - sum dt x net inflow| over
    sum dt x sum |rate|."""
    t = np.asarray(summary["time"]["values"])
    w = np.asarray(summary["fluid_volume_per_depth"]["values"])
    rates = np.array([v["values"][1:] for v in summary["outward_volumetric_flow_rate_per_depth"].values()])
    dt = np.diff(t)
    m1 = float(np.max(np.abs(summary["fluid_balance_residual"]["values"])))
    m2 = abs(w[-1] - w[0] - math.fsum(dt * -rates.sum(axis=0))) / float(np.sum(dt * np.abs(rates).sum(axis=0)))
    return m1, m2


def assert_balances(summary, record_property, key):
    """K5c: M1 and M2 <= 1e-9."""
    m1, m2 = balances(summary)
    report(record_property, key, {"m1": m1, "m2": m2})
    assert m1 <= 1e-9 and m2 <= 1e-9, (m1, m2)


def assert_notes(result):
    """K9c: I-RICHARDS-SUBSTEPS is present exactly when some interval was solved in more than one substep, and
    the front note in the summary text exactly when water enters unsaturated soil (the engine's amendment 3, 15.10:
    W-RICHARDS-FRONT is withdrawn). It estimates the infiltrated amount where a given head lets the water in (2026-12-24,
    simcase.richards_front) and says elsewhere that it is not judged, with I-RICHARDS-FRONT-NOT-JUDGED exactly then (review 4)."""
    codes = {d.code for d in result.doc.diagnostics}
    halved = bool(np.any(np.asarray(result.solved.substeps) > 1)) if not result.steady else False
    assert ("I-RICHARDS-SUBSTEPS" in codes) == halved, halved
    assert "W-RICHARDS-FRONT" not in codes
    note = result.front_note()
    assert (note is not None) == result.infiltrates_unsaturated() and (note is None or note in result.result_lines())
    unjudged = result.unjudged_front() if note else None
    info = [d for d in result.doc.diagnostics if d.code == "I-RICHARDS-FRONT-NOT-JUDGED"]
    assert bool(info) == bool(unjudged) and (not unjudged or unjudged in (richards2d.FRONT_NOTE, richards2d.FRONT_FLUX_NOTE))
    assert note is None or unjudged or result.fronts
    assert all(d.path == f"physics.{richards2d._entry(result.doc)[0]}" for d in info)
    summary = result.summary()
    assert summary["front_resolution_judged"] is False
    assert summary.get("front_resolution_note") == note
    return halved


def iterations(record_property, key, result):
    report(record_property, f"{key}_iterations", [int(k) for k in np.asarray(result.solved.iterations).ravel()])


class PiecewiseLinear:
    """The test's own exact integral of a table held at both ends (the engine's step mean, 14.2)."""

    def __init__(self, times, values):
        self.times, self.values = np.asarray(times, float), np.asarray(values, float)

    def integral(self, points, normals, t0, t1):
        knots = np.concatenate([[t0], self.times[(self.times > t0) & (self.times < t1)], [t1]])
        f = np.interp(knots, self.times, self.values)
        return np.full(len(points), float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(knots))))


# ----------------------------------------------------------------------------- K1a, K5, K8, K9a (the example)

@pytest.fixture(scope="module")
def example_run():
    return solved(example())


def example_engine():
    mesh = rectangle_mesh(2.0, 1.0, 20, 10)
    y = mesh.nodes[:, 1]
    rain = PiecewiseLinear([0.0, 7200.0, 7500.0, 21600.0], [RAIN, RAIN, 0.0, 0.0])
    return solve_richards(mesh, soil=VanGenuchtenMualem(**CELIA), gravity_direction=DOWN,
                          time=300.0 * np.arange(73), initial_pressure_head=0.4 - y,
                          inward_volumetric_flux={"top": rain}, seepage_face=("right",))


def test_k1a_example_equals_the_engine(example_run, record_property):
    assert len(example_run.mesh.nodes) == 231 and len(example_run.mesh.triangles) == 400
    compare(example_run.solved, example_engine(), record_property, "k1a_identical_bytes")
    iterations(record_property, "k1a", example_run)
    assert_notes(example_run)


def same(s, r):
    """K5a: the summary's water balance and counts, read back from summary.json, equal the engine's arrays."""
    def exact(values, array):
        a = np.asarray(values, dtype=np.asarray(array).dtype)
        assert a.tobytes() == np.ascontiguousarray(array).tobytes()
    exact(s["time"]["values"], r.time)
    exact(s["fluid_volume_per_depth"]["values"], r.stored_water_per_depth)
    exact(s["fluid_balance_residual"]["values"], r.mass_balance_residual)
    exact(s["fluid_balance_step_residual"]["values"], r.mass_balance_step_residual)
    assert s["substep_count"] == [int(k) for k in r.substeps]
    assert set(s["outward_volumetric_flow_rate_per_depth"]) == set(r.outward_flow_rate_per_depth)
    for tag, v in r.outward_flow_rate_per_depth.items():
        exact(s["outward_volumetric_flow_rate_per_depth"][tag]["values"], v)
        exact(s["cumulative_inflow_per_depth"][tag]["values"], r.cumulative_inflow_per_depth[tag])
    assert set(s["maximum_pressure_head"]) == set(r.max_flux_tag_head)
    for tag, v in r.max_flux_tag_head.items():
        exact(s["maximum_pressure_head"][tag]["values"], v)


def test_k5a_summary_holds_the_engine_doubles(example_run, tmp_path):
    same(summary_json(example_run, tmp_path), example_run.solved)


def test_k5b_the_step_identity_from_the_summary_alone(example_run):
    s = example_run.summary()
    t = np.asarray(s["time"]["values"])
    w = np.asarray(s["fluid_volume_per_depth"]["values"])
    rates = [np.asarray(v["values"]) for v in s["outward_volumetric_flow_rate_per_depth"].values()]
    dt = np.diff(t)
    defects = [w[k] - w[k - 1] + dt[k - 1] * math.fsum(q[k] for q in rates) for k in range(1, len(t))]
    scale = max(abs(w[k] - w[k - 1]) + dt[k - 1] * sum(abs(q[k]) for q in rates) for k in range(1, len(t)))
    stored = s["fluid_balance_residual"]["values"]
    assert stored[0] == 0.0
    gap = max(abs(d / scale - stored[k + 1]) for k, d in enumerate(defects))
    assert gap <= 1e-12, gap


def test_k5c_k5d_balances_and_signs_of_the_example(example_run, record_property):
    s = example_run.summary()
    assert_balances(s, record_property, "k5c_example")
    top = np.asarray(s["cumulative_inflow_per_depth"]["top"]["values"])
    right = np.asarray(s["cumulative_inflow_per_depth"]["right"]["values"])
    assert np.all(top >= 0) and np.all(np.diff(top) >= 0)
    assert np.all(right <= 0) and np.all(np.diff(right) <= 0)


def test_k8_example_stored_values(example_run):
    assert stored_values.FIXTURE.is_file(), (
        f"{stored_values.FIXTURE.name} is not written yet: run OPENBLAS_NUM_THREADS=1 python "
        "tests/simcase/richards2d_example_values.py --write once and review the file")
    stored = json.loads(stored_values.FIXTURE.read_text(encoding="utf-8"))
    differences = stored_values.differences(stored, stored_values.measure(example_run))
    assert not differences, "\n".join(differences)


def test_k8e_cumulative_rain_from_120_min_on(example_run):
    s = example_run.summary()
    t = np.asarray(s["time"]["values"])
    top = np.asarray(s["cumulative_inflow_per_depth"]["top"]["values"])
    assert t[24] == 7200.0 and t[25] == 7500.0
    # 120 min of 10 mm/h, then the step to 125 min at the table's mean, 5 mm/h; on a 2 m flat top
    assert abs(top[24] / 0.04 - 1) <= 1e-12, top[24]
    gap = float(np.max(np.abs(top[25:] / (49 / 1200) - 1)))
    assert gap <= 1e-12, gap


def test_k9a_default_boundaries_of_the_example(example_run):
    notes = {d.path for d in example_run.doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY"}
    assert notes == {"physics.flow.left", "physics.flow.bottom"}
    assert example_run.summary()["other_boundaries"] == "no flow"


def test_k9b_ponding_is_silent_on_the_example(example_run):
    assert not [d for d in example_run.doc.diagnostics if d.code == "W-RICHARDS-PONDING"]
    assert example_run.summary()["ponding"] == {}


# ----------------------------------------------------------------------------- K1b (a region document, every key)

def region_document():
    """Celia sand with a Gardner lens (specific storage), a void, boundary tags on parts of the top and the left side,
    a head table, a constant flux, free drainage and every transient option; 12 steps of 150 s."""
    return {"openphysics": "0.3", "name": "Sand with a clay lens and a buried box",
            "geometry": {"version": 1, "components": {"ground": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}, "background": {"material": "sand"},
                "features": [{"name": "lens", "type": "rect", "x": 0.5, "y": 0.4, "w": 0.8, "h": 0.2,
                              "material": "clay"},
                             {"name": "box", "type": "rect", "x": 1.5, "y": 0.5, "w": 0.2, "h": 0.2, "material": None},
                             {"name": "strip", "type": "segment", "points": [[0, 1], [0.6, 1]]},
                             {"name": "ditch", "type": "segment", "points": [[0, 0], [0, 0.3]]}],
                "boundary_tags": [{"tag": "inlet", "select": {"boundary": {"feature": "strip"}}},
                                  {"tag": "pond", "select": {"boundary": {"feature": "ditch"}}}]}}},
            "materials": {"sand": {"soil_model": dict(CELIA_DOC), "source": "Celia et al. (1990), as restated"},
                          "clay": {"soil_model": {"type": "exponential_gardner", "residual_water_content": 0.05,
                                                  "saturated_water_content": 0.40, "gardner_alpha": "0.5 1/m",
                                                  "saturated_hydraulic_conductivity": "2e-6 m/s"},
                                   "specific_storage": "1e-4 1/m", "source": "document value"}},
            "physics": {"ground": {
                "type": "flow.richards2d", "gravity_direction": [0, -1],
                "prescribed_pressure_head": {"pond": table("s", [0, 1800], "m", [-1, -0.2])},
                "inward_volumetric_flux": {"inlet": "2e-6 m/s"},
                "free_drainage": ["bottom"],
                "initial_pressure_head": "-1 m",
                "nonlinear_solver": "newton", "head_tolerance": "1e-7 m", "iteration_limit": 60,
                "step_halvings": 6, "seepage_passes": 10}},
            "mesh": {"element_size": "0.1 m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": list(range(0, 1801, 150))}},
            "results": {"save_fields": True, "plots": False}}


@pytest.fixture(scope="module")
def region_run():
    return solved(region_document())


def region_engine():
    mesh = build_region_mesh_03(Document.from_dict(region_document()))[0]
    sand, clay = VanGenuchtenMualem(**CELIA), ExponentialGardner(residual_water_content=0.05,
                                                                 saturated_water_content=0.40, gardner_alpha=0.5,
                                                                 saturated_hydraulic_conductivity=2e-6)
    material = {"background": sand, "lens": clay}

    def pond(points, t):
        return np.full(len(points), float(np.interp(t, [0.0, 1800.0], [-1.0, -0.2])))
    return mesh, solve_richards(mesh, soil={r: material[r] for r in mesh.region_names}, gravity_direction=DOWN,
                                time=150.0 * np.arange(13), initial_pressure_head=-1.0,
                                prescribed_pressure_head={"pond": pond}, inward_volumetric_flux={"inlet": 2e-6},
                                free_drainage=("bottom",),
                                specific_storage={r: {"background": 0.0, "lens": 1e-4}[r] for r in mesh.region_names},
                                nonlinear_solver="newton", head_tolerance=1e-7, iteration_limit=60, step_halvings=6,
                                seepage_passes=10)


def test_k1b_region_document_with_every_key_equals_the_engine(region_run, tmp_path, record_property):
    mesh, api = region_engine()
    assert set(mesh.region_names) == {"background", "lens"}
    compare(region_run.solved, api, record_property, "k1b_identical_bytes")
    s = summary_json(region_run, tmp_path)
    same(s, region_run.solved)                                                              # K5a
    assert_balances(s, record_property, "k5c_k1b")
    assert s["engine_options"] == {"nonlinear_solver": "newton", "head_tolerance": 1e-7, "residual_tolerance": 1e-10,
                                   "iteration_limit": 60, "step_halvings": 6, "seepage_passes": 10}
    assert s["regions"]["lens"]["material"] == "clay" and s["regions"]["background"]["material"] == "sand"
    iterations(record_property, "k1b", region_run)
    assert_notes(region_run)


# ----------------------------------------------------------------------------- K1c, K3

def fd_document(nz, times=None, initial="-1 m"):
    return rectangle(f"Free drainage, nz = {nz}", 2.0 / nz, 2, (1, nz),
                     {"soil_model": dict(FD_DOC), "gravity_direction": [0, -1],
                      "inward_volumetric_flux": {"top": "5e-6 m/s"}, "free_drainage": ["bottom"],
                      "initial_pressure_head": initial}, times)


def test_k1c_steady_document_equals_the_engine(record_property):
    result = solved(fd_document(40))
    api = solve_steady_richards(rectangle_mesh(0.05, 2.0, 1, 40), soil=ExponentialGardner(**FD), gravity_direction=DOWN,
                                inward_volumetric_flux={"top": 5e-6}, free_drainage=("bottom",),
                                initial_pressure_head=-1.0)
    assert isinstance(result.solved, SteadyRichardsResult)
    compare(result.solved, api, record_property, "k1c_identical_bytes")


@pytest.mark.parametrize("nz", [10, 40])
def test_k3a_free_drainage_steady_document(nz, record_property):
    result = solved(fd_document(nz))
    s = result.summary()
    error = float(np.max(np.abs(result.pressure_head - math.log(0.5))))
    rates = s["outward_volumetric_flow_rate_per_depth"]
    inflow, outflow = -rates["top"]["value"], rates["bottom"]["value"]
    report(record_property, f"k3a_{nz}", {"max_error_m": error, "outflow_minus_inflow_relative": outflow / inflow - 1})
    assert error <= 1e-10 and abs(outflow / inflow - 1) <= 1e-12
    assert s["study_type"] == "single" and isinstance(s["iteration_count"], int)


def test_k3b_free_drainage_transient_document(record_property):
    # the engine's times 34000 x 0.05 x k are the doubles 1700 k (34000 x 0.05 rounds to 1700.0)
    assert 34000.0 * 0.05 == 1700.0
    result = solved(fd_document(40, [1700 * k for k in range(1201)], initial="-2 m"))
    s = result.summary()
    error = float(np.max(np.abs(result.pressure_head[-1] - math.log(0.5))))
    rates = s["outward_volumetric_flow_rate_per_depth"]
    balance = abs(rates["bottom"]["values"][-1] / -rates["top"]["values"][-1] - 1)
    report(record_property, "k3b", {"final_max_error_m": error, "outflow_over_inflow_minus_1": balance})
    assert error <= 1e-6 and balance <= 1e-6
    assert_balances(s, record_property, "k5c_k3b")
    assert_notes(result)


# ----------------------------------------------------------------------------- K4 (registered; a miss is reported)

LAY_LOWER = rr.GardnerSoil(0.05, 0.40, 2.0, 1.0e-5)
LAY_UPPER = rr.GardnerSoil(0.05, 0.40, 0.5, 2.0e-6)
LAY_LAYERS = [(1.0, LAY_LOWER), (2.0, LAY_UPPER)]


def lay_document(size, **physics):
    def soil(alpha, ks):
        return {"soil_model": {"type": "exponential_gardner", "residual_water_content": 0.05,
                               "saturated_water_content": 0.40, "gardner_alpha": alpha,
                               "saturated_hydraulic_conductivity": ks}}
    return {"openphysics": "0.3", "name": f"Two Gardner layers, element_size {size} m",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 2}, "background": {"material": "lower"},
                "features": [{"name": "upper", "type": "rect", "x": 0, "y": 1, "w": 0.1, "h": 1,
                              "material": "upper"}]}}},
            "materials": {"lower": soil("2 1/m", "1e-5 m/s"), "upper": soil("0.5 1/m", "2e-6 m/s")},
            "physics": {"layers": {"type": "flow.richards2d", "gravity_direction": [0, -1],
                                   "prescribed_pressure_head": {"bottom": "0 m"},
                                   "inward_volumetric_flux": {"top": "1e-6 m/s"}, **physics}},
            "mesh": {"element_size": f"{size} m"}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def test_k4_layers_through_the_region_route(record_property):
    errors, water = {}, None
    for size in (0.05, 0.025):
        result = solved(lay_document(size))
        assert set(result.mesh.region_names) == {"background", "upper"}
        y = result.node_coordinates[:, 1]
        errors[size] = float(np.max(np.abs(result.pressure_head - rr.layered_steady_head(LAY_LAYERS, 1e-6, y))))
        if size == 0.025:
            exact = 0.1 * rr.layered_steady_water(LAY_LAYERS, 1e-6, method="quadrature")
            water = abs(result.summary()["fluid_volume_per_depth"]["value"] / exact - 1)
    order = math.log2(errors[0.05] / errors[0.025])
    k4a = "met" if errors[0.025] <= 1e-4 else "registered, not met"
    k4b = "met" if water <= 1e-4 else "registered, not met"
    # registered bounds from structured strips (engine LAY 4.72e-5 m, LAY-W 3.7e-5, before amendment 2); not derived
    # for the region mesher's triangles, so a miss is recorded as registered, not met, with these numbers, and not
    # asserted
    report(record_property, "k4a", {"max_error_m": errors, "order": order, "verdict": k4a})
    report(record_property, "k4b", {"stored_water_relative": water, "verdict": k4b})


# ----------------------------------------------------------------------------- K2 (rain)

def short_example(steps, **edits):
    data = example()
    data["study"]["time"]["values"] = data["study"]["time"]["values"][:steps + 1]
    data["physics"]["flow"].update(edits)
    return data


def arrays_identical(a, b):
    x, y = a.arrays(), b.arrays()
    assert set(x) == set(y)
    return all(np.asarray(x[k]).tobytes() == np.asarray(y[k]).tobytes() for k in x)


def test_k2a_rain_on_a_flat_top_is_the_same_inward_flux(record_property):
    rain = solved(short_example(4, rainfall_rate={"top": "1e-5 m/s"}))
    flux_data = short_example(4)
    del flux_data["physics"]["flow"]["rainfall_rate"]
    flux_data["physics"]["flow"]["inward_volumetric_flux"] = {"top": "1e-5 m/s"}
    flux = solved(flux_data)
    assert arrays_identical(rain, flux)
    compare(rain.solved, flux.solved)
    assert rain.solved.outward_flow_rate_per_depth["top"].tobytes() == \
        flux.solved.outward_flow_rate_per_depth["top"].tobytes()
    for result, key in ((rain, "k5c_k2a_rain"), (flux, "k5c_k2a_flux")):
        assert_balances(result.summary(), record_property, key)
        assert_notes(result)


def slope_document(times=None):
    """The unit square with its top-right corner cut by a void from (0.5, 1) to (1, 0.5): rain on top (0.5 m flat)
    and on outer (the diagonal, 0.5 m of horizontal extent)."""
    study = {"type": "single"} if times is None else {"type": "transient", "time": {"unit": "s", "values": times}}
    return {"openphysics": "0.3", "name": "Rain on a sloped top",
            "geometry": {"version": 1, "components": {"hill": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}, "background": {"material": "soil"},
                "features": [{"name": "cut", "type": "polygon", "points": [[0.5, 1], [1, 1], [1, 0.5]],
                              "material": None}]}}},
            "materials": {"soil": {"soil_model": dict(FD_DOC)}},
            "physics": {"hill": {"type": "flow.richards2d", "gravity_direction": [0, -1],
                                 "rainfall_rate": {"top": "5e-6 m/s", "outer": "5e-6 m/s"},
                                 "free_drainage": ["bottom"], "initial_pressure_head": "-1 m"}},
            "mesh": {"element_size": "0.1 m"}, "study": study, "results": {"save_fields": False, "plots": False}}


@pytest.mark.parametrize("times", [None, [0, 600]], ids=["steady", "one step"])
def test_k2b_rain_on_a_slope_is_r_times_the_horizontal_extent(times, record_property):
    result = solved(slope_document(times))
    rates = result.solved.outward_flow_rate_per_depth
    gaps = {}
    for tag in ("top", "outer"):
        rate = float(np.asarray(rates[tag]).ravel()[-1])
        gaps[tag] = abs(-rate / (5e-6 * 0.5) - 1)
    report(record_property, "k2b", gaps)
    assert max(gaps.values()) <= 1e-12, gaps
    if times is not None:
        assert_balances(result.summary(), record_property, "k5c_k2b")
    assert_notes(result)


def test_k2c_rain_in_mm_per_h_equals_rain_in_m_per_s(record_property):
    hours = short_example(3)
    seconds = short_example(3)
    seconds["physics"]["flow"]["rainfall_rate"]["top"]["values"] = {"unit": "m/s", "values": [RAIN, RAIN, 0, 0]}
    assert repr(RAIN) == "2.777777777777778e-06"
    a, b = solved(hours), solved(seconds)
    assert a.doc.si["physics"]["flow"]["rainfall_rate"] == b.doc.si["physics"]["flow"]["rainfall_rate"]
    assert arrays_identical(a, b)
    assert_balances(a.summary(), record_property, "k5c_k2c")
    assert_notes(a)


def test_table_flux_integrals_are_exact():
    f = richards2d.TableFlux([0.0, 10.0], [0.0, 4.0])
    assert [f.table_integral(0, 10), f.table_integral(5, 15), f.table_integral(-5, 0), f.table_integral(12, 14)] == \
        [20.0, 35.0, 0.0, 8.0]
    points, normals = np.zeros((3, 2)), np.array([[0.0, 1.0], [1.0, 0.0], [-math.sqrt(0.5), math.sqrt(0.5)]])
    assert f.integral(points, normals, 0.0, 10.0).tolist() == [20.0, 20.0, 20.0]
    assert f(points, normals, 5.0).tolist() == [2.0, 2.0, 2.0]
    rain = richards2d.rain_value({"time": [0.0, 7200.0, 7500.0, 21600.0], "values": [RAIN, RAIN, 0.0, 0.0]}, DOWN)
    step = rain.integral(points, normals, 7200.0, 7500.0)
    assert step[1] == 0.0 and step[0] == 0.5 * (RAIN + 0.0) * 300.0
    assert step[2] == pytest.approx(step[0] * math.sqrt(0.5), rel=1e-15)
    assert engine._required_positionals(rain) == 3 and callable(rain.integral)


# ----------------------------------------------------------------------------- K6 (units)

def test_k6_the_example_in_other_units(example_run, tmp_path):
    data = example()
    data["geometry"]["length_unit"] = "cm"
    data["geometry"]["domain"] = {"xmin": 0, "xmax": 200, "ymin": 0, "ymax": 100}
    flow = data["physics"]["flow"]
    flow["initial_water_table"] = ["0 cm", "40 cm"]
    flow["rainfall_rate"]["top"] = table("s", [0, 7200, 7500, 21600], "m/s", [RAIN, RAIN, 0, 0])
    data["study"]["time"] = {"unit": "s", "values": [300 * k for k in range(73)]}
    other = solved(data)
    assert arrays_identical(other, example_run)
    skip = ("timing", "resolved_inputs", "extent")          # the authored text, and the wall time
    a = {k: v for k, v in summary_json(other, tmp_path / "cm").items() if k not in skip}
    b = {k: v for k, v in summary_json(example_run, tmp_path / "m").items() if k not in skip}
    assert a == b
    assert_notes(other)


# The hydrology units, with exact factors written from their definitions (1 day = 86400 s, 1 cm = 1/100 m), not read
# from the registry: cm of head, mm/day, cm/day and m/day of flux and conductivity, and day of time.
DAY = Fraction(86400)
CM = Fraction(1, 100)
PER_DAY = {"mm/day": Fraction(1, 1000) / DAY, "cm/day": CM / DAY, "m/day": 1 / DAY}


def converted(data, path):
    """The exact and the double SI value of ``path`` of a document read without a solve."""
    doc = Document.from_dict(copy.deepcopy(data))
    node = doc.si
    for key in path.split("."):
        node = node[key]
    return doc.exact(path), node


def head_units_document():
    data = region_document()
    flow = data["physics"]["ground"]
    flow["initial_pressure_head"] = "-50 cm"
    flow["head_tolerance"] = "1e-5 cm"
    flow["prescribed_pressure_head"] = {"pond": table("s", [0, 1800], "cm", [-100, -20.5])}
    return data


@pytest.mark.parametrize("path, want", [
    ("physics.ground.initial_pressure_head", Fraction(-50) * CM),
    ("physics.ground.head_tolerance", Fraction("1e-5") * CM),
    ("physics.ground.prescribed_pressure_head.pond.values", [Fraction(-100) * CM, Fraction("-20.5") * CM]),
])
def test_k6_pressure_heads_in_cm_convert_exactly(path, want):
    exact, si = converted(head_units_document(), path)
    assert exact == want
    assert si == ([float(w) for w in want] if isinstance(want, list) else float(want))


@pytest.mark.parametrize("unit", sorted(PER_DAY))
def test_k6_fluxes_and_conductivities_per_day_convert_exactly(unit):
    data = region_document()
    flow = data["physics"]["ground"]
    flow["inward_volumetric_flux"] = {"inlet": table("s", [0, 1800], unit, [0.25, 3])}
    flow["rainfall_rate"] = {"top": f"17.5 {unit}"}
    data["materials"]["sand"]["soil_model"]["saturated_hydraulic_conductivity"] = f"796.608 {unit}"
    data["materials"]["clay"]["soil_model"]["saturated_hydraulic_conductivity"] = f"0.1728 {unit}"
    factor = PER_DAY[unit]
    for path, number in (("physics.ground.inward_volumetric_flux.inlet.values", ["0.25", "3"]),
                         ("physics.ground.rainfall_rate.top", "17.5"),
                         ("materials.sand.soil_model.saturated_hydraulic_conductivity", "796.608"),
                         ("materials.clay.soil_model.saturated_hydraulic_conductivity", "0.1728")):
        exact, si = converted(data, path)
        want = [Fraction(n) * factor for n in number] if isinstance(number, list) else Fraction(number) * factor
        assert exact == want, (unit, path)
        assert si == ([float(w) for w in want] if isinstance(want, list) else float(want)), (unit, path)


def test_k6_study_and_table_times_in_days_convert_exactly():
    data = region_document()
    data["study"]["time"] = {"unit": "day", "values": [0, 0.0125, 0.025]}
    data["physics"]["ground"]["prescribed_pressure_head"]["pond"]["time"] = {"unit": "day", "values": [0, 0.025]}
    for path, want in (("study.time", [Fraction(0), Fraction("0.0125") * DAY, Fraction("0.025") * DAY]),
                       ("physics.ground.prescribed_pressure_head.pond.time", [Fraction(0), Fraction("0.025") * DAY])):
        exact, si = converted(data, path)
        assert exact == want and si == [float(w) for w in want], path
    assert converted(data, "study.time")[1] == [0.0, 1080.0, 2160.0]


def _in_study_time(data, unit):
    data["study"]["time"]["unit"] = unit
    return "study.time.unit"


def _in_rain(data, unit):
    data["physics"]["flow"]["rainfall_rate"]["top"] = f"2 {unit}"
    return "physics.flow.rainfall_rate.top"


def _in_conductivity(data, unit):
    data["physics"]["flow"]["soil_model"]["saturated_hydraulic_conductivity"] = f"2 {unit}"
    return "physics.flow.soil_model.saturated_hydraulic_conductivity"


def _in_flux(data, unit):
    data["physics"]["flow"]["inward_volumetric_flux"] = {"left": f"2 {unit}"}
    return "physics.flow.inward_volumetric_flux.left"


@pytest.mark.parametrize("unit, place, written", [("d", _in_study_time, "write day"), ("mm/d", _in_rain, "write mm/day"),
                                                  ("cm/d", _in_conductivity, "write cm/day"),
                                                  ("m/d", _in_flux, "write m/day")])
def test_k6_the_symbol_d_of_the_day_is_refused_by_name(unit, place, written):
    """d is the deci prefix too, and each unit has one accepted spelling: d is refused, naming day."""
    data = example()
    where = place(data, unit)
    with pytest.raises(DocumentError) as info:
        Document.from_dict(data)
    found = [d for d in info.value.diagnostics if d.path == where]
    assert found and found[0].code == "E-UNIT-NOT-ACCEPTED" and written in found[0].message, found


def test_k6_the_example_in_days_and_centimetres_equals_the_example_in_seconds_and_metres():
    """Three steps of 0.05 day (4320 s); the rain 240 mm/day is 10 mm/h, K_s 7.96608 m/day is 9.22e-5 m/s, and the
    tolerance 1e-4 cm is 1e-6 m: each the same exact value, so the same doubles and the same solve."""
    seconds = short_example(3, rainfall_rate={"top": "10 mm/h"}, head_tolerance="1e-6 m")
    seconds["study"]["time"] = {"unit": "s", "values": [0, 4320, 8640, 12960]}
    days = short_example(3, rainfall_rate={"top": "240 mm/day"}, head_tolerance="1e-4 cm")
    days["study"]["time"] = {"unit": "day", "values": [0, 0.05, 0.1, 0.15]}
    days["physics"]["flow"]["soil_model"]["saturated_hydraulic_conductivity"] = "7.96608 m/day"
    a, b = solved(seconds), solved(days)
    for key in ("rainfall_rate", "head_tolerance"):
        assert a.doc.si["physics"]["flow"][key] == b.doc.si["physics"]["flow"][key], key
    assert a.doc.si["study"]["time"] == b.doc.si["study"]["time"] == [0.0, 4320.0, 8640.0, 12960.0]
    assert (a.doc.si["physics"]["flow"]["soil_model"]["saturated_hydraulic_conductivity"]
            == b.doc.si["physics"]["flow"]["soil_model"]["saturated_hydraulic_conductivity"] == 9.22e-5)
    assert arrays_identical(a, b)
    assert_notes(b)


# ----------------------------------------------------------------------------- K7 (refusals)

def edit(data, path, value=None, delete=False):
    node = data
    for key in path[:-1]:
        node = node[key]
    if delete:
        del node[path[-1]]
    else:
        node[path[-1]] = value
    return data


def ex(*path, value=None, delete=False):
    return lambda: edit(example(), path, value, delete)


def ex_entry(**changes):
    def build():
        data = example()
        for k, v in changes.items():
            if v is None:
                del data["physics"]["flow"][k]
            else:
                data["physics"]["flow"][k] = v
        return data
    return build


def region(*path, value=None, delete=False):
    return lambda: edit(region_document(), path, value, delete)


def steady_entry(**changes):
    def build():
        data = fd_document(10)
        for k, v in changes.items():
            if v is None:
                del data["physics"]["column"][k]
            else:
                data["physics"]["column"][k] = v
        return data
    return build


def two_components():
    data = region_document()
    comps = data["geometry"]["components"]
    comps["second"] = copy.deepcopy(comps["ground"])
    return data


def interface_selection():
    data = region_document()
    data["geometry"]["components"]["ground"]["selections"] = {"lens_rim": {"boundary": {"between": ["lens",
                                                                                                    "background"]}}}
    data["physics"]["ground"]["prescribed_pressure_head"]["lens_rim"] = "-1 m"
    return data


def strip_selection(**physics):
    """The region document with a selection on the strip (the edges of the tag inlet), and ``physics`` replacing its
    boundary keys."""
    data = region_document()
    data["geometry"]["components"]["ground"]["selections"] = {"strip_line": {"boundary": {"feature": "strip"}}}
    entry = data["physics"]["ground"]
    for key in ("prescribed_pressure_head", "inward_volumetric_flux"):
        entry.pop(key)
    entry.update(physics)
    return data


def void_side():
    """The right side borders a void only: the name has no mesh edge."""
    data = region_document()
    data["geometry"]["components"]["ground"]["features"].append(
        {"name": "wall", "type": "rect", "x": 1.9, "y": 0, "w": 0.1, "h": 1, "material": None})
    data["physics"]["ground"]["seepage_face"] = ["right"]
    return data


def saturated_start():
    data = example()
    flow = data["physics"]["flow"]
    del flow["initial_water_table"], flow["seepage_face"]
    flow["initial_pressure_head"] = "0 m"
    return data


def two_physics():
    data = example()
    data["physics"]["second"] = copy.deepcopy(data["physics"]["flow"])
    return data


def g2_document(**physics):
    """The engine's G2 case as a document: a step that fails after its halvings."""
    entry = {"soil_model": dict(CELIA_DOC), "gravity_direction": [0, -1], "initial_pressure_head": "-10 m",
             "prescribed_pressure_head": {"top": "-0.75 m"}, "iteration_limit": 2, "step_halvings": 1, **physics}
    return rectangle("A step that fails after its halvings", 0.005, 1, (1, 200), entry, [0, 3600])


TA = table("min", [0, 120, 125, 360], "mm/h", [10, 10, 0, 0])
PRE_SOLVE = [
    ("R1 format 0.2", ex("openphysics", value="0.2"), ("E-FORMAT",), "openphysics"),
    ("R2 axisymmetric component", region("geometry", "components", "ground", "dimension", value="axisymmetric"),
     ("E-CONTRACT",), "geometry.components.ground.dimension"),
    ("R2 two components", two_components, ("E-CONTRACT",), "geometry"),
    ("R3 depth of a rectangle", ex("geometry", "depth", value="1 m"), ("E-CONTRACT",), "geometry.depth"),
    ("R3 depth of a component", region("geometry", "components", "ground", "depth", value="1 m"), ("E-CONTRACT",),
     "geometry.components.ground.depth"),
    ("R4 no subdivision_count", ex("mesh", "subdivision_count", delete=True), ("E-KEY-MISSING",),
     "mesh.subdivision_count"),
    ("R5 another rectangle mesh key", ex("mesh", "element_size", value="0.1 m"), ("E-KEY-UNKNOWN",),
     "mesh.element_size"),
    ("R6 a zero count", ex("mesh", "subdivision_count", value=[0, 10]), ("E-DOMAIN",), "mesh.subdivision_count"),
    ("R6 too many triangles", ex("mesh", "subdivision_count", value=[1000, 1000]), ("E-DOMAIN",),
     "mesh.subdivision_count"),
    ("R7 rectangle with materials", ex("materials", value={"sand": {"soil_model": dict(CELIA_DOC)}}),
     ("E-CONTRACT",), "materials"),
    ("R8 rectangle without soil_model", ex_entry(soil_model=None), ("E-PROPERTY-MISSING",),
     "physics.flow.soil_model"),
    ("R9 soil_model on a region entry", region("physics", "ground", "soil_model", value=dict(CELIA_DOC)),
     ("E-CONTRACT",), "physics.ground.soil_model"),
    ("R9 specific_storage on a region entry", region("physics", "ground", "specific_storage", value="1e-4 1/m"),
     ("E-CONTRACT",), "physics.ground.specific_storage"),
    ("R10 no background material", region("geometry", "components", "ground", "background", value={"material": None}),
     ("E-KEY-MISSING",), "geometry.components.ground.background.material"),
    ("R11 material not in materials", region("geometry", "components", "ground", "background", "material",
                                             value="loam"),
     ("E-MATERIAL-UNKNOWN",), "geometry.components.ground.background.material"),
    ("R12 a physmat material", region("geometry", "components", "ground", "background", "material",
                                      value="physmat:SiO2"),
     ("E-CONTRACT",), "geometry.components.ground.background.material"),
    ("R13 material without soil_model", region("materials", "sand", "soil_model", delete=True),
     ("E-PROPERTY-MISSING",), "materials.sand.soil_model"),
    ("R14 soil_model without type", ex("physics", "flow", "soil_model", "type", delete=True), ("E-KEY-MISSING",),
     "physics.flow.soil_model.type"),
    ("R15 unknown law", ex("physics", "flow", "soil_model", "type", value="brooks_corey"),
     ("E-VALUE", "E-VALUE-FORM"), "physics.flow.soil_model.type"),
    ("R16 van Genuchten without alpha", ex("physics", "flow", "soil_model", "van_genuchten_alpha", delete=True),
     ("E-PROPERTY-MISSING",), "physics.flow.soil_model.van_genuchten_alpha"),
    ("R16 Gardner without alpha", region("materials", "clay", "soil_model", "gardner_alpha", delete=True),
     ("E-PROPERTY-MISSING",), "materials.clay.soil_model.gardner_alpha"),
    ("R17 a Gardner parameter in a van Genuchten soil", ex("physics", "flow", "soil_model", "gardner_alpha",
                                                           value="1 1/m"),
     ("E-UNREAD",), "physics.flow.soil_model.gardner_alpha"),
    ("R17 pore_connectivity in a Gardner soil", region("materials", "clay", "soil_model", "pore_connectivity",
                                                       value=0.5),
     ("E-UNREAD",), "materials.clay.soil_model.pore_connectivity"),
    ("R18 n = 1", ex("physics", "flow", "soil_model", "van_genuchten_exponent", value=1), ("E-DOMAIN",),
     "physics.flow.soil_model.van_genuchten_exponent"),
    ("R18 alpha below 0", ex("physics", "flow", "soil_model", "van_genuchten_alpha", value="-1 1/m"), ("E-DOMAIN",),
     "physics.flow.soil_model.van_genuchten_alpha"),
    ("R18 Ks 0", ex("physics", "flow", "soil_model", "saturated_hydraulic_conductivity", value="0 m/s"),
     ("E-DOMAIN",), "physics.flow.soil_model.saturated_hydraulic_conductivity"),
    ("R18 theta_s above 1", ex("physics", "flow", "soil_model", "saturated_water_content", value=1.2), ("E-DOMAIN",),
     "physics.flow.soil_model.saturated_water_content"),
    ("R18 negative storage", region("materials", "clay", "specific_storage", value="-1e-4 1/m"), ("E-DOMAIN",),
     "materials.clay.specific_storage"),
    ("R19 theta_r above theta_s", ex("physics", "flow", "soil_model", "residual_water_content", value=0.4),
     ("E-DOMAIN",), "physics.flow.soil_model.residual_water_content"),
    ("R20 alpha without its unit", ex("physics", "flow", "soil_model", "van_genuchten_alpha", value=3.35),
     ("E-UNIT-MISSING", "E-VALUE-FORM"), "physics.flow.soil_model.van_genuchten_alpha"),
    ("R20 alpha in 1/s", ex("physics", "flow", "soil_model", "van_genuchten_alpha", value="3.35 1/s"),
     ("E-UNIT-DIMENSION", "E-UNIT-UNKNOWN"), "physics.flow.soil_model.van_genuchten_alpha"),
    ("R21 no gravity_direction", ex_entry(gravity_direction=None), ("E-KEY-MISSING",),
     "physics.flow.gravity_direction"),
    ("R22 three gravity components", ex_entry(gravity_direction=[0, -1, 0]), ("E-VALUE-FORM",),
     "physics.flow.gravity_direction"),
    ("R23 gravity not a unit vector", ex_entry(gravity_direction=[0, -0.5]), ("E-DOMAIN",),
     "physics.flow.gravity_direction"),
    *[(f"R24 {key}", ex_entry(**{key: value}), ("E-KEY-UNKNOWN",), f"physics.flow.{key}")
      for key, value in (("gravitational_acceleration", ["0 m/s^2", "-9.81 m/s^2"]), ("rain", {"top": "1 mm/h"}),
                         ("outward_volumetric_flux", {"top": "1e-6 m/s"}),
                         ("prescribed_pore_pressure", {"top": "0 Pa"}), ("prescribed_pressure", {"top": "0 Pa"}),
                         ("initial_pore_pressure", "0 Pa"))],
    *[(f"R25 {key}", ex_entry(**{key: value}), ("E-CONTRACT",), f"physics.flow.{key}")
      for key, value in (("element_order", 1), ("time_integration", "backward_euler"), ("mass", "lumped"),
                         ("fluid_source_density", "0 1/s"))],
    ("R26 not a boundary name (map)", ex_entry(rainfall_rate={"roof": "1 mm/h"}), ("E-SELECTION-UNKNOWN",),
     "physics.flow.rainfall_rate.roof"),
    ("R26 not a boundary name (list)", ex_entry(seepage_face=["ditch"]), ("E-SELECTION-UNKNOWN",),
     "physics.flow.seepage_face[0]"),
    ("R27 an interface selection", interface_selection, ("E-CONTRACT",),
     "physics.ground.prescribed_pressure_head.lens_rim"),
    ("R28 one name under two keys", ex_entry(inward_volumetric_flux={"top": "1e-6 m/s"}), ("E-CONTRACT",),
     "physics.flow.rainfall_rate.top"),
    ("R28 a name listed twice", ex_entry(seepage_face=["right", "right"]), ("E-CONTRACT",),
     "physics.flow.seepage_face[1]"),
    ("R28 two names with different heads on one edge",
     lambda: strip_selection(prescribed_pressure_head={"inlet": "-0.5 m", "strip_line": "-0.4 m"}), ("E-CONTRACT",),
     "physics.ground.prescribed_pressure_head.strip_line"),
    ("R29 a name without mesh edges", void_side, ("E-SELECTION-UNKNOWN",), "physics.ground.seepage_face[0]"),
    ("R30 a one-point table", ex("physics", "flow", "rainfall_rate", "top",
                                 value=table("min", [0], "mm/h", [10])), ("E-VALUE-FORM",),
     "physics.flow.rainfall_rate.top"),
    ("R30 table lengths differ", ex("physics", "flow", "rainfall_rate", "top",
                                    value=table("min", [0, 120, 360], "mm/h", [10, 10, 0, 0])), ("E-VALUE-FORM",),
     "physics.flow.rainfall_rate.top"),
    ("R30 a list per time", ex("physics", "flow", "rainfall_rate", "top",
                               value=table("min", [0, 360], "mm/h", [[10], [0]])), ("E-VALUE-FORM",),
     "physics.flow.rainfall_rate.top"),
    ("R31 table times not increasing", ex("physics", "flow", "rainfall_rate", "top",
                                          value=table("min", [0, 120, 120, 360], "mm/h", [10, 10, 0, 0])),
     ("E-DOMAIN",), "physics.flow.rainfall_rate.top.time"),
    ("R32 another table key", ex("physics", "flow", "rainfall_rate", "top", value={**TA, "interpolation": "linear"}),
     ("E-KEY-UNKNOWN",), "physics.flow.rainfall_rate.top.interpolation"),
    ("R33 a table in a steady study", steady_entry(inward_volumetric_flux={"top": table("s", [0, 1], "m/s",
                                                                                         [0, 1e-6])}),
     ("E-VALUE-FORM",), "physics.column.inward_volumetric_flux.top"),
    ("R34 negative rain", ex_entry(rainfall_rate={"top": "-1 mm/h"}), ("E-DOMAIN",), "physics.flow.rainfall_rate.top"),
    ("R34 a negative table value", ex("physics", "flow", "rainfall_rate", "top",
                                      value=table("min", [0, 360], "mm/h", [10, -1])), ("E-DOMAIN",),
     "physics.flow.rainfall_rate.top"),
    ("R35 rain without gravity", ex_entry(gravity_direction=[0, 0]), ("E-CONTRACT",), "physics.flow.rainfall_rate"),
    ("R36 rain on a surface that faces down", ex_entry(gravity_direction=[0, 1]), ("E-CONTRACT",),
     "physics.flow.rainfall_rate.top"),
    ("R37 free drainage facing up", steady_entry(gravity_direction=[0, 1]), ("E-CONTRACT",),
     "physics.column.free_drainage[0]"),
    ("R38 no initial state", ex_entry(initial_water_table=None), ("E-KEY-MISSING",),
     "physics.flow.initial_pressure_head"),
    ("R38 both initial forms", ex_entry(initial_pressure_head="-1 m"), ("E-CONTRACT",),
     "physics.flow.initial_pressure_head"),
    ("R39 a saturated start without a level", saturated_start, ("E-CONTRACT",), "physics.flow.initial_pressure_head"),
    ("R42 a steady study without a level", steady_entry(free_drainage=None), ("E-CONTRACT",), "physics.column"),
    ("R43 another study type", ex("study", value={"type": "steady"}), ("E-CONTRACT", "E-VALUE-FORM"), "study.type"),
    ("R43 transient without time", ex("study", value={"type": "transient"}), ("E-KEY-MISSING",), "study.time"),
    ("R43 too many instants", ex("study", "time", "values", value=list(range(20002))), ("E-DOMAIN",), "study.time"),
    ("R43 times not increasing", ex("study", "time", "values", value=[0, 5, 5, 10]), ("E-CONTRACT",), "study.time"),
    ("R44 nonlinear_solver in a steady study", steady_entry(nonlinear_solver="newton"), ("E-CONTRACT",),
     "physics.column.nonlinear_solver"),
    ("R44 step_halvings in a steady study", steady_entry(step_halvings=2), ("E-CONTRACT",),
     "physics.column.step_halvings"),
    ("R44 continuation_steps in a transient study", ex_entry(continuation_steps=2), ("E-CONTRACT",),
     "physics.flow.continuation_steps"),
    ("R45 an unknown solver", ex_entry(nonlinear_solver="anderson"), ("E-VALUE", "E-VALUE-FORM"),
     "physics.flow.nonlinear_solver"),
    ("R45 iteration_limit 0", ex_entry(iteration_limit=0), ("E-DOMAIN",), "physics.flow.iteration_limit"),
    ("R45 head_tolerance 0", ex_entry(head_tolerance="0 m"), ("E-DOMAIN",), "physics.flow.head_tolerance"),
    ("R46 plots", ex("results", "plots", value=True), ("E-CONTRACT",), "results.plots"),
    ("R48 an unknown key", ex_entry(colour="red"), ("E-KEY-UNKNOWN",), "physics.flow.colour"),
    ("R49 two physics entries", two_physics, ("E-CONTRACT",), "physics"),
]


def found_diagnostics(exc):
    return [(d.code, d.path) for d in getattr(exc, "diagnostics", ())] or [(exc.code, exc.path)]


def at(path, prefix):
    return path == prefix or path.startswith(prefix + ".") or path.startswith(prefix + "[")


@pytest.mark.parametrize("build, codes, path", [(b, c, p) for _n, b, c, p in PRE_SOLVE],
                         ids=[n for n, *_rest in PRE_SOLVE])
def test_k7_refusals_before_the_solve(build, codes, path, monkeypatch):
    def fail(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "solve_richards", fail)
    monkeypatch.setattr(engine, "solve_steady_richards", fail)
    with pytest.raises(DocumentError) as info:
        solved(build())
    found = found_diagnostics(info.value)
    assert any(c in codes and at(p or "", path) for c, p in found), found


def test_k7_r47_fields_above_the_limit(monkeypatch):
    monkeypatch.setattr(richards2d, "MAXIMUM_FIELD_BYTES", 1000)
    monkeypatch.setattr(engine, "solve_richards", lambda *a, **k: (_ for _ in ()).throw(AssertionError))
    with pytest.raises(DocumentError) as info:
        solved(example())
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.flow")
    assert richards2d.field_bytes(72, 231, 400) == 8 * 73 * (3 * 231 + 2 * 400) + 73 * 231


def test_k7_r40_a_step_that_fails_after_its_halvings_is_e_domain(tmp_path):
    # Picard named: the default is Newton from the engine's amendment 3 (15.5); the Picard refusal names Newton
    with pytest.raises(DocumentError) as info:
        solved(g2_document(nonlinear_solver="picard"))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.column")
    message = str(info.value)
    assert "did not converge" in message and ("t = 1800.0 s" in message or "t = 3600.0 s" in message), message
    assert 'nonlinear_solver="newton" may converge' in message
    assert not any(tmp_path.iterdir())


def test_k7_r41_a_steady_solve_that_does_not_converge_is_e_domain():
    with pytest.raises(DocumentError) as info:
        solved(lay_document(0.05, iteration_limit=1))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.layers")
    assert "continuation step" in str(info.value)


def test_k7_r50_two_heads_at_a_shared_corner_are_the_engine_s_refusal():
    data = steady_entry(free_drainage=None, prescribed_pressure_head={"bottom": "0 m", "left": "-1 m"})()
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert (info.value.code, info.value.path) == ("E-CONTRACT", "physics.column")


def test_k7_two_flux_names_on_one_edge_are_the_engine_s_refusal():
    # amendment 2, 14.5: rain on the tag and a flux on a selection of the same edges would add up there
    data = strip_selection(rainfall_rate={"inlet": "1 mm/h"}, inward_volumetric_flux={"strip_line": "1e-7 m/s"})
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert (info.value.code, info.value.path) == ("E-CONTRACT", "physics.ground")
    assert "'inlet'" in str(info.value) and "'strip_line'" in str(info.value)


@pytest.mark.parametrize("error, code", [
    (RichardsConvergenceError("any words"), "E-DOMAIN"),
    # the old message form of a failed step, raised as a plain ValueError: no message prefix decides the code
    (ValueError("solve_richards: the step to t = 300.0 s failed after 8 halvings: stub"), "E-CONTRACT"),
    (ValueError("solve_steady_richards: no converged solution at continuation step 1 of 4: stub"), "E-CONTRACT")])
def test_k7_the_code_follows_the_exception_class(error, code, monkeypatch):
    def stub(*_a, **_k):
        raise error
    monkeypatch.setattr(engine, "solve_richards", stub)
    with pytest.raises(DocumentError) as info:
        solved(short_example(2))
    assert (info.value.code, info.value.path) == (code, "physics.flow")


# ----------------------------------------------------------------------------- K9b, K9c (diagnostics)

def ponding_column():
    """The Celia sand, 0.05 x 1 m, rain 2 Ks on top over a no-flow base, from h = -1 m: 10 steps of 60 s (Newton).
    The run stops at 600 s, when about 0.11 m of the column's 0.19 m of pore space has filled (an hour, as first
    registered, would fill the whole column, which then has no solution with S_s = 0)."""
    return rectangle("Rain above Ks on a sand column", 0.05, 1, (1, 20),
                     {"soil_model": dict(CELIA_DOC), "gravity_direction": [0, -1], "initial_pressure_head": "-1 m",
                      "rainfall_rate": {"top": "1.844e-4 m/s"}, "nonlinear_solver": "newton"},
                     [60 * k for k in range(11)])


def test_k9b_ponding_note_says_the_flux_is_forced(record_property):
    result = solved(ponding_column())
    s = result.summary()
    warned = [d for d in result.doc.diagnostics if d.code == "W-RICHARDS-PONDING"]
    assert [d.path for d in warned] == ["physics.column.rainfall_rate.top"]
    message = warned[0].message
    assert "still forced in" in message and "not physical" in message and "not estimated" in message
    heads = np.asarray(result.solved.infiltration_head["top"], dtype=float)
    above = [k for k in range(len(heads)) if np.isfinite(heads[k]) and heads[k] > 10 * 1e-8]
    record = s["ponding"]["top"]
    assert record["key"] == "rainfall_rate" and record["steps"] == len(above) > 0
    assert record["first_time"]["value"] == float(result.solved.time[above[0]])
    assert record["maximum_pressure_head"]["value"] == float(max(heads[k] for k in above))
    assert any(w.startswith("infiltration on inward_volumetric_flux tag 'top'") for w in s["engine_warnings"])
    report(record_property, "k9b", {"steps_ponded": len(above), "largest_head_m": record["maximum_pressure_head"]})
    assert_balances(s, record_property, "k5c_k9b")
    assert_notes(result)


def test_k9b_ponding_is_silent_for_an_upward_flux_through_the_bottom(record_property):
    # amendment 2, 14.9: a water table at 0.3 m, an inward flux through the bottom (its edge faces down), six steps
    data = rectangle("An upward flux into a water table", 0.05, 1, (1, 20),
                     {"soil_model": dict(CELIA_DOC), "gravity_direction": [0, -1],
                      "initial_water_table": ["0 m", "0.3 m"], "inward_volumetric_flux": {"bottom": "1e-6 m/s"}},
                     [600 * k for k in range(7)])
    result = solved(data)
    assert float(np.max(result.solved.max_flux_tag_head["bottom"])) > 1e-7
    assert not [d for d in result.doc.diagnostics if d.code == "W-RICHARDS-PONDING"]
    assert result.summary()["ponding"] == {}
    assert_balances(result.summary(), record_property, "k5c_upward_flux")
    assert_notes(result)


def test_k9c_front_note_on_a_coarse_dry_column(record_property):
    # the engine's WF case as a document: the Celia sand from h = -100 m, top head 0, nz = 10, 15 steps of 60 s.
    # Post hoc, after the first run: the case first took 24 steps of 1 h, the setup the engine's WF dropped after its
    # own first run (the column fills within the first hour and leaves no front: front_resolution measured 0.0 here).
    # It now follows the engine's WF case; the threshold 0.5 is unchanged.
    data = rectangle("A wetting front on a coarse grid", 0.1, 1, (1, 10),
                     {"soil_model": dict(CELIA_DOC), "gravity_direction": [0, -1], "initial_pressure_head": "-100 m",
                      "prescribed_pressure_head": {"top": "0 m"}, "nonlinear_solver": "newton"},
                     [60 * k for k in range(16)])
    result = solved(data)
    report(record_property, "k9c_front", float(result.solved.front_resolution))
    report(record_property, "k9c_front_conductivity_ratio", float(result.solved.front_conductivity_ratio))
    assert not [d for d in result.doc.diagnostics if d.code == "W-RICHARDS-FRONT"]
    assert result.infiltrates_unsaturated() and [d.path for d in result.doc.diagnostics if d.code == "W-RICHARDS-FRONT-RESOLUTION"] == [
        f"physics.{richards2d._entry(result.doc)[0]}.prescribed_pressure_head.top"]
    assert_notes(result)


def vg2d_document():
    """The engine's VG2D case on the region route (VG2D-D): Celia sand 1 x 0.6 m from h = -2 m, 0.1 Ks on a patch
    0.4 <= x <= 0.6 of the top, free drainage at the bottom, 24 steps of 300 s, Picard (named in the document since
    Newton became the engine's default, amendment 3, 15.5)."""
    return {"openphysics": "0.3", "name": "A patch of inflow into dry sand",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.6}, "background": {"material": "sand"},
                "features": [{"name": "patch_line", "type": "segment", "points": [[0.4, 0.6], [0.6, 0.6]]}],
                "boundary_tags": [{"tag": "patch", "select": {"boundary": {"feature": "patch_line"}}}]}}},
            "materials": {"sand": {"soil_model": dict(CELIA_DOC)}},
            "physics": {"box": {"type": "flow.richards2d", "gravity_direction": [0, -1],
                                "inward_volumetric_flux": {"patch": "9.22e-6 m/s"}, "free_drainage": ["bottom"],
                                "initial_pressure_head": "-2 m", "nonlinear_solver": "picard"}},
            "mesh": {"element_size": "0.025 m"},
            "study": {"type": "transient", "time": {"unit": "s", "values": [300 * k for k in range(25)]}},
            "results": {"save_fields": False, "plots": False}}


def test_k9c_substeps_note_on_vg2d_d(record_property):
    result = solved(vg2d_document())
    halved = assert_notes(result)
    report(record_property, "k9c_vg2d_d", {"halved": halved,
                                           "largest_substeps": int(np.max(result.solved.substeps)),
                                           "triangles": int(len(result.mesh.triangles))})
    iterations(record_property, "k9c", result)
    assert_balances(result.summary(), record_property, "k5c_vg2d_d")


# ----------------------------------------------------------------------------- G (determinism)

def digest(result, folder):
    """sha256 of the saved summary (timing removed) and of the fields.npz arrays."""
    saved = result.save(folder)
    summary = json.loads((saved / "summary.json").read_text(encoding="utf-8"))
    summary.pop("timing", None)
    with np.load(saved / "fields.npz", allow_pickle=False) as z:
        arrays = b"".join(z[k].tobytes() for k in sorted(z.files) if k != "metadata_json")
    return (hashlib.sha256(json.dumps(summary, sort_keys=True).encode()).hexdigest(),
            hashlib.sha256(arrays).hexdigest())


def fresh_digests(folder):
    return [digest(solved(example()), folder / "example"), digest(solved(region_document()), folder / "region")]


def test_g_determinism(tmp_path):
    first = fresh_digests(tmp_path / "a")
    second = fresh_digests(tmp_path / "b")
    script = ("import sys, pathlib; sys.path.insert(0, %r); import test_richards2d as t; "
              "print(*[x for pair in t.fresh_digests(pathlib.Path(%r)) for x in pair])" % (str(HERE),
                                                                                            str(tmp_path / "c")))
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", PYTHONPATH=os.pathsep.join(p for p in sys.path if p))
    out = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=env,
                         check=True).stdout.split()
    assert first == second
    assert [x for pair in first for x in pair] == out[-4:]


# ----------------------------------------------------------------------------- the API around the kind

def test_engine_options_record_the_engine_defaults(example_run):
    import inspect
    options = example_run.summary()["engine_options"]
    defaults = inspect.signature(solve_richards).parameters
    assert options == {k: defaults[k].default for k in richards2d.TRANSIENT_OPTIONS}
    assert not set(richards2d.TRANSIENT_OPTIONS) & set(example_run.solver_arguments)


def test_rain_projection_and_table_callbacks():
    rain = richards2d.rain_value(2.0, DOWN)
    normals = np.array([[0.0, 1.0], [1.0, 0.0], [0.0, -1.0], [-math.sqrt(0.5), math.sqrt(0.5)]])
    assert rain(np.zeros((4, 2)), normals).tolist() == [2.0, 0.0, 0.0, 2.0 * math.sqrt(0.5)]
    assert engine._required_positionals(rain) == 2                       # no time: taken as it is
    head = richards2d.head_value({"time": [0.0, 10.0], "values": [-1.0, 1.0]})
    flux = richards2d.flux_value({"time": [0.0, 10.0], "values": [0.0, 1.0]})
    assert engine._required_positionals(head) == 2 and isinstance(flux, richards2d.TableFlux)
    assert head(np.zeros((3, 2)), 20.0).tolist() == [1.0, 1.0, 1.0]          # held at the ends
    assert flux(np.zeros((2, 2)), np.zeros((2, 2)), 5.0).tolist() == [0.5, 0.5]
    assert richards2d.head_value(-0.5) == -0.5 and richards2d.flux_value("1e-6") == 1e-6


def test_fields_and_layout_of_the_example(example_run):
    a = example_run.arrays()
    assert set(a) == {"node_coordinates", "triangles", "time", "pressure_head", "hydraulic_head", "water_content",
                      "degree_of_saturation", "darcy_velocity", "seepage_active"}
    assert a["seepage_active"].shape == (73, 231) and a["seepage_active"].dtype == bool
    s = example_run.summary()
    assert s["result_format"] == "flow.richards2d-result-v1" and s["field_layout"] == "flow.richards2d-p1-v1"
    assert s["field_units"]["degree_of_saturation"] == "1" and s["field_units"]["pressure_head"] == "m"
    right = example_run.solved.seepage_nodes["right"]
    counts = s["seepage"]["right"]["active_nodes"]
    assert counts == [int(np.sum(a["seepage_active"][k][right])) for k in range(73)]
    assert isinstance(example_run.solved, RichardsResult)
    assert s["front_resolution"] == float(example_run.solved.front_resolution)
    assert s["front_conductivity_ratio"] == float(example_run.solved.front_conductivity_ratio)
    assert s["engine_warnings"] == list(example_run.solved.warnings)


# ------------------------------------------------------------------------------------------------ amendment 3 of the engine
def _cli(*args):
    import contextlib
    import io
    from simcase.cli import main
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


@pytest.mark.parametrize("accepted", [False, True])
def test_st_strict_refuses_an_unacknowledged_ponding_warning(accepted, tmp_path):
    """15.4 ST: --strict exits 3 on the ponding case; with accept for W-RICHARDS-PONDING it exits 0 and the diagnostic
    carries the reason."""
    data = ponding_column()
    if accepted:
        data["physics"]["column"]["accept"] = {"W-RICHARDS-PONDING": "the head on top is not read"}
    path = tmp_path / "ponding.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    code, _out, err = _cli("run", path, "--strict", "--out", tmp_path / "out")
    assert code == (0 if accepted else 3), err
    if not accepted:
        assert "W-RICHARDS-PONDING" in err
    result = solved(data)
    found = [d for d in result.doc.diagnostics if d.code == "W-RICHARDS-PONDING"]
    assert len(found) == 1 and found[0].acknowledged == ("the head on top is not read" if accepted else None)


def head_on_side(gravity):
    return rectangle("A head held on a side", 0.5, 1, (5, 10),
                     {"soil_model": dict(CELIA_DOC), "gravity_direction": gravity, "initial_pressure_head": "-1 m",
                      "prescribed_pressure_head": {"left": "-0.5 m", "top": "-0.5 m"}}, [0, 60])


@pytest.mark.parametrize("gravity, expected, span", [([0, -1], ["physics.column.prescribed_pressure_head.left"], "1 m"),
                                                     ([-1, 0], ["physics.column.prescribed_pressure_head.top"], "0.5 m"),
                                                     ([0, 0], [], None)])
def test_head_not_level_on_a_side_that_spans_a_height(gravity, expected, span):
    """15.4: W-RICHARDS-HEAD-NOT-LEVEL at a prescribed head whose side spans a height along g_hat; silent on a level
    side and without gravity."""
    result = solved(head_on_side(gravity))
    found = [d for d in result.doc.diagnostics if d.code == "W-RICHARDS-HEAD-NOT-LEVEL"]
    assert [d.path for d in found] == expected
    if expected:
        assert f"spans {span}" in found[0].message and "not a pool" in found[0].message


def test_ev_an_evaporation_the_soil_cannot_supply_is_e_domain_at_the_flux():
    """15.3 EV through the document: 5 mm/day out of a silt column for 5 days is E-DOMAIN at the flux name."""
    silt = {"type": "van_genuchten_mualem", "residual_water_content": 0.034, "saturated_water_content": 0.46,
            "van_genuchten_alpha": "1.6 1/m", "van_genuchten_exponent": 1.37,
            "saturated_hydraulic_conductivity": "6.944444444444445e-7 m/s", "pore_connectivity": 0.5}
    data = rectangle("Evaporation from silt", 0.01, 0.5, (1, 50),
                     {"soil_model": silt, "gravity_direction": [0, -1], "initial_pressure_head": "-1 m",
                      "inward_volumetric_flux": {"top": "-5.787037037037037e-8 m/s"}},
                     [5 * 86400 * k / 120 for k in range(121)])
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.column.inward_volumetric_flux.top")
    assert "cannot supply that evaporation" in str(info.value)


# ------------------------------------------------------------------------------------------------ air entry
CLAY_DOC = {"type": "van_genuchten_mualem", "residual_water_content": 0.068, "saturated_water_content": 0.38,
            "van_genuchten_alpha": "0.8 1/m", "van_genuchten_exponent": 1.09,
            "saturated_hydraulic_conductivity": "0.048 m/day", "pore_connectivity": 0.5}


def clay_document(air=None, cells=40, steps=60):
    model = dict(CLAY_DOC)
    if air is not None:
        model["air_entry_head"] = air
    return rectangle("The review's clay with an air-entry head", 2.0 / cells, 2.0, (1, cells),
                     {"soil_model": model, "gravity_direction": [0, -1], "initial_pressure_head": "-3 m",
                      "prescribed_pressure_head": {"top": "0 m"}, "free_drainage": ["bottom"]},
                     [43200.0 * k / steps for k in range(steps + 1)])


@pytest.mark.parametrize("air", ["-2 cm", "-0.02 m"])
def test_ae13_ae14_the_air_entry_head_through_the_document(air):
    result = solved(clay_document(air))
    soil = result.solver_arguments["soil"]
    assert soil.air_entry_head == -0.02
    mesh = result.mesh
    direct = engine.solve_richards(mesh, **{**result.solver_arguments})
    assert result.solved.pressure_head.tobytes() == direct.pressure_head.tobytes()
    assert result.solved.water_content.tobytes() == direct.water_content.tobytes()
    assert result.solved.stored_water_per_depth.tobytes() == direct.stored_water_per_depth.tobytes()
    for tag in direct.outward_flow_rate_per_depth:
        assert (result.solved.outward_flow_rate_per_depth[tag].tobytes()
                == direct.outward_flow_rate_per_depth[tag].tobytes())


def test_ae15_the_air_entry_head_refusals():
    with pytest.raises(DocumentError) as info:
        solved(clay_document("-20 cm"))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.column.soil_model.air_entry_head")
    assert "different soil model" in str(info.value)
    with pytest.raises(DocumentError) as info:
        solved(clay_document("1 cm"))
    assert info.value.path.endswith("air_entry_head")
    gardner = clay_document()
    gardner["physics"]["column"]["soil_model"] = dict(FD_DOC, air_entry_head="-2 cm")
    with pytest.raises(DocumentError) as info:
        solved(gardner)
    assert (info.value.code, info.value.path) == ("E-UNREAD", "physics.column.soil_model.air_entry_head")


def test_ae16_the_kind_refusal_names_the_air_entry_head():
    # the review's clay at 40 cells and 200 steps completes since the near-saturation map of Newton's step (post hoc),
    # so the refusal is forced: one iteration and no halving
    data = clay_document(None, cells=40, steps=200)
    data["physics"]["column"].update({"iteration_limit": 1, "step_halvings": 0})
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert info.value.code == "E-DOMAIN" and "air_entry_head" in str(info.value)


def test_fn1_the_front_info_says_what_rain_leaves_open():
    """Review 4 (post hoc): a run that takes water into unsaturated soil without resolution_check carries
    I-RICHARDS-FRONT-NOT-JUDGED at the physics entry; under rain the amount is given, and the text says what a coarse mesh moves."""
    result = solved(short_example(4))
    info = [d for d in result.doc.diagnostics if d.code == "I-RICHARDS-FRONT-NOT-JUDGED"]
    assert len(info) == 1 and info[0].path == "physics.flow" and info[0].severity == "info"
    assert "the given flux fixes how much water enters" in info[0].message and result.fronts == {}


def test_fn2_no_front_info_without_infiltration_into_unsaturated_soil():
    data = rectangle("At rest", 0.1, 1.0, (2, 20), {"soil_model": dict(CELIA_DOC), "gravity_direction": [0, -1],
                                                    "initial_water_table": ["0 m", "0.5 m"]}, [0, 60, 120])
    result = solved(data)
    assert not result.infiltrates_unsaturated()
    assert not [d for d in result.doc.diagnostics if d.code == "I-RICHARDS-FRONT-NOT-JUDGED"]
    # review 4 (post hoc): a closed column at rest reads its round-off, not -1.0
    assert float(np.max(np.abs(result.summary()["fluid_balance_residual"]["values"]))) <= 1e-6


@pytest.mark.parametrize("names, sideways", [(("left",), 20), (("left", "top"), 20), (("top",), 0)])
def test_rs1_rain_on_a_vertical_side_is_named(names, sideways):
    """Review 4 (post hoc): rain on an edge along gravity is zero, and the name says so (an info at the name)."""
    flow = {"soil_model": dict(CELIA_DOC), "gravity_direction": [0, -1], "initial_water_table": ["0 m", "0.5 m"],
            "prescribed_pressure_head": {"bottom": "0.5 m"}, "rainfall_rate": {}}
    data = rectangle("Rain on a side", 0.1, 1.0, (2, 20), flow, [0, 60])
    for name in names:
        flow["rainfall_rate"][name] = "1e-6 m/s"
    result = solved(data)
    info = [d for d in result.doc.diagnostics if d.code == "I-RICHARDS-RAIN-SIDEWAYS"]
    if not sideways:
        assert not info
        return
    assert [d.path for d in info] == ["physics.column.rainfall_rate.left"]
    assert f"{sideways} of {sideways} edges of 'left'" in info[0].message
    assert "takes no rain at all" in info[0].message
    assert float(result.solved.cumulative_inflow_per_depth["left"][-1]) == 0.0


def curved_document(study):
    """A Celia sand with a round Gardner lens and a round void (curved borders), the water table at the bottom held by
    a head of 0 m there, every other side closed."""
    return {"openphysics": "0.3", "name": "Sand with a round lens and a round void",
            "geometry": {"version": 1, "components": {"ground": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 1}, "background": {"material": "sand"},
                "features": [{"name": "lens", "type": "circle", "cx": 0.6, "cy": 0.5, "r": 0.25, "material": "clay"},
                             {"name": "hole", "type": "circle", "cx": 1.4, "cy": 0.55, "r": 0.2, "material": None}]}}},
            "materials": {"sand": {"soil_model": dict(CELIA_DOC)},
                          "clay": {"soil_model": {"type": "exponential_gardner", "residual_water_content": 0.05,
                                                  "saturated_water_content": 0.40, "gardner_alpha": "0.5 1/m",
                                                  "saturated_hydraulic_conductivity": "2e-6 m/s"}}},
            "physics": {"ground": {"type": "flow.richards2d", "gravity_direction": [0, -1],
                                   "prescribed_pressure_head": {"bottom": "0 m"},
                                   "initial_water_table": ["0 m", "0 m"]}},
            "mesh": {"element_size": "0.08 m"}, "study": study,
            "results": {"save_fields": False, "plots": False}}


@pytest.mark.parametrize("study", [{"type": "single"}, {"type": "transient", "time": {"unit": "s",
                                                                                      "values": [0, 600, 3600]}}])
def test_cv1_curved_region_borders_keep_hydrostatic_equilibrium(study, record_property):
    """Not covered by the review (post hoc): regions with curved borders. With the water table at the bottom and no
    other inflow, h = -y is the exact solution whatever the soils and the mesh; every node holds it (steady from
    h = 0; transient from h = -y, where a curved border that leaked would move it)."""
    data = curved_document(study)
    if study["type"] == "single":                       # no initial state: Newton starts from h = 0, not from h = -y
        del data["physics"]["ground"]["initial_water_table"]
    result = solved(data)
    y = np.asarray(result.mesh.nodes)[:, 1]
    heads = np.asarray(result.solved.pressure_head)
    heads = heads if heads.ndim == 1 else heads[-1]
    error = float(np.max(np.abs(heads + y)))
    names = set(result.mesh.region_names or [])
    report(record_property, f"cv1_{study['type']}", {"error_m": error, "nodes": int(len(y)), "regions": sorted(names)})
    assert len(names) == 2 and len(y) > 100
    x = np.asarray(result.mesh.nodes)[:, 0]
    assert not np.any(np.hypot(x - 1.4, y - 0.55) < 0.2 - 1e-9)          # the round void has no node inside
    assert error <= 1e-8
