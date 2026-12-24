# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.richards2d``: the atmospheric boundary and the water level of a document (the engine's atmospheric
registration, sections 4, 6.2 and 8.8, with its amendment 1, section 16; never loosened).

- AK1: the example richards_dam_rain.json equals a hand-written engine call on the same mesh (identical bytes, else
  1e-12 of the largest magnitude).
- AK2: an atmospheric rate is per unit length of the boundary and normal to it (amendment 1, 16.8 (2)): each edge of
  a flat, a sloped and a vertical name takes exactly the given rate per length (1e-12 relative), steady and over one
  step.
- AK3: units: rates in mm/h and m/s, heads and levels in m and cm give identical bytes.
- AK4: tables of rain and evaporation: the cumulative potential is the exact table integral of R - E times the edge
  lengths (1e-12 relative).
- AK5: the summary's atmospheric and water_level rows are the engine's doubles; M1 and M2 <= 1e-9 on every
  atmospheric document here.
- AK6: each refusal R51-R61 with its code and path; before the solve stage the engine is not called.
- AK7: the example's stored check (richards2d_dam_rain_values.json, written once by richards2d_dam_rain_values.py).
- AK8: I-RICHARDS-ATMOSPHERIC-LIMIT exactly when a node of the name was ponded or limited; W-RICHARDS-PONDING never on
  an atmospheric name; W-RICHARDS-HEAD-NOT-LEVEL never on a water_level_elevation name. No warning on the example,
  whose study times include its tables' times (post hoc, review; the sign-change line is AK13 of
  test_richards2d_review_atmospheric.py).
- AK9: the existing documents and their stored check are unchanged (test_richards2d.py, run beside this file).

Iteration counts are reported, never asserted.
"""
import copy
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from galerkin import richards as engine
from galerkin.richards import AtmosphericBoundary, VanGenuchtenMualem, solve_richards
from simcase import Document, DocumentError, run
from simcase.thermal_regions import build_region_mesh_03

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXAMPLE = ROOT / "examples" / "simcase" / "richards_dam_rain.json"
sys.path.insert(0, str(HERE))
import richards2d_dam_rain_values as stored_values  # noqa: E402
from test_richards2d import CELIA_DOC, compare, found_diagnostics, at  # noqa: E402

DOWN = (0.0, -1.0)
MM_H = Fraction(1, 3600000)                     # 1 mm/h in m/s, exactly


def si(text_mm_h):
    """The double the reader makes of a rate in mm/h written as ``text_mm_h``."""
    return float(Fraction(text_mm_h) * MM_H)


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def report(record_property, key, value):
    record_property(key, value)
    print(f"{key}: {value}")


def short(steps, data=None):
    """The example cut to its first ``steps`` steps."""
    data = copy.deepcopy(data or example())
    data["study"]["time"]["values"] = data["study"]["time"]["values"][:steps + 1]
    return data


def balance(result):
    """(M1, M2) of the engine's result, M2 with the runoff and the deficit in its scale (2.7)."""
    s = result.solved
    dt = np.diff(s.time)
    rates = np.array([np.asarray(v)[1:] for v in s.outward_flow_rate_per_depth.values()])
    extra = sum(np.abs(np.asarray(s.runoff_rate_per_depth[t])[1:])
                + np.abs(np.asarray(s.unmet_evaporation_rate_per_depth[t])[1:]) for t in s.atmospheric_nodes)
    w = np.asarray(s.stored_water_per_depth)
    m2 = abs(w[-1] - w[0] + math.fsum(dt * rates.sum(axis=0))) / float(np.sum(dt * (np.abs(rates).sum(axis=0) + extra)))
    return float(np.max(np.abs(s.mass_balance_residual))), m2


class Table:
    """The test's own piecewise-linear table held at both ends, with its exact integral."""

    def __init__(self, times, values):
        self.times, self.values = np.asarray(times, float), np.asarray(values, float)

    def integral(self, t0, t1):
        knots = np.concatenate([[t0], self.times[(self.times > t0) & (self.times < t1)], [t1]])
        f = np.interp(knots, self.times, self.values)
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(knots)))


class Potential:
    """R max(0, n_y) - E per unit length, gravity along -y: rain per horizontal area projected onto the edge, the
    evaporation per area of the surface (post hoc, review), with the exact integral of the two tables."""

    def __init__(self, rain, evaporation):
        self.rain, self.evaporation = rain, evaporation

    def integral(self, points, normals, t0, t1):
        up = np.maximum(np.asarray(normals, dtype=float)[:, 1], 0.0)
        return self.rain.integral(t0, t1) * up - np.full(len(points), self.evaporation.integral(t0, t1))


TIMES = [0.0, 7200.0, 7236.0]                   # 0, 2 and 2.01 h


def example_engine():
    mesh = build_region_mesh_03(Document.from_dict(example()))[0]
    loam = VanGenuchtenMualem(residual_water_content=0.078, saturated_water_content=0.43, van_genuchten_alpha=3.6,
                              van_genuchten_exponent=1.56, saturated_hydraulic_conductivity=float(
                                  Fraction("0.2496") / 86400), pore_connectivity=0.5, air_entry_head=-0.02)
    crest = Potential(Table(TIMES, [si("10"), si("10"), 0.0]), Table(TIMES, [0.0, 0.0, si("0.3")]))
    slope = Potential(Table(TIMES, [si("10"), si("10"), 0.0]), Table(TIMES, [0.0, 0.0, si("0.3")]))
    y = mesh.nodes[:, 1]
    return mesh, solve_richards(
        mesh, soil={r: loam for r in mesh.region_names}, gravity_direction=DOWN,
        time=np.insert(1800.0 * np.arange(49), 5, 7236.0),             # 30 min, and the tables' switch at 2.01 h
        initial_pressure_head=-(y - 1.8), water_level_elevation={"left": 1.8, "right": 0.3},
        atmospheric_boundary={"crest": AtmosphericBoundary(potential_inward_volumetric_flux=crest),
                              "slope": AtmosphericBoundary(potential_inward_volumetric_flux=slope)})


@pytest.fixture(scope="module")
def example_run():
    return solved(example())


def test_ak1_the_example_equals_the_engine(example_run, record_property):
    mesh, api = example_engine()
    assert np.array_equal(mesh.nodes, example_run.mesh.nodes)
    compare(example_run.solved, api, record_property, "ak1_identical_bytes")
    report(record_property, "ak1_iterations", [int(k) for k in example_run.solved.iterations])


def test_ak4_the_cumulative_potential_is_the_exact_table_integral(example_run, record_property):
    s = example_run.solved
    t = np.asarray(s.time)
    gaps = {}
    for name in ("crest", "slope"):
        edges = np.asarray(example_run.mesh.boundary_edges[name])
        nodes = np.asarray(example_run.mesh.nodes)
        length = float(np.sum(np.linalg.norm(nodes[edges[:, 1]] - nodes[edges[:, 0]], axis=1)))
        extent = float(np.sum(np.abs(nodes[edges[:, 1], 0] - nodes[edges[:, 0], 0])))     # horizontal extent
        r, e = Table(TIMES, [si("10"), si("10"), 0.0]), Table(TIMES, [0.0, 0.0, si("0.3")])
        cumulative = np.cumsum(np.diff(t) * np.asarray(s.potential_inflow_rate_per_depth[name])[1:])
        exact = np.array([extent * r.integral(0.0, tk) - length * e.integral(0.0, tk) for tk in t[1:]])
        gaps[name] = float(np.max(np.abs(cumulative / exact - 1)))
    report(record_property, "ak4", gaps)
    assert max(gaps.values()) <= 1e-12, gaps


def test_ak5_the_summary_rows_are_the_engine_arrays(example_run, tmp_path, record_property):
    folder = example_run.save(tmp_path)
    summary = json.loads((folder / "summary.json").read_text(encoding="utf-8"))
    s = example_run.solved

    def exact(values, array):
        assert np.asarray(values, dtype=float).tobytes() == np.ascontiguousarray(array, dtype=float).tobytes()
    for name, row in summary["atmospheric"].items():
        st = np.asarray(s.atmospheric_state[name])
        assert row["nodes"] == len(s.atmospheric_nodes[name])
        assert row["ponded_nodes"] == [int(c) for c in np.sum(st == 1, axis=1)]
        assert row["limited_nodes"] == [int(c) for c in np.sum(st == -1, axis=1)]
        exact(row["potential_inward_volumetric_flow_rate_per_depth"]["values"], s.potential_inflow_rate_per_depth[name])
        exact(row["runoff_volumetric_flow_rate_per_depth"]["values"], s.runoff_rate_per_depth[name])
        exact(row["unmet_evaporation_volumetric_flow_rate_per_depth"]["values"],
              s.unmet_evaporation_rate_per_depth[name])
        exact(row["runoff_fluid_volume_per_depth"]["values"], s.cumulative_runoff_per_depth[name])
    for name, row in summary["water_level"].items():
        assert row["held_nodes"] == [int(c) for c in np.asarray(s.water_level_held[name]).sum(axis=1)]
        assert row["active_nodes"] == [int(c) for c in np.asarray(s.seepage_active[name]).sum(axis=1)]
        assert row["seepage_nodes"] == len(s.seepage_nodes[name])
        exact(row["seepage_volumetric_flow_rate_per_depth"]["values"], s.seepage_outflow_rate_per_depth[name])
    fields = np.load(folder / "fields.npz")
    assert np.array_equal(fields["atmospheric_state"], example_run.atmospheric_state())
    m1, m2 = balance(example_run)
    report(record_property, "ak5_example", {"m1": m1, "m2": m2})
    assert m1 <= 1e-9 and m2 <= 1e-9


def test_ak7_the_example_stored_values(example_run):
    assert stored_values.FIXTURE.is_file(), (
        f"{stored_values.FIXTURE.name} is not written yet: run OPENBLAS_NUM_THREADS=1 python "
        "tests/simcase/richards2d_dam_rain_values.py --write once and review the file")
    stored = json.loads(stored_values.FIXTURE.read_text(encoding="utf-8"))
    differences = stored_values.differences(stored, stored_values.measure(example_run))
    assert not differences, "\n".join(differences)


def test_ak8_diagnostics_of_the_example(example_run):
    found = {(d.code, d.path) for d in example_run.doc.diagnostics}
    limits = example_run.atmospheric_limits()
    for name in ("crest", "slope"):
        held = bool(np.any(np.asarray(example_run.solved.atmospheric_state[name])[1:] != 0))
        assert held and name in limits
        # post hoc (review R1): a name that ran off, without resolution_check, says so as a warning in the info's place
        ran_off = limits[name]["cumulative_runoff"] > 0
        at = f"physics.dam.atmospheric_boundary.{name}"
        assert (("W-RICHARDS-RUNOFF-NOT-JUDGED", at) in found) == ran_off
        assert (("I-RICHARDS-ATMOSPHERIC-LIMIT", at) in found) == (held and not ran_off)
    assert not [d for d in example_run.doc.diagnostics if d.code in ("W-RICHARDS-PONDING", "W-RICHARDS-HEAD-NOT-LEVEL")]
    # approved answer 9 and the review (post hoc): R - E of both tables changes sign between their times 2.0 and
    # 2.01 h, and the example has a study time at each, so no step sees rain and evaporation together: no
    # W-RICHARDS-SIGN-CHANGE and no sign-change line (test_richards2d_review_atmospheric.py's AK13 has one)
    assert example_run.sign_changes() == {} and "atmospheric_sign_change_note" not in example_run.summary()
    # the example accepts the runoff warning with its reason (post hoc, review R1), and raises no other warning
    assert not [d for d in example_run.doc.diagnostics if d.severity == "warning" and not d.acknowledged]
    assert {d.code for d in example_run.doc.diagnostics if d.severity == "warning"} == {"W-RICHARDS-RUNOFF-NOT-JUDGED"}


# -- AK2: rain per horizontal area, projected; evaporation per surface length (post hoc, review) -------------------

def slope_document(times=None, **entry):
    """The unit square with its top-right corner cut by a void from (0.5, 1) to (1, 0.5): one atmospheric rate, 0.1 Ks,
    on the top (0.5 m), the diagonal 'outer' (0.5 sqrt 2 m) and the vertical 'right' (0.5 m)."""
    study = {"type": "single"} if times is None else {"type": "transient", "time": {"unit": "s", "values": times}}
    rates = entry or {"rainfall_rate": "1e-6 m/s"}
    return {"openphysics": "0.3", "name": "Rain on a sloped top",
            "geometry": {"version": 1, "components": {"hill": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1}, "background": {"material": "soil"},
                "features": [{"name": "cut", "type": "polygon", "points": [[0.5, 1], [1, 1], [1, 0.5]],
                              "material": None}]}}},
            "materials": {"soil": {"soil_model": {
                "type": "exponential_gardner", "residual_water_content": 0.06, "saturated_water_content": 0.40,
                "gardner_alpha": "1 1/m", "saturated_hydraulic_conductivity": "1e-5 m/s"}}},
            "physics": {"hill": {"type": "flow.richards2d", "gravity_direction": [0, -1],
                                 "atmospheric_boundary": {n: dict(rates) for n in ("top", "outer", "right")},
                                 "free_drainage": ["bottom"], "initial_pressure_head": "-1 m"}},
            "mesh": {"element_size": "0.1 m"}, "study": study, "results": {"save_fields": False, "plots": False}}


@pytest.mark.parametrize("times", [None, [0, 600]], ids=["steady", "one_step"])
def test_ak2_rain_takes_the_horizontal_extent_and_evaporation_the_length(times, record_property):
    """Post hoc (review): rainfall_rate means rain per horizontal area everywhere, as a rain gauge gives it, projected
    onto each edge; the evaporation potential is per area of the surface, not projected. Rain 1e-6 m/s: 'top' and
    'outer' each take 0.5 m of horizontal extent, 'right' (vertical) none, with I-RICHARDS-RAIN-SIDEWAYS."""
    result = solved(slope_document(times))
    extents = {"top": 0.5, "outer": 0.5}
    gaps = {}
    for name, extent in extents.items():
        potential = float(np.asarray(result.solved.potential_inflow_rate_per_depth[name]).ravel()[-1])
        gaps[name] = abs(potential / (1e-6 * extent) - 1)
        assert np.all(np.asarray(result.solved.atmospheric_state[name]) == 0)
    right = float(np.asarray(result.solved.potential_inflow_rate_per_depth["right"]).ravel()[-1])
    report(record_property, f"ak2_{'steady' if times is None else 'step'}", {**gaps, "right": right})
    assert max(gaps.values()) <= 1e-12, gaps
    assert right == 0.0
    side = [d for d in result.doc.diagnostics if d.code == "I-RICHARDS-RAIN-SIDEWAYS"]
    assert [d.path for d in side] == ["physics.hill.atmospheric_boundary.right.rainfall_rate"]
    assert not [d for d in result.doc.diagnostics if d.code == "I-RICHARDS-ATMOSPHERIC-LIMIT"]   # AK8: absent
    if times is not None:
        m1, m2 = balance(result)
        report(record_property, "ak5_ak2", {"m1": m1, "m2": m2})
        assert m1 <= 1e-9 and m2 <= 1e-9


# -- AK3: units ---------------------------------------------------------------------------------------------------

def test_ak3_rates_in_mm_per_h_and_m_per_s_heads_and_levels_in_m_and_cm():
    a = short(2)
    b = short(2)
    dam = b["physics"]["dam"]
    for name, rain, evaporation in (("crest", "10", "0.3"), ("slope", "10", "0.3")):
        entry = dam["atmospheric_boundary"][name]
        entry["rainfall_rate"]["values"] = {"unit": "m/s", "values": [si(rain), si(rain), 0]}
        entry["potential_outward_volumetric_flux"]["values"] = {"unit": "m/s", "values": [0, 0, si(evaporation)]}
        entry["critical_pressure_head"] = "-15000 cm"
        entry["ponding_pressure_head"] = "0 cm"
        a["physics"]["dam"]["atmospheric_boundary"][name]["critical_pressure_head"] = "-150 m"
        a["physics"]["dam"]["atmospheric_boundary"][name]["ponding_pressure_head"] = "0 m"
    dam["water_level_elevation"] = {"left": "180 cm", "right": "30 cm"}
    ra, rb = solved(a), solved(b)
    assert ra.doc.si["physics"]["dam"]["atmospheric_boundary"] == rb.doc.si["physics"]["dam"]["atmospheric_boundary"]
    for key, value in ra.arrays().items():
        assert np.asarray(value).tobytes() == np.asarray(rb.arrays()[key]).tobytes(), key
    for tag, v in ra.solved.outward_flow_rate_per_depth.items():
        assert np.asarray(v).tobytes() == np.asarray(rb.solved.outward_flow_rate_per_depth[tag]).tobytes(), tag


# -- AK6: refusals R51-R61 ----------------------------------------------------------------------------------------

def edit(**physics):
    """A builder of the example with the physics entry's keys replaced (None deletes) and edits of its entries."""
    def build():
        data = short(1)
        dam = data["physics"]["dam"]
        for key, value in physics.items():
            if value is None:
                dam.pop(key, None)
            else:
                dam[key] = value
        return data
    return build


def entry_edit(name, **keys):
    def build():
        data = short(1)
        entry = data["physics"]["dam"]["atmospheric_boundary"][name]
        for key, value in keys.items():
            if value is None:
                entry.pop(key, None)
            else:
                entry[key] = value
        return data
    return build


def steady_with(**changes):
    def build():
        data = short(1)
        data["study"] = {"type": "single"}
        dam = data["physics"]["dam"]
        dam.pop("initial_water_table")
        dam["atmospheric_boundary"] = {"crest": {"rainfall_rate": "1 mm/h"}}
        dam.update(changes)
        return data
    return build


P = "physics.dam"
A = f"{P}.atmospheric_boundary"
REFUSALS = [
    ("R51", entry_edit("crest", rain="1 mm/h"), ("E-KEY-UNKNOWN",), f"{A}.crest.rain"),
    ("R52", entry_edit("crest", rainfall_rate=None, potential_outward_volumetric_flux=None), ("E-KEY-MISSING",),
     f"{A}.crest"),
    ("R53_rain", entry_edit("crest", rainfall_rate="-1 mm/h"), ("E-DOMAIN",), f"{A}.crest.rainfall_rate"),
    ("R53_evaporation", entry_edit("crest", potential_outward_volumetric_flux="-1 mm/h"), ("E-DOMAIN",),
     f"{A}.crest.potential_outward_volumetric_flux"),
    ("R54_zero", entry_edit("crest", critical_pressure_head="0 m"), ("E-DOMAIN",), f"{A}.crest.critical_pressure_head"),
    ("R54_low", entry_edit("crest", critical_pressure_head="-2e4 m"), ("E-DOMAIN",),
     f"{A}.crest.critical_pressure_head"),
    ("R55_negative", entry_edit("crest", ponding_pressure_head="-1 cm"), ("E-DOMAIN",),
     f"{A}.crest.ponding_pressure_head"),
    ("R55_deep", entry_edit("crest", ponding_pressure_head="0.2 m"), ("E-DOMAIN",), f"{A}.crest.ponding_pressure_head"),
    ("R56_atmospheric", edit(gravity_direction=[0, 0], water_level_elevation=None, initial_water_table=None,
                             initial_pressure_head="-1 m"), ("E-CONTRACT",), f"{A}"),
    ("R56_level", edit(gravity_direction=[0, 0], atmospheric_boundary=None, initial_water_table=None,
                       initial_pressure_head="-1 m"), ("E-CONTRACT",), f"{P}.water_level_elevation"),
    ("R57_head", edit(prescribed_pressure_head={"crest": "0 m"}), ("E-CONTRACT",), f"{A}.crest"),
    ("R57_level", edit(seepage_face=["right"]), ("E-CONTRACT",), f"{P}.water_level_elevation.right"),
    ("R58_rate", steady_with(atmospheric_boundary={"crest": {"rainfall_rate": {
        "waveform": "table", "time": {"unit": "h", "values": [0, 1]}, "values": {"unit": "mm/h", "values": [1, 0]}}}}),
     ("E-VALUE-FORM",), f"{A}.crest.rainfall_rate"),
    ("R58_level", steady_with(water_level_elevation={"left": {
        "waveform": "table", "time": {"unit": "h", "values": [0, 1]}, "values": {"unit": "m", "values": [1, 1.5]}},
        "right": "0.3 m"}), ("E-VALUE-FORM",), f"{P}.water_level_elevation.left"),
    ("R59_form", edit(water_level_elevation={"left": True, "right": "0.3 m"}), ("E-VALUE-FORM",),
     f"{P}.water_level_elevation.left"),
    ("R59_list", edit(water_level_elevation={"left": [1, 2], "right": "0.3 m"}), ("E-VALUE-FORM",),
     f"{P}.water_level_elevation.left"),
    ("R59_one_point_table", edit(water_level_elevation={"left": {
        "waveform": "table", "time": {"unit": "h", "values": [0]}, "values": {"unit": "m", "values": [1]}},
        "right": "0.3 m"}), ("E-VALUE-FORM",), f"{P}.water_level_elevation.left"),
    ("R59_not_finite", edit(water_level_elevation={"left": "1e999 m", "right": "0.3 m"}), ("E-DOMAIN",),
     f"{P}.water_level_elevation.left"),
    # post hoc (the first run wrote "1.8 m/s" here under R59): a value that is not a length is refused by the reader
    # with its own unit code, as every quantity is, before the kind sees it; recorded as a departure
    ("R59_unit_post_hoc", edit(water_level_elevation={"left": "1.8 m/s", "right": "0.3 m"}), ("E-UNIT-DIMENSION",),
     f"{P}.water_level_elevation.left"),
    ("R59_range", edit(water_level_elevation={"left": "2.5 m", "right": "0.3 m"}), ("E-DOMAIN",),
     f"{P}.water_level_elevation.left"),
    ("R59_table_range", edit(water_level_elevation={"left": {
        "waveform": "table", "time": {"unit": "h", "values": [0, 1]}, "values": {"unit": "m", "values": [1.8, 2.1]}},
        "right": "0.3 m"}), ("E-DOMAIN",), f"{P}.water_level_elevation.left"),
    ("R61_evaporation_rate", entry_edit("crest", evaporation_rate="1 mm/h"), ("E-KEY-UNKNOWN",),
     f"{A}.crest.evaporation_rate"),
    ("R61_potential_evaporation_rate", entry_edit("crest", potential_evaporation_rate="1 mm/h"), ("E-KEY-UNKNOWN",),
     f"{A}.crest.potential_evaporation_rate"),
    ("R61_ponding_depth", entry_edit("crest", ponding_depth="1 cm"), ("E-KEY-UNKNOWN",), f"{A}.crest.ponding_depth"),
    ("R61_runoff", entry_edit("crest", runoff="0 m^2/s"), ("E-KEY-UNKNOWN",), f"{A}.crest.runoff"),
]


@pytest.mark.parametrize("build, codes, path", [(b, c, p) for _n, b, c, p in REFUSALS], ids=[n for n, *_ in REFUSALS])
def test_ak6_refusals_before_the_solve(build, codes, path, monkeypatch):
    def fail(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "solve_richards", fail)
    monkeypatch.setattr(engine, "solve_steady_richards", fail)
    with pytest.raises(DocumentError) as info:
        solved(build())
    found = found_diagnostics(info.value)
    assert any(c in codes and at(p or "", path) for c, p in found), found


def test_ak6_r60_the_engine_s_corner_refusal_is_e_contract():
    # a limit at the corner (4, 1) shared with the water level 'right': the engine refuses h_pond != 0 there
    data = entry_edit("slope", ponding_pressure_head="1 cm")()
    data["physics"]["dam"]["atmospheric_boundary"]["crest"]["ponding_pressure_head"] = "1 cm"
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert (info.value.code, info.value.path) == ("E-CONTRACT", P)
    assert "both limits must be 0" in str(info.value)


def test_ak6_r61_hints_name_the_key_to_write():
    for key, hint in (("evaporation_rate", "potential_outward_volumetric_flux"),
                      ("ponding_depth", "ponding_pressure_head"), ("runoff", "a result")):
        with pytest.raises(DocumentError) as info:
            solved(entry_edit("crest", **{key: "1 mm/h" if key != "ponding_depth" else "1 cm"})())
        assert hint in str(info.value), (key, str(info.value))


def test_ak6_the_forced_evaporation_refusal_suggests_the_atmospheric_boundary():
    # approved answer 12: the interim -150 m refusal stays for a forced flux, and its message names the switching form
    data = {"openphysics": "0.3", "name": "A forced evaporation the soil cannot supply",
            "geometry": {"length_unit": "m", "depth": None, "domain": {"xmin": 0, "xmax": 0.01, "ymin": 0, "ymax": 0.5}},
            "materials": {}, "physics": {"column": {
                "type": "flow.richards2d", "gravity_direction": [0, -1], "initial_pressure_head": "-1 m",
                "soil_model": {"type": "van_genuchten_mualem", "residual_water_content": 0.034,
                               "saturated_water_content": 0.46, "van_genuchten_alpha": "1.6 1/m",
                               "van_genuchten_exponent": 1.37, "pore_connectivity": 0.5,
                               "saturated_hydraulic_conductivity": "0.06 m/day"},
                "inward_volumetric_flux": {"top": "-5 mm/day"}}},
            "mesh": {"subdivision_count": [1, 50]},
            "study": {"type": "transient", "time": {"unit": "day", "values": [k / 24 for k in range(0, 121)]}},
            "results": {"save_fields": False, "plots": False}}
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert info.value.code == "E-DOMAIN" and info.value.path == "physics.column.inward_volumetric_flux.top"
    assert "atmospheric_boundary" in str(info.value)


# -- AK8: the water level and W-RICHARDS-HEAD-NOT-LEVEL ------------------------------------------------------------

def test_ak8_a_water_level_on_a_side_is_not_a_head_not_level(record_property):
    data = steady_with(atmospheric_boundary=None, water_level_elevation={"left": "1.8 m", "right": "0.3 m"})()
    data["physics"]["dam"].pop("atmospheric_boundary")
    result = solved(data)
    codes = {d.code for d in result.doc.diagnostics}
    assert "W-RICHARDS-HEAD-NOT-LEVEL" not in codes and "I-RICHARDS-ATMOSPHERIC-LIMIT" not in codes
    row = result.summary()["water_level"]["right"]
    q = float(result.solved.outward_flow_rate_per_depth["right"])
    report(record_property, "ak8_steady_dam", {"right_outflow": q, "held": row["held_nodes"],
                                               "active": row["active_nodes"],
                                               "iterations": int(result.solved.iterations)})
    assert row["held_nodes"] >= 1 and row["active_nodes"] >= 1
    assert abs(q + float(result.solved.outward_flow_rate_per_depth["left"])) <= 1e-9 * abs(q)


# -- post hoc (review): a level below the coordinate origin --------------------------------------------------------

def pool_document(ymin, level):
    """A 1 m x 1 m Celia block whose left side holds a water level and whose right side is a seepage face (steady)."""
    return {"openphysics": "0.3", "name": "A water level on the left side",
            "geometry": {"length_unit": "m", "depth": None,
                         "domain": {"xmin": 0, "xmax": 1, "ymin": ymin, "ymax": ymin + 1}},
            "materials": {}, "physics": {"block": {
                "type": "flow.richards2d", "gravity_direction": [0, -1], "soil_model": dict(CELIA_DOC),
                "water_level_elevation": {"left": level}, "seepage_face": ["right"]}},
            "mesh": {"subdivision_count": [10, 10]}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False}}


def test_ak10_post_hoc_a_level_below_the_origin_is_accepted(record_property):
    """With y = 0 at the ground surface a groundwater level is negative: the block on [-1, 0] with its level at
    -0.4 m gives the heads of the block on [0, 1] with its level at 0.6 m."""
    up, down = solved(pool_document(0, "0.6 m")), solved(pool_document(-1, "-40 cm"))
    assert down.doc.si["physics"]["block"]["water_level_elevation"]["left"] == -0.4
    dh = float(np.max(np.abs(np.asarray(up.solved.pressure_head) - np.asarray(down.solved.pressure_head))))
    report(record_property, "ak10", {"dh": dh})
    assert dh <= 1e-12
    assert np.array_equal(up.solved.water_level_held["left"], down.solved.water_level_held["left"])


def test_ak10_water_level_height_is_refused_with_the_key_to_write():
    data = pool_document(-1, "-0.4 m")
    block = data["physics"]["block"]
    block["water_level_height"] = block.pop("water_level_elevation")
    with pytest.raises(DocumentError) as info:
        solved(data)
    assert "write water_level_elevation" in str(info.value) and "E-KEY-UNKNOWN" in str(info.value)


def test_ak2_evaporation_is_per_surface_length():
    result = solved(slope_document([0, 600], potential_outward_volumetric_flux="1e-8 m/s"))
    for name, length in {"top": 0.5, "outer": 0.5 * math.sqrt(2.0), "right": 0.5}.items():
        potential = float(np.asarray(result.solved.potential_inflow_rate_per_depth[name]).ravel()[-1])
        assert abs(potential / (-1e-8 * length) - 1) <= 1e-12, name


def test_ak11_post_hoc_the_same_rain_by_either_key_infiltrates_the_same(record_property):
    """Post hoc (review): the sloped top written with the top-level rainfall_rate and with atmospheric_boundary
    rainfall_rate infiltrates the same while nothing ponds (rain 0.1 Ks, 10 min)."""
    atm = slope_document([0, 300, 600])
    hill = atm["physics"]["hill"]
    hill["atmospheric_boundary"] = {n: {"rainfall_rate": "1e-6 m/s"} for n in ("top", "outer")}
    flux = slope_document([0, 300, 600])
    flux["physics"]["hill"].pop("atmospheric_boundary")
    flux["physics"]["hill"]["rainfall_rate"] = {n: "1e-6 m/s" for n in ("top", "outer")}
    a, b = solved(atm), solved(flux)
    assert all(np.all(np.asarray(a.solved.atmospheric_state[n]) == 0) for n in ("top", "outer"))
    dh = float(np.max(np.abs(np.asarray(a.solved.pressure_head) - np.asarray(b.solved.pressure_head))))
    dq = max(abs(float(np.asarray(a.solved.outward_flow_rate_per_depth[n])[-1])
                 / float(np.asarray(b.solved.outward_flow_rate_per_depth[n])[-1]) - 1) for n in ("top", "outer"))
    report(record_property, "ak11", {"dh": dh, "dq": dq})
    assert dh <= 1e-12 and dq <= 1e-12
