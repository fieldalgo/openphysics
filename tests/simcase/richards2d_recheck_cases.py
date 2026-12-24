# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cases of the re-check's registration (the hidden part of a step, C1-C9, and evaporation on thick surface
elements, E1-E9), as documents, and their references: AK17 and AK18 of test_richards2d_review_atmospheric.py run
the coarse documents; test_richards2d_recheck_references.py (slow) recomputes the references stored in
richards2d_recheck_references.json.
"""
import copy
import json
import sys
from pathlib import Path

import numpy as np

from simcase import Document, run, richards2d

SOILS = {
    "loam": (0.078, 0.43, "3.6 1/m", 1.56, "0.2496 m/day"),
    "sand": (0.045, 0.43, "14.5 1/m", 2.68, "7.128 m/day"),
    "clayloam": (0.095, 0.41, "1.9 1/m", 1.31, "0.0624 m/day"),
    "siltloam": (0.067, 0.45, "2 1/m", 1.41, "0.108 m/day"),
    "sandyloam": (0.065, 0.41, "7.5 1/m", 1.89, "1.061 m/day"),
    "A": (0.05, 0.43, "2 1/m", 2.2, "0.2496 m/day"),          # 10.4 mm/h
}


def soil(name):
    tr, ts, a, n, ks = SOILS[name]
    return {"type": "van_genuchten_mualem", "residual_water_content": tr, "saturated_water_content": ts,
            "van_genuchten_alpha": a, "van_genuchten_exponent": n, "saturated_hydraulic_conductivity": ks,
            "pore_connectivity": 0.5}


def table(times_h, values, unit="mm/h"):
    return {"waveform": "table", "time": {"unit": "h", "values": list(times_h)},
            "values": {"unit": unit, "values": list(values)}}


def column(name, times_h, top, cells=10, width=0.05, length=1.0, h0="-1 m", bottom=None, soil_name="loam",
           layers=None, size=None, flux=None):
    """A column [0, width] x [0, length]; ``layers`` (upper soil, thickness) makes a region document with
    element_size ``size``."""
    entry = {"gravity_direction": [0, -1]}
    if h0 is not None:
        entry["initial_pressure_head"] = h0
    if top is not None:
        entry["atmospheric_boundary"] = {"top": top}
    if flux is not None:
        entry["inward_volumetric_flux"] = {"top": flux}
    if bottom == "drain":
        entry["free_drainage"] = ["bottom"]
    elif bottom == "table":
        entry["prescribed_pressure_head"] = {"bottom": "0 m"}
        entry.pop("initial_pressure_head", None)
        entry["initial_water_table"] = ["0 m", "0 m"]
    study = {"type": "transient", "time": {"unit": "h", "values": list(times_h)}}
    results = {"save_fields": False, "plots": False}
    if layers is None:
        entry["soil_model"] = soil(soil_name)
        return {"openphysics": "0.3", "name": name, "geometry": {"length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": width, "ymin": 0, "ymax": length}}, "materials": {},
                "physics": {"col": {"type": "flow.richards2d", **entry}}, "mesh": {"subdivision_count": [1, cells]},
                "study": study, "results": results}
    upper, thickness, lower = layers
    return {"openphysics": "0.3", "name": name, "geometry": {"version": 1, "components": {"col": {
            "dimension": "2d", "length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": width, "ymin": 0, "ymax": length}, "background": {"material": lower},
            "features": [{"name": "upper", "type": "rect", "x": 0, "y": length - thickness, "w": width,
                          "h": thickness, "material": upper}]}}},
            "materials": {upper: {"soil_model": soil(upper)}, lower: {"soil_model": soil(lower)}},
            "physics": {"col": {"type": "flow.richards2d", **entry}}, "mesh": {"element_size": f"{size!r} m"},
            "study": study, "results": results}


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def codes(result):
    return sorted({d.code for d in result.doc.diagnostics if d.code.startswith(("W-", "I-RICHARDS-EVAP"))})


def fine_times(times_h, knots, step=0.1):
    t = set(np.round(np.arange(times_h[0], times_h[-1] + 1e-9, step), 9).tolist())
    t |= {float(x) for x in knots if times_h[0] <= x <= times_h[-1]} | set(times_h)
    return sorted(t)


def runoff(result, name="top", width=0.05):
    return float(result.solved.cumulative_runoff_per_depth[name][-1]) / width


def hidden_share(data, result, path_key="atmospheric"):
    return [d.message for d in result.doc.diagnostics if d.code == "W-RICHARDS-STEP-PEAK"]


STORM = table([0, 12, 12.01, 12.99, 13], [0, 0, 60, 60, 0])
LONG_RAIN = table([0, 13, 13.01], [20, 20, 0])


def hidden_cases():
    """{id: document} of C1-C9."""
    cases = {
        "C1": column("C1", [0, 24], {"rainfall_rate": STORM}, bottom="drain"),
        "C2": column("C2", [0, 24], {"rainfall_rate": LONG_RAIN}, bottom="drain"),
        "C3": column("C3", list(range(25)), {"rainfall_rate": LONG_RAIN}, bottom="drain"),
        "C4": column("C4", [0, 6, 12], {"rainfall_rate": table([0, 3, 3.01, 3.5, 3.51], [0, 0, 30, 30, 0])},
                     bottom="drain"),
        "C5": column("C5", [0, 6, 12], {"rainfall_rate": table(
            [0, 1, 1.01, 1.1667, 1.1767, 3.1667, 3.1767, 3.3333, 3.3433], [0, 0, 40, 40, 0, 0, 40, 40, 0])},
            bottom="drain"),
        "C7": column("C7", [0, 12, 24], None, bottom="drain", flux=table([0, 2, 2.01, 3, 3.01], [0, 0, 50, 50, 0])),
        "C8": column("C8", [0, 24], {"rainfall_rate": table([0, 12, 12.01, 13, 13.01], [0, 0, 80, 80, 0])},
                     bottom="drain", layers=("sand", 0.3, "loam"), size=0.05, width=0.1),
        "C9": column("C9", [0, 24], {"rainfall_rate": table([0, 13, 13.01], [8, 8, 0])}, bottom="drain",
                     layers=("loam", 0.3, "clayloam"), size=0.05, width=0.1),
    }
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_richards2d_atmospheric import slope_document
    rain = table([0, 13, 13.01], [14, 14, 0])
    hill = slope_document([0.0, 86400.0], rainfall_rate=rain)
    hill["materials"]["soil"]["soil_model"] = soil("loam")
    hill["physics"]["hill"]["atmospheric_boundary"] = {"outer": {"rainfall_rate": rain}}
    cases["C6"] = hill
    # addendum 1: one rain name over two soils, judged edge by edge
    box = column("C10", [0, 24], {"rainfall_rate": table([0, 13, 13.01], [8, 8, 0])}, bottom="drain",
                 layers=("loam", 1.0, "clayloam"), size=0.05, width=1.0)    # 0.1 m: the fine run stalls
    feature = box["geometry"]["components"]["col"]["features"][0]
    feature.update(x=0, y=0, w=0.5, h=1.0)
    cases["C10"] = box
    return dict(sorted(cases.items(), key=lambda kv: int(kv[0][1:])))


def _days(n, per=1.0):
    return [per * k for k in range(int(round(n * 24 / per)) + 1)]


def _ev(rate):
    return {"potential_outward_volumetric_flux": f"{rate} mm/day", "critical_pressure_head": "-150 m"}


EVAPORATION = {
    "E1": dict(times=_days(2), top=_ev(6), soil_name="A", cells=5),
    "E2a": dict(times=_days(4), top=_ev(3), soil_name="A", cells=10),
    "E2b": dict(times=_days(4), top=_ev(3), soil_name="A", cells=5),
    "E3": dict(times=_days(0.6, 0.4), top=_ev(3), soil_name="sandyloam", cells=10),
    "E4": dict(times=_days(2), top=_ev(6), soil_name="A", cells=100),
    "E5": dict(times=_days(10), top=_ev(2), soil_name="loam", cells=5, length=0.5, bottom="table"),
    "E6": dict(times=_days(5), top=_ev(4), soil_name="siltloam", cells=20, h0="-0.3 m"),
    "E7": dict(times=_days(3), top=_ev(2), soil_name="clayloam", cells=10, h0="-3 m"),
    "E8": dict(times=_days(5), top=_ev(4), layers=("sand", 0.2, "loam"), size=0.1, width=0.1),
    "E9": dict(times=_days(3), top=_ev(3), layers=("loam", 0.3, "sand"), size=0.05, width=0.1, h0="-0.5 m"),
}


def evaporation_cases():
    """{id: document} of E1-E9 (E2 on two meshes)."""
    out = {}
    for key, kw in EVAPORATION.items():
        kw = dict(kw)
        out[key] = column(key, kw.pop("times"), kw.pop("top"), **kw)
    return out


def _table_times(data):
    phys = next(iter(data["physics"].values()))
    knots = []
    for spec in list((phys.get("atmospheric_boundary") or {}).values()) + [phys.get("inward_volumetric_flux")]:
        if not spec:
            continue
        for v in ([spec] if "waveform" in spec else spec.values()):
            if isinstance(v, dict) and "time" in v:
                knots += v["time"]["values"]
    return knots


def hidden_reference(key, data):
    """The registered error of a C case: |runoff coarse - fine| / rain, the fine run on 6 min steps with the table's
    times (C7: whether the ponding warning differs)."""
    coarse = solved(data)
    times = [float(v) for v in data["study"]["time"]["values"]]
    if data["study"]["time"]["unit"] == "s":
        times = [v / 3600 for v in times]
    fine_data = copy.deepcopy(data)
    fine_data["study"]["time"] = {"unit": "h", "values": fine_times(times, _table_times(data))}
    fine = solved(fine_data)
    if key == "C7":
        return {"ponding_coarse": "W-RICHARDS-PONDING" in codes(coarse),
                "ponding_fine": "W-RICHARDS-PONDING" in codes(fine)}
    name = "outer" if key in ("C6", "U1") else "top"
    rain = float(np.asarray(fine.solved.potential_inflow_rate_per_depth[name])[1:] @ np.diff(fine.solved.time))
    rc = float(coarse.solved.cumulative_runoff_per_depth[name][-1])
    rf = float(fine.solved.cumulative_runoff_per_depth[name][-1])
    return {"e": abs(rc - rf) / rain, "runoff_coarse_m2": rc, "runoff_fine_m2": rf, "rain_m2": rain}


def evaporation_reference(key):
    """The registered error of an E case against its reference (first-order extrapolation from 0.000625 and
    0.0003125 m elements, or from an eighth and a quarter of a region document's element size)."""
    kw = dict(EVAPORATION[key])
    times, top = kw.pop("times"), kw.pop("top")
    width = kw.get("width", 0.05)
    amount = lambda r: richards2d.evaporated(r.solved, False, ["top"]) / width
    coarse = amount(solved(column(key, times, top, **kw)))
    if "layers" in kw:
        fine, finer = (amount(solved(column(key, times, top, **dict(kw, size=kw["size"] / n)))) for n in (4, 8))
    else:
        length = kw.get("length", 1.0)
        fine, finer = (amount(solved(column(key, times, top, **dict(kw, cells=int(round(length / h))))))
                       for h in (0.000625, 0.0003125))
    reference = 2 * finer - fine
    return {"e": (coarse - reference) / reference, "amount_mm": 1000 * coarse, "reference_mm": 1000 * reference}


def saturation_cases():
    """{id: document} of U1-U6 (addendum 2: a varying step that ends near saturation), registered before their run."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from test_richards2d_atmospheric import slope_document
    rain = table([0, 10, 10.01], [6, 6, 0])
    hill = slope_document([0.0, 86400.0], rainfall_rate=rain)
    hill["materials"]["soil"]["soil_model"] = soil("siltloam")
    hill["physics"]["hill"]["atmospheric_boundary"] = {"outer": {"rainfall_rate": rain}}
    cases = {
        "U1": hill,
        "U2": column("U2", [0, 24], {"rainfall_rate": table([0, 12, 12.01], [3, 3, 0])}, bottom="drain",
                     layers=("siltloam", 0.2, "clayloam"), size=0.05, width=0.1),
        "U3": column("U3", [0, 24], {"rainfall_rate": table([0, 12, 12.01], [8, 8, 0])}, bottom="drain",
                     layers=("loam", 0.5, "sand"), size=0.05, width=0.1),
        "U4": column("U4", [0, 24], {"rainfall_rate": table([0, 18, 18.01], [9, 9, 0])}, bottom="drain",
                     h0="-0.3 m"),
        "U5": column("U5", [0, 24], {"rainfall_rate": table([0, 6, 6.01], [9, 9, 0])}, bottom="drain", h0="-3 m"),
        "U6": column("U6", [0, 12, 24], {"rainfall_rate": table([0, 12, 12.01], [2, 2, 0])}, bottom="drain",
                     soil_name="clayloam"),
    }
    return cases
