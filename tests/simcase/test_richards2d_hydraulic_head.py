# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""flow.richards2d: the saved hydraulic_head, H = h + z with z = -g_hat . x from the coordinate origin (registered
before the code: the lab study openphysics-galerkin-richards2d, hydraulic-head.md, with its amendment 1), and G9 of
the free-drainage guess registration (a steady document with only free drainage and no guess runs).

- HH1: a hydrostatic steady body has a constant H, equal to the prescribed head plus the bottom's elevation, to 1e-9 m;
  HH2, HH3: a transient hydrostatic body, with vertical and with tilted gravity, at every time.
- HH4: the body moved by +5 m along y: H moves by 5 m, the pressure head agrees to 1e-12 m.
- HH5: on every Richards example, hydraulic_head is pressure_head - g_hat . x, bit for bit, in m.
- HH6: HH1 and HH7 written in cm give H in m equal to the documents in m to 1e-9 m.
- HH7: a saturated column under a downward flux q = 0.5 Ks: H falls by q L / Ks = 0.5 m, linear in z, to 1e-9 m.
"""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

ROOT = Path(__file__).resolve().parents[2]
KS = 2.89e-6
LOAM = {"type": "van_genuchten_mualem", "residual_water_content": 0.078, "saturated_water_content": 0.43,
        "van_genuchten_alpha": "3.6 1/m", "van_genuchten_exponent": 1.56, "saturated_hydraulic_conductivity": f"{KS} m/s"}


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def body(entry, times=None, length_unit="m", size=1.0, y0=0.0, counts=(4, 8)):
    study = {"type": "single"} if times is None else {"type": "transient", "time": {"unit": "s", "values": list(times)}}
    return {"openphysics": "0.3", "name": "hh", "geometry": {"length_unit": length_unit, "depth": None,
            "domain": {"xmin": 0, "xmax": size, "ymin": y0, "ymax": y0 + size}}, "materials": {},
            "physics": {"col": {"type": "flow.richards2d", "soil_model": LOAM, **entry}},
            "mesh": {"subdivision_count": list(counts)}, "study": study,
            "results": {"save_fields": True, "plots": False}}


def report(record_property, key, value):
    record_property(key, value)
    print(f"{key}: {value}")


def spread(h):
    return float(np.max(h) - np.min(h))


def hydrostatic(head="0.3 m", **kw):
    return body({"gravity_direction": [0, -1], "prescribed_pressure_head": {"bottom": head}}, **kw)


def test_hh1_a_hydrostatic_steady_body_has_one_head(record_property):
    r = solved(hydrostatic())
    a = r.arrays()
    H = a["hydraulic_head"]
    report(record_property, "hh1", {"spread_m": spread(H), "offset_m": float(np.max(np.abs(H - 0.3)))})
    assert spread(H) <= 1e-9 and float(np.max(np.abs(H - 0.3))) <= 1e-9
    assert r.summary()["field_units"]["hydraulic_head"] == "m"


@pytest.mark.parametrize("degrees", [0.0, 30.0])
def test_hh2_hh3_a_hydrostatic_transient_body_keeps_one_head(degrees, record_property):
    th = math.radians(degrees)
    entry = {"gravity_direction": [math.sin(th), -math.cos(th)], "initial_water_table": ["0.5 m", "0.4 m"]}
    r = solved(body(entry, times=[0.0, 600.0, 1800.0, 3600.0]))
    H = r.arrays()["hydraulic_head"]
    spreads = [spread(row) for row in H]
    report(record_property, f"hh{2 if degrees == 0 else 3}", {"spreads_m": spreads})
    assert H.shape == r.arrays()["pressure_head"].shape and max(spreads) <= 1e-9


def test_hh4_the_level_is_the_coordinate_origin(record_property):
    a = solved(hydrostatic()).arrays()
    b = solved(hydrostatic(y0=5.0)).arrays()
    dh = float(np.max(np.abs(a["pressure_head"] - b["pressure_head"])))
    dH = float(np.max(np.abs(b["hydraulic_head"] - a["hydraulic_head"] - 5.0)))
    report(record_property, "hh4", {"pressure_head_m": dh, "head_shift_error_m": dH})
    assert dh <= 1e-12 and dH <= 1e-9


@pytest.mark.parametrize("name", ["richards_dam_rain", "richards_rain_ditch"])
def test_hh5_every_example_saves_the_pressure_head_plus_the_elevation(name):
    data = json.loads((ROOT / "examples" / "simcase" / f"{name}.json").read_text(encoding="utf-8"))
    r = solved(data)
    a = r.arrays()
    gx, gy = (float(v) for v in data["physics"][next(iter(data["physics"]))]["gravity_direction"])
    x = a["node_coordinates"]
    assert np.array_equal(a["hydraulic_head"], a["pressure_head"] + -(x[:, 0] * gx + x[:, 1] * gy))
    assert r.field_specs()["hydraulic_head"]["location"] == r.field_specs()["pressure_head"]["location"]


def saturated_column(length_unit="m"):
    f = 100.0 if length_unit == "cm" else 1.0
    entry = {"gravity_direction": [0, -1], "prescribed_pressure_head": {"bottom": f"{1.0 * f} {length_unit}"},
             "inward_volumetric_flux": {"top": f"{0.5 * KS} m/s"}}
    return body(entry, length_unit=length_unit, size=1.0 * f, counts=(1, 10))


def test_hh7_the_head_falls_along_a_saturated_flow(record_property):
    a = solved(saturated_column()).arrays()
    y = a["node_coordinates"][:, 1]
    H = a["hydraulic_head"]
    expected = 1.0 + 0.5 * y                      # H(0) = h(0) = 1 m, dH/dz = q / Ks = 0.5
    error = float(np.max(np.abs(H - expected)))
    report(record_property, "hh7", {"max_error_m": error, "drop_m": float(H.max() - H.min())})
    assert error <= 1e-9 and np.all(a["pressure_head"] >= 0.5 - 1e-9)


@pytest.mark.parametrize("make", ["hydrostatic", "saturated_column"])
def test_hh6_a_document_in_cm(make, record_property):
    m = solved(hydrostatic() if make == "hydrostatic" else saturated_column()).arrays()
    cm = solved(hydrostatic("30 cm", length_unit="cm", size=100.0) if make == "hydrostatic"
                else saturated_column("cm")).arrays()
    gap = float(np.max(np.abs(m["hydraulic_head"] - cm["hydraulic_head"])))
    report(record_property, f"hh6[{make}]", {"max_gap_m": gap})
    assert gap <= 1e-9


def test_g9_a_steady_document_with_only_free_drainage_runs(record_property):
    """G9 of the free-drainage guess registration: no initial_pressure_head, an inflow over free drainage; the head is
    the unit-gradient head of the loam (K(h*) = 0.1 Ks, the test's own inversion), uniform."""
    entry = {"gravity_direction": [0, -1], "inward_volumetric_flux": {"top": f"{0.1 * KS} m/s"},
             "free_drainage": ["bottom"]}
    r = solved(body(entry, size=1.0, counts=(1, 20)))
    h = r.arrays()["pressure_head"]
    a, n = 3.6, 1.56
    m = 1 - 1 / n

    def k(head):
        se = (1 + (a * -head) ** n) ** -m
        return KS * math.sqrt(se) * (1 - (1 - se ** (1 / m)) ** m) ** 2
    lo, hi = -1e4, -1e-15
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if k(mid) > 0.1 * KS else (mid, hi)
    error = float(np.max(np.abs(h - 0.5 * (lo + hi))))
    report(record_property, "g9", {"max_error_m": error})
    assert error <= 1e-10
