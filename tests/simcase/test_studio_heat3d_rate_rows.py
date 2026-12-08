# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The Studio 3D steady heat values give the convection, radiation and natural convection totals (step 2a).

Registered on 2026-12-07 before the results (HQ ``work/openphysics-studio-thermal-radiation-precheck.md``).
The values of a ``thermal.steady3d`` run add ``outward_convective_heat_rate``,
``outward_radiative_heat_rate`` and ``outward_natural_convective_heat_rate`` ({value, unit "W"}), each only
when the document gives that key: the form of the 2D and region results (one total per key, no rows per tag).

- Q1: a 10 mm cube of k = 2 W/(m K) (insulated sides, z0 at 350 K) with (a) convection 10 W/(m^2 K),
  (b) radiation emissivity 0.8, (c) natural convection h0 5 W/(m^2 K^(5/4)), (d) all three on z1, every
  ambient 300 K: each total against A q(Ts), Ts the root of the 1D balance (brentq, rtol 1e-15), to a
  relative 1e-10; the keys the document does not give are absent. The field is linear and uniform on z1, so
  P1 is exact.
- Q2: the layer stack card with all three keys: each total against the same document solved by simcase
  directly (its summary) and against the sum of the run's node field, to a relative 1e-12.
- Q3: sum(heat_rate_by_selection) + total_source - sum(totals) = -balance_residual (the imbalance is
  outward - source and the selection rates are into the body), to 1e-10 of the sum of the absolute terms.
- Q4 (values of documents without the keys identical to the base apart from IDs and timing) is checked
  against the base commit outside the suite; here, the keys are absent from such a run.
"""

import json

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

import simcase

pytest.importorskip("fastapi", reason="the studio extra is not installed")
from fastapi.testclient import TestClient  # noqa: E402

from simcase import Document  # noqa: E402
from simcase.studio import app, heat3d_runs, model3d_api  # noqa: E402
from test_studio_heat3d_run import wait  # noqa: E402
import test_geometry_display3d as G  # noqa: E402

CARD = __import__("pathlib").Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
K, L, T0, TA = 2.0, 0.01, 350.0, 300.0
H, EPS, H0, N = 10.0, 0.8, 5.0, 0.25
KEYS = {"convection": "outward_convective_heat_rate", "radiation": "outward_radiative_heat_rate",
        "natural_convection": "outward_natural_convective_heat_rate"}
CONDITIONS = {"convection": {"heat_transfer_coefficient": f"{H} W/(m^2 K)", "ambient_temperature": f"{TA} K"},
              "radiation": {"emissivity": EPS, "ambient_temperature": f"{TA} K"},
              "natural_convection": {"heat_transfer_coefficient": f"{H0} W/(m^2 K)", "ambient_temperature": f"{TA} K"}}
FLUX = {"convection": lambda s: H * (s - TA),
        "radiation": lambda s: EPS * SIGMA * (s ** 4 - TA ** 4),
        "natural_convection": lambda s: H0 * abs(s - TA) ** N * (s - TA)}


@pytest.fixture
def client():
    yield TestClient(app)
    model3d_api.runs.shutdown()
    model3d_api.jobs.shutdown()
    model3d_api.jobs.kept.clear()
    model3d_api.runs.runs.clear()


def solve(client, doc):
    reply = client.post("/api/model3d/run", json={"doc": doc})
    assert reply.status_code == 200, reply.text
    run = reply.json()["run"]
    assert wait(client, run, 600)["status"] == "done"
    return run, client.get(f"/api/model3d/runs/{run}/values").json()


def plate(keys):
    doc = G.doc([], (0, L, 0, L, 0, L), "plate")
    doc["materials"] = {"plate": {"thermal_conductivity": f"{K} W/(m K)"}}
    doc["mesh"] = {"element_size": "2.5 mm"}
    doc["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": f"{T0} K"},
                               **{key: {"z1": dict(CONDITIONS[key])} for key in keys}}}
    return doc


def card(keys):
    doc = json.loads(CARD.read_text(encoding="utf-8"))
    p = next(iter(doc["physics"].values()))
    for key in keys:
        p[key] = {"z1": dict(CONDITIONS[key])}
    return doc


CASES = {"a": ["convection"], "b": ["radiation"], "c": ["natural_convection"],
         "d": ["convection", "radiation", "natural_convection"]}


@pytest.mark.parametrize("case", list(CASES))
def test_q1_the_totals_of_a_plate_are_the_closed_form(client, case):
    keys = CASES[case]
    ts = brentq(lambda s: K * (T0 - s) / L - sum(FLUX[k](s) for k in keys), TA, T0, xtol=1e-14, rtol=1e-15)
    _run, values = solve(client, plate(keys))
    for key, name in KEYS.items():
        if key not in keys:
            assert name not in values
            continue
        closed = FLUX[key](ts) * L * L
        got = values[name]
        print(f"Q1 {case} {key}: {got['value']!r} W vs {closed!r} W; relative {abs(got['value'] - closed) / closed:.3e}")
        assert got["unit"] == "W" and set(got) == {"value", "unit"}
        assert abs(got["value"] - closed) <= 1e-10 * abs(closed)


def test_q2_q3_the_card_s_totals_are_simcase_s_and_close_the_balance(client):
    doc = card(list(KEYS))
    run, values = solve(client, doc)
    held = model3d_api.runs.runs[run].result
    direct = simcase.solve_thermal3d(Document.from_dict(doc), simcase.build_thermal3d_mesh(Document.from_dict(doc)),
                                     verbose=False).summary()
    for name in KEYS.values():
        got = values[name]["value"]
        nodes = float(np.sum(getattr(held.solution, name)))
        print(f"Q2 {name}: {got!r} W; simcase {direct[name]['value']!r}; node sum {nodes!r}")
        assert abs(got - direct[name]["value"]) <= 1e-12 * abs(direct[name]["value"])
        assert abs(got - nodes) <= 1e-12 * abs(nodes)
    into = sum(v["value"] for v in values["heat_rate_by_selection"].values())
    source = values["total_source"]["value"]
    totals = [values[name]["value"] for name in KEYS.values()]
    gap = into + source - sum(totals) + values["balance_residual"]["value"]
    scale = abs(into) + abs(source) + sum(abs(t) for t in totals)
    print(f"Q3: gap {gap:.3e} W of {scale:.6g} W; balance_residual {values['balance_residual']['value']:.3e}")
    assert abs(gap) <= 1e-10 * scale


def test_q4_a_document_without_the_keys_has_no_totals(client):
    _run, values = solve(client, json.loads(CARD.read_text(encoding="utf-8")))
    assert not set(KEYS.values()) & set(values)
    assert heat3d_runs.OUTWARD_RATES == tuple(KEYS.values())
