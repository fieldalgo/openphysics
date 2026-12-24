# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Shared cases of the Studio parameter-fit tests: the documents, CSV texts, a route run and the page runner."""
from __future__ import annotations

import base64
import copy
import json
import subprocess
import time
from pathlib import Path

import numpy as np

import simcase

HERE = Path(__file__).resolve().parent
RUNNER = HERE / "studio_fit_runner.mjs"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"

XS = (2, 6, 10, 14, 18)
#: T(x) = 300 K + (Q L + q) x / k - Q x^2 / (2 k) of the slab, with L = 20 mm
Q_SOURCE, L, K_TRUE, Q_TRUE = 1e6, 0.02, 2.0, 2e4
SLAB = {"openphysics": "0.3", "name": "slab",
        "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                     "background": {"material": "wall"}},
        "materials": {"wall": {"thermal_conductivity": "2 W/(m K)"}},
        "physics": {"heat": {"type": "thermal.steady2d", "heat_source_density": "1e6 W/m^3",
                             "prescribed_temperature": {"left": "300 K"}, "inward_heat_flux": {"right": "2e4 W/m^2"}}},
        "mesh": {"element_size": "1 mm"},
        "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                 "points": [[f"{x} mm", "1 mm"] for x in XS]}]}}
K = {"name": "k", "path": "materials.wall.thermal_conductivity", "lower": "0.5 W/(m K)", "upper": "10 W/(m K)",
     "start": "1 W/(m K)"}
Q_FLUX = {"name": "q", "path": "physics.heat.inward_heat_flux.right", "lower": "0 W/m^2", "upper": "1e5 W/m^2",
          "start": "5e4 W/m^2"}
SLAB_SPEC = {"parameters": [K, Q_FLUX], "data": {"result": "derived.T"}}
#: the slab's spec started at the truth: for the cases whose assertions do not depend on the search's path, fewer runs
NEAR_SPEC = {"parameters": [{**K, "start": "2 W/(m K)"}, {**Q_FLUX, "start": "2e4 W/m^2"}], "data": {"result": "derived.T"}}
BAR = {"openphysics": "0.3", "name": "bar",
       "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                    "background": {"material": "steel"}},
       "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3}},
       "physics": {"bar": {"type": "mechanics.elasticity2d", "plane": "stress",
                           "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                           "traction": {"right": ["1e8 Pa", "0 Pa"]}}},
       "mesh": {"element_size": "1 mm"}}
BAR_SPEC = {"parameters": [{"name": "E", "path": "materials.steel.youngs_modulus", "lower": "100 GPa",
                            "upper": "300 GPa", "start": "150 GPa"}], "data": {}}
BAR_CSV = ("name,value,unit,sigma,result\nu,0.00998927,mm,1e-6,balance.maximum_displacement\n"
           "W,0.997861,J/m,1e-4,balance.strain_energy_per_depth\n")


def exact_temperature(x_m: float, k=K_TRUE, q=Q_TRUE) -> float:
    return 300.0 + (Q_SOURCE * L + q) * x_m / k - Q_SOURCE * x_m ** 2 / (2 * k)


def slab_rows(seed=0, sigma=0.05):
    """The slab's closed form at the probes plus seeded noise, in K."""
    noise = np.random.default_rng(seed).normal(0.0, sigma, len(XS))
    return [float(exact_temperature(x * 1e-3) + e) for x, e in zip(XS, noise)]


def csv_text(values, units=None, sigmas=0.05, names=None) -> str:
    units = units or ["K"] * len(values)
    sig = sigmas if isinstance(sigmas, list) else [sigmas] * len(values)
    names = names or [f"T{i}" for i in range(len(values))]
    return "name,value,unit,sigma\n" + "".join(
        f"{n},{v!r},{u},{'' if s is None else repr(s)}\n" for n, v, u, s in zip(names, values, units, sig))


SLAB_CSV = csv_text(slab_rows(0))


def b64(text_or_bytes) -> str:
    raw = text_or_bytes.encode("utf-8") if isinstance(text_or_bytes, str) else text_or_bytes
    return base64.b64encode(raw).decode("ascii")


def body(doc, spec, csv):
    return {"doc": doc, "spec": spec, "csv": b64(csv)}


def route(client, doc, spec, csv, timeout=300.0):
    """(status, record or None) of one fit through the run route."""
    reply = client.post("/api/fit/run", json=body(doc, spec, csv))
    assert reply.status_code == 200, reply.text
    run_id = reply.json()["run"]
    start = time.monotonic()
    while True:
        status = client.get(f"/api/fit/runs/{run_id}").json()
        if status["status"] != "running":
            break
        assert time.monotonic() - start < timeout, "the fit did not finish"
        time.sleep(0.02)
    record = client.get(f"/api/fit/runs/{run_id}/record").json() if status["status"] == "done" else None
    return status, record


def direct_spec(record_spec, path) -> dict:
    """The record's spec with its CSV at ``path``."""
    spec = copy.deepcopy(record_spec)
    spec["data"]["csv"] = str(path)
    return spec


def page(request: dict):
    """One request to the page module (studio_fit_runner.mjs), on the installed static folder."""
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True,
                         text=True, encoding="utf-8", timeout=120)
    assert out.returncode == 0, out.stderr
    return json.loads(out.stdout)


def hexed(value):
    """Every float as its hex text, for bit-for-bit comparison."""
    if isinstance(value, float):
        return value.hex()
    if isinstance(value, dict):
        return {k: hexed(v) for k, v in value.items()}
    if isinstance(value, list):
        return [hexed(v) for v in value]
    return value


def without_timings(fit: dict) -> dict:
    out = copy.deepcopy(fit)
    out.pop("timings", None)
    return out
