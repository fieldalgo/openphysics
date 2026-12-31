# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""thermal.transient_conjugate2d warns where thermal.conjugate2d warns on the same document (independent review: the
fluid part of an inlet's conduction was silent here). Registered before the code: an inlet whose conduction makes the heated part's temperature rise more than 5 % off that behind an unheated
duct warns W-INLET-CONDUCTION with its cause, through the fluid or out of the solid, each part judged as the steady
kind judges it (1 % and 5 % of the largest heat rate); within 1 % it is silent (met for a heated fluid; with a heated
wall the steady kind's own rule warns the solid part, see the page). Each warning case failed before the change."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "transient_conjugate_channel.json"
METAL = {"thermal_conductivity": "70 W/(m K)", "volumetric_heat_capacity": "1.1e6 J/(m^3 K)",
         "dynamic_viscosity": "1e-3 Pa s", "mass_density": "900 kg/m^3"}


def channel(speed, wall_k, q, where, times, fluid=None, upstream=False, length=20):
    """The shipped channel without its floor flux, heated by ``q`` in the fluid between the walls, in the walls or
    both; with ``upstream`` behind an unheated duct of 20 mm (the reference)."""
    d = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    comp = d["geometry"]["components"]["channel"]
    shift = 20 if upstream else 0
    comp["domain"].update(xmin=-shift, xmax=length)
    for f in comp["features"]:
        f.update(x=-shift, w=length + shift)
    comp["features"].append({"name": "heated", "type": "rect", "x": 0, "y": 1, "w": length, "h": 2, "material": "water"})
    walls = ["lower", "upper"]
    if upstream:
        comp["features"] += [{"name": f"{w}_heated", "type": "rect", "x": 0, "y": y, "w": length, "h": 1,
                              "material": "aluminium"} for w, y in (("lower", 0), ("upper", 3))]
        walls = ["lower_heated", "upper_heated"]
    d["materials"]["aluminium"]["thermal_conductivity"] = wall_k
    if fluid:
        d["materials"]["water"].update(fluid)
    p = d["physics"]["cooling"]
    p.pop("inward_heat_flux")
    p.pop("accept", None)
    p["flow"]["prescribed_velocity"]["left"] = [speed, "0 m/s"]
    p["heat_source_density"] = {**({"heated": q} if where in ("fluid", "both") else {}),
                                **({w: q for w in walls} if where in ("solid", "both") else {})}
    d["study"]["time"]["values"] = times
    d["results"]["save_fields"] = False
    return d


def steady(tree):
    s = copy.deepcopy(tree)
    p = s["physics"]["cooling"]
    p["type"] = "thermal.conjugate2d"
    p.pop("initial_temperature")
    s["study"] = {"type": "single"}
    return s


def solved(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def told(result, code):
    return [d.message for d in result.doc.diagnostics if d.code == code]


def rise(result):
    """The largest temperature rise over the 310 K inlet at the last output, on the heated part (x >= 0)."""
    nodes, T = np.asarray(result.mesh.nodes), np.asarray(result.temperature)[-1]
    return float(T[nodes[:, 0] >= -1e-12].max() - 310.0)


@pytest.mark.slow
def test_i1_a_heated_liquid_metal_is_off_by_more_than_5_percent_and_warns_through_the_fluid():
    """Liquid metal at 20 mm/s heated by 1e7 W/m^3 between walls of 1 W/(m K): 16 % low against the duct behind an
    unheated one; before the change silent (the review)."""
    times = [0, 20, 40]
    result = solved(channel("20 mm/s", "1 W/(m K)", "1e7 W/m^3", "fluid", times, METAL))
    reference = solved(channel("20 mm/s", "1 W/(m K)", "1e7 W/m^3", "fluid", times, METAL, upstream=True))
    assert rise(result) < 0.95 * rise(reference)
    (message,) = told(result, "W-INLET-CONDUCTION")
    assert "by conduction through the entering fluid" in message and "at 40 s" in message


@pytest.mark.slow
def test_i3_both_parts_as_the_steady_kind_judges_them():
    """Water at 0.1 mm/s, the fluid and the walls (0.03 W/(m K)) heated by 1e5 W/m^3, near its steady state at 4000 s:
    each part's share as the steady kind's on the same document to 1e-3 of the largest heat rate, and the same parts
    told."""
    tree = channel("0.1 mm/s", "0.03 W/(m K)", "1e5 W/m^3", "both", [0, 2000, 4000])
    transient, still = solved(tree), solved(steady(tree))
    parts = transient.inlet_findings()["conduction"]["left"]
    expected = still.inlet_conduction(still.boundary_flows())["left"]
    assert set(parts) == set(expected) == {"solid", "fluid"}
    for part, (_rate, share, _t) in parts.items():
        assert abs(share - expected[part][1]) <= 1e-3
    (message,) = told(transient, "W-INLET-CONDUCTION")
    assert "out of the solid" in message and "by conduction through the entering fluid" in message


@pytest.mark.slow
def test_i2_a_fast_inlet_within_1_percent_is_silent():
    """Water at 10 mm/s heated between insulating walls: within 1 % of the duct behind an unheated one, no warning."""
    times = [0, 20, 60]
    result = solved(channel("10 mm/s", "0.03 W/(m K)", "1e5 W/m^3", "fluid", times))
    reference = solved(channel("10 mm/s", "0.03 W/(m K)", "1e5 W/m^3", "fluid", times, upstream=True))
    assert abs(rise(result) - rise(reference)) <= 0.01 * rise(reference)
    assert not told(result, "W-INLET-CONDUCTION")
