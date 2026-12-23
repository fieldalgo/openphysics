# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``flow.navier_stokes2d``: the Reynolds number of a pipe, an annulus or a plane channel, and ``W-LAMINAR-LIMIT``.

- The mean speed is the summary's flow rate (galerkin's own integral) over the area, to 1e-12, and the Reynolds
  number is 4 rho Q/(pi D mu) of a pipe, 2 rho Q/(pi (R_o + R_i) mu) of an annulus and 2 rho q/mu of a plane channel.
- Above 2300 the result is returned with the warning; just below there is none. The solution is not changed.
- Another domain (a post, a driven lid, a moving wall, a slip side, two fluids) and creeping flow get neither.
"""

import copy
import math

import pytest

from simcase import Document, run
from simcase.flow2d import LAMINAR_LIMIT

RHO, MU = 998.0, 1.002e-3
REST = ["0 m/s", "0 m/s"]


def document(prescribed, domain, dimension="2d", size="1 mm", features=()):
    component = {"dimension": dimension, "length_unit": "mm",
                 "domain": dict(zip(("xmin", "xmax", "ymin", "ymax"), domain)),
                 "background": {"material": "water"}, "features": list(features)}
    if dimension == "2d":
        component["depth"] = None
    return {"openphysics": "0.3", "name": "duct",
            "geometry": {"version": 1, "components": {"duct": component}},
            "materials": {"water": {"dynamic_viscosity": f"{MU} Pa s", "mass_density": f"{RHO} kg/m^3"}},
            "physics": {"flow": {"type": "flow.navier_stokes2d", "prescribed_velocity": prescribed}},
            "mesh": {"element_size": size}, "results": {"save_fields": False}}


def pipe(speed):
    return document({"right": REST, "bottom": ["0 m/s", f"{speed} m/s"]}, (0, 5, 0, 20), "axisymmetric")


def channel(speed):
    return document({"bottom": REST, "top": REST, "left": [f"{speed} m/s", "0 m/s"]}, (0, 20, 0, 4))


def solved(document_):
    return run(Document.from_dict(document_), verbose=False)


def flagged(result):
    return [d for d in result.doc.diagnostics if d.code == "W-LAMINAR-LIMIT"]


def value(entry):
    return entry["value"]


@pytest.mark.parametrize("document_, shape, diameter, area, reynolds", [
    (pipe(0.05), "pipe", 0.010, math.pi * 0.005**2, lambda q: 4 * RHO * q / (math.pi * 0.010 * MU)),
    (document({"left": REST, "right": REST, "bottom": ["0 m/s", "0.05 m/s"]}, (3, 5, 0, 10), "axisymmetric", "0.5 mm"),
     "annulus", 0.004, math.pi * (0.005**2 - 0.003**2), lambda q: 2 * RHO * q / (math.pi * 0.008 * MU)),
    (channel(0.05), "plane channel", 0.008, 0.004, lambda q: 2 * RHO * q / MU),
    # the same channel along y, driven downwards: the speed is a magnitude
    (document({"left": REST, "right": REST, "top": ["0 m/s", "-0.05 m/s"]}, (0, 4, 0, 20)),
     "plane channel", 0.008, 0.004, lambda q: 2 * RHO * q / MU)])
def test_reynolds_number_of_a_duct(document_, shape, diameter, area, reynolds):
    result = solved(document_)
    summary = result.summary()
    found = summary["duct_flow"]
    rates = summary["volumetric_flow_rate" if result.axisymmetric else "volumetric_flow_rate_per_depth"]
    end = "bottom" if "bottom" in rates and shape != "plane channel" else max(rates, key=lambda t: abs(value(rates[t])))
    flow = abs(value(rates[end]))
    assert found["shape"] == shape
    assert value(found["hydraulic_diameter"]) == pytest.approx(diameter, rel=1e-12)
    assert value(found["mean_speed"]) == pytest.approx(flow / area, rel=1e-12)
    assert value(found["reynolds_number"]) == pytest.approx(reynolds(flow), rel=1e-12)
    assert value(found["laminar_limit"]) == LAMINAR_LIMIT == 2300.0
    assert not flagged(result)
    assert any(line.startswith(f"{shape}: Reynolds number") for line in result.log)


def test_the_limit_warns_and_returns_the_result():
    below = solved(pipe(0.05))
    per_speed = value(below.summary()["duct_flow"]["reynolds_number"]) / 0.05     # the flow is linear in the speed
    assert not flagged(solved(pipe(0.999 * LAMINAR_LIMIT / per_speed)))
    above = solved(pipe(1.001 * LAMINAR_LIMIT / per_speed))
    found, = flagged(above)
    assert found.path == "physics.flow" and "may not be the real pressure loss" in found.message
    assert "W-LAMINAR-LIMIT" in "\n".join(above.log)
    assert any(d["code"] == "W-LAMINAR-LIMIT" for d in above.summary()["diagnostics"])
    # Studio's 2D physics page lists both in the values of the result
    from simcase.studio import physics2d_flow
    rows = {label: shown for label, shown, _unit in physics2d_flow.record(above)["values"]}
    assert rows["Reynolds number (pipe, mean speed)"] == pytest.approx(1.001 * LAMINAR_LIMIT, rel=1e-9)
    assert rows["Warning"] == found.message
    assert "Warning" not in {label for label, _shown, _unit in physics2d_flow.record(below)["values"]}


def test_running_a_document_twice_warns_once():
    doc = Document.from_dict(pipe(0.5))
    run(doc, verbose=False)
    assert len(flagged(run(doc, verbose=False))) == 1


POST = {"name": "post", "type": "circle", "cx": 10, "cy": 2, "r": 0.5, "material": None}


def _other():
    post = channel(0.05)
    post["geometry"]["components"]["duct"]["features"] = [POST]
    post["physics"]["flow"]["prescribed_velocity"]["outer"] = REST
    lid = document({"left": REST, "right": REST, "bottom": REST, "top": ["0.01 m/s", "0 m/s"]}, (0, 4, 0, 4))
    couette = channel(0.05)
    couette["physics"]["flow"]["prescribed_velocity"]["top"] = ["0.05 m/s", "0 m/s"]
    slip = channel(0.05)
    del slip["physics"]["flow"]["prescribed_velocity"]["top"]
    two = channel(0.05)
    two["materials"]["oil"] = {"dynamic_viscosity": "0.01 Pa s", "mass_density": "900 kg/m^3"}
    two["geometry"]["components"]["duct"]["features"] = [
        {"name": "film", "type": "rect", "x": 0, "y": 0, "w": 20, "h": 2, "material": "oil"}]
    creeping = copy.deepcopy(channel(0.05))
    creeping["physics"]["flow"]["type"] = "flow.stokes2d"
    return {"post": post, "lid": lid, "couette": couette, "slip": slip, "two fluids": two, "creeping": creeping}


@pytest.mark.parametrize("name", ["post", "lid", "couette", "slip", "two fluids", "creeping"])
def test_no_reynolds_number_elsewhere(name):
    result = solved(_other()[name])
    assert result.duct_flow() is None and "duct_flow" not in result.summary() and not flagged(result)
