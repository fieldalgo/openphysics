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

from simcase import Document, DocumentError, flow2d, run
from simcase.diagnostics import unacknowledged_warnings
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


# -- before the solve: reading the document says it when the inlet's velocity is given

def read(document_):
    doc = Document.from_dict(document_)
    doc.validate()
    return doc


@pytest.mark.parametrize("document_", [
    pipe(0.05), channel(0.05),
    document({"left": REST, "right": REST, "bottom": ["0 m/s", "0.05 m/s"]}, (3, 5, 0, 10), "axisymmetric", "0.5 mm"),
    document({"left": REST, "right": REST, "top": ["0 m/s", "-0.05 m/s"]}, (0, 4, 0, 20))])
def test_the_expected_reynolds_number_is_that_of_the_solved_flow(document_):
    expected = flow2d.expected_duct_flow(read(document_))
    solved_ = solved(document_).duct_flow()
    assert expected["shape"] == solved_["shape"]
    for key in ("hydraulic_diameter", "mean_speed", "reynolds_number"):
        assert expected[key] == pytest.approx(solved_[key], rel=1e-9), key


def test_reading_the_document_warns_and_the_run_does_not_repeat_it():
    fast = pipe(0.5)
    doc = read(fast)
    found, = [d for d in doc.diagnostics if d.code == "W-LAMINAR-LIMIT"]
    assert found.path == "physics.flow" and "turbulent" in found.message and "friction-factor" in found.message
    assert "W-LAMINAR-LIMIT" not in {d.code for d in read(pipe(0.05)).diagnostics}
    assert flagged(solved(fast)) == [found]
    fast["physics"]["flow"]["accept"] = {"W-LAMINAR-LIMIT": "a laminar reference"}
    assert unacknowledged_warnings(read(fast).diagnostics) == []


def test_a_stopped_iteration_of_a_turbulent_pipe_says_so():
    pipe_ = document({"right": REST, "bottom": ["0 m/s", "1.5 m/s"]}, (0, 12.5, 0, 100), "axisymmetric", "5 mm")
    with pytest.raises(DocumentError) as caught:
        flow2d.convergence_refusal(ValueError("stagnated"), "physics.flow", flow2d.expected_duct_flow(read(pipe_)))
    assert caught.value.code == "E-DOMAIN" and "is 3.735e+04, above 2300" in str(caught.value)
    assert "friction-factor formula" in str(caught.value) and "lower the velocity" not in str(caught.value)
    with pytest.raises(DocumentError, match="lower the velocity"):
        flow2d.convergence_refusal(ValueError("stagnated"), "physics.flow")


@pytest.mark.parametrize("name", ["post", "lid", "couette", "slip", "two fluids"])
def test_no_expected_reynolds_number_elsewhere(name):
    assert flow2d.expected_duct_flow(read(_other()[name])) is None


def test_a_flow_that_a_traction_drives_has_no_speed_before_the_solve():
    driven = channel(0.05)
    driven["physics"]["flow"]["prescribed_velocity"].pop("left")
    driven["physics"]["flow"]["traction"] = {"left": ["100 Pa", "0 Pa"]}
    assert flow2d.expected_duct_flow(read(driven)) is None


def test_a_creeping_flow_that_gives_a_density_is_warned_too():
    """The creeping solve reads no density: water at 1.5 m/s in a 25 mm pipe came out at 82 Pa/m, a twelfth of the real loss."""
    fast = pipe(1.5)
    fast["physics"]["flow"]["type"] = "flow.stokes2d"
    found, = [d for d in read(fast).diagnostics if d.code == "W-LAMINAR-LIMIT"]
    assert "turbulent" in found.message and "converge" not in found.message
    assert "W-LAMINAR-LIMIT" not in {d.code for d in read(_other()["creeping"]).diagnostics}
    del fast["materials"]["water"]["mass_density"]
    assert "W-LAMINAR-LIMIT" not in {d.code for d in read(fast).diagnostics}
    assert "take flow.navier_stokes2d with a mass_density" in read(fast).summary()


@pytest.mark.parametrize("document_", [
    channel(0.05), pipe(0.05), document({"left": REST, "right": REST, "top": ["0 m/s", "-0.05 m/s"]}, (0, 4, 0, 20))])
def test_the_pressure_loss_is_positive_along_the_flow_and_printed(document_):
    result = solved(document_)
    assert result.duct_flow()["pressure_loss"] > 0
    assert any("pressure loss between the ends" in line for line in result.log)


def test_the_mean_over_an_end_is_weighted_by_the_radius():
    """p = r on a disk of radius R has the mean 2 R / 3; on a line of height H, p = y has H / 2."""
    from galerkin.mesh import rectangle_mesh
    mesh = rectangle_mesh(2.0, 3.0, 4, 6)
    assert flow2d.end_pressures(mesh, mesh.nodes[:, 0], True, 1) == pytest.approx((4 / 3, 4 / 3), rel=1e-12)
    assert flow2d.end_pressures(mesh, mesh.nodes[:, 1], False, 0) == pytest.approx((1.5, 1.5), rel=1e-12)


def test_the_shipped_pipe_loses_what_hagen_poiseuille_and_its_entrance_give():
    from simcase import examples
    loss = run(Document.from_dict(examples.document("flow_pipe_pressure_loss")), verbose=False).summary()["duct_flow"]["pressure_loss"]
    developed = 32 * MU * 0.05 / 0.010**2 * 0.5                        # Pa
    assert loss["unit"] == "Pa" and developed < loss["value"] < developed + 1.5 * RHO * 0.05**2 / 2
