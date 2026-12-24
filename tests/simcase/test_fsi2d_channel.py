# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``fsi.steady2d`` and ``fsi.transient2d`` in a channel: the laminar limit, an inlet beside a solid wall, a wall that
moves at the inlet, and a fluid solve that fails. Criteria registered before the change (2026-12-23):

- the Reynolds number is 2 rho U (H - t) / mu of a channel with an elastic floor layer of thickness t, and that of
  ``flow.navier_stokes2d`` on the fluid's rectangle, within 1e-6; ``W-LAMINAR-LIMIT`` at ``physics.<name>`` at 2,400 and
  5,000 and not at 2,200; when transient, the largest over the times; none for a domain that is no channel;
- an inlet beside a held solid carries U (H - t) within 1e-9 (without the change it lacks h/(6 H'), H' = H - t), and one
  of a single element says so (``W-PRESCRIBED-FLOW``);
- an inlet beside a solid that can move is refused before the solve, ``E-CONTRACT`` at its name, steady too; a steady
  solid that slides along a wall at rest is solved as before;
- a fluid solve that fails is ``E-DOMAIN`` at ``physics.<name>`` and writes nothing.
"""

import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.fsi as engine  # noqa: E402
from galerkin.navier_stokes import NavierStokesConvergenceError  # noqa: E402
from galerkin.transient_navier_stokes import TransientNavierStokesConvergenceError  # noqa: E402
from simcase import Document, DocumentError, flow2d, fsi2d, run  # noqa: E402

HEIGHT, LAYER, SPEED = 0.5, 0.1, 0.1
OPEN = HEIGHT - LAYER
SOFT = {"value": "200 kPa", "accept": {"W-MAGNITUDE": "a model soft solid"}}


def channel(reynolds=100.0, held=("bottom", "left"), order=("left", "top"), size=0.1, displacement="0 m", height=HEIGHT):
    """A 2 m x 0.5 m channel whose floor is an elastic layer 0.1 m thick; the inflow is uniform."""
    given = {"left": [f"{SPEED} m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"]}
    return {
        "openphysics": "0.3", "name": "a channel with an elastic floor",
        "geometry": {"version": 1, "components": {"channel": {
            "dimension": "2d", "length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": height}, "background": {"material": "fluid"},
            "features": [{"name": "layer", "type": "rect", "x": 0, "y": 0, "w": 2, "h": LAYER, "material": "rubber"}]}}},
        "materials": {"fluid": {"mass_density": "1 kg/m^3",
                                "dynamic_viscosity": f"{2 * SPEED * (height - LAYER) / reynolds!r} Pa s"},
                      "rubber": {"youngs_modulus": SOFT, "poisson_ratio": 0.3}},
        "physics": {"fsi": {"type": "fsi.steady2d", "solid_regions": ["layer"],
                            "prescribed_velocity": {name: given[name] for name in order},
                            "prescribed_displacement": {name: [displacement, "0 m"] for name in held}}},
        "mesh": {"element_size": f"{size} m"}, "study": {"type": "single"},
        "results": {"save_fields": True, "plots": False}}


def transient(data, inflow, steps=4, dt=0.05):
    times = [round(dt * k, 10) for k in range(steps + 1)]
    data["physics"]["fsi"]["type"] = "fsi.transient2d"
    data["physics"]["fsi"]["prescribed_velocity"]["left"] = {
        "x": {"waveform": "table", "time": {"unit": "s", "values": times}, "values": {"unit": "m/s", "values": inflow}},
        "y": "0 m/s"}
    data["materials"]["rubber"]["mass_density"] = "1000 kg/m^3"
    data["study"] = {"type": "transient", "time": {"values": times, "unit": "s"}}
    return data


def solved(data):
    return run(Document.from_dict(data), verbose=False)


def warned(result, code):
    return [d for d in result.doc.diagnostics if d.code == code]


def refused(data):
    with pytest.raises(DocumentError) as info:
        solved(data)
    return info.value


def never(monkeypatch):
    def engine_called(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "solve_fsi_steady_2d", engine_called)
    monkeypatch.setattr(engine, "solve_transient_fsi_2d", engine_called)


# ----------------------------------------------------------------------------- the laminar limit

@pytest.mark.parametrize("reynolds, says", [(2200.0, False), (2400.0, True), (5000.0, True)])
def test_the_laminar_limit_of_a_channel_with_an_elastic_floor(reynolds, says):
    r = solved(channel(reynolds, size=0.05))
    assert r.duct_flow["reynolds_number"] == pytest.approx(reynolds, rel=1e-6)
    found = warned(r, "W-LAMINAR-LIMIT")
    assert [d.path for d in found] == (["physics.fsi"] if says else [])
    summary = r.summary()
    assert summary["duct_flow"]["reynolds_number"]["value"] == r.duct_flow["reynolds_number"]
    assert summary["duct_flow"]["laminar_limit"]["value"] == flow2d.LAMINAR_LIMIT == 2300.0
    assert ("W-LAMINAR-LIMIT" in "\n".join(r.log)) is says


def test_the_reynolds_number_is_that_of_the_flow_document():
    alone = channel(400.0)
    component = alone["geometry"]["components"]["channel"]
    component["domain"]["ymin"], component["features"] = LAYER, []
    del alone["materials"]["rubber"]
    still = ["0 m/s", "0 m/s"]
    alone["physics"] = {"flow": {"type": "flow.navier_stokes2d", "prescribed_velocity": {
        "bottom": still, "top": still, "left": [f"{SPEED} m/s", "0 m/s"]}}}
    flow, coupled = solved(alone).duct_flow(), solved(channel(400.0)).duct_flow
    for key in ("reynolds_number", "mean_speed", "hydraulic_diameter"):
        assert coupled[key] == pytest.approx(flow[key], rel=1e-6)
    assert coupled["shape"] == flow["shape"] == "plane channel"


def divided(data, bottom, low=0.2, high=0.35):
    """The channel with a wall over the middle of both ends: three strips of fluid at each end, whose outer edges have
    names, the middle ones at rest. ``bottom``: where the fluid starts."""
    strips, y = [], [bottom, low, high, HEIGHT]
    for end, x in (("in", 0.0), ("out", 1.9)):
        for k in range(3):
            strips.append({"name": f"{end}{k}", "type": "rect", "x": x, "y": y[k], "w": 0.1, "h": round(y[k + 1] - y[k], 10),
                           "material": "fluid"})
    component = data["geometry"]["components"]["channel"]
    component["features"] = [*component["features"], *strips]
    component["selections"] = {**{f"in{k}_edge": {"boundary": f"in{k}.left"} for k in range(3)},
                               "out1_edge": {"boundary": "out1.right"}}
    (_name, entry), = data["physics"].items()
    velocity = entry["prescribed_velocity"]
    inflow, still = velocity.pop("left"), ["0 m/s", "0 m/s"]
    velocity.update(in1_edge=still, out1_edge=still, in0_edge=inflow, in2_edge=inflow)
    return data


def test_an_end_divided_by_a_wall_is_one_end():
    """Registered for the second review: the flows of both openings join in the channel, as ``flow.navier_stokes2d`` counts."""
    alone = channel(400.0, size=0.05)
    component = alone["geometry"]["components"]["channel"]
    component["domain"]["ymin"], component["features"] = LAYER, []
    del alone["materials"]["rubber"]
    still = ["0 m/s", "0 m/s"]
    alone["physics"] = {"flow": {"type": "flow.navier_stokes2d", "prescribed_velocity": {
        "bottom": still, "top": still, "left": [f"{SPEED} m/s", "0 m/s"]}}}
    flow, r = solved(divided(alone, LAYER)).duct_flow(), solved(divided(channel(400.0, size=0.05), LAYER))
    for key in ("reynolds_number", "mean_speed", "hydraulic_diameter"):
        assert r.duct_flow[key] == pytest.approx(flow[key], rel=1e-6), key
    assert flow["hydraulic_diameter"] == pytest.approx(2 * OPEN, rel=1e-9)
    assert not warned(r, "W-LAMINAR-LIMIT")
    ends = openings(divided(channel(400.0, size=0.05), LAYER))
    assert len(ends) == 2 and all(len(crossed) < len(every) for crossed, every in ends)


def test_a_divided_channel_above_the_limit_is_warned_about():
    """At 3,000 each opening alone carries 1,500, below the limit."""
    r = solved(divided(channel(3000.0 / 0.95, size=0.05), LAYER, 0.29, 0.31))              # 0.38 m of 0.4 m is open
    assert r.duct_flow["reynolds_number"] == pytest.approx(3000.0, rel=1e-6)
    assert [d.path for d in warned(r, "W-LAMINAR-LIMIT")] == ["physics.fsi"]


def test_channels_a_solid_keeps_apart_are_refused():
    """A plate from end to end leaves two fluids: the engine takes one, so no document has a Reynolds number for each."""
    data = channel(100.0, held=("left", "right"))
    data["geometry"]["components"]["channel"]["features"][0].update(y=0.1, h=0.1)
    data["physics"]["fsi"]["prescribed_velocity"]["bottom"] = ["0 m/s", "0 m/s"]
    assert "must be connected" in str(refused(data))


def flap(reynolds, **velocities):
    """A flap on the floor of the channel; the solid does not reach a wall over its whole length."""
    data = channel(reynolds, held=("bottom",), size=0.05)
    data["geometry"]["components"]["channel"]["features"] = [
        {"name": "layer", "type": "rect", "x": 0.5, "y": 0, "w": 0.05, "h": 0.05, "material": "rubber"}]
    data["physics"]["fsi"]["prescribed_velocity"] = {
        "bottom": ["0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"], "left": [f"{SPEED} m/s", "0 m/s"], **velocities}
    data["physics"]["fsi"]["prescribed_velocity"] = {
        k: v for k, v in data["physics"]["fsi"]["prescribed_velocity"].items() if v is not None}
    return data


def openings(data):
    """``channel_openings`` of a document, without a solve."""
    doc = Document.from_dict(data)
    doc.validate()
    return fsi2d.channel_openings(doc, fsi2d.build(doc).mesh)


def test_a_channel_with_a_flap_is_a_channel():
    """Registered at 5,000 too, not met: the steady flow past a flap does not converge there."""
    r = solved(flap(2400.0 * OPEN / HEIGHT))                      # the flap's channel is open over the whole height
    assert r.duct_flow["reynolds_number"] == pytest.approx(2400.0, rel=1e-6)
    assert [d.path for d in warned(r, "W-LAMINAR-LIMIT")] == ["physics.fsi"]


def test_what_is_no_channel():
    assert len(openings(flap(100.0))) == 2
    assert openings(flap(100.0, top=None)) is None                                 # open above
    assert openings(flap(100.0, top=["0.1 m/s", "0 m/s"])) is None                 # a moving wall
    assert openings(flap(100.0, left=["0 m/s", "0.1 m/s"])) is None                # nothing crosses the left end
    step = flap(100.0, outer=["0 m/s", "0 m/s"])
    step["geometry"]["components"]["channel"]["features"].append(
        {"name": "step", "type": "rect", "x": 1.0, "y": 0, "w": 1.0, "h": 0.2, "material": None})
    assert openings(step) is None                                                  # not a rectangle


def test_a_transient_channel_reports_its_largest_reynolds_number():
    """Its wall is stiff: a soft one that moves sends a little more or less through the outlet than comes in."""
    data = transient(channel(2400.0), [0.0, 0.05, 0.1, 0.05, 0.02])
    data["materials"]["rubber"]["youngs_modulus"] = "200 GPa"
    r = solved(data)
    assert r.duct_flow["reynolds_number"] == pytest.approx(2400.0, rel=1e-6)       # at 0.1 s, not at the last time
    assert [d.path for d in warned(r, "W-LAMINAR-LIMIT")] == ["physics.fsi"]
    flow = r.prescribed_flow["left"]
    asked = -OPEN * np.array([0.05, 0.1, 0.05, 0.02])
    assert np.max(np.abs(flow["requested"] - asked)) <= 1e-12 * OPEN
    assert np.max(np.abs(flow["actual"] - asked)) <= 1e-9 * SPEED * OPEN
    assert not warned(r, "W-PRESCRIBED-FLOW")
    assert r.summary()["prescribed_flow"]["left"]["actual"]["unit"] == "m^2/s"


# ----------------------------------------------------------------------------- the inlet beside a solid

@pytest.mark.parametrize("size, elements", [(0.14, 4), (0.08, 8), (0.04, 16)])
def test_an_inlet_beside_a_held_solid_carries_its_flow(size, elements, monkeypatch):
    data = channel(size=size)
    r = solved(data)
    assert len(r.fluid.boundary_edges["left"]) == elements
    rate = r.solved.flow.volumetric_flow_rate_per_depth["left"]
    assert rate == pytest.approx(-SPEED * OPEN, rel=1e-9)
    assert r.prescribed_flow["left"]["actual"][0] == pytest.approx(rate, rel=1e-12)
    assert r.prescribed_flow["left"]["corrected_points"] == 1
    assert r.corner_points_taken_from["left"] == {"interface": 1}
    assert not warned(r, "W-PRESCRIBED-FLOW")
    # without the change the corner's zero costs h/6 of the inlet
    monkeypatch.setattr(flow2d, "MIDPOINT_CHANGE_LIMIT", 0.0)
    rate = solved(data).solved.flow.volumetric_flow_rate_per_depth["left"]
    assert 1.0 + rate / (SPEED * OPEN) == pytest.approx(1.0 / (6 * elements), rel=1e-6)


def test_an_inlet_of_one_element_says_what_it_carries():
    r = solved(channel(size=0.05, height=0.13))                                    # 0.03 m open, one element
    assert len(r.fluid.boundary_edges["left"]) == 1
    assert r.prescribed_flow["left"]["uncorrected_points"] == 1
    found, = warned(r, "W-PRESCRIBED-FLOW")
    assert found.path == "physics.fsi.prescribed_velocity.left" and "16.7 % off" in found.message


@pytest.mark.parametrize("kind", ["steady", "transient"])
@pytest.mark.parametrize("change", [dict(held=("bottom",)), dict(held=("bottom",), order=("top", "left")),
                                    dict(displacement="1 mm")])
def test_an_inlet_beside_a_solid_that_moves_is_refused(kind, change, monkeypatch):
    never(monkeypatch)
    data = channel(**change)
    found = refused(data if kind == "steady" else transient(data, [0.0, 0.1, 0.1, 0.1, 0.1]))
    assert (found.code, found.path) == ("E-CONTRACT", "physics.fsi.prescribed_velocity.left")
    assert "(0, 0.1) m, where the solid can move" in str(found) and "hold the solid there" in str(found)


def test_a_steady_solid_slides_along_a_wall_at_rest():
    """A block held at its right side, whose foot slides on the floor: both the floor and the interface are at rest."""
    data = flap(20.0)
    feature, = data["geometry"]["components"]["channel"]["features"]
    feature.update(x=1.5, w=0.5, h=0.2)
    data["physics"]["fsi"]["prescribed_displacement"] = {"right": ["0 m", "0 m"]}
    data["physics"]["fsi"]["displacement_probes"] = {"foot": ["1.5 m", "0 m"]}
    r = solved(data)
    assert abs(r.probes["foot"][0]) > 1e-9                                         # it does slide
    assert r.corner_points_taken_from["bottom"]["interface"] == 1


# ----------------------------------------------------------------------------- a fluid solve that fails

def test_a_steady_fluid_that_does_not_converge_is_e_domain(tmp_path):
    from simcase.cli import main
    import json
    data = channel(2e5)
    found = refused(data)
    assert (found.code, found.path) == ("E-DOMAIN", "physics.fsi")
    assert "the flow solve failed in coupling iteration 0" in str(found) and "normalized residual" in str(found)
    assert "initial_velocity" not in str(found)                        # the engine's advice, which no document takes
    assert isinstance(found.__cause__.__cause__, NavierStokesConvergenceError)           # the coupling's error between
    (tmp_path / "case.json").write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(tmp_path / "case.json"), "--out", str(tmp_path / "out")]) != 0
    assert not (tmp_path / "out" / "summary.json").exists()


def test_a_refusal_does_not_advise_what_no_document_takes(monkeypatch):
    """galerkin's own message after its last step, stopped after one here, advises ``initial_velocity``."""
    import galerkin.navier_stokes as solver
    monkeypatch.setattr(solver, "_NEWTON_STEPS", 1)
    data = channel(2000.0)
    alone = copy.deepcopy(data)
    alone["geometry"]["components"]["channel"].update(features=[])
    del alone["materials"]["rubber"]
    still = ["0 m/s", "0 m/s"]
    alone["physics"] = {"flow": {"type": "flow.navier_stokes2d", "prescribed_velocity": {
        "bottom": still, "top": still, "left": [f"{SPEED} m/s", "0 m/s"]}}}
    for document in (data, alone):
        found = refused(document)
        assert found.code == "E-DOMAIN" and "initial_velocity" in str(found.__cause__.__cause__ or found.__cause__)
        assert "initial_velocity" not in str(found) and "and 1 Newton steps (normalized residual" in str(found)


def test_a_transient_fluid_error_is_e_domain(monkeypatch):
    def fails(*_a, **_k):
        raise TransientNavierStokesConvergenceError("no convergence", 1, ())
    monkeypatch.setattr(engine, "solve_transient_fsi_2d", fails)
    found = refused(transient(channel(), [0.0, 0.1, 0.1, 0.1, 0.1]))
    assert (found.code, found.path) == ("E-DOMAIN", "physics.fsi")
