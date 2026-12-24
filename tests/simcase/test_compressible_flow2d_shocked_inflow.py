# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""flow.compressible2d: W-INFLOW-SHOCKED when a shock reaches a supersonic inflow in the judged last tenth, with the
share of the side's edges and its mass flow against the prescribed state's; quiet in a started channel;
I-STARTUP-MISUSE when the inflow is shocked only while the run starts (X1 of the compressible2d steady review; lab
registration X1, gates G1 and G2 on small channels; the judged cases S1-S10 run in the study)."""
import math

import pytest

from simcase import Document, run

G, R = 1.4, 287.05
RHO = 1e5 / (R * 300.0)
A = math.sqrt(G * R * 300.0)
U = 2.0 * A
STATE = {"mass_density": f"{RHO!r} kg/m^3", "velocity": [f"{U!r} m/s", "0 m/s"], "pressure": "100000 Pa"}
INFLOW = {"mass_density": STATE["mass_density"], "prescribed_velocity": STATE["velocity"], "pressure": "100000 Pa"}


def channel(outflow, initial=STATE, transits=12.0):
    """A 1 m x 0.2 m channel, Mach 2 air in through the left, ``outflow`` on the right, slip walls, 100 mm cells."""
    entry = {"initial": initial, "supersonic_inflow": {"left": INFLOW}, "slip_wall": ["bottom", "top"],
             "end_time": f"{transits * 1.0 / (U + A)!r} s", **outflow}
    return {"openphysics": "0.3", "name": "channel",
            "geometry": {"version": 1, "components": {"box": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1.0, "ymin": 0, "ymax": 0.2},
                "background": {"material": "air"}, "features": []}}},
            "materials": {"air": {"heat_capacity_ratio": 1.4, "specific_gas_constant": "287.05 J/(kg K)",
                                  "source": "calorically perfect air"}},
            "physics": {"gas": {"type": "flow.compressible2d", **entry}}, "mesh": {"element_size": "100 mm"},
            "study": {"type": "single"}, "results": {"save_fields": False, "plots": False}}


def solved(data):
    d = Document.from_dict(data)
    d.validate()
    return d, run(d, verbose=False)


def test_a_shock_driven_out_of_the_inflow_warns_with_its_share_and_mass_flow():
    d, r = solved(channel({"subsonic_outflow": {"right": {"pressure": "800000 Pa"}}}))
    (found,) = [x for x in d.diagnostics if x.code == "W-INFLOW-SHOCKED"]
    assert found.path == "physics.gas.supersonic_inflow.left" and "in the judged last tenth" in found.message
    k, e = r.solved.shocked_inflow_edges_at_end_by_tag["left"]
    assert k == e > 0 and f"({k} of its {e} supersonically entering edges at the end" in found.message
    s = r.summary()
    assert s["steady_state"]["inflow_shocked"] is True and "W-INFLOW-SHOCKED" in s["steady_state"]["line"]
    # G2: the ratio in the words is the side's mean over the prescribed state's, from the summary's own numbers
    mean = s["boundary_mass_flow_per_depth"]["left"]["mean"]["value"]
    ratio = mean / (-RHO * U * 0.2)
    assert ratio < 0.99 and f"is {ratio:.4g} of the prescribed state's" in found.message
    assert r.inflow_mass_flow_ratio("left") == pytest.approx(ratio, rel=1e-12)


def test_a_started_channel_is_quiet():
    d, r = solved(channel({"supersonic_outflow": ["right"]}))
    assert not any(x.code in ("W-INFLOW-SHOCKED", "I-STARTUP-MISUSE") for x in d.diagnostics)
    s = r.summary()
    assert s["steady_state"]["inflow_shocked"] is False
    assert s["steady_state"]["line"].startswith("the mass flow and the force on the boundaries have settled to 1e-2")
    assert "the flow inside is not judged" in s["steady_state"]["line"]
    assert r.inflow_mass_flow_ratio("left") == pytest.approx(1.0, rel=1e-9)


def test_a_shocked_inflow_only_while_the_run_starts_is_startup_misuse():
    rest = {"mass_density": STATE["mass_density"], "velocity": ["0 m/s", "0 m/s"], "pressure": "100000 Pa"}
    d, r = solved(channel({"supersonic_outflow": ["right"]}, initial=rest))
    codes = {(x.code, x.path) for x in d.diagnostics}
    assert ("I-STARTUP-MISUSE", "physics.gas.supersonic_inflow.left") in codes
    assert not any(c == "W-INFLOW-SHOCKED" for c, _p in codes)
    assert r.summary()["steady_state"]["inflow_shocked"] is False
