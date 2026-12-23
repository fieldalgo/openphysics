# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.transient_buoyant2d`` takes the inlet profiles of ``thermal.buoyant2d``, constant in time."""
import numpy as np
import pytest

import simcase
from simcase import Document
from simcase.diagnostics import DocumentError

KINDS = ("thermal.buoyant2d", "thermal.transient_buoyant2d")
DEVELOPED = {"profile": "fully_developed", "mean_velocity": ["0.05 m/s", "0 m/s"]}
TABLE = {"profile": "table", "position": [["0 mm", "0 mm"], ["0 mm", "5 mm"], ["0 mm", "10 mm"]],
         "values": [["0 m/s", "0 m/s"], ["0.08 m/s", "0 m/s"], ["0 m/s", "0 m/s"]]}


def channel(kind, inlet):
    """Air through a 30 mm x 10 mm channel, 5 K cooler at the inlet than the gas below the channel."""
    wall = ["0 m/s", "0 m/s"]
    entry = {"type": kind, "reference_temperature": "293.15 K", "gravitational_acceleration": ["0 m/s^2", "-9.8 m/s^2"],
             "flow": {"prescribed_velocity": {"bottom": wall, "top": wall, "left": inlet},
                      "traction": {"right": ["0 Pa", "0 Pa"]}},
             "prescribed_temperature": {"left": "293.15 K"},
             "convection": {"bottom": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "298.15 K"}}}
    study = {"type": "single"}
    if kind == KINDS[1]:
        entry["initial_temperature"] = "293.15 K"
        study = {"type": "transient", "time": {"unit": "s", "values": [0, 0.05, 0.1]}}
    air = {"mass_density": "1.2 kg/m^3", "dynamic_viscosity": "1.8e-5 Pa*s", "specific_heat_capacity": "1005 J/(kg K)",
           "thermal_conductivity": "0.0257 W/(m K)", "isobaric_expansion_coefficient": "0.0034 1/K", "source": "round"}
    return {"openphysics": "0.3", "name": "channel", "geometry": {"version": 1, "components": {"channel": {
        "dimension": "2d", "length_unit": "mm", "depth": "1 m", "domain": {"xmin": 0, "xmax": 30, "ymin": 0, "ymax": 10},
        "background": {"material": "air"}}}}, "materials": {"air": air}, "physics": {"flow": entry},
        "mesh": {"element_size": "2.5 mm"}, "study": study, "results": {"save_fields": False, "plots": False}}


def inlet_velocity(kind, inlet):
    """The solved velocity at the inlet's P2 points (at the last instant) and its outward flow rate."""
    result = simcase.run(Document.from_dict(channel(kind, inlet)), verbose=False)
    arrays, summary = result.arrays(), result.summary()
    velocity = np.asarray(arrays["velocity"])
    velocity = velocity[-1] if velocity.ndim == 3 else velocity
    nodes = np.asarray(arrays["node_coordinates"])[arrays["flow_node_to_node"]]
    edges = np.asarray(arrays["flow_edges"])
    points = np.concatenate([nodes, 0.5 * (nodes[edges[:, 0]] + nodes[edges[:, 1]])])
    flow = summary.get("last_instant", summary)["volumetric_flow_rate_per_depth"]["left"]["value"]
    return velocity[points[:, 0] < 1e-12], flow


@pytest.mark.parametrize("inlet, rate", [(DEVELOPED, 5e-4), (TABLE, 4e-4)])
def test_a_profile_is_that_of_the_steady_kind(inlet, rate):
    (steady, _), (transient, flow) = inlet_velocity(KINDS[0], inlet), inlet_velocity(KINDS[1], inlet)
    assert steady.tobytes() == transient.tobytes() and np.ptp(steady[:, 0]) > 0.05
    assert flow == pytest.approx(-rate, rel=1e-9)


def test_a_profile_that_changes_in_time_is_refused():
    series = {"profile": "fully_developed", "mean_velocity": {"unit": "m/s", "values": [[0, 0], [0.05, 0], [0.05, 0]]}}
    with pytest.raises(DocumentError) as error:
        Document.from_dict(channel(KINDS[1], series))
    found = [(d.code, d.path) for d in error.value.diagnostics if d.code.startswith("E-")]
    assert found == [("E-CONTRACT", "physics.flow.flow.prescribed_velocity.left.mean_velocity")]
    assert "constant in time" in str(error.value)
