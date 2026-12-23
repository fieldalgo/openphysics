# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A transient flow inlet carries the flow rate it prescribes, whichever of inlet and walls is written first.

Until 2026-12-23 the walls written first took up to 17 % of a 1 mm channel's flow and up to 21 % of a duct's, at every
time and without a word. The steady rule (``flow2d.boundary_values``, ``flow3d.boundary_values``) now holds at every time, for the
values of that time.

- the flow rate at every step is the one prescribed, within 1e-12 of its largest, in both orders, for a constant and for a table that
  turns the flow round;
- with the inlet first the engine is given what the corner rule alone gives: the same bytes;
- the velocities at every step are those of the steady rule for the values of that time;
- a difference and a leak above 1 % add ``W-PRESCRIBED-FLOW`` with the time.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, flow2d, flow3d, run, transient_flow  # noqa: E402

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
#: mm/s: up to 10, back through 0 to -5, then held
TABLE = {"waveform": "table", "time": {"unit": "s", "values": [0, 0.1, 0.25]}, "values": {"unit": "mm/s", "values": [0, 10, -5]}}
AT = np.array([5.0, 10.0, 5.0, 0.0, -5.0, -5.0]) * 1e-3               # the table at 0.05, 0.10, ... 0.30 s


def channel(order, inlet, size="0.25 mm", **more):
    """A 3 x 1 mm channel of water; ``order`` of the names, ``inlet`` the value on the left."""
    doc = json.loads((EXAMPLES / "transient_channel_startup.json").read_text(encoding="utf-8"))
    doc["geometry"]["components"]["channel"].update(length_unit="mm", domain={"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 1})
    doc["materials"]["fluid"] = {"mass_density": "1000 kg/m^3", "dynamic_viscosity": "1e-3 Pa s"}
    flow = doc["physics"]["flow"]
    del flow["body_force_density"]
    given = {"left": inlet, "top": ["0 m/s", "0 m/s"], "bottom": ["0 m/s", "0 m/s"], **more}
    flow.update(prescribed_velocity={k: given[k] for k in order}, traction={"right": ["0 Pa", "0 Pa"]})
    doc["mesh"] = {"element_size": size}
    doc["study"]["time"] = {"unit": "s", "values": [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3]}
    return doc


def duct(walls_first, inlet):
    doc = json.loads((EXAMPLES / "transient_duct_startup3d.json").read_text(encoding="utf-8"))
    doc["geometry"]["components"]["duct"]["domain"]["zmax"] = 1
    doc["geometry"]["components"]["duct"]["features"][0]["layers"][0]["thickness"] = 1
    flow = doc["physics"]["flow"]
    names = list(flow["prescribed_velocity"])
    flow["prescribed_velocity"]["z0"] = inlet
    order = [n for n in names if n != "z0"]
    order = [*order, "z0"] if walls_first else ["z0", *order]
    flow["prescribed_velocity"] = {n: flow["prescribed_velocity"][n] for n in order}
    doc["study"]["time"] = {"unit": "s", "values": [0, 0.1, 0.2, 0.3]}
    return doc


def solved(doc):
    return run(Document.from_dict(copy.deepcopy(doc)), verbose=False)


def warned(result):
    return [d for d in result.summary()["diagnostics"] if d["code"] == "W-PRESCRIBED-FLOW"]


WALLS, INLET = ("bottom", "top", "left"), ("left", "bottom", "top")
RAMP = {"x": TABLE, "y": "0 m/s"}


@pytest.mark.parametrize("order", [WALLS, INLET, ("bottom", "left", "top")])
@pytest.mark.parametrize("inlet, speed", [(["2 mm/s", "0 m/s"], np.full(6, 2e-3)), (RAMP, AT)], ids=["constant", "table"])
def test_a_channel_carries_its_prescribed_flow_in_every_order(order, inlet, speed):
    result = solved(channel(order, inlet))
    flow, most = result.prescribed_flow["left"], np.max(np.abs(speed)) * 1e-3
    assert np.max(np.abs(flow["requested"] + speed * 1e-3)) <= 1e-12 * most
    assert np.max(np.abs(result.flow_rate["left"][1:] + speed * 1e-3)) <= 1e-12 * most
    assert np.max(np.abs(result.flow_rate["right"][1:] - speed * 1e-3)) <= 1e-9 * most
    assert flow["corrected_points"] == {WALLS: 2, INLET: 0}.get(order, 1) and flow["uncorrected_points"] == 0
    assert not warned(result) and set(result.prescribed_flow) == {"left"}
    told = result.summary()["prescribed_flow"]["left"]
    assert told["actual"] == {"unit": "m^2/s", "values": flow["actual"].tolist()} and len(told["requested"]["values"]) == 6


@pytest.mark.parametrize("walls_first", [True, False])
def test_a_duct_carries_its_prescribed_flow_in_both_orders(walls_first):
    speed = np.array([10.0, 0.0, -5.0]) * 1e-3
    result = solved(duct(walls_first, {"x": "0 m/s", "y": "0 m/s", "z": TABLE}))
    flow = result.prescribed_flow["z0"]
    assert np.max(np.abs(result.flow_rate["z0"][1:] + speed * 1e-6)) <= 1e-12 * 1e-8
    assert np.max(np.abs(flow["requested"] + speed * 1e-6)) <= 1e-12 * 1e-8
    factor = flow["velocity_factor"]
    assert np.max(np.abs(factor - (24 / 19 if walls_first else 1.0))) <= 1e-12
    assert flow["corrected_points"] == (25 if walls_first else 0)
    assert not warned(result)


def corner_rule_only(result, points_of):
    """The engine's velocities as they were before: each tag its value, the shared points the first tag's."""
    doc, tag_of = result.doc, result.tag_of
    given, first, out = doc.si["physics"]["flow"]["prescribed_velocity"], {}, {}
    d = result.dimension
    for name, value in given.items():
        tag, parts = (tag_of or {}).get(name, name), transient_flow.parts_of(value, d)
        shared = {}
        for point in map(tuple, points_of(tag).tolist()):
            if first.setdefault(point, parts) is not parts:
                shared[point] = first[point]

        def velocity(*where, parts=parts, shared=shared):
            *where, t = where
            at = np.asarray(where[0], dtype=float).reshape(-1, 3) if d == 3 else np.stack(
                np.broadcast_arrays(*(np.asarray(x, dtype=float) for x in where)), axis=-1)
            values = [transient_flow.vector_at(shared.get(tuple(p), parts), t) for p in at.reshape(-1, d).tolist()]
            return np.array(values).reshape(at.shape)
        out[tag] = velocity
    return out


def test_with_the_inlet_first_the_solution_is_the_same_bytes():
    from galerkin.transient_navier_stokes import solve_transient_navier_stokes
    from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d
    result = solved(channel(INLET, RAMP))
    before = solve_transient_navier_stokes(result.mesh, **{**result.solver_arguments, "prescribed_velocity": corner_rule_only(
        result, lambda tag: flow2d.boundary_points(result.mesh, tag))})
    assert before.velocity.tobytes() == result.velocity.tobytes() and before.pressure.tobytes() == result.pressure.tobytes()
    result = solved(duct(False, {"x": "0 m/s", "y": "0 m/s", "z": TABLE}))
    before = solve_transient_navier_stokes_3d(result.quadratic, **{**result.solver_arguments, "prescribed_velocity": corner_rule_only(
        result, lambda tag: result.quadratic.nodes[np.unique(result.quadratic.tagged_faces[tag])])})
    assert before.velocity.tobytes() == result.velocity.tobytes() and before.pressure.tobytes() == result.pressure.tobytes()


def test_every_time_has_the_steady_rule_s_velocities():
    """Two inlets with their own tables that meet at a corner: neither is a multiple of a fixed pattern in time."""
    side = {"x": "0 m/s", "y": {**TABLE, "values": {"unit": "mm/s", "values": [2, -3, 4]}}}
    result = solved(channel(("bottom", "top", "left"), RAMP, bottom=side))
    points = flow2d.boundary_points(result.mesh, "left")
    given = {k: transient_flow.parts_of(v, 2) for k, v in result.doc.si["physics"]["flow"]["prescribed_velocity"].items()}
    index = {tuple(p): i for i, p in enumerate(result.node_coordinates.tolist())}
    for k, t in enumerate(result.time[1:], start=1):
        velocities, _taken, flow = flow2d.boundary_values(result.mesh, {n: tuple(transient_flow.vector_at(v, t)) for n, v in given.items()})
        want = velocities["left"](points[:, 0], points[:, 1])
        got = result.velocity[k][[index[tuple(p)] for p in points.tolist()]]
        assert np.array_equal(got, want)
        for name in given:
            assert result.prescribed_flow.get(name, {"requested": np.zeros(6)})["requested"][k - 1] == flow.get(name, {"requested": 0.0})["requested"]


def test_a_flow_that_cannot_be_restored_and_a_leak_warn_with_the_time():
    coarse = solved(channel(WALLS, RAMP, size="1.5 mm"))                                  # one edge across the inlet
    flow = coarse.prescribed_flow["left"]
    assert flow["uncorrected_points"] and np.max(np.abs(flow["actual"] - flow["requested"])) > 0.01 * 1e-5
    (found,) = warned(coarse)
    assert found["path"] == "physics.flow.prescribed_velocity.left"
    assert "at 0.1 s" in found["message"]                                                   # the largest speed
    leaking = solved(channel(INLET, {"x": TABLE, "y": TABLE}))
    found = warned(leaking)
    assert [d["path"].rsplit(".", 1)[1] for d in found] == ["bottom", "top"] and all("at 0.1 s" in d["message"] for d in found)
    assert not warned(solved(channel(WALLS, {"x": TABLE, "y": TABLE})))


def test_the_steady_rules_are_those_of_the_steady_kinds():
    assert transient_flow.flow2d.boundary_values is flow2d.boundary_values
    assert transient_flow.flow3d.boundary_values is flow3d.boundary_values
