# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.transient_eddy2d``: the engine's 2D transient eddy currents behind a document kind (headless).

Pre-registered (fixed before implementation, 2026-12-21; never loosened):
- E1: simcase.run and the galerkin solve on the same mesh, with the drives as the test's own callables, have the
  same SHA-256 of every array, for (e1)-(e4).
- E2: (e2)'s last period against em.eddy_current_axisymmetric on the same geometry at 1 kHz: the coil voltage
  amplitude against |Z| 1 A and the mean loss against 1/2 Re Z (1 A)^2, each <= 2e-3.
- E3: (e4) at 20 ms against em.magnetostatics2d with the same currents on the same mesh: rel <= 1e-6 in A.
- E4: (e3) against (V/R)(1 - exp(-R t / L)), L = 2 W / I^2 from em.magnetostatics2d's energy with the coil region
  carrying N 1 A, at 1, 2, 5 tau_L with tau_L/200 steps: <= 1e-4 of V/R.
- E5: the sine and table drives evaluate to the test's formula at every instant (bit for bit, one route); a table
  holds its last value.
- E6: the refusals.
Documents: (e1) examples/simcase/transient_eddy_busbar_pair.json over ten periods at 200 steps per period; (e2)
examples/simcase/transient_eddy_coil_over_plate.json likewise; (e3) the coil of (e2) in air, a 1 V step through
0.1 Ohm; (e4) (e1) with a constant +-1 A held to 20 ms.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, run
from simcase import em_transient_eddy2d as te
from simcase.diagnostics import DocumentError

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
STEPS = 200


def example(name) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def times(stop, steps) -> dict:
    return {"unit": "s", "values": np.linspace(0.0, stop, steps + 1).tolist()}


def e1() -> dict:
    d = example("transient_eddy_busbar_pair")
    d["study"]["time"] = times(10 / 2000.0, 10 * STEPS)
    return d


def e2() -> dict:
    d = example("transient_eddy_coil_over_plate")
    d["study"]["time"] = times(10 / 1000.0, 10 * STEPS)
    return d


def in_air(d) -> dict:
    d["geometry"]["components"]["coil"]["features"] = [
        f for f in d["geometry"]["components"]["coil"]["features"] if f["name"] != "plate"]
    del d["materials"]["copper"]
    return d


def e3(tau) -> dict:
    d = in_air(example("transient_eddy_coil_over_plate"))
    d["physics"]["field"]["coils"]["coil"] = {"region": "winding", "turn_count": 20, "electric_potential": "1 V",
                                              "resistance": "0.1 Ohm"}
    d["study"]["time"] = times(5 * tau, 5 * STEPS)
    return d


def e4() -> dict:
    d = example("transient_eddy_busbar_pair")
    d["physics"]["field"]["conductors"]["a"]["current"] = "1 A"
    d["physics"]["field"]["conductors"]["b"]["current"] = "-1 A"
    d["study"]["time"] = times(20e-3, STEPS)
    return d


_KEPT = {}


def kept(case, result=None):
    """The arrays of one run of a document that several tests read, as read-only copies: E1's run when it came first, otherwise
    one made here, so that every test also passes alone. The whole result, some GB of fields, is not held."""
    if case not in _KEPT:
        r = result or run(Document.from_dict({"e1": e1, "e2": e2, "e4": e4}[case]()), verbose=False)
        arrays = {"time": r.time, "current": r.current, "drive": r.drive, "joule_power": r.joule_power, "nodes": r.mesh.nodes,
                  "last_potential": r.magnetic_vector_potential[-1]}
        _KEPT[case] = SimpleNamespace(**{name: np.array(value) for name, value in arrays.items()})
        for value in vars(_KEPT[case]).values():
            value.flags.writeable = False
    return _KEPT[case]


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def magnetostatic(d, currents) -> dict:
    """The em.magnetostatics2d document of the same geometry: each source region carries the given total current."""
    m = copy.deepcopy(d)
    p = m["physics"]["field"]
    key = "coils" if "coils" in p else "conductors"
    m["physics"]["field"] = {"type": "em.magnetostatics2d",
                             "conductors": {c: {"region": s["region"], "current": f"{currents[c]} A"}
                                            for c, s in p[key].items()},
                             "prescribed_magnetic_vector_potential": p["prescribed_magnetic_vector_potential"]}
    for mat in m["materials"].values():
        mat.pop("electrical_conductivity", None)
    m["study"] = {"type": "single"}
    return m


# ----------------------------------------------------------------------------- E1

W1, W2 = 2 * math.pi * 2000.0, 2 * math.pi * 1000.0


def direct(result, drives):
    from galerkin.transient_eddy_current import (solve_transient_axisymmetric_eddy_current,
                                                 solve_transient_eddy_current)
    kwargs = te.solver_arguments(result.doc, result.mesh, result.region_materials)   # materials, walls, sources
    for key in ("current", "electric_field", "electric_potential"):
        kwargs.pop(key, None)
    kwargs.update(drives)
    engine = solve_transient_axisymmetric_eddy_current if result.axisymmetric else solve_transient_eddy_current
    return engine(result.mesh, **kwargs)


def sine(amplitude, w, phase_degrees):
    phase = phase_degrees * math.pi / 180.0
    return lambda t: amplitude * math.sin(w * float(t) + phase)


@pytest.mark.parametrize("case", ["e1", "e2", "e3", "e4"])
def test_e1_run_and_the_engine_have_one_sha(case):
    if case == "e3":
        doc = e3(1e-3)
        drives = {"electric_potential": {"coil": 1.0}}
    elif case == "e1":
        doc, drives = e1(), {"current": {"a": sine(1.0, W1, 90), "b": sine(1.0, W1, -90)}}
    elif case == "e2":
        doc, drives = e2(), {"current": {"coil": sine(1.0, W2, 90)}}
    else:
        doc, drives = e4(), {"current": {"a": 1.0, "b": -1.0}}
    r = run(Document.from_dict(doc), verbose=False)
    if case != "e3":
        kept(case, r)
    eng = direct(r, drives)
    mine = {k: sha(v) for k, v in r.arrays().items()}
    names = {"time": eng.time, "magnetic_vector_potential": eng.magnetic_vector_potential,
             "magnetic_flux_density": eng.magnetic_flux_density, "current_density": eng.current_density}
    same = [k for k, v in names.items() if mine[k] == sha(np.asarray(v, dtype=float))]
    srcs = r.sources
    cur = sha(np.column_stack([np.asarray(eng.current[s], dtype=float) for s in srcs]))
    print(f"E1 {case}: {len(same)} of {len(names)} field arrays and the currents with one SHA-256: {cur == sha(r.current)}")
    assert same == list(names) and cur == sha(r.current)


# ----------------------------------------------------------------------------- E2

def last_period(values, t, frequency, steps):
    v, s = np.asarray(values)[-steps:], np.asarray(t)[-steps:]
    return 2 * np.mean(v * np.exp(1j * 2 * np.pi * frequency * s)), np.mean(v)


def test_e2_the_coil_over_a_plate_against_the_time_harmonic_kind():
    r = kept("e2")
    d = example("transient_eddy_coil_over_plate")
    p = d["physics"]["field"]
    d["physics"]["field"] = {"type": "em.eddy_current_axisymmetric", "frequency": "1 kHz",
                             "coils": {"coil": {"region": "winding", "turn_count": 20}},
                             "flux_walls": list(p["prescribed_magnetic_vector_potential"])}
    d["study"] = {"type": "single"}
    d["results"]["save_fields"] = False
    z = complex(run(Document.from_dict(d), verbose=False).impedance[0, 0, 0])
    voltage, _ = last_period(r.drive[:, 0], r.time, 1000.0, STEPS)
    _, loss = last_period(r.joule_power, r.time, 1000.0, STEPS)
    ev = abs(abs(voltage) / abs(z) - 1)
    el = abs(loss / (0.5 * z.real) - 1)
    print(f"E2: coil voltage amplitude {ev:.3g}, mean loss {el:.3g} (|Z| {abs(z):.6g} Ohm, Re Z {z.real:.6g} Ohm)")
    assert ev <= 2e-3 and el <= 2e-3


# ----------------------------------------------------------------------------- E3

def test_e3_the_dc_limit_is_magnetostatics():
    r = kept("e4")
    m = run(Document.from_dict(magnetostatic(e4(), {"a": 1, "b": -1})), verbose=False)
    assert np.array_equal(np.asarray(m.mesh.nodes), r.nodes)
    a, ref = r.last_potential, m.magnetic_vector_potential
    err = float(np.abs(a - ref).max() / np.abs(ref).max())
    print(f"E3: A at 20 ms against magnetostatics: rel {err:.3g}")
    assert err <= 1e-6


# ----------------------------------------------------------------------------- E4

def test_e4_the_rl_step():
    air = in_air(example("transient_eddy_coil_over_plate"))
    m = run(Document.from_dict(magnetostatic(air, {"coil": 20})), verbose=False)
    inductance = 2 * m.magnetic_energy / 1.0 ** 2
    tau = inductance / 0.1
    r = run(Document.from_dict(e3(tau)), verbose=False)
    exact = 10.0 * (1 - np.exp(-r.time / tau))
    errs = [float(abs(r.current[k * STEPS, 0] - exact[k * STEPS]) / 10.0) for k in (1, 2, 5)]
    print(f"E4: L {inductance:.6g} H, tau {tau:.6g} s; error at 1, 2, 5 tau {[f'{e:.3g}' for e in errs]}")
    assert max(errs) <= 1e-4


# ----------------------------------------------------------------------------- E5

def test_e5_the_waveforms():
    s = te.waveform({"waveform": "sine", "amplitude": 2.0, "frequency": 50.0, "phase": math.pi / 3})
    t = np.linspace(0, 0.04, 81)
    assert [s(x) for x in t] == [2.0 * math.sin(2 * math.pi * 50.0 * float(x) + math.pi / 3) for x in t]
    table = te.waveform({"waveform": "table", "time": [0.0, 1.0, 2.0], "values": [0.0, 4.0, 1.0]})
    got = [table(x) for x in (-1.0, 0.0, 0.25, 1.0, 1.5, 2.0, 3.0, 10.0)]
    assert got == [0.0, 0.0, 1.0, 4.0, 2.5, 1.0, 1.0, 1.0]            # held before the first and after the last time
    assert te.waveform(3.0) == 3.0
    # through the document: a sine's phase written in degrees reaches the engine in radians
    r = kept("e1")
    expect = [math.sin(W1 * float(x) + math.pi / 2) for x in r.time[1:]]       # index 0 is the rest state
    assert r.current[0, 0] == 0.0
    assert r.current[1:, 0].tolist() == pytest.approx(expect, rel=0, abs=1e-12)


# ----------------------------------------------------------------------------- E6

def refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    e = err.value
    errs = [x for x in e.diagnostics if x.severity == "error"] if e.diagnostics else []
    return (errs[0].code, errs[0].path, errs[0].message) if len(errs) == 1 else (e.code, e.path, str(e))


def f(doc):
    return doc["physics"]["field"]


def cases():
    out = {}
    d = example("transient_eddy_busbar_pair"); v = d["study"]["time"]["values"]; v[3] = v[3] * 1.01
    out["a time grid that is not uniform"] = (d, "physics.field")
    d = example("transient_eddy_busbar_pair"); del f(d)["prescribed_magnetic_vector_potential"]
    out["no flux walls (planar)"] = (d, "physics.field.prescribed_magnetic_vector_potential")
    d = example("transient_eddy_busbar_pair"); f(d)["conductors"]["a"]["electric_field"] = "1 V/m"
    out["a conductor with both drives"] = (d, "physics.field.conductors.a.electric_field")
    d = example("transient_eddy_coil_over_plate")
    f(d)["coils"]["coil"] = {"region": "winding", "turn_count": 20, "electric_potential": "1 V"}
    out["a voltage-driven coil without a resistance"] = (d, "physics.field.coils.coil.resistance")
    d = example("transient_eddy_coil_over_plate"); f(d)["coils"]["coil"]["region"] = "plate"
    out["a conductivity on a coil region"] = (d, "materials.copper.electrical_conductivity")
    d = example("transient_eddy_busbar_pair"); f(d)["conductors"]["a"]["current"]["waveform"] = "square"
    out["an unknown waveform"] = (d, "physics.field.conductors.a.current.waveform")
    d = example("transient_eddy_busbar_pair"); d["study"] = {"type": "single"}
    out["a single study"] = (d, "study.type")
    d = example("transient_eddy_busbar_pair"); f(d)["coils"] = {"c": {"region": "a", "turn_count": 1}}
    out["coils on a planar document"] = (d, "physics.field.coils")
    return out


@pytest.mark.parametrize("case", list(cases()))
def test_e6_refusals(case):
    doc, path = cases()[case]
    got = refusal(doc)
    print(f"E6 {case}: {got}")
    assert got[1] == path, got


# ----------------------------------------------------------------------------- W-CURRENT-STEP

def _current_steps(current, change=None):
    """The paths of the warning for the bar example with ``current`` in its first bar and none in the second."""
    data = json.loads((EXAMPLES / "transient_eddy_busbar_pair.json").read_text(encoding="utf-8"))
    entry = data["physics"]["field"]
    entry.pop("accept")
    entry["conductors"]["a"] = {"region": "a", **({"current": current} if change is None else change)}
    entry["conductors"]["b"] = {"region": "b"}
    document = Document.from_dict(data)
    document.validate()
    document.validate()                                          # said once
    return [d.path for d in document.diagnostics if d.code == "W-CURRENT-STEP"]


def test_a_current_that_does_not_start_at_zero_warns():
    """100 steps per period: a sine changes by at most 0.0628 of its amplitude in a step."""
    path = ["physics.field.conductors.a.current"]
    sine = {"waveform": "sine", "amplitude": "1 A", "frequency": "2 kHz"}
    table = {"waveform": "table", "time": {"unit": "ms", "values": [0, 1]}, "values": {"unit": "A", "values": [0, 1]}}
    assert _current_steps("1 A") == path
    assert _current_steps({**sine, "phase": "90 deg"}) == path and _current_steps({**sine, "phase": "0.5 deg"}) == path
    assert _current_steps({**sine, "phase": "0.3 deg"}) == []       # 0.005 of the amplitude, 0.08 of a step
    assert _current_steps({**sine, "phase": "0 deg"}) == [] and _current_steps(table) == [] and _current_steps("0 A") == []
    assert _current_steps(None, {"electric_field": "1 V/m"}) == []


def test_half_the_time_step_changes_the_largest_field_of_a_current_step_only():
    data = json.loads((EXAMPLES / "transient_eddy_busbar_pair.json").read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = "1 mm"

    def fields(steps):
        data["study"]["time"] = {"unit": "s", "values": [1e-3 * k / steps for k in range(steps + 1)]}
        result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
        value = result.summary()["conductors"]["a"]["largest_electric_field"]["value"]
        return value, abs(result.arrays()["electric_field"][-steps // 4:, 0]).max()
    (largest, late), (finer, late_finer) = fields(200), fields(400)
    assert finer > 1.7 * largest and late_finer == pytest.approx(late, rel=0.02)


def test_a_table_that_jumps_later_warns():
    """200 steps of 5 us. A ramp that the steps follow, and a table that only bends, do not."""
    path = ["physics.field.conductors.a.current"]

    def table(times, values):
        return {"waveform": "table", "time": {"unit": "us", "values": times}, "values": {"unit": "A", "values": values}}
    assert _current_steps(table([0, 300, 300.01, 1000], [0, 0, 1, 1])) == path                  # a switch
    assert _current_steps(table([0, 302.5, 302.51, 330, 330.01], [0, 0, 1, 1, 0])) == path       # a pulse, off the study times
    assert _current_steps(table([0, 301, 303], [0, 0, 1])) == path                               # a ramp of 0.4 steps
    assert _current_steps(table([0, 750, 750.01, 1500], [0, 0.5, 0.52, 1.02])) == path           # 6 steps' worth of the slope at once
    assert _current_steps(table([0, 750, 750.01, 1500], [0, 0.5, 0.5001, 1])) == []              # 0.03 of a step's change
    assert _current_steps(table([0, 300, 320], [0, 0, 1])) == [] and _current_steps(table([0, 700, 1500], [0, 1, -1])) == []
