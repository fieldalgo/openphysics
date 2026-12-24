# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.rotating_machine2d`` and ``em.rotating_machine_static2d``: the engine's 2D machine behind a document kind.

Pre-registered (fixed before implementation, 2026-12-21; never loosened; amendments A1, A2 change keys only):
- M1: simcase.run, solve_rotating_machine2d on the run's meshes, and galerkin's solve with meshes and remanence the
  test builds itself (disk_mesh, layered_annulus_mesh and its own per-element renaming, from the engine's case
  module) have the same SHA-256 of every result array, for (m1)-(m4); the CLI saves the same arrays.
- M2: (m1)'s open-circuit A at t0 against the SL closed form: max nodal error / max A <= 2e-3 at N = 192.
- M3: (m1): lambda <= 2e-3 and back-EMF <= 5e-3 of their peaks against the closed form over the period.
- M4: (m2): the current against (V/R)(1 - exp(-R t / L)), L from the static sweep's flux linkage at 1 A, at 1, 2,
  5 tau with tau/200 steps: <= 1e-4 of V/R.
- M5: (m3): torque at theta and theta + 15 deg within 1e-8 of the peak.
- M6: the angles are initial + omega (t - t0) snapped to the pitch, bit for bit; off-grid speeds and angles refused.
- M7: each magnet pattern's remanence equals the test's formula (bit for bit, one route).
- M8: the refusals (an odd number of divisions with alternating diagonals added 2026-12-23). M9: two runs in one process and one in a fresh process are bit-identical.
Documents: (m1) SL (the engine's slotless 4-pole machine) at N = 192 turning at 50 pi rad/s, one pitch per step,
one electrical period, open circuit; (m2) (m1) without the magnet, still, the winding driven by 1 V through
0.1 Ohm; (m3) examples/simcase/machine_cogging_12s8p.json (N = 192, one cogging period), with the radial
divisions it had until 2026-12-24, a quarter of today's (``coarse_cogging``); (m4) (m1) at N = 96 with
10 A, static, 24 angles. The shipped example machine_slotless_4pole.json is (m1) at N = 96.
Choices fixed before any measurement: (m1) starts from the magnetostatic state (initial_state), so index 0 is the
open-circuit field M2 judges; M3 judges lambda at every instant and the back-EMF from index 2 on (index 0 has no
difference, index 1 is the scheme's backward-Euler step).

Cell diagonals (2026-12-23). The meshes were cut along one diagonal direction until then, and (m3) gave 0.424 N m at
0 deg, where its symmetry requires zero. They alternate now unless ``cell_diagonals`` is "one_direction"; every
threshold above is unchanged. C1 to C3 were written after a probe of the same case, so their gates are not blind:
- C1: (m3)'s torque is zero at 0, 7.5 and 15 deg and odd about 0 and 7.5 deg, to 1e-10 of its peak.
- C2: (m3)'s peak torque against the central difference of the co-energy over the rotor angle, a different route
  through the same fields: within 1e-2 at N = 384.
- C3: "one_direction" gives the arrays of the engine on galerkin's uniform meshes (SHA-256), offset included.
"""

from __future__ import annotations

import copy
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import simcase
from simcase import Document, run
from simcase import em_rotating_machine2d as rm2
from simcase.diagnostics import DocumentError

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tests" / "galerkin"))
import rotating_machine_cases as c  # noqa: E402  (the engine's cases and closed forms, read only)
from galerkin.rotating_machine import solve_rotating_machine, solve_rotating_machine_static  # noqa: E402

MM = 1e-3
EXAMPLES = ROOT / "examples" / "simcase"


def example(name) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def coarse_cogging() -> dict:
    """(m3) as registered: the shipped cogging machine with a quarter of its radial divisions."""
    document = example("machine_cogging_12s8p")
    for side in ("rotor", "stator"):
        for layer in document["geometry"]["machine"][side]["layers"]:
            layer["radial_divisions"] //= 4
    return document


def entry(doc):
    return doc["physics"]["machine"]


def scaled(doc, n):
    """The SL document at N angular divisions (radial divisions scaled as the engine's sl_meshes)."""
    d = copy.deepcopy(doc)
    m = d["geometry"]["machine"]
    s = n // 96
    m["angular_divisions"] = n
    for side, counts in (("rotor", (8, 4, 2)), ("stator", (2, 4, 5))):
        for layer, k in zip(m[side]["layers"], counts):
            layer["radial_divisions"] = k * s
    return d


def m1() -> dict:
    d = scaled(example("machine_slotless_4pole"), 192)
    pitch_time = (2 * math.pi / 192) / (50 * math.pi)
    d["study"]["time"] = {"unit": "s", "values": (pitch_time * np.arange(97)).tolist()}
    entry(d)["initial_state"] = "magnetostatic"
    return d


def m2(per_tau=200, taus=5, tau=None) -> dict:
    d = scaled(example("machine_slotless_4pole"), 96)
    e = entry(d)
    e["permanent_magnets"]["magnet"]["remanent_flux_density"] = "0 T"
    e["rotor_speed"] = "0 rad/s"
    e["windings"]["a"]["electric_potential"] = "1 V"
    e["windings"]["a"]["resistance"] = "0.1 Ohm"
    if tau is not None:
        d["study"]["time"] = {"unit": "s", "values": (tau / per_tau * np.arange(taus * per_tau + 1)).tolist()}
    return d


def static(doc, angles, current=None, magnet=True) -> dict:
    d = copy.deepcopy(doc)
    e = entry(d)
    e["type"] = rm2.STATIC_TYPE
    for key in ("rotor_speed", "initial_rotor_angle", "initial_state", "time_integration", "conductors"):
        e.pop(key, None)
    for w in e.get("windings", {}).values():
        w.pop("electric_potential", None)
        w.pop("resistance", None)
        if current is not None:
            w["current"] = f"{current} A"
    if not magnet:
        e["permanent_magnets"]["magnet"]["remanent_flux_density"] = "0 T"
    e["rotor_angles"] = {"unit": "rad", "values": [float(a) for a in angles]}
    d["study"] = {"type": "single"}
    return d


def m4() -> dict:
    pitch = 2 * math.pi / 96
    angles = np.rint(np.arange(24) * np.pi / 24 / pitch) * pitch
    return static(scaled(example("machine_slotless_4pole"), 96), angles, current=10.0)


def sha(a) -> str:
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def columns(values, windings, count):
    return np.column_stack([values[w] for w in windings]) if windings else np.zeros((count, 0))


def stacked(r, transient, windings):
    """The engine's result arrays stacked as the kind saves them (rotor first), in the test."""
    out = {"rotor_angle": r.rotor_angle,
           "magnetic_vector_potential": np.hstack([r.rotor_magnetic_vector_potential,
                                                   r.stator_magnetic_vector_potential]),
           "magnetic_flux_density": np.concatenate([r.rotor_magnetic_flux_density, r.stator_magnetic_flux_density],
                                                   axis=1),
           "torque": r.torque, "magnetic_energy": r.magnetic_energy,
           "flux_linkage": columns(r.flux_linkage, windings, len(r.rotor_angle))}
    if transient:
        out.update(time=r.time, joule_power=r.joule_power,
                   **{k: columns(getattr(r, k), windings, len(r.rotor_angle))
                      for k in ("current", "electric_potential", "induced_voltage")})
    else:
        out["magnetic_coenergy"] = r.magnetic_coenergy
    return out


def mm(v):
    return v / 1000                       # the document's millimetres in metres, as the reader converts them


def own_meshes(name, n, diagonals="alternating"):
    """The machine's meshes built here: galerkin's disk_mesh and layered_annulus_mesh, renamed per element by the
    engine's case module's ``regioned`` and ``_sector`` (the same numbers as the documents)."""
    from galerkin.mesh import disk_mesh, layered_annulus_mesh
    if name == "m3":
        rotor = disk_mesh([mm(20), mm(24), mm(25)], [4, 2, 1], n, ["rotor_iron", "magnets", "rotor_gap"],
                          diagonals=diagonals)
        stator = layered_annulus_mesh(mm(25), [mm(26), mm(34), mm(40)], [1, 4, 2], n, ["stator_gap", "slots", "yoke"],
                                      diagonals=diagonals)

        def pole(old, r, th):
            if old != "magnets":
                return old
            for k in range(8):
                if c._sector(th, math.radians(45 * k), math.radians(37.5)):
                    return f"pole{k}"
            return "interpole"

        def slot(old, r, th):
            if old != "slots":
                return old
            for m in range(12):
                if c._sector(th, math.radians(15 + 30 * m), math.radians(11.25)):
                    return f"slot{m}"
            return "teeth"
        return c.regioned(rotor, pole), c.regioned(stator, slot)
    s = n // 96
    rotor = disk_mesh([mm(20), mm(24), mm(25)], [8 * s, 4 * s, 2 * s], n, ["rotor_iron", "magnet", "rotor_gap"],
                      diagonals=diagonals)
    stator = layered_annulus_mesh(mm(25), [mm(26), mm(30), mm(40)], [2 * s, 4 * s, 5 * s], n,
                                  ["stator_gap", "band", "yoke"], diagonals=diagonals)

    def side(old, r, th):
        if old != "band":
            return old
        for k in range(4):
            if c._sector(th, math.radians(90 * k), math.radians(30)):
                return f"side{k}"
        return "band"
    return rotor, c.regioned(stator, side)


SL_MU = {"rotor_iron": 1000.0, "rotor_gap": 1.0, "stator_gap": 1.0, "band": 1.0, "yoke": 1000.0,
         **{f"side{k}": 1.0 for k in range(4)}}
CG_MU = {"rotor_iron": 1000.0, "interpole": 1.0, "rotor_gap": 1.0, "stator_gap": 1.0, "teeth": 1000.0,
         "yoke": 1000.0, **{f"slot{m}": 1.0 for m in range(12)}}
WINDING = {"a": {f"side{k}": 10.0 * (-1) ** k for k in range(4)}}
BAND = (mm(24), mm(26))
WALLS = {"outer": 0.0}


def sl_remanence(x, y):
    th = np.arctan2(y, x)
    b = 1.2 * np.cos(2 * th)
    return np.stack([b * np.cos(th), b * np.sin(th)], axis=1)


def cg_remanence(sign):
    def br(x, y):
        th = np.arctan2(y, x)
        b = 1.2 * sign * np.ones_like(th)
        return np.stack([b * np.cos(th), b * np.sin(th)], axis=1)
    return br


def zero_remanence(x, y):
    th = np.arctan2(y, x)
    b = 0.0 * np.cos(2 * th)
    return np.stack([b * np.cos(th), b * np.sin(th)], axis=1)


def direct(name, doc, diagonals="alternating"):
    """The engine called with meshes and remanence built here, from the same numbers."""
    e = entry(doc)
    n = doc["geometry"]["machine"]["angular_divisions"]
    pitch = 2 * np.pi / n
    rotor, stator = own_meshes(name, n, diagonals)
    if name == "m3":
        k = np.rint(np.radians(e["rotor_angles"]["values"]) / pitch)
        return solve_rotating_machine_static(rotor, stator, rotor_angle=k * pitch, relative_permeability=CG_MU,
                                             length=0.05, integration_annulus_radii=BAND,
                                             permanent_magnet={f"pole{k}": (cg_remanence((-1) ** k), 1.05)
                                                               for k in range(8)},
                                             prescribed_magnetic_vector_potential=WALLS), False, []
    magnet = {"magnet": (zero_remanence if name == "m2" else sl_remanence, 1.05)}
    if name == "m4":
        return solve_rotating_machine_static(rotor, stator, rotor_angle=np.asarray(e["rotor_angles"]["values"]),
                                             relative_permeability=SL_MU, length=0.05,
                                             integration_annulus_radii=BAND, permanent_magnet=magnet,
                                             windings=WINDING, current={"a": 10.0},
                                             prescribed_magnetic_vector_potential=WALLS), False, ["a"]
    t = np.asarray(doc["study"]["time"]["values"])
    omega = 50 * np.pi if name == "m1" else 0.0
    kw = dict(initial_state="magnetostatic") if name == "m1" else dict(electric_potential={"a": 1.0},
                                                                     resistance={"a": 0.1})
    return solve_rotating_machine(rotor, stator, time=t, rotor_angle=np.rint(omega * (t - t[0]) / pitch) * pitch,
                                  relative_permeability=SL_MU, length=0.05, integration_annulus_radii=BAND,
                                  permanent_magnet=magnet, windings=WINDING,
                                  prescribed_magnetic_vector_potential=WALLS, **kw), True, ["a"]


def documents():
    tau = 1e-3
    return {"m1": m1(), "m2": m2(tau=tau), "m3": coarse_cogging(), "m4": m4()}


# ----------------------------------------------------------------------------- M1

@pytest.mark.parametrize("name", ["m1", "m2", "m3", "m4"])
def test_m1_run_solve_on_meshes_and_the_engine_have_one_sha(name, tmp_path):
    doc = documents()[name]
    result = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    again = simcase.solve_rotating_machine2d(copy.deepcopy(doc), (result.rotor, result.stator))
    engine, transient, windings = direct(name, doc)
    want = stacked(engine, transient, windings)
    mine, other = result.arrays(), again.arrays()
    same = [k for k in want if sha(mine[k]) == sha(want[k]) == sha(other[k])]
    print(f"M1 {name}: {len(same)} of {len(want)} arrays with one SHA-256")
    assert same == list(want)
    rotor, stator = own_meshes(name, doc["geometry"]["machine"]["angular_divisions"])
    assert sha(mine["node_coordinates"]) == sha(np.vstack([rotor.nodes, stator.nodes]))
    assert list(result.region_names) == list(rotor.region_names) + list(stator.region_names)
    if name in ("m1", "m3"):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(doc), encoding="utf-8")
        # The command sets one BLAS thread unless a thread variable is there. This process may run with more, and the bits
        # depend on the number: MKL's variable, which OpenBLAS does not read, leaves both processes with the same.
        env = {"MKL_NUM_THREADS": "0", **os.environ}
        subprocess.run([sys.executable, "-m", "simcase", "run", "-q", "-o", str(tmp_path / "out"), str(path)],
                       check=True, cwd=ROOT, capture_output=True, env=env)
        saved = np.load(tmp_path / "out" / "fields.npz")
        assert all(sha(saved[k]) == sha(mine[k]) for k in mine)


# ----------------------------------------------------------------------------- M2, M3

def test_m2_m3_the_open_circuit_field_flux_linkage_and_back_emf():
    r = run(Document.from_dict(m1()), verbose=False)
    nr = len(r.rotor.nodes)
    f = c.sl_field(0.0)
    a = r.magnetic_vector_potential[0]
    ex = np.concatenate([c.field_value(f, *r.rotor.nodes.T), c.field_value(f, *r.stator.nodes.T)])
    m2_error = abs(a - ex).max() / abs(ex).max()
    th = r.rotor_angle
    l0 = c.flux_linkage(c.sl_field(0.0, 0.0, n_max=2), c.SL_SIDES, 26 * MM, 30 * MM)
    l1 = c.flux_linkage(c.sl_field(np.pi / 4, 0.0, n_max=2), c.SL_SIDES, 26 * MM, 30 * MM)
    lam_ex = np.real((l0 + 1j * l1) * np.exp(-2j * th))
    e_ex = np.real(-2j * (l0 + 1j * l1) * np.exp(-2j * th)) * 50 * np.pi
    arrays = r.arrays()
    lam, emf = arrays["flux_linkage"][:, 0], arrays["induced_voltage"][:, 0]
    lam_error = abs(lam - lam_ex).max() / abs(lam_ex).max()
    emf_error = abs(emf[2:] - e_ex[2:]).max() / abs(e_ex).max()
    print(f"M2: A at t0 {m2_error:.3g} ({nr} rotor nodes); M3: lambda {lam_error:.3g}, back-EMF {emf_error:.3g} "
          f"(peak {abs(e_ex).max():.6g} V)")
    assert m2_error <= 2e-3
    assert lam_error <= 2e-3 and emf_error <= 5e-3


# ----------------------------------------------------------------------------- M4

def test_m4_the_rl_step():
    inductance = run(Document.from_dict(static(scaled(example("machine_slotless_4pole"), 96), [0.0], current=1.0,
                                               magnet=False)), verbose=False).arrays()["flux_linkage"][0, 0]
    tau = inductance / 0.1
    r = run(Document.from_dict(m2(tau=tau)), verbose=False)
    t, i = r.time, r.arrays()["current"][:, 0]
    exact = 10.0 * (1 - np.exp(-t / tau))
    rows = {m: abs(i[m * 200] - exact[m * 200]) / 10.0 for m in (1, 2, 5)}
    print(f"M4: L {inductance:.6g} H, tau {tau:.6g} s; errors {[f'{v:.3g}' for v in rows.values()]}")
    assert max(rows.values()) <= 1e-4


# ----------------------------------------------------------------------------- M5

def test_m5_cogging_periodicity():
    r = run(Document.from_dict(coarse_cogging()), verbose=False)
    torque = r.torque
    err = abs(torque[-1] - torque[0]) / abs(torque).max()
    print(f"M5: torque at 0 and 15 deg {torque[0]:.9g}, {torque[-1]:.9g} N m; {err:.3g} of the peak "
          f"{abs(torque).max():.6g}")
    assert err <= 1e-8


# ----------------------------------------------------------------------------- C1-C3

def cogging(factor, angles) -> dict:
    """(m3) with every division count times ``factor``, at the given angles (deg)."""
    d = coarse_cogging()
    m = d["geometry"]["machine"]
    m["angular_divisions"] *= factor
    for side in ("rotor", "stator"):
        for layer in m[side]["layers"]:
            layer["radial_divisions"] *= factor
    entry(d)["rotor_angles"] = {"unit": "deg", "values": list(angles)}
    return d


def test_c1_the_cogging_torque_has_the_machine_s_symmetry():
    torque = run(Document.from_dict(coarse_cogging()), verbose=False).torque
    peak = abs(torque).max()
    zeros, odd = abs(torque[[0, 4, 8]]).max() / peak, abs(torque + torque[::-1]).max() / peak
    print(f"C1: peak {peak:.6g} N m; at 0, 7.5, 15 deg {zeros:.3g} of it; not odd by {odd:.3g}")
    assert zeros <= 1e-10 and odd <= 1e-10


def test_the_shipped_cogging_example_is_near_the_converged_peak():
    """0.271 N m is the limit of the refinement in docs/packages/simcase/em_rotating_machine2d.md; the example had 0.322 until
    2026-12-24."""
    torque = run(Document.from_dict(example("machine_cogging_12s8p")), verbose=False).torque
    assert abs(torque).max() == pytest.approx(0.271, rel=0.02)


def test_c2_the_peak_torque_is_the_derivative_of_the_coenergy():
    r = run(Document.from_dict(cogging(2, [2.8125, 3.75, 4.6875])), verbose=False)
    w = r.arrays()["magnetic_coenergy"]
    derivative = (w[2] - w[0]) / (r.rotor_angle[2] - r.rotor_angle[0])
    print(f"C2: torque {r.torque[1]:.6g} N m, co-energy difference {derivative:.6g} N m")
    assert abs(r.torque[1] - derivative) <= 1e-2 * abs(derivative)


def test_c3_one_direction_is_the_engine_on_uniform_meshes():
    doc = coarse_cogging()
    doc["geometry"]["machine"]["cell_diagonals"] = "one_direction"
    result = run(Document.from_dict(copy.deepcopy(doc)), verbose=False)
    engine, transient, windings = direct("m3", doc, "uniform")
    want, mine = stacked(engine, transient, windings), result.arrays()
    assert [k for k in want if sha(mine[k]) != sha(want[k])] == []
    summary = result.summary()
    assert summary["mesh"]["cell_diagonals"] == "one_direction" and "offset" in summary["torque_note"]
    assert abs(result.torque[0]) > 0.5 * abs(result.torque).max()      # the offset the default removes
    default = run(Document.from_dict(coarse_cogging()), verbose=False).summary()
    assert default["mesh"]["cell_diagonals"] == "alternating" and "offset" not in default["torque_note"]


def odd_sectors(doc, pole=True, slot=True):
    """(m3) with magnets of 19 cells and slots of 7 at N = 192, their middles half a cell off the node lines: a machine
    as symmetric as (m3). It is a reviewer's case (2026-12-23): the alternating mesh then still gave a false torque."""
    machine = doc["geometry"]["machine"]
    for on, layer, centre, width in ((pole, machine["rotor"]["layers"][1], 0.9375, 35.625),
                                     (slot, machine["stator"]["layers"][1], 15.9375, 13.125)):
        if on:
            layer["sectors"][0].update(centre=f"{centre} deg", width=f"{width} deg")
    return doc


def odd_warnings(doc):
    document = Document.from_dict(doc)
    document.validate()
    return [(d.path, d.message) for d in document.diagnostics if d.code == "W-SECTOR-ODD-CELLS"]


def test_an_odd_sector_warns_and_twice_the_divisions_remove_the_false_torque():
    odd = run(Document.from_dict(odd_sectors(coarse_cogging())), verbose=False)
    torque, summary = odd.torque, odd.summary()
    print(f"odd sectors: torque at 0 deg {torque[0]:.4g} N m, peak {abs(torque).max():.4g}")
    assert abs(torque[0]) > 0.1 * abs(torque).max()
    assert summary["mesh"]["odd_sector_layers"] == ["rotor.layers[1]", "stator.layers[1]"]
    assert "false torque" in summary["torque_note"] and "co-energy" in summary["torque_note"]
    assert [d["code"] for d in summary["diagnostics"]].count("W-SECTOR-ODD-CELLS") == 2
    finer = odd_sectors(cogging(2, [0.0, 3.75, 7.5]))
    assert odd_warnings(finer) == []
    torque = run(Document.from_dict(finer), verbose=False).torque
    assert abs(torque[[0, 2]]).max() <= 1e-10 * abs(torque[1])


def test_which_layers_warn():
    pole, slot = "geometry.machine.rotor.layers[1].sectors", "geometry.machine.stator.layers[1].sectors"
    base = lambda: coarse_cogging()  # noqa: E731
    (found,) = odd_warnings(odd_sectors(base(), slot=False))
    assert found[0] == pole and "'pole' 19 cells (8 times)" in found[1] and "'interpole' 5 cells" in found[1]
    assert "(to 384)" in found[1] and "radial_divisions" in found[1] and "co-energy" in found[1]
    assert [p for p, _ in odd_warnings(odd_sectors(base(), pole=False))] == [slot]
    assert odd_warnings(base()) == [] and odd_warnings(example("machine_slotless_4pole")) == []
    one = odd_sectors(base())
    one["geometry"]["machine"]["cell_diagonals"] = "one_direction"      # its note tells of the larger offset
    assert odd_warnings(one) == []


def test_an_odd_number_of_divisions_needs_one_direction():
    d = static(scaled(example("machine_slotless_4pole"), 96), [0.0])
    d["geometry"]["machine"]["angular_divisions"] = 97
    with pytest.raises(DocumentError, match="97 is odd.*Use 96 or 98.*one_direction") as err:
        Document.from_dict(d).validate()
    assert err.value.path == "geometry.machine.angular_divisions" and err.value.code == "E-DOMAIN"
    d["geometry"]["machine"]["cell_diagonals"] = "one_direction"
    Document.from_dict(d).validate()


# ----------------------------------------------------------------------------- M6

def test_m6_the_angle_rule():
    doc = Document.from_dict(m1())
    p = entry(doc.si["physics"]) if False else doc.si["physics"]["machine"]
    t = np.asarray(doc.si["study"]["time"])
    pitch = 2 * np.pi / 192
    want = np.rint((0.0 + float(p["rotor_speed"]) * (t - t[0])) / pitch) * pitch
    assert sha(rm2.rotor_angles(doc)) == sha(want)
    d = m1()
    entry(d)["rotor_speed"] = "160 rad/s"
    with pytest.raises(DocumentError) as err:
        Document.from_dict(d).validate()
    e = err.value
    print(f"M6: {e.code} {e.path}: {e}")
    assert e.path == "physics.machine.rotor_speed" and e.code == "E-DOMAIN"
    assert "The nearest speed that is: 157.079633 rad/s (1 pitches per step)" in str(e)
    s = static(scaled(example("machine_slotless_4pole"), 96), [0.0, 0.01])
    with pytest.raises(DocumentError) as err:
        Document.from_dict(s).validate()
    assert err.value.path == "physics.machine.rotor_angles" and err.value.code == "E-DOMAIN"


# ----------------------------------------------------------------------------- M7

def test_every_angular_velocity_of_a_document_takes_rpm():
    """The slot table names the keys; 1500 rpm is 9000 deg/s to the bit, and a frequency in its place is refused."""
    from importlib.resources import files
    rows = json.loads(files("simcase").joinpath("slot_table.json").read_text(encoding="utf-8"))
    rows = [r for r in (rows if isinstance(rows, list) else rows["slots"]) if r.get("quantity") == "angular_velocity"]
    assert {r["pattern"] for r in rows} == {
        "physics.*{em.rotating_machine2d}.rotor_speed",
        "physics.*{em.moving_conductor3d}.motion.*.rotation.angular_velocity", "physics.*{mechanics.rotating_modes3d}.angular_velocity",
        "physics.*{mechanics.rotating_modes3d}.mode_shape_speed", "physics.*{mechanics.cyclic_modes3d}.angular_velocity",
        "physics.*{mechanics.cyclic_modes3d}.mode_shape_speed", "physics.*{mechanics.cyclic_elasticity3d}.angular_velocity"}, "add the new key here"
    speeds = []
    for text in ("9000 deg/s", "1500 rpm"):
        d = m1()
        entry(d)["rotor_speed"] = text
        speeds.append(Document.from_dict(d).si["physics"]["machine"]["rotor_speed"])
    assert speeds[0] == speeds[1] == 50 * np.pi
    d = m1()
    entry(d)["rotor_speed"] = "25 Hz"
    with pytest.raises(DocumentError) as err:
        Document.from_dict(d).validate()
    assert err.value.path == "physics.machine.rotor_speed" and err.value.code == "E-UNIT-NOT-ACCEPTED"
    d = example("moving_conductor3d_rotating_sphere")
    (name, block), = [(n, b) for n, b in d["physics"].items() if b["type"] == "em.moving_conductor3d"]
    (body, motion), = block["motion"].items()
    speeds = []
    for text in ("9000 deg/s", "1500 rpm"):
        motion["rotation"]["angular_velocity"] = text
        si = Document.from_dict(d).si["physics"][name]["motion"][body]["rotation"]
        speeds.append(si["angular_velocity"])
    assert speeds[0] == speeds[1] == 50 * np.pi
    motion["rotation"]["angular_velocity"] = "25 Hz"
    with pytest.raises(DocumentError) as err:
        Document.from_dict(d).validate()
    assert err.value.path == f"physics.{name}.motion.{body}.rotation.angular_velocity"
    assert err.value.code == "E-UNIT-NOT-ACCEPTED"


def test_m7_the_magnet_patterns():
    rng = np.random.default_rng(7)
    x, y = rng.normal(size=50), rng.normal(size=50)
    th = np.arctan2(y, x)
    cases = {
        "radial": ({"remanent_flux_density": 1.2, "pattern": "radial"}, -1,
                   lambda: np.stack([(-1.2) * np.ones_like(th) * np.cos(th), (-1.2) * np.ones_like(th) * np.sin(th)],
                                    axis=1)),
        "parallel": ({"remanent_flux_density": 0.9, "pattern": "parallel", "direction": math.radians(30), "sign": -1},
                     1, lambda: np.tile(-0.9 * np.array([math.cos(math.radians(30)), math.sin(math.radians(30))]),
                                        (50, 1))),
        "radial_sinusoid": ({"remanent_flux_density": 1.2, "pattern": "radial_sinusoid", "pole_pairs": 2}, 1,
                            lambda: np.stack([1.2 * np.cos(2 * th) * np.cos(th), 1.2 * np.cos(2 * th) * np.sin(th)],
                                             axis=1)),
    }
    for name, (spec, sign, formula) in cases.items():
        got = rm2.remanence(spec, sign)(x, y)
        assert sha(got) == sha(formula()), name
    # the alternating copies of a repeated sector, as the kind expands them for (m3)
    doc = Document.from_dict(coarse_cogging())
    magnets = rm2._magnet_entries(doc, doc.si["physics"]["machine"], "physics.machine")
    assert [magnets[f"pole{k}"][1] for k in range(8)] == [(-1) ** k for k in range(8)]


def test_m1_explicit_sectors_equal_their_repeat():
    """Post hoc (added after injection X2's first run, which no test caught: every document used ``repeat``): the SL
    machine with its four coil sides written as four explicit sectors gives bit-identical arrays to the repeat."""
    explicit = scaled(example("machine_slotless_4pole"), 96)
    band = explicit["geometry"]["machine"]["stator"]["layers"][1]
    band["sectors"] = [{"name": f"side{k}", "centre": f"{90 * k} deg", "width": "30 deg", "material": "coil"}
                       for k in range(4)]
    a = run(Document.from_dict(explicit), verbose=False).arrays()
    b = run(Document.from_dict(scaled(example("machine_slotless_4pole"), 96)), verbose=False).arrays()
    assert [k for k in b if sha(a[k]) != sha(b[k])] == []


# ----------------------------------------------------------------------------- M8

def _geometry(doc):
    return doc["geometry"]["machine"]


def refusal_cases():
    base = lambda: scaled(example("machine_slotless_4pole"), 96)  # noqa: E731
    out = {}
    d = base(); _geometry(d)["stator"]["inner_radius"] = 25.5
    out["unequal sliding radii"] = (d, "E-DOMAIN", "geometry.machine.stator.inner_radius")
    d = base(); _geometry(d)["rotor"]["layers"][2]["material"] = "iron"
    out["a non-air layer at the circle"] = (d, "E-CONTRACT", "geometry.machine.rotor.layers[2].material")
    d = base(); _geometry(d)["rotor"]["layers"][1]["outer_radius"] = 19
    out["radii not increasing"] = (d, "E-DOMAIN", "geometry.machine.rotor.layers[1].outer_radius")
    d = base(); _geometry(d)["angular_divisions"] = 8
    out["N below 12"] = (d, "E-DOMAIN", "geometry.machine.angular_divisions")
    d = base(); _geometry(d)["stator"]["layers"][1]["sectors"][0]["repeat"]["step"] = "20 deg"
    out["overlapping sectors"] = (d, "E-DOMAIN", "geometry.machine.stator.layers[1].sectors")
    d = base(); _geometry(d)["stator"]["layers"][2]["name"] = "magnet"
    out["a duplicate region name"] = (d, "E-CONTRACT", "geometry.machine.stator.layers[2]")
    d = base(); entry(d)["windings"]["a"]["sides"]["magnet"] = {"turn_count": 1, "direction": "+z"}
    out["a winding on both sides"] = (d, "E-CONTRACT", "physics.machine.windings.a.sides")
    d = base(); entry(d)["windings"]["a"]["electric_potential"] = "1 V"
    out["a voltage winding without R"] = (d, "E-KEY-MISSING", "physics.machine.windings.a.resistance")
    d = base(); del d["materials"]["ndfeb"]["relative_permeability"]
    out["a magnet without recoil permeability"] = (d, "E-PROPERTY-MISSING", "materials.ndfeb.relative_permeability")
    d = static(base(), [0.0]); entry(d)["rotor_speed"] = "1 rad/s"
    out["a static document with rotor_speed"] = (d, "E-CONTRACT", "physics.machine.rotor_speed")
    d = base(); d["geometry"]["components"] = {}
    out["geometry.components on a machine type"] = (d, "E-CONTRACT", "geometry.components")
    d = base(); del entry(d)["torque_band"]
    out["no torque band"] = (d, "E-KEY-MISSING", "physics.machine.torque_band")
    return out


@pytest.mark.parametrize("case", list(refusal_cases()))
def test_m8_refusals(case):
    doc, code, path = refusal_cases()[case]
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc).validate()
    e = err.value
    errs = [x for x in e.diagnostics if x.severity == "error"] if e.diagnostics else []
    got = (errs[0].code, errs[0].path, errs[0].message) if errs else (e.code, e.path, str(e))
    print(f"M8 {case}: {got}")
    assert (got[0], got[1]) == (code, path)


def test_m8_a_band_off_the_gap_rings_is_the_engine_s_refusal():
    d = scaled(example("machine_slotless_4pole"), 96)
    entry(d)["torque_band"] = ["24.3 mm", "26 mm"]
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(d), verbose=False)
    print(f"M8 band: {err.value.code} {err.value.path}: {err.value}")
    assert err.value.path == "physics.machine" and err.value.code == "E-CONTRACT"


# ----------------------------------------------------------------------------- M9

def _bytes():
    r = run(Document.from_dict(scaled(example("machine_slotless_4pole"), 96)), verbose=False)
    return b"".join(np.ascontiguousarray(a).tobytes() for a in r.arrays().values())


def test_m9_bit_identical_in_one_process_and_in_a_fresh_one():
    first = _bytes()
    assert first == _bytes()
    code = ("import sys; sys.path.insert(0, %r); import test_em_rotating_machine2d as t; "
            "sys.stdout.buffer.write(t._bytes())" % str(Path(__file__).resolve().parent))
    fresh = subprocess.run([sys.executable, "-c", code], capture_output=True, check=True, cwd=ROOT).stdout
    assert fresh == first


def test_two_layers_may_share_a_name_that_a_remainder_replaces():
    """The layer name of a layer with a remainder names nothing; the two layers must not become one."""
    doc = coarse_cogging()
    plain = rm2.machine_meshes(doc)
    layers = doc["geometry"]["machine"]["stator"]["layers"]
    yoke = next(layer for layer in layers if layer["name"] == "yoke")
    yoke.update(name="slots", remainder="yoke", sectors=[])
    for a, b in zip(plain, rm2.machine_meshes(doc)):
        assert a.region_names == b.region_names and np.array_equal(a.regions, b.regions)
