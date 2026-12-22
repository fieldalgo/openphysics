# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``em.transient_eddy3d``: the checks K1-K10 registered before the implementation (2026-12-22).

The geometry is that of the 3D magnetic kinds' examples: nested z-aligned cylinders of height h = 0.5 mm (rod a = 1 mm,
gap to 1.5 mm, winding to 2 mm, shell to 3 mm). K2 and K3 had their thresholds set after a probe of the method on
these documents (two to ten times the probe values, or the probe's trend); the other checks are blind. References are
written here with NumPy and SciPy, or are the other document kinds on the same mesh.

- K1 each example against the galerkin call made here (winding field, walls, terminals and drives written here);
  also on the read-back mesh.
- K2 the coaxial line with a 10 A sine: the last period's first Fourier coefficient against em.eddy_current3d.
- K3 the rod in the solenoid after a 10 A step: the coil voltage against the Bessel series.
- K4 the DC limit against em.magnetostatics3d; K5 an RL step; K6 the drives; K7 the documents in metres; K8 the
  energy balance; K9 refusals; K10 explain, fix and the saved files.
"""
import copy
import functools
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.special import jn_zeros

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.transient_eddy_current3d
from galerkin.eddy_current3d import Conductor, StrandedCoil
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import Mesh3D
from galerkin.transient_eddy_current3d import (
    solve_transient_eddy_current_3d,
)
from simcase import (
    Document,
    DocumentError,
    build_thermal3d_mesh,
    mesh3d_from_arrays,
    mesh3d_to_arrays,
    run,
    solve_transient_eddy3d,
)

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
COAX = EXAMPLES / "transient_eddy3d_coaxial_line_sine.json"
ROD = EXAMPLES / "transient_eddy3d_rod_step.json"
EDDY = EXAMPLES / "eddy_current_coaxial_line.json"
A, B_IN, C_OUT, HEIGHT, SIGMA = 1e-3, 1.5e-3, 2e-3, 0.5e-3, 5.8e7
TAU = mu_0 * SIGMA * A * A                      # the rod's diffusion time, 72.9 us
FREQUENCY = 17469.169593506515                  # Hz, the coaxial example's (skin depth a/2)
SIZES = (0.5, 0.354, 0.25)                      # mesh.element_size (mm) of L0-L2, the rod at half of it


def _load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a))
        h.update(str(a.dtype).encode())
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _rel(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


def times(count, step):
    return {"unit": "s", "values": [k * step for k in range(count + 1)]}


def sized(data, level):
    data["mesh"]["element_size"] = f"{SIZES[level]!r} mm"
    data["geometry"]["components"]["coax"]["features"][3]["element_size"] = f"{SIZES[level] / 2!r} mm"
    return data


@functools.cache
def solved(text):
    return run(Document.from_dict(json.loads(text)), verbose=False)


def result(data):
    return solved(json.dumps(data, sort_keys=True))


def sha(r):
    return _sha(r.magnetic_flux_density, r.current_density, r.current, r.voltage, r.joule_power, r.magnetic_energy)


def energy_residual(r):
    supply = np.einsum("sk,sk->s", r.voltage, r.current)
    work = np.trapezoid(supply, r.time)
    return float((work - r.magnetic_energy[-1] - np.trapezoid(r.joule_power, r.time)) / work)


# ----------------------------------------------------------------------------- K1: the direct engine calls

def winding():
    """T = z_hat (1 turn / h) tau(r) chi(z) per ampere, written here."""
    def field(p):
        r = np.hypot(p[:, 0], p[:, 1])
        tau = np.clip((C_OUT - r) / (C_OUT - B_IN), 0.0, 1.0)
        inside = ((p[:, 2] >= 0.0) & (p[:, 2] <= HEIGHT)).astype(float)
        out = np.zeros_like(p)
        out[:, 2] = 1 / HEIGHT * tau * inside
        return out
    return field


def rod_of(mesh):
    return np.asarray(mesh.regions) == list(mesh.region_names).index("rod")


def rod_direct(data):
    built = build_thermal3d_mesh(data)
    mesh = getattr(built, "mesh", built)
    t = np.asarray(data["study"]["time"]["values"], dtype=float)
    sigma = np.where(rod_of(mesh), SIGMA, 0.0)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=sigma,
                                        relative_permeability=np.ones(mesh.num_tets),
                                        stranded_coils=[StrandedCoil(curl_current_density(mesh, winding()), 0.0)],
                                        coil_current={0: 10.0})
    return r, mesh


def coax_direct(data):
    """The walls retagged here (z0, z1 and the outer faces), the terminals the walls' faces inside the rod; the drive
    10 sin(2 pi f t + pi/2) written here."""
    built = build_thermal3d_mesh(data)
    mesh = getattr(built, "mesh", built)
    nodes = np.asarray(mesh.nodes)
    faces = {k: np.asarray(v) for k, v in mesh.tagged_faces.items()}
    walls = {"z0": faces["z0"], "z1": faces["z1"], "shell.side": faces["void"]}
    mesh = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=walls)

    def on_rod(f):
        return f[np.all(np.hypot(nodes[f][:, :, 0], nodes[f][:, :, 1]) <= A * (1 + 1e-9), axis=1)
                 & np.all(np.isin(f, np.asarray(mesh.tets)[rod_of(mesh)]), axis=1)]
    t = np.asarray(data["study"]["time"]["values"], dtype=float)
    f = float(data["physics"]["line"]["conductors"]["inner"]["current"]["frequency"].split()[0])
    return solve_transient_eddy_current_3d(
        mesh, time=t, electrical_conductivity=np.where(rod_of(mesh), SIGMA, 0.0),
        relative_permeability=np.ones(mesh.num_tets), flux_walls=["z0", "z1", "shell.side"],
        conductors=[Conductor("rod", (on_rod(faces["z0"]), on_rod(faces["z1"])))],
        conductor_current={0: lambda s: 10.0 * math.sin(2.0 * math.pi * f * s + math.pi / 2)})


def engine_sha(e):
    return _sha(e.magnetic_flux_density, np.hstack([e.conductor_current, e.coil_current]),
                np.hstack([e.conductor_voltage, e.coil_voltage]), e.joule_power, e.magnetic_energy)


@pytest.fixture(scope="module")
def rod_example():
    return run(Document.load(str(ROD)), verbose=False)


@pytest.fixture(scope="module")
def coax_example():
    return run(Document.load(str(COAX)), verbose=False)


def test_k1_the_rod_example_equals_the_direct_engine_call(rod_example):
    data = _load(ROD)
    direct, _mesh = rod_direct(data)
    assert engine_sha(rod_example.solved) == engine_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(build_thermal3d_mesh(data), data), data)
    assert engine_sha(solve_transient_eddy3d(Document.from_dict(data), back).solved) == engine_sha(direct)


def test_k1_the_coaxial_example_equals_the_direct_engine_call(coax_example):
    data = _load(COAX)
    direct = coax_direct(data)
    assert engine_sha(coax_example.solved) == engine_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(build_thermal3d_mesh(data), data), data)
    assert engine_sha(solve_transient_eddy3d(Document.from_dict(data), back).solved) == engine_sha(direct)


# ----------------------------------------------------------------------------- K2: the sinusoidal steady state

def coax_sine(per_period, periods=6):
    data = _load(COAX)
    data["study"]["time"] = times(periods * per_period, 1 / FREQUENCY / per_period)
    return data


def fourier(r, per_period, period):
    """The first Fourier coefficient (exp(+i omega t)) of the conductor voltage over the period index ``period``."""
    k = np.arange(period * per_period, (period + 1) * per_period)
    w = 2 * math.pi * FREQUENCY
    return 2 / per_period * (r.voltage[k, 0] @ np.exp(-1j * w * r.time[k])), float(np.mean(r.joule_power[k]))


@functools.cache
def k2_errors(per_period):
    """(voltage error, loss error, period 5 against period 6) for 6 periods at ``per_period`` steps."""
    r = result(coax_sine(per_period))
    eddy = run(Document.load(str(EDDY)), verbose=False)
    z = np.conj(eddy.impedance()[0, 0])               # exp(+i omega t): R + i omega L
    v6, p6 = fourier(r, per_period, 5)
    v5, _ = fourier(r, per_period, 4)
    return abs(v6 / (z * 10.0) - 1), abs(p6 / (0.5 * z.real * 100.0) - 1), abs(v5 / v6 - 1)


def test_k2_the_sinusoidal_steady_state_reaches_the_time_harmonic_kind(record_property):
    e100, e200 = k2_errors(100), k2_errors(200)
    record_property("K2", {"100": e100, "200": e200})
    assert e200[0] <= 1e-3 and e200[1] <= 1e-3                 # probe 3.1e-4, 1.1e-4
    assert e100[0] / e200[0] >= 3 and e100[1] / e200[1] >= 3    # probe 4.0, 4.0


# ----------------------------------------------------------------------------- K3: the rod after a current step

def rod_step(level, steps_per_tau=100, tend=0.5):
    data = sized(_load(ROD), level)
    data["study"]["time"] = times(int(steps_per_tau * tend), TAU / steps_per_tau)
    return data


def rod_voltage(t):
    """V(t) = N pi a^2 B0 sum (4/tau) exp(-j_n^2 t/tau), B0 = mu0 N I / h, N = 1: only the rod's flux changes once
    the coil current is constant."""
    j = jn_zeros(0, 2000)
    return math.pi * A * A * mu_0 * 10.0 / HEIGHT * np.sum(4 / TAU * np.exp(-j ** 2 * t / TAU))


@functools.cache
def k3_errors(level):
    r = result(rod_step(level))
    return [float(r.voltage[k, 0] / rod_voltage(r.time[k]) - 1) for k in (5, 20, 50)]


def test_k3_the_rod_step_coarse(record_property):
    e = k3_errors(0)
    record_property("K3 L0", e)
    assert abs(e[2]) <= 1e-1                                     # the decreasing series is judged on L2 (slow)


@pytest.mark.slow
def test_k3_the_rod_step_converges(record_property):
    e = [k3_errors(level) for level in range(3)]
    record_property("K3", e)
    at_half = [abs(row[2]) for row in e]
    assert at_half[2] <= 3e-2 and at_half[0] > at_half[1] > at_half[2]      # probe 2.9e-2, 1.9e-2, 1.0e-2
    assert abs(e[2][1]) <= 5e-3                                              # probe 4.1e-4


def test_k8_energy_balance_of_the_rod_step(rod_example, record_property):
    record_property("K8 rod", energy_residual(rod_example))
    assert abs(energy_residual(rod_example)) <= 1e-2


# ----------------------------------------------------------------------------- K4: the DC limit

def test_k4_a_constant_current_reaches_the_magnetostatic_kind(record_property):
    data = _load(COAX)
    data["physics"]["line"]["conductors"]["inner"]["current"] = "10 A"
    data["study"]["time"] = times(300, 30 * TAU / 300)
    r = result(data)
    static = _load(EDDY)
    static["physics"]["line"] = {"type": "em.magnetostatics3d", "conductors": static["physics"]["line"]["conductors"],
                                 "flux_walls": static["physics"]["line"]["flux_walls"]}
    s = run(Document.from_dict(static), verbose=False)
    dB = _rel(r.magnetic_flux_density[-1], s.magnetic_flux_density)
    dW = abs(r.magnetic_energy[-1] / s.magnetic_energy - 1)
    record_property("K4", [dB, dW])
    assert dB <= 1e-6 and dW <= 1e-6


# ----------------------------------------------------------------------------- K5: an RL step

def rl_document(R=1e-3):
    data = _load(ROD)
    data["materials"]["copper"] = {}
    coil = data["physics"]["field"]["coils"]["solenoid"]
    coil.pop("current")
    coil.update({"voltage": "1 V", "resistance": f"{R!r} Ohm"})
    return data


@functools.cache
def rl_inductance():
    data = _load(ROD)
    data["materials"]["copper"] = {}
    data["physics"]["field"] = {"type": "em.magnetostatics3d", "coils": data["physics"]["field"]["coils"]}
    data.pop("study")
    return float(run(Document.from_dict(data), verbose=False).inductance[0, 0])


def test_k5_a_voltage_step_through_a_resistance(record_property):
    R, L = 1e-3, rl_inductance()
    data = rl_document(R)
    data["study"]["time"] = times(1000, 5 * L / R / 1000)
    r = result(data)
    rel = [float(r.current[k, 0] / ((1 / R) * (1 - math.exp(-r.time[k] * R / L))) - 1) for k in (200, 400, 1000)]
    record_property("K5", rel)
    record_property("K8 rl", energy_residual(r))
    assert max(abs(x) for x in rel) <= 1e-4
    assert abs(energy_residual(r)) <= 1e-2                       # K8


# ----------------------------------------------------------------------------- K6: the drives

def drives_of(data):
    import simcase.em_transient_eddy3d as kind
    import simcase.thermal3d as t3
    doc = Document.from_dict(data)
    doc.validate()
    doc = doc.copy()
    doc.validate()
    mesh, _route, built = t3.build(doc)
    return kind.solver_inputs(doc, mesh, built)


def test_k6_the_drives_reach_the_engine_as_written():
    data = _load(COAX)
    t = np.asarray(data["study"]["time"]["values"], dtype=float)
    entry = data["physics"]["line"]["conductors"]["inner"]
    for phase, value in (("90 deg", math.pi / 2), (f"{math.pi / 3!r} rad", math.pi / 3)):
        entry["current"]["phase"] = phase
        drive = drives_of(data).drives["conductor_current"][0]
        assert [drive(s) for s in t] == [10.0 * math.sin(2.0 * math.pi * FREQUENCY * float(s) + value) for s in t]
    entry["current"] = {"waveform": "table", "time": {"unit": "us", "values": [10, 50]},
                        "values": {"unit": "A", "values": [1, 5]}}
    drive = drives_of(data).drives["conductor_current"][0]
    assert [drive(s) for s in t] == [float(np.interp(float(s), [1e-5, 5e-5], [1.0, 5.0])) for s in t]
    assert drive(0.0) == 1.0 and drive(1.0) == 5.0
    entry["current"] = "3 A"
    assert drives_of(data).drives["conductor_current"][0] == 3.0


# ----------------------------------------------------------------------------- K7: lengths in metres

def in_metres(data):
    comp = data["geometry"]["components"]["coax"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    for f in comp["features"]:
        for key in ("cx", "cy", "r", "zmin", "zmax"):
            f[key] = f[key] / 1000
        if "element_size" in f:
            f["element_size"] = f"{float(f['element_size'].split()[0]) / 1000!r} m"
    data["mesh"]["element_size"] = f"{float(data['mesh']['element_size'].split()[0]) / 1000!r} m"
    for entry in data["physics"].values():
        for coil in (entry.get("coils") or {}).values():
            for key in ("inner_radius", "outer_radius", "zmin", "zmax"):
                coil[key] = f"{float(coil[key].split()[0]) / 1000!r} m"
            coil["center"] = ["0 m", "0 m"]
    return data


def test_k7_the_same_documents_in_metres(rod_example, coax_example):
    for example, path in ((rod_example, ROD), (coax_example, COAX)):
        metres = run(Document.from_dict(in_metres(_load(path))), verbose=False)
        for name in ("magnetic_flux_density", "current_density", "current", "voltage", "joule_power",
                     "magnetic_energy"):
            assert _rel(getattr(metres, name), getattr(example, name)) <= 1e-10, name


# ----------------------------------------------------------------------------- K9: refusals

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.transient_eddy_current3d, "solve_transient_eddy_current_3d", boom)


P = "physics.field"
C = f"{P}.coils.solenoid"
COIL = _load(ROD)["physics"]["field"]["coils"]["solenoid"]


def _coil(**changes):
    spec = {**copy.deepcopy(COIL), **changes}
    return {"solenoid": {k: v for k, v in spec.items() if v is not None}}


def _conductor(**changes):
    spec = {"region": "rod", "terminals": ["rod.bottom", "rod.top"], "current": "10 A", **changes}
    return {"inner": {k: v for k, v in spec.items() if v is not None}}


SINE = {"waveform": "sine", "amplitude": "1 A", "frequency": "1 kHz"}
REFUSALS = [  # (physics changes, study, material changes, code, path)
    ({"coils": {}}, None, {}, "E-KEY-MISSING", f"{P}.coils"),
    ({"coils": {f"c{k}": _coil()["solenoid"] for k in range(9)}}, None, {}, "E-DOMAIN", f"{P}.coils"),
    ({"coils": _coil(current=None)}, None, {}, "E-KEY-MISSING", f"{C}.current"),
    ({"coils": _coil(voltage="1 V")}, None, {}, "E-CONTRACT", f"{C}.voltage"),
    ({"coils": _coil(current=None, voltage="1 V")}, None, {}, "E-KEY-MISSING", f"{C}.resistance"),
    ({"coils": _coil(resistance="0 Ohm")}, None, {}, "E-DOMAIN", f"{C}.resistance"),
    ({"coils": _coil(inner_radius="2 mm")}, None, {}, "E-DOMAIN", f"{C}.inner_radius"),
    ({"coils": _coil(turns=0)}, None, {}, "E-DOMAIN", f"{C}.turns"),
    ({"coils": _coil(current={"waveform": "square"})}, None, {}, "E-VALUE-FORM", f"{C}.current.waveform"),
    ({"coils": _coil(current={**SINE, "frequency": "0 Hz"})}, None, {}, "E-DOMAIN", f"{C}.current.frequency"),
    ({"coils": _coil(current={"waveform": "sine", "amplitude": "1 A"})}, None, {}, "E-KEY-MISSING",
     f"{C}.current.frequency"),
    ({"coils": _coil(current={"waveform": "table", "time": {"unit": "s", "values": [0, 0]},
                              "values": {"unit": "A", "values": [0, 1]}})}, None, {}, "E-DOMAIN",
     f"{C}.current.time"),
    ({"conductors": _conductor(), "coils": {}}, None, {}, "E-KEY-MISSING", f"{P}.flux_walls"),
    ({"conductors": _conductor(region="nowhere"), "flux_walls": ["z0", "z1"], "coils": {}}, None, {},
     "E-SELECTION-UNKNOWN", f"{P}.conductors.inner.region"),
    ({"conductors": _conductor(terminals=["rod.top", "rod.top"]), "flux_walls": ["z0", "z1"], "coils": {}}, None,
     {}, "E-CONTRACT", f"{P}.conductors.inner.terminals"),
    ({"conductors": _conductor(resistance="1 Ohm"), "flux_walls": ["z0", "z1"], "coils": {}}, None, {},
     "E-KEY-UNKNOWN", f"{P}.conductors.inner.resistance"),
    ({"frequency": "1 kHz"}, None, {}, "E-CONTRACT", f"{P}.frequency"),
    ({"element_order": 2}, None, {}, "E-CONTRACT", f"{P}.element_order"),
    ({"initial_magnetic_vector_potential": 0}, None, {}, "E-CONTRACT", f"{P}.initial_magnetic_vector_potential"),
    ({"relative_permeability": 2}, None, {}, "E-CONTRACT", f"{P}.relative_permeability"),
    ({"time_integration": "crank_nicolson"}, None, {}, "E-VALUE-FORM", f"{P}.time_integration"),
    ({}, {"type": "single"}, {}, "E-CONTRACT", "study.type"),
    ({}, {"type": "transient", "time": {"unit": "s", "values": [0, 1e-6, 3e-6]}}, {}, "E-DOMAIN", "study.time"),
    ({}, None, {"electrical_conductivity": "-1 S/m"}, "E-DOMAIN", "materials.copper.electrical_conductivity"),
    ({}, None, {"relative_permeability": {"re": 2, "im": 1}}, "E-CONTRACT", "materials.copper.relative_permeability"),
    ({}, None, {"bh_model": {"type": "frohlich", "initial_relative_permeability": 1000,
                             "saturation_flux_density": "1.5 T"}, "relative_permeability": 2}, "E-CONTRACT",
     "materials.copper.relative_permeability"),
]


@pytest.mark.parametrize("physics,study,material,code,path", REFUSALS, ids=[str(i) for i in range(len(REFUSALS))])
def test_k9_refusals(physics, study, material, code, path, no_solve):
    data = _load(ROD)
    entry = data["physics"]["field"]
    for key, value in physics.items():
        entry[key] = copy.deepcopy(value)
    if study is not None:
        data["study"] = study
    data["materials"]["copper"].update(copy.deepcopy(material))
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == (code, path), str(err)


def test_a_long_uniform_grid_reaches_the_solve(no_solve):
    """8,000 steps to 1/60 s: the instants' rounding exceeds 1e-12 of a step."""
    data = _load(ROD)
    times = np.linspace(0, 1/60, 8001)
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": times.tolist()}}
    with pytest.raises(AssertionError, match="a solve ran"):
        run(Document.from_dict(data), verbose=False)
    times[4000] += 1e-8*times[1]
    data["study"]["time"]["values"] = times.tolist()
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "study.time") and "uniformly spaced" in str(err)


def test_k9_refusals_after_meshing(no_solve, monkeypatch):
    import simcase.em_transient_eddy3d as kind
    data = _load(COAX)
    data["physics"]["line"]["flux_walls"] = ["z1", "shell.side"]
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.line.conductors.inner.terminals[0]")
    data = _load(ROD)
    data["physics"]["field"]["coils"] = _coil(inner_radius="0.5 mm", outer_radius="1.5 mm")
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", C) and "conducting" in str(err)
    monkeypatch.setattr(kind, "MAXIMUM_BYTES", 1024)
    err = _refusal(lambda: run(Document.load(str(ROD)), verbose=False))
    assert err.path == P and "GiB" in str(err) and "fewer study times" in str(err)


# ----------------------------------------------------------------------------- K10: explain, fix, saved files

def test_k10_explain_fix_and_the_saved_files(rod_example, coax_example, tmp_path, capsys):
    from simcase.cli import main
    data = _load(COAX)
    data["physics"]["line"]["conductors"]["inner"]["current"]["amplitude"] = "10A"
    path = tmp_path / "coax.json"
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    fixed = json.loads(path.read_text(encoding="utf-8"))
    assert fixed["physics"]["line"]["conductors"]["inner"]["current"]["amplitude"] == "10 A"
    assert main(["validate", str(path)]) == 0
    capsys.readouterr()
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows["physics.line.conductors.inner.current.amplitude"]["value"] == 10.0
    assert rows["physics.line.conductors.inner.current.phase"]["value"] == pytest.approx(math.pi / 2, abs=0)
    assert sha(run(Document.from_dict(fixed), verbose=False)) == sha(coax_example)
    out = Path(rod_example.save(tmp_path / "rod"))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "em.transient_eddy3d-result-v1"
    assert summary["field_layout"] == "em-transient-eddy3d-p1-tet-v1"
    steps, tets = len(rod_example.time), rod_example.mesh.num_tets
    with np.load(out / "fields.npz") as z:
        assert z["magnetic_flux_density"].shape == (steps, tets, 3)
        assert z["current_density"].shape == (steps, tets, 3)
        assert z["current"].shape == z["electric_potential"].shape == (steps, 1)
        for name, array in rod_example.arrays().items():
            assert np.array_equal(z[name], array), name
    assert summary["field_units"]["magnetic_flux_density"] == "T" and summary["field_units"]["electric_potential"] == "V"
    assert summary["ports"]["solenoid"]["drive"] == "current" and summary["steps"] == steps - 1
    assert rod_example.magnetic_field().shape == (steps, tets, 3)
