# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.transient_eddy_current in sinusoidal steady state against the frequency-domain solvers (registered).

T6 planar bars F, 200 steps per period: the last period's first Fourier coefficient of A (L2), of e_1 and the mean
loss within 2e-3 of galerkin.eddy_current; T7 the differences fall at least 3 times from 100 to 200 steps per period;
T8 the axisymmetric coil over a plate G against galerkin.eddy_current_axisymmetric (A, coil voltage, mean loss,
2e-3); T10 driving F by its own e(t) recovers its currents (1e-9 of the peak); T11 the energy balance
input - stored - lost over the run within 1e-2 of the input (the residual is the scheme's numerical dissipation plus
the trapezoidal time quadrature; no separate dissipation term is subtracted); T12 (iii) a flipped current constraint
is detected (10 times the T6 gate); T13 identical bytes in one process and in a fresh one; T16 a constant current
approaches the 0 Hz solution (1e-6).
"""
import hashlib
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

import transient_eddy_cases as c
from galerkin import transient_eddy_current as te


def _f_errors(spp):
    mesh, conductors, r = c.bars(spp)
    phasor = c.bars_phasor(mesh, conductors)
    a, _ = c.last_period(r.magnetic_vector_potential, r.time, c.F_FREQUENCY, spp)
    e, _ = c.last_period(r.electric_field["a"], r.time, c.F_FREQUENCY, spp)
    _, loss = c.last_period(r.joule_power_per_depth, r.time, c.F_FREQUENCY, spp)
    reference = phasor.magnetic_vector_potential
    return r, {"A": float(np.linalg.norm(a - reference)/np.linalg.norm(reference)),
               "e1": float(abs(e - phasor.electric_field["a"])/abs(phasor.electric_field["a"])),
               "loss": float(abs(loss - phasor.joule_power_per_depth)/phasor.joule_power_per_depth)}


def test_t6_t7_t11_planar_steady_state(record_property):
    _, coarse = _f_errors(100)
    r, fine = _f_errors(200)
    power = r.electric_field["a"]*r.current["a"] + r.electric_field["b"]*r.current["b"]
    supplied = np.trapezoid(power, r.time)
    lost = np.trapezoid(r.joule_power_per_depth, r.time)
    residual = (supplied - r.magnetic_energy_per_depth[-1] - lost)/supplied
    record_property("f", {"100": coarse, "200": fine, "t11 residual": residual})
    assert max(fine.values()) <= 2e-3, fine
    assert all(coarse[k]/fine[k] >= 3 for k in fine), (coarse, fine)
    assert abs(residual) <= 1e-2, residual


def test_t8_t11_axisymmetric_steady_state(record_property):
    spp = 200
    mesh, sigma, coils, r = c.coil(spp)
    field, z = c.coil_phasor(mesh, sigma, coils)
    a, _ = c.last_period(r.magnetic_vector_potential, r.time, c.G_FREQUENCY, spp)
    v, _ = c.last_period(r.electric_potential["coil"], r.time, c.G_FREQUENCY, spp)
    _, loss = c.last_period(r.joule_power, r.time, c.G_FREQUENCY, spp)
    impedance = complex(np.asarray(z.impedance)[0, 0, 0])
    errors = {"A": np.linalg.norm(a - field.magnetic_vector_potential)/np.linalg.norm(field.magnetic_vector_potential),
              "V": abs(v - impedance)/abs(impedance), "loss": abs(loss - field.joule_power)/field.joule_power}
    supplied = np.trapezoid(r.electric_potential["coil"]*r.current["coil"], r.time)
    residual = (supplied - r.magnetic_energy[-1] - np.trapezoid(r.joule_power, r.time))/supplied
    record_property("g", {**errors, "t11 residual": residual})
    assert max(errors.values()) <= 2e-3, errors
    assert abs(residual) <= 1e-2, residual


def test_t10_voltage_drive_reproduces_the_currents(record_property):
    _, _, r = c.bars(50, periods=2)
    fields = {k: np.array(r.electric_field[k]) for k in ("a", "b")}
    drive = {k: (lambda s, v=v: float(np.interp(s, r.time, v))) for k, v in fields.items()}
    _, _, again = c.bars(50, periods=2, drive=dict(electric_field=drive))
    peak = max(np.max(np.abs(r.current[k])) for k in ("a", "b"))
    difference = max(np.max(np.abs(again.current[k] - r.current[k])) for k in ("a", "b"))/peak
    record_property("t10", difference)
    assert difference <= 1e-9, difference


def test_t12_flipped_current_constraint_is_detected(monkeypatch, record_property):
    monkeypatch.setitem(te.INJECT, "current_sign", -1.0)
    try:
        with np.errstate(all="ignore"):
            _, flipped = _f_errors(100)
        worst = max(flipped.values())
    except ValueError:
        worst = np.inf
    record_property("t12 iii", worst)
    assert worst >= 10*2e-3, worst


def test_t16_constant_current_reaches_the_0_hz_solution(record_property):
    mesh, conductors = c.bars_mesh(80)
    r = te.solve_transient_eddy_current(mesh, time=np.linspace(0.0, 0.02, 401), electrical_conductivity=c.SIGMA,
                                        conductors=conductors, current={"a": 1.0, "b": -1.0},
                                        prescribed_magnetic_vector_potential=c.WALLS)
    static = c.bars_phasor(mesh, conductors, frequency=0.0)
    a = np.linalg.norm(r.magnetic_vector_potential[-1] - static.magnetic_vector_potential.real)/np.linalg.norm(
        static.magnetic_vector_potential.real)
    e = abs(r.electric_field["a"][-1] - static.electric_field["a"].real)/abs(static.electric_field["a"].real)
    record_property("t16", {"A": a, "e": e})
    assert a <= 1e-6 and e <= 1e-6, (a, e)


_DIGEST = """
import hashlib, sys
sys.path.insert(0, {tests!r})
import transient_eddy_cases as c
_, _, r = c.bars(20, periods=1, n=40)
h = hashlib.sha256()
for name in ("magnetic_vector_potential", "magnetic_flux_density", "current_density", "joule_power_per_depth",
             "magnetic_energy_per_depth"):
    h.update(getattr(r, name).tobytes())
for k in ("a", "b"):
    h.update(r.current[k].tobytes()); h.update(r.electric_field[k].tobytes())
print(h.hexdigest())
"""


def _digest(result):
    h = hashlib.sha256()
    for name in ("magnetic_vector_potential", "magnetic_flux_density", "current_density", "joule_power_per_depth",
                 "magnetic_energy_per_depth"):
        h.update(getattr(result, name).tobytes())
    for k in ("a", "b"):
        h.update(result.current[k].tobytes())
        h.update(result.electric_field[k].tobytes())
    return h.hexdigest()


def test_t13_determinism_in_process_and_in_a_fresh_process():
    first = _digest(c.bars(20, periods=1, n=40)[2])
    second = _digest(c.bars(20, periods=1, n=40)[2])
    tests = str(Path(__file__).resolve().parent)
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(Path(te.__file__).resolve().parent.parent), tests,
                                         env.get("PYTHONPATH", "")])
    fresh = subprocess.run([sys.executable, "-c", _DIGEST.format(tests=tests)], capture_output=True, text=True,
                           env=env, check=True).stdout.strip()
    assert first == second == fresh, (first, second, fresh)


def test_fields_are_formed_by_blocks_of_instants_and_owned(monkeypatch):
    """The element fields by hand at a few instants, for blocks of one and of all; the result's arrays are read-only."""
    for solve in (c.bars, c.coil):
        monkeypatch.setattr(te, "_INSTANTS", 16)
        *_, r = solve(10)
        kept = {name: value for name, value in vars(r).items() if isinstance(value, np.ndarray)}
        assert len(kept) >= 6 and not any(value.flags.writeable for value in kept.values())
        for size in (1, 7, 10**6):
            monkeypatch.setattr(te, "_INSTANTS", size)
            *_, again = solve(10)
            for name, value in kept.items():
                assert np.max(np.abs(getattr(again, name) - value)) <= 1e-15*np.max(np.abs(value)), (name, size)
    mesh, _, r = c.bars(10)
    p, t = mesh.nodes[mesh.triangles], mesh.triangles
    for k in (1, 17, len(r.time) - 1):
        plane = np.linalg.solve(np.concatenate([np.ones((len(t), 3, 1)), p], axis=2), r.magnetic_vector_potential[k][t][:, :, None])[:, 1:, 0]
        field = np.stack([plane[:, 1], -plane[:, 0]], axis=1)
        assert np.max(np.abs(r.magnetic_flux_density[k] - field)) <= 1e-10*np.max(np.abs(field))
