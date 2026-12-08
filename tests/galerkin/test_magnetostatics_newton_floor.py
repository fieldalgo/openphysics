# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Magnetostatics Newton near the rounding floor, as registered before the code.

The floor stop: every free |r_i| <= 8 eps s_i, s_i = sum_j |K0_ij||A_j| + sum_e |g_e,i| + |f_i| (the
absolute terms r_i adds up). It is a new acceptance path that does not look at the correction. The
line-search extension takes a full step whose energy change is within eps times the sum of |terms| of
the functional only if the trial is within that floor. c = 8 and c_E = 1 are fixed.

- F1: at every floor stop, relative <= NEWTON_TOLERANCE and relative <= 8 eps max(s)/scale.
- I1/I2: converged iterates perturbed so that J delta = kappa eps s sigma (kappa = 10, 100) are refused by
  the stop rule and by the extension.
- C1-C3 (light N1-N3 at P2, necessary conditions): check_newton; the Q3 closed forms and thresholds; a
  different start (0.5 x the linear solve) agrees within 1e-9 max|A| and 1e-11 in energy and linkage.
- H (the judging set, built from registered meshes, hashes asserted): every case stops by the floor
  path; P2 error <= P1 error on the same mesh / 10 (H1-H3), P1 error <= coarser P1 error / 2 (H4); the
  different start agrees; F1 holds.

Asserted here: I1/I2 and H2. The registered misses (C1 for N1 and N3, C3 for N2, H1, H3, H4) are
asserted as registered in ``test_magnetostatics_newton_floor_misses.py``, kept out of the batch.
"""
import hashlib
import json

import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.integrate import quad

from galerkin import magnetostatics as ms
from galerkin.magnetostatics import NEWTON_TOLERANCE, solve_magnetostatics
from galerkin.mesh import Mesh, disk_mesh
import test_magnetostatics_p2_nonlinear as gates
from test_magnetostatics_nonlinear_solver import (IRON, LIGHT, _graded_slab, _solenoid, _two_wires_over_a_plate,
                                                  check_newton, energy_density, field_at, flux_density)
from test_magnetostatics_solver import grid

MM = 1e-3
EPS = np.finfo(float).eps


# -- helpers ---------------------------------------------------------------------------------------

def check_f1(record=None):
    """F1 on the solve that just returned; returns its stop record."""
    last = dict(getattr(ms._newton, "__wrapped__", ms._newton).last)
    if last["stop"] == "floor":
        assert last["floor"] <= ms._FLOOR
        assert last["relative"] <= NEWTON_TOLERANCE, last
        assert last["relative"] <= ms._FLOOR*EPS*last["scale_ratio"]*(1 + 1e-12), last
    if record is not None:
        record.append(last)
    return last


class Captured:
    """Wraps _newton to keep the system, nonlinear part, load and converged iterate of each call."""

    def __init__(self, monkeypatch, start_factor=None):
        self.calls, original = [], ms._newton

        def wrapped(system, nonlinear, load, iteration_limit, record, start=None):
            if start_factor is not None:
                start = start_factor*system.solve(load)
            A, history, state = original(system, nonlinear, load, iteration_limit, record, start)
            # _newton sets .last on the name it is called under, which is this wrapper while patched
            self.calls.append((system, nonlinear, load, A, state, dict(ms._newton.last)))
            return A, history, state

        wrapped.__wrapped__ = original
        monkeypatch.setattr(ms, "_newton", wrapped)
        self.original = original


def agree(A0, A1, quantities):
    """C3 / H-c: (passes, measured): max|dA| <= 1e-9 max|A| and each quantity within 1e-11 relative."""
    dA = float(np.max(np.abs(A1 - A0))/np.max(np.abs(A0)))
    dq = [abs(b - a)/abs(a) for a, b in quantities]
    return dA <= 1e-9 and all(d <= 1e-11 for d in dq), dict(dA=dA, dq=dq)


def digest(mesh):
    h = hashlib.sha256()
    for a, t in ((mesh.nodes, np.float64), (mesh.triangles, np.int64), (mesh.regions, np.int64)):
        h.update(np.ascontiguousarray(np.asarray(a, dtype=t)).tobytes())
    return h.hexdigest()


def n1_reference():
    J = field_at(LIGHT)/(1*MM)
    energy = 1*MM*(quad(lambda x: 0.5*mu_0*(J*(2*MM - x))**2, 0, MM, epsabs=0, epsrel=1e-13)[0]
                   + quad(lambda x: energy_density(flux_density(J*(2*MM - x))), MM, 2*MM,
                          epsabs=0, epsrel=1e-12, limit=200)[0])
    return J, energy


def n2_reference(a, b):
    current = 2*np.pi*a*field_at(LIGHT)
    B = lambda r: flux_density(current/(2*np.pi*r))                                    # noqa: E731
    linkage = quad(B, a, b, epsabs=0, epsrel=1e-12)[0] + mu_0*current/(8*np.pi)
    energy = (mu_0*current**2/(16*np.pi)
              + quad(lambda r: energy_density(B(r))*2*np.pi*r, a, b, epsabs=0, epsrel=1e-11, limit=200)[0])
    return current, energy, linkage


def n3_reference():
    a, b, height = 2*MM, 3*MM, 2*MM
    J = field_at(LIGHT)/(b - a)
    current = J*(b - a)*height
    core = flux_density(J*(b - a))
    energy = height*(np.pi*a*a*energy_density(core)
                     + quad(lambda r: 0.5*mu_0*(J*(b - r))**2*2*np.pi*r, a, b, epsabs=0, epsrel=1e-13)[0])
    flux = lambda r: np.pi*a*a*core + 2*np.pi*mu_0*J*(b*(r*r - a*a)/2 - (r**3 - a**3)/3)   # noqa: E731
    linkage = quad(flux, a, b, epsabs=0, epsrel=1e-12)[0]/(b - a)
    return current, energy, linkage


def n1_solve(mesh, order=2):
    J, _ = n1_reference()
    result = solve_magnetostatics(mesh, relative_permeability={"air": 1.0}, magnetic_material={"iron": IRON},
                                  current_density=J, prescribed_magnetic_vector_potential={"left": 0.0},
                                  element_order=order)
    return result, (result.magnetic_energy_per_depth,)


def n2_solve(mesh, b, order=2, curved=True):
    current, _, _ = n2_reference(1*MM, b)
    result = solve_magnetostatics(mesh, relative_permeability={"core": 1.0}, magnetic_material={"iron": IRON},
                                  conductors={"core": ("core", current)},
                                  prescribed_magnetic_vector_potential={"outer": 0.0}, element_order=order,
                                  curved_edges={"outer": ((0.0, 0.0), b), "interface": ((0.0, 0.0), 1*MM)}
                                  if curved else None)
    return result, (result.magnetic_energy_per_depth, result.flux_linkage_per_depth["core"])


def n3_solve(mesh, kwargs, order=2):
    current, _, _ = n3_reference()
    result = solve_magnetostatics(mesh, conductors={"coil": ("coil", current)}, element_order=order, **kwargs)
    return result, (result.magnetic_energy, result.flux_linkage["coil"])


def different_start(monkeypatch, solve):
    """C3 / H-c from the default start and from 0.5 x the linear solve: (passes, measured)."""
    first = Captured(monkeypatch)
    _, q0 = solve()
    monkeypatch.undo()
    second = Captured(monkeypatch, start_factor=0.5)
    _, q1 = solve()
    monkeypatch.undo()
    passes, measured = agree(first.calls[-1][3], second.calls[-1][3], list(zip(q0, q1)))
    measured["stops"] = [first.calls[-1][5], second.calls[-1][5]]
    return passes, measured


def report(record_property, name, stops, extra=None):
    record_property(name, json.dumps(dict(stops=stops, **(extra or {}))))


# -- C1-C3: the light N1-N3 cases at P2 (necessary conditions) -------------------------------------

def check_floor_n1_slab_light(monkeypatch, record_property):
    _, reference = n1_reference()
    energies, stops = [], []
    for k in range(4):
        result, (energy,) = n1_solve(_graded_slab(k))
        check_f1(stops)
        check_newton(result.history)
        energies.append(energy)
    report(record_property, "floor_n1", stops)
    gates.check_q3(energies, reference, ("n1", LIGHT, "energy"), record_property)
    passes, measured = different_start(monkeypatch, lambda: n1_solve(_graded_slab(3)))
    record_property("different_start", json.dumps(measured))
    assert passes, measured


def check_floor_n2_coax_curved_light(monkeypatch, record_property):
    b = 3*MM
    _, energy, linkage = n2_reference(1*MM, b)
    energies, linkages, stops = [], [], []
    for k in (1, 2, 4, 8):
        result, (e, l) = n2_solve(gates._coax(k), b)
        check_f1(stops)
        check_newton(result.history)
        energies.append(e)
        linkages.append(l)
    report(record_property, "floor_n2", stops)
    gates.check_q3(energies, energy, ("n2", LIGHT, "energy"), record_property)
    gates.check_q3(linkages, linkage, ("n2", LIGHT, "linkage"), record_property)
    passes, measured = different_start(monkeypatch, lambda: n2_solve(gates._coax(8), b))
    record_property("different_start", json.dumps(measured))
    assert passes, measured


def check_floor_n3_solenoid_light(monkeypatch, record_property):
    _, energy, linkage = n3_reference()
    energies, linkages, stops = [], [], []
    for k in (2, 4, 8, 16):
        result, (e, l) = n3_solve(*_solenoid(k, IRON))
        check_f1(stops)
        check_newton(result.history)
        energies.append(e)
        linkages.append(l)
    report(record_property, "floor_n3", stops)
    gates.check_q3(energies, energy, ("n3", LIGHT, "energy"), record_property)
    gates.check_q3(linkages, linkage, ("n3", LIGHT, "linkage"), record_property)
    passes, measured = different_start(monkeypatch, lambda: n3_solve(*_solenoid(16, IRON)))
    record_property("different_start", json.dumps(measured))
    assert passes, measured


# -- I1/I2: injection ------------------------------------------------------------------------------

def _plate_k1(order):
    mesh, kwargs = _two_wires_over_a_plate(1)
    return solve_magnetostatics(mesh, conductors={"left": ("left", 5500.0), "right": ("right", 5500.0)},
                                element_order=order, **kwargs)


INJECTION = {
    "p2_n1_k3": lambda: n1_solve(_graded_slab(3)),
    "p2_n2_k2_curved": lambda: n2_solve(gates._coax(2), 3*MM),
    "p2_n3_k16": lambda: n3_solve(*_solenoid(16, IRON)),
    "p1_n1_k2": lambda: n1_solve(_graded_slab(2), order=1),
    "p2_plate_k1": lambda: _plate_k1(2),
}


@pytest.mark.parametrize("case", list(INJECTION))
def test_injection_is_refused(case, monkeypatch, record_property):
    captured = Captured(monkeypatch)
    INJECTION[case]()
    system, nonlinear, load, A, state, last = captured.calls[-1]
    free = np.setdiff1d(np.arange(len(A)), system.fixed)
    absK = abs(system.K)
    s = absK@np.abs(A) + nonlinear.force_scale(A, state) + np.abs(load)
    sigma = np.random.default_rng(0).choice([-1.0, 1.0], size=len(free))
    rows = []
    for kappa in (10, 100):
        rhs = np.zeros(len(A))
        rhs[free] = kappa*EPS*s[free]*sigma
        delta = ms._free_solve(system.K + nonlinear.tangent(A, state), rhs, free)
        B = A + delta
        trial = nonlinear.material(B)
        residual = system.K@B + nonlinear.force(B, trial) - load
        floor, _ = ms._floor_ratio(system, nonlinear, load, absK, free, B, trial, residual)
        scale = np.max(absK@np.abs(B) + np.abs(load) + np.abs(nonlinear.force(B, trial)))
        step = ms._free_solve(system.K + nonlinear.tangent(B, trial), -residual, free)
        value = system.quadratic_energy(B) + nonlinear.energy(B, trial) - float(load@B)
        extension = ms._floor_step(system, nonlinear, load, absK, free, B, trial, value, B, trial, value)
        rows.append(dict(kappa=kappa, floor=floor, relative=float(np.max(np.abs(residual[free]))/scale),
                         update=float(np.max(np.abs(step))/np.max(np.abs(B))), extension=bool(extension),
                         converged=last))
    record_property(f"injection_{case}", json.dumps(rows))
    for row in rows:
        assert row["floor"] > ms._FLOOR, row                       # I1
        assert not row["extension"], row                           # I2


# -- H: the holdout (judging set) ------------------------------------------------------------------

def _slab(ratio, k):
    d = MM*ratio**np.arange(60)
    xs = np.concatenate([np.linspace(0, MM, 9)[:-1], 2*MM - d[d > 0.05e-6], [2*MM]])
    ys = np.linspace(0, MM, 5)
    for _ in range(k):
        xs = np.sort(np.concatenate([xs, (xs[:-1] + xs[1:])/2]))
        ys = np.sort(np.concatenate([ys, (ys[:-1] + ys[1:])/2]))
    return grid(xs, ys, lambda x, y: (x > MM).astype(int), ["air", "iron"])


def _coax_b(a, b, radial, sectors):
    mesh = disk_mesh([a, b], radial, sectors, ["core", "iron"])
    tri = np.asarray(mesh.triangles)
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    on = np.abs(np.hypot(*np.asarray(mesh.nodes).T) - a) <= 1e-12*a
    interface = edges[on[edges[:, 0]] & on[edges[:, 1]]]
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, {**mesh.boundary_edges, "interface": interface},
                mesh.regions, mesh.region_names)


HOLDOUT_SHA = {
    "H1": "3a96eb90895ec664037e6b7ed4f74781ba18355b6df74099f771fd841aee376c",
    "H2": "8de6c44335156e796e7a2074e292813408c47c347b16eb621645ece21fe82fc4",
    "H3": "85fa9d32239b56932d1e7685c7a04c3ee66c6f1272412ef4ba01027426bd0503",
    "H4": "9bb53bfce0715de03d2b996e37d4464766b2a9a7685259938c939d6eb459d7c4",
    "H4c": "8de6c44335156e796e7a2074e292813408c47c347b16eb621645ece21fe82fc4",
}
B_H = 4*MM


def _holdout(case):
    """(solve(order), mesh, references) of a holdout case; the mesh hash is asserted."""
    if case == "H1":
        mesh = _slab(0.6, 2)
        return (lambda order=2: n1_solve(mesh, order)), mesh, (n1_reference()[1],)
    if case in ("H2", "H4", "H4c"):
        mesh = _coax_b(1*MM, B_H, [6, 18] if case == "H4" else [3, 9], 96 if case == "H4" else 48)
        _, energy, linkage = n2_reference(1*MM, B_H)
        return (lambda order=2: n2_solve(mesh, B_H, order, curved=(case == "H2" and order == 2))), mesh, (energy, linkage)
    mesh, kwargs = _solenoid(6, IRON)
    _, energy, linkage = n3_reference()
    return (lambda order=2: n3_solve(mesh, kwargs, order)), mesh, (energy, linkage)


def _errors(values, references):
    return [abs(v - r)/abs(r) for v, r in zip(values, references)]


@pytest.mark.parametrize("case", ["H2"])          # H1, H3, H4 miss: asserted in the misses file
def test_holdout(case, monkeypatch, record_property):
    solve, mesh, references = _holdout(case)
    assert digest(mesh) == HOLDOUT_SHA[case]
    order = 1 if case == "H4" else 2
    _, values = solve(order)
    last = check_f1()                                                                  # H-d
    errors = _errors(values, references)
    if case == "H4":
        coarse_solve, coarse_mesh, _ = _holdout("H4c")
        assert digest(coarse_mesh) == HOLDOUT_SHA["H4c"]
        yardstick = _errors(coarse_solve(1)[1], references)
        bound = [e/2 for e in yardstick]
    else:
        yardstick = _errors(solve(1)[1], references)
        bound = [e/10 for e in yardstick]
    started, measured = different_start(monkeypatch, lambda: solve(order))              # H-c
    items = dict(h_a=last["stop"] == "floor", h_b=all(e <= b for e, b in zip(errors, bound)), h_c=started)
    record_property(f"holdout_{case}", json.dumps(dict(items=items, stop=last, errors=errors, bound=bound,
                                                       different_start=measured)))
    assert all(items.values()), items
