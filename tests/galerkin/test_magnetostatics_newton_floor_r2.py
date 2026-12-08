# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Magnetostatics Newton near the rounding floor, second registration (R2).

R2 changes one thing: an iterate the 1e-10 criteria accept above the rounding floor is followed by at
most 3 more Newton iterates, and the first one within the floor is returned; if none is, the accepted
iterate is returned as before. Judged on the H5 meshes (registered hashes asserted):

- H5-a: the solve stops by the floor path.
- H5-b: P2 error <= P1 error on the same mesh / 10 (H5a, H5b, H5d); P1 error <= H5cy's / 2 (H5c).
- H5-c: the 0.5 x linear start agrees within 1e-9 max|A| and 1e-11 in energy and linkage; a failure
  is labelled "not reachable at this mesh's floor" when W >= 0.5e-11 and H5-c' passes.
- H5-c': W = the largest relative change of energy and linkage over two more full Newton steps from
  either start's returned iterate; W <= 1e-10 and the two starts differ by <= 4 W + 1e-15.
- H5-d: F1 at the floor stop.
- I4 (ii): a 10 x (4 W + 1e-15) offset fails the H5-c' comparison.
Reported: I4 (i) R1 against R2 iterates on H1 and H4; I4 (iii) the H5b iterate the 1e-10 criteria
accepted. I3: started from an injected iterate, a floor stop returns an iterate within the floor
that is not the start; otherwise the iterate the 1e-10 criteria accepted.

H5d misses H5-b (a straight-edged coax: P2 is bound by the polygon's geometry error); it is asserted
as registered in ``test_magnetostatics_newton_floor_r2_misses.py``, kept out of the batch.
"""
import json

import numpy as np
import pytest

from galerkin import magnetostatics as ms
import test_magnetostatics_newton_floor as r1
import test_magnetostatics_p2_nonlinear as gates
from test_magnetostatics_nonlinear_solver import IRON, LIGHT, _graded_slab, _solenoid, field_at

MM = 1e-3
EPS = np.finfo(float).eps

HOLDOUT_R2_SHA = {
    "H5a": "59c5a0edc9f74d4d40fc594427d67615a40cd37094fa4c0c95f0fd307003522e",
    "H5b": "053498abdec99a7c5af14be5fcea7efa42feb98fb0814a1bcdfe7d08c160c63f",
    "H5c": "9e5010916b56db489c0a78279308d1c868b610465bf8a02acf93e41f69b640b6",
    "H5cy": "e6e0dd3bef7c6611d3e5f79f67c0c1a7e788a77113736237d8bc472c9ecb4eb2",
    "H5d": "54a1f9e01a25662020feaacc076b3824a6df78bad0a70f5ed95ec4f99095b10c",
}


def case_r2(name):
    """(mesh, arguments of _operating_point without mesh and order, conductor or None, references, order)."""
    if name == "H5a":
        J, energy = r1.n1_reference()
        args = ({"air": 1.0}, None, J, {"left": 0.0}, None, "cartesian", {"iron": IRON})
        return r1._slab(0.75, 1), args, None, (energy,), 2, None
    if name in ("H5b", "H5d"):
        b = 2.5*MM if name == "H5b" else 3.5*MM
        current, energy, linkage = r1.n2_reference(1*MM, b)
        mesh = r1._coax_b(1*MM, b, [2, 6] if name == "H5b" else [4, 10], 40 if name == "H5b" else 56)
        args = ({"core": 1.0}, {"core": ("core", current)}, None, {"outer": 0.0}, None, "cartesian", {"iron": IRON})
        curved = {"outer": ((0.0, 0.0), b), "interface": ((0.0, 0.0), 1*MM)} if name == "H5b" else None
        return mesh, args, "core", (energy, linkage), 2, curved
    current, energy, linkage = r1.n3_reference()
    mesh, kwargs = _solenoid(5 if name == "H5c" else 3, IRON)
    args = (kwargs["relative_permeability"], {"coil": ("coil", current)}, None, None, None, "axisymmetric",
            kwargs["magnetic_material"])
    return mesh, args, "coil", (energy, linkage), 1, None


def solve_point(mesh, args, order, curved, start_factor=None, continue_limit=None):
    """(point, how _newton stopped, the assembled load) of one solve; optional start and continuation."""
    mp, seen = pytest.MonkeyPatch(), {}
    if continue_limit is not None:
        mp.setattr(ms, "_FLOOR_CONTINUE", continue_limit)
    original = ms._newton

    def wrapped(system, nonlinear, load, iteration_limit, record, start=None):
        seen["load"] = load
        if start_factor is not None:
            start = start_factor*system.solve(load)
        return original(system, nonlinear, load, iteration_limit, record, start)

    mp.setattr(ms, "_newton", wrapped)
    try:
        point = ms._operating_point(mesh, *args, 50, element_order=order, curved_edges=curved)
        last = dict(wrapped.last)                   # _newton records on the name it is called under
    finally:
        mp.undo()
    return point, last, seen["load"]


def quantities(point, A, conductor):
    system, nonlinear = point.system, point.nonlinear
    energy = system.quadratic_energy(A) + nonlinear.energy(A, nonlinear.material(A))
    return [energy] + ([float(point.unit_loads[conductor]@A)] if conductor else [])


def wander(point, load, conductor, steps=2):
    """Largest relative change of the quantities over `steps` pure full Newton steps from point.A."""
    system, nonlinear = point.system, point.nonlinear
    A = point.A.copy()
    free = np.setdiff1d(np.arange(len(A)), system.fixed)
    previous, largest = quantities(point, A, conductor), 0.0
    for _ in range(steps):
        state = nonlinear.material(A)
        residual = system.K@A + nonlinear.force(A, state) - load
        A = A + ms._free_solve(system.K + nonlinear.tangent(A, state), -residual, free)
        now = quantities(point, A, conductor)
        largest = max([largest] + [abs(b - a)/abs(a) for a, b in zip(previous, now)])
        previous = now
    return largest


def errors(values, references):
    return [abs(v - r)/abs(r) for v, r in zip(values, references)]


@pytest.mark.parametrize("name", ["H5a", "H5b", "H5c"])     # H5d misses: test_magnetostatics_newton_floor_r2_misses.py
def test_h5(name, record_property):
    mesh, args, conductor, references, order, curved = case_r2(name)
    assert r1.digest(mesh) == HOLDOUT_R2_SHA[name]
    default, last, load = solve_point(mesh, args, order, curved)
    f1 = last["stop"] != "floor" or (last["relative"] <= ms.NEWTON_TOLERANCE
                                     and last["relative"] <= ms._FLOOR*EPS*last["scale_ratio"]*(1 + 1e-12))
    values = quantities(default, default.A, conductor)
    error = errors(values, references)
    if name == "H5c":
        ymesh, yargs, _, _, yorder, _ = case_r2("H5cy")
        assert r1.digest(ymesh) == HOLDOUT_R2_SHA["H5cy"]
        yard = solve_point(ymesh, yargs, yorder, None)[0]
        bound = [e/2 for e in errors(quantities(yard, yard.A, conductor), references)]
    else:
        yard = solve_point(mesh, args, 1, None)[0]
        bound = [e/10 for e in errors(quantities(yard, yard.A, conductor), references)]
    half, half_last, _ = solve_point(mesh, args, order, curved, start_factor=0.5)
    half_values = quantities(half, half.A, conductor)
    dA = float(np.max(np.abs(half.A - default.A))/np.max(np.abs(default.A)))
    dq = [abs(b - a)/abs(a) for a, b in zip(values, half_values)]
    W = max(wander(default, load, conductor), wander(half, load, conductor))
    allowed = 4*W + 1e-15
    c_prime = W <= 1e-10 and all(d <= allowed for d in dq)
    c_plain = dA <= 1e-9 and all(d <= 1e-11 for d in dq)
    label = None if c_plain else ("not reachable at this mesh's floor" if (W >= 0.5e-11 and c_prime) else "miss")
    offset = [v*(1 + 10*allowed) for v in values]
    i4_ii = all(abs(o - v)/abs(v) > allowed for o, v in zip(offset, values))
    items = dict(h5_a=last["stop"] == "floor", h5_b=all(e <= b for e, b in zip(error, bound)),
                 h5_c=c_plain or label != "miss", h5_c_prime=c_prime, h5_d=f1, i4_ii=i4_ii)
    report = dict(items=items, h5_c_label=label, stop=last, half_stop=half_last, errors=error, bound=bound,
                  dA=dA, dq=dq, W=W, allowed=allowed)
    if name == "H5b":                                                             # I4 (iii), reported
        accepted, accepted_last, _ = solve_point(mesh, args, order, curved, continue_limit=0)
        aq = quantities(accepted, accepted.A, conductor)
        ad = [abs(b - a)/abs(a) for a, b in zip(values, aq)]
        report["i4_iii"] = dict(stop=accepted_last, dq=ad, passes_c_prime=all(d <= allowed for d in ad))
    record_property(f"r2_{name}", json.dumps(report, default=lambda o: o.item()))   # numpy scalars
    assert all(items.values()), report


@pytest.mark.parametrize("name", ["H1", "H4"])
def test_i4_i_r1_against_r2(name, record_property):
    """Reported: the R1 returned iterate (no continuation) against R2's by the H5-c' formula."""
    solve, mesh, references = r1._holdout(name)
    order = 1 if name == "H4" else 2
    mp = pytest.MonkeyPatch()
    rows = {}
    for label, limit in (("r2", None), ("r1", 0)):
        if limit is not None:
            mp.setattr(ms, "_FLOOR_CONTINUE", limit)
        try:
            _, values = solve(order)
            rows[label] = dict(values=list(values), stop=dict(ms._newton.last))
        finally:
            mp.undo()
    dq = [abs(b - a)/abs(a) for a, b in zip(rows["r2"]["values"], rows["r1"]["values"])]
    record_property(f"i4_i_{name}", json.dumps(dict(rows=rows, dq=dq)))


INJECTION_R2 = ["p2_n1_k3", "p2_n2_k2_curved", "p1_n1_k2"]


@pytest.mark.parametrize("case", INJECTION_R2 + ["H2", "H5b"])
def test_i3_injected_start(case, monkeypatch, record_property):
    if case in r1.INJECTION:
        build = r1.INJECTION[case]
    elif case == "H2":
        solve = r1._holdout("H2")[0]
        build = lambda: solve(2)                                                  # noqa: E731
    else:
        mesh, args, _, _, order, curved = case_r2("H5b")
        build = lambda: ms._operating_point(mesh, *args, 50, element_order=order, curved_edges=curved)  # noqa: E731
    monkeypatch.undo()
    captured = r1.Captured(monkeypatch)
    build()
    system, nonlinear, load, A, state, _ = captured.calls[-1]
    monkeypatch.undo()
    free = np.setdiff1d(np.arange(len(A)), system.fixed)
    absK = abs(system.K)
    s = absK@np.abs(A) + nonlinear.force_scale(A, state) + np.abs(load)
    sigma = np.random.default_rng(0).choice([-1.0, 1.0], size=len(free))
    record = lambda *values: values                                                       # noqa: E731
    rows, ok = [], True
    for kappa in (10, 100):
        rhs = np.zeros(len(A))
        rhs[free] = kappa*EPS*s[free]*sigma
        start = A + ms._free_solve(system.K + nonlinear.tangent(A, state), rhs, free)
        B, _, Bstate = ms._newton(system, nonlinear, load, 50, record, start)
        last = dict(ms._newton.last)
        residual = system.K@B + nonlinear.force(B, Bstate) - load
        floor = ms._floor_ratio(system, nonlinear, load, absK, free, B, Bstate, residual)[0]
        if last["stop"] == "floor":
            good = floor <= ms._FLOOR and not np.array_equal(B, start)
        else:
            monkeypatch.setattr(ms, "_FLOOR_CONTINUE", 0)
            C = ms._newton(system, nonlinear, load, 50, record, start)[0]
            monkeypatch.undo()
            good = np.array_equal(B, C) and not last["floor_reached"]
        rows.append(dict(kappa=kappa, stop=last, floor=floor, good=bool(good)))
        ok = ok and good
    record_property(f"i3_{case}", json.dumps(rows))
    assert ok, rows
