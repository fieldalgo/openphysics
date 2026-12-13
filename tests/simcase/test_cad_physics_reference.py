# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The independent P1 solver of case IV1 (cad_physics_reference.py) against the corpus's closed forms
(cad_physics_oracle.py), on structured box meshes it builds itself: before it is used to check the CAD
route, it must reproduce what P1 holds exactly and meet the corpus's bounds where it does not."""
import math

import numpy as np
import pytest

import cad_physics_reference as R
from cad_physics_oracle import evaluate

K, RHO_C, SIGMA = 10.0, 1e6, 1e5


def box(lx, ly, lz, nx, ny, nz, split=None):
    """A box [0, lx] x [0, ly] x [0, lz] (m) of nx ny nz cubes, each cut into six tetrahedra around its main
    diagonal (conforming). split: a z height where the region index changes (two bodies sharing nodes)."""
    xs, ys, zs = (np.linspace(0, ln, n + 1) for ln, n in ((lx, nx), (ly, ny), (lz, nz)))
    nodes = np.array([(x, y, z) for z in zs for y in ys for x in xs])
    idx = lambda i, j, k: (k * (ny + 1) + j) * (nx + 1) + i  # noqa: E731
    tets, region = [], []
    paths = [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                for path in paths:
                    corner, chain = [i, j, k], [idx(i, j, k)]
                    for axis in path:
                        corner[axis] += 1
                        chain.append(idx(*corner))
                    tets.append(chain)
                    region.append(0 if split is None or (k + 0.5) * lz / nz < split else 1)
    return nodes, np.array(tets), np.array(region)


def face(nodes, tets, axis, value):
    """The boundary triangles on the plane x_axis = value and their nodes."""
    on = np.isclose(nodes[:, axis], value)
    tris = set()
    for t in tets:
        for drop in range(4):
            tri = tuple(sorted(np.delete(t, drop)))
            if all(on[list(tri)]):
                tris.add(tri)
    tris = np.array(sorted(tris))
    return tris, np.where(on)[0]


def test_the_bar_is_exact_on_p1():
    """EJ1: the linear potential, its current and its power, to rounding."""
    nodes, tets, _ = box(0.02, 0.01, 0.005, 8, 4, 2)
    _, left = face(nodes, tets, 0, 0.0)
    _, right = face(nodes, tets, 0, 0.02)
    fixed = {**{i: 0.1 for i in left}, **{i: 0.0 for i in right}}
    phi, reaction, _, power = R.electric(nodes, tets, np.full(len(tets), SIGMA), fixed)
    bar = dict(sigma=SIGMA, L=0.02, A=5e-5, V=0.1)
    assert np.max(np.abs(phi - 0.1 * (1 - nodes[:, 0] / 0.02))) < 1e-12
    assert reaction[left].sum() == pytest.approx(evaluate("bar_current", bar), rel=1e-9)
    assert -reaction[right].sum() == pytest.approx(evaluate("bar_current", bar), rel=1e-9)
    assert power == pytest.approx(evaluate("joule_power", bar), rel=1e-9)


def test_an_insulated_bar_under_current_warms_uniformly():
    """EJ3: backward Euler with consistent capacity gives T0 + q t / (rho c) at every node and step."""
    nodes, tets, _ = box(0.02, 0.01, 0.005, 8, 4, 2)
    _, left = face(nodes, tets, 0, 0.0)
    _, right = face(nodes, tets, 0, 0.02)
    _, _, density, power = R.electric(nodes, tets, np.full(len(tets), SIGMA),
                                      {**{i: 0.1 for i in left}, **{i: 0.0 for i in right}})
    temps, stored, let_in = R.transient(nodes, tets, K, RHO_C, np.full(len(nodes), 300.0), 0.5, 8, source=density)
    for n, t in enumerate(np.arange(9) * 0.5):
        want = evaluate("joule_adiabatic_temperature", dict(sigma=SIGMA, L=0.02, V=0.1, rho_c=RHO_C, T0=300.0, t=t))
        assert np.max(np.abs(temps[n] - want)) < 1e-9 * want
    assert stored[-1] == pytest.approx(power * 4.0, rel=1e-9)
    assert np.allclose(stored - stored[0], let_in, rtol=1e-9, atol=1e-12)


def test_steady_joule_heating_meets_its_parabola_and_balance():
    """EJ2: the heat out through the two terminal faces is the Joule power; the nodes within P1's
    interpolation error of the parabola."""
    h = 0.02 / 16
    nodes, tets, _ = box(0.02, 0.01, 0.005, 16, 4, 2)
    _, left = face(nodes, tets, 0, 0.0)
    _, right = face(nodes, tets, 0, 0.02)
    _, _, density, power = R.electric(nodes, tets, np.full(len(tets), SIGMA),
                                      {**{i: 0.1 for i in left}, **{i: 0.0 for i in right}})
    temp, reaction = R.steady(nodes, tets, K, {i: 300.0 for i in np.r_[left, right]}, source=density)
    assert -reaction.sum() == pytest.approx(power, rel=1e-9)
    p = dict(sigma=SIGMA, L=0.02, A=5e-5, V=0.1, k=K, T0=300.0)
    want = np.array([evaluate("joule_bar_temperature", {**p, "x": x}) for x in nodes[:, 0]])
    q = evaluate("joule_density", p)
    assert np.max(np.abs(temp - want)) <= q * h * h / (8 * K)


def slab_run(nz, dt, end):
    nodes, tets, _ = box(0.02, 0.01, 0.005, 4, 2, nz)
    _, start = face(nodes, tets, 2, 0.0)
    _, end_nodes = face(nodes, tets, 2, 0.005)
    steps = round(end / dt)
    temps, stored, let_in = R.transient(nodes, tets, K, RHO_C, np.full(len(nodes), 300.0), dt, steps,
                                        fixed={i: 400.0 for i in start})
    return temps, stored, let_in, end_nodes


def test_the_slab_keeps_its_balance_and_backward_eulers_order():
    """TH1's slab at h = 0.5 mm, steps 0.0125 / 0.00625 / 0.003125 / 0.0015625 s to 0.5 s: the stored heat
    equal to the heat let in at every step, and the insulated face's order from successive differences
    near 1 (at 0.5 s the steps 0.05 to 0.00625 s are not yet asymptotic: 0.86 there)."""
    values = []
    for dt in (0.0125, 0.00625, 0.003125, 0.0015625):
        temps, stored, let_in, far = slab_run(10, dt, 0.5)
        values.append(temps[-1][far].mean())
        assert np.allclose(stored - stored[0], let_in, rtol=1e-9, atol=1e-9)
    order = math.log2(abs(values[1] - values[2]) / abs(values[2] - values[3]))
    assert 0.9 <= order <= 1.1


def test_the_slabs_space_error_is_of_second_order():
    """At a step of 0.0005 s the insulated face's error against the series at 1.25 and 2.5 s falls about
    fourfold per halving of h (P1), and at 0.5 s too, where the start's step change dominates it."""
    slab = dict(k=K, rho_c=RHO_C, L=5e-3, T0=300.0, T1=400.0, A=2e-4, x=5e-3)
    errors = {0.5: [], 2.5: []}
    for nz in (5, 10, 20):
        temps, _, _, far = slab_run(nz, 0.0005, 2.5)
        for t in errors:
            errors[t].append(abs(temps[round(t / 0.0005)][far].mean() - evaluate("slab_temperature", {**slab, "t": t})))
    for t, e in errors.items():
        assert e[0] > e[1] > e[2], (t, e)
        assert math.log2(e[0] / e[1]) >= 1.5, (t, e)


def test_a_convecting_box_meets_the_lumped_bound():
    """TH2's plate at h = 2.5 mm (structured), every face convecting, tau/100 steps to tau: the volume mean
    within lumped_temperature_bound and the balance at every step."""
    lx, ly, lz = 0.02, 0.01, 0.005
    nodes, tets, _ = box(lx, ly, lz, 8, 4, 2)
    faces = [face(nodes, tets, axis, v)[0] for axis, ln in enumerate((lx, ly, lz)) for v in (0.0, ln)]
    lp = dict(rho_c=RHO_C, V=lx * ly * lz, A=2 * (lx * ly + ly * lz + lx * lz), h_c=10.0, T0=400.0, T_inf=300.0,
              k=K, l=0.01)
    tau = evaluate("lumped_time_constant", lp)
    temps, stored, let_in = R.transient(nodes, tets, K, RHO_C, np.full(len(nodes), 400.0), tau / 100, 100,
                                        convecting=[(f, 10.0, 300.0) for f in faces])
    m = R.capacity(nodes, tets, 1.0)
    mean = float(np.ones(len(nodes)) @ (m @ temps[-1])) / lp["V"]
    want = evaluate("lumped_temperature", {**lp, "t": tau})
    assert abs(mean - want) <= evaluate("lumped_temperature_bound", {**lp, "t": tau, "dt": tau / 100, "margin": 2})
    assert np.allclose(stored - stored[0], let_in, rtol=1e-9, atol=1e-9)


def test_two_conductors_in_series_share_the_contact_potential():
    """EJ5: two stacked bodies of sigma 1e5 and 5e4 sharing their contact nodes: the contact's potential and
    the current, to rounding."""
    nodes, tets, region = box(0.02, 0.01, 0.01, 4, 2, 4, split=0.005)
    _, bottom = face(nodes, tets, 2, 0.0)
    _, top = face(nodes, tets, 2, 0.01)
    sigma = np.where(region == 0, 1e5, 5e4)
    phi, reaction, _, _ = R.electric(nodes, tets, sigma, {**{i: 0.01 for i in bottom}, **{i: 0.0 for i in top}})
    ser = dict(sigma1=1e5, sigma2=5e4, L1=5e-3, L2=5e-3, A=2e-4, V=0.01)
    contact = np.isclose(nodes[:, 2], 0.005)
    assert np.max(np.abs(phi[contact] - evaluate("series_interface_potential", ser))) < 1e-12
    assert reaction[bottom].sum() == pytest.approx(evaluate("series_current", ser), rel=1e-9)


def components(shape, axis, measure, want, start="v10"):
    """The reference's time part (100 steps against 1000, to 0.5 s) and space part (1000 steps against the
    closed form) of an output at one h, with the given start convention."""
    nodes, tets, _ = box(*shape)
    _, held = face(nodes, tets, axis, 0.0)
    out = []
    for n in (100, 1000):
        temps, stored, _ = R.transient(nodes, tets, K, RHO_C, np.full(len(nodes), 300.0), 0.5 / n, n,
                                       fixed={i: 400.0 for i in held}, start=start)
        out.append(measure(nodes, tets, temps, stored))
    return out[0] - out[1], out[1] - want


@pytest.mark.parametrize("key,start", [("TH1c", "t0"), ("TH3c", "t0"), ("TH1d", "v10"), ("TH3d", "v10")])
def test_the_registered_reference_components_are_the_references(key, start):
    """The bounds of TH1c, TH3c (inputs computed with every node at T0 at t_0) and TH1d, TH3d (contract
    version 10's start, the fixed nodes at T1 from t_0): 2 |time part| + 4 |space part| of this reference
    at h 0.25 mm, as registered."""
    import json
    from pathlib import Path
    corpus = json.loads((Path(__file__).parent / "cad_physics_cases.json").read_text(encoding="utf-8"))
    (case,) = [c for c in corpus["cases"] if c["id"] == key]
    (step,) = [s for s in case["steps"] if s["op"] == "converge_space"]
    for out in step["outputs"]:
        if key.startswith("TH1"):
            shape, axis = (0.02, 0.01, 0.005, 4, 2, 20), 2
        else:
            shape, axis = (0.02, 0.01, 0.005, 80, 2, 1), 0
        if out["quantity"] == "temperature_k_on_faces":
            def measure(nodes, tets, temps, stored):
                return temps[-1][np.isclose(nodes[:, 2], 0.005)].mean()
        else:
            def measure(nodes, tets, temps, stored):
                return stored[-1]  # rho c times the integral of (T - T0): stored heat counted from T0
        time_part, space_part = components(shape, axis, measure, out["value"], start)
        c = out["tol"]["reference_components"]
        assert time_part == pytest.approx(c["time"], rel=2e-3, abs=2e-6)
        assert space_part == pytest.approx(c["space"], rel=2e-3, abs=2e-6)
        assert out["tol"]["abs"] == pytest.approx(2 * abs(c["time"]) + 4 * abs(c["space"]), rel=1e-12)

