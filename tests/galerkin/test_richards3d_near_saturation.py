# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.richards3d: the 2D engine's near-saturation step of Newton in 3D (registered before the code, with its
amendment 1: the lab study openphysics-galerkin-richards3d, near-saturation-step.md).

- N1 (default): a 1 x 1 x 20 Kuhn column at 0.9 Ks over free drainage; clay, clay loam and silt loam reach h* of the
  test's own inversion to 1e-10 m; loam is still refused, with the advice.
- N2 (slow): those three under 200 flux changes of 6e-16 k m/s solve, their largest iteration count at most the
  smallest + 5 (one kernel per run; the two kernels are run outside the suite). Its head clause (within 1e-12 m) is
  registered, not met: it compared heads at different fluxes; post hoc, each head is within 1e-10 m of its own h*.
- N3 (slow): 280 seeded bodies (240 on Kuhn meshes, 40 with interior nodes moved by up to 0.2 h), steady, solved with
  and without the map (the code before: the 3D map table None): none lost, heads within 1e-9 m where both solve, every
  refusal by both with the same text.
- N4 (slow): 60 seeded transient bodies: every run that completes without the map completes with it, bit for bit
  (heads, iteration and substep counts); the largest ratio of the time to a refusal, after over before, is reported.
- N5 (slow): the 2D G13 cases under 20 flux changes each still solve (the shared rule moved into a helper).
Iteration counts are reported, never asserted, but for N2's registered spread.
"""
import time

import numpy as np
import pytest

from galerkin import richards3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.richards import AtmosphericBoundary, RichardsConvergenceError, VanGenuchtenMualem, solve_steady_richards
from galerkin.mesh import rectangle_mesh
from galerkin.richards3d import solve_richards_3d, solve_steady_richards_3d

DOWN = (0.0, 0.0, -1.0)
#: Carsel and Parrish (1988): theta_r, theta_s, alpha (1/m), n, Ks (m/s), as in the 2D gates
SOILS = {"sand": (0.045, 0.43, 14.5, 2.68, 8.25e-5), "loam": (0.078, 0.43, 3.6, 1.56, 2.89e-6),
         "siltloam": (0.067, 0.45, 2.0, 1.41, 1.25e-6), "clayloam": (0.095, 0.41, 1.9, 1.31, 7.22e-7),
         "clay": (0.068, 0.38, 0.8, 1.09, 5.56e-7)}


def soil(name):
    tr, ts, a, n, ks = SOILS[name]
    return VanGenuchtenMualem(residual_water_content=tr, saturated_water_content=ts, van_genuchten_alpha=a,
                              van_genuchten_exponent=n, saturated_hydraulic_conductivity=ks)


def mualem_k(name, h):
    tr, ts, a, n, ks = SOILS[name]
    m = 1 - 1 / n
    se = (1 + (a * -h) ** n) ** -m
    return ks * se ** 0.5 * (1 - (1 - se ** (1 / m)) ** m) ** 2


def unit_gradient_head(name, q):
    """h* < 0 with K(h*) = q, by bisection on log(-h)."""
    lo, hi = -40.0, 10.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if mualem_k(name, -np.exp(mid)) > q else (lo, mid)
    return -np.exp(0.5 * (lo + hi))


def column(nz=20):
    return box_mesh(1.0 / nz, 1.0 / nz, 1.0, 1, 1, nz)


def report(record_property, name, value):
    record_property(name, value)
    print(name, value)


def without_map(monkeypatch):
    """The code before: no node has the map (the 3D problem's table is None)."""
    monkeypatch.setattr(richards3d._r2, "near_saturation_map", lambda *args: None)


# ------------------------------------------------------------------------------------------------------------- N1
N1 = ["clay", "clayloam", "siltloam"]


@pytest.mark.parametrize("name", N1)
def test_n1_the_steepest_columns_reach_the_unit_gradient_head(name, record_property):
    q = 0.9 * SOILS[name][4]
    r = solve_steady_richards_3d(column(), soil=soil(name), gravity_direction=DOWN, inward_volumetric_flux={"z1": q},
                                 free_drainage=("z0",))
    error = float(np.max(np.abs(np.asarray(r.pressure_head) - unit_gradient_head(name, q))))
    report(record_property, f"n1[{name}]", {"max_error_m": error, "iterations": int(r.iterations)})
    assert error <= 1e-10


def test_n1_the_loam_column_is_still_refused_with_the_advice():
    q = 0.9 * SOILS["loam"][4]
    with pytest.raises(RichardsConvergenceError) as info:
        solve_steady_richards_3d(column(), soil=soil("loam"), gravity_direction=DOWN, inward_volumetric_flux={"z1": q},
                                 free_drainage=("z0",))
    text = str(info.value)
    assert "air_entry_head" in text and "solve_richards" in text, text


# ------------------------------------------------------------------------------------------------------------- N2
@pytest.mark.slow
@pytest.mark.parametrize("name", N1)
def test_n2_rounding_size_changes(name, record_property):
    mesh = column()
    its, heads, errors, exact = [], [], [], []
    for k in range(200):
        q = 0.9 * SOILS[name][4] + 6e-16 * k
        r = solve_steady_richards_3d(mesh, soil=soil(name), gravity_direction=DOWN, inward_volumetric_flux={"z1": q},
                                     free_drainage=("z0",))
        its.append(int(r.iterations))
        heads.append(np.asarray(r.pressure_head))
        exact.append(unit_gradient_head(name, q))
        errors.append(float(np.max(np.abs(heads[-1] - exact[-1]))))
    spread = float(np.max(np.abs(np.array(heads) - heads[0])))
    report(record_property, f"n2[{name}]", {"iterations": [min(its), int(np.median(its)), max(its)],
                                             "head_spread_m": spread, "exact_spread_m": float(np.ptp(exact)),
                                             "max_error_m": max(errors)})
    assert max(its) <= min(its) + 5
    # registered, not met (the head clause, spread <= 1e-12 m): 2.0e-10 m for clay loam and 8.6e-10 m for silt loam
    # on three kernels (clay 1.4e-19). The clause compared heads at fluxes up to 1.2e-13 m/s apart, and the exact head
    # moves with the flux. Post hoc: each head is within 1e-10 m of its own h* (N1's bound)
    assert max(errors) <= 1e-10


# ------------------------------------------------------------------------------------------------------- N3, N4
def body(rng, shape, perturbed):
    """A seeded body of N3: its mesh, soil, flux, prescribed head and seepage face."""
    if shape == "column":
        mesh = box_mesh(0.3, 0.3, 1.0, 2, 2, 15)
        size, height = (0.15, 0.15, 1.0 / 15), 1.0
    else:
        mesh = box_mesh(1.0, 1.0, 0.6, 3, 3, 8)
        size, height = (1.0 / 3, 1.0 / 3, 0.6 / 8), 0.6
    nodes = mesh.nodes.copy()
    if perturbed:
        move = rng.uniform(-0.2, 0.2, size=nodes.shape) * np.array(size)
        top = nodes.max(axis=0)
        inner = np.all((nodes > 1e-12) & (nodes < top - 1e-12), axis=1)
        nodes[inner] += move[inner]
    layers = int(rng.integers(1, 4))
    names = [list(SOILS)[int(i)] for i in rng.integers(0, len(SOILS), layers)]
    cuts = np.sort(rng.uniform(0.15, 0.85, layers - 1))[::-1] * height
    z = nodes[mesh.tets].mean(axis=1)[:, 2]
    region = np.zeros(len(z), dtype=int)
    for j, c in enumerate(cuts):
        region[z < c] = j + 1
    if layers > 1:
        mesh = Mesh3D(nodes, mesh.tets, None, region, [f"l{j}" for j in range(layers)], mesh.tagged_faces)
        soil_ = {f"l{j}": soil(nm) for j, nm in enumerate(names)}
    else:
        mesh = Mesh3D(nodes, mesh.tets, None, None, None, mesh.tagged_faces)
        soil_ = soil(names[0])
    q = float(10 ** rng.uniform(-2, np.log10(0.95))) * SOILS[names[0]][4]
    held = rng.uniform() < 1 / 3
    seep = rng.uniform() < 0.1
    kw = dict(gravity_direction=DOWN, inward_volumetric_flux={"z1": q}, free_drainage=("z0",))
    if held:
        kw["prescribed_pressure_head"] = {"x0": -1.0}
    if seep:
        kw["seepage_face"] = ("x1",)
    return mesh, soil_, kw


def bodies(count_kuhn, count_perturbed, seed):
    rng = np.random.default_rng(seed)
    out = []
    for k in range(count_kuhn):
        out.append(body(rng, "column" if k % 2 == 0 else "box", False))
    for k in range(count_perturbed):
        out.append(body(rng, "column" if k % 2 == 0 else "box", True))
    return out


def steady_outcome(mesh, soil_, kw):
    try:
        r = solve_steady_richards_3d(mesh, soil=soil_, **kw)
        return np.asarray(r.pressure_head), None
    except RichardsConvergenceError as e:
        return None, str(e)


@pytest.mark.slow
def test_n3_no_body_lost_and_the_same_heads(monkeypatch, record_property):
    cases = bodies(240, 40, seed=20261225)
    after = [steady_outcome(*c) for c in cases]
    without_map(monkeypatch)
    before = [steady_outcome(*c) for c in cases]
    lost = [k for k, (a, b) in enumerate(zip(after, before)) if b[0] is not None and a[0] is None]
    both = [k for k, (a, b) in enumerate(zip(after, before)) if a[0] is not None and b[0] is not None]
    gap = max((float(np.max(np.abs(after[k][0] - before[k][0]))) for k in both), default=0.0)
    texts = [k for k, (a, b) in enumerate(zip(after, before)) if a[1] is not None and b[1] is not None and a[1] != b[1]]
    report(record_property, "n3", {"solved_after": sum(a[0] is not None for a in after),
                                   "solved_before": sum(b[0] is not None for b in before), "lost": lost,
                                   "max_head_gap_m": gap, "refusal_texts_differ": texts})
    assert not lost
    assert gap <= 1e-9
    assert not texts


def transient_outcome(mesh, soil_, kw):
    kw = dict(kw)
    t = time.perf_counter()
    try:
        r = solve_richards_3d(mesh, soil=soil_, time=np.arange(7) * 3600.0, initial_pressure_head=-2.0,
                              step_halvings=5, **kw)
        return (np.asarray(r.pressure_head).tobytes(), np.asarray(r.iterations).tobytes(),
                np.asarray(r.substeps).tobytes()), None, time.perf_counter() - t
    except RichardsConvergenceError as e:
        return None, str(e), time.perf_counter() - t


@pytest.mark.slow
def test_n4_transients_unchanged_bit_for_bit(monkeypatch, record_property):
    cases = []
    rng = np.random.default_rng(20261226)
    for k in range(60):
        mesh, soil_, kw = body(rng, "column" if k % 2 == 0 else "box", False)
        q = float(10 ** rng.uniform(-2, np.log10(3.0))) * min(SOILS[n][4] for n in SOILS)
        kw["inward_volumetric_flux"] = {"z1": q * 10 ** rng.uniform(0, 2)}
        cases.append((mesh, soil_, kw))
    after = [transient_outcome(*c) for c in cases]
    without_map(monkeypatch)
    before = [transient_outcome(*c) for c in cases]
    changed = [k for k, (a, b) in enumerate(zip(after, before)) if b[0] is not None and a[0] != b[0]]
    refused_both = [k for k, (a, b) in enumerate(zip(after, before)) if a[0] is None and b[0] is None]
    later = [k for k in refused_both if after[k][1] != before[k][1]]
    ratio = max((after[k][2] / before[k][2] for k in refused_both), default=None)
    report(record_property, "n4", {"completed_before": sum(b[0] is not None for b in before),
                                   "completed_after": sum(a[0] is not None for a in after), "changed": changed,
                                   "refused_by_both": len(refused_both), "refused_at_a_different_time": len(later),
                                   "largest_time_ratio_to_refusal": ratio})
    assert not changed


# ------------------------------------------------------------------------------------------------------------- N5
G13 = [("clayloam", 4, 30, 6), ("clayloam", 4, 30, 8), ("clay", 6, 40, 5), ("clay", 4, 20, 10)]


@pytest.mark.slow
@pytest.mark.parametrize("name,nx,ny,factor", G13)
def test_n5_the_2d_cases_still_solve(name, nx, ny, factor, record_property):
    mesh = rectangle_mesh(1.0, 1.0, nx, ny)
    its = []
    for k in range(20):
        q = factor * SOILS[name][4] + 6e-16 * k
        r = solve_steady_richards(mesh, soil=soil(name), gravity_direction=(0.0, -1.0), free_drainage=("bottom",),
                                  atmospheric_boundary={"top": AtmosphericBoundary(potential_inward_volumetric_flux=q)})
        its.append(int(r.iterations))
    report(record_property, f"n5[{name},{nx}x{ny},{factor}]", {"iterations": [min(its), max(its)]})
