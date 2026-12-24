# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D Navier-Stokes with solver="gmres" and velocity_block="two_level": the gates registered before the code
(docs/packages/galerkin/navier_stokes3d.md, Velocity block). CI rows only: VB1, VB5, VB6, VB8, VB10, VB11 and the
refusals. The heavy rows (VB2-VB4, VB7) run in studies/navier_stokes3d_velocity_block_gates.py, not here.

- VB1 the six G1 cases: two_level against the direct solve and against the single V-cycle, final normalized
  residual <= 1e-10, velocity and pressure max differences <= 1e-7 of their scales (the G1 bound).
- VB5 the exact plane Poiseuille flow in 2 x 1 x 1/a with (8, 8, 8) cells: a = 1 and 4 converge, velocity and
  pressure errors <= 1e-7; a = 16 converges to the same bound or raises the stretched-cell convergence error.
- VB6 an iteration cap of 10: the convergence error with its history, no fallback.
- VB8 the manufactured case, n = 8, rho = 20, nodes and tetrahedra permuted (fixed seed): velocity and pressure equal
  to the unpermuted run within 1e-7 of their scales (asserted). The clause "mean GMRES iterations within 2 of each
  other" is registered, not met (31.5 against 36.8), reported, not asserted.
- VB10 the transient K and TB cases against the direct solve: T1's bounds.
- VB11 the coarse correction removed (smoothing only), M n = 4 -> 8: the mean-iteration ratio exceeds VB2's 1.5.
- The stall advice (post hoc): after a two-level stall it names velocity_block=None beside solver="direct"; with
  rho = 0 it advises neither a Reynolds-number continuation nor a smaller time step.
No test compares an iteration count exactly. VB1 (six cases), VB5 at a = 16, VB8, VB10 and VB11 are marked slow
(each over 20 s on one thread); the default run holds a light VB1 (M n = 4), VB5 at a = 1 and 4, VB6 and the refusals.
"""
import numpy as np
import pytest

import test_navier_stokes3d as t
import test_navier_stokes3d_krylov as k
import test_transient_navier_stokes3d_gmres as tg
from galerkin import _navier_stokes3d_krylov as kr
from galerkin import navier_stokes3d as ns3d
from galerkin import transient_navier_stokes3d as tns
from galerkin.mesh3d import Mesh3D
from galerkin.navier_stokes import NavierStokesConvergenceError
from galerkin.navier_stokes3d import solve_navier_stokes_3d
from galerkin.transient_navier_stokes3d import solve_transient_navier_stokes_3d

pytest.importorskip("pyamg")

TWO = dict(solver="gmres", velocity_block="two_level")


def _rel(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b)))/np.max(np.abs(np.asarray(b))))


def test_vb1_light_two_level_matches_direct():
    # The fast part of VB1 (the full six cases run in the slow test below): M n = 4 against the direct solve.
    two, direct = t.solve_m(4, 20.0, **TWO)[0], t.solve_m(4, 20.0)[0]
    assert two.newton_residuals[-1] <= 1e-10
    assert _rel(two.velocity, direct.velocity) <= 1e-7 and _rel(two.pressure, direct.pressure) <= 1e-7


@pytest.mark.slow
def test_vb1_two_level_matches_direct_and_the_v_cycle(record_property):
    two, vcycle = k._cases(**TWO), k._cases(solver="gmres")
    out = {}
    for name, (gm, direct) in two.items():
        out[name] = {"velocity_direct": _rel(gm.velocity, direct.velocity),
                     "pressure_direct": _rel(gm.pressure, direct.pressure),
                     "velocity_vcycle": _rel(gm.velocity, vcycle[name][0].velocity),
                     "pressure_vcycle": _rel(gm.pressure, vcycle[name][0].pressure),
                     "final_residual": gm.newton_residuals[-1] if gm.newton_residuals else 0.0}
    record_property("vb1", out)
    assert all(v["final_residual"] <= 1e-10 for v in out.values()), out
    assert all(max(v[key] for key in v if key != "final_residual") <= 1e-7 for v in out.values()), out


@pytest.mark.parametrize("aspect", [1, 4, pytest.param(16, marks=pytest.mark.slow)])
def test_vb5_stretched_cells(aspect, record_property):
    mesh, kwargs = k._plane_poiseuille(aspect)
    try:
        result = solve_navier_stokes_3d(mesh, **kwargs, **TWO)
    except NavierStokesConvergenceError as exc:
        record_property(f"vb5_a{aspect}", str(exc))
        assert aspect == 16 and "times its shortest (above 4)" in str(exc)
        return
    nodes = result.mesh.nodes
    exact = nodes[:, 1]*(1 - nodes[:, 1])/(2*0.05)
    velocity = float(np.max(np.abs(result.velocity - np.column_stack([exact, 0*exact, 0*exact])))/(1/(8*0.05)))
    pressure = float(np.max(np.abs(result.pressure - (2.0 - result.mesh.linear_mesh.nodes[:, 0])))/2.0)
    record_property(f"vb5_a{aspect}", {"velocity": velocity, "pressure": pressure,
                                       "start_iterations": ns3d.LAST["gmres_start_iterations"]})
    assert velocity <= 1e-7 and pressure <= 1e-7


def test_vb6_iteration_cap_raises_with_history(monkeypatch):
    monkeypatch.setitem(kr.INJECT, "max_iterations", 10)
    with pytest.raises(NavierStokesConvergenceError, match="iterative linear solve did not converge") as info:
        t.solve_m(4, 20.0, **TWO)
    assert isinstance(info.value.history, tuple)


def _stall_message(monkeypatch, solve):
    monkeypatch.setitem(kr.INJECT, "max_iterations", 10)
    with pytest.raises((NavierStokesConvergenceError, tns.TransientNavierStokes3DConvergenceError)) as info:
        solve()
    return str(info.value)


def test_a_two_level_stall_names_the_v_cycle(monkeypatch):
    # Above a cell Reynolds number of about 12.5 the single V-cycle held up better (the duct rows of the docs page),
    # so a two-level stall names velocity_block=None beside the direct solve, and the inertia remedy of each solver.
    steady = _stall_message(monkeypatch, lambda: t.solve_m(4, 20.0, **TWO))
    assert 'solver="direct"' in steady and "velocity_block=None" in steady
    assert "raise the Reynolds number gradually" in steady
    mesh, kwargs = tg.CASES["K n4 6 x 0.05"]()
    transient = _stall_message(monkeypatch, lambda: solve_transient_navier_stokes_3d(mesh, **kwargs, **TWO))
    assert 'solver="direct"' in transient and "velocity_block=None" in transient and "smaller time step" in transient
    vcycle = _stall_message(monkeypatch, lambda: t.solve_m(4, 20.0, solver="gmres"))
    assert "velocity_block" not in vcycle and "raise the Reynolds number gradually" in vcycle


@pytest.mark.parametrize("kwargs", [dict(solver="gmres"), TWO], ids=["vcycle", "two_level"])
def test_a_stokes_stall_gives_no_reynolds_advice(monkeypatch, kwargs):
    # rho = 0 (Stokes flow): there is no Reynolds number to raise and no inertia for a time step to tame.
    message = _stall_message(monkeypatch, lambda: t.solve_m(4, 0.0, **kwargs))
    assert 'solver="direct"' in message and "Reynolds" not in message
    mesh, tkwargs = tg.CASES["K n4 6 x 0.05"]()
    message = _stall_message(monkeypatch, lambda: solve_transient_navier_stokes_3d(
        mesh, **dict(tkwargs, mass_density=0.0), **kwargs))
    assert 'solver="direct"' in message and "smaller time step" not in message


@pytest.mark.parametrize("rho", [0.0, 20.0])
def test_the_no_convergence_message_names_a_reynolds_continuation_only_with_inertia(monkeypatch, rho):
    for name, value in (("_TOLERANCE", 0.0), ("_PICARD_STEPS", 0), ("_NEWTON_STEPS", 0)):
        monkeypatch.setattr(ns3d, name, value)
    with pytest.raises(NavierStokesConvergenceError, match="no convergence") as info:
        t.solve_m(2, rho)
    assert ("Reynolds" in str(info.value)) == (rho > 0)


def _permuted(mesh, seed=20261223):
    rng = np.random.default_rng(seed)
    perm = rng.permutation(mesh.num_nodes)                         # old node i -> new node perm[i]
    nodes = np.empty_like(mesh.nodes)
    nodes[perm] = mesh.nodes
    order = rng.permutation(mesh.num_tets)
    tets = perm[mesh.tets][order]
    faces = {tag: perm[np.asarray(f)] for tag, f in mesh.tagged_faces.items()}
    regions = None if mesh.regions is None else np.asarray(mesh.regions)[order]
    return Mesh3D(nodes, tets, regions=regions, region_names=mesh.region_names, tagged_faces=faces)


def _by_position(result):
    nodes = np.asarray(result.mesh.nodes)
    vertices = np.asarray(result.mesh.linear_mesh.nodes)
    v_order = np.lexsort(np.round(nodes, 12).T[::-1])
    p_order = np.lexsort(np.round(vertices, 12).T[::-1])
    return np.asarray(result.velocity)[v_order], np.asarray(result.pressure)[p_order]


@pytest.mark.slow
def test_vb8_results_do_not_depend_on_the_numbering(record_property):
    velocity, _, _, force, traction = t.manufactured_ns(20.0)
    kwargs = dict(mass_density=20.0, dynamic_viscosity=1.0,
                  prescribed_velocity={tag: velocity for tag in t.cases.MANUFACTURED_WALLS},
                  traction={"z1": traction}, body_force_density=force, **TWO)
    mesh = t.cases.cube(8)
    plain = solve_navier_stokes_3d(mesh, **kwargs)
    plain_counts = list(ns3d.LAST["gmres_iterations"])
    shuffled = solve_navier_stokes_3d(_permuted(mesh), **kwargs)
    shuffled_counts = list(ns3d.LAST["gmres_iterations"])
    (u0, p0), (u1, p1) = _by_position(plain), _by_position(shuffled)
    row = {"velocity": _rel(u1, u0), "pressure": _rel(p1, p0), "mean_iterations": (float(np.mean(plain_counts)),
                                                                                  float(np.mean(shuffled_counts)))}
    record_property("vb8", row)
    assert row["velocity"] <= 1e-7 and row["pressure"] <= 1e-7, row
    # The registered iteration clause (within 2) was not met on the first run (31.5 against 36.8) and is met on the
    # current code (35.25 against 35.5); the aggregation and the Gauss-Seidel sweeps follow the numbering, so the
    # clause is recorded in the docs, not asserted here.


@pytest.mark.slow
@pytest.mark.parametrize("name", ["K n4 6 x 0.05", "TB n4 8 x T/8"])
def test_vb10_transient_against_direct(name, record_property):
    mesh, kwargs = tg.CASES[name]()
    direct = solve_transient_navier_stokes_3d(mesh, **kwargs)
    two = solve_transient_navier_stokes_3d(mesh, **kwargs, **TWO)
    two_counts = list(tns.LAST["gmres_iterations"])
    solve_transient_navier_stokes_3d(mesh, solver="gmres", **kwargs)
    vcycle_counts = list(tns.LAST["gmres_iterations"])
    wall = max(_rel(two.wall_force[tag], direct.wall_force[tag]) for tag in direct.wall_force)
    row = {"velocity": _rel(two.velocity, direct.velocity), "pressure": _rel(two.pressure, direct.pressure),
           "wall_force": wall, "mean_iterations": (float(np.mean(two_counts)), float(np.mean(vcycle_counts)))}
    record_property(f"vb10_{name}", row)
    assert max(two.newton_residuals) <= 1e-10, two.newton_residuals
    assert row["velocity"] <= 1e-8 and row["pressure"] <= 1e-8 and row["wall_force"] <= 1e-8, row
    assert row["mean_iterations"][0] <= row["mean_iterations"][1], row


@pytest.mark.slow
def test_vb11_without_the_coarse_correction_the_growth_gate_breaks(monkeypatch, record_property):
    monkeypatch.setitem(kr.INJECT, "coarse", False)
    means = []
    for n in (4, 8):
        t.solve_m(n, 20.0, **TWO)
        means.append(float(np.mean(ns3d.LAST["gmres_iterations"])))     # the Stokes start is kept apart (G2)
    record_property("vb11", means)
    assert means[1]/means[0] > 1.5, means


def test_velocity_block_refusals():
    mesh = t.cases.cube(2)
    velocity, _, _, force, traction = t.manufactured_ns(1.0)
    kwargs = dict(mass_density=1.0, dynamic_viscosity=1.0,
                  prescribed_velocity={tag: velocity for tag in t.cases.MANUFACTURED_WALLS},
                  traction={"z1": traction}, body_force_density=force)
    with pytest.raises(ValueError, match="velocity_block applies to solver='gmres' only"):
        solve_navier_stokes_3d(mesh, velocity_block="two_level", **kwargs)
    for bad in ("multigrid", "p_multigrid", 2, True):
        with pytest.raises(ValueError, match="velocity_block must be None or 'two_level'"):
            solve_navier_stokes_3d(mesh, solver="gmres", velocity_block=bad, **kwargs)
    tmesh, tkwargs = tg.CASES["K n4 6 x 0.05"]()
    with pytest.raises(ValueError, match="velocity_block applies to solver='gmres' only"):
        solve_transient_navier_stokes_3d(tmesh, velocity_block="two_level", **tkwargs)


def test_none_is_the_v_cycle_bit_for_bit():
    default = t.solve_m(4, 20.0, solver="gmres")[0]
    explicit = t.solve_m(4, 20.0, solver="gmres", velocity_block=None)[0]
    assert np.array_equal(default.velocity, explicit.velocity) and np.array_equal(default.pressure, explicit.pressure)
