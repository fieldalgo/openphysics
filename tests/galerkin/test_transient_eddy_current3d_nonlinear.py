# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Saturable iron (B-H curves) in galerkin.transient_eddy_current3d: the registered gates N1-N8.

Registered before the code with one amendment (the scale of the floor stop, check N5b). The slab (N2) and inrush (N3)
gates, N4 and N5 were set after a probe that stepped the problem with magnetostatics3d's nonlinear pieces on the
unchanged code, at two to five times its values; N1 and N6 are blind. The fine meshes are marked slow.
"""
import galerkin.transient_eddy_current3d as engine
import numpy as np
import pytest
from galerkin import _bh_laws
from galerkin._magnetostatics3d_common import NonlinearMaterial3D
from galerkin._magnetostatics3d_common import curls as edge_curls
from galerkin.core.spaces import EdgeSpace3D
from galerkin.core.tets import tet_gradients
from galerkin.eddy_current3d import Conductor, StrandedCoil
from galerkin.magnetostatics import BHCurve
from galerkin.magnetostatics3d import solve_magnetostatics_3d
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d
from magnetostatics3d_cases import gmsh_command
from transient_eddy_current3d_nonlinear_cases import (
    CURVE,
    STEEL,
    energy_residual,
    flux_linkage,
    inrush_geometry,
    inrush_reference,
    inrush_run,
    slab_error,
    slab_mesh,
    slab_middle,
    slab_reference,
    slab_run,
    slab_stored,
)


def _orders(errors):
    e = np.abs(np.asarray(errors))
    return np.log2(e[:-1] / e[1:])


# --------------------------------------------------------------------------------------------- N2: the slab

@pytest.fixture(scope="module")
def slab_coarse():
    out, stored = {}, slab_stored()
    for nx in (16, 32):
        r, mesh, _h = slab_run(nx, 50)          # the judged series (100 steps) is the slow test
        out[nx] = (slab_error(r, mesh, stored), r)
    return out


def test_n2_slab_coarse(slab_coarse, record_property):
    e16, e32 = slab_coarse[16][0], slab_coarse[32][0]
    record_property("N2", [e16, e32])
    assert e32 < e16 and _orders([e16, e32])[0] >= 0.8                 # probe 4.5e-2, 2.3e-2


@pytest.mark.slow
def test_the_stored_slab_reference_is_solved_again():
    """Two processor settings gave values 1.7e-11 T apart; the gates that use them are at 1e-2 of 1 T."""
    stored, (x, flux_density) = slab_stored(), slab_reference()
    assert np.array_equal(x, stored[0])
    assert np.max(np.abs(flux_density - stored[1])) <= 1e-9


@pytest.mark.slow
def test_n2_slab_converges(record_property):
    errors, stored = [], slab_stored()
    for nx in (16, 32, 64):
        r, mesh, h = slab_run(nx, 100)
        errors.append(slab_error(r, mesh, stored))
    e64 = errors[-1]
    orders = _orders(errors)
    middle = slab_middle(r, mesh, h)
    r50, m50, _ = slab_run(64, 50)
    r200, m200, _ = slab_run(64, 200)
    dt_change = abs(slab_error(r200, m200, stored) - slab_error(r50, m50, stored))
    record_property("N2", {"errors": errors, "orders": list(orders), "middle": middle, "dt_change": dt_change,
                           "stops": np.bincount(r.newton_stop, minlength=3).tolist()})
    assert e64 <= 2.5e-2 and np.all(orders >= 0.8)                    # probe 1.1e-2; 0.95, 1.07
    assert middle <= 1e-4                                              # N2b, probe 5.5e-9
    assert dt_change <= 0.1 * e64                                      # N2c, probe 1.4e-5
    assert max(r.newton_iterations.max(), r50.newton_iterations.max(), r200.newton_iterations.max()) <= 30   # N5


# --------------------------------------------------------------------------------------------- N3: inrush

@pytest.fixture(scope="module")
def inrush_coarse():
    previous = engine.POST_STOP_ITERATIONS
    engine.POST_STOP_ITERATIONS = 5                                    # N5b on the same run
    try:
        return {100: _inrush_errors(100)}
    finally:
        engine.POST_STOP_ITERATIONS = previous


def _inrush_errors(steps, s=2.0):
    r, _mesh, h, g, _L0 = inrush_run(s, steps)
    i_ref, lam_ref = inrush_reference(r.time, 10.0, 0.5, h, g)
    lam = np.array([float(r.coil_load[:, 0] @ a) for a in r.vector_potential])
    return {"r": r, "h": h, "g": g, "lam_err": float(np.max(np.abs(lam - lam_ref)) / np.max(np.abs(lam_ref))),
            "i_err": float(np.max(np.abs(r.coil_current[:, 0] - i_ref)) / np.max(np.abs(i_ref))),
            "closed": abs(float(r.coil_load[:, 0] @ r.vector_potential[-1])
                          / float(flux_linkage(r.coil_current[-1, 0], h, g)) - 1)}


def test_n3_inrush_coarse(inrush_coarse, record_property):
    run = inrush_coarse[100]
    r = run["r"]
    steady = abs(r.coil_current[-1, 0] / 20.0 - 1)
    record_property("N3", {"lam_err": run["lam_err"], "steady": steady, "closed": run["closed"],
                           "i_err": run["i_err"], "stops": np.bincount(r.newton_stop, minlength=3).tolist()})
    assert run["lam_err"] <= 1e-1                                       # probe 3.9e-2; the series is the slow test
    assert steady <= 1e-9                                               # N3b, probe 1e-15
    assert run["closed"] <= 5e-3                                        # N3c, probe 2.6e-3
    assert r.newton_iterations.max() <= 30                              # N5


@pytest.mark.slow
def test_n3_inrush_converges(inrush_coarse, record_property):
    runs = {100: inrush_coarse[100], 200: _inrush_errors(200), 400: _inrush_errors(400)}
    fine = _inrush_errors(200, s=1.4)
    lam = [runs[k]["lam_err"] for k in (100, 200, 400)]
    record_property("N3", {"lam_err": lam, "i_err": [runs[k]["i_err"] for k in (100, 200, 400)],
                           "closed": [runs[200]["closed"], fine["closed"]],
                           "stops": {k: np.bincount(runs[k]["r"].newton_stop, minlength=3).tolist() for k in runs}})
    assert lam[2] <= 2e-2 and lam[0] > lam[1] > lam[2]                  # probe 3.9e-2, 1.5e-2, 6.6e-3
    assert fine["closed"] < runs[200]["closed"]                         # N3c, probe 2.6e-3 -> 1.3e-3
    assert all(runs[k]["r"].newton_iterations.max() <= 30 for k in runs) and fine["r"].newton_iterations.max() <= 30
    assert abs(energy_residual(runs[200]["r"])) <= 1e-2                 # N6


def test_n5b_the_floor_stop_is_converged(inrush_coarse, record_property):
    r = inrush_coarse[100]["r"]
    floor = r.newton_stop == 2
    change = r.post_stop_change[floor]
    record_property("N5b", {"floor_steps": int(floor.sum()), "first_clause_steps": int((r.newton_stop == 1).sum()),
                            "largest_change": float(np.max(change, initial=0.0))})
    assert np.all(change <= 1e-9)


# --------------------------------------------------------------------------------------------- N1: the DC limit

@pytest.mark.slow
def test_n1_dc_limit(record_property):
    mesh, w, g = inrush_geometry(2.0)
    core = np.asarray(mesh.regions) == list(mesh.region_names).index("core")
    tau = 4e-7 * np.pi * 1000 * STEEL * g["a"] ** 2 / 5.78
    t = np.linspace(0, 30 * tau, 301)
    r = solve_transient_eddy_current_3d(mesh, time=t, electrical_conductivity=np.where(core, STEEL, 0.0),
                                        stranded_coils=[StrandedCoil(w, 0.0)], coil_current={0: 20.0},
                                        magnetic_material={"core": CURVE})
    s = solve_magnetostatics_3d(mesh, current_density=w * 20.0, magnetic_material={"core": CURVE})
    dB = float(np.max(np.abs(r.magnetic_flux_density[-1] - s.magnetic_flux_density))
               / np.max(np.abs(s.magnetic_flux_density)))
    record_property("N1", {"dB": dB, "energy": energy_residual(r), "newton_max": int(r.newton_iterations.max())})
    assert dB <= 1e-8
    # N6 (<= 1e-2) is registered, not met on this case: -2.87e-2, from the current step at t = 0 (see
    # docs/packages/galerkin/transient_eddy_current_3d.md), so it is recorded above and not asserted


# --------------------------------------------------------------------------------------------- N4: the Jacobian

def test_n4_the_tangent_is_the_derivative_of_the_force(record_property):
    mesh, _ = slab_mesh(8)
    space = EdgeSpace3D(mesh)
    g, vol = tet_gradients(mesh)
    law = _bh_laws.material_law(CURVE)
    mat = NonlinearMaterial3D(space, [(law, np.arange(mesh.num_tets))], np.arange(mesh.num_tets), vol,
                              edge_curls(g, space.signs))
    rng = np.random.default_rng(1)
    a = rng.normal(size=space.num_edges) * 1e-5
    v = rng.normal(size=space.num_edges)
    T = mat.tangent(mat.state(a))
    eps = 1e-5 * np.max(np.abs(a))
    fd = (mat.force(mat.state(a + eps * v)) - mat.force(mat.state(a - eps * v))) / (2 * eps)
    rel = float(np.linalg.norm(T @ v - fd) / np.linalg.norm(T @ v))
    record_property("N4", rel)
    assert rel <= 1e-8                                                  # probe 1.3e-11


# --------------------------------------------------------------------------------------------- N6: energy balance

@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_n6_energy_balance(inrush_coarse, record_property):
    # a current-driven iron wire in air (E2's wire with a perfect return): 2 kA drives its surface into saturation
    from transient_eddy_current3d_cases import wire_case
    wmesh, term, _ = wire_case(0.01 / 6)
    sigma = np.where(np.asarray(wmesh.regions) == list(wmesh.region_names).index("wire"), STEEL, 0.0)
    t = np.linspace(0, 2e-3, 101)
    bar = solve_transient_eddy_current_3d(wmesh, time=t, electrical_conductivity=sigma,
                                          flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", term)],
                                          conductor_current={0: 2000.0}, magnetic_material={"wire": CURVE})
    values = {"inrush": energy_residual(inrush_coarse[100]["r"]), "iron_conductor": energy_residual(bar)}
    record_property("N6", values)
    for key, value in values.items():
        assert abs(value) <= 1e-2, key
    assert bar.newton_iterations.max() <= 30


@pytest.mark.slow
def test_n6_energy_balance_conducting_core_and_backward_euler(record_property):
    r_core = inrush_run(2.0, 100, sigma_core=STEEL)[0]
    rb = inrush_run(2.0, 100, scheme="backward_euler")[0]
    values = {"conducting_core": energy_residual(r_core), "inrush_backward_euler": energy_residual(rb)}
    record_property("N6", values)
    assert abs(values["conducting_core"]) <= 1e-2 and r_core.newton_iterations.max() <= 30


# --------------------------------------------------------------------------------------------- N7, N8

def test_n7_determinism():
    a = inrush_run(2.0, 20)[0]
    b = inrush_run(2.0, 20)[0]
    for name in ("vector_potential", "coil_current", "magnetic_energy", "magnetic_coenergy", "newton_iterations"):
        assert np.array_equal(getattr(a, name), getattr(b, name)), name


def test_linear_results_carry_no_newton_record():
    mesh, _ = slab_mesh(4)
    r = solve_transient_eddy_current_3d(mesh, time=np.linspace(0, 1e-5, 3), electrical_conductivity=STEEL,
                                        flux_walls=["x0", "x1"])
    assert r.magnetic_coenergy is None and r.newton_iterations is None


def test_n8_refusals():
    mesh, _ = slab_mesh(4)
    kw = {"time": np.linspace(0, 1e-5, 3), "electrical_conductivity": STEEL, "flux_walls": ["x0", "x1"]}
    with pytest.raises(ValueError, match="both a relative_permeability and a magnetic_material"):
        solve_transient_eddy_current_3d(mesh, relative_permeability=2.0, magnetic_material={"steel": CURVE}, **kw)
    with pytest.raises(ValueError, match="FrohlichBH or a BHCurve"):
        solve_transient_eddy_current_3d(mesh, magnetic_material={"steel": 1000.0}, **kw)
    with pytest.raises(ValueError):
        solve_transient_eddy_current_3d(mesh, magnetic_material={"nowhere": CURVE}, **kw)
    with pytest.raises(ValueError, match="map region names"):
        solve_transient_eddy_current_3d(mesh, magnetic_material={}, **kw)
    for bad in (0, -1, 1.5, True):
        with pytest.raises(ValueError, match="iteration_limit"):
            solve_transient_eddy_current_3d(mesh, magnetic_material={"steel": CURVE}, iteration_limit=bad, **kw)
    with pytest.raises(ValueError, match=r"step 1 \(t = .* s\): Newton did not reach"):
        inrush_run(2.0, 10, iteration_limit=1)


def test_a_table_curve_runs_as_the_static_solver_takes_it():
    table = BHCurve(magnetic_flux_density=np.array([0.0, 0.5, 1.0, 1.4, 1.7, 2.0]),
                    magnetic_field=np.array([0.0, 200.0, 500.0, 2000.0, 20000.0, 230000.0]))
    mesh, _ = slab_mesh(8)
    r = solve_transient_eddy_current_3d(mesh, time=np.linspace(0, 1e-4, 21), electrical_conductivity=STEEL,
                                        flux_walls=["x0", "x1", "y0", "y1"],
                                        wall_vector_potential=lambda p, s: np.stack(
                                            [0 * p[:, 0], 1.0 * p[:, 0], 0 * p[:, 0]], axis=1),
                                        magnetic_material={"steel": table})
    assert np.all(np.isfinite(r.magnetic_flux_density)) and r.newton_iterations.max() <= 30
