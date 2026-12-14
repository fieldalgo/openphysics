# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D eddy currents with solver="hx-pcg": the pre-registered criteria that do not need the judged runs
(fixed before code and results).

- (e) unchanged paths: judged on the default direct eddy-current B and Z bytes on an S1 solenoid with a
  conducting core (s = 1, delta/a = 1) and on the E2 wire (a/delta = 1, s = 1), recorded before the option
  existed, with no PyAMG import on the default path; and the magnetostatic hx-pcg B bytes, iterations and
  corrections of the recorded judged runs (T1 toroid n = 14 with walls, S1 s = 1 without walls). The bytes
  were recorded on Linux x86_64, CPython 3.12, one thread, and met there; they follow the CPU's numpy/BLAS
  kernels and differed on a CI runner (Validate packages run 48696628821), so since 2026-12-10 the suite
  checks instead, on any platform, that the default eddy-current solve never runs the hx-pcg code, equals
  solver="direct" bit for bit and imports no PyAMG, and that the magnetostatic hx-pcg runs stay on the
  hx-pcg path with one correction. Their iteration counts are upper bounds since 2026-12-14 (pre-registered,
  then approved): the recorded counts 48 and 67 also follow the BLAS kernel and thread count (the last bit
  of a dot product moves the stopping test by one iteration when it ends close to its target; H2 s = 1
  took 68 with OpenBLAS's Sandybridge or Nehalem kernel, or Haswell with four threads, across 57 measured
  configurations), so each bound is ceil(1.1 x the measured maximum): H1 n = 14 <= 53, H2 s = 1 <= 75.
  A weakened smoother (+10 to +75 iterations, or a fallback) fails them; the agreement with the direct
  solve is judged in test_magnetostatics3d_hx_series.py and test_magnetostatics3d_hx_floor.py.
- (f) refusals and fallback: an unknown solver value, "hx-pcg" without PyAMG (an ImportError naming
  galerkin[amg]), and an iteration cap of 1 that ends in the direct fallback with the default result,
  byte for byte, in every column.
- Injection checks on the S1 s = 0.9 mesh (delta/a = 1, the winding column): (i) a range residual with a
  complex kernel part whose measure is ten times the acceptance target is not accepted; (ii) one
  projection pass brings it below the target; (iii) with no projection passes the solve falls back to
  the direct path; (iv) a preconditioner whose output gives r^T z = 0 is a breakdown and falls back, with
  the default result byte for byte.
The agreement with the direct solve (criteria a-d) is judged on meshes and frequencies not used here.
"""
import json
import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest
from scipy.constants import mu_0

import galerkin._curl_iterate as curl_iterate
from galerkin._amg import AMGUnavailableError
from galerkin import _spd_solve
from galerkin.eddy_current3d import Conductor, StrandedCoil, region_conductivity, solve_eddy_current_3d
from galerkin.magnetostatics3d import curl_current_density
from magnetostatics3d_cases import (SOLENOID, TRANSFORMER, gmsh_command, region_faces, solenoid_mesh,
                                    solenoid_winding_field, transformer_mesh, transformer_winding_field)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")

# The registered digests of (e), no longer compared (recording machine): S1_B 0b3dafe8...2538,
# S1_Z b72b0532...666d, W_B c2c03a50...3cb3, W_Z a8db380d...ef9e; magnetostatic hx-pcg B H1_n14 b703f74d...659e,
# H2_s1 0506931b...7314.
# Recorded [iterations, corrections] H1_n14 [48, 1], H2_s1 [67, 1]; measured maxima 48 and 68 (docstring).
MAGNETOSTATIC_HX_MAX_ITERATIONS = {"H1_n14": 53, "H2_s1": 75}       # ceil(1.1 x measured maximum)
REFUSE_HX = '''
import galerkin._curl_iterate as _ci, galerkin.eddy_current3d as _ec
def _refuse(*args, **kwargs):
    raise AssertionError("hx-pcg code ran on the default path")
for _name in ("nodal_interpolation", "amg_preconditioner", "hx_preconditioner", "projected_pcg", "solve",
              "vertex_gradients", "eddy_preconditioner", "projected_cocg", "solve_complex"):
    setattr(_ci, _name, _refuse)
_ec._solve_hx = _refuse
'''


def _child(code):
    here = os.path.dirname(__file__)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p),
               OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    out = subprocess.run([sys.executable, "-c", textwrap.dedent(code), here, os.path.join(here, "..", "_support")],
                         capture_output=True, text=True, env=env, timeout=900)
    assert out.returncode == 0, out.stderr[-2000:]
    return json.loads(out.stdout.strip().splitlines()[-1])


@needs_gmsh
def test_e_default_eddy_path_unchanged_and_never_imports_pyamg():
    got = _child(textwrap.dedent("""
        import sys, json, numpy as np
        sys.path[:0] = [p for p in sys.argv[1:]]
        from scipy.constants import mu_0
        from galerkin.eddy_current3d import Conductor, StrandedCoil, region_conductivity, solve_eddy_current_3d
        from galerkin.magnetostatics3d import curl_current_density
        from magnetostatics3d_cases import SOLENOID, faces_between, solenoid_mesh, solenoid_winding_field, wire_mesh
    """) + REFUSE_HX + textwrap.dedent("""
        def same(m, **kw):
            r = solve_eddy_current_3d(m, **kw)
            d = solve_eddy_current_3d(m, solver="direct", **kw)
            return [r.magnetic_flux_density.tobytes() == d.magnetic_flux_density.tobytes(),
                    np.asarray(r.impedance).tobytes() == np.asarray(d.impedance).tobytes(), r.solver_info]
        g = SOLENOID
        m = solenoid_mesh(1.0)
        om = 2 / (mu_0 * g["sigma"] * g["a"] ** 2)
        out = {"S1": same(m, angular_frequency=om,
                          electrical_conductivity=region_conductivity(m, {"core": g["sigma"]}),
                          stranded_coils=(StrandedCoil(curl_current_density(m, solenoid_winding_field), 0.0),))}
        a, b, sigma = 0.01, 0.03, 5.8e7
        skin = a / 4
        m = wire_mesh(a, b, skin, skin, a / 3, 1)
        term = (faces_between(m, "z0", 0, a), faces_between(m, "z1", 0, a))
        out["W"] = same(m, angular_frequency=2 / (mu_0 * sigma * a ** 2),
                        electrical_conductivity=region_conductivity(m, {"wire": sigma}),
                        flux_walls=["z0", "z1", "side"], conductors=[Conductor("wire", term)])
        out["pyamg"] = "pyamg" in sys.modules
        print(json.dumps(out))
    """))
    assert got.pop("pyamg") is False
    assert got == {"S1": [True, True, None], "W": [True, True, None]}


@needs_gmsh
def test_e_magnetostatic_hx_path_unchanged():
    pytest.importorskip("pyamg")
    got = _child("""
        import sys, json, numpy as np
        sys.path[:0] = [p for p in sys.argv[1:]]
        from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
        from magnetostatics3d_cases import BOX_WALLS, solenoid_mesh, solenoid_winding_field, toroid_field, toroid_mesh
        out = {}
        for key, mesh, field, walls in (("H1_n14", toroid_mesh(14), toroid_field, BOX_WALLS),
                                         ("H2_s1", solenoid_mesh(1.0), solenoid_winding_field, [])):
            r = solve_magnetostatics_3d(mesh, current_density=curl_current_density(mesh, field), flux_walls=walls,
                                        solver="hx-pcg")
            i = r.solver_info
            out[key] = [i["path"], i["iterations"], i["corrections"]]
        print(json.dumps(out))
    """)
    assert set(got) == set(MAGNETOSTATIC_HX_MAX_ITERATIONS)
    for key, (path, iterations, corrections) in got.items():
        assert path == "hx-pcg", (key, got[key])
        assert corrections == 1, (key, got[key])
        assert iterations <= MAGNETOSTATIC_HX_MAX_ITERATIONS[key], (key, got[key])


def _transformer():
    g = TRANSFORMER
    mesh = transformer_mesh(2.0)
    term = (region_faces(mesh, "wire", "z0"), region_faces(mesh, "wire", "z1"))
    return mesh, dict(angular_frequency=2 / (mu_0 * g["sigma"] * g["r_w"] ** 2),
                      electrical_conductivity=region_conductivity(mesh, {"wire": g["sigma"]}),
                      flux_walls=["z0", "z1", "side"], conductors=(Conductor("wire", term),),
                      stranded_coils=(StrandedCoil(curl_current_density(mesh, transformer_winding_field), 0.0),))


def _same(r, d):
    for name in ("vector_potential", "magnetic_flux_density", "impedance", "admittance", "dissipated_power",
                 "current", "hybrid", "stranded_voltage"):
        assert getattr(r, name).tobytes() == getattr(d, name).tobytes(), name


@needs_gmsh
@pytest.mark.parametrize("value", ["HX", "pcg", None, 1])
def test_f_unknown_solver_refused(value):
    mesh, kw = _transformer()
    with pytest.raises(ValueError, match='"direct" or "hx-pcg"'):
        solve_eddy_current_3d(mesh, solver=value, **kw)


@needs_gmsh
def test_f_without_pyamg_the_error_names_the_extra(monkeypatch):
    mesh, kw = _transformer()
    monkeypatch.setitem(sys.modules, "pyamg", None)          # import pyamg raises ImportError
    with pytest.raises(AMGUnavailableError, match=r'^solver="hx-pcg" needs PyAMG.*galerkin\[amg\]'):
        solve_eddy_current_3d(mesh, solver="hx-pcg", **kw)


@needs_gmsh
def test_f_iteration_cap_of_one_falls_back_to_the_direct_result_in_every_column(monkeypatch):
    pytest.importorskip("pyamg")
    mesh, kw = _transformer()
    direct = solve_eddy_current_3d(mesh, **kw)
    monkeypatch.setattr(curl_iterate, "iteration_cap", lambda n: 1)
    r = solve_eddy_current_3d(mesh, solver="hx-pcg", **kw)
    assert r.solver_info["path"] == "direct-fallback"
    assert direct.solver_info is None
    _same(r, direct)


def _s1():
    g = SOLENOID
    mesh = solenoid_mesh(0.9)
    return mesh, dict(angular_frequency=2 / (mu_0 * g["sigma"] * g["a"] ** 2),
                      electrical_conductivity=region_conductivity(mesh, {"core": g["sigma"]}),
                      stranded_coils=(StrandedCoil(curl_current_density(mesh, solenoid_winding_field), 0.0),))


@needs_gmsh
def test_injection_i_ii_complex_kernel_part_is_rejected_then_projected():
    pytest.importorskip("pyamg")
    mesh, kw = _s1()
    d = solve_eddy_current_3d(mesh, **kw)
    gauge, space = d.gauge, d.space
    free = gauge.free_edges
    w = kw["angular_frequency"]
    S = (d.stiffness + 1j * w * d.conductance).tocsr()
    Sf = S[free][:, free].tocsr()
    Ar = (d.stiffness + w * d.conductance).tocsr()[free][:, free].tocsr()
    rhs = d.stranded_load[free, 0]
    e = _spd_solve.exponent(float(Ar.diagonal().max()))
    A = Sf.copy()
    A.data = np.ldexp(A.data.real, -e) + 1j * np.ldexp(A.data.imag, -e)
    Ar.data = np.ldexp(Ar.data, -e)
    le = _spd_solve.exponent(float(np.abs(rhs).max()))
    b = np.ldexp(rhs, -le).astype(complex)
    conducting = kw["electrical_conductivity"] > 0
    Gc = curl_iterate.vertex_gradients(space, free, np.unique(mesh.tets[conducting]))
    apply, _ = curl_iterate.eddy_preconditioner(Ar, curl_iterate.nodal_interpolation(space, free), Gc)
    G = gauge.incidence.tocsr()
    project = curl_iterate.complex_projection(curl_iterate.KernelProjection(G))
    x, converged, _ = curl_iterate.projected_cocg(A, b, curl_iterate.iteration_cap(len(free)), apply, project, {},
                                                  float(np.abs(A.diagonal()).max()))
    assert converged
    target = max(curl_iterate.kernel_measure(G, b), curl_iterate.EDDY_PROJECTION_FLOOR)
    r = project(b - A @ x, {})
    rng = np.random.default_rng(0)
    Gy = G @ (rng.standard_normal(G.shape[1]) + 1j * rng.standard_normal(G.shape[1]))
    lo, hi = 0.0, 1.0
    while curl_iterate.kernel_measure(G, r + hi * Gy) < 10 * target:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if curl_iterate.kernel_measure(G, r + mid * Gy) < 10 * target:
            lo = mid
        else:
            hi = mid
    v = r + hi * Gy
    injected = curl_iterate.kernel_measure(G, v)
    assert abs(injected / (10 * target) - 1) <= 0.05
    assert not injected <= target                                          # (i)
    assert curl_iterate.kernel_measure(G, project(v, {})) <= target          # (ii)


@needs_gmsh
def test_injection_iii_no_projection_passes_falls_back(monkeypatch):
    pytest.importorskip("pyamg")
    mesh, kw = _s1()
    direct = solve_eddy_current_3d(mesh, **kw)
    monkeypatch.setattr(curl_iterate, "PROJECTION_PASSES", 0)
    r = solve_eddy_current_3d(mesh, solver="hx-pcg", **kw)
    assert r.solver_info["path"] == "direct-fallback"
    _same(r, direct)


@needs_gmsh
def test_injection_iv_breakdown_falls_back(monkeypatch):
    pytest.importorskip("pyamg")
    mesh, kw = _s1()
    direct = solve_eddy_current_3d(mesh, **kw)
    original = curl_iterate.eddy_preconditioner

    def zero_output(A_r, Pi, Gc):
        _, levels = original(A_r, Pi, Gc)
        return (lambda r: np.zeros_like(r)), levels                      # r^T z = 0: a breakdown
    monkeypatch.setattr(curl_iterate, "eddy_preconditioner", zero_output)
    r = solve_eddy_current_3d(mesh, solver="hx-pcg", **kw)
    assert r.solver_info["path"] == "direct-fallback"
    assert r.solver_info["iterations"] == [0]
    _same(r, direct)
