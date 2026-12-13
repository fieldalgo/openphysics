# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics with solver="hx-pcg": the pre-registered stage-1 criteria (fixed before results).

- (e) the default path is unchanged: judged on the SHA-256 the direct B of T1 n = 14 and S1 s = 1 had
  before the option existed, recorded on Linux x86_64, CPython 3.12, one thread, and met there. Those
  bytes follow the CPU's numpy/BLAS kernels and differed on a CI runner (Validate packages run
  48696628821), so since 2026-12-10 the suite checks instead, on any platform, that a default solve
  never runs the hx-pcg code, equals solver="direct" bit for bit, reports no solver_info and does not
  import PyAMG;
- (f) refusals and fallback: an unknown solver value, magnets or nonlinear materials with "hx-pcg",
  "hx-pcg" without PyAMG (an ImportError naming galerkin[amg]), and an iteration cap of 1 that ends in
  the direct fallback with the direct result.
The agreement with the direct solve (criteria a-d) is in test_magnetostatics3d_hx_series.py.
"""
import json
import os
import subprocess
import sys
import textwrap

import numpy as np
import pytest

import galerkin._curl_iterate as curl_iterate
from galerkin._amg import AMGUnavailableError
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from magnetostatics3d_cases import BOX_WALLS, gmsh_command, toroid_field, toroid_mesh

# The registered digests of (e), no longer compared (recording machine): H1_n14 adc4f681...d70e, H2_s1 9cf07f22...a70f.
REFUSE_HX = '''
import galerkin._curl_iterate as _ci, galerkin.magnetostatics3d as _ms
def _refuse(*args, **kwargs):
    raise AssertionError("hx-pcg code ran on the default path")
for _name in ("nodal_interpolation", "amg_preconditioner", "hx_preconditioner", "projected_pcg", "solve",
              "vertex_gradients", "eddy_preconditioner", "projected_cocg", "solve_complex"):
    setattr(_ci, _name, _refuse)
_ms._solve_hx = _refuse
'''


def _child_env(**extra):
    return dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p), **extra)


@pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
def test_e_default_path_unchanged_and_never_imports_pyamg():
    code = textwrap.dedent("""
        import sys, json, numpy as np
        sys.path[:0] = [p for p in sys.argv[1:]]
        from magnetostatics3d_cases import (BOX_WALLS, toroid_field, toroid_mesh, solenoid_mesh,
                                            solenoid_winding_field)
        from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
    """) + REFUSE_HX + textwrap.dedent("""
        out = {}
        for key, m, field, walls in (("H1_n14", toroid_mesh(14), toroid_field, BOX_WALLS),
                                     ("H2_s1", solenoid_mesh(1.0), solenoid_winding_field, [])):
            j = curl_current_density(m, field)
            r = solve_magnetostatics_3d(m, current_density=j, flux_walls=walls)
            d = solve_magnetostatics_3d(m, current_density=j, flux_walls=walls, solver="direct")
            out[key] = [r.magnetic_flux_density.tobytes() == d.magnetic_flux_density.tobytes(), r.solver_info]
        out["pyamg"] = "pyamg" in sys.modules
        print(json.dumps(out))
    """)
    here = os.path.dirname(__file__)
    env = _child_env(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    out = subprocess.run([sys.executable, "-c", code, here, os.path.join(here, "..", "_support")],
                         capture_output=True, text=True, env=env, timeout=600)
    assert out.returncode == 0, out.stderr[-2000:]
    got = json.loads(out.stdout.strip().splitlines()[-1])
    assert got.pop("pyamg") is False
    assert got == {"H1_n14": [True, None], "H2_s1": [True, None]}


def _t1(n=8):
    mesh = toroid_mesh(n)
    return mesh, curl_current_density(mesh, toroid_field)


@pytest.mark.parametrize("value", ["HX", "pcg", None, 1])
def test_f_unknown_solver_refused(value):
    mesh, J = _t1(4)
    with pytest.raises(ValueError, match='"direct" or "hx-pcg"'):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, solver=value)


def test_f_magnets_and_nonlinear_refused():
    mesh, J = _t1(4)
    with pytest.raises(ValueError, match="linear problems without magnets"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, solver="hx-pcg",
                                permanent_magnet={"all": (np.array([0.0, 0.0, 1.0]), 1.0)})
    with pytest.raises(ValueError, match="linear problems without magnets"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, solver="hx-pcg",
                                magnetic_material={"all": FrohlichBH(initial_relative_permeability=1000.0, saturation_flux_density=1.5)})


def test_f_without_pyamg_the_error_names_the_extra(monkeypatch):
    monkeypatch.setitem(sys.modules, "pyamg", None)          # import pyamg raises ImportError
    mesh, J = _t1(4)
    with pytest.raises(AMGUnavailableError, match=r'^solver="hx-pcg" needs PyAMG.*galerkin\[amg\]'):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, solver="hx-pcg")


def test_f_iteration_cap_of_one_falls_back_to_the_direct_result(monkeypatch):
    pytest.importorskip("pyamg")
    mesh, J = _t1(8)
    direct = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS)
    monkeypatch.setattr(curl_iterate, "iteration_cap", lambda n: 1)
    r = solve_magnetostatics_3d(mesh, current_density=J, flux_walls=BOX_WALLS, solver="hx-pcg")
    assert r.solver_info["path"] == "direct-fallback"
    assert r.magnetic_flux_density.tobytes() == direct.magnetic_flux_density.tobytes()
    assert direct.solver_info is None
