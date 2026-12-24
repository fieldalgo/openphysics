# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.electrostatics3d studies, recorded only (no gate).

- EC10 (pre-registered 2026-12-04): EC3's finest case, the concentric spheres (0.5, 1.0) m at h = 0.035,
  meshed by meshloom and solved by capacitance_matrix_3d in a fresh Python process: the node count, the
  meshing and solve times and the process's peak resident memory are printed. Stop condition: a peak above
  4 GB or more than 200,000 unknowns.
- EC6 (pre-registered; printed beside EC3 at acceptance): the same spheres on the 2D axisymmetric solver,
  the (r, z) half annulus meshed at the same h (ceil((b - a)/h) by ceil(pi (a + b)/(2 h)) cells), in one
  table with the 3D result at each h, each as a signed relative error against
  refsol.concentric_sphere_capacitance.

Measured 2026-12-04 (Linux, a four-core Intel Xeon at 2.30 GHz with 15 GB): EC10 at 72,258 nodes (60,084
unknowns), 43.0 s to mesh, 49.9 s to solve and a 1.89 GiB peak (a rerun: 46.4 s, 52.5 s, 1.85 GiB); below the
stop. EC6, the signed errors 3D | axisymmetric: h = 0.1 +8.58e-3 | +7.70e-3; 0.07 +3.60e-3 | +3.03e-3;
0.05 +1.65e-3 | +1.94e-3; 0.035 +8.66e-4 | +8.63e-4.
"""
import functools
import json
import math
import subprocess
import sys
import textwrap

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin import Mesh, solve_electrostatics  # noqa: E402
from galerkin.mesh import rectangle_mesh  # noqa: E402
from process_memory import child_env  # noqa: E402
from refsol import electrostatics as ref  # noqa: E402

import test_electrostatics3d_main as main  # noqa: E402

RADII = (0.5, 1.0)
SPHERES = textwrap.dedent('''
    import json, sys, time
    import numpy as np
    from process_memory import peak_rss_bytes
    import meshloom
    from meshloom import builder
    from galerkin import from_mesher
    from galerkin.electrostatics3d import capacitance_matrix_3d
    h = float(sys.argv[1])
    t0 = time.perf_counter()
    out = meshloom.generate3d(h=h, **builder.nested_spheres(h, radii=(0.5, 1.0), names=(None, "gap")))
    mesh = from_mesher(out)
    t1 = time.perf_counter()
    inner, outer = (np.unique(out["facet_faces_by_tag"][t]) for t in ("sphere0", "sphere1"))
    matrix = capacitance_matrix_3d(mesh, relative_permittivity=1.0, conductors={"inner": inner}, ground=outer)
    t2 = time.perf_counter()
    print(json.dumps({"nodes": mesh.num_nodes, "unknowns": mesh.num_nodes - len(inner) - len(outer),
                      "tets": mesh.num_tets, "mesh_seconds": t1 - t0, "solve_seconds": t2 - t1,
                      "capacitance": float(matrix[0, 0]),
                      "peak_bytes": peak_rss_bytes()}))
''')


@functools.lru_cache(maxsize=None)
def in_a_fresh_process(h):
    """The concentric spheres at ``h`` in a process of their own: sizes, times, peak memory and the capacitance."""
    out = subprocess.run([sys.executable, "-c", SPHERES, str(h)], capture_output=True, text=True, timeout=3600,
                         env=child_env())
    assert out.returncode == 0, out.stderr[-2000:]
    return json.loads(out.stdout.strip().splitlines()[-1])


def test_ec10_time_and_peak_memory_at_the_finest_size():
    got = in_a_fresh_process(0.035)
    print(f"EC10: {got['nodes']:,} nodes ({got['unknowns']:,} unknowns), {got['tets']:,} tetrahedra, mesh "
          f"{got['mesh_seconds']:.1f} s, solve {got['solve_seconds']:.1f} s, peak RSS "
          f"{got['peak_bytes'] / 2**30:.2f} GiB (stop: 4 GB or 200,000 unknowns; recorded, not asserted)")


def _half_annulus(a, b, h):
    n_rho, n_theta = math.ceil((b - a) / h), math.ceil(math.pi * (a + b) / (2 * h))
    base = rectangle_mesh(1.0, 1.0, n_rho, n_theta)
    u, v = base.nodes.T
    rho, theta = a + (b - a) * u, np.pi * v
    r = rho * np.sin(theta)
    r[(v == 0) | (v == 1)] = 0.0
    return Mesh(np.column_stack([r, rho * np.cos(theta)]), base.triangles, base.boundary, base.boundary_edges)


def test_ec6_axisymmetric_beside_the_3d_result():
    exact = ref.concentric_sphere_capacitance(position=RADII)
    print("EC6: h | 3D nodes | 3D signed error | axisymmetric nodes | axisymmetric signed error")
    for h in main.SIZES:
        if h == main.SIZES[-1]:                          # EC10's solve
            finest = in_a_fresh_process(h)
            three = {"nodes": finest["nodes"], "signed": {"C": finest["capacitance"] / exact - 1}}
        else:
            three = main.solve("EC3", h)
        mesh = _half_annulus(*RADII, h)
        axi = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"inner": (mesh.boundary["left"], 1.0)},
                                   ground=mesh.boundary["right"], coordinate_system="axisymmetric")
        print(f"EC6: {h} | {three['nodes']} | {three['signed']['C']:+.3e} | {len(mesh.nodes)} | "
              f"{axi.charge['inner'] / exact - 1:+.3e}")
