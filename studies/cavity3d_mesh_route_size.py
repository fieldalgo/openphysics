# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""QE9: time and peak memory of em.cavity3d's two mesh-route solvers against free edges.

One point per run, in a fresh process: ``python studies/cavity3d_mesh_route_size.py <h in m> real|complex``
prints one JSON row. ``real`` is the empty unit cube with every wall PEC through ``galerkin.solve_cavity``
(5 modes near f(pi)); ``complex`` is the unit cube with an eps_r = 4 slab over its lower half and copper on
z1 through ``galerkin.solve_material_cavity`` (6 modes). Free edges are every edge not on a wall face, as
``simcase.cavity_mesh.free_edges`` counts them; the peak is the process's ``ru_maxrss``.

Run recorded (Linux, a four-core Intel Xeon at 2.30 GHz with 15 GB; Python 3.12.3, numpy 2.5.4, scipy
1.18.1, BLAS scipy-openblas 0.3.34; OMP_NUM_THREADS and OPENBLAS_NUM_THREADS unset, four cores; the solvers
do not expose their factorization fill; 2026-12-04):

    solver   h (m)  free edges  mesh (s)  solve (s)  peak (MiB)
    real     0.24          516      0.09       0.05          96
    real     0.12        3,524      0.43       0.34         116
    real     0.06       26,506      2.69      12.27         511
    real     0.05       44,103      4.63      43.69       1,095
    real     0.04       86,043      8.86     207.51       2,995
    real     0.035     126,867     13.40     589.18       6,177  over 4 GB
    complex  0.24          564      0.11       0.16         100
    complex  0.12        3,815      0.48       0.91         129
    complex  0.06       28,313      3.14      32.84         596
    complex  0.05       46,224      4.74     151.57       1,579
    complex  0.04       89,325     10.15     659.40       4,261  over 4 GB and 10 min

The bounds ``simcase.cavity_mesh.MAXIMUM_FREE_EDGES`` (85,000 real, 45,000 complex) are the largest measured
counts under 4 GB and 10 minutes, rounded down. Reported, not gated.
"""
import json
import math
import os
import resource
import sys
import time

import numpy as np
from galerkin import solve_cavity, solve_material_cavity

from simcase import build_mesh3d

h, which = float(sys.argv[1]), sys.argv[2]
C0 = 299_792_458.0
features = [] if which == "real" else [{"name": "slab", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1,
                                        "zmin": 0, "zmax": 0.5, "material": "dielectric"}]
doc = {"openphysics": "0.3", "geometry": {"version": 1, "components": {"cavity": {
    "dimension": "3d", "length_unit": "m", "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
    "background": {"material": "vacuum"}, "features": features}}}, "mesh": {"element_size": f"{h} m"}}
t0 = time.perf_counter()
mesh = build_mesh3d(doc).mesh
t1 = time.perf_counter()
tets = np.asarray(mesh.tets)
edges = np.unique(np.sort(tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2), axis=1), axis=0)
faces = np.concatenate([np.asarray(f).reshape(-1, 3) for f in mesh.tagged_faces.values()])
bedges = np.unique(np.sort(faces[:, [[0, 1], [1, 2], [0, 2]]].reshape(-1, 2), axis=1), axis=0)
free = len(edges) - len(bedges)
if which == "real":
    r = solve_cavity(mesh, pec_faces=None, mode_count=5, target_frequency=C0 * math.pi / (2 * math.pi))
else:
    r = solve_material_cavity(mesh, relative_permittivity={"slab": 4.0, "background": 1.0},
                              electrical_conductivity={"z1": 5.8e7}, mode_count=6,
                              target_frequency=C0 * math.sqrt(0.5) * math.pi / (2 * math.pi))
t2 = time.perf_counter()
print(json.dumps({"h": h, "solver": "solve_cavity (real)" if which == "real" else "solve_material_cavity (complex, lossy z1)",
                  "tetrahedra": int(mesh.num_tets), "edges": int(len(edges)), "free_edges": int(free),
                  "mesh_s": round(t1 - t0, 2), "solve_s": round(t2 - t1, 2),
                  "peak_MiB": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                  "omp": os.environ.get("OMP_NUM_THREADS"), "openblas": os.environ.get("OPENBLAS_NUM_THREADS")}))
