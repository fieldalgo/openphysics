# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The case of the browser-runtime smoke check: one small meshine and galerkin run, as JSON.

The same file runs under CPython and under Pyodide (wasm32, where ``np.intp`` is 32-bit);
``run.mjs`` runs both and compares the two outputs. It needs numpy, scipy, array_api_compat
and the meshine and galerkin sources on ``sys.path``; it reads and writes no file.

    python tools/pyodide_smoke/smoke_case.py          # prints one JSON object

Paths taken, each of which stopped or could stop on a 32-bit index type:

- ``meshine.generate`` on a strip over a ground plane: a thin conductor (a notch no region
  covers) on a substrate, coarse enough that refinement must split encroached segments. The rounds that
  split segments are counted from the mesher's own ``verbose`` lines.
- ``meshine.extrude`` of that footprint through two layers with unequal sub-layer counts.
- ``galerkin.capacitance_matrix`` and ``solve_electrostatics`` on the triangle mesh, and
  ``assemble_stiffness`` with ``connected_components`` and ``spsolve`` on its free block.
- The edge table of the mesh check (``galerkin.core.triangles.edge_table``) on three triangles
  whose node numbers are near 50,000: its key low*nodes+high passes 2**31 there, which a mesh
  of the case's own size never reaches. With a 32-bit key the edges come back wrong, silently.
"""

import contextlib
import hashlib
import io
import json
import platform
import re
import sys

import numpy as np
import scipy
import scipy.sparse.linalg as spla
from scipy.sparse.csgraph import connected_components

MM = 1e-3                                           # the geometry is written in millimetres
BOX = (-4 * MM, 4 * MM, 0.0, 4 * MM)                # xmin, xmax, ymin, ymax
SUBSTRATE_TOP = 1 * MM
STRIP = (-0.5 * MM, 0.5 * MM, 1 * MM, 1.1 * MM)     # a thick strip lying on the substrate
EPS_R = {"substrate": 4.0, "air": 1.0}
LAYERS = (0.0, 1 * MM, 3 * MM)                      # extrusion levels
EDGE_KEY_NODES = 50_000                             # 50,000**2 > 2**31; the bound is 46,340 nodes
DIVISIONS = (1, 2)                                  # sub-layers per layer


def _namer(mid):
    x, y = mid
    tol = 1e-9 * MM
    if abs(y - BOX[2]) <= tol:
        return "bottom"
    if STRIP[0] - tol <= x <= STRIP[1] + tol and STRIP[2] - tol <= y <= STRIP[3] + tol:
        return "strip"
    return "outer"


def _digest(array, dtype):
    """SHA-256 of an array's values in a fixed dtype and byte order, so 32- and 64-bit
    index arrays holding the same numbers have the same digest."""
    return hashlib.sha256(np.ascontiguousarray(array, dtype=np.dtype(dtype).newbyteorder("<")).tobytes()).hexdigest()


def run():
    import galerkin
    import meshine
    from galerkin import capacitance_matrix, from_mesher, solve_electrostatics
    from galerkin.core.triangles import edge_table
    from galerkin.kernels import assemble_stiffness
    from meshine import Domain, check, extrude, generate, rectangle

    xmin, xmax, ymin, ymax = BOX
    sx0, sx1, sy0, sy1 = STRIP
    domain = Domain(size=0.5 * MM)
    domain.add_region("substrate", rectangle(xmin, ymin, xmax, SUBSTRATE_TOP), size=0.25 * MM)
    # the air goes round the strip, which no region covers: its four sides are boundary
    domain.add_region("air", [(xmin, sy0), (sx0, sy0), (sx0, sy1), (sx1, sy1), (sx1, sy0), (xmax, sy0),
                              (xmax, ymax), (xmin, ymax)])
    log = io.StringIO()
    with contextlib.redirect_stdout(log):
        # stable: with the default order, candidates of equal circumradius are taken in an order
        # that depends on the SIMD level NumPy sorts with, so the mesh could differ between the two
        # runs for a reason that is not the index type (docs/packages/meshine/overview.md)
        tri = generate(domain, _namer, min_angle=28, verbose=True, candidate_order="stable")
    splits = [int(n) for n in re.findall(r"split (\d+) segments", log.getvalue()) if int(n)]

    tet = extrude(tri, LAYERS, divisions=DIVISIONS)
    check(tet)
    p = np.asarray(tet.nodes)[np.asarray(tet.tetrahedra)]
    tet_volume = float(np.abs(np.linalg.det(p[:, 1:] - p[:, :1])).sum() / 6.0)

    mesh = from_mesher(tri)
    strip, ground = mesh.boundary["strip"], mesh.boundary["bottom"]
    capacitance = capacitance_matrix(mesh, relative_permittivity=EPS_R, conductors={"strip": strip}, ground=ground)
    result = solve_electrostatics(mesh, relative_permittivity=EPS_R, conductors={"strip": (strip, 1.0)},
                                  ground=ground)

    # the same problem by hand: K from assemble_stiffness, the strip at 1 and the ground at 0
    K = assemble_stiffness(mesh, mesh.by_region(EPS_R))
    n_components, _ = connected_components(K, directed=False)
    fixed = np.zeros(mesh.num_nodes, dtype=bool)
    fixed[strip] = fixed[ground] = True
    free = np.flatnonzero(~fixed)
    u = np.zeros(mesh.num_nodes)
    u[strip] = 1.0
    Kc = K.tocsc()
    u[free] = spla.spsolve(Kc[free][:, free], -(Kc[free] @ u))
    charge = float((K @ u)[strip].sum())            # in units of eps0 per metre of depth

    # triangles in the platform's default integer type, as a mesh carries them; no node array is needed
    n = EDGE_KEY_NODES
    edges, edge_counts, _slots = edge_table(np.array([[n - 3, n - 2, n - 1], [n - 2, n - 4, n - 1], [0, 1, 2]]), n)

    nodes, triangles = np.asarray(tri.nodes), np.asarray(tri.triangles)
    a, b, c = (nodes[triangles[:, k]] for k in range(3))
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0]))
    return {
        "runtime": {"python": platform.python_version(), "platform": sys.platform, "numpy": np.__version__,
                    "scipy": scipy.__version__, "intp_bits": np.dtype(np.intp).itemsize * 8,
                    "meshine": meshine.__version__, "galerkin": galerkin.__version__},
        # compared exactly
        "exact": {"split_rounds": len(splits), "segments_split": sum(splits),
                  "nodes": int(len(nodes)), "triangles": int(len(triangles)),
                  "triangles_sha256": _digest(triangles, "int64"),
                  "regions_sha256": _digest(tri.regions, "int64"),
                  "tet_nodes": int(len(tet.nodes)), "tetrahedra": int(len(tet.tetrahedra)),
                  "tetrahedra_sha256": _digest(tet.tetrahedra, "int64"),
                  "stiffness_nnz": int(K.nnz), "components": int(n_components),
                  "strip_nodes": int(len(strip)), "ground_nodes": int(len(ground)),
                  "edge_table_edges": [[int(u), int(v)] for u, v in edges.tolist()],
                  "edge_table_counts": [int(c) for c in edge_counts.tolist()]},
        # compared to a relative tolerance
        "close": {"area_m2": float(area.sum()), "node_x_abs_sum_m": float(np.abs(nodes[:, 0]).sum()),
                  "node_y_sum_m": float(nodes[:, 1].sum()), "tet_volume_m3": tet_volume,
                  "capacitance_F_per_m": float(capacitance[0, 0]),
                  "energy_J_per_m": float(result.stored_energy_per_depth),
                  "strip_charge_over_eps0": charge,
                  "potential_sum_V": float(u.sum())},
        # not compared; for reading a difference
        "info": {"nodes_sha256": _digest(nodes, "float64")},
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
