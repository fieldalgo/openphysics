# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD stage 7d prototype measurements: field transfer between two independent tetrahedral meshes
(galerkin.coupling.transfer3d).

For a unit box and a cylinder (radius 0.5, height 1), meshloom makes a source mesh at size h and an
independent target mesh at size 0.83 h. The smooth field f = sin(2x) cos(3y) exp(z) is sampled on the
source nodes (P1). The script reports, for each h:
- the target's P1 interpolation and its L2 projection, as L2 errors against f on the target (a degree-2
  rule refined twice, 256 points per tetrahedron), and the observed orders between successive h;
- the projection's integrals: over the source (exact for P1), over the target by the projection's own
  rule and by a finer one, and of the projection itself;
- for the cylinder, the largest distance a target point had to be moved onto the source boundary
  (the two polygonal cylinders differ by their chord sagitta).
With --timing it also times a transfer at about 100k and 300k target tetrahedra and gives the peak
memory (resource.getrusage ru_maxrss, the whole process).

Run from the repository root: python studies/cad7d_transfer_measure.py [--timing] [--json out.json]
"""
import argparse
import json
import math
import resource
import time

import numpy as np

import meshloom
from meshloom import builder
from galerkin.interop import from_mesher
from galerkin.coupling import transfer3d as T


def field(x):
    return np.sin(2 * x[:, 0]) * np.cos(3 * x[:, 1]) * np.exp(x[:, 2])


def box(h):
    pts = np.array([[x, y, z] for z in (0.0, 1.0) for y in (0.0, 1.0) for x in (0.0, 1.0)])
    i = lambda x, y, z: x + 2 * y + 4 * z
    quads = [[i(0, 0, 0), i(0, 1, 0), i(1, 1, 0), i(1, 0, 0)], [i(0, 0, 1), i(1, 0, 1), i(1, 1, 1), i(0, 1, 1)],
             [i(0, 0, 0), i(1, 0, 0), i(1, 0, 1), i(0, 0, 1)], [i(1, 0, 0), i(1, 1, 0), i(1, 1, 1), i(1, 0, 1)],
             [i(1, 1, 0), i(0, 1, 0), i(0, 1, 1), i(1, 1, 1)], [i(0, 1, 0), i(0, 0, 0), i(0, 0, 1), i(0, 1, 1)]]
    return from_mesher(meshloom.generate3d(pts, [[q] for q in quads], h=h))


def cylinder(h):
    side = builder.cylinder_side((0.0, 0.0), 0.5, [0.0, 1.0], h)
    facets = [[list(t)] for t in side["triangles"]]
    facets += [[list(side["rings"][0][::-1])], [list(side["rings"][-1])]]
    return from_mesher(meshloom.generate3d(side["points"], facets, h=h))


def l2_error(mesh, values, refine=2):
    """The L2 norm of (P1 values - f) over the mesh by the refined degree-2 rule."""
    pts, wts = T.target_rule(refine)
    x = mesh.nodes[mesh.tets]
    q = np.einsum("qa,tab->tqb", pts, x).reshape(-1, 3)
    uh = np.einsum("qa,ta->tq", pts, values[mesh.tets]).ravel()
    vol = T._volumes(mesh)
    err = (uh - field(q)) ** 2
    return math.sqrt(float((err.reshape(len(vol), -1) * wts).sum(axis=1) @ vol))


def sagitta(mesh_kind, h):
    if mesh_kind != "cylinder":
        return 0.0
    m = builder.circle_segments(0.5, h)
    return 0.5 * (1 - math.cos(math.pi / m))


def run(kind, hs):
    make = box if kind == "box" else cylinder
    rows = []
    for h in hs:
        src, tgt = make(h), make(0.83 * h)
        fs = field(src.nodes)
        # a target point outside the source by at most twice the source's chord sagitta is moved onto it
        reach = 2.0 * sagitta(kind, h)
        t0 = time.perf_counter()
        ui = T.interpolate_p1(src, fs, tgt, max_distance=reach)
        t1 = time.perf_counter()
        up = T.project_l2(src, fs, tgt, refine=1, max_distance=reach)
        t2 = time.perf_counter()
        rep = T.projection_report(src, fs, tgt, up, refine=1, reference_refine=2, max_distance=reach)
        _, moved = T.load_vector(src, fs, tgt, refine=1, max_distance=reach)
        rows.append(dict(h=h, source_tets=len(src.tets), target_tets=len(tgt.tets),
                         source_p1=l2_error(src, fs), interpolation=l2_error(tgt, ui), projection=l2_error(tgt, up),
                         integrals=rep, moved_max=moved, max_distance=reach,
                         seconds=dict(interpolate=t1 - t0, project=t2 - t1)))
    for a, b in zip(rows, rows[1:]):
        for key in ("source_p1", "interpolation", "projection"):
            b[f"order_{key}"] = math.log(a[key] / b[key]) / math.log(a["h"] / b["h"])
    return rows


def timing(kind, hs):
    make = box if kind == "box" else cylinder
    out = []
    for h in hs:
        src, tgt = make(h * 1.1), make(h)
        fs = field(src.nodes)
        reach = 2.0 * sagitta(kind, h * 1.1)
        t0 = time.perf_counter()
        index = T.SourceIndex(src)
        t1 = time.perf_counter()
        T.interpolate_p1(src, fs, tgt, max_distance=reach, index=index)
        t2 = time.perf_counter()
        T.project_l2(src, fs, tgt, refine=1, max_distance=reach)
        t3 = time.perf_counter()
        out.append(dict(h=h, source_tets=len(src.tets), target_tets=len(tgt.tets), target_nodes=len(tgt.nodes),
                        index_s=t1 - t0, interpolate_s=t2 - t1, project_s=t3 - t2,
                        peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--json")
    args = ap.parse_args()
    out = {"box": run("box", [0.2, 0.1, 0.05]), "cylinder": run("cylinder", [0.2, 0.1, 0.05])}
    if args.timing:
        out["timing"] = timing("box", [0.03, 0.021])
    text = json.dumps(out, indent=1)
    print(text)
    if args.json:
        with open(args.json, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
