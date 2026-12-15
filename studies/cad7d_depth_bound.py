# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD stage 7d: a prototype of option (a) of section 9.4's depth bound, measured.

The outside limit of a transfer is dev_source + dev_target + max(1e-6 d, 1e-6 mm). Today dev is the
largest deviation_mm of the body's curved tags in each mesh's PLC; the worker samples it at triangle
centroids and edge midpoints, which on a sphere can miss the deepest point inside a triangle. Option (a)
replaces it per tag:

- sphere: fit a centre and a radius to the tag's mesh vertices (linear least squares); if the largest
  vertex residual is at most FIT_TOL (relative to the radius), the tag's depth is exact: the largest of
  R - |q - c|, q the point of each triangle nearest the centre, and of |v - c| - R over the vertices.
  If the fit fails, the free-form rule applies;
- cylinder, cone: deviation_mm as reported (measured equal to the true depth, cad7d_diagnose.py);
- torus, free-form: deviation_mm times MARGIN (from track B's corpus; a placeholder until B's numbers).

The surface kind is taken from the caller (the PLC reply carries the tag; this study knows its models).
For each pair of meshes (source coarse, target fine) the study reports every target node outside the
source and its largest distance, against today's limit and option (a)'s: covered or not, and how much the
limit grows. Meshes come from the CAD mesher (simcase.studio.cad_mesh) at default settings unless a curve
tolerance is given.

Needs OPENPHYSICS_CAD_WORKER (this checkout's protocol) and the compiled mesher.
Run from the repository root: python studies/cad7d_depth_bound.py [--json out.json]
"""
import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

from galerkin.coupling import transfer3d as T

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "simcase" / "lib"))
import cad7d_diagnose as D  # noqa: E402
from cad_curved_models import _doc, _extrude, _k, _revolve, _sketch  # noqa: E402

#: a sphere fit is accepted when every vertex lies within FIT_TOL * R of the fitted sphere
FIT_TOL = 1e-9
#: deviation_mm's margin for torus and free-form tags (placeholder: track B's corpus sets it)
MARGIN = 1.05


def fit_sphere(v):
    """Least-squares centre and radius of points on a sphere, and the largest |v - c| - R in absolute value."""
    a = np.c_[2 * v, np.ones(len(v))]
    sol, *_ = np.linalg.lstsq(a, (v * v).sum(axis=1), rcond=None)
    c = sol[:3]
    r = math.sqrt(sol[3] + c @ c)
    return c, r, float(np.abs(np.linalg.norm(v - c, axis=1) - r).max())


def sphere_depth(nodes, tris):
    """The exact largest distance of a tag's triangles from its fitted sphere, or None when the fit fails."""
    v = nodes[np.unique(tris)]
    c, r, residual = fit_sphere(v)
    if residual > FIT_TOL * r:
        return None, dict(residual=residual, radius=r)
    p = nodes[tris]
    q = T._closest_on_triangles(np.repeat(c[None], len(p), axis=0), p[:, 0], p[:, 1], p[:, 2])
    inward = float((r - np.linalg.norm(q - c, axis=1)).max())
    outward = float((np.linalg.norm(v - c, axis=1) - r).max())
    return max(inward, outward, 0.0), dict(residual=residual, radius=r, inward=inward, outward=outward)


def tag_depth(kind, deviation, nodes, tris):
    """Option (a)'s depth of one curved tag."""
    if kind == "sphere":
        depth, info = sphere_depth(nodes, tris)
        if depth is not None:
            return depth, dict(rule="sphere fit", **info)
        return deviation * MARGIN, dict(rule="sphere fit failed: free-form margin", **info)
    if kind in ("cylinder", "cone"):
        return deviation, dict(rule="deviation_mm")
    return deviation * MARGIN, dict(rule="free-form margin")


# ---- models -----------------------------------------------------------------------------------------

def hemisphere(r):
    ball = _sketch("sketch1", "XY", [("o", (0, 0.1)), ("p", (r + 0.1, 0)), ("q", (0.1, r + 0.2))],
                   [("b1", "o", "p"), ("b2", "q", "o")], arcs=[dict(id="ba", center="o", start="p", end="q")],
                   constraints=[_k("bo", "origin", point="o"), _k("bh", "horizontal", line="b1"),
                                _k("bl", "length", line="b1", value=r), _k("bv", "vertical", line="b2")])
    return _doc([ball, _revolve("revolve2", "sketch1", "body3")]), {"ba": "sphere"}


def cylinder(r, length):
    from cad_curved_models import _circle
    return _doc([_circle("sketch1", "XY", 0, 0, r, "c"), _extrude("extrude2", "sketch1", "body3", length)]), \
        {"crim": "cylinder"}


def kind_of(kinds, tag):
    return kinds.get(tag.rsplit("/", 1)[-1], "free-form")


def pair(doc, kinds, src_h, tgt_h, src_tol=None, tgt_tol=None):
    src, cur_s, faces_s = D.cad(doc, src_h, src_tol)
    tgt, cur_t, faces_t = D.cad(doc, tgt_h, tgt_tol)
    d = float(np.linalg.norm(np.ptp(src.nodes, axis=0)))
    floor = max(1e-6 * d, 1e-6)
    tags = {}
    for name, mesh, cur, faces in (("source", src, cur_s, faces_s), ("target", tgt, cur_t, faces_t)):
        for tag, dev in cur.items():
            depth, info = tag_depth(kind_of(kinds, tag), dev, mesh.nodes, faces[tag])
            tags[f"{name}:{tag.rsplit('/', 1)[-1]}"] = dict(deviation_mm=dev, depth_a=depth, ratio=depth / dev, **info)
    dev_s, dev_t = max(cur_s.values(), default=0.0), max(cur_t.values(), default=0.0)
    a_s = max((v["depth_a"] for k, v in tags.items() if k.startswith("source:")), default=0.0)
    a_t = max((v["depth_a"] for k, v in tags.items() if k.startswith("target:")), default=0.0)
    loc = T.locate(src, tgt.nodes)
    out = loc.tet < 0
    dist = T.boundary_distance(src, tgt.nodes[out]) if out.any() else np.zeros(0)
    dist = dist[0] if isinstance(dist, tuple) else dist
    worst = float(dist.max()) if dist.size else 0.0
    today, option_a = dev_s + dev_t + floor, a_s + a_t + floor
    return dict(source_h=src_h, target_h=tgt_h, source_tol=src_tol, target_tol=tgt_tol,
                source_tets=len(src.tets), target_tets=len(tgt.tets), nodes_outside=int(out.sum()),
                max_outside=worst, dev_source=dev_s, dev_target=dev_t, limit_today=today, covered_today=worst <= today,
                depth_source=a_s, depth_target=a_t, limit_a=option_a, covered_a=worst <= option_a,
                limit_change=option_a / today - 1, max_outside_over_dev_source=worst / dev_s if dev_s else None,
                max_outside_over_depth_source=worst / a_s if a_s else None, tags=tags)


CASES = [
    ("TR6b hemisphere r 5", lambda: hemisphere(5.0), 2.0, 0.2, None, None),
    ("hemisphere r 5, h 2 -> 0.5", lambda: hemisphere(5.0), 2.0, 0.5, None, None),
    ("hemisphere r 5, h 1 -> 0.2", lambda: hemisphere(5.0), 1.0, 0.2, None, None),
    ("hemisphere r 10, h 2 -> 0.3", lambda: hemisphere(10.0), 2.0, 0.3, None, None),
    ("hemisphere r 2, h 1 -> 0.15", lambda: hemisphere(2.0), 1.0, 0.15, None, None),
    ("hemisphere r 5, tol 0.1 -> 0.01, h 2 -> 0.5", lambda: hemisphere(5.0), 2.0, 0.5, 0.1, 0.01),
    ("TR6 cylinder r 10, h 2 tol 0.1 -> h 0.5 tol 0.01", lambda: cylinder(10.0, 20.0), 2.0, 0.5, 0.1, 0.01),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    args = ap.parse_args()
    out = []
    for name, make, sh, th, stol, ttol in CASES:
        doc, kinds = make()
        row = dict(case=name, **pair(doc, kinds, sh, th, stol, ttol))
        out.append(row)
        print(name, "outside", row["nodes_outside"], "max %.6g" % row["max_outside"],
              "today %.6g" % row["limit_today"], row["covered_today"], "a %.6g" % row["limit_a"], row["covered_a"],
              "change %+.2f%%" % (100 * row["limit_change"]), flush=True)
    text = json.dumps(out, indent=1)
    if args.json:
        with open(args.json, "w") as f:
            f.write(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
