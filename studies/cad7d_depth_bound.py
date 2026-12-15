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

The surface kind is the PLC reply's ``curved[].surface`` (plane, cylinder, cone, sphere, torus, other).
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
#: deviation_mm's margin for torus and free-form tags: 1.10, track B's corpus (openphysics-lab 0ea9a2e,
#: worst 1.066 per triangle) and the contract draft (claude/cad7d-contract f0c8f6c6c). Option (a) as a whole
#: awaits the user's approval; this is study code only.
MARGIN = 1.10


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


def cad(doc, h, tol=None):
    """The CAD mesher's mesh in mm, and per curved tag (deviation_mm, surface kind)."""
    from simcase.studio import cad_mesh
    from galerkin.mesh3d import Mesh3D
    prepared, refusal = cad_mesh.prepare(doc, h, tol)
    if refusal:
        raise RuntimeError(refusal)
    built = cad_mesh.build(prepared["solid"], cad_mesh._size_inputs(doc), prepared["settings"])
    entries = cad_mesh.Plc(prepared["solid"]).curved_entries
    mesh = Mesh3D(np.asarray(built["nodes_m"]) * 1e3, np.asarray(built["tetrahedra"]))
    faces = {t: np.asarray(f) for t, f in built["faces"].items()}
    return mesh, {c["tag"]: (float(c["deviation_mm"]), c.get("surface", "other")) for c in entries}, faces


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
    """The ball of the ball cup (TR6b, track B's sphere twin) at radius r."""
    ball = _sketch("sketch1", "XY", [("o", (0, 0.1)), ("p", (r + 0.1, 0)), ("q", (0.1, r + 0.2))],
                   [("b1", "o", "p"), ("b2", "q", "o")], arcs=[dict(id="ba", center="o", start="p", end="q")],
                   constraints=[_k("bo", "origin", point="o"), _k("bh", "horizontal", line="b1"),
                                _k("bl", "length", line="b1", value=r), _k("bv", "vertical", line="b2")])
    return _doc([ball, _revolve("revolve2", "sketch1", "body3")])


def cylinder(r, length):
    from cad_curved_models import _circle
    return _doc([_circle("sketch1", "XY", 0, 0, r, "c"), _extrude("extrude2", "sketch1", "body3", length)])


def capsule(r, length):
    """A cylinder of radius r and length ``length`` along y, capped by a hemisphere (a revolved quarter
    disc on a rectangle): the sphere meets the cylinder along a circle (a seam edge)."""
    pts = [("o", (0.1, 0.1)), ("p", (r + 0.1, 0.1)), ("q", (0.1, r + 0.1)), ("s", (r + 0.1, -length)),
           ("t", (0.1, -length))]
    lines = [("bottom", "t", "s"), ("side", "s", "p"), ("axis", "q", "t")]
    cons = []
    for name, (x, y) in (("o", (0, 0)), ("p", (r, 0)), ("q", (0, r)), ("s", (r, -length)), ("t", (0, -length))):
        cons.append(_k(name + "x", "coordinate", point=name, axis="x", value=x))
        if name != "q":                                 # the arc's radius places q on the axis
            cons.append(_k(name + "y", "coordinate", point=name, axis="y", value=y))
    sk = _sketch("sketch1", "XY", pts, lines, arcs=[dict(id="cap", center="o", start="p", end="q")], constraints=cons)
    return _doc([sk, _revolve("revolve2", "sketch1", "body3")])


def cup():
    """The ball cup's cup alone: a block whose spherical inner face (r 5) is concave."""
    from cad_curved_models import ball_cup
    d = ball_cup()
    d["commands"] = d["commands"][2:]
    return d


def part_fixture(name):
    import copy
    cases = json.loads((Path(__file__).resolve().parents[1] / "tests" / "simcase" / "cad_part_cases.json").read_text())
    return copy.deepcopy(cases["fixtures"][name])


def seam_vertices(faces, tag):
    """The vertices of a tag's triangles that also belong to another tag's (its edges)."""
    own = set(np.unique(faces[tag]).tolist())
    other = set()
    for t, f in faces.items():
        if t != tag:
            other |= set(np.unique(f).tolist())
    return np.array(sorted(own & other), dtype=int)


def residuals(mesh, curved, faces):
    """Per curved tag: its surface kind, the sphere fit's residual over all its vertices and over its seam
    vertices alone (absolute and relative to the fitted radius)."""
    out = {}
    for tag, (dev, kind) in curved.items():
        v = mesh.nodes[np.unique(faces[tag])]
        c, r, res = fit_sphere(v)
        seam = seam_vertices(faces, tag)
        seam_res = float(np.abs(np.linalg.norm(mesh.nodes[seam] - c, axis=1) - r).max()) if len(seam) else None
        out[tag.rsplit("/", 1)[-1]] = dict(surface=kind, vertices=len(v), radius=r, residual=res,
                                           residual_relative=res / r, seam_vertices=len(seam),
                                           seam_residual=seam_res,
                                           seam_residual_relative=seam_res / r if seam_res is not None else None)
    return out


def side(mesh, curved, faces):
    tags, dev, depth = {}, 0.0, 0.0
    for tag, (deviation, kind) in curved.items():
        d, info = tag_depth(kind, deviation, mesh.nodes, faces[tag])
        tags[tag.rsplit("/", 1)[-1]] = dict(surface=kind, deviation_mm=deviation, depth_a=d, ratio=d / deviation, **info)
        dev, depth = max(dev, deviation), max(depth, d)
    return tags, dev, depth


def pair(doc, src_h, tgt_h, src_tol=None, tgt_tol=None):
    src, cur_s, faces_s = cad(doc, src_h, src_tol)
    tgt, cur_t, faces_t = cad(doc, tgt_h, tgt_tol)
    d = float(np.linalg.norm(np.ptp(src.nodes, axis=0)))
    floor = max(1e-6 * d, 1e-6)
    tags_s, dev_s, a_s = side(src, cur_s, faces_s)
    tags_t, dev_t, a_t = side(tgt, cur_t, faces_t)
    loc = T.locate(src, tgt.nodes)
    out = loc.tet < 0
    boundary = T.Boundary(src)
    dist, _, face = boundary.nearest(tgt.nodes[out]) if out.any() else (np.zeros(0), None, np.zeros(0, int))
    worst = float(dist.max()) if dist.size else 0.0
    # each outside node by the PLC tag of its nearest source boundary face, against that tag's own depth
    tag_of = {tuple(sorted(t)): tag.rsplit("/", 1)[-1] for tag, f in faces_s.items() for t in f.tolist()}
    names = [tag_of.get(tuple(sorted(boundary.faces[i].tolist())), "?") for i in face]
    by_tag = {}
    for name in sorted(set(names)):
        m = np.array([n == name for n in names])
        own = tags_s.get(name)
        by_tag[name] = dict(nodes=int(m.sum()), max_outside=float(dist[m].max()),
                            surface=own["surface"] if own else "plane",
                            over_tag_depth=float(dist[m].max()) / own["depth_a"] if own else None,
                            over_tag_deviation=float(dist[m].max()) / own["deviation_mm"] if own else None)
    # the conservative transfer's quadrature points, with a limit that refuses nothing
    con = T.transfer_conservative(src, np.ones(len(src.tets)), tgt, outside_distance_limit=10.0 * (a_s + a_t) + 1.0)
    today, option_a = dev_s + dev_t + floor, a_s + a_t + floor
    ratio = lambda x, y: x / y if y else None
    return dict(source_h=src_h, target_h=tgt_h, source_tol=src_tol, target_tol=tgt_tol,
                source_tets=len(src.tets), target_tets=len(tgt.tets), nodes_outside=int(out.sum()),
                max_outside=worst, points_outside=con.points_outside, max_outside_points=con.max_outside,
                dev_source=dev_s, dev_target=dev_t, limit_today=today, covered_today=worst <= today,
                points_covered_today=con.max_outside <= today,
                depth_source=a_s, depth_target=a_t, limit_a=option_a, covered_a=worst <= option_a,
                points_covered_a=con.max_outside <= option_a, limit_change=option_a / today - 1,
                max_outside_over_dev_source=ratio(worst, dev_s), max_outside_over_depth_source=ratio(worst, a_s),
                points_over_limit_a=ratio(con.max_outside, option_a),
                outside_by_tag=by_tag, tags_source=tags_s, tags_target=tags_t,
                fit_source=residuals(src, cur_s, faces_s), fit_target=residuals(tgt, cur_t, faces_t))


CASES = [
    # convex sphere meeting a plane (TR6b, B's twin), both directions and other sizes
    ("TR6b hemisphere r 5, h 2 -> 0.2", lambda: hemisphere(5.0), 2.0, 0.2, None, None),
    ("hemisphere r 5, h 0.2 -> 2 (fine source)", lambda: hemisphere(5.0), 0.2, 2.0, None, None),
    ("hemisphere r 5, h 2 -> 0.5", lambda: hemisphere(5.0), 2.0, 0.5, None, None),
    ("hemisphere r 5, h 1 -> 0.2", lambda: hemisphere(5.0), 1.0, 0.2, None, None),
    ("hemisphere r 10, h 2 -> 0.3", lambda: hemisphere(10.0), 2.0, 0.3, None, None),
    ("hemisphere r 2, h 1 -> 0.15", lambda: hemisphere(2.0), 1.0, 0.15, None, None),
    ("hemisphere r 5, tol 0.1 -> 0.01, h 2 -> 0.5", lambda: hemisphere(5.0), 2.0, 0.5, 0.1, 0.01),
    # concave spheres: the shell's inner sphere (r 5, with its outer r 10) and the cup's inner face
    ("shell r 5 / 10, h 2 -> 0.5", lambda: part_fixture("shell"), 2.0, 0.5, None, None),
    ("shell r 5 / 10, h 0.5 -> 2 (fine source)", lambda: part_fixture("shell"), 0.5, 2.0, None, None),
    ("cup (concave r 5), h 2 -> 0.3", cup, 2.0, 0.3, None, None),
    ("cup (concave r 5), h 0.3 -> 2 (fine source)", cup, 0.3, 2.0, None, None),
    # a sphere meeting a cylinder along a seam
    ("capsule r 5, h 2 -> 0.3", lambda: capsule(5.0, 6.0), 2.0, 0.3, None, None),
    ("capsule r 5, h 0.3 -> 2 (fine source)", lambda: capsule(5.0, 6.0), 0.3, 2.0, None, None),
    # torus (the groove, concave) with cylinders: the free-form margin, and wrong-surface fits
    ("groove (torus + cylinders), h 1 -> 0.25", lambda: part_fixture("c9_groove"), 1.0, 0.25, None, None),
    ("TR6 cylinder r 10, h 2 tol 0.1 -> h 0.5 tol 0.01", lambda: cylinder(10.0, 20.0), 2.0, 0.5, 0.1, 0.01),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    ap.add_argument("--only", help="run the cases whose name contains this text")
    args = ap.parse_args()
    out = []
    for name, make, sh, th, stol, ttol in CASES:
        if args.only and args.only not in name:
            continue
        row = dict(case=name, **pair(make(), sh, th, stol, ttol))
        out.append(row)
        print(name, "| nodes out", row["nodes_outside"], "max %.6g" % row["max_outside"],
              "/depth_s %s" % (None if row["max_outside_over_depth_source"] is None else "%.4f" % row["max_outside_over_depth_source"]),
              "| points max %.6g" % row["max_outside_points"],
              "| today %.6g %s %s" % (row["limit_today"], row["covered_today"], row["points_covered_today"]),
              "| a %.6g %s %s" % (row["limit_a"], row["covered_a"], row["points_covered_a"]),
              "| %+.2f%%" % (100 * row["limit_change"]), flush=True)
        for tag, v in row["outside_by_tag"].items():
            print("    %-8s %-9s nodes %6d max %.6g /tag depth %s /deviation_mm %s" % (
                tag, v["surface"], v["nodes"], v["max_outside"],
                None if v["over_tag_depth"] is None else "%.4f" % v["over_tag_depth"],
                None if v["over_tag_deviation"] is None else "%.4f" % v["over_tag_deviation"]), flush=True)
        if args.json:
            with open(args.json, "w") as f:
                json.dump(out, f, indent=1)
    if not args.json:
        print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
