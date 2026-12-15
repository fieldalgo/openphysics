# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD stage 7d prototype measurements: field transfer between two independent tetrahedral meshes
(galerkin.coupling.transfer3d, cad_document_v15.md section 9).

Geometries: a unit box and a cylinder (radius 0.5, height 1), meshed by meshloom.
- Interpolation (section 9.2): a linear field, whose transfer must be exact to 1e-12 relative; and
  u = sin(2x) cos(3y) exp(z), sampled on the source nodes, whose nodal maximum error at the target
  nodes should fall at order 2 as the source size h_s shrinks (target at 0.83 h_s, an independent mesh).
- Conservative transfer (section 9.3) of q = 1 + 0.5 sin(2x) cos(3y) exp(z), sampled at the source
  tetrahedra's centroids (a P0 density), in the contract's two schemes: the source fixed and the target
  refined, and both refined at a fixed ratio. Reported: the L1 distance between the raw target density
  and the source density, and between it and q itself (both integrated on the target with 256 points per
  tetrahedron, each located in the source), and the raw total's relative error. A uniform density must
  move exactly.
- Points outside (section 9.4): for the cylinder at a coarse source against a fine target, how many
  target nodes and quadrature points lie outside the source and how far, against the contract's limit
  dev_source + dev_target + max(1e-6 d, 1e-6 mm), the deviations being the side triangles' largest
  distances from the exact cylinder at centroids and edge midpoints (lengths here in the meshes' own unit, taken as mm for the 1e-6 mm term).
- With --timing, the time and peak memory (resource ru_maxrss, the whole process) of an interpolation
  and a conservative transfer at about 100k and 300k target tetrahedra.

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


def u_field(x):
    return np.sin(2 * x[:, 0]) * np.cos(3 * x[:, 1]) * np.exp(x[:, 2])


def q_field(x):
    return 1.0 + 0.5 * u_field(x)


def linear(x):
    return 2.0 + 3.0 * x[:, 0] - 1.0 * x[:, 1] + 0.5 * x[:, 2]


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


MAKE = {"box": box, "cylinder": cylinder}


def side_deviation(r, h):
    """The largest distance of the side triangles from the exact cylinder, at their centroids and edge
    midpoints, as the worker measures deviation_mm (cad_document_v6.md). The triangles join staggered
    rings, so they sag deeper than the sagitta of the polygonal circle."""
    side = builder.cylinder_side((0.0, 0.0), r, [0.0, 1.0], h)
    tri = np.asarray(side["points"])[np.asarray(side["triangles"])]
    worst = 0.0
    for w in ((1 / 3, 1 / 3, 1 / 3), (0.5, 0.5, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5)):
        x = np.einsum("j,tjk->tk", np.array(w), tri)
        worst = max(worst, float(np.abs(r - np.hypot(x[:, 0], x[:, 1])).max()))
    return worst


def deviation(kind, h):
    """The largest deviation of the mesh's curved faces from the exact surface."""
    return side_deviation(0.5, h) if kind == "cylinder" else 0.0


def limit(kind, hs, ht):
    return deviation(kind, hs) + deviation(kind, ht) + max(1e-6 * math.sqrt(3.0 if kind == "box" else 2.0), 1e-6)


# ---- a fine rule on the target: the degree-2 rule on 4**... Bey sub-tetrahedra -------------------------

def _subdivide(v):
    m = lambda i, j: 0.5 * (v[:, i] + v[:, j])
    m01, m02, m03, m12, m13, m23 = m(0, 1), m(0, 2), m(0, 3), m(1, 2), m(1, 3), m(2, 3)
    kids = [(v[:, 0], m01, m02, m03), (m01, v[:, 1], m12, m13), (m02, m12, v[:, 2], m23), (m03, m13, m23, v[:, 3]),
            (m01, m02, m03, m13), (m01, m02, m12, m13), (m02, m03, m13, m23), (m02, m12, m13, m23)]
    return np.concatenate([np.stack(k, axis=1) for k in kids])


def fine_rule(refine=2):
    sub = np.eye(4)[None]
    for _ in range(refine):
        sub = _subdivide(sub)
    pts = np.einsum("qa,sab->sqb", T.RULE2[0], sub).reshape(-1, 4)
    return pts, np.tile(T.RULE2[1], len(sub)) / len(sub)


def l1_distances(src, q_src, tgt, raw, lim):
    """The L1 distances over the target between the raw target density and (a) the source density,
    (b) the closed-form q, each by the fine rule with every point located in the source."""
    pts, wts = fine_rule(2)
    vol = T.volumes(tgt)
    prepared = T.Source(src)
    da = db = 0.0
    chunk = max(1, 65536 // len(pts))
    for s in range(0, len(tgt.tets), chunk):
        c = tgt.nodes[tgt.tets[s:s + chunk]]
        x = np.einsum("qa,tab->tqb", pts, c).reshape(-1, 3)
        tet, _, _ = T.evaluate_at(prepared, x, np.zeros(len(x), dtype=np.int64), limit=lim)
        r = np.repeat(raw[s:s + chunk], len(pts))
        w = (vol[s:s + chunk, None] * wts).ravel()
        da += float(w @ np.abs(r - q_src[tet]))
        db += float(w @ np.abs(r - q_field(x)))
    return da, db


def interpolation(kind, hs_list):
    rows = []
    for hs in hs_list:
        src, tgt = MAKE[kind](hs), MAKE[kind](0.83 * hs)
        lim = limit(kind, hs, 0.83 * hs)
        lin = T.interpolate_p1(src, linear(src.nodes), tgt, outside_distance_limit=lim)
        # exactness holds where the node is inside the source; a node moved onto the boundary takes the
        # value at the boundary point, which the linear field gives there
        inside = np.ones(tgt.num_nodes, dtype=bool)
        if lin.nodes_outside:
            loc = T.locate(src, tgt.nodes)
            inside = loc.tet >= 0
        rel = float(np.abs(lin.values - linear(tgt.nodes))[inside].max() / np.abs(linear(tgt.nodes)).max())
        smooth = T.interpolate_p1(src, u_field(src.nodes), tgt, outside_distance_limit=lim)
        err = np.abs(smooth.values - u_field(tgt.nodes))
        rows.append(dict(h_source=hs, source_tets=len(src.tets), target_tets=len(tgt.tets),
                         linear_rel_inside=rel, nodal_max_error=float(err[inside].max()),
                         nodes_outside=lin.nodes_outside, max_outside=lin.max_outside, limit=lim))
    for a, b in zip(rows, rows[1:]):
        b["order"] = order(a["nodal_max_error"], b["nodal_max_error"], a["h_source"], b["h_source"])
    return rows


def order(ea, eb, ha, hb):
    """Observed order between two levels; None when an error is zero (identical meshes transfer exactly)."""
    if ea <= 0.0 or eb <= 0.0:
        return None
    return math.log(ea / eb) / math.log(ha / hb)


def conservative(kind, pairs):
    rows = []
    for hs, ht in pairs:
        src, tgt = MAKE[kind](hs), MAKE[kind](ht)
        lim = limit(kind, hs, ht)
        c = src.nodes[src.tets].mean(axis=1)
        q_src = q_field(c)
        out = T.transfer_conservative(src, q_src, tgt, outside_distance_limit=lim)
        uniform = T.transfer_conservative(src, np.full(len(src.tets), 2.5), tgt, outside_distance_limit=lim)
        da, db = l1_distances(src, q_src, tgt, out.raw, lim)
        rows.append(dict(h_source=hs, h_target=ht, source_tets=len(src.tets), target_tets=len(tgt.tets),
                         l1_raw_vs_source=da, l1_raw_vs_q=db, relative_error_raw=out.relative_error_raw,
                         relative_error=out.relative_error, uniform_max_dev=float(np.abs(uniform.raw - 2.5).max()),
                         uniform_rel_raw=uniform.relative_error_raw,
                         points_outside=out.points_outside, max_outside=out.max_outside, limit=lim))
    for a, b in zip(rows, rows[1:]):
        hk = "h_target" if a["h_source"] == b["h_source"] else "h_source"
        for key in ("l1_raw_vs_source", "l1_raw_vs_q"):
            b[f"order_{key}"] = order(a[key], b[key], a[hk], b[hk])
    return rows


def outside(hs, ht):
    src, tgt = cylinder(hs), cylinder(ht)
    lim = limit("cylinder", hs, ht)
    loc = T.locate(src, tgt.nodes)
    out = loc.tet < 0
    d = T.boundary_distance(src, tgt.nodes[out]) if out.any() else np.zeros(0)
    conserved = T.transfer_conservative(src, np.ones(len(src.tets)), tgt, outside_distance_limit=lim)
    return dict(h_source=hs, h_target=ht, target_nodes=tgt.num_nodes, nodes_outside=int(out.sum()),
                max_distance=float(d.max()) if d.size else 0.0, limit=lim,
                dev_source=deviation("cylinder", hs), dev_target=deviation("cylinder", ht),
                quadrature_points_outside=conserved.points_outside, quadrature_max_distance=conserved.max_outside)


def timing(hs_list):
    out = []
    for h in hs_list:
        src, tgt = box(h * 1.1), box(h)
        t0 = time.perf_counter()
        prepared = T.Source(src)
        prepared.index(0)
        t1 = time.perf_counter()
        T.interpolate_p1(src, u_field(src.nodes), tgt, outside_distance_limit=0.0, prepared=prepared)
        t2 = time.perf_counter()
        T.transfer_conservative(src, q_field(src.nodes[src.tets].mean(axis=1)), tgt, outside_distance_limit=0.0, prepared=prepared)
        t3 = time.perf_counter()
        out.append(dict(h=h, source_tets=len(src.tets), target_tets=len(tgt.tets), target_nodes=tgt.num_nodes,
                        index_s=t1 - t0, interpolate_s=t2 - t1, conservative_s=t3 - t2,
                        peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--json")
    args = ap.parse_args()
    out = {}

    def keep(key, value):
        out[key] = value
        print(key, "done", flush=True)
        if args.json:
            with open(args.json, "w") as f:
                json.dump(out, f, indent=1)

    for kind in ("box", "cylinder"):
        keep(f"{kind}_interpolation", interpolation(kind, [0.2, 0.1, 0.05]))
        keep(f"{kind}_conservative_target_refined", conservative(kind, [(0.1, 0.1), (0.1, 0.05), (0.1, 0.025)]))
        keep(f"{kind}_conservative_both_refined", conservative(kind, [(0.2, 0.166), (0.1, 0.083), (0.05, 0.0415)]))
    keep("cylinder_outside", [outside(0.2, 0.05), outside(0.1, 0.025)])
    if args.timing:
        keep("timing", timing([0.03, 0.021]))
    text = json.dumps(out, indent=1)
    print(text)
    if args.json:
        with open(args.json, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
