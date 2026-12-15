# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD stage 7d prototype measurements in the schemes of case TR3b (cad_document_v15.md sections 9.3 and
13): a coaxial cylindrical shell, radii a = 5 and b = 10 mm, length L = 10 mm, conductivity sigma = 1,
V = 1 between its inner and outer faces. Lengths in mm throughout (densities in units of sigma V^2/mm^2).

The source density is the electric solve's: a P1 Laplace problem on the electric mesh (galerkin's
assembly, phi = V on r = a and 0 on r = b), q = sigma |grad phi|^2 per tetrahedron. It is moved onto the
heat mesh with galerkin.coupling.transfer3d.transfer_conservative.

- Scheme S: electric fixed at h 1 mm, heat at h 1, 0.5 and 0.25 mm.
- Scheme B: electric at h 2, 1 and 0.5 mm, heat at 0.7 times each.

Reported per level: the source total against P = 2 pi sigma L V^2 / ln(b/a); the raw total's relative
error and the rescaled one; the L1 distances between the raw target density and (S) the source density,
(B) the closed form q = sigma (V / ln(b/a))^2 / r^2. Both distances are integrated over the target mesh by
the degree-2 rule on 8 sub-tetrahedra (32 points per tetrahedron), the source density counted as 0 at a
point outside the source mesh (as TR3b counts it). TR3b itself integrates exactly over the intersections
of target and source tetrahedra; this quadrature is an approximation of that. Also: the target nodes and
quadrature points outside the source and the largest distance, against section 9.4's limit; time.

Run from the repository root: python studies/cad7d_tr3b_measure.py [--json out.json] [--skip-finest]
"""
import argparse
import json
import math
import time

import numpy as np
import scipy.sparse.linalg as spla

import meshloom
from meshloom import builder
from galerkin.mesh3d import Mesh3D
from galerkin.interop import from_mesher
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.core.tets import tet_gradients
from galerkin.coupling import transfer3d as T

A, B, LEN, SIGMA, V = 5.0, 10.0, 10.0, 1.0, 1.0
P = 2 * math.pi * SIGMA * LEN * V ** 2 / math.log(B / A)


def q_exact(x):
    r = np.hypot(x[:, 0], x[:, 1])
    return SIGMA * (V / math.log(B / A)) ** 2 / r ** 2


def shell(h):
    outer = builder.cylinder_side((0.0, 0.0), B, [0.0, LEN], h)
    inner = builder.cylinder_side((0.0, 0.0), A, [0.0, LEN], h)
    n = len(outer["points"])
    pts = np.vstack([outer["points"], inner["points"]])
    facets = [[list(t)] for t in outer["triangles"]]
    facets += [[list(t[::-1] + n)] for t in inner["triangles"]]
    o0, o1 = outer["rings"][0], outer["rings"][-1]
    i0, i1 = inner["rings"][0] + n, inner["rings"][-1] + n
    facets += [[list(o0[::-1]), list(i0)], [list(o1), list(i1[::-1])]]
    raw = meshloom.generate3d(pts, facets, h=h, region_points=[((0.5 * (A + B), 0.0, 0.5 * LEN), "shell")])
    mesh = from_mesher(raw)
    return Mesh3D(mesh.nodes, mesh.tets)          # one body


def side_deviation(r, h):
    """The largest distance of the side triangles from the exact cylinder, at their centroids and edge
    midpoints, as the worker measures deviation_mm (cad_document_v6.md). The triangles join staggered
    rings, so they sag deeper than the sagitta of the polygonal circle."""
    side = builder.cylinder_side((0.0, 0.0), r, [0.0, LEN], h)
    tri = np.asarray(side["points"])[np.asarray(side["triangles"])]
    worst = 0.0
    for w in ((1 / 3, 1 / 3, 1 / 3), (0.5, 0.5, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5)):
        x = np.einsum("j,tjk->tk", np.array(w), tri)
        worst = max(worst, float(np.abs(r - np.hypot(x[:, 0], x[:, 1])).max()))
    return worst


def deviation(h):
    """The larger deviation of the two cylinder sides."""
    return max(side_deviation(r, h) for r in (A, B))


def limit(hs, ht):
    d = math.sqrt((2 * B) ** 2 + (2 * B) ** 2 + LEN ** 2)
    return deviation(hs) + deviation(ht) + max(1e-6 * d, 1e-6)


def electric(mesh):
    """phi = V on r = a, 0 on r = b, P1; the density sigma |grad phi|^2 per tetrahedron."""
    r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    inner, outer = np.abs(r - A) <= 1e-9 * A, np.abs(r - B) <= 1e-9 * B
    k = assemble_stiffness_3d(mesh, SIGMA).tocsr()
    phi = np.zeros(mesh.num_nodes)
    phi[inner] = V
    fixed = inner | outer
    free = ~fixed
    rhs = -k[free][:, fixed] @ phi[fixed]
    phi[free] = spla.spsolve(k[free][:, free].tocsc(), rhs)
    g, _ = tet_gradients(mesh)
    grad = np.einsum("ta,tad->td", phi[mesh.tets], g)
    return SIGMA * (grad ** 2).sum(axis=1), phi


def fine_rule():
    sub = np.eye(4)[None]
    m = lambda v, i, j: 0.5 * (v[:, i] + v[:, j])
    v = sub
    kids = [(v[:, 0], m(v, 0, 1), m(v, 0, 2), m(v, 0, 3)), (m(v, 0, 1), v[:, 1], m(v, 1, 2), m(v, 1, 3)),
            (m(v, 0, 2), m(v, 1, 2), v[:, 2], m(v, 2, 3)), (m(v, 0, 3), m(v, 1, 3), m(v, 2, 3), v[:, 3]),
            (m(v, 0, 1), m(v, 0, 2), m(v, 0, 3), m(v, 1, 3)), (m(v, 0, 1), m(v, 0, 2), m(v, 1, 2), m(v, 1, 3)),
            (m(v, 0, 2), m(v, 0, 3), m(v, 1, 3), m(v, 2, 3)), (m(v, 0, 2), m(v, 1, 2), m(v, 1, 3), m(v, 2, 3))]
    sub = np.concatenate([np.stack(k, axis=1) for k in kids])
    pts = np.einsum("qa,sab->sqb", T.RULE2[0], sub).reshape(-1, 4)
    return pts, np.tile(T.RULE2[1], len(sub)) / len(sub)


def l1(src, q_src, tgt, raw):
    pts, wts = fine_rule()
    vol = T.volumes(tgt)
    index = T.SourceIndex(src)
    to_source = to_exact = 0.0
    chunk = max(1, 65536 // len(pts))
    for s in range(0, len(tgt.tets), chunk):
        x = np.einsum("qa,tab->tqb", pts, tgt.nodes[tgt.tets[s:s + chunk]]).reshape(-1, 3)
        loc = index.locate(x)
        qs = np.where(loc.tet >= 0, q_src[np.maximum(loc.tet, 0)], 0.0)
        r = np.repeat(raw[s:s + chunk], len(pts))
        w = (vol[s:s + chunk, None] * wts).ravel()
        to_source += float(w @ np.abs(r - qs))
        to_exact += float(w @ np.abs(r - q_exact(x)))
    return to_source, to_exact


def level(hs, ht, cache):
    if hs not in cache:
        src = shell(hs)
        q, _ = electric(src)
        cache[hs] = (src, q)
    src, q = cache[hs]
    tgt = shell(ht)
    lim = limit(hs, ht)
    t0 = time.perf_counter()
    out = T.transfer_conservative(src, q, tgt, outside_distance_limit=lim)
    t1 = time.perf_counter()
    nodes = T.interpolate_p1(src, np.zeros(src.num_nodes), tgt, outside_distance_limit=lim)
    d_src, d_exact = l1(src, q, tgt, out.raw)
    return dict(h_electric=hs, h_heat=ht, electric_tets=len(src.tets), heat_tets=len(tgt.tets),
                source_total=out.total_source, source_vs_P=(out.total_source - P) / P,
                relative_error_raw=out.relative_error_raw, relative_error=out.relative_error,
                l1_raw_vs_source=d_src, l1_raw_vs_q=d_exact,
                nodes_outside=nodes.nodes_outside, max_outside_nodes_mm=nodes.max_outside,
                points_outside=out.points_outside, max_outside_points_mm=out.max_outside, limit_mm=lim,
                transfer_s=t1 - t0)


def orders(rows, hkey, keys):
    for a, b in zip(rows, rows[1:]):
        for key in keys:
            if a[key] and b[key]:
                b[f"order_{key}"] = math.log(abs(a[key]) / abs(b[key])) / math.log(a[hkey] / b[hkey])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json")
    ap.add_argument("--skip-finest", action="store_true")
    args = ap.parse_args()
    cache = {}
    s_levels = [1.0, 0.5] + ([] if args.skip_finest else [0.25])
    scheme_s = [level(1.0, ht, cache) for ht in s_levels]
    orders(scheme_s, "h_heat", ["l1_raw_vs_source", "relative_error_raw"])
    b_levels = [2.0, 1.0] + ([] if args.skip_finest else [0.5])
    scheme_b = [level(hs, 0.7 * hs, cache) for hs in b_levels]
    orders(scheme_b, "h_electric", ["source_vs_P", "l1_raw_vs_q", "relative_error_raw"])
    out = dict(P=P, scheme_S=scheme_s, scheme_B=scheme_b)
    text = json.dumps(out, indent=1)
    print(text)
    if args.json:
        with open(args.json, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
