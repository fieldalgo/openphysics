# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""CAD stage 7d diagnostics for the transfer prototype (galerkin.coupling.transfer3d), on meshes from
the CAD mesher (simcase.studio.cad_mesh, the pinned worker) as well as meshloom directly.

interp: TR2's slab (cad_document_v15.md section 13): length L = 10 mm along x, 5 x 5 mm, a uniform
  source q with T = 0 on both x faces, so T = q x (L - x) / (2 k); q / (2 k) = 1 here. Heat at h 2, 1,
  0.5 and 0.25 mm, structure at 0.65 times each, both from the CAD mesher. Also meshloom's unit box
  (the earlier study's meshes) with the same quadratic, T = x (1 - x). Per level:
  - the source mesh's largest edge and circumradius, and orders against those as well as nominal h;
  - the nodal maximum, 99th percentile and RMS error of the transferred temperature against the
    closed form, and of the interpolation alone (the exact nodal values transferred);
  - the interpolation alone against its closed form per node: for a quadratic in x with f'' = -2,
    the P1 interpolant minus f at a point of barycentric weights l_i in a source tetrahedron with
    vertex abscissae x_i is -sum_i l_i (x_i - xbar)^2, xbar the point's abscissa (exact, no remainder);
    its largest magnitude over a tetrahedron is (its x extent)^2 / 4, at the midpoint of the edge
    joining its extreme abscissae, so the mesh's largest x extent sets the ceiling of the nodal error;
  - the node with the largest error: on the boundary or not, outside the source or not, its source
    tetrahedron's largest edge, circumradius and radius ratio (3 r_in / R, 1 for the regular tet).
shell: TR3b scheme B on the CAD mesher's coaxial shell (a 5, b 10, L 10 mm), electric at h 2, 1 and 0.5
  mm, heat at 0.7 times; once without a curve tolerance and once with it scaled as h^2 (0.0125 h^2 mm).
  Reports each level's PLC deviation_mm, the source total against P with orders, and the transfers'
  outside nodes against the limit from the PLCs' deviation_mm. Also the true depth of every curved
  boundary triangle of the mesh (at its centroid and edge midpoints) against the PLC's deviation_mm.

Needs OPENPHYSICS_CAD_WORKER (a worker of this checkout's protocol) and the compiled mesher.
tr2: TR2 exactly as registered (claude/cad7d-acceptance-2 @ cff2334): the 20 x 10 x 5 mm plate held at both
  x faces, heat at h 2, 1 and 0.5 mm and structure at 1.3, 0.65 and 0.325 mm, CAD mesher defaults; the same
  measures as interp.

Run from the repository root: python studies/cad7d_diagnose.py {interp,shell,tr2} [--json out.json]
"""
import argparse
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse.linalg as spla

import meshloom
from galerkin.mesh3d import Mesh3D
from galerkin.interop import from_mesher
from galerkin.assembly3d import assemble_stiffness_3d
from galerkin.core.tets import tet_gradients
from galerkin.coupling import transfer3d as T
from simcase.studio import cad_mesh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests" / "simcase" / "lib"))
from cad_curved_models import _circle, _doc, _extrude, _rect  # noqa: E402


# ---- meshes --------------------------------------------------------------------------------------

def cad(doc, h, tol=None):
    """The CAD mesher's tetrahedra of ``doc`` in millimetres, and the PLC's deviation_mm per curved tag."""
    prepared, refusal = cad_mesh.prepare(doc, h, tol)
    if refusal:
        raise RuntimeError(refusal)
    built = cad_mesh.build(prepared["solid"], cad_mesh._size_inputs(doc), prepared["settings"])
    curved = cad_mesh.Plc(prepared["solid"]).curved
    mesh = Mesh3D(np.asarray(built["nodes_m"]) * 1e3, np.asarray(built["tetrahedra"]))
    return mesh, curved, {t: np.asarray(f) for t, f in built["faces"].items()}


def slab_doc(length=10.0, side=5.0):
    return _doc([_rect("sketch1", "XY", 0, 0, length, side, "a"), _extrude("extrude2", "sketch1", "body3", side)])


A, B, LEN, SIGMA, V = 5.0, 10.0, 10.0, 1.0, 1.0
P = 2 * math.pi * SIGMA * LEN * V ** 2 / math.log(B / A)


def shell_doc():
    sketch = _circle("sketch1", "XY", 0, 0, B, "o")
    inner = _circle("x", "XY", 0, 0, A, "i")
    for key in ("points", "circles", "constraints"):
        sketch[key] += inner[key]
    return _doc([sketch, _extrude("extrude2", "sketch1", "body3", LEN)])


def plate_doc():
    """The 20 x 10 x 5 mm plate of TR2 (tests/simcase/cad_physics_cases.json fixture "plate", track E's
    runner on claude/cad7d-acceptance-2 @ cff2334): x in [0, 20], y in [0, 10], z in [0, 5] mm."""
    pts = [("a", (0.4, -0.2)), ("b", (20.7, 0.9)), ("c", (19.4, 10.3)), ("d", (-0.5, 9.2))]
    lines = [("bottom", "a", "b"), ("right", "b", "c"), ("top", "c", "d"), ("left", "d", "a")]
    from cad_curved_models import _k, _sketch
    sketch = _sketch("sketch1", "XY", pts, lines, constraints=[
        _k("origin", "origin", point="a"), _k("align-bottom", "horizontal", line="bottom"),
        _k("align-right", "vertical", line="right"), _k("align-top", "horizontal", line="top"),
        _k("align-left", "vertical", line="left"), _k("width", "length", line="bottom", value=20),
        _k("height", "length", line="right", value=10)])
    return _doc([sketch, _extrude("extrude2", "sketch1", "body3", 5)])


def meshloom_box(h):
    pts = np.array([[x, y, z] for z in (0.0, 1.0) for y in (0.0, 1.0) for x in (0.0, 1.0)])
    i = lambda x, y, z: x + 2 * y + 4 * z
    quads = [[i(0, 0, 0), i(0, 1, 0), i(1, 1, 0), i(1, 0, 0)], [i(0, 0, 1), i(1, 0, 1), i(1, 1, 1), i(0, 1, 1)],
             [i(0, 0, 0), i(1, 0, 0), i(1, 0, 1), i(0, 0, 1)], [i(1, 0, 0), i(1, 1, 0), i(1, 1, 1), i(1, 0, 1)],
             [i(1, 1, 0), i(0, 1, 0), i(0, 1, 1), i(1, 1, 1)], [i(0, 1, 0), i(0, 0, 0), i(0, 0, 1), i(0, 1, 1)]]
    return from_mesher(meshloom.generate3d(pts, [[q] for q in quads], h=h))


# ---- shape measures ------------------------------------------------------------------------------

EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def shapes(nodes, tets):
    """Per tetrahedron: largest edge, circumradius, radius ratio 3 r_in / R."""
    p = nodes[tets]
    edge = np.stack([np.linalg.norm(p[:, j] - p[:, i], axis=1) for i, j in EDGES], axis=1).max(axis=1)
    a, b, c = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]
    vol6 = np.abs(np.einsum("ij,ij->i", a, np.cross(b, c)))
    num = (np.einsum("ij,ij->i", a, a)[:, None] * np.cross(b, c) + np.einsum("ij,ij->i", b, b)[:, None] * np.cross(c, a)
           + np.einsum("ij,ij->i", c, c)[:, None] * np.cross(a, b))
    circum = np.linalg.norm(num, axis=1) / (2 * vol6)
    faces = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]
    area = sum(0.5 * np.linalg.norm(np.cross(p[:, j] - p[:, i], p[:, k] - p[:, i]), axis=1) for i, j, k in faces)
    r_in = 3 * (vol6 / 6) / area
    return edge, circum, 3 * r_in / circum


def boundary_nodes(mesh):
    faces, _ = T.boundary_faces(mesh)
    mask = np.zeros(mesh.num_nodes, dtype=bool)
    mask[faces.ravel()] = True
    return mask


# ---- interp ----------------------------------------------------------------------------------------

def heat_solve(mesh, length):
    """P1 for -T'' = 2 (q / k = 2) with T = 0 on x = 0 and x = length: exact T = x (length - x)."""
    k = assemble_stiffness_3d(mesh, 1.0).tocsr()
    _, vol = tet_gradients(mesh)
    rhs = np.zeros(mesh.num_nodes)
    np.add.at(rhs, mesh.tets.ravel(), np.repeat(2.0 * vol / 4.0, 4))
    x = mesh.nodes[:, 0]
    fixed = (np.abs(x) <= 1e-9 * length) | (np.abs(x - length) <= 1e-9 * length)
    t = np.zeros(mesh.num_nodes)
    free = ~fixed
    t[free] = spla.spsolve(k[free][:, free].tocsc(), rhs[free] - k[free][:, fixed] @ t[fixed])
    return t


def stats(err):
    a = np.abs(err)
    return dict(max=float(a.max()), p99=float(np.percentile(a, 99)), rms=float(np.sqrt((a ** 2).mean())))


def interp_level(src, tgt, length, h_s, h_t):
    exact = lambda m: m.nodes[:, 0] * (length - m.nodes[:, 0])
    d = float(np.linalg.norm(np.ptp(src.nodes, axis=0)))
    lim = max(1e-6 * d, 1e-6)
    prepared = T.Source(src)
    tet, bary, dist = T.evaluate_at(prepared, tgt.nodes, np.zeros(tgt.num_nodes, dtype=np.int64), limit=lim)
    solved = heat_solve(src, length)
    moved = T.interpolate_p1(src, solved, tgt, outside_distance_limit=lim, prepared=prepared).values
    alone = T.interpolate_p1(src, exact(src), tgt, outside_distance_limit=lim, prepared=prepared).values
    xs = src.nodes[src.tets[tet], 0]                   # (N, 4) source vertex abscissae
    xbar = (bary * xs).sum(axis=1)                     # the located point's abscissa (the node's if inside)
    closed = -(bary * (xs - xbar[:, None]) ** 2).sum(axis=1) + exact_x(xbar, length) - exact_x(tgt.nodes[:, 0], length)
    e_total, e_alone = moved - exact(tgt), alone - exact(tgt)
    edge, circum, ratio = shapes(src.nodes, src.tets)
    worst = int(np.argmax(np.abs(e_total)))
    worst_alone = int(np.argmax(np.abs(e_alone)))
    on_boundary = boundary_nodes(tgt)

    def node(i):
        t = int(tet[i])
        return dict(node=i, boundary=bool(on_boundary[i]), outside_mm=float(dist[i]), x=float(tgt.nodes[i, 0]),
                    source_tet_edge=float(edge[t]), source_tet_circumradius=float(circum[t]),
                    source_tet_radius_ratio=float(ratio[t]),
                    source_tet_x_extent=float(np.ptp(xs[i])))
    extent = np.ptp(src.nodes[src.tets, 0], axis=1)
    ceiling = extent ** 2 / 4
    return dict(h_source=h_s, h_target=h_t, source_tets=len(src.tets), target_tets=len(tgt.tets),
                ceiling_max=float(ceiling.max()), ceiling_p99=float(np.percentile(ceiling, 99)),
                alone_max_over_ceiling=float(np.abs(e_alone).max() / ceiling.max()),
                source_max_edge=float(edge.max()), source_max_circumradius=float(circum.max()),
                source_min_radius_ratio=float(ratio.min()),
                source_solve_error=stats(solved - exact(src)), transferred=stats(e_total),
                interpolation_alone=stats(e_alone),
                alone_vs_closed_form=float(np.abs(e_alone - closed).max() / np.abs(exact(src)).max()),
                nodes_outside=int((dist > 0).sum()), worst=node(worst), worst_alone=node(worst_alone))


def exact_x(x, length):
    return x * (length - x)


def orders(rows):
    keys = [("transferred", s) for s in ("max", "p99", "rms")] + [("interpolation_alone", s) for s in ("max", "p99", "rms")]
    keys += [("source_solve_error", "max")]
    for a, b in zip(rows, rows[1:]):
        out = {}
        for hk in ("h_source", "source_max_edge", "source_max_circumradius"):
            out[f"ceiling_max vs {hk}"] = math.log(a["ceiling_max"] / b["ceiling_max"]) / math.log(a[hk] / b[hk])
            for k, s in keys:
                ea, eb = a[k][s], b[k][s]
                out[f"{k}.{s} vs {hk}"] = math.log(ea / eb) / math.log(a[hk] / b[hk]) if ea > 0 and eb > 0 else None
        b["orders"] = out
    return rows


def interp(skip_finest=False):
    out = {}
    levels = [2.0, 1.0, 0.5] + ([] if skip_finest else [0.25])
    rows = []
    doc = slab_doc()
    for h in levels:
        src, _, _ = cad(doc, h)
        tgt, _, _ = cad(doc, 0.65 * h)
        rows.append(interp_level(src, tgt, 10.0, h, 0.65 * h))
        print("slab", h, "done", flush=True)
    out["slab_cad"] = orders(rows)
    rows = []
    for h in (0.2, 0.1, 0.05):
        rows.append(interp_level(meshloom_box(h), meshloom_box(0.83 * h), 1.0, h, 0.83 * h))
        print("box", h, "done", flush=True)
    out["box_meshloom"] = orders(rows)
    return out


def tr2():
    """TR2 as registered: heat at h 2, 1 and 0.5 mm, structure at 0.65 times each (1.3, 0.65, 0.325), CAD
    mesher defaults. Errors here are for T - 300 = x (L - x) in mm (q / (2 k) = 1 K/mm^2); TR2's q 1e7 W/m^3
    and k 10 W/(m K) give q / (2 k) = 0.5 K/mm^2, so its errors in K are half of these (orders unchanged)."""
    rows = []
    doc = plate_doc()
    for h, hs in ((2.0, 1.3), (1.0, 0.65), (0.5, 0.325)):
        src, _, _ = cad(doc, h)
        tgt, _, _ = cad(doc, hs)
        rows.append(interp_level(src, tgt, 20.0, h, hs))
        print("tr2", h, "done", flush=True)
    return dict(tr2_plate=orders(rows))


# ---- shell -----------------------------------------------------------------------------------------

def electric(mesh):
    r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    inner, outer = np.abs(r - A) <= 1e-6 * A, np.abs(r - B) <= 1e-6 * B
    k = assemble_stiffness_3d(mesh, SIGMA).tocsr()
    phi = np.zeros(mesh.num_nodes)
    phi[inner] = V
    fixed = inner | outer
    free = ~fixed
    phi[free] = spla.spsolve(k[free][:, free].tocsc(), -k[free][:, fixed] @ phi[fixed])
    g, _ = tet_gradients(mesh)
    grad = np.einsum("ta,tad->td", phi[mesh.tets], g)
    return SIGMA * (grad ** 2).sum(axis=1), int(inner.sum()), int(outer.sum())


def depth(mesh, faces, curved):
    """The largest distance of each curved tag's mesh triangles from the exact cylinder (centroid, edge
    midpoints) against the PLC's deviation_mm."""
    out = {}
    for tag, dev in curved.items():
        tri = mesh.nodes[faces[tag]]
        r = A if tag.endswith("irim") else B
        worst = 0.0
        for w in ((1 / 3, 1 / 3, 1 / 3), (0.5, 0.5, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5)):
            x = np.einsum("j,tjk->tk", np.array(w), tri)
            worst = max(worst, float(np.abs(r - np.hypot(x[:, 0], x[:, 1])).max()))
        out[tag.rsplit("/", 1)[-1]] = dict(deviation_mm=dev, mesh_depth_mm=worst)
    return out


def shell(scaled):
    doc = shell_doc()
    d = math.sqrt((2 * B) ** 2 + (2 * B) ** 2 + LEN ** 2)
    rows = []
    for h in (2.0, 1.0, 0.5):
        tol = 0.0125 * h * h if scaled else None
        src, curved_s, faces_s = cad(doc, h, tol)
        tgt, curved_t, faces_t = cad(doc, 0.7 * h, 0.0125 * (0.7 * h) ** 2 if scaled else None)
        q, n_in, n_out = electric(src)
        lim = max(curved_s.values()) + max(curved_t.values()) + max(1e-6 * d, 1e-6)
        t0 = time.perf_counter()
        con = T.transfer_conservative(src, q, tgt, outside_distance_limit=lim)
        t1 = time.perf_counter()
        nodes = T.interpolate_p1(src, np.zeros(src.num_nodes), tgt, outside_distance_limit=lim)
        _, vol = tet_gradients(src)
        rows.append(dict(h_electric=h, h_heat=0.7 * h, curve_tolerance_mm=tol, electric_tets=len(src.tets),
                         heat_tets=len(tgt.tets), mesh_volume=float(vol.sum()),
                         volume_vs_exact=float(vol.sum() / (math.pi * (B * B - A * A) * LEN) - 1),
                         source_total=con.total_source, source_vs_P=(con.total_source - P) / P,
                         relative_error_raw=con.relative_error_raw, relative_error=con.relative_error,
                         electric_depth=depth(src, faces_s, curved_s), heat_depth=depth(tgt, faces_t, curved_t),
                         limit_mm=lim, nodes_outside=nodes.nodes_outside, max_outside_nodes_mm=nodes.max_outside,
                         points_outside=con.points_outside, max_outside_points_mm=con.max_outside,
                         fixed_nodes=[n_in, n_out], transfer_s=t1 - t0))
        print("shell", scaled, h, "done", flush=True)
    for a, b in zip(rows, rows[1:]):
        ratio = (b["electric_tets"] / a["electric_tets"]) ** (1 / 3)   # h_a / h_b from the tetrahedron counts
        for key in ("source_vs_P", "volume_vs_exact"):
            b[f"order_{key}"] = math.log(abs(a[key]) / abs(b[key])) / math.log(2.0)
            b[f"order_{key}_h_eff"] = math.log(abs(a[key]) / abs(b[key])) / math.log(ratio)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["interp", "shell", "tr2"])
    ap.add_argument("--json")
    ap.add_argument("--skip-finest", action="store_true")
    args = ap.parse_args()
    if args.part == "interp":
        out = interp(args.skip_finest)
    elif args.part == "tr2":
        out = tr2()
    else:
        out = dict(P=P, unscaled=shell(False))
        out["scaled_h2"] = shell(True)
    text = json.dumps(out, indent=1)
    print(text)
    if args.json:
        with open(args.json, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
