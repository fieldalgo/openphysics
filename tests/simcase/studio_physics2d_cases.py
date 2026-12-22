# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered cases of Studio's 2D physics page (flow) and the tests' own references.

Cases: (c) ``flow_channel_post``, (a) ``flow_pipe_axisymmetric``, (l) ``flow_lid_cavity`` as shipped; (e) the
channel as ``flow.navier_stokes2d`` with water at Re 12 (the kind's F1 case); (k) planar Couette with end tractions
±μU/H (the kind's F2 case). References written here, independent of the page and the route: the closed forms, a
force integration on the P2 edges (reference-triangle basis, 4-point Gauss) and the stream functions; the
test-built plane Poiseuille record (amendment A1.3) from the engine's solve with the exact end tractions.
"""
from __future__ import annotations

import base64
import copy
import json
import math
import subprocess
from pathlib import Path

import numpy as np

import simcase

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
EXAMPLES = ROOT / "examples" / "simcase"
RUNNER = HERE / "studio_physics2d_runner.mjs"
STATIC = Path(simcase.__file__).resolve().parent / "studio" / "static"

# (k): planar Couette, the kind's F2 case
MU, U, H, L = 1e-3, 1e-3, 2e-3, 8e-3
SHEAR = MU * U / H


def example(name) -> dict:
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def couette(element_size="0.5 mm") -> dict:
    return {"openphysics": "0.3", "name": "Planar Couette flow with end tractions",
            "geometry": {"version": 1, "components": {"gap": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 mm",
                "domain": {"xmin": 0, "xmax": L * 1e3, "ymin": 0, "ymax": H * 1e3},
                "background": {"material": "oil"}, "features": []}}},
            "materials": {"oil": {"dynamic_viscosity": f"{MU!r} Pa s", "source": "document value"}},
            "physics": {"flow": {"type": "flow.stokes2d",
                                 "prescribed_velocity": {"bottom": ["0 mm/s", "0 mm/s"], "top": ["1 mm/s", "0 mm/s"]},
                                 "traction": {"left": ["0 Pa", f"{-SHEAR!r} Pa"], "right": ["0 Pa", f"{SHEAR!r} Pa"]}}},
            "mesh": {"element_size": element_size}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def channel_navier_stokes() -> dict:
    """(e): the channel as flow.navier_stokes2d with water at Re 12 (ρ U D / μ with U 3 mm/s, D 4 mm)."""
    d = example("flow_channel_post")
    d["name"] = "Navier–Stokes flow past a post (water, Re 12)"
    d["physics"]["flow"]["type"] = "flow.navier_stokes2d"
    d["materials"] = {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                "source": "document value"}}
    d["geometry"]["components"]["channel"]["background"]["material"] = "water"
    d["physics"]["flow"]["prescribed_velocity"]["left"] = ["3 mm/s", "0 mm/s"]
    return d


def case(name) -> dict:
    return copy.deepcopy({"c": lambda: example("flow_channel_post"), "a": lambda: example("flow_pipe_axisymmetric"),
                          "l": lambda: example("flow_lid_cavity"), "e": channel_navier_stokes,
                          "k": couette}[name]())


# --------------------------------------------------------------------------- the page's own answers

def page(request: dict):
    """One request to the page modules (studio_physics2d_runner.mjs)."""
    out = subprocess.run(["node", str(RUNNER), STATIC.as_uri() + "/"], input=json.dumps(request), capture_output=True, text=True,
                         check=False, timeout=600)
    if out.returncode:
        raise RuntimeError(out.stderr)
    return json.loads(out.stdout)


def f64(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f8")


def f32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<f4")


def u32(b64):
    return np.frombuffer(base64.b64decode(b64), dtype="<u4")


# --------------------------------------------------------------------------- the tests' own references

#: 4-point Gauss–Legendre on [0, 1] (the route uses 3 points; both are exact for these integrands)
_G, _W = np.polynomial.legendre.leggauss(4)
GAUSS4 = list(zip((_G + 1) / 2, _W / 2))


def _p2_reference(xi, eta):
    """The six P2 shape functions and their reference gradients at (xi, eta): vertices 0, 1, 2 then the midpoints
    of (0, 1), (1, 2), (2, 0)."""
    l0, l1, l2 = 1 - xi - eta, xi, eta
    n = np.array([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), 4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0])
    d = np.array([[-(4 * l0 - 1), -(4 * l0 - 1)], [4 * l1 - 1, 0.0], [0.0, 4 * l2 - 1],
                  [4 * (l0 - l1), -4 * l1], [4 * l2, 4 * l1], [-4 * l2, 4 * (l0 - l2)]])
    return n, d


def boundary_forces(arrays, boundary_edges, mu_of_triangle, axisymmetric):
    """{name: (Fx, Fy)}: ∫ σ n ds on each boundary name's edges (n outward), from the P2 velocity and P1 pressure,
    by the reference-triangle basis and 4-point Gauss; axisymmetric: (0, ∫ σ n · e_z 2π r ds)."""
    x, tri, edges = arrays["node_coordinates"], arrays["triangles"], arrays["edges"]
    u, p = arrays["velocity"], arrays["pressure"]
    n = len(x)
    mid = {(int(min(a, b)), int(max(a, b))): n + i for i, (a, b) in enumerate(edges)}
    owner = {}
    for t, (a, b, c) in enumerate(tri):
        for i, j in ((a, b), (b, c), (c, a)):
            owner.setdefault((min(i, j), max(i, j)), t)
    out = {}
    for name, pairs in boundary_edges.items():
        total = np.zeros(2)
        for ia, ib in np.asarray(pairs, int).reshape(-1, 2):
            t = owner[(min(ia, ib), max(ia, ib))]
            v = [int(k) for k in tri[t]]
            dofs = v + [mid[(min(v[0], v[1]), max(v[0], v[1]))], mid[(min(v[1], v[2]), max(v[1], v[2]))],
                        mid[(min(v[2], v[0]), max(v[2], v[0]))]]
            P = x[v]
            J = np.array([P[1] - P[0], P[2] - P[0]]).T                       # x = P0 + J (xi, eta)
            Jinv = np.linalg.inv(J)
            other = [k for k in v if k not in (ia, ib)][0]
            tangent = x[ib] - x[ia]
            length = math.hypot(*tangent)
            normal = np.array([tangent[1], -tangent[0]]) / length
            if normal @ (x[other] - x[ia]) > 0:
                normal = -normal
            for s, w in GAUSS4:
                point = x[ia] + s * tangent
                xi, eta = Jinv @ (point - P[0])
                shape, dref = _p2_reference(xi, eta)
                grad = dref @ Jinv                                            # (6, 2): ∂N/∂x, ∂N/∂y
                gu = np.array([[grad[:, k] @ u[dofs, c] for k in range(2)] for c in range(2)])
                pressure = (1 - xi - eta) * p[v[0]] + xi * p[v[1]] + eta * p[v[2]]
                sigma = -pressure * np.eye(2) + mu_of_triangle[t] * (gu + gu.T)
                total += w * length * (2 * math.pi * point[0] if axisymmetric else 1.0) * (sigma @ normal)
        out[name] = (0.0, float(total[1])) if axisymmetric else (float(total[0]), float(total[1]))
    return out


def mu_of_triangle(result):
    a = result.arrays()
    names = result.mesh.region_names
    mu = result.solver_arguments["dynamic_viscosity"]
    return np.array([float(mu[names[r]]) for r in a["triangle_regions"]])


# --------------------------------------------------------------------------- the test-built Poiseuille record (A1.3)

POISEUILLE_G = 2.0          # Pa/m, the pressure gradient magnitude
POISEUILLE_H, POISEUILLE_L = 1e-3, 4e-3
POISEUILLE_MU = 1e-3


def poiseuille_doc() -> dict:
    return {"openphysics": "0.3", "name": "Plane Poiseuille flow (test-built ends)",
            "geometry": {"version": 1, "components": {"channel": {
                "dimension": "2d", "length_unit": "mm", "depth": "1 mm",
                "domain": {"xmin": 0, "xmax": POISEUILLE_L * 1e3, "ymin": 0, "ymax": POISEUILLE_H * 1e3},
                "background": {"material": "oil"}, "features": []}}},
            "materials": {"oil": {"dynamic_viscosity": f"{POISEUILLE_MU!r} Pa s", "source": "document value"}},
            "physics": {"flow": {"type": "flow.stokes2d",
                                 "prescribed_velocity": {"bottom": ["0 mm/s", "0 mm/s"], "top": ["0 mm/s", "0 mm/s"]},
                                 "traction": {"left": ["0 Pa", "0 Pa"], "right": ["0 Pa", "0 Pa"]}}},
            "mesh": {"element_size": "0.25 mm"}, "study": {"type": "single"},
            "results": {"save_fields": True, "plots": False}}


def poiseuille_velocity(y):
    return POISEUILLE_G / (2 * POISEUILLE_MU) * y * (POISEUILLE_H - y)


def poiseuille_result():
    """The engine's solve of the channel with the exact end tractions as callbacks (a document cannot write them):
    σn = (p, −μ u′(y)) at the left end and (−p, μ u′(y)) at the right end, p = G (L − x)."""
    import simcase
    from simcase import Document, flow2d
    doc = Document.from_dict(poiseuille_doc())
    doc.validate()
    meshed = simcase.flow2d_mesh(doc)
    G, Hh, Ll, mu = POISEUILLE_G, POISEUILLE_H, POISEUILLE_L, POISEUILLE_MU

    def shear(y):
        return G / 2 * (Hh - 2 * y)                                   # μ u'(y)

    def left(x, y):
        return np.stack([np.full_like(x, G * Ll), -shear(y)], axis=-1)

    def right(x, y):
        return np.stack([np.zeros_like(x), shear(y)], axis=-1)

    original = flow2d.solver_arguments

    def exact_ends(*args, **kwargs):
        out, taken = original(*args, **kwargs)
        out = dict(out)
        out["traction"] = {"left": left, "right": right}
        return out, taken
    flow2d.solver_arguments = exact_ends
    try:
        return simcase.solve_flow2d(doc, meshed)
    finally:
        flow2d.solver_arguments = original


# --------------------------------------------------------------------------- the nodal-residual force (post hoc; not the page's)

"""The nodal-residual boundary force (a post hoc analysis, 2026-12-22). It balanced to rounding and was exact
on Couette and Poiseuille, and the route's residual equals the engine's consistent reaction at a degree of freedom
held by one name; but it was not closer to a fine-mesh reference than the direct integral at every size (the inlet's
corner makes the wall shear singular), so by the rule written before it was computed the page keeps the direct integral and says it is
approximate. Kept here as the analysis behind that decision."""
import math  # noqa: E402

from simcase.studio import physics2d_flow  # noqa: E402

#: a collapsed (Duffy) 6 × 6 Gauss rule on the triangle: barycentrics (1 − s, s (1 − t), s t), weight w_s w_t s (× 2A);
#: exact for polynomials of degree 10, more than the residual's integrands (degree 5, 6 with 2π r)
def triangle_rule(n):
    """The collapsed n × n Gauss rule: exact for polynomials of degree 2n − 2 on the triangle (the Duffy factor s adds
    one to the s-degree). n = 6: degree 10, above the residual's integrands: σ : ∇φ is degree 2; Navier–Stokes'
    ρ (u · ∇u) · φ is P2 · P1 · P2, degree 5; 2π r adds one (degree 6)."""
    g, w = np.polynomial.legendre.leggauss(n)
    s_, t_ = np.meshgrid((g + 1) / 2, (g + 1) / 2, indexing="ij")
    ws, wt = np.meshgrid(w / 2, w / 2, indexing="ij")
    return (np.stack([1 - s_.ravel(), s_.ravel() * (1 - t_.ravel()), s_.ravel() * t_.ravel()], axis=1),
            (ws * wt).ravel() * s_.ravel())


TRIANGLE_RULE = triangle_rule(6)


def a3_nodal_residuals(result, dofs=None, rule=None) -> dict:
    """{P2 degree of freedom: (r_x, r_y)}: the momentum equation's weak form tested with that degree of freedom's
    shape function, without boundary loads, ∫ σ : ∇(φ e_i) + (ρ (u · ∇) u − f) · φ e_i dA (2π r dA when
    axisymmetric), on the degrees of freedom ``dofs`` (default: every boundary one). Axisymmetric: the axial (z)
    component; the radial one (which needs the hoop terms) is not computed and reads nan."""
    a = result.arrays()
    x, tris = a["node_coordinates"], a["triangles"]
    u, p = a["velocity"], a["pressure"]
    mid, _owner = physics2d_flow._owner_and_midpoints(a)
    mu, rho, body = physics2d_flow._materials(result, a)
    if dofs is None:
        dofs = set()
        for pairs in result.mesh.boundary_edges.values():
            for ia, ib in np.asarray(pairs, dtype=int).reshape(-1, 2).tolist():
                dofs |= {ia, ib, mid[tuple(sorted((ia, ib)))]}
    wanted = set(dofs)
    local = np.array([[t[0], t[1], t[2], mid[tuple(sorted((t[0], t[1])))], mid[tuple(sorted((t[1], t[2])))],
                       mid[tuple(sorted((t[2], t[0])))]] for t in tris.tolist()])
    keep = np.array([bool(wanted.intersection(row)) for row in local.tolist()], dtype=bool)
    tri, loc, mu, rho = tris[keep], local[keep], mu[keep], rho[keep]
    pts = x[tri]                                                             # (T, 3, 2)
    d1, d2 = pts[:, 1] - pts[:, 0], pts[:, 2] - pts[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    inv = np.stack([np.stack([d2[:, 1], -d2[:, 0]], -1), np.stack([-d1[:, 1], d1[:, 0]], -1)], 1) / det[:, None, None]
    grad_l = np.stack([-inv[:, 0] - inv[:, 1], inv[:, 0], inv[:, 1]], axis=1)  # (T, 3, 2): ∇L1, ∇L2, ∇L3
    lam, weight = rule or TRIANGLE_RULE                                              # (Q, 3), (Q,)
    shape = np.concatenate([lam * (2 * lam - 1), 4 * lam[:, [0, 1, 2]] * lam[:, [1, 2, 0]]], axis=1)   # (Q, 6)
    dshape = np.concatenate([(4 * lam - 1)[None, :, :, None] * grad_l[:, None, :, :],
                             4 * (lam[None, :, [0, 1, 2], None] * grad_l[:, None, [1, 2, 0], :]
                                  + lam[None, :, [1, 2, 0], None] * grad_l[:, None, [0, 1, 2], :])], axis=2)  # (T, Q, 6, 2)
    ud = u[loc]                                                              # (T, 6, 2)
    uq = np.einsum("qa,tac->tqc", shape, ud)
    gu = np.einsum("tac,tqak->tqck", ud, dshape)                            # ∂u_c/∂x_k
    pq = np.einsum("qa,ta->tq", lam, p[tri])
    sigma = -pq[..., None, None] * np.eye(2) + mu[:, None, None, None] * (gu + np.swapaxes(gu, -1, -2))
    convect = rho[:, None, None] * np.einsum("tqck,tqk->tqc", gu, uq)
    measure = np.abs(det)[:, None] * weight[None, :]
    if result.axisymmetric:
        measure = measure * 2 * math.pi * np.einsum("qa,ta->tq", lam, pts[:, :, 0])
    contribution = (np.einsum("tq,tqck,tqak->tac", measure, sigma, dshape)
                    + np.einsum("tq,tqc,qa->tac", measure, convect - body, shape))
    n_dofs = len(u)
    out = np.zeros((n_dofs, 2))
    for c in range(2):
        out[:, c] = np.bincount(loc.ravel(), weights=contribution[..., c].ravel(), minlength=n_dofs)
    if result.axisymmetric:
        out[:, 0] = np.nan
    return {j: (float(out[j, 0]), float(out[j, 1])) for j in sorted(wanted)}


def a3_boundary_forces(result) -> dict:
    """{"force": {name: (Fx, Fy)}, "direct": {name: (Fx, Fy)}, "body": (Fx, Fy)} (post hoc): each
    boundary degree of freedom's nodal residual goes to its name; at a vertex shared by several names (a corner),
    each name gets its direct traction integral against the vertex's shape function over its own edges, plus an equal
    share of the rest (the residual minus those direct parts). Every residual is handed out once, so the forces and
    the body force over the fluid ("body") balance to rounding. Axisymmetric: (0, Fz) over the revolution."""
    a = result.arrays()
    mid, _owner = physics2d_flow._owner_and_midpoints(a)
    direct, parts = physics2d_flow.direct_forces(result)
    names_of = {}
    for tag, pairs in result.mesh.boundary_edges.items():
        for ia, ib in np.asarray(pairs, dtype=int).reshape(-1, 2).tolist():
            for d in (ia, ib, mid[tuple(sorted((ia, ib)))]):
                names_of.setdefault(d, set()).add(tag)
    residual = a3_nodal_residuals(result, set(names_of))
    force = {tag: np.zeros(2) for tag in result.mesh.boundary_edges}
    for d, names in names_of.items():
        r = np.asarray(residual[d])
        if len(names) == 1:
            force[next(iter(names))] += r
            continue
        share = np.asarray([parts.get((tag, d), (0.0, 0.0)) for tag in sorted(names)])
        rest = (r - share.sum(axis=0)) / len(names)
        for tag, part in zip(sorted(names), share):
            force[tag] += part + rest
    _mu, _rho, body = physics2d_flow._materials(result, a)
    x, tris = a["node_coordinates"], a["triangles"]
    pts = x[tris]
    area = 0.5 * np.abs((pts[:, 1, 0] - pts[:, 0, 0]) * (pts[:, 2, 1] - pts[:, 0, 1])
                        - (pts[:, 1, 1] - pts[:, 0, 1]) * (pts[:, 2, 0] - pts[:, 0, 0]))
    volume = float(np.sum(area * (2 * math.pi * pts[:, :, 0].mean(axis=1) if result.axisymmetric else 1.0)))
    total_body = body * volume
    if result.axisymmetric:
        return {"force": {k: (0.0, float(v[1])) for k, v in force.items()},
                "direct": {k: (0.0, v[1]) for k, v in direct.items()}, "body": (0.0, float(total_body[1]))}
    return {"force": {k: (float(v[0]), float(v[1])) for k, v in force.items()}, "direct": direct,
            "body": (float(total_body[0]), float(total_body[1]))}
