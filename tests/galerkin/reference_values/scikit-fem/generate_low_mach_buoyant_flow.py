# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""scikit-fem same-discretization values for the low-Mach buoyant flow 2D engine, check V12 (the ideal gas with
its thermodynamic pressure fixed by the mass of the enclosed part).

    python tests/galerkin/reference_values/scikit-fem/generate_low_mach_buoyant_flow.py OUTPUT_DIRECTORY

writes low_mach_buoyant_flow.json (openphysics.reference-values/1). Written from the case text and run before the
product computed these cases.

Problem (planar, steady), in an enclosed fluid part with one unknown thermodynamic pressure P:
    rho = P / (R T),   -int rho u . grad q dA = 0 for every P1 q,
    rho (u . grad) u - div tau + grad p = (rho - rho_ref) g + f,   tau = mu(T) (grad u + grad u^T - (2/3) div u I),
    rho_ref = P / (R T_ref),
    rho c_p u . grad T - div(k(T) grad T) = Q in the fluid,   -div(k(T) grad T) = Q in a solid,
    int over the fluid of rho dA = m,   m = P_fill |Omega_f| / (R T_fill).
u = 0 on the whole boundary of the fluid (the walls and the fluid-solid interface), T continuous.

Case "t2" (Le Quere et al. 2005, Part 1, case T2 at Ra 1e4): the square [0, L]^2, P_0 = 101325 Pa, T_0 = 600 K,
R = 287 J/(kg K), c_p = 1.4 R / 0.4 = 1004.5 J/(kg K), Pr = 0.71, g = (0, -9.81) m/s^2, T_h = 960 K at x = 0,
T_c = 240 K at x = L, top and bottom insulated; mu(T) = mu* (T/T*)^(3/2) (T* + S)/(T + S), mu* = 1.68e-5 Pa s,
T* = 273 K, S = 110.5 K, k = mu c_p / Pr; T_ref = T_0, sealed at (P_0, T_0); L from
Ra = Pr g rho_0^2 (T_h - T_c) L^3 / (T_0 mu(T_0)^2) = 1e4, rho_0 = P_0 / (R T_0); f = 0, Q = 0.
16 x 16 cells.

Case "layer" (the manufactured solution with a solid layer): the unit square, the solid below y = 1/4 (triangle
centroids), the fluid above; R = 0.4, c_p = 1.4, T_ref = 1.5, g = (0, -1); mu Sutherland (0.7, T_0 1, S 0.4), k
Sutherland (0.5, T_0 1, S 0.9) in both regions; exact T = 1.5 + 0.4 sin(pi x) cos(pi y / 2), P = 2,
rho u = curl psi, psi = 0.05 sin^2(pi x) sin^2(pi eta), eta = (y - 1/4) / (3/4), p = cos(pi x) sin(pi y); f and Q from
these (sympy); T = 1.5 on x = 0, x = 1 and y = 1; u = 0 on the fluid's walls (left, right, top) and the interface;
T_fill = 1.5 and P_fill = T_fill P int(1/T) dA / |Omega_f| over the fluid (64 x 64 Gauss-Legendre). 8 x 8 cells.

Discretization: Taylor-Hood P2/P1 (u, p) on the fluid triangles, P2 T on every triangle, plain Galerkin, mu, k and
rho evaluated at every quadrature point from the P2 temperature, the mass integral by the same rule, full Newton
(the Jacobian in u, p, T and P, the P column and the mass row dense) to a free residual of 1e-13 of the residual
scale and a mass residual of 1e-14 of m. The element integrals use the 6 x 6 Gauss-Duffy product rule (barycentrics
((1 - a)(1 - b), a, (1 - a) b) with a, b the 6 Gauss-Legendre points on [0, 1], weights 2 w_a w_b (1 - a)), applied
to each triangle in its stored vertex order (MeshTri with sort_t=False). One pressure node is held at 0 (its
continuity row dropped), then the pressure's mean over the fluid removed.

Mesh: n x n cells of two triangles (n00, n10, n11) and (n00, n11, n01), node j (n + 1) + i (scaled by L in "t2");
every fluid triangle whose three vertices lie on the fluid's no-slip boundary (its outer walls and the interface)
is split at its centroid into (a, b, m), (b, c, m), (c, a, m).

Values: velocity at the fluid's velocity dofs, pressure at the fluid's P1 nodes minus its mean, temperature at every
P2 dof (each with coordinates; the consumer matches by coordinates), and P. Nothing from openphysics is imported.
"""
import hashlib
import json
import platform
import resource
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp
from scipy.sparse.linalg import splu
import skfem
from skfem import Basis, BilinearForm, ElementTriP1, ElementTriP2, ElementVector, LinearForm, MeshTri
from skfem.helpers import ddot, div, dot, grad, mul

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
GENERATOR = HERE.relative_to(ROOT).as_posix() + "/generate_low_mach_buoyant_flow.py"
CONSUMER = "tests/galerkin/test_crosscheck_skfem_low_mach_buoyant_flow.py"


def sutherland(v0, t0, s):
    def value(T):
        return v0 * (T / t0) ** 1.5 * (t0 + s) / (T + s)

    def slope(T):
        return value(T) * (1.5 / T - 1.0 / (T + s))
    return value, slope


def duffy_rule():
    x, w = np.polynomial.legendre.leggauss(6)
    x, w = (x + 1) / 2, w / 2
    a, b = np.meshgrid(x, x, indexing="ij")
    bary = np.stack([(1 - a) * (1 - b), a, (1 - a) * b], axis=-1).reshape(-1, 3)
    weights = (2 * w[:, None] * w[None, :] * (1 - a)).ravel()
    return np.stack([bary[:, 1], bary[:, 2]]), weights / 2


def build(n, scale, layer):
    """Nodes, triangles and the fluid flag per triangle, with the corner split of the fluid triangles."""
    x = np.linspace(0.0, 1.0, n + 1)
    X, Y = np.meshgrid(x, x, indexing="xy")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    tris = []
    for j in range(n):
        for i in range(n):
            n00, n10, n11, n01 = j * (n + 1) + i, j * (n + 1) + i + 1, (j + 1) * (n + 1) + i + 1, (j + 1) * (n + 1) + i
            tris += [[n00, n10, n11], [n00, n11, n01]]
    fluid = [layer is None or nodes[t][:, 1].mean() > layer for t in tris]
    owner = {}
    for k, tri in enumerate(tris):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault(tuple(sorted((a, b))), []).append(k)
    wall = set()
    for key, ks in owner.items():
        in_fluid = [k for k in ks if fluid[k]]
        if in_fluid and (len(ks) == 1 or len(in_fluid) == 1):
            wall.update(key)
    out, flags, extra = [], [], []
    for k, tri in enumerate(tris):
        if fluid[k] and all(v in wall for v in tri):
            m = len(nodes) + len(extra)
            extra.append(nodes[tri].mean(axis=0))
            a, b, c = tri
            out += [[a, b, m], [b, c, m], [c, a, m]]
            flags += [True] * 3
        else:
            out.append(tri)
            flags.append(fluid[k])
    return np.vstack([nodes] + ([np.array(extra)] if extra else [])) * scale, np.array(out), np.array(flags)


def manufactured(layer):
    """(f, Q, exact P, P_fill) of the "layer" case, from sympy."""
    import sympy as s
    x, y = s.symbols("x y", real=True)
    eta = (y - layer) / (1 - layer)
    psi = s.Rational(1, 20) * s.sin(s.pi * x) ** 2 * s.sin(s.pi * eta) ** 2
    T = s.Rational(3, 2) + s.Rational(2, 5) * s.sin(s.pi * x) * s.cos(s.pi * y / 2)
    P, R, cp, t_ref, g = 2, s.Rational(2, 5), s.Rational(7, 5), s.Rational(3, 2), 1
    rho = P / (R * T)
    u, v = s.diff(psi, y) / rho, -s.diff(psi, x) / rho
    p = s.cos(s.pi * x) * s.sin(s.pi * y)
    mu = s.Rational(7, 10) * T ** s.Rational(3, 2) * (1 + s.Rational(2, 5)) / (T + s.Rational(2, 5))
    k = s.Rational(1, 2) * T ** s.Rational(3, 2) * (1 + s.Rational(9, 10)) / (T + s.Rational(9, 10))
    d = s.diff(u, x) + s.diff(v, y)
    txx, tyy = mu * (2 * s.diff(u, x) - s.Rational(2, 3) * d), mu * (2 * s.diff(v, y) - s.Rational(2, 3) * d)
    txy = mu * (s.diff(u, y) + s.diff(v, x))
    fx = rho * (u * s.diff(u, x) + v * s.diff(u, y)) - s.diff(txx, x) - s.diff(txy, y) + s.diff(p, x)
    fy = rho * (u * s.diff(v, x) + v * s.diff(v, y)) - s.diff(txy, x) - s.diff(tyy, y) + s.diff(p, y) \
        + (rho - P / (R * t_ref)) * g
    cond = -s.diff(k * s.diff(T, x), x) - s.diff(k * s.diff(T, y), y)
    qf = rho * cp * (u * s.diff(T, x) + v * s.diff(T, y)) + cond
    f = s.lambdify((x, y), [fx, fy], "numpy")
    q_f, q_s = s.lambdify((x, y), qf, "numpy"), s.lambdify((x, y), cond, "numpy")
    inv = s.lambdify((x, y), 1 / T, "numpy")
    gx, gw = np.polynomial.legendre.leggauss(64)
    xs, wx = (gx + 1) / 2, gw / 2
    ys, wy = layer + (1 - layer) * (gx + 1) / 2, (1 - layer) * gw / 2
    XX, YY = np.meshgrid(xs, ys, indexing="ij")
    integral = float(np.einsum("i,j,ij->", wx, wy, inv(XX, YY)))
    p_fill = 1.5 * 2.0 * integral / (1 - layer)
    return f, q_f, q_s, p_fill


def solve(case):
    if case == "t2":
        P0, T0, R, PR, EPS = 101325.0, 600.0, 287.0, 0.71, 0.6
        cp = 1.4 * R / 0.4
        mu_of, dmu_of = sutherland(1.68e-5, 273.0, 110.5)
        rho0 = P0 / (R * T0)
        L = (1e4 * T0 * mu_of(T0) ** 2 / (PR * 9.81 * rho0 ** 2 * (2 * EPS * T0))) ** (1 / 3)
        n, layer, scale = 16, None, L
        t_ref, G, p_fill, t_fill = T0, np.array([0.0, -9.81]), P0, T0

        def k_of(T):
            return mu_of(T) * cp / PR

        def dk_of(T):
            return dmu_of(T) * cp / PR
        f = q_f = q_s = None
        held = {"left": T0 * (1 + EPS), "right": T0 * (1 - EPS)}
    else:
        R, cp, t_ref, G = 0.4, 1.4, 1.5, np.array([0.0, -1.0])
        mu_of, dmu_of = sutherland(0.7, 1.0, 0.4)
        k_of, dk_of = sutherland(0.5, 1.0, 0.9)
        n, layer, scale, L = 8, 0.25, 1.0, 1.0
        f, q_f, q_s, p_fill = manufactured(layer)
        t_fill = 1.5
        held = {"left": 1.5, "right": 1.5, "top": 1.5}
    nodes, tris, fluid = build(n, scale, layer)
    mesh = MeshTri(nodes.T, tris.T, sort_t=False)
    assert np.array_equal(mesh.t, tris.T)
    quadrature = duffy_rule()
    fe, se = np.flatnonzero(fluid), np.flatnonzero(~fluid)
    ub = Basis(mesh, ElementVector(ElementTriP2()), quadrature=quadrature, elements=fe)
    pb = Basis(mesh, ElementTriP1(), quadrature=quadrature, elements=fe)
    tf = Basis(mesh, ElementTriP2(), quadrature=quadrature, elements=fe)
    ts = Basis(mesh, ElementTriP2(), quadrature=quadrature, elements=se) if len(se) else None
    nu, npr, nt = ub.N, pb.N, tf.N
    # u held on every dof outside the fluid's interior: the fluid's boundary facets (walls and interface) and every
    # dof no fluid triangle uses
    facets = mesh.t2f[:, fe].ravel()
    once = np.unique(facets, return_counts=True)
    fluid_boundary = once[0][once[1] == 1]
    held_u = set(ub.get_dofs(facets=fluid_boundary).all().tolist())
    used_u = set(np.unique(ub.element_dofs).tolist())
    held_u.update(set(range(nu)) - used_u)
    used_p = np.unique(pb.element_dofs)
    held_p = set(range(npr)) - set(used_p.tolist())
    held_p.add(int(used_p[0]))
    tb_all = Basis(mesh, ElementTriP2(), quadrature=quadrature)
    held_t = {}
    for tag, value in held.items():
        coordinate, at = {"left": (0, 0.0), "right": (0, L), "top": (1, L)}[tag]
        facets_t = mesh.facets_satisfying(lambda p, c=coordinate, a=at: np.isclose(p[c], a), boundaries_only=True)
        for dof in tb_all.get_dofs(facets=facets_t).all().tolist():
            held_t.setdefault(dof, value)

    def rho_of(P, T):
        return P / (R * T)

    @LinearForm
    def r_u(v, w):
        rho = rho_of(w.P, w.T)
        tau = grad(w.u) + grad(w.u).transpose((1, 0, 2, 3))
        out = (mu_of(w.T) * (ddot(tau, grad(v)) - (2.0 / 3.0) * div(w.u) * div(v)) + rho * dot(mul(grad(w.u), w.u), v)
               - w.p * div(v) - (rho - w.P / (R * t_ref)) * (G[0] * v[0] + G[1] * v[1]))
        if f is not None:
            fx, fy = f(w.x[0], w.x[1])
            out = out - (fx * v[0] + fy * v[1])
        return out

    @LinearForm
    def r_p(q, w):
        return -rho_of(w.P, w.T) * dot(w.u, grad(q))

    @LinearForm
    def r_tf(phi, w):
        out = rho_of(w.P, w.T) * cp * dot(w.u, grad(w.T)) * phi + k_of(w.T) * dot(grad(w.T), grad(phi))
        if q_f is not None:
            out = out - q_f(w.x[0], w.x[1]) * phi
        return out

    @LinearForm
    def r_ts(phi, w):
        out = k_of(w.T) * dot(grad(w.T), grad(phi))
        if q_s is not None:
            out = out - q_s(w.x[0], w.x[1]) * phi
        return out

    @BilinearForm
    def j_uu(du, v, w):
        tau = grad(du) + grad(du).transpose((1, 0, 2, 3))
        return (mu_of(w.T) * (ddot(tau, grad(v)) - (2.0 / 3.0) * div(du) * div(v))
                + rho_of(w.P, w.T) * dot(mul(grad(du), w.u) + mul(grad(w.u), du), v))

    @BilinearForm
    def j_up(dp, v, w):
        return -dp * div(v)

    @BilinearForm
    def j_ut(dT, v, w):
        rho = rho_of(w.P, w.T)
        tau = grad(w.u) + grad(w.u).transpose((1, 0, 2, 3))
        return (dmu_of(w.T) * dT * (ddot(tau, grad(v)) - (2.0 / 3.0) * div(w.u) * div(v))
                - rho / w.T * dT * dot(mul(grad(w.u), w.u), v) + rho / w.T * dT * (G[0] * v[0] + G[1] * v[1]))

    @LinearForm
    def j_uP(v, w):
        rho = rho_of(w.P, w.T)
        return rho / w.P * dot(mul(grad(w.u), w.u), v) - (rho / w.P - 1 / (R * t_ref)) * (G[0] * v[0] + G[1] * v[1])

    @BilinearForm
    def j_pu(du, q, w):
        return -rho_of(w.P, w.T) * dot(du, grad(q))

    @BilinearForm
    def j_pt(dT, q, w):
        return rho_of(w.P, w.T) / w.T * dT * dot(w.u, grad(q))

    @LinearForm
    def j_pP(q, w):
        return -rho_of(w.P, w.T) / w.P * dot(w.u, grad(q))

    @BilinearForm
    def j_tu(du, phi, w):
        return rho_of(w.P, w.T) * cp * dot(du, grad(w.T)) * phi

    @BilinearForm
    def j_ttf(dT, phi, w):
        rho = rho_of(w.P, w.T)
        return (rho * cp * dot(w.u, grad(dT)) * phi - rho / w.T * dT * cp * dot(w.u, grad(w.T)) * phi
                + k_of(w.T) * dot(grad(dT), grad(phi)) + dk_of(w.T) * dT * dot(grad(w.T), grad(phi)))

    @BilinearForm
    def j_tts(dT, phi, w):
        return k_of(w.T) * dot(grad(dT), grad(phi)) + dk_of(w.T) * dT * dot(grad(w.T), grad(phi))

    @LinearForm
    def j_tP(phi, w):
        return rho_of(w.P, w.T) / w.P * cp * dot(w.u, grad(w.T)) * phi

    @LinearForm
    def mass_t(phi, w):
        return -rho_of(w.P, w.T) / w.T * phi

    area = float(np.sum(LinearForm(lambda q, w: q).assemble(pb)))
    m = p_fill * area / (R * t_fill)
    u, p = np.zeros(nu), np.zeros(npr)
    T = np.full(nt, float(np.mean(list(held.values()))))
    for dof, value in held_t.items():
        T[dof] = value
    P = p_fill
    fixed = np.array(sorted(held_u) + [nu + d for d in sorted(held_p)] + [nu + npr + d for d in sorted(held_t)])
    norms = []
    for it in range(40):
        fields = dict(u=ub.interpolate(u), p=pb.interpolate(p), T=tf.interpolate(T), P=P)
        r_t = r_tf.assemble(tf, **fields)
        if ts is not None:
            r_t = r_t + r_ts.assemble(ts, T=ts.interpolate(T))
        mass = float(np.sum(LinearForm(lambda q, w: rho_of(w.P, w.T) * q).assemble(pb, **fields))) - m
        R_ = np.concatenate([r_u.assemble(ub, **fields), r_p.assemble(pb, **fields), r_t, [mass]])
        free = np.setdiff1d(np.arange(len(R_)), fixed)
        J_tt = j_ttf.assemble(tf, **fields)
        if ts is not None:
            J_tt = J_tt + j_tts.assemble(ts, T=ts.interpolate(T))
        col = np.concatenate([j_uP.assemble(ub, **fields), j_pP.assemble(pb, **fields), j_tP.assemble(tf, **fields)])
        mass_p = float(np.sum(LinearForm(lambda q, w: rho_of(w.P, w.T) / w.P * q).assemble(pb, **fields)))
        J = sp.bmat([[j_uu.assemble(ub, **fields), j_up.assemble(pb, ub, **fields), j_ut.assemble(tf, ub, **fields),
                      None],
                     [j_pu.assemble(ub, pb, **fields), None, j_pt.assemble(tf, pb, **fields), None],
                     [j_tu.assemble(ub, tf, **fields), None, J_tt, None],
                     [None, None, sp.csr_matrix(mass_t.assemble(tf, **fields)[None, :]), sp.csr_matrix([[mass_p]])]],
                    format="lil")
        J[:len(col), len(R_) - 1] = col[:, None]
        J = J.tocsr()
        x_all = np.concatenate([u, p, T, [P]])
        scale = float(np.max((abs(J) @ np.abs(x_all))[:-1]))
        norms.append((float(np.max(np.abs(R_[free][:-1]))) / scale, abs(mass) / m))
        if (norms[-1][0] <= 1e-13 and norms[-1][1] <= 1e-14) or (
                it > 3 and norms[-1][0] >= norms[-2][0] and norms[-1][0] <= 1e-11 and norms[-1][1] <= 1e-13):
            break
        Jff = J[free][:, free].tocsc()
        lu = splu(Jff)
        dx = lu.solve(-R_[free])
        for _ in range(3):
            dx += lu.solve(-R_[free] - Jff @ dx)
        x = np.zeros(len(R_))
        x[free] = dx
        u, p, T, P = u + x[:nu], p + x[nu:nu + npr], T + x[nu + npr:nu + npr + nt], P + x[-1]
    mean = LinearForm(lambda q, w: q).assemble(pb)
    p = p - (mean @ p) / mean.sum()
    used_x = np.array(sorted(set(np.concatenate([ub.nodal_dofs[0], ub.facet_dofs[0]]).tolist()) & used_u), dtype=int)
    order = {int(d): i for i, d in enumerate(np.concatenate([ub.nodal_dofs[0], ub.facet_dofs[0]]).tolist())}
    ydofs = np.concatenate([ub.nodal_dofs[1], ub.facet_dofs[1]])
    y_of = np.array([ydofs[order[int(d)]] for d in used_x])
    return {"velocity_points": ub.doflocs[:, used_x].T, "velocity": np.stack([u[used_x], u[y_of]], axis=1),
            "pressure_points": pb.doflocs[:, used_p].T, "pressure": p[used_p],
            "temperature_points": tf.doflocs.T, "temperature": T, "thermodynamic_pressure": np.array([P]),
            "newton": norms, "triangles": len(tris), "nodes": len(nodes), "side": L, "mass": m}


def canonical_json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False, ensure_ascii=False).encode()


def values_digest(arrays):
    digest = hashlib.sha256()
    for name, array in sorted(arrays.items()):
        array = np.asarray(array)
        for part in (name, array.dtype.str, repr(array.shape)):
            digest.update(part.encode() + b"\0")
        digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def spec(name, unit, array):
    array = np.ascontiguousarray(array)
    return {"name": name, "unit": unit, "dtype": array.dtype.str, "shape": list(array.shape),
            "data": array.ravel().tolist()}


def git(*args):
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()


def main(out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    arrays, units, checks = {}, {}, []
    for case in ("t2", "layer"):
        r = solve(case)
        for name, unit in (("velocity_points", "m"), ("velocity", "m/s"), ("pressure_points", "m"),
                           ("pressure", "Pa"), ("temperature_points", "m"), ("temperature", "K"),
                           ("thermodynamic_pressure", "Pa")):
            arrays[f"{case}_{name}"] = np.ascontiguousarray(r[name], dtype=float)
            units[f"{case}_{name}"] = unit
        checks.append(f"{case}: {r['nodes']} nodes, {r['triangles']} triangles; L = {r['side']!r} m; mass "
                      f"{r['mass']!r}; Newton (free residual over |J| |x|, mass residual over m) per step "
                      + ", ".join(f"({a:.1e}, {b:.1e})" for a, b in r["newton"]))
    wall = time.time() - t0
    inputs = {
        "case": "low-Mach buoyant flow 2D V12: t2, the Le Quere et al. (2005) cavity T2 at Ra 1e4, 16 x 16 cells; "
                "layer, the manufactured solution with the solid below y = 0.25, 8 x 8 cells; cells of two triangles "
                "(n00, n10, n11), (n00, n11, n01), node j (n + 1) + i; fluid triangles with three vertices on the "
                "fluid's no-slip boundary split at the centroid into (a, b, m), (b, c, m), (c, a, m)",
        "parameters": {"t2": {"P_0": 101325.0, "T_0": 600.0, "specific_gas_constant": 287.0,
                              "specific_heat_capacity": 1004.5, "prandtl": 0.71, "epsilon": 0.6, "rayleigh": 1e4,
                              "gravity": [0.0, -9.81], "sutherland": {"mu_star": 1.68e-5, "T_star": 273.0, "S": 110.5},
                              "fill": [101325.0, 600.0], "reference_temperature": 600.0},
                       "layer": {"specific_gas_constant": 0.4, "specific_heat_capacity": 1.4,
                                 "reference_temperature": 1.5, "gravity": [0.0, -1.0], "exact_P": 2.0,
                                 "mu": [0.7, 1.0, 0.4], "k": [0.5, 1.0, 0.9], "fill_temperature": 1.5}},
        "boundary": "u = 0 on the fluid's whole boundary; t2: T = 960 K at x = 0, 240 K at x = L; layer: T = 1.5 at "
                    "x = 0, x = 1, y = 1",
        "values": "velocity (n, 2) at the fluid's velocity dofs, pressure at the fluid's P1 nodes minus its mean, "
                  "temperature at every P2 dof, the thermodynamic pressure",
    }
    vsha = values_digest(arrays)
    record = {
        "schema": "openphysics.reference-values/1",
        "case": "low_mach_buoyant_flow_v12",
        "physics": "2D steady low-Mach natural convection of an ideal gas in an enclosed part (density P over (R T), the "
                   "thermodynamic pressure fixed by the part's mass), temperature-dependent viscosity and conductivity, "
                   "Taylor-Hood flow and P2 heat, with a conducting solid layer",
        "comparison": "same-discretization",
        "role": "blind code-to-code reference: an independent scikit-fem assembly and full Newton solve, written from "
                "the case text and run before the product computed these cases; the product's values are compared in "
                "the consumer",
        "references": [{
            "tool": "scikit-fem", "version": skfem.__version__, "build": f"PyPI wheel scikit-fem-{skfem.__version__}",
            "modified": {"value": False, "description": "unmodified PyPI wheel"},
            "license": "BSD-3-Clause", "source": "https://github.com/kinnala/scikit-fem",
            "install": {"kind": "pip", "command": f"python -m pip install scikit-fem=={skfem.__version__}",
                        "lock": "the repository's pinned development environment"},
            "settings": {"forms": "mu(T) ((grad u + grad u^T) : grad v - (2/3) div u div v) + rho (grad u u) . v "
                                  "- p div v - (rho - rho_ref) g . v - f . v; -rho u . grad q; rho c_p u . grad T phi "
                                  "+ k(T) grad T . grad phi - Q phi; int rho - m; the Jacobian in u, p, T and P",
                         "quadrature": "the 6 x 6 Gauss-Duffy product rule in each triangle's stored vertex order",
                         "solvers": "full Newton; SciPy splu on the free rows with three refinement steps; one "
                                    "pressure node held, then the pressure's mean removed"},
            "discretization": {"kind": "ElementVector(ElementTriP2), ElementTriP1 on the fluid triangles and "
                                       "ElementTriP2 on every triangle of MeshTri (sort_t=False)"},
            "arrays": ["*"], "execution": "in-process",
            "independence": {"product_loaded": False, "inputs_from_product": False,
                             "note": "mesh, corner split and manufactured sources from the case rule; own assembly and "
                                     "solves; no openphysics package imported"},
        }],
        "generator": {"path": GENERATOR,
                      "sha256": hashlib.sha256(Path(__file__).read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                      "command": f"python {GENERATOR} OUTPUT_DIRECTORY",
                      "product_commit": git("rev-parse", "HEAD"), "clean": git("status", "--porcelain") == ""},
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "os": platform.system(),
                        "cpu": platform.machine(), "dtype": "float64",
                        "backend/device": f"cpu, SciPy {scipy.__version__} (SuperLU)"},
        "cost": {"compile_s": None, "compute_s": None, "wall_time_s": round(wall, 2),
                 "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1),
                 "threads": None, "not_measured": ["compile time", "compute time apart from wall time", "threads"]},
        "inputs": inputs,
        "matched": ["case geometry, data and boundary conditions", "mesh rule and corner split",
                    "Taylor-Hood P2/P1 flow and P2 temperature", "properties and density at the quadrature points",
                    "the mass integral by the element rule", "the element quadrature rule",
                    "plain Galerkin (no stabilization)"],
        "not_matched": ["assembly and solves are scikit-fem's and SciPy's"],
        "reference_self_check": checks,
        "failed_or_discarded": [],
        "not_run": ["SUPG", "a prescribed (vented) thermodynamic pressure", "two enclosed parts",
                    "macOS and Windows", "a repeated run for bitwise determinism", "finer meshes"],
        "values": [spec(name, units[name], a) for name, a in sorted(arrays.items())],
        "values_sha256": vsha,
        "content_sha256": hashlib.sha256(canonical_json({"inputs": inputs, "values_sha256": vsha})).hexdigest(),
        "consumers": [CONSUMER],
        "provenance_status": "complete",
        "not_recorded": {"cost.compile_s": "no compile step; source: generator",
                         "cost.compute_s": "only the wall time was recorded; source: generator",
                         "cost.threads": "BLAS threads left at the default and not logged; source: generator"},
        "regeneration": [],
    }
    path = out / "low_mach_buoyant_flow.json"
    path.write_text(json.dumps(record, separators=(",", ":")) + "\n", encoding="utf-8")
    print(path.name, path.stat().st_size, "bytes", checks)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else HERE)
