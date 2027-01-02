# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent axisymmetric solver for contact case CT38: a tube in a ring, frictionless contact between them.

    python tests/simcase/cad_tube_ring_reference.py      # print the values the corpus stores, per mesh and order

The tube is r 3 to 5 mm, the ring r 5 to 8 mm, both y 0 to 10 mm, steel (200 GPa, 0.3); both held at y = 0 (every
component), 1 MPa on the tube's bore (r = 3 mm); they touch on the cylinder r = 5 mm, frictionless. Structured meshes
of quadrilaterals in (r, y), h = 1 / k mm, of order 1 (four nodes, 2 x 2 Gauss points) or 2 (nine nodes, 3 x 3), the
two bodies' nodes on r = 5 mm at the same heights. Contact node to node: where a pair presses, the two radial
components are one unknown and the axial ones free (no friction); where it would pull, the pair is released and must
not overlap; the active set is iterated until no pressing pair pulls and no released pair overlaps. The contact
pressure is the ring's force on the tube per area, from the consistent line mass of r = 5 mm; the total radial force is
its integral over the cylinder. It uses numpy and scipy only and imports nothing of the solvers it checks. SI units."""
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

MM = 1e-3
A_IN, B_MID, C_OUT, LENGTH = 3 * MM, 5 * MM, 8 * MM, 10 * MM
YOUNG, POISSON, BORE = 200e9, 0.3, 1e6


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def _shape_1d(order, s):
    """(N, dN/ds) of the 1D Lagrange basis on [-1, 1], nodes at -1, (0), 1."""
    if order == 1:
        return np.array([(1 - s) / 2, (1 + s) / 2]), np.array([-0.5, 0.5])
    return (np.array([s * (s - 1) / 2, 1 - s * s, s * (s + 1) / 2]),
            np.array([s - 0.5, -2 * s, s + 0.5]))


def body(r0, r1, nr, ny, order, start):
    """A structured body: node coordinates (N, 2) numbered from ``start``, elements (E, n) of tensor-product nodes."""
    m = order
    rs = np.linspace(r0, r1, m * nr + 1)
    ys = np.linspace(0, LENGTH, m * ny + 1)
    grid = np.array([[r, y] for r in rs for y in ys])
    nyn = len(ys)

    def idx(i, j):
        return start + i * nyn + j
    elems = []
    for e in range(nr):
        for f in range(ny):
            elems.append([idx(m * e + a, m * f + b) for a in range(m + 1) for b in range(m + 1)])
    return grid, np.array(elems), rs, ys


def _dmat():
    lam = YOUNG * POISSON / ((1 + POISSON) * (1 - 2 * POISSON))
    mu = YOUNG / (2 * (1 + POISSON))
    d = np.zeros((4, 4))
    d[:3, :3] = lam
    for i in range(3):
        d[i, i] += 2 * mu
    d[3, 3] = mu
    return d


def assemble(nodes, elems, order):
    """The axisymmetric stiffness (2N, 2N), dofs (r, y) per node, weight 2 pi r."""
    d = _dmat()
    gx, gw = _gauss(order + 1)
    rows, cols, vals = [], [], []
    for el in elems:
        xy = nodes[el]
        ke = np.zeros((2 * len(el), 2 * len(el)))
        for si, ws in zip(gx, gw):
            ns, dns = _shape_1d(order, si)
            for ti, wt in zip(gx, gw):
                nt, dnt = _shape_1d(order, ti)
                n = np.outer(ns, nt).ravel()
                dn = np.stack([np.outer(dns, nt).ravel(), np.outer(ns, dnt).ravel()])   # (2, n) d/ds, d/dt
                jac = dn @ xy
                grad = np.linalg.solve(jac, dn)                                          # (2, n) d/dr, d/dy
                r = n @ xy[:, 0]
                b = np.zeros((4, 2 * len(el)))
                b[0, 0::2] = grad[0]
                b[1, 1::2] = grad[1]
                b[2, 0::2] = n / r
                b[3, 0::2] = grad[1]
                b[3, 1::2] = grad[0]
                ke += (b.T @ d @ b) * 2 * np.pi * r * abs(np.linalg.det(jac)) * ws * wt
        dofs = np.ravel([[2 * i, 2 * i + 1] for i in el])
        rows.append(np.repeat(dofs, len(dofs)))
        cols.append(np.tile(dofs, len(dofs)))
        vals.append(ke.ravel())
    n = 2 * len(nodes)
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


def line_mass(order, ys, r):
    """The consistent mass of a line r = const along y (nodes ys), weight 2 pi r: (n, n)."""
    m = order
    gx, gw = _gauss(order + 2)
    out = np.zeros((len(ys), len(ys)))
    for f in range((len(ys) - 1) // m):
        nodes = np.arange(m * f, m * f + m + 1)
        length = ys[nodes[-1]] - ys[nodes[0]]
        for s, w in zip(gx, gw):
            n, _ = _shape_1d(order, s)
            out[np.ix_(nodes, nodes)] += np.outer(n, n) * 2 * np.pi * r * length / 2 * w
    return out


def solve(k, order):
    """{"force_n": total radial contact force, "y_mm", "pressure_pa": nodal pressure on r = 5 mm, "closed": bool}."""
    tube, et, _, ys = body(A_IN, B_MID, 2 * k, 10 * k, order, 0)
    ring, er, _, _ = body(B_MID, C_OUT, 3 * k, 10 * k, order, len(tube))
    nodes = np.vstack([tube, ring])
    kmat = (assemble(nodes, et, order) + assemble(nodes, er, order)).tolil()
    kt = assemble(nodes, et, order)
    nyn = len(ys)
    t_if = np.arange(len(tube) - nyn, len(tube))          # the tube's nodes on r = 5 mm, by height
    r_if = np.arange(len(tube), len(tube) + nyn)           # the ring's
    n = 2 * len(nodes)
    f = np.zeros(n)
    bore = np.arange(nyn)
    mass_bore = line_mass(order, ys, A_IN)
    f[2 * bore] = mass_bore @ np.full(nyn, BORE)
    held = np.flatnonzero(np.isclose(nodes[:, 1], 0.0))
    fixed = np.zeros(n, dtype=bool)
    fixed[2 * held] = fixed[2 * held + 1] = True
    active = np.ones(nyn, dtype=bool)
    active[0] = False                                      # held on both sides
    kmat = kmat.tocsr()
    for _ in range(50):
        # map: a pressing pair's ring radial dof is the tube's
        keep = np.arange(n)
        keep[2 * r_if[active]] = 2 * t_if[active]
        free = np.flatnonzero(~fixed & (keep == np.arange(n)))
        col = {d: i for i, d in enumerate(free)}
        tmat = sp.csr_matrix((np.ones(int((~fixed).sum())),
                              ([d for d in range(n) if not fixed[d]], [col[keep[d]] for d in range(n) if not fixed[d]])),
                             shape=(n, len(free)))
        red = (tmat.T @ kmat @ tmat).tocsc()
        u = tmat @ spla.spsolve(red, tmat.T @ f)
        # K_t u = f + the ring's force on the tube: that force at the interface, inward, is the pressure's
        contact = -(kt @ u - f)[2 * t_if]
        gap = u[2 * r_if] - u[2 * t_if]
        pulls = active & (contact < -1e-12 * abs(contact).max())
        overlaps = ~active & (gap < -1e-15) & (np.arange(nyn) > 0)
        if not pulls.any() and not overlaps.any():
            break
        active = (active & ~pulls) | overlaps
    pressure = np.linalg.solve(line_mass(order, ys, B_MID), contact)
    return {"force_n": float(contact.sum()), "y_mm": ys / MM, "pressure_pa": pressure, "closed": bool(active[1:].all()),
            "u_r_bore_top_m": float(u[2 * (nyn - 1)])}


def band_mean(result, lo_mm, hi_mm):
    """The mean contact pressure over y lo to hi mm (the integral of the nodal interpolant, exact)."""
    ys, p = result["y_mm"], result["pressure_pa"]
    # the interpolant is piecewise of the solve's order; integrate it finely on the band
    y = np.linspace(lo_mm, hi_mm, 20001)
    return float(np.trapezoid(np.interp(y, ys, p), y) / (hi_mm - lo_mm))


def lame():
    """Lame's compound cylinder, the interface pressure q (Pa), in plane strain and in plane stress."""
    out = {}
    for name in ("plane_strain", "plane_stress"):
        e, nu = ((YOUNG / (1 - POISSON ** 2), POISSON / (1 - POISSON)) if name == "plane_strain"
                 else (YOUNG, POISSON))

        def u_r(a, b, p_in, p_out, r, e=e, nu=nu):
            c1 = (p_in * a * a - p_out * b * b) / (b * b - a * a)
            c2 = (p_in - p_out) * a * a * b * b / (b * b - a * a)
            return ((1 - nu) * c1 * r + (1 + nu) * c2 / r) / e
        # the tube under the bore pressure and q outside, the ring under q inside: one u_r at r = 5 mm
        t1 = u_r(A_IN, B_MID, 1.0, 0.0, B_MID)
        t2 = -u_r(A_IN, B_MID, 0.0, 1.0, B_MID)
        r1 = u_r(B_MID, C_OUT, 1.0, 0.0, B_MID)
        out[name] = float(BORE * t1 / (t2 + r1))
    return out


def main():
    ks = [int(a) for a in sys.argv[1:]] or [1, 2, 4]
    print("lame", lame())
    for order in (1, 2):
        for k in ks:
            r = solve(k, order)
            print(f"order {order} k {k} (h {1 / k} mm): force {r['force_n']!r} N, closed {r['closed']}, mean pressure "
                  f"y 4-9 mm {band_mean(r, 4, 9)!r} Pa, y 6-9 mm {band_mean(r, 6, 9)!r} Pa, at y 7.5 mm "
                  f"{float(np.interp(7.5, r['y_mm'], r['pressure_pa']))!r} Pa", flush=True)


if __name__ == "__main__":
    main()
