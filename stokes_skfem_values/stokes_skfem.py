"""Independent scikit-fem Taylor-Hood P2-P1 solve of 2D steady Stokes (symmetric-gradient form).

Cases: S3 manufactured solution on the unit square (mu = 1, u = 0 on the boundary) and the lid-driven
cavity (mu = 1, U = 1, lid y = 1 moving +x; lid end vertices 0, interior lid vertices and lid edge
midpoints (U, 0)). Pressure mean zero by one Lagrange multiplier. Direct sparse solve.

Usage: python stokes_skfem.py check   # self checks only (no comparison values written)
       python stokes_skfem.py values  # also writes the comparison values (after the mesh is confirmed)
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import scipy
import skfem
from scipy import sparse
from scipy.sparse.linalg import spsolve
from skfem import Basis, BilinearForm, ElementTriP1, ElementTriP2, ElementVector, LinearForm, MeshTri
from skfem.helpers import ddot, div, sym_grad

MU, U_LID, N = 1.0, 1.0, 16
HERE = Path(__file__).resolve().parent


def mesh_arrays(n):
    """Vertices (i/n, j/n), k = j (n+1) + i; two counter-clockwise triangles per cell, j outer, i inner."""
    c = np.linspace(0.0, 1.0, n + 1)                 # registration supplement: linspace, not i / n
    vertices = np.array([(c[i], c[j]) for j in range(n + 1) for i in range(n + 1)], dtype=np.float64)
    k = lambda i, j: j * (n + 1) + i  # noqa: E731
    tris = []
    for j in range(n):
        for i in range(n):
            if (i + j) % 2 == 0:            # diagonal (i,j)-(i+1,j+1)
                tris += [(k(i, j), k(i + 1, j), k(i + 1, j + 1)), (k(i, j), k(i + 1, j + 1), k(i, j + 1))]
            else:                            # diagonal (i+1,j)-(i,j+1)
                tris += [(k(i, j), k(i + 1, j), k(i, j + 1)), (k(i + 1, j), k(i + 1, j + 1), k(i, j + 1))]
    return vertices, np.array(tris, dtype=np.int64)


def canonical_digest(vertices, tris):
    """Order-free SHA-256: each triangle's three vertices sorted by (x, y), the triangles sorted by those six
    values, the (T, 6) float64 C-contiguous array hashed."""
    rows = []
    for t in tris:
        pts = sorted((float(vertices[k, 0]), float(vertices[k, 1])) for k in t)
        rows.append([c for xy in pts for c in xy])
    rows.sort()
    a = np.ascontiguousarray(np.array(rows, dtype=np.float64))
    return hashlib.sha256(a.tobytes()).hexdigest()


def digests(vertices, tris):
    v = np.ascontiguousarray(vertices, dtype="<f8")
    t = np.ascontiguousarray(tris, dtype="<i8")
    return hashlib.sha256(v.tobytes()).hexdigest(), hashlib.sha256(t.tobytes()).hexdigest()


# S3 -----------------------------------------------------------------------------------------------
PI = np.pi


def u_exact(x, y):
    return np.array([PI * np.sin(PI * x) ** 2 * np.sin(2 * PI * y), -PI * np.sin(2 * PI * x) * np.sin(PI * y) ** 2])


def p_exact(x, y):
    return np.cos(PI * x) * np.cos(PI * y)


def f_s3(x, y):
    """f = -mu Lap u + grad p, differentiated by hand.

    u1 = pi sin^2(pi x) sin(2 pi y): sin^2(pi x) = (1 - cos(2 pi x)) / 2,
      d2/dx2 sin^2(pi x) = 2 pi^2 cos(2 pi x); d2/dy2 sin(2 pi y) = -4 pi^2 sin(2 pi y)
      Lap u1 = pi [2 pi^2 cos(2 pi x) sin(2 pi y) - 4 pi^2 sin^2(pi x) sin(2 pi y)]
    u2 = -pi sin(2 pi x) sin^2(pi y): Lap u2 = -pi [-4 pi^2 sin(2 pi x) sin^2(pi y) + 2 pi^2 sin(2 pi x) cos(2 pi y)]
    grad p = (-pi sin(pi x) cos(pi y), -pi cos(pi x) sin(pi y))
    """
    lap1 = PI * (2 * PI ** 2 * np.cos(2 * PI * x) * np.sin(2 * PI * y)
                 - 4 * PI ** 2 * np.sin(PI * x) ** 2 * np.sin(2 * PI * y))
    lap2 = -PI * (-4 * PI ** 2 * np.sin(2 * PI * x) * np.sin(PI * y) ** 2
                  + 2 * PI ** 2 * np.sin(2 * PI * x) * np.cos(2 * PI * y))
    return np.array([-MU * lap1 - PI * np.sin(PI * x) * np.cos(PI * y),
                     -MU * lap2 - PI * np.cos(PI * x) * np.sin(PI * y)])


def f_sympy_check(points=100):
    import sympy as sp
    X, Y = sp.symbols("x y")
    u1 = sp.pi * sp.sin(sp.pi * X) ** 2 * sp.sin(2 * sp.pi * Y)
    u2 = -sp.pi * sp.sin(2 * sp.pi * X) * sp.sin(sp.pi * Y) ** 2
    p = sp.cos(sp.pi * X) * sp.cos(sp.pi * Y)
    f1 = -MU * (sp.diff(u1, X, 2) + sp.diff(u1, Y, 2)) + sp.diff(p, X)
    f2 = -MU * (sp.diff(u2, X, 2) + sp.diff(u2, Y, 2)) + sp.diff(p, Y)
    g1, g2 = sp.lambdify((X, Y), f1, "numpy"), sp.lambdify((X, Y), f2, "numpy")
    div_u = sp.simplify(sp.diff(u1, X) + sp.diff(u2, Y))
    rng = np.random.default_rng(0)
    x, y = rng.random(points), rng.random(points)
    hand = f_s3(x, y)
    ref = np.array([g1(x, y), g2(x, y)])
    return float(np.max(np.abs(hand - ref)) / np.max(np.abs(ref))), str(div_u)


# assembly -------------------------------------------------------------------------------------------

@BilinearForm
def viscous(u, v, w):
    return 2.0 * MU * ddot(sym_grad(u), sym_grad(v))


@BilinearForm
def pressure_div(u, q, w):
    return -q * div(u)


@LinearForm
def mean(q, w):
    return q


def load_form():
    @LinearForm
    def load(v, w):
        f = f_s3(w.x[0], w.x[1])
        return f[0] * v.value[0] + f[1] * v.value[1]
    return load


def build(n):
    vertices, tris = mesh_arrays(n)
    mesh = MeshTri(vertices.T.copy(), tris.T.copy())
    return vertices, tris, mesh


def choose_load_order(mesh):
    """Smallest intorder in 8..16 whose load vector is within 1e-14 (relative max) of intorder + 4's."""
    element = ElementVector(ElementTriP2())
    history = []
    for order in (8, 10, 12, 14, 16):
        lo = load_form().assemble(Basis(mesh, element, intorder=order))
        hi = load_form().assemble(Basis(mesh, element, intorder=order + 4))
        diff = float(np.max(np.abs(lo - hi)) / np.max(np.abs(hi)))
        history.append((order, diff))
        if diff <= 1e-14:
            return order, history
    raise RuntimeError(f"no load order met 1e-14: {history}")


def solve(mesh, case, load_order=None):
    ev, ep = ElementVector(ElementTriP2()), ElementTriP1()
    bu = Basis(mesh, ev, intorder=4)
    bp = Basis(mesh, ep, intorder=4)
    a = viscous.assemble(bu)
    b = pressure_div.assemble(bu, bp)              # (np, nu): rows q, columns u
    c = mean.assemble(bp)
    nu, n_p = bu.N, bp.N
    if case == "s3":
        f = load_form().assemble(Basis(mesh, ev, intorder=load_order))
    else:
        f = np.zeros(nu)
    k = sparse.bmat([[a, b.T, None], [b, None, sparse.csr_matrix(c[:, None])],
                     [None, sparse.csr_matrix(c[None, :]), None]], format="csr")
    rhs = np.concatenate([f, np.zeros(n_p + 1)])
    # Dirichlet: every boundary P2 node (vertices and edge midpoints) of the velocity
    boundary = bu.get_dofs().all()                 # all velocity dofs on the boundary facets (incl. vertices)
    x = np.zeros(k.shape[0])
    if case == "cavity":
        locs = bu.doflocs                          # (2, nu)
        on_lid = (locs[1] == 1.0) & (locs[0] > 0.0) & (locs[0] < 1.0)
        comp = component_of(bu)
        lid_x = boundary[on_lid[boundary] & (comp[boundary] == 0)]
        x[lid_x] = U_LID
    free = np.setdiff1d(np.arange(k.shape[0]), boundary)
    sol = x.copy()
    kff = k[free][:, free].tocsc()
    sol[free] = spsolve(kff, rhs[free] - k[free] @ x)
    return bu, bp, sol[:nu], sol[nu:nu + n_p], float(sol[-1]), b, c


def component_of(bu):
    nu = bu.N
    comp = np.full(nu, -1, dtype=int)
    for i in range(bu.nodal_dofs.shape[0]):
        comp[bu.nodal_dofs[i]] = i
    for i in range(bu.facet_dofs.shape[0]):
        comp[bu.facet_dofs[i]] = i
    return comp


def main(mode):
    vertices, tris, mesh = build(N)
    hv, ht = digests(vertices, tris)
    out = {"tool": {"scikit-fem": skfem.__version__, "numpy": np.__version__, "scipy": scipy.__version__},
           "mesh": {"n": N, "vertices": len(vertices), "triangles": len(tris), "sha256_vertices": hv,
                    "sha256_triangles": ht, "sha256_canonical": canonical_digest(vertices, tris)}}
    f_err, div_u = f_sympy_check()
    out["f_sympy_max_rel"], out["div_u_symbolic"] = f_err, div_u
    order, hist = choose_load_order(mesh)
    out["load_intorder"], out["load_order_history"] = order, hist
    for case in ("s3", "cavity"):
        bu, bp, u, p, lam, b, c = solve(mesh, case, order)
        comp = component_of(bu)
        locs = bu.doflocs
        info = {"pressure_mean": float(c @ p), "lagrange_multiplier": lam,
                "discrete_divergence_max": float(np.max(np.abs(b @ u))), "velocity_dofs": int(bu.N),
                "pressure_dofs": int(bp.N)}
        if case == "s3":
            ue = u_exact(locs[0], locs[1])
            exact = np.where(comp == 0, ue[0], ue[1])
            pe = p_exact(bp.doflocs[0], bp.doflocs[1])
            info["velocity_max_err"] = float(np.max(np.abs(u - exact)))
            info["velocity_max_err_rel"] = info["velocity_max_err"] / float(np.max(np.abs(exact)))
            info["pressure_max_err"] = float(np.max(np.abs(p - pe)))
        else:
            centre = np.flatnonzero((np.abs(locs[0] - 0.5) < 1e-12) & (np.abs(locs[1] - 0.5) < 1e-12))
            info["centre_velocity"] = [float(u[d]) for d in sorted(centre, key=lambda d: comp[d])]
        out[case] = info
        if mode == "values":
            key = np.round(locs.T, 12)
            pairs = {}
            for d in range(bu.N):
                pairs.setdefault((key[d, 0], key[d, 1]), [None, None])[comp[d]] = float(u[d])
            vel = sorted((x, y, ux, uy) for (x, y), (ux, uy) in pairs.items())
            pk = np.round(bp.doflocs.T, 12)
            pres = sorted((float(pk[i, 0]), float(pk[i, 1]), float(p[i])) for i in range(bp.N))
            np.savez(HERE / f"{case}_values.npz", velocity=np.array(vel), pressure=np.array(pres))
    (HERE / f"report_{mode}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "check")
