"""The rotating disc under a circular pole (a disc brake at low magnetic Reynolds number).

A copper disc (R 0.1 m, d 2 mm) rotates about z between two flux walls at z = +-g/2 (g = 2d) that carry the wall
potential of a circular pole (radius a 20 mm, centre c 60 mm from the axis, B0 0.1 T). The steady problem (A-phi,
angular_frequency=0) with a Rotation of the disc gives the braking torque.

References:

- the thin-disc closed form at Rm -> 0 with a sharp pole edge, by the image method (the problem Smythe treated in
  1942; derived here, the formula itself not checked against that paper):
  T = -(sigma d Omega B0^2 pi a^2 c^2 / 2) [1 - a^2 R^2 / (R^2 - c^2)^2];
- an independent 2D thin-sheet solve, div sigma(-grad phi + Omega rho Bz) = 0 with J.n = 0 at the rim, with
  scikit-fem P2 on a mesh whose edges follow the pole's circle; with the 3D solve's own mid-plane Bz it removes the
  fringing of the field between the walls from the comparison.
"""

import numpy as np

R, A, C = 0.1, 0.02, 0.06
D, G = 0.002, 0.004
R_OUT = 0.15
SIGMA, B0 = 5.8e7, 0.1
MU0 = 4e-7 * np.pi
OMEGA = 1e-3 / (MU0 * SIGMA * R * D)          # Rm = mu0 sigma Omega R d = 1e-3


def plane(n_theta):
    """(points (P, 2), triangles (F, 3)) of the polar mesh: a fan, n_theta/8 rings in the disc, 3 graded outside."""
    n_r = n_theta // 8
    radii = list(np.linspace(0, R, n_r + 1)[1:])
    step, r = (R / n_r) * 1.5, R
    for _ in range(3):
        r = min(r + step, R_OUT)
        radii.append(r)
        step *= 1.5
    radii[-1] = R_OUT
    t = np.linspace(0, 2 * np.pi, n_theta, endpoint=False)
    pts = [np.zeros((1, 2))] + [np.c_[ri * np.cos(t), ri * np.sin(t)] for ri in radii]
    P = np.vstack(pts)
    tri = []
    ring = lambda k, j: 1 + k * n_theta + (j % n_theta)
    for j in range(n_theta):
        tri.append((0, ring(0, j), ring(0, j + 1)))
    for k in range(len(radii) - 1):
        for j in range(n_theta):
            a, b, c, d = ring(k, j), ring(k, j + 1), ring(k + 1, j), ring(k + 1, j + 1)
            tri += [(a, b, d), (a, d, c)]
    return P, np.asarray(tri), np.asarray(radii)


def build(n_theta, g=G):
    from galerkin.mesh3d import Mesh3D
    P, tri, radii = plane(n_theta)
    zs = np.array([-g / 2, -D / 2, 0.0, D / 2, g / 2])
    n = len(P)
    nodes = np.vstack([np.c_[P, np.full(n, z)] for z in zs])
    tets, layer, col = [], [], []
    for L in range(len(zs) - 1):
        for f, (a, b, c) in enumerate(tri):
            a, b, c = sorted((a, b, c))
            lo = np.array([a, b, c]) + L * n
            hi = lo + n
            tets += [(lo[0], lo[1], lo[2], hi[2]), (lo[0], lo[1], hi[1], hi[2]), (lo[0], hi[0], hi[1], hi[2])]
            layer += [L] * 3
            col += [f] * 3
    tets = np.asarray(tets)
    layer, col = np.asarray(layer), np.asarray(col)
    cen = nodes[tets].mean(axis=1)
    disc = (np.hypot(cen[:, 0], cen[:, 1]) < R) & (np.abs(cen[:, 2]) < D / 2)
    regions = disc.astype(int)
    probe = Mesh3D(nodes, tets, regions=regions, region_names=["air", "disc"])
    faces = probe.outward_boundary_faces()
    fz = nodes[faces][:, :, 2]
    lo, hi = np.all(np.isclose(fz, -g / 2), axis=1), np.all(np.isclose(fz, g / 2), axis=1)
    tagged = {"z0": faces[lo], "z1": faces[hi], "outer": faces[~(lo | hi)]}
    mesh = Mesh3D(nodes, tets, regions=regions, region_names=["air", "disc"], tagged_faces=tagged)
    return mesh, {"n_theta": n_theta, "tets": int(len(tets)), "layer": layer, "column": col, "plane": (P, tri),
                  "radii": radii}


def pole_potential(c=C, a=A, b0=B0):
    def wall(points):
        p = np.asarray(points, dtype=float)
        sx, sy = p[:, 0] - c, p[:, 1]
        s2 = sx * sx + sy * sy
        k = np.where(s2 <= a * a, 0.5 * b0, 0.5 * b0 * a * a / np.maximum(s2, 1e-300))
        out = np.zeros(p.shape, dtype=complex)
        out[:, 0] = -k * sy
        out[:, 1] = k * sx
        return out
    return wall


def solve(mesh, omega=OMEGA, c=C, accept_peclet=False):
    from galerkin.eddy_current3d import Rotation, solve_eddy_current_3d
    sigma = np.where(mesh.regions == 1, SIGMA, 0.0)
    return solve_eddy_current_3d(mesh, angular_frequency=0.0, electrical_conductivity=sigma, flux_walls=["z0", "z1"],
                                 wall_vector_potential=pole_potential(c=c),
                                 motion=[Rotation(["disc"], (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), float(omega))],
                                 accept_peclet=accept_peclet)


# ----------------------------------------------------------------------------- the 2D thin-sheet reference




def disc_mesh(n_pole=256, rings=24, r=R, a=A, c=C, h_far=None):
    from scipy.spatial import Delaunay
    """Points: rings around the pole centre (inside and out, the ring s = a exact), the rim, and a fill."""
    pts = [np.array([[c, 0.0]])]
    th = np.linspace(0, 2 * np.pi, n_pole, endpoint=False)
    ds = 2 * np.pi * a / n_pole
    s = a - ds * np.arange(0, rings)[::-1]          # rings inward at spacing ds
    s = s[s > 2 * ds]
    for si in np.r_[np.linspace(2 * ds, s[0], max(3, int(s[0] / ds / 2)))[:-1], s]:
        m = max(8, int(round(2 * np.pi * si / ds)))
        t = np.linspace(0, 2 * np.pi, m, endpoint=False)
        pts.append(np.c_[c + si * np.cos(t), si * np.sin(t)])
    for k in range(1, rings):                         # outside the pole
        si = a + ds * k
        t = th + 0.5 * (k % 2) * (th[1] - th[0])
        pts.append(np.c_[c + si * np.cos(t), si * np.sin(t)])
    h_far = h_far or 4 * ds
    m = int(round(2 * np.pi * r / h_far))
    t = np.linspace(0, 2 * np.pi, m, endpoint=False)
    pts.append(np.c_[r * np.cos(t), r * np.sin(t)])
    g = np.arange(-r, r + h_far, h_far)
    X, Y = np.meshgrid(g, g)
    P = np.c_[X.ravel(), Y.ravel()]
    rho = np.hypot(P[:, 0], P[:, 1])
    sp = np.hypot(P[:, 0] - c, P[:, 1])
    keep = (rho < r - 0.7 * h_far) & (np.abs(sp - a) > ds * rings + 0.7 * h_far)
    keep &= ~(sp < a)                                 # the pole is filled by its rings
    pts.append(P[keep])
    P = np.vstack(pts)
    tri = Delaunay(P).simplices
    cen = P[tri].mean(axis=1)
    tri = tri[np.hypot(cen[:, 0], cen[:, 1]) < r]
    used, tri = np.unique(tri, return_inverse=True)       # drop the points no triangle uses
    return P[used], tri.reshape(-1, 3)


def thin_disc_torque(sigma=5.8e7, d=0.002, omega=1.0, b0=0.1, Bz=None, n_pole=256, rings=24, c=C, intorder=None):
    """(torque, mesh counts) of the 2D thin-sheet reference; Bz a callable (x, y) -> T, or None for B0 inside the
    sharp pole."""
    from skfem import (
        Basis,
        BilinearForm,
        ElementTriP2,
        Functional,
        LinearForm,
        MeshTri,
        condense,
    )
    from skfem import solve as solve_2d
    from skfem.helpers import dot, grad
    P, tri = disc_mesh(n_pole, rings, c=c)
    mesh = MeshTri(P.T.copy(), tri.T.copy())
    s_t = np.hypot(P[tri][:, :, 0] - c, P[tri][:, :, 1])
    inside = np.all(s_t <= A * (1 + 1e-9), axis=1)
    crossing = np.any(s_t < A * (1 - 1e-6), axis=1) & np.any(s_t > A * (1 + 1e-6), axis=1)
    e = ElementTriP2()
    basis = Basis(mesh, e, intorder=intorder) if intorder else Basis(mesh, e)

    if Bz is None:
        pole = basis.with_elements(np.flatnonzero(inside))

        def bz(x, y):
            return b0 * np.ones_like(x)
        src_basis = pole
    else:
        src_basis = basis

        def bz(x, y):
            return Bz(x, y)

    @BilinearForm
    def k(u, v, w):
        return dot(grad(u), grad(v))

    @LinearForm
    def f(v, w):
        x, y = w.x
        b = bz(x, y)
        return omega * b * (x * grad(v)[0] + y * grad(v)[1])       # f = Omega Bz rho

    K = k.assemble(basis)
    F = f.assemble(src_basis)
    # fix one dof (Neumann problem; the source has zero net flux)
    D = np.array([0])
    phi = solve_2d(*condense(K, F, D=D))
    # torque: T_z = int d (rho x (J x B))_z = -d int Bz rho . J,  J = sigma (f - grad phi)
    g = src_basis.interpolate(phi)

    @Functional
    def t(w):
        x, y = w.x
        b = bz(x, y)
        jx = sigma * (omega * b * x - w["phi"].grad[0])
        jy = sigma * (omega * b * y - w["phi"].grad[1])
        return -d * b * (x * jx + y * jy)
    T = t.assemble(src_basis, phi=g)
    return T, {"nodes": len(P), "triangles": len(tri), "crossing": int(crossing.sum()), "dofs": basis.N}


def closed_form(sigma=SIGMA, d=D, omega=OMEGA, b0=B0, a=A, c=C, r=R):
    return -(sigma * d * omega * b0 ** 2 * np.pi * a ** 2 * c ** 2 / 2) * (1 - a ** 2 * r ** 2 / (r ** 2 - c ** 2) ** 2)


def midplane_bz(info, result):
    """Bz(x, y): the mean of the two disc layers' per-tetrahedron Bz in each prism column of the polar mesh."""
    P, tri = info["plane"]
    n = info["n_theta"]
    bz = np.real(result.magnetic_flux_density[:, 2, 0])
    keep = (info["layer"] == 1) | (info["layer"] == 2)
    count = np.bincount(info["column"][keep], minlength=len(tri))
    column = np.bincount(info["column"][keep], weights=bz[keep], minlength=len(tri)) / np.maximum(count, 1)
    radii = info["radii"]

    def inside(points, t):
        a, b, c = P[tri[t, 0]], P[tri[t, 1]], P[tri[t, 2]]
        v0, v1, v2 = c - a, b - a, points - a
        den = v0[:, 0] * v1[:, 1] - v1[:, 0] * v0[:, 1]
        u = (v2[:, 0] * v1[:, 1] - v1[:, 0] * v2[:, 1]) / den
        w = (v0[:, 0] * v2[:, 1] - v2[:, 0] * v0[:, 1]) / den
        return (u >= -1e-12) & (w >= -1e-12) & (u + w <= 1 + 1e-12)

    def Bz(x, y):
        shape = np.shape(x)
        x, y = np.ravel(x), np.ravel(y)
        pts = np.c_[x, y]
        r = np.hypot(x, y)
        j = np.floor(np.mod(np.arctan2(y, x), 2 * np.pi) / (2 * np.pi / n)).astype(int) % n
        k = np.searchsorted(radii, r)                     # 0: the fan; k >= 1: the band between rings k-1 and k
        t = np.full(len(x), -1)
        # a ring is a polygon, so a point just inside a ring's circle may lie in the band outside its chord
        for band in (k, k + 1):
            first = np.where(band == 0, j, n + 2 * ((np.maximum(band, 1) - 1) * n + j))
            for cand in (first, np.where(band == 0, j, first + 1)):
                cand = np.clip(cand, 0, len(tri) - 1)
                hit = (t < 0) & inside(pts, cand)
                t[hit] = cand[hit]
        return np.where(t >= 0, column[np.maximum(t, 0)], 0.0).reshape(shape)
    return Bz
