# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and helpers of the 3D reacting-species verification (registration and its amendment 1).

Error norms use a collapsed Gauss rule of 4 x 4 x 4 points on every tetrahedron (exact to degree 5), written here
independently of the engine's rules.
"""
import numpy as np

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh3d import Mesh3D, box_mesh


def _collapsed_rule(n=4):
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = (g + 1) / 2, w / 2
    a, b, c = np.meshgrid(g, g, g, indexing="ij")
    wa, wb, wc = np.meshgrid(w, w, w, indexing="ij")
    x, y, z = a * (1 - b) * (1 - c), b * (1 - c), c
    weights = 6.0 * (wa * wb * wc * (1 - b) * (1 - c) ** 2).ravel()     # summing to 1 (times the volume)
    bary = np.stack([1 - x - y - z, x, y, z], axis=-1).reshape(-1, 4)
    return bary, weights


_BARY, _WEIGHTS = _collapsed_rule()


def _quadrature(mesh):
    p = mesh.nodes[mesh.tets]
    points = np.einsum("qa,tai->tqi", _BARY, p)
    volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6.0
    return points, volume


def _gradients(mesh):
    p = mesh.nodes[mesh.tets]
    inv = np.linalg.inv(p[:, 1:] - p[:, :1])
    g = np.transpose(inv, (0, 2, 1))
    return np.concatenate([-g.sum(axis=1, keepdims=True), g], axis=1)


def l2_error(mesh, nodal, exact):
    """``||c_h - c|| / ||c||`` with the degree-5 rule."""
    points, volume = _quadrature(mesh)
    fh = np.einsum("qa,ta->tq", _BARY, np.asarray(nodal)[mesh.tets])
    fe = exact(points)
    return float(np.sqrt(np.einsum("t,q,tq->", volume, _WEIGHTS, (fh - fe) ** 2)
                         / np.einsum("t,q,tq->", volume, _WEIGHTS, fe ** 2)))


def h1_error(mesh, nodal, exact_gradient):
    """``|c_h - c|_1 / |c|_1`` (seminorm), the P1 gradient constant per tetrahedron."""
    points, volume = _quadrature(mesh)
    gh = np.einsum("tai,ta->ti", _gradients(mesh), np.asarray(nodal)[mesh.tets])
    ge = exact_gradient(points)                                          # (T, q, 3)
    num = np.einsum("t,q,tqi->", volume, _WEIGHTS, (gh[:, None, :] - ge) ** 2)
    den = np.einsum("t,q,tqi->", volume, _WEIGHTS, ge ** 2)
    return float(np.sqrt(num / den))


def orders(errors):
    """Observed orders between successive refinements by two."""
    e = np.asarray(errors, dtype=float)
    return np.log2(e[:-1] / e[1:])


def first_order(name="A", k=1.0):
    return st.MassActionReaction(stoichiometry={name: -1}, forward_rate_constant=k, forward_orders={name: 1})


def closure_share(table):
    """|closure| over the largest balance term of a species table (every term, inflows per tag)."""
    terms = [abs(v) for v in (*table["diffusive_inflow"].values(), *table["advective_inflow"].values(),
                              table["production"], table["source"], table["assembled_advection"],
                              table["accumulation"])]
    return abs(table["closure"]) / max(terms)


def with_regions(mesh, split=0.5, names=("left", "right")):
    """The box mesh with two regions, x < split and x > split (by tetrahedron centroid)."""
    centroid = mesh.nodes[mesh.tets].mean(axis=1)
    regions = (centroid[:, 0] > split).astype(int)
    return Mesh3D(mesh.nodes, mesh.tets, mesh.boundary, regions=regions, region_names=list(names),
                  tagged_faces=mesh.tagged_faces)


# ---- S1: the V1 Danckwerts reactor on a box -----------------------------------------------------------------

S1_LENGTH, S1_HEIGHT, S1_SPEED, S1_RATE = 0.1, 0.005, 1e-3, 1e-2
S1_LEVELS = [(32, 2, 2), (64, 4, 4), (128, 8, 8)]


def s1_run(peclet, level):
    """The 3D solve of S1 on one level: (mesh, result, closed form)."""
    from refsol import reacting_species as rs
    L, u, k = S1_LENGTH, S1_SPEED, S1_RATE
    D = u * L / peclet
    ref = rs.danckwerts_reactor(length=L, advection_velocity=(u, 0.0), diffusion_coefficient=D,
                                first_order_rate_constant=k, reference_concentration=1.0)
    nx, ny, nz = level
    mesh = box_mesh(L, S1_HEIGHT, S1_HEIGHT, nx, ny, nz)
    result = st3.solve_species_transport_3d(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], reactions=[first_order(k=k)],
        advection_velocity=(u, 0.0, 0.0),
        mass_transfer={"x0": {"A": st.MassTransfer(mass_transfer_coefficient=u, bulk_concentration=1.0)}})
    return mesh, result, ref


def s1_run_2d(peclet, level):
    """The 2D V1 strip at the same h: (exit ratio error)."""
    from galerkin.mesh import rectangle_mesh
    from refsol import reacting_species as rs
    L, u, k = S1_LENGTH, S1_SPEED, S1_RATE
    D = u * L / peclet
    ref = rs.danckwerts_reactor(length=L, advection_velocity=(u, 0.0), diffusion_coefficient=D,
                                first_order_rate_constant=k, reference_concentration=1.0)
    nx, ny, _ = level
    mesh = rectangle_mesh(L, S1_HEIGHT, nx, ny)
    result = st.solve_species_transport(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], reactions=[first_order(k=k)],
        advection_velocity=(u, 0.0),
        mass_transfer={"left": {"A": st.MassTransfer(mass_transfer_coefficient=u, bulk_concentration=1.0)}})
    right = np.flatnonzero(np.isclose(mesh.nodes[:, 0], L))
    return float(result.concentration["A"][right].mean()), ref.exit_ratio


def exit_mean(mesh, c):
    return float(c[mesh.boundary["x1"]].mean())


# ---- S3: manufactured solutions -----------------------------------------------------------------------------
# Three species A, B, C with A + B <=> C (mass action, both directions); D_A the full tensor D0, D_B by region
# (x < 0.5 and x > 0.5; c_B's x-derivatives up to third order vanish there, so its flux and source are continuous),
# D_C constant. Steady (S3a): the exact values on x0, a mass transfer of A plus a flux on x1, a surface reaction
# C -> A plus a flux on z1, the exact diffusive fluxes elsewhere. Transient (S3b): the exact fluxes on x0 as well.

D0 = np.array([[2.0, 0.5, 0.3], [0.5, 1.5, 0.2], [0.3, 0.2, 1.0]])
DB = {"left": 1.0, "right": 1.6}
DC = 0.8
KF, KR = 3.0, 1.5
KM, CB = 0.5, 1.5                                                        # x1: mass transfer of A
KS = 0.3                                                                 # z1: C -> A on the surface
OUTWARD = {"x0": (-1, 0, 0), "x1": (1, 0, 0), "y0": (0, -1, 0), "y1": (0, 1, 0), "z0": (0, 0, -1), "z1": (0, 0, 1)}
S3_DIRECTION = np.array([1.0, 0.5, 0.25])
S3_PERIOD = 0.5                                                          # T of S3b and S3c
S3_OMEGA = 2 * np.pi                                                     # the fields' time factor 1 + sin(omega t)/2


def _sympy():
    import sympy
    return sympy


def s3_fields(sym, time_factor):
    x, y, z = sym.symbols("x y z", real=True)
    pi, sin, cos = sym.pi, sym.sin, sym.cos
    f = time_factor
    return {"A": (1 + 0.5 * sin(pi * x) * cos(pi * y / 2) * cos(pi * z / 3) + 0.2 * x) * f,
            "B": (1 + (x - sym.Rational(1, 2)) ** 4 * (0.3 + 0.2 * sin(pi * y)) * (1 + 0.2 * z)) * f,
            "C": (0.5 + 0.25 * sin(pi * x + pi * y + pi * z / 2)) * f}


def s3_speed(n, cell_peclet):
    """U of the velocity U (1, 0.5, 0.25) whose largest cell Peclet number on the n-level box is ``cell_peclet``:
    Pe = |u| h / (2 D_u), h the streamline length, D_u = u.D u / |u|^2 the smallest of the three species'."""
    from galerkin import _p1_transport as p1
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    g = _gradients(mesh)
    u = np.broadcast_to(S3_DIRECTION, (len(mesh.tets), 3))
    h = p1.streamline_length(g, u).max()
    e = S3_DIRECTION / np.linalg.norm(S3_DIRECTION)
    d = min(e @ D0 @ e, min(DB.values()), DC)
    return cell_peclet * 2 * d / (np.linalg.norm(S3_DIRECTION) * h)


class Manufactured:
    """S3a and S3b: the exact fields, sources and fluxes as callbacks of (points, time)."""

    def __init__(self, transient, velocity):
        sym = _sympy()
        x, y, z, t = sym.symbols("x y z t", real=True)
        self.transient = transient
        factor = 1 + sym.sin(S3_OMEGA * t) / 2 if transient else sym.Integer(1)
        c = s3_fields(sym, factor)
        self.velocity_expr = sym.Matrix(velocity(sym, x, t))
        rate = KF * c["A"] * c["B"] - KR * c["C"]
        R = {"A": -rate, "B": -rate, "C": rate}
        grad = {n: sym.Matrix([sym.diff(v, s) for s in (x, y, z)]) for n, v in c.items()}

        def lam(e):
            return sym.lambdify((x, y, z, t), e, "numpy")

        def tensor(name, region):
            if name == "A":
                return sym.Matrix(D0.tolist())
            if name == "B":
                return sym.eye(3) * DB[region]
            return sym.eye(3) * DC
        self.source, self.flux_expr = {}, {}
        for n in c:
            for region in ("left", "right"):
                D = tensor(n, region)
                flux = D * grad[n]
                div = sum(sym.diff(flux[k], s) for k, s in enumerate((x, y, z)))
                self.source[(n, region)] = lam(sym.diff(c[n], t) + (self.velocity_expr.T * grad[n])[0] - div - R[n])
                for tag, normal in OUTWARD.items():
                    self.flux_expr[(n, region, tag)] = lam(sum(flux[k] * normal[k] for k in range(3)))
        self.exact = {n: lam(v) for n, v in c.items()}
        self.gradient = {n: [lam(g) for g in grad[n]] for n in c}
        self.c_lam = self.exact

    @staticmethod
    def _at(points, time, f):
        return f(points[..., 0], points[..., 1], points[..., 2], 0.0 if time is None else time) + 0 * points[..., 0]

    def exact_at(self, name, time=0.0):
        return lambda p: self._at(p, time, self.exact[name])

    def gradient_at(self, name, time=0.0):
        return lambda p: np.stack([self._at(p, time, g) for g in self.gradient[name]], axis=-1)

    def source_callback(self, name):
        def source(points, time):
            left = self._at(points, time, self.source[(name, "left")])
            right = self._at(points, time, self.source[(name, "right")])
            return np.where(points[..., 0] < 0.5, left, right)
        return source

    def flux_callback(self, name, tag):
        """The inward diffusive flux n . D grad c on ``tag``, less what a mass transfer or surface reaction there gives."""
        def flux(points, time):
            left = self._at(points, time, self.flux_expr[(name, "left", tag)])
            right = self._at(points, time, self.flux_expr[(name, "right", tag)])
            q = np.where(points[..., 0] < 0.5, left, right)
            if tag == "x1" and name == "A":
                q = q - KM * (CB - self._at(points, time, self.exact["A"]))
            if tag == "z1" and name in ("A", "C"):
                sign = 1.0 if name == "A" else -1.0
                q = q - sign * KS * self._at(points, time, self.exact["C"])
            return q
        return flux

    def kwargs(self, mesh, velocity_value):
        species = [st.DilutedSpecies(name="A", diffusion_coefficient=D0),
                   st.DilutedSpecies(name="B", diffusion_coefficient=dict(DB)),
                   st.DilutedSpecies(name="C", diffusion_coefficient=DC)]
        reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": -1, "C": 1}, forward_rate_constant=KF,
                                           reverse_rate_constant=KR, forward_orders={"A": 1, "B": 1},
                                           reverse_orders={"C": 1})]
        surface = st.MassActionReaction(stoichiometry={"C": -1, "A": 1}, forward_rate_constant=KS,
                                        forward_orders={"C": 1})
        flux_tags = [t for t in OUTWARD if self.transient or t != "x0"]
        kwargs = dict(species=species, reactions=reactions, advection_velocity=velocity_value,
                      inward_species_flux={tag: {n: self.flux_callback(n, tag) for n in "ABC"} for tag in flux_tags},
                      mass_transfer={"x1": {"A": st.MassTransfer(mass_transfer_coefficient=KM, bulk_concentration=CB)}},
                      surface_reactions={"z1": [surface]},
                      species_source_density={n: self.source_callback(n) for n in "ABC"})
        if not self.transient:
            kwargs["prescribed_concentration"] = {"x0": {n: (lambda f: lambda p: f(p[:, 0], p[:, 1], p[:, 2], 0.0)
                                                             + 0 * p[:, 0])(self.exact[n]) for n in "ABC"}}
        return kwargs


def s3_mesh(n):
    return with_regions(box_mesh(1.0, 1.0, 1.0, n, n, n))


def constant_velocity(speed):
    def velocity(sym, x, t):
        return [speed * S3_DIRECTION[0], speed * S3_DIRECTION[1], speed * S3_DIRECTION[2]]
    return velocity


def varying_velocity(speed):
    """S3b(ii): u = U (1 + 0.5 sin(pi t / T)) (1, 0.5 x, 0)."""
    def velocity(sym, x, t):
        a = speed * (1 + 0.5 * sym.sin(sym.pi * t / S3_PERIOD))
        return [a, a * 0.5 * x, 0 * x]
    return velocity


def varying_velocity_callback(speed):
    def velocity(X, Y, Z, T):
        a = speed * (1 + 0.5 * np.sin(np.pi * T / S3_PERIOD))
        return np.stack([a + 0 * X, a * 0.5 * X, 0 * X], axis=-1)
    return velocity


S3_LEVELS = (2, 4, 8, 16)
S3A_PECLET = 2.0                                                          # the cell Peclet number on n = 4
S3B_LEVEL, S3B_STEPS, S3B_REFERENCE = 6, (4, 8, 16, 32), 512
S3C_LEVELS, S3C_PECLET = (4, 8, 16), 10.0                                 # the largest Pe on n = 4 over the run


def s3a_run(n, stabilization):
    """S3a on the n-level cube: (mesh, result, Manufactured)."""
    speed = s3_speed(4, S3A_PECLET)
    man = Manufactured(False, constant_velocity(speed))
    mesh = s3_mesh(n)
    result = st3.solve_species_transport_3d(mesh, stabilization=stabilization,
                                            **man.kwargs(mesh, tuple(speed * S3_DIRECTION)))
    return mesh, result, man


def s3b_run(half, steps, man=None):
    """S3b half "i" (constant velocity, no SUPG) or "ii" (SUPG, the varying velocity) with ``steps`` fixed steps."""
    speed = s3_speed(4, S3A_PECLET)
    if man is None:
        man = Manufactured(True, constant_velocity(speed) if half == "i" else varying_velocity(speed))
    mesh = s3_mesh(S3B_LEVEL)
    velocity = (lambda X, Y, Z, T: np.broadcast_to(speed * S3_DIRECTION, X.shape + (3,)).copy()) if half == "i" \
        else varying_velocity_callback(speed)
    initial = {n: (lambda f: lambda p: f(p[:, 0], p[:, 1], p[:, 2], 0.0) + 0 * p[:, 0])(man.exact[n]) for n in "ABC"}
    result = st3.solve_species_transport_3d(mesh, time=np.linspace(0.0, S3_PERIOD, steps + 1), time_stepping="fixed",
                                            initial_concentration=initial,
                                            stabilization="none" if half == "i" else "supg",
                                            **man.kwargs(mesh, velocity))
    return mesh, result, man


class Manufactured1:
    """S3c: one species, the full tensor D0, a first-order reaction (k = 1 1/s), the S3b(ii) velocity, the exact
    diffusive fluxes on every face."""
    RATE = 1.0

    def __init__(self, speed):
        sym = _sympy()
        x, y, z, t = sym.symbols("x y z t", real=True)
        f = 1 + sym.sin(S3_OMEGA * t) / 2
        a = (1 + 0.5 * sym.sin(sym.pi * x) * sym.cos(sym.pi * y / 2) * sym.cos(sym.pi * z / 3) + 0.2 * x) * f
        u = sym.Matrix(varying_velocity(speed)(sym, x, t))
        grad = sym.Matrix([sym.diff(a, s) for s in (x, y, z)])
        flux = sym.Matrix(D0.tolist()) * grad
        div = sum(sym.diff(flux[k], s) for k, s in enumerate((x, y, z)))

        def lam(e):
            return sym.lambdify((x, y, z, t), e, "numpy")
        self.exact = lam(a)
        self.source = lam(sym.diff(a, t) + (u.T * grad)[0] - div + self.RATE * a)
        self.flux = {tag: lam(sum(flux[k] * nrm[k] for k in range(3))) for tag, nrm in OUTWARD.items()}
        self.speed = speed

    def kwargs(self):
        at = Manufactured._at
        return dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=D0)],
                    reactions=[first_order(k=self.RATE)], advection_velocity=varying_velocity_callback(self.speed),
                    inward_species_flux={tag: {"A": (lambda f: lambda p, time: at(p, time, f))(f)}
                                         for tag, f in self.flux.items()},
                    species_source_density={"A": lambda p, time: at(p, time, self.source)},
                    initial_concentration={"A": lambda p: self.exact(p[:, 0], p[:, 1], p[:, 2], 0.0) + 0 * p[:, 0]},
                    stabilization="supg", time_stepping="fixed")


def s3c_speed():
    """U of S3c: the largest cell Peclet number of D0 along (1, 0.5 x, 0) on n = 4 over the run, at the largest
    amplitude 1.5 U, is S3C_PECLET (so about 2 to 10 over the levels and the run)."""
    from galerkin import _p1_transport as p1
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    cen = mesh.nodes[mesh.tets].mean(axis=1)
    u = np.stack([np.ones(len(cen)), 0.5 * cen[:, 0], np.zeros(len(cen))], axis=1)
    h = p1.streamline_length(_gradients(mesh), u)
    speed = np.linalg.norm(u, axis=1)
    du = np.einsum("ti,ij,tj->t", u, D0, u) / speed ** 2
    return S3C_PECLET / (1.5 * float(np.max(speed * h / (2 * du))))


def s3c_run(n, man=None):
    man = man or Manufactured1(s3c_speed())
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    result = st3.solve_species_transport_3d(mesh, time=np.linspace(0.0, S3_PERIOD, 2 * n + 1), **man.kwargs())
    error = l2_error(mesh, result.states[-1].concentration["A"],
                     lambda p: man.exact(p[..., 0], p[..., 1], p[..., 2], S3_PERIOD) + 0 * p[..., 0])
    return mesh, result, error


# ---- S2: Graetz problems ------------------------------------------------------------------------------------
# S2a (amendment 1 items 3-4): square duct of side a = D_h = 1 m along x, the fully developed Poiseuille series as a
# nodal velocity, Pe_h = 200 from the discrete inlet flux, c = 1 prescribed on x0 and 0 on the walls, outlet natural,
# no stabilization, length 0.16 D_h Pe_h = 32 m, box_mesh(32, 1, 1, 8 n, n, n); the decay rate of ln theta_m (the
# cup-mixing value on each node plane) per unit x* = x / (D_h Pe_h), fitted over the planes with 0.08 <= x* <= 0.14,
# against 4 Nu_T = 11.910 (the amendment's Chebyshev solve).

S2A_RATE = 11.910
S2_PECLET = 200.0
S2_WINDOW = (0.08, 0.14)


def square_duct_series(y, z, a=1.0):
    """The fully developed velocity w of -lap w = 1 on (0, a)^2 with w = 0 on the walls, by the single series
    sum over odd n of 4 a^2 / (pi^3 n^3) (1 - cosh(n pi (z - a/2) / a) / cosh(n pi / 2)) sin(n pi y / a), summed
    until the terms' bound 4 a^2 / (pi^3 n^3) falls below 1e-14 of the centre value. Returns (w, the last n)."""
    y, z = np.asarray(y, dtype=float), np.asarray(z, dtype=float)
    w = np.zeros(np.broadcast(y, z).shape)
    centre, n = 0.0, 1
    s = np.abs(z - a / 2)
    while True:
        b = n * np.pi / a
        ratio = np.exp(b * (s - a / 2)) * (1 + np.exp(-2 * b * s)) / (1 + np.exp(-b * a))   # cosh ratio, no overflow
        coef = 4 * a * a / (np.pi ** 3 * n ** 3)
        w += coef * (1 - ratio) * np.sin(b * y)
        centre += coef * (1 - 2 * np.exp(-b * a / 2) / (1 + np.exp(-b * a))) * np.sin(n * np.pi / 2)
        if coef < 1e-14 * abs(centre):
            return w, n
        n += 2


def chebyshev_duct(N, a=1.0):
    """-lap w = 1 on (0, a)^2, w = 0 on the walls, by Chebyshev collocation on (N + 1)^2 points (solved by
    diagonalizing the 1D second-derivative matrix). Returns (the 1D points, w (N + 1, N + 1))."""
    k = np.arange(N + 1)
    x = np.cos(np.pi * k / N)
    c = np.ones(N + 1)
    c[0] = c[-1] = 2
    c *= (-1.0) ** k
    dX = x[:, None] - x[None, :]
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(axis=1))
    D2 = (D @ D)[1:-1, 1:-1] * (2 / a) ** 2
    lam, V = np.linalg.eig(D2)
    lam, V = lam.real, V.real
    Vi = np.linalg.inv(V)
    F = -np.ones((N - 1, N - 1))
    G = Vi @ F @ Vi.T
    U = V @ (G / (lam[:, None] + lam[None, :])) @ V.T
    w = np.zeros((N + 1, N + 1))
    w[1:-1, 1:-1] = U
    return (x + 1) / 2 * a, w


def chebyshev_interpolation(nodes, points):
    """The barycentric interpolation matrix from Chebyshev points ``nodes`` (first kind of extrema) to ``points``."""
    N = len(nodes) - 1
    wt = (-1.0) ** np.arange(N + 1)
    wt[0] *= 0.5
    wt[-1] *= 0.5
    d = points[:, None] - nodes[None, :]
    exact = np.abs(d) < 1e-15
    d[exact] = 1.0
    M = wt / d
    M /= M.sum(axis=1, keepdims=True)
    for i, j in zip(*np.nonzero(exact)):
        M[i] = 0.0
        M[i, j] = 1.0
    return M


def series_against_chebyshev(n, N=128):
    """The largest difference of the series and the Chebyshev solve at the (n + 1)^2 cross-section grid points."""
    g = np.linspace(0.0, 1.0, n + 1)
    Y, Z = np.meshgrid(g, g, indexing="ij")
    w, _ = square_duct_series(Y, Z)
    x, wc = chebyshev_duct(N)
    M = chebyshev_interpolation(x, g)
    return float(np.abs(M @ wc @ M.T - w).max())


def plane_triangles(ny, nz):
    """The Kuhn faces of a box_mesh cross-section x = const, as (j, k) grid triangles: the diagonal of each cell
    joins (j, k) and (j + 1, k + 1)."""
    tris = []
    for j in range(ny):
        for k in range(nz):
            tris.append(((j, k), (j + 1, k), (j + 1, k + 1)))
            tris.append(((j, k), (j, k + 1), (j + 1, k + 1)))
    return tris


def _p1p1(area, f, g):
    """int f g over triangles (T,) of P1 fields given at their corners (T, 3)."""
    return area / 12.0 * ((f * g).sum(axis=1) + f.sum(axis=1) * g.sum(axis=1))


def cup_mixing_planes(mesh, w, c, shape):
    """(x of each node plane, theta_m = int w c dA / int w dA there) of a box_mesh of ``shape`` (nx, ny, nz)."""
    nx, ny, nz = shape

    def nid(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k
    tris = np.array(plane_triangles(ny, nz))                            # (T, 3, 2)
    xs, theta = [], []
    for i in range(nx + 1):
        ids = nid(i, tris[..., 0], tris[..., 1])
        p = mesh.nodes[ids]
        e1, e2 = p[:, 1, 1:] - p[:, 0, 1:], p[:, 2, 1:] - p[:, 0, 1:]
        area = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
        xs.append(float(mesh.nodes[nid(i, 0, 0), 0]))
        theta.append(float(_p1p1(area, w[ids], c[ids]).sum() / _p1p1(area, w[ids], np.ones_like(w[ids])).sum()))
    return np.array(xs), np.array(theta)


def decay_rate(x_star, theta, window=S2_WINDOW):
    """Minus the least-squares slope of ln theta against x* over the planes inside ``window``."""
    inside = (x_star >= window[0] - 1e-12) & (x_star <= window[1] + 1e-12)
    return -float(np.polyfit(x_star[inside], np.log(theta[inside]), 1)[0])


def s2a_run(n):
    """S2a at n cells across: (rate, details)."""
    import warnings
    shape = (8 * n, n, n)
    length = 0.16 * S2_PECLET
    mesh = box_mesh(length, 1.0, 1.0, *shape)
    w, last = square_duct_series(mesh.nodes[:, 1], mesh.nodes[:, 2])
    velocity = np.zeros((mesh.nodes.shape[0], 3))
    velocity[:, 0] = w
    faces = mesh.tagged_faces["x0"]
    p = mesh.nodes[faces]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    exact_p1 = float(np.sum(area * w[faces].mean(axis=1)))             # the P1 trace's exact integral
    flux = engine_inlet_flux(mesh, velocity, "x0")                       # as the engine integrates it
    mean = flux / 1.0
    D = mean * 1.0 / S2_PECLET
    walls = {tag: {"A": 0.0} for tag in ("y0", "y1", "z0", "z1")}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = st3.solve_species_transport_3d(
            mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=D)], advection_velocity=velocity,
            prescribed_concentration={"x0": {"A": 1.0}, **walls})
    x, theta = cup_mixing_planes(mesh, w, result.concentration["A"], shape)
    rate = decay_rate(x / (1.0 * S2_PECLET), theta)
    return rate, {"mesh": mesh, "result": result, "flux": flux, "exact_p1_flux": exact_p1, "terms": last,
                  "warnings": caught}


def engine_inlet_flux(mesh, velocity, tag):
    """-int u . n over the faces of ``tag`` (the inward volume flow), with the engine's own face rule and trace."""
    problem = st3._Problem(mesh, [st.DilutedSpecies(name="A", diffusion_coefficient=1.0)], [], velocity, None, None,
                           None, None, None, None, "none", False, "direct")
    faces, points, _shape, weights, normal = problem.own_face_geo(tag)
    un = np.einsum("fqi,fi->fq", problem.boundary_velocity(faces, points, 0.0), normal)
    return -float(np.sum(weights * un))
