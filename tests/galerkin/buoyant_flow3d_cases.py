# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the 3D buoyant flow registration (G1-G18): cube meshes with the registered corner split, the
side-heated and bottom-heated cubes, the manufactured solution and helpers.

The corner rule: a fluid tetrahedron whose four vertices lie on the fluid's no-slip boundary (its outer walls and
the fluid-solid interface) is replaced, in place, by (m, b, c, d), (a, m, c, d), (a, b, m, d), (a, b, c, m), m
its centroid appended as a new node (the rule of the 3D Stokes and Navier-Stokes tests)."""
import numpy as np

from galerkin import _stokes3d_adapter as adapter
from galerkin import _stokes3d_common as common
from galerkin.buoyant_flow3d import solve_buoyant_flow_3d
from galerkin.mesh3d import OUTWARD_FACES, Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

PR = 0.71
BETA = 1e-3
FACES = ("x0", "x1", "y0", "y1", "z0", "z1")


def split_fluid_corners(mesh, fluid_ids, walls=None):
    """The registered corner split of the fluid tetrahedra (region ids in ``fluid_ids``). ``walls``: the exterior
    face tags that are no-slip (default every tag); the fluid-solid interface always is."""
    walls = list(mesh.tagged_faces) if walls is None else list(walls)
    tets, regions = mesh.tets, np.asarray(mesh.regions)
    fluid = np.isin(regions, list(fluid_ids))
    keys = np.sort(tets[:, OUTWARD_FACES].reshape(-1, 3), axis=1)
    owner = np.repeat(np.arange(len(tets)), 4)
    face_owners = {}
    for key, t in zip(map(tuple, keys.tolist()), owner.tolist()):
        face_owners.setdefault(key, []).append(t)
    wall_nodes = np.zeros(mesh.num_nodes, dtype=bool)
    for tag in walls:
        for f in np.asarray(mesh.tagged_faces[tag]).tolist():
            if any(fluid[t] for t in face_owners[tuple(sorted(f))]):
                wall_nodes[f] = True
    for key, ts in face_owners.items():
        if len(ts) == 2 and fluid[ts[0]] != fluid[ts[1]]:
            wall_nodes[list(key)] = True
    locked = fluid & wall_nodes[tets].all(axis=1)
    nodes, out, out_regions = [mesh.nodes], [], []
    new = 0
    for t, tet in enumerate(tets):
        if not locked[t]:
            out.append(tet)
            out_regions.append(regions[t])
            continue
        m = mesh.num_nodes + new
        new += 1
        a, b, c, d = (int(v) for v in tet)
        nodes.append(((mesh.nodes[a] + mesh.nodes[b] + mesh.nodes[c] + mesh.nodes[d]) / 4)[None, :])
        out += [[m, b, c, d], [a, m, c, d], [a, b, m, d], [a, b, c, m]]
        out_regions += [regions[t]] * 4
    return Mesh3D(np.vstack(nodes), np.asarray(out, dtype=np.int64), regions=np.asarray(out_regions, dtype=int),
                  region_names=mesh.region_names, tagged_faces=mesh.tagged_faces)


def with_regions(mesh, solid, names=("solid", "fluid")):
    """The mesh with regions from a predicate on tetrahedron centroids: ``solid(centroids)`` True -> names[0]."""
    centroids = mesh.nodes[mesh.tets].mean(axis=1)
    if solid is None:
        return Mesh3D(mesh.nodes, mesh.tets, regions=np.zeros(mesh.num_tets, dtype=int), region_names=["fluid"],
                      tagged_faces=dict(mesh.tagged_faces))
    regions = np.where(solid(centroids), 0, 1)
    return Mesh3D(mesh.nodes, mesh.tets, regions=regions, region_names=list(names),
                  tagged_faces=dict(mesh.tagged_faces))


def cube(n, solid=None, walls=None, size=(1.0, 1.0, 1.0)):
    """box_mesh(n^3) with region "fluid" (or "solid" where ``solid(centroids)``), the fluid's corners split."""
    m = with_regions(box_mesh(*size, n, n, n), solid)
    return split_fluid_corners(m, [m.region_names.index("fluid")], walls)


def nondimensional(ra, *, hot="x0", pr=PR):
    """The registered nondimensional set: L = 1, k = rho_c = rho = 1, mu = Pr, beta = 1e-3, |g| = Ra Pr / beta
    along -z, T_ref = 1/2; T = 1 on ``hot`` and 0 on the opposite face."""
    cold = {"x0": "x1", "z0": "z1", "z1": "z0"}[hot]
    return dict(fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=pr, thermal_conductivity=1.0,
                volumetric_heat_capacity=1.0, isobaric_expansion_coefficient=BETA, reference_temperature=0.5,
                gravitational_acceleration=(0.0, 0.0, -ra * pr / BETA),
                prescribed_velocity={t: (0.0, 0.0, 0.0) for t in FACES},
                prescribed_temperature={hot: 1.0, cold: 0.0})


def cavity(n, ra, *, hot="x0", stabilization="supg", **extra):
    """The G4 cube (hot="x0"), or heated from below (hot="z0") or above (hot="z1"), solved."""
    mesh = cube(n)
    kwargs = nondimensional(ra, hot=hot)
    kwargs["stabilization"] = stabilization
    kwargs.update(extra)
    return mesh, solve_buoyant_flow_3d(mesh, **kwargs)


def heat_rates(result, hot="x0", cold="x1"):
    """The heat rates into the fluid at the hot face and out at the cold face (residual-based reactions summed
    over each face's P2 dofs)."""
    quad = QuadraticMesh3D(result.mesh)
    reaction = np.asarray(result.heat.reaction_heat_rate)
    out = []
    for tag in (hot, cold):
        dofs = np.unique(quad.lift_faces(np.asarray(result.mesh.tagged_faces[tag])))
        out.append(float(reaction[dofs].sum()))
    return out[0], -out[1]


def velocity_points(result):
    return np.asarray(QuadraticMesh3D(result.fluid_mesh).nodes)


def temperature_points(result):
    return np.asarray(QuadraticMesh3D(result.mesh).nodes)


def keyed(points, values):
    """Rows (x, y, z, values...) sorted by the coordinates rounded to 1e-12."""
    keys = np.round(np.asarray(points, dtype=float), 12)
    rows = np.column_stack([keys, np.asarray(values, dtype=float).reshape(len(keys), -1)])
    return rows[np.lexsort((rows[:, 2], rows[:, 1], rows[:, 0]))]


def mean_free(mesh, pressure):
    """The P1 pressure minus its mean int p / int 1 over ``mesh``."""
    gradients, volumes = adapter.geometry(mesh)
    weights = np.bincount(mesh.tets.ravel(), weights=np.repeat(volumes / 4, 4), minlength=mesh.num_nodes)
    p = np.asarray(pressure, dtype=float)
    return p - (weights @ p) / weights.sum()


# -- G1: the manufactured solution ------------------------------------------------------------------

#: the G1 set: buoyancy and advection strong enough that the registered injections move the solution by more than
#: ten times its discretization error at n = 4
G1 = dict(rho=1.0, mu=0.5, k_f=0.25, k_s=1.0, rc=12.0, beta=0.02, t_ref=1.5, g=(-900.0, 1000.0, -1100.0))
#: the set of the stored scikit-fem values (amendment item 10), fluid only, written before the solver
ITEM10 = dict(rho=1.0, mu=0.5, k_f=1.0, k_s=4.0, rc=2.0, beta=0.02, t_ref=1.5, g=(50.0, -75.0, -150.0))


def manufactured_fields(layer, c=None):
    """Exact (u, p, T) and the forcing (f, Q) as NumPy callables of (x, y, z); ``layer`` None (fluid only) or 0.5
    (solid above z = 1/2, k_s = 4, rho_c = 0; the fluid below).

    psi = sin^2(pi x) sin^2(pi y) s(z) / 4 with s = sin^2(pi z) (fluid only) or sin^2(2 pi z) (layer), u = (psi_y -
    psi_z, psi_z - psi_x, psi_x - psi_y) (divergence-free, zero with its gradient on every fluid wall), p = cos(pi x)
    cos(pi y) cos(pi z), T = 1 + x y + a (z - 1/2) + sin(2 pi x) sin(pi y) cos(2 pi z) with a = 2 in the fluid and
    k_f a / k_s = 1/2 in the solid (continuous temperature and normal flux at z = 1/2)."""
    import sympy as s
    x, y, z = s.symbols("x y z", real=True)
    X = (x, y, z)
    c = G1 if c is None else c
    zf = s.sin(s.pi * z) ** 2 if layer is None else s.sin(2 * s.pi * z) ** 2
    psi = s.sin(s.pi * x) ** 2 * s.sin(s.pi * y) ** 2 * zf / 4
    u = [s.diff(psi, y) - s.diff(psi, z), s.diff(psi, z) - s.diff(psi, x), s.diff(psi, x) - s.diff(psi, y)]
    p = s.cos(s.pi * x) * s.cos(s.pi * y) * s.cos(s.pi * z)
    base = 1 + x * y + s.sin(2 * s.pi * x) * s.sin(s.pi * y) * s.cos(2 * s.pi * z)
    T_f = base + 2 * (z - s.Rational(1, 2))
    T_s = base + 2 * c["k_f"] / c["k_s"] * (z - s.Rational(1, 2))
    lap = lambda f: sum(s.diff(f, v, 2) for v in X)                       # noqa: E731
    f = [c["rho"] * sum(u[j] * s.diff(u[i], X[j]) for j in range(3)) - c["mu"] * lap(u[i]) + s.diff(p, X[i])
         + c["rho"] * c["beta"] * (T_f - c["t_ref"]) * c["g"][i] for i in range(3)]
    q_f = c["rc"] * sum(u[j] * s.diff(T_f, X[j]) for j in range(3)) - c["k_f"] * lap(T_f)
    q_s = -c["k_s"] * lap(T_s)

    def fn(e):
        return s.lambdify(X, e, "numpy")

    def vec(es):
        fs = [fn(e) for e in es]
        return lambda P: np.stack([np.broadcast_to(np.asarray(fi(P[..., 0], P[..., 1], P[..., 2]), dtype=float),
                                                   P.shape[:-1]) for fi in fs], axis=-1)

    def scal(e):
        f_ = fn(e)
        return lambda P: np.broadcast_to(np.asarray(f_(P[..., 0], P[..., 1], P[..., 2]), dtype=float),
                                         P.shape[:-1]).copy()
    grad_u = [vec([s.diff(ui, v) for v in X]) for ui in u]
    out = {"u": vec(u), "grad_u": lambda P: np.stack([gu(P) for gu in grad_u], axis=-2), "p": scal(p),
           "f": vec(f), "T_f": scal(T_f), "T_s": scal(T_s), "grad_T_f": vec([s.diff(T_f, v) for v in X]),
           "grad_T_s": vec([s.diff(T_s, v) for v in X]), "q_f": scal(q_f), "q_s": scal(q_s)}
    return out


def manufactured_mesh(n, layer=None):
    return cube(n, None if layer is None else (lambda c: c[:, 2] > layer),
                None if layer is None else ("x0", "x1", "y0", "y1", "z0"))


def manufactured_kwargs(mesh, layer=None, stabilization="none", exact=None, c=None):
    """The G1 keyword arguments on ``mesh`` (T held at its nodal values on every exterior P2 dof)."""
    c = G1 if c is None else c
    exact = exact or manufactured_fields(layer, c)
    quad = QuadraticMesh3D(mesh)
    ext = np.unique(quad.lift_faces(mesh.outward_boundary_faces()))
    pts = np.asarray(quad.nodes)[ext]
    if layer is None:
        values = exact["T_f"](pts)
    else:
        values = np.where(pts[:, 2] > layer, exact["T_s"](pts), exact["T_f"](pts))
    held = {int(d): float(v) for d, v in zip(ext.tolist(), values.tolist())}

    def source(P):
        if layer is None:
            return exact["q_f"](P)
        return np.where(P[:, 2] > layer, exact["q_s"](P), exact["q_f"](P))

    fluid_walls = FACES if layer is None else ("x0", "x1", "y0", "y1", "z0")
    return dict(fluid_regions="fluid", mass_density=c["rho"], dynamic_viscosity=c["mu"],
                thermal_conductivity=c["k_f"] if layer is None else {"solid": c["k_s"], "fluid": c["k_f"]},
                volumetric_heat_capacity=c["rc"] if layer is None else {"solid": 0.0, "fluid": c["rc"]},
                isobaric_expansion_coefficient=c["beta"], reference_temperature=c["t_ref"],
                gravitational_acceleration=c["g"], prescribed_velocity={t: (0.0, 0.0, 0.0) for t in fluid_walls},
                prescribed_temperature=held, heat_source_density=source, body_force_density=exact["f"],
                stabilization=stabilization)


def manufactured(n, layer=None, stabilization="none", c=None):
    """Solve G1 on the n^3 cube and return (result, errors): L2 and H1-seminorm errors of u and T, and the L2
    error of the mean-free p, by the collapsed 5 x 5 x 5 rule."""
    exact = manufactured_fields(layer, c)
    mesh = manufactured_mesh(n, layer)
    result = solve_buoyant_flow_3d(mesh, **manufactured_kwargs(mesh, layer, stabilization, exact, c))
    return result, errors(result, exact, layer)


def _p2_errors(linear, cells, values, value_fn, grad_fn):
    gradients, volumes = adapter.geometry(linear)
    bary, wq = common.VOLUME_POINTS, common.VOLUME_WEIGHTS
    phi, dphi_b = adapter.tet10_basis(bary)
    points = np.einsum("qa,tad->tqd", bary, linear.nodes[linear.tets])
    w = 6 * volumes[:, None] * wq[None, :]
    local = np.asarray(values)[cells]
    dphi = np.einsum("qnk,tkd->tqnd", dphi_b, gradients)
    val = np.einsum("qn,tn...->tq...", phi, local)
    der = np.einsum("tqnd,tn...->tq...d", dphi, local)
    ex, gx = value_fn(points), grad_fn(points)
    l2 = np.sum(w.reshape(w.shape + (1,) * (val.ndim - 2)) * (val - ex) ** 2)
    h1 = np.sum(w.reshape(w.shape + (1,) * (der.ndim - 2)) * (der - gx) ** 2)
    return float(np.sqrt(l2)), float(np.sqrt(h1))


def errors(result, exact, layer=None):
    fm = result.fluid_mesh
    fq = QuadraticMesh3D(fm)
    u_l2, u_h1 = _p2_errors(fq.linear_mesh, fq.tets, result.velocity, exact["u"], exact["grad_u"])
    quad = QuadraticMesh3D(result.mesh)
    if layer is None:
        T_fn, gT_fn = exact["T_f"], exact["grad_T_f"]
    else:
        def T_fn(P):
            return np.where(P[..., 2] > layer, exact["T_s"](P), exact["T_f"](P))

        def gT_fn(P):
            return np.where((P[..., 2] > layer)[..., None], exact["grad_T_s"](P), exact["grad_T_f"](P))
    T_l2, T_h1 = _p2_errors(quad.linear_mesh, quad.tets, result.temperature, T_fn, gT_fn)
    linear = fq.linear_mesh
    gradients, volumes = adapter.geometry(linear)
    bary, wq = common.VOLUME_POINTS, common.VOLUME_WEIGHTS
    points = np.einsum("qa,tad->tqd", bary, linear.nodes[linear.tets])
    w = 6 * volumes[:, None] * wq[None, :]
    p_h = np.einsum("qa,ta->tq", bary, mean_free(linear, result.pressure)[linear.tets])
    p_e = exact["p"](points)
    p_e = p_e - np.sum(w * p_e) / np.sum(w)
    p_l2 = float(np.sqrt(np.sum(w * (p_h - p_e) ** 2)))
    return {"u_l2": u_l2, "u_h1": u_h1, "T_l2": T_l2, "T_h1": T_h1, "p_l2": p_l2}
