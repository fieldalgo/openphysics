# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the buoyant flow 2D registration (B1-B9): meshes with the registered corner split, the side-heated and
top-heated cavities, the vertical slot and helpers. The corner rule is the registration's: a fluid triangle whose
three vertices lie on the fluid's no-slip boundary (its outer walls and the fluid-solid interface) is split at its
centroid into (a, b, m), (b, c, m), (c, a, m)."""
import numpy as np

from galerkin.buoyant_flow import solve_buoyant_flow
from galerkin.mesh import Mesh, rectangle_mesh

PR = 0.71
BETA = 1e-3
WALLS = ("left", "right", "bottom", "top")


def split_fluid_corners(mesh, fluid_ids):
    """The registered corner split of the fluid triangles (region ids in ``fluid_ids``)."""
    tris, regions, nodes = mesh.triangles, np.asarray(mesh.regions), mesh.nodes
    fluid = np.isin(regions, list(fluid_ids))
    owner = {}
    for k, tri in enumerate(tris.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            owner.setdefault(tuple(sorted((a, b))), []).append(k)
    wall = set()
    for key, ks in owner.items():
        fl = [k for k in ks if fluid[k]]
        if fl and (len(ks) == 1 or len(fl) == 1):
            wall.update(key)
    out, out_regions, extra = [], [], []
    for k, tri in enumerate(tris.tolist()):
        if fluid[k] and all(v in wall for v in tri):
            m = len(nodes) + len(extra)
            extra.append(nodes[tri].mean(axis=0))
            a, b, c = tri
            out += [[a, b, m], [b, c, m], [c, a, m]]
            out_regions += [regions[k]] * 3
        else:
            out.append(tri)
            out_regions.append(regions[k])
    new_nodes = np.vstack([nodes] + ([np.array(extra)] if extra else []))
    return Mesh(new_nodes, np.array(out, dtype=int), mesh.boundary, mesh.boundary_edges,
                np.array(out_regions, dtype=int), list(mesh.region_names))


def square(n, layer=None, width=1.0, height=1.0):
    """rectangle_mesh(width, height, n, n) with region "fluid", or "solid" below y = layer (centroids) and "fluid"
    above; the fluid's corners split."""
    m = rectangle_mesh(width, height, n, n)
    if layer is None:
        regions, names = np.zeros(len(m.triangles), dtype=int), ["fluid"]
    else:
        regions = (m.nodes[m.triangles][:, :, 1].mean(axis=1) > layer).astype(int)
        names = ["solid", "fluid"]
    mesh = Mesh(m.nodes, m.triangles, m.boundary, m.boundary_edges, regions, names)
    return split_fluid_corners(mesh, [names.index("fluid")])


def cavity(n, ra, *, hot="left", stabilization="none", layer=None, solid=None, **extra):
    """The registered side-heated (hot="left") or top-heated (hot="top") square cavity, Pr 0.71, nondimensional:
    rho = 1, mu = Pr, k = rho_c = 1, beta = 1e-3, g = Ra Pr / beta downward, T_ref = 1/2."""
    mesh = square(n, layer)
    walls = WALLS if layer is None else ("left", "right", "top")
    temperature = {"left": 1.0, "right": 0.0} if hot == "left" else {"top": 1.0, "bottom": 0.0}
    k = 1.0 if layer is None else {"solid": 5.0, "fluid": 1.0}
    rho_c = 1.0 if layer is None else {"solid": 0.0, "fluid": 1.0}
    kwargs = dict(fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=PR, thermal_conductivity=k,
                  volumetric_heat_capacity=rho_c, volumetric_expansion_coefficient=BETA, reference_temperature=0.5,
                  gravitational_acceleration=(0.0, -ra * PR / BETA), prescribed_velocity={t: (0.0, 0.0) for t in walls},
                  prescribed_temperature=temperature, stabilization=stabilization)
    if solid is not None:
        kwargs["heat_source_density"] = solid
    kwargs.update(extra)
    return mesh, solve_buoyant_flow(mesh, **kwargs)


def nusselt(result):
    """The hot and cold walls' heat rates (the reactions of the prescribed temperatures, positive in)."""
    r = np.asarray(result.heat.reaction_heat_rate_per_depth)
    return float(r[r > 0].sum()), float(-r[r < 0].sum())


def velocity_points(result):
    fm = result.fluid_mesh
    edges = np.asarray(result.velocity_edges)
    return np.concatenate([fm.nodes, 0.5 * (fm.nodes[edges[:, 0]] + fm.nodes[edges[:, 1]])])


def temperature_points(result):
    mesh, edges = result.mesh, np.asarray(result.edges)
    return np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[edges[:, 0]] + mesh.nodes[edges[:, 1]])])


def keyed(points, values):
    """Rows (x, y, values...) sorted by the coordinates rounded to 1e-12."""
    keys = np.round(np.asarray(points, dtype=float), 12)
    rows = np.column_stack([keys, np.asarray(values, dtype=float).reshape(len(keys), -1)])
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


def mean_free_pressure(result):
    """The pressure minus its mean int p / int 1 over the fluid (P1)."""
    fm = result.fluid_mesh
    p = np.asarray(result.pressure, dtype=float)
    x = fm.nodes[fm.triangles]
    area = 0.5 * np.abs((x[:, 1, 0] - x[:, 0, 0]) * (x[:, 2, 1] - x[:, 0, 1])
                        - (x[:, 2, 0] - x[:, 0, 0]) * (x[:, 1, 1] - x[:, 0, 1]))
    weights = np.bincount(fm.triangles.ravel(), weights=np.repeat(area / 3, 3), minlength=len(p))
    return p - (weights @ p) / weights.sum()


# -- B1: a manufactured solution ------------------------------------------------------------------

def _manufactured_fields(layer):
    """Exact (u, v, p, T) and their sources as NumPy callables; ``layer`` None (fluid only) or 0.25 (solid below,
    k_s = 5, rho_c = 0)."""
    import sympy as s
    x, y = s.symbols("x y", real=True)
    rho, mu, beta, k_f, k_s, rc, t_ref = 1.0, PR, BETA, 1.0, 5.0, 1.0, 0.5
    g = 1e3 * PR / BETA                                        # downward
    y0 = 0 if layer is None else layer
    eta = (y - y0) / (1 - y0)
    psi = 0.05 * s.sin(s.pi * x) ** 2 * s.sin(s.pi * eta) ** 2
    u, v = s.diff(psi, y), -s.diff(psi, x)
    p = s.cos(s.pi * x) * s.sin(s.pi * y)
    if layer is None:
        c_f = s.cos(s.pi * y)
        c_s = None
    else:                                                      # c'(0) = c'(1) = 0, continuous, k c' continuous
        a = 1.0
        b, d = a * layer ** 2, k_s * 2 * a * layer / k_f
        e = -d / (2 * (1 - layer))
        c_s = a * y ** 2
        c_f = b + d * (y - layer) + e * (y - layer) ** 2
    T_f = 1 - x + 0.2 * s.sin(s.pi * x) * c_f
    lap = lambda f: s.diff(f, x, 2) + s.diff(f, y, 2)          # noqa: E731
    fx = rho * (u * s.diff(u, x) + v * s.diff(u, y)) - mu * lap(u) + s.diff(p, x)
    fy = rho * (u * s.diff(v, x) + v * s.diff(v, y)) - mu * lap(v) + s.diff(p, y) \
        - rho * beta * (T_f - t_ref) * g                       # minus the buoyancy -rho beta (T - T_ref) g_y, g_y = -g
    q_f = rc * (u * s.diff(T_f, x) + v * s.diff(T_f, y)) - k_f * lap(T_f)
    f = s.lambdify((x, y), [fx, fy], "numpy")
    exact = {name: s.lambdify((x, y), e_, "numpy") for name, e_ in
             (("u", u), ("v", v), ("p", p), ("T_f", T_f), ("q_f", q_f))}
    grads = {name: s.lambdify((x, y), [s.diff(e_, x), s.diff(e_, y)], "numpy") for name, e_ in
             (("u", u), ("v", v), ("T_f", T_f))}
    if c_s is not None:
        T_s = 1 - x + 0.2 * s.sin(s.pi * x) * c_s
        exact["T_s"] = s.lambdify((x, y), T_s, "numpy")
        exact["q_s"] = s.lambdify((x, y), -k_s * lap(T_s), "numpy")
        grads["T_s"] = s.lambdify((x, y), [s.diff(T_s, x), s.diff(T_s, y)], "numpy")
    return exact, grads, f, g


def manufactured(n, layer=None, stabilization="none"):
    """Solve the B1 case on rectangle_mesh(1, 1, n, n) (with the corner split) and return the L2 errors of u, T and
    the mean-free p and the H1 seminorm errors of u and T."""
    import galerkin._electrostatics_p2 as p2
    exact, grads, force, g = _manufactured_fields(layer)
    mesh = square(n, layer)
    walls = WALLS if layer is None else ("left", "right", "top")

    def body(x, y):
        fx, fy = force(x, y)
        return np.stack(np.broadcast_arrays(fx, fy), axis=-1).astype(float)

    def source(points):
        xq, yq = points[:, 0], points[:, 1]
        if layer is None:
            return np.broadcast_to(exact["q_f"](xq, yq), xq.shape).astype(float)
        return np.where(yq > layer, exact["q_f"](xq, yq), exact["q_s"](xq, yq)).astype(float)

    result = solve_buoyant_flow(
        mesh, fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=PR,
        thermal_conductivity=1.0 if layer is None else {"solid": 5.0, "fluid": 1.0},
        volumetric_heat_capacity=1.0 if layer is None else {"solid": 0.0, "fluid": 1.0},
        volumetric_expansion_coefficient=BETA, reference_temperature=0.5, gravitational_acceleration=(0.0, -g),
        prescribed_velocity={t: (0.0, 0.0) for t in walls}, prescribed_temperature={"left": 1.0, "right": 0.0},
        heat_source_density=source, body_force_density=body, stabilization=stabilization)

    def errors(m, values, fns, gradfns, region_of=None):
        grad, area, bary, weights, points = p2.affine_geometry(m)
        space = p2.space(m)
        phi, dphi = p2.basis(bary), p2.basis_gradients(grad, bary)
        local = np.asarray(values)[space.cells]                          # (T, 6) or (T, 6, c)
        val = np.einsum("qi,ti...->tq...", phi, local)
        der = np.einsum("tqid,ti...->tq...d", dphi, local)
        w = area[:, None] * weights[None, :]
        xq, yq = points[..., 0], points[..., 1]
        ex, gx = fns(xq, yq), gradfns(xq, yq)
        return (float(np.sqrt(np.sum(w[..., None] * (val - ex) ** 2 if val.ndim == 3 else w * (val - ex) ** 2))),
                float(np.sqrt(np.sum(w[..., None, None] * (der - gx) ** 2 if der.ndim == 4 else
                                     w[..., None] * (der - gx) ** 2))))

    fm = result.fluid_mesh

    def u_exact(xq, yq):
        return np.stack([exact["u"](xq, yq) + 0 * xq, exact["v"](xq, yq) + 0 * xq], axis=-1)

    def u_grad(xq, yq):
        gu, gv = grads["u"](xq, yq), grads["v"](xq, yq)
        return np.stack([np.stack(np.broadcast_arrays(*gu), -1), np.stack(np.broadcast_arrays(*gv), -1)], axis=-2)

    eu = errors(fm, result.velocity, u_exact, u_grad)

    def T_exact(xq, yq):
        if layer is None:
            return exact["T_f"](xq, yq) + 0 * xq
        return np.where(yq > layer, exact["T_f"](xq, yq), exact["T_s"](xq, yq)) + 0 * xq

    def T_grad(xq, yq):
        gf = np.stack(np.broadcast_arrays(*grads["T_f"](xq, yq)), -1)
        if layer is None:
            return gf
        gs = np.stack(np.broadcast_arrays(*grads["T_s"](xq, yq)), -1)
        return np.where((yq > layer)[..., None], gf, gs)

    eT = errors(result.mesh, result.temperature, T_exact, T_grad)
    # pressure (P1, mean-free on both sides)
    grad, area, bary, weights, points = p2.affine_geometry(fm)
    w = area[:, None] * weights[None, :]
    ph = np.einsum("qa,ta->tq", bary, np.asarray(result.pressure)[fm.triangles])
    pe = exact["p"](points[..., 0], points[..., 1]) + 0 * points[..., 0]
    ph, pe = ph - np.sum(w * ph) / w.sum(), pe - np.sum(w * pe) / w.sum()
    ep = float(np.sqrt(np.sum(w * (ph - pe) ** 2)))
    return {"u_L2": eu[0], "u_H1": eu[1], "T_L2": eT[0], "T_H1": eT[1], "p_L2": ep}, result


def orders(values):
    return [float(np.log2(a / b)) for a, b in zip(values[:-1], values[1:])]


# -- B2: the fully developed vertical slot ------------------------------------------------------------

def slot(n, solid=False, t_ref=None, gravity_sign=1.0):
    """The vertical slot of width w = 1 and height 20: hot wall at x = 0 (T_h = 1), cold at x = 1 (T_c = 0), or
    with ``solid`` a layer -1/2 <= x <= 0 (k_s = 5, rho_c = 0) whose outer face is at T_h. The developed profile
    v = (g beta dT / (12 nu)) xi (1 - xi)(1 - 2 xi), xi = x, dT the fluid's wall temperature difference, is
    prescribed at the bottom and the top; T is insulated there. Returns (result, exact v callable, fluid wall
    temperatures). n is the number of elements across the fluid; the height takes 20 n / 4 cells (aspect 4)."""
    nu, k_f, k_s = PR, 1.0, 5.0
    g = 1e3 * PR / BETA * gravity_sign
    if solid:
        t_i = (k_s / 0.5 * 1.0 + k_f / 1.0 * 0.0) / (k_s / 0.5 + k_f / 1.0)    # series resistances
        nx, width, x0 = 3 * n // 2, 1.5, -0.5
    else:
        t_i, nx, width, x0 = 1.0, n, 1.0, 0.0
    t_c, d_t = 0.0, t_i - 0.0
    ref = 0.5 * (t_i + t_c) if t_ref is None else t_ref
    amplitude = g * BETA * d_t / (12 * nu)

    def v_exact(x):
        xi = np.clip(x, 0.0, 1.0)
        return amplitude * xi * (1 - xi) * (1 - 2 * xi)

    m = rectangle_mesh(width, 20.0, nx, 5 * n)
    nodes = m.nodes + np.array([x0, 0.0])
    regions = (nodes[m.triangles][:, :, 0].mean(axis=1) > 0).astype(int) if solid else \
        np.zeros(len(m.triangles), dtype=int)
    names = ["solid", "fluid"] if solid else ["fluid"]
    mesh = Mesh(nodes, m.triangles, m.boundary, m.boundary_edges, regions, names)
    mesh = split_fluid_corners(mesh, [names.index("fluid")])
    walls = {"right": (0.0, 0.0)} if solid else {"left": (0.0, 0.0), "right": (0.0, 0.0)}
    profile = {t: (lambda x, y: np.stack([0.0 * x, v_exact(x)], axis=-1)) for t in ("bottom", "top")}
    result = solve_buoyant_flow(
        mesh, fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=nu,
        thermal_conductivity=1.0 if not solid else {"solid": k_s, "fluid": k_f},
        volumetric_heat_capacity=1.0 if not solid else {"solid": 0.0, "fluid": 1.0},
        volumetric_expansion_coefficient=BETA, reference_temperature=ref, gravitational_acceleration=(0.0, -g),
        prescribed_velocity={**walls, **profile}, prescribed_temperature={"left": 1.0, "right": 0.0},
        stabilization="none")
    return result, v_exact, (t_i, t_c)


def slot_error(result, v_exact):
    """max |v - v_exact| over the velocity dofs at mid-height (y = 10), relative to max |v_exact|."""
    points = velocity_points(result)
    mid = np.isclose(points[:, 1], 10.0)
    exact = v_exact(points[mid, 0])
    scale = float(np.max(np.abs(v_exact(np.linspace(0, 1, 1001)))))
    return float(np.max(np.abs(np.asarray(result.velocity)[mid, 1] - exact)) / scale), \
        float(np.max(np.abs(np.asarray(result.velocity)[mid, 0])) / scale)


def velocity_l2(result):
    """The L2 norm of the velocity over the fluid (P2, the element quadrature)."""
    import galerkin._electrostatics_p2 as p2
    fm = result.fluid_mesh
    grad, area, bary, weights, points = p2.affine_geometry(fm)
    space = p2.space(fm)
    val = np.einsum("qi,tic->tqc", p2.basis(bary), np.asarray(result.velocity)[space.cells])
    return float(np.sqrt(np.sum((area[:, None] * weights[None, :])[..., None] * val ** 2)))


def slot_l2(result, v_exact):
    """Post hoc (B2): the L2 norm of (u, v - v_exact) over the fluid, relative to that of v_exact."""
    import galerkin._electrostatics_p2 as p2
    fm = result.fluid_mesh
    grad, area, bary, weights, points = p2.affine_geometry(fm)
    space = p2.space(fm)
    val = np.einsum("qi,tic->tqc", p2.basis(bary), np.asarray(result.velocity)[space.cells])
    w = area[:, None] * weights[None, :]
    exact = v_exact(points[..., 0])
    error = np.sum(w * (val[..., 0] ** 2 + (val[..., 1] - exact) ** 2))
    return float(np.sqrt(error / np.sum(w * exact ** 2)))
