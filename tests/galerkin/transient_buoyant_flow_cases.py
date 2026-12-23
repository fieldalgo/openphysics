# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases of the transient buoyant flow 2D registration (T1-T8): the square cavity started from rest, the
manufactured fields exact in space (T3b), L2 norms of P2 and P1 fields, and helpers. The steady cases are
buoyant_flow_cases'."""
import functools

import numpy as np

import buoyant_flow_cases as cases
import galerkin._electrostatics_p2 as p2
from galerkin.transient_buoyant_flow import solve_transient_buoyant_flow

PR, BETA = cases.PR, cases.BETA


def cavity_data(ra, *, stabilization="none", layer=None):
    """solve_transient_buoyant_flow keywords of the side-heated square cavity (buoyant_flow_cases.cavity's data)."""
    walls = cases.WALLS if layer is None else ("left", "right", "top")
    return dict(fluid_regions="fluid", mass_density=1.0, dynamic_viscosity=PR,
                thermal_conductivity=1.0 if layer is None else {"solid": 5.0, "fluid": 1.0},
                volumetric_heat_capacity=1.0 if layer is None else {"solid": 0.0, "fluid": 1.0},
                isobaric_expansion_coefficient=BETA, reference_temperature=0.5,
                gravitational_acceleration=(0.0, -ra * PR / BETA),
                prescribed_velocity={t: (0.0, 0.0) for t in walls},
                prescribed_temperature={"left": 1.0, "right": 0.0}, stabilization=stabilization)


def dof_points(mesh):
    """The P2 dof coordinates of mesh (nodes, then the midpoints of its P2 edges)."""
    space = p2.space(mesh)
    return np.concatenate([mesh.nodes, 0.5 * (mesh.nodes[space.edges[:, 0]] + mesh.nodes[space.edges[:, 1]])])


def half_inside(mesh):
    """T = 1/2 at every P2 dof but those on x = 0 (T = 1) and x = 1 (T = 0): the registered start "T = 1/2 inside
    (walls 1 and 0)"."""
    x = dof_points(mesh)[:, 0]
    return np.where(np.isclose(x, 0.0), 1.0, np.where(np.isclose(x, 1.0), 0.0, 0.5))


def from_rest(n, ra, time, *, mesh=None, stabilization="none", **extra):
    mesh = cases.square(n) if mesh is None else mesh
    return mesh, solve_transient_buoyant_flow(mesh, time=time, initial_temperature=half_inside(mesh),
                                              **{**cavity_data(ra, stabilization=stabilization), **extra})


def relative(a, b, scale=None):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    span = float(np.ptp(b)) if scale is None else scale
    return float(np.max(np.abs(a - b)) / max(span, np.finfo(float).tiny))


def mean_free(fluid_mesh, pressure):
    holder = type("Holder", (), {})()
    holder.fluid_mesh, holder.pressure = fluid_mesh, pressure
    return cases.mean_free_pressure(holder)


def l2(mesh, values, order=2):
    """The L2 norm over mesh of a P2 field at its dofs (values (n,) or (n, c)) or of a P1 field at its nodes."""
    grad, area, bary, weights, _points = p2.affine_geometry(mesh)
    w = area[:, None] * weights[None, :]
    values = np.asarray(values, dtype=float)
    if order == 2:
        local = values[p2.space(mesh).cells]
        val = np.einsum("qi,ti...->tq...", p2.basis(bary), local)
    else:
        val = np.einsum("qa,ta...->tq...", bary, values[mesh.triangles])
    if val.ndim == 3:
        val = np.sum(val ** 2, axis=-1)
    else:
        val = val ** 2
    return float(np.sqrt(np.sum(w * val)))


def kinetic_energy(fluid_mesh, velocity, rho):
    """1/2 int rho |u|^2 over the fluid, by the element quadrature (independent of the engine's mass matrix)."""
    return 0.5 * rho * l2(fluid_mesh, velocity) ** 2


# -- T3b: fields exact in space ------------------------------------------------------------------------

T3B = dict(rho=2.0, mu=0.7, k=0.5, rho_c=3.0, beta=0.5, g=(0.3, -2.0), t_ref=0.2, rho_c_solid=1.5)


@functools.lru_cache(maxsize=None)
def manufactured_fields(kind, layer):
    """Exact (u, v, p, T) and their body force and heat source as NumPy callables of (x, y, t). kind "linear":
    a = 1/2 + t, b = 1 - t/2, c = 1 + t/2; kind "periodic": a = sin 2 pi t, b = cos 2 pi t, c = 1 + sin 2 pi t.
    layer None: u = a (x^2 + y, -2xy - x) on the unit square; 0.25: a solid below y = 1/4 and u = a ((y - 1/4)^2, 0)
    above. p = b (x - y), T = c (x^2 + xy) + 1/2 everywhere."""
    import sympy as s
    x, y, t = s.symbols("x y t", real=True)
    d = T3B
    if kind == "linear":
        a, b, c = s.Rational(1, 2) + t, 1 - t / 2, 1 + t / 2
    else:
        a, b, c = s.sin(2 * s.pi * t), s.cos(2 * s.pi * t), 1 + s.sin(2 * s.pi * t)
    if layer is None:
        u, v = a * (x ** 2 + y), a * (-2 * x * y - x)
    else:
        u, v = a * (y - s.Rational(1, 4)) ** 2, 0 * x
    p = b * (x - y)
    T = c * (x ** 2 + x * y) + s.Rational(1, 2)
    lap = lambda f: s.diff(f, x, 2) + s.diff(f, y, 2)          # noqa: E731
    gx, gy = d["g"]
    buoy = d["rho"] * d["beta"] * (T - d["t_ref"])             # body force = LHS + rho beta (T - T_ref) g
    fx = d["rho"] * (s.diff(u, t) + u * s.diff(u, x) + v * s.diff(u, y)) - d["mu"] * lap(u) + s.diff(p, x) + buoy * gx
    fy = d["rho"] * (s.diff(v, t) + u * s.diff(v, x) + v * s.diff(v, y)) - d["mu"] * lap(v) + s.diff(p, y) + buoy * gy
    q_f = d["rho_c"] * (s.diff(T, t) + u * s.diff(T, x) + v * s.diff(T, y)) - d["k"] * lap(T)
    q_s = d["rho_c_solid"] * s.diff(T, t) - d["k"] * lap(T)
    f = {name: s.lambdify((x, y, t), e, "numpy") for name, e in
         (("u", u), ("v", v), ("p", p), ("T", T), ("fx", fx), ("fy", fy), ("q_f", q_f), ("q_s", q_s))}
    return f


def manufactured(kind, layer, stabilization, dt, steps, n=4, newton_tolerance=1e-13, **extra):
    """Solve T3b on cases.square(n, layer); returns (mesh, result, fields)."""
    f = manufactured_fields(kind, layer)
    d = T3B
    mesh = cases.square(n, layer)

    def vec(fa, fb):
        def value(x, y, t):
            return np.stack(np.broadcast_arrays(fa(x, y, t) + 0 * x, fb(x, y, t) + 0 * x), axis=-1).astype(float)
        return value

    velocity = vec(f["u"], f["v"])
    walls = cases.WALLS if layer is None else ("left", "right", "top")

    def source(points, t):
        xq, yq = points[:, 0], points[:, 1]
        fluid = f["q_f"](xq, yq, t) + 0 * xq
        if layer is None:
            return fluid.astype(float)
        return np.where(yq > layer, fluid, f["q_s"](xq, yq, t) + 0 * xq).astype(float)

    temperature = (lambda x, y, t: f["T"](x, y, t) + 0 * x)
    kwargs = dict(fluid_regions="fluid", mass_density=d["rho"], dynamic_viscosity=d["mu"], thermal_conductivity=d["k"],
                  volumetric_heat_capacity=d["rho_c"] if layer is None else {"solid": d["rho_c_solid"],
                                                                             "fluid": d["rho_c"]},
                  isobaric_expansion_coefficient=d["beta"], reference_temperature=d["t_ref"],
                  gravitational_acceleration=d["g"], prescribed_velocity={w: velocity for w in walls},
                  prescribed_temperature={w: temperature for w in cases.WALLS}, heat_source_density=source,
                  body_force_density=vec(f["fx"], f["fy"]), stabilization=stabilization,
                  newton_tolerance=newton_tolerance)
    kwargs.update(extra)
    time = np.arange(steps + 1) * dt
    result = solve_transient_buoyant_flow(mesh, time=time, initial_temperature=lambda x, y: temperature(x, y, 0.0),
                                          initial_velocity=lambda x, y: velocity(x, y, 0.0), **kwargs)
    return mesh, result, f


def manufactured_errors(result, f, level):
    """Max |difference| / range at stored level ``level`` of u (both components), the mean-free p and T against the
    exact fields at that level's time."""
    t = float(result.time[result.field_steps[level]])
    fm = result.fluid_mesh
    vp = dof_points(fm)
    ue = np.stack([f["u"](vp[:, 0], vp[:, 1], t) + 0 * vp[:, 0], f["v"](vp[:, 0], vp[:, 1], t) + 0 * vp[:, 0]], axis=1)
    tp = dof_points(result.mesh)
    Te = f["T"](tp[:, 0], tp[:, 1], t) + 0 * tp[:, 0]
    pe = mean_free(fm, f["p"](fm.nodes[:, 0], fm.nodes[:, 1], t) + 0 * fm.nodes[:, 0])
    ph = mean_free(fm, result.pressure[level])
    return (relative(result.velocity[level], ue), relative(ph, pe), relative(result.temperature[level], Te))


def manufactured_l2(result, f):
    """L2 errors of u, the mean-free p and T at the last level against the exact fields."""
    t = float(result.time[-1])
    fm = result.fluid_mesh
    vp = dof_points(fm)
    ue = np.stack([f["u"](vp[:, 0], vp[:, 1], t) + 0 * vp[:, 0], f["v"](vp[:, 0], vp[:, 1], t) + 0 * vp[:, 0]], axis=1)
    tp = dof_points(result.mesh)
    Te = f["T"](tp[:, 0], tp[:, 1], t) + 0 * tp[:, 0]
    pe = mean_free(fm, f["p"](fm.nodes[:, 0], fm.nodes[:, 1], t) + 0 * fm.nodes[:, 0])
    return (l2(fm, result.velocity[-1] - ue), l2(fm, mean_free(fm, result.pressure[-1]) - pe, order=1),
            l2(result.mesh, result.temperature[-1] - Te))


def heat_identity(result):
    """T4b: (3/2 H^S - 1/2 H^{S-1}) - (3/2 H^1 - 1/2 H^0) + (H^1 - H^0) against dt times the summed net rate (from the
    balance terms), relative to dt times the summed largest term (the per-tag reactions included: in a symmetric
    cavity the net terms vanish)."""
    H = np.asarray(result.stored_heat_per_depth)
    dt = float(result.time[1] - result.time[0])
    left = (1.5 * H[-1] - 0.5 * H[-2]) - (1.5 * H[1] - 0.5 * H[0]) + (H[1] - H[0]) if len(H) > 2 else H[1] - H[0]
    terms = [np.asarray(getattr(result, name)) for name in (
        "generated_heat_rate_per_depth", "prescribed_heat_rate_per_depth", "residual_heat_rate_per_depth",
        "outward_prescribed_heat_rate_per_depth", "outward_convective_heat_rate_per_depth",
        "advective_heat_rate_per_depth")]
    net = terms[0] + terms[1] + terms[2] - terms[3] - terms[4] - terms[5]
    tags = [np.asarray(v) for v in result.reaction_heat_rate_per_depth.values()]
    scale = dt * float(np.sum(np.max(np.abs(np.stack(terms + tags + [np.asarray(result.heat_storage_rate_per_depth)])),
                                     axis=0)))
    return abs(left - dt * float(np.sum(net))) / max(scale, np.finfo(float).tiny)
