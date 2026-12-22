# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""G4 of the non-Newtonian flow registration: manufactured solutions and their errors (test support).

On the unit square, the stream function psi = y^2/2 + 0.05 sin(pi x) sin(pi y) gives the divergence-free velocity
u = y + 0.05 pi sin(pi x) cos(pi y), v = -0.05 pi cos(pi x) sin(pi y), with eps_xy = 1/2 everywhere, so
gamma = sqrt(1 + 4 eps_xx^2) lies in [1, 1.405] 1/s (amendment 1, item 6); p = sin(pi x) cos(pi y) has zero mean.
The body force is derived symbolically (sympy) for each law; the exact velocity is prescribed on the whole boundary.
Cases: Carreau (mu_0 = 1, mu_inf = 0, lambda = 7 s, n = 0.5: lambda gamma in [7, 9.8], the shear-thinning branch),
the power law n = 1.5 (mu_r = 1 Pa s at 1 1/s, limits [0.1, 10] Pa s, never reached) and the Carreau case with
rho = 10 kg/m^3. Meshes 8, 16, 32, 64; Newton starts from the interpolant of the exact velocity (the converged
discrete solution does not depend on the start; this only saves factorizations). Registered: on the last two pairs, velocity L2 order >= 2.8, velocity
H1-seminorm order >= 1.8, pressure L2 order >= 1.8.
"""
import numpy as np
import sympy as s

import stokes_cases as cases
import galerkin.non_newtonian as nn

X, Y = s.symbols("x y", real=True)
PSI = Y ** 2 / 2 + s.Rational(1, 20) * s.sin(s.pi * X) * s.sin(s.pi * Y)
U = [s.diff(PSI, Y), -s.diff(PSI, X)]
P = s.sin(s.pi * X) * s.cos(s.pi * Y)
GRAD = [[s.diff(U[c], v) for v in (X, Y)] for c in range(2)]
EPS = [[(GRAD[a][b] + GRAD[b][a]) / 2 for b in range(2)] for a in range(2)]
GAMMA = s.sqrt(2 * sum(EPS[a][b] ** 2 for a in range(2) for b in range(2)))


def _force(mu, rho):
    """f = -div(2 mu(gamma) eps) + grad p + rho (u . grad) u, as a numpy callback."""
    tau = [[2 * mu * EPS[a][b] for b in range(2)] for a in range(2)]
    f = [-(s.diff(tau[a][0], X) + s.diff(tau[a][1], Y)) + s.diff(P, (X, Y)[a])
         + rho * (U[0] * GRAD[a][0] + U[1] * GRAD[a][1]) for a in range(2)]
    fx, fy = (s.lambdify((X, Y), e, "numpy") for e in f)
    return lambda x, y: np.stack([fx(x, y) + 0 * x, fy(x, y) + 0 * x], axis=-1)


LAMBDA = 7
CASES = {
    "carreau": (nn.Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.0, time_constant=LAMBDA,
                           flow_behavior_index=0.5), (1 + (LAMBDA * GAMMA) ** 2) ** s.Rational(-1, 4), 0.0),
    "power_n1.5": (nn.PowerLaw(reference_dynamic_viscosity=1.0, reference_shear_rate=1.0, flow_behavior_index=1.5,
                               minimum_dynamic_viscosity=0.1, maximum_dynamic_viscosity=10.0),
                   GAMMA ** s.Rational(1, 2), 0.0),
    "carreau_rho10": (nn.Carreau(zero_shear_viscosity=1.0, infinite_shear_viscosity=0.0, time_constant=LAMBDA,
                                 flow_behavior_index=0.5), (1 + (LAMBDA * GAMMA) ** 2) ** s.Rational(-1, 4), 10.0),
}
UX, UY = (s.lambdify((X, Y), e, "numpy") for e in U)
PX = s.lambdify((X, Y), P, "numpy")
GX = [[s.lambdify((X, Y), GRAD[c][d], "numpy") for d in range(2)] for c in range(2)]


def _exact_velocity(x, y):
    return np.stack([UX(x, y) + 0 * x, UY(x, y) + 0 * x], axis=-1)


def _edges(mesh):
    from galerkin import _electrostatics_p2 as p2
    return p2.space(mesh).edges


def solve(n, law, mu, rho, start_from_exact):
    """(problem, u, pressure, history) on the n x n mesh, from the exact interpolant or from the solver's own start."""
    mesh = cases.box_mesh(1.0, 1.0, n, n)
    walls = {t: _exact_velocity for t in ("left", "right", "bottom", "top")}
    start = _exact_velocity(*cases.p2_points(mesh, _edges(mesh)).T) if start_from_exact else None
    problem, u, pressure, _m, history, _stages, _newtonian = nn._solve(
        mesh, viscosity_model=law, mass_density=rho, prescribed_velocity=walls, body_force_density=_force(mu, rho),
        initial_velocity=start)
    return problem, u, pressure, history


def _errors(n, law, mu, rho):
    mesh = cases.box_mesh(1.0, 1.0, n, n)
    walls = {t: _exact_velocity for t in ("left", "right", "bottom", "top")}
    edges = _edges(mesh)
    start = _exact_velocity(*cases.p2_points(mesh, edges).T)          # Newton from the interpolant (cost only)
    problem, u, pressure, _m, history, _stages, _newtonian = nn._solve(
        mesh, viscosity_model=law, mass_density=rho, prescribed_velocity=walls, body_force_density=_force(mu, rho),
        initial_velocity=start)
    w, grad = problem._fields(u)
    x, y = problem.points[..., 0], problem.points[..., 1]
    wq = problem.weights
    ue = _exact_velocity(x, y)
    l2 = np.sqrt(np.sum(wq * np.sum((w - ue) ** 2, axis=-1)))
    h1 = np.sqrt(np.sum(wq * sum((grad[..., c, d] - (GX[c][d](x, y) + 0 * x)) ** 2 for c in range(2) for d in range(2))))
    ph = np.einsum("qa,ta->tq", problem.p1_values, pressure[problem.t])
    pl2 = np.sqrt(np.sum(wq * (ph - PX(x, y)) ** 2))
    return l2, h1, pl2, len(history)


def check_orders(name, record_property):
    """The registered order criteria for one case; the three test files call it (one case each, for the time limit)."""
    law, mu, rho = CASES[name]
    sizes = (8, 16, 32, 64)
    errs = np.array([_errors(n, law, mu, rho)[:3] for n in sizes])
    orders = np.log2(errs[:-1] / errs[1:])
    record_property("errors", errs.tolist())
    record_property("orders", orders.tolist())
    print(name, errs.tolist(), orders.tolist())
    assert np.all(orders[-2:, 0] >= 2.8), orders
    assert np.all(orders[-2:, 1] >= 1.8), orders
    assert np.all(orders[-2:, 2] >= 1.8), orders
