# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Flows for the galerkin.rans_sst solver tests: manufactured solutions, channels and their 1D reference."""
import numpy as np

import rans_sst_cases as cases
import stokes_cases
from galerkin import _p2_geometry as p2
from galerkin import _rans_common, rans_sst
from galerkin.core.quadrature import triangle_symmetric_rule
from galerkin.mesh import Mesh, rectangle_mesh

#: Re_tau: bulk velocity, centre velocity and largest k in units of the friction velocity, from finite volumes in (u, k, ln omega) on up
#: to 1600 cells, extrapolated (the largest k on 800 cells); written for this check, apart from galerkin
CHANNEL = {1000: (19.5843, 21.6080, 2.8954), 5200: (23.7047, 25.6145, 3.1434)}


def solve_manufactured(case, n):
    """(result, exact callables, mesh) of rans_sst_cases.manufactured on n x n cells, every boundary value given."""
    m = cases.manufactured(case)
    exact = {key: (lambda e: lambda x, y: cases.evaluate(e, np.asarray(x, dtype=float), np.asarray(y, dtype=float)))(m[key])
             for key in ("velocity", "pressure", "k", "g", "distance", "force", "k_source", "g_source")}
    mesh = stokes_cases.box_mesh(1.0, 1.0, n, n)
    tags = list(mesh.boundary_edges)
    result = rans_sst._solve(
        mesh, 1.0, float(m["nu"]), (), {t: exact["velocity"] for t in tags}, {t: exact["k"] for t in tags},
        {t: exact["g"] for t in tags}, exact["force"], exact["distance"], exact["velocity"], exact["k"],
        lambda x, y: np.maximum(exact["g"](x, y), 1e-3)**-2.0, None, 60, k_source=exact["k_source"], g_source=exact["g_source"])
    return result, exact, mesh


def _integration(mesh):
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    bary, weights = triangle_symmetric_rule(6)
    a, b = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    return bary, np.einsum("qa,tad->tqd", bary, corners), abs(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])[:, None] / 2 * weights


def l2_errors(result, exact, mesh):
    """{"u", "v", "k", "g", "p": L2 error}, the pressure without its mean."""
    bary, points, weights = _integration(mesh)
    x, y = points[..., 0], points[..., 1]
    cells, basis = p2.space(mesh).cells, p2.basis(bary)

    def norm(e):
        return float(np.sqrt(np.sum(weights * e**2)))
    velocity = exact["velocity"](x, y)
    fields = {"u": (result.velocity[:, 0], velocity[..., 0]), "v": (result.velocity[:, 1], velocity[..., 1]),
              "k": (result.turbulent_kinetic_energy, exact["k"](x, y)), "g": (result.inverse_root_dissipation_rate, exact["g"](x, y))}
    out = {name: norm(np.einsum("qi,ti->tq", basis, field[cells]) - true) for name, (field, true) in fields.items()}
    gap = np.einsum("qa,ta->tq", bary, result.pressure[np.asarray(mesh.triangles)]) - exact["pressure"](x, y)
    out["p"] = norm(gap - np.sum(weights * gap) / np.sum(weights))
    return out


def _lines(re, level):
    """16 geometric cells on [0, 1], the first at y+ = 4, halved ``level`` times."""
    low, high = 1 + 1e-12, 3.0
    for _ in range(200):
        ratio = (low + high) / 2
        low, high = (ratio, high) if 4.0 / re * (ratio**16 - 1) / (ratio - 1) < 1 else (low, ratio)
    y = np.concatenate([[0.0], np.cumsum(ratio**np.arange(16.0))])
    y /= y[-1]
    for _ in range(level):
        y = np.sort(np.concatenate([y, (y[1:] + y[:-1]) / 2]))
    return y


def _strip(y, length=0.5, columns=4):
    """The strip [0, length] x [0, 1] on the lines ``y``, its diagonals alternating."""
    rows = len(y) - 1
    mesh = rectangle_mesh(length, 1.0, columns, rows)
    nodes = np.array(mesh.nodes)
    nodes[:, 1] = y[np.rint(nodes[:, 1] * rows).astype(int)]
    i, j = (v.ravel() for v in np.meshgrid(np.arange(columns), np.arange(rows), indexing="ij"))
    a = j * (columns + 1) + i
    b, c, d = a + 1, a + columns + 1, a + columns + 2
    odd = ((i + j) % 2).astype(bool)[:, None]
    triangles = np.concatenate([np.where(odd, np.stack([a, b, c], 1), np.stack([a, b, d], 1)),
                                np.where(odd, np.stack([b, d, c], 1), np.stack([a, d, c], 1))])
    return Mesh(nodes, triangles, mesh.boundary, mesh.boundary_edges)


def _start(nu):
    """Mixing-length profiles to start from: velocity, k and omega."""
    fine = np.concatenate([[0.0], np.geomspace(1e-3 * nu, 1.0, 4000)])
    slope = (1 - fine) / (nu + 0.41 * fine * (1 - 0.7 * fine) * (1 - np.exp(-fine / nu / 26))**2)
    u = np.concatenate([[0.0], np.cumsum((slope[1:] + slope[:-1]) / 2 * np.diff(fine))])
    return (lambda x, y: np.stack([np.interp(y, fine, u), 0 * y], axis=-1),
            lambda x, y: np.maximum(1 - y, 0.15) / 0.3 * (1 - np.exp(-y / nu / 15))**2.5,
            lambda x, y: np.hypot(80 * nu / np.maximum(y, 1e-7)**2, 1 / (0.123 * np.maximum(y, 1e-7))))


def open_channel(re, level):
    """The strip of half a channel under a unit body force, v = 0 and u free at both ends: the registered case C1."""
    nu = 1.0 / re
    velocity, k, omega = _start(nu)
    return rans_sst.solve_rans_k_omega_sst_2d(
        _strip(_lines(re, level)), mass_density=1.0, dynamic_viscosity=nu, wall_tags="bottom",
        prescribed_velocity={tag: (None, 0.0) for tag in ("left", "right", "top")}, body_force_density=(1.0, 0.0),
        initial_velocity=velocity, initial_turbulent_kinetic_energy=k, initial_specific_dissipation_rate=omega)


class _Periodic(rans_sst._SstProblem):
    """The right column of nodes gets the unknowns of the left one; its own are held at 0 and filled in at the end."""

    def __init__(self, *args):
        super().__init__(*args)
        n1, n2, points = self.n1, self.n2, self.coords
        length = points[:, 0].max()
        right, left = (np.flatnonzero(abs(points[:, 0] - x) < 1e-9 * length) for x in (length, 0.0))
        order = np.argsort(points[right, 1]), np.argsort(points[left, 1])
        same = np.arange(n2)
        same[right[order[0]]] = left[order[1]]
        self.partner = np.arange(4 * n2 + n1 + 1)
        for begin in (0, n2, 2 * n2 + n1, 3 * n2 + n1):
            self.partner[begin:begin + n2] = begin + same
        self.partner[2 * n2:2 * n2 + n1] = 2 * n2 + same[:n1]
        self.right_nodes = right[right < n1] + 2 * n2
        self.gauge, self.mean = True, np.bincount(same[:n1], self.mean, n1)
        self.cip_dofs = self.partner[self.cip_dofs]
        new = [dict(zip(right.tolist(), np.zeros(len(right)))) for _ in range(4)]
        for table, dofs, values in zip(new, (*self.held_u, self.held_k, self.held_g),
                                       (*self.held_u_values, self.held_k_values, self.held_g_values)):
            table.update(zip(dofs.tolist(), values.tolist()))
        keys = [np.array(sorted(t), dtype=int) for t in new]
        given = [np.array([t[d] for d in sorted(t)]) for t in new]
        self.held_u, self.held_u_values = keys[:2], given[:2]
        self.held_k, self.held_g, self.held_k_values, self.held_g_values = keys[2], keys[3], given[2], given[3]

    def dof_map(self):
        return self.partner[super().dof_map()]

    def refuse_net_flux(self):
        pass

    def open_inflow(self, x):
        return 0.0, 1.0


def periodic_channel(re, level):
    """The same strip, periodic in x."""
    nu, march = 1.0 / re, _rans_common.march

    def periodic_march(problem, x, held, **options):
        x, history = march(problem, x, np.union1d(held, problem.right_nodes), **options)
        return x[problem.partner], history
    velocity, k, omega = _start(nu)
    before = rans_sst._SstProblem
    try:
        rans_sst._SstProblem, _rans_common.march = _Periodic, periodic_march
        return rans_sst._solve(_strip(_lines(re, level)), 1.0, nu, ("bottom",), {"top": (None, 0.0)}, None, None, (1.0, 0.0), None,
                               velocity, k, omega, 1.0, 100)
    finally:
        rans_sst._SstProblem, _rans_common.march = before, march


def bulk_velocity(result):
    _bary, _points, weights = _integration(result.mesh)
    middles = result.velocity[p2.space(result.mesh).cells[:, 3:], 0]
    return float(np.sum(weights.sum(axis=1) * middles.mean(axis=1)) / weights.sum())


def centre_velocity(result):
    nodes = np.asarray(result.mesh.nodes)
    return float(result.velocity[:len(nodes)][nodes[:, 1] > 1 - 1e-9, 0].mean())


def short_inflow(x, y):
    return np.stack([np.minimum(1.0, 8 * y), 0 * y], axis=-1)


def short_channel(length=1.0, time=1.0, mass=1.0, start=None, max_steps=400, columns=6):
    """A plug inflow into a channel of 2 x 0.5 with a wall below and a symmetry line above, rho 998 and nu 1e-3, on
    ``columns`` x 6 cells."""
    base = rectangle_mesh(2.0, 0.5, columns, 6)
    mesh = Mesh(np.asarray(base.nodes) * length, base.triangles, base.boundary, base.boundary_edges)
    density, nu, speed = 998.0 * mass / length**3, 2.0**-10 * length**2 / time, length / time

    def profile(x, y):
        return np.stack([speed * np.minimum(1.0, 4 * y / (0.5 * length)), 0 * y], axis=-1)
    return rans_sst.solve_rans_k_omega_sst_2d(
        mesh, mass_density=density, dynamic_viscosity=density * nu, wall_tags="bottom",
        prescribed_velocity={"left": profile, "top": (None, 0.0)},
        prescribed_turbulent_kinetic_energy={"left": lambda x, y: 2.0**-8 * speed**2 * np.minimum(1.0, 4 * y / (0.5 * length))**2},
        prescribed_specific_dissipation_rate={"left": 4.0 / time}, max_steps=max_steps,
        **(start or {"initial_velocity": (speed, 0.0)}))
