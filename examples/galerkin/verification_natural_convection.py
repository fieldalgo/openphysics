# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Buoyant air in a square cavity (de Vahl Davis).

The left wall is hot, the right wall cold, the other two are insulated; Pr = 0.71 and Ra = 1e3, 1e4 or 1e5. Published values,
extrapolated from several grids (G. de Vahl Davis, Int. J. Numer. Meth. Fluids 3, 249-264, 1983, Table V): the mean Nusselt number,
the largest horizontal velocity on the vertical midline and the largest vertical velocity on the horizontal midline.

galerkin solves flow and heat separately. This script couples them: the temperature gives the buoyancy, the flow solver the
velocity, the heat solver the next temperature, until it stops changing. Anderson's method picks each new temperature from the last
few, because plain repetition does not settle at the larger Ra. Lengths are scaled with the side and velocities with the
thermal diffusivity over the side, so that nu = Pr and the buoyancy is Ra Pr (T - T_cold).

    python examples/galerkin/verification_natural_convection.py [--quick | --smoke]
"""
import numpy as np

from galerkin.conjugate_heat import solve_conjugate_heat
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.navier_stokes import solve_navier_stokes
from verification_common import run

TITLE = "Buoyant air in a square cavity"
PUBLISHED = {1e3: (1.118, 3.649, 3.697), 1e4: (2.243, 16.178, 19.617), 1e5: (4.519, 34.73, 68.59)}
REFERENCE = {f"{name}, Ra = {ra:g}": (value, "") for ra, row in PUBLISHED.items()
             for name, value in zip(("Nu", "u", "w"), row)}
LADDER = (16, 32, 64)                       # elements along each wall
CI_LADDER = LADDER[:1]
SMOKE_LEVEL = 8
CI_NUMBERS = (1e3, 1e4)
PRANDTL, COLD = 0.71, 300.0                 # the temperature difference is 1 K


def cavity_mesh(n):
    """n x n cells, narrower at the walls, each split so that no triangle has three vertices on the walls."""
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    nodes = (1.0 - np.cos(np.pi*mesh.nodes))/2*0.5 + mesh.nodes*0.5
    node = lambda i, j: int(np.argmin(np.linalg.norm(mesh.nodes - (i/n, j/n), axis=1)))
    triangles = mesh.triangles.copy()
    for corner, along, across, inner in (((0, 0), (1, 0), (0, 1), (1, 1)), ((n, n), (n - 1, n), (n, n - 1), (n - 1, n - 1)),
                                         ((n, 0), (n, 1), (n - 1, 0), (n - 1, 1)), ((0, n), (0, n - 1), (1, n), (1, n - 1))):
        c, a, b, d = (node(*p) for p in (corner, along, across, inner))
        cell = np.flatnonzero(np.isin(triangles, (a, b, c, d)).all(axis=1))
        triangles[cell] = (c, a, d), (c, d, b)
    return Mesh(nodes, triangles, mesh.boundary, mesh.boundary_edges)


def quadratic(barycentric):
    a, b, c = np.moveaxis(barycentric, -1, 0)
    return np.stack([a*(2*a - 1), b*(2*b - 1), c*(2*c - 1), 4*a*b, 4*b*c, 4*c*a], axis=-1)


def coupled_flow(mesh, rayleigh, start=None, tolerance=1e-8, memory=5):
    """(flow, heat, number of rounds)."""
    corners = mesh.nodes[mesh.triangles]
    inverse = np.linalg.inv(np.stack([corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]], axis=-1))
    walls = {side: (0.0, 0.0) for side in ('left', 'right', 'bottom', 'top')}
    hot_and_cold = {'left': COLD + 1.0, 'right': COLD}

    def advance(temperature, dofs, velocity):
        def buoyancy(x, y):                 # called with the solver's points, one row per triangle
            local = np.einsum('tij,tqj->tqi', inverse, np.stack([x, y], axis=-1) - corners[:, None, 0])
            shape = quadratic(np.concatenate([1 - local.sum(axis=-1, keepdims=True), local], axis=-1))
            rise = np.einsum('tqi,ti->tq', shape, temperature[dofs]) - COLD
            return np.stack([np.zeros_like(rise), rayleigh*PRANDTL*rise], axis=-1)

        flow = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=PRANDTL, prescribed_velocity=walls,
                                   body_force_density=buoyancy, initial_velocity=velocity)
        return flow, solve_conjugate_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, element_order=2,
                                          prescribed_velocity=flow, prescribed_temperature=hot_and_cold)

    flow, heat = start or (None, solve_conjugate_heat(
        mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, element_order=2, prescribed_velocity=(0.0, 0.0),
        prescribed_temperature=hot_and_cold))
    number = {(int(a), int(b)): mesh.num_nodes + e for e, (a, b) in enumerate(heat.edges)}
    dofs = np.column_stack([mesh.triangles, [[number[min(t[i], t[j]), max(t[i], t[j])] for i, j in ((0, 1), (1, 2), (2, 0))]
                                             for t in mesh.triangles.tolist()]])
    given, taken = [np.array(heat.temperature)], []
    for rounds in range(1, 101):
        flow, heat = advance(given[-1], dofs, None if flow is None else flow.velocity)
        taken.append(np.array(heat.temperature))
        change = np.array([t - g for t, g in zip(taken, given)])
        if np.abs(change[-1]).max() <= tolerance:
            return flow, heat, rounds
        if len(taken) == 1:
            given.append(taken[0])
        else:                               # Anderson: the combination whose changes cancel best
            steps = np.diff(change, axis=0)
            weights = np.linalg.lstsq(steps.T, change[-1], rcond=None)[0]
            given.append(taken[-1] - weights @ np.diff(taken, axis=0))
        given, taken = given[-memory:], taken[-memory + 1:]
    raise RuntimeError(f"Ra = {rayleigh:g}: the temperature still changes by {np.abs(change[-1]).max():.1e} after 100 rounds")


def largest_on_midline(mesh, flow, component):
    """The largest velocity component on the midline across it, from a parabola through the three highest points."""
    across = 1 - component                  # u on x = 1/2 against y, w on y = 1/2 against x
    points = np.vstack([mesh.nodes, mesh.nodes[flow.edges].mean(axis=1)])
    on = np.flatnonzero(np.abs(points[:, component] - 0.5) < 1e-9)
    on = on[np.argsort(points[on, across])]
    s, v = points[on, across], flow.velocity[on, component]
    top = int(np.clip(np.argmax(v), 1, len(v) - 2))
    a, b, c = np.polyfit(s[top - 1:top + 2] - s[top], v[top - 1:top + 2], 2)
    return float(c - b*b/(4*a))


def solve(n, numbers=tuple(PUBLISHED)):
    mesh, state, values = cavity_mesh(n), None, {}
    for ra in numbers:
        flow, heat, rounds = coupled_flow(mesh, ra, state)
        state = flow, heat
        x = np.concatenate([mesh.nodes[:, 0], mesh.nodes[heat.edges].mean(axis=1)[:, 0]])
        hot, cold = (float(heat.reaction_heat_rate_per_depth[np.abs(x - side) < 1e-12].sum()) for side in (0.0, 1.0))
        values |= {f"Nu, Ra = {ra:g}": hot, f"u, Ra = {ra:g}": largest_on_midline(mesh, flow, 0),
                   f"w, Ra = {ra:g}": largest_on_midline(mesh, flow, 1),
                   f"Nu at the cold wall, Ra = {ra:g}": -cold, f"rounds, Ra = {ra:g}": rounds}
    return values


if __name__ == '__main__':
    run(globals())
