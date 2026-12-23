"""Exact and manufactured flows for the tests of galerkin.mhd and galerkin.mhd3d (registered gates F1 and F2)."""
import warnings

import numpy as np

from galerkin import _stokes3d_adapter as adapter
from galerkin import mhd, mhd3d
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh

SIDES = ("left", "right", "bottom", "top")
FACES = ("x0", "x1", "y0", "y1", "z0", "z1")
PI = np.pi
PLAIN = dict(mass_density=0.0, dynamic_viscosity=1.0, electrical_conductivity=1.0, prescribed_velocity=None,
             traction=None, body_force_density=None, prescribed_electric_potential=None, floating_electrodes=(),
             initial_velocity=None)


def square(n):
    """The unit square, with the diagonal of two corner cells flipped so that no triangle has only boundary nodes."""
    return flip_corners(rectangle_mesh(1.0, 1.0, n, n))


def flip_corners(mesh):
    t, edge = mesh.triangles.copy(), np.zeros(mesh.num_nodes, dtype=bool)
    edge[np.unique(np.concatenate(list(mesh.boundary_edges.values())))] = True
    for k in np.flatnonzero(edge[t].all(axis=1)):
        common = np.isin(t, t[k]).sum(axis=1)
        common[k] = 0
        j = int(np.flatnonzero(common == 2)[0])
        a, b = set(t[k].tolist()), set(t[j].tolist())
        shared, one, two = sorted(a & b), (a-b).pop(), (b-a).pop()
        t[k], t[j] = [one, two, shared[0]], [one, two, shared[1]]
    return Mesh(mesh.nodes, t, mesh.boundary, mesh.boundary_edges)


def grid(x, y):
    mesh = rectangle_mesh(1.0, 1.0, len(x)-1, len(y)-1)
    return Mesh(np.column_stack([np.tile(x, len(y)), np.repeat(y, len(x))]), mesh.triangles, mesh.boundary,
                mesh.boundary_edges)


def cube(n):
    """The unit cube without a tetrahedron whose four vertices all lie on the boundary: such cells get a centre node."""
    return split_corners(box_mesh(1.0, 1.0, 1.0, n, n, n), FACES)


def split_corners(mesh, tags):
    held = np.zeros(mesh.num_nodes, dtype=bool)
    held[np.unique(np.concatenate([mesh.tagged_faces[t] for t in tags]))] = True
    bad = held[mesh.tets].all(axis=1)
    centre = mesh.num_nodes+np.arange(np.count_nonzero(bad))
    parts = [mesh.tets[~bad]]
    for k in range(4):
        part = mesh.tets[bad].copy()
        part[:, k] = centre
        parts.append(part)
    return Mesh3D(np.concatenate([mesh.nodes, mesh.nodes[mesh.tets[bad]].mean(axis=1)]), np.concatenate(parts),
                  tagged_faces=mesh.tagged_faces)


def solve2(mesh, **arguments):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", mhd.MhdLayerWarning)
        return mhd._solve(mesh, **{**PLAIN, "spanwise_electric_field": None, **arguments})


def solve3(mesh, **arguments):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", mhd.MhdLayerWarning)
        return mhd3d._solve(mesh, **{**PLAIN, **arguments})


def _norm(weights, error):
    return float(np.sqrt(np.sum(weights*np.sum(error**2, axis=-1))))


def manufactured_plane(n, normal):
    """L2 errors of (velocity, pressure, current) with inertia, on n x n cells.

    ``normal``: the field 10 + x out of the plane, a divergence-free current in the plane and an impressed field in
    Ohm's law; else a uniform oblique field of 10 in the plane, whose spanwise electric field is an unknown.
    """
    mean = 0.0 if normal else 1.0
    b = 10*np.array([np.cos(PI/6), np.sin(PI/6)])

    def velocity(x, y):
        return np.stack([mean+np.sin(PI*x)*np.cos(PI*y), -np.cos(PI*x)*np.sin(PI*y)], axis=-1)

    def pressure(x, y):
        return np.cos(PI*x)*np.sin(PI*y)

    def plane_current(x, y):
        return PI*np.stack([2*np.sin(PI*x)*np.cos(2*PI*y), -np.cos(PI*x)*np.sin(2*PI*y)], axis=-1)

    def spanwise_current(x, y):
        u = velocity(x, y)
        return -b[1]*mean+u[..., 0]*b[1]-u[..., 1]*b[0]

    def turned(v):
        return np.stack([v[..., 1], -v[..., 0]], axis=-1)                       # v x e_z

    def body(x, y):
        s, c, t, d = np.sin(PI*x), np.cos(PI*x), np.sin(PI*y), np.cos(PI*y)
        convection = PI*np.stack([s*c+mean*c*d, t*d+mean*s*t], axis=-1)
        force = ((10+x)[..., None]*turned(plane_current(x, y)) if normal else
                 spanwise_current(x, y)[..., None]*np.array([-b[1], b[0]]))
        return convection+2*PI**2*(velocity(x, y)-[mean, 0])+PI*np.stack([-s*t, c*d], axis=-1)-force

    def source(x, y):
        slope = -PI*np.stack([np.sin(PI*x)*np.cos(PI*y), np.cos(PI*x)*np.sin(PI*y)], axis=-1)
        return plane_current(x, y)+slope-(10+x)[..., None]*turned(velocity(x, y))

    arguments = dict(mass_density=1.0, body_force_density=body, prescribed_velocity=dict.fromkeys(SIDES, velocity))
    if normal:
        arguments.update(
            magnetic_flux_density=lambda x, y: np.stack([0*x, 0*x, 10+x], axis=-1), impressed_field=source,
            prescribed_electric_potential={"left": lambda p: np.cos(PI*p[:, 0])*np.cos(PI*p[:, 1])})
    else:
        arguments.update(magnetic_flux_density=(*b, 0.0))
    problem, _flow, electric, _field, _layers, (u, p, trace, _history) = solve2(square(n), **arguments)
    x, y, w, cells = problem.points[..., 0], problem.points[..., 1], problem.weights, problem.space.cells
    found = np.stack([u[cells]@problem.p2_values.T, u[cells+problem.n2]@problem.p2_values.T], axis=-1)
    gap = p[problem.t]@problem.p1_values.T-pressure(x, y)
    current = electric.current(u, trace)
    wrong = (np.einsum("qa,tac->tqc", problem.p1_values, current)-plane_current(x, y) if normal else
             (current-spanwise_current(x, y))[..., None])
    return _norm(w, found-velocity(x, y)), _norm(w, (gap-np.sum(w*gap))[..., None]), _norm(w, wrong)


def manufactured_cube(n):
    """L2 errors of (velocity, pressure, current) with inertia in a uniform oblique field of 10, n cells a side."""
    b = np.array([10.0, 20.0, 20.0])/3

    def velocity(p):
        return np.sin(PI*p[:, [1, 2, 0]])

    def pressure(p):
        return np.cos(PI*p[:, 0])+np.cos(PI*p[:, 1])

    def current(p):
        s, c = np.sin(PI*p), np.cos(PI*p)
        return (1+p[:, 2:])*np.column_stack([s[:, 0]*c[:, 1], -c[:, 0]*s[:, 1], 0*s[:, 0]])

    def body(p):
        s, c = np.sin(PI*p), np.cos(PI*p)
        convection = PI*np.column_stack([s[:, 2]*c[:, 1], s[:, 0]*c[:, 2], s[:, 1]*c[:, 0]])
        slope = -PI*np.column_stack([s[:, 0], s[:, 1], 0*s[:, 0]])
        return convection+PI**2*velocity(p)+slope-np.cross(current(p), b)

    def source(p):
        s, c = np.sin(PI*p), np.cos(PI*p)
        slope = -PI*np.column_stack([s[:, 0]*c[:, 1]*c[:, 2], c[:, 0]*s[:, 1]*c[:, 2], c[:, 0]*c[:, 1]*s[:, 2]])
        return current(p)+slope-np.cross(velocity(p), b)

    mesh, setup, _flow, electric, _field, _layers, (u, p, trace, _history) = solve3(
        cube(n), magnetic_flux_density=b, mass_density=1.0, body_force_density=body, impressed_field=source,
        prescribed_velocity=dict.fromkeys(FACES, velocity),
        prescribed_electric_potential={"x0": lambda q: np.prod(np.cos(PI*q), axis=1)})
    linear, rule = mesh.linear_mesh, mhd3d.POINTS
    points = np.einsum("qk,tkd->tqd", rule, linear.nodes[linear.tets])
    weights, flat = 6*setup.problem.volumes[:, None]*mhd3d.WEIGHTS, points.reshape(-1, 3)
    basis, _derivative = adapter.tet10_basis(rule)
    gap = p[linear.tets]@rule.T-pressure(flat).reshape(weights.shape)
    found = np.einsum("qn,tnd->tqd", basis, u.reshape(-1, 3)[mesh.tets])
    flowing = np.einsum("qa,tac->tqc", rule, electric.current(u, trace))
    return (_norm(weights, found-velocity(flat).reshape(points.shape)),
            _norm(weights, (gap-np.sum(weights*gap))[..., None]),
            _norm(weights, flowing-current(flat).reshape(points.shape)))


def hartmann(ha, closed):
    """(profile, slope) between y = -1 and 1 for unit pressure gradient, viscosity and conductivity.

    ``closed``: no spanwise electric field; else no net spanwise current.
    """
    core = 1/ha**2 if closed else 1/(ha*np.tanh(ha))

    def shape(y, sign):
        return np.exp(ha*(abs(y)-1))*(1+sign*np.exp(-2*ha*abs(y)))/(1+np.exp(-2*ha))
    return (lambda y: core*(1-shape(y, 1))), (lambda y: -core*ha*np.sign(y)*shape(y, -1))
