"""Exact and manufactured flows for the tests of galerkin.mhd and galerkin.mhd3d (registered gates F1 and F2)."""
import warnings

import numpy as np

from galerkin import _mhd_common as common
from galerkin import _p2_geometry as _p2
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


def conducting_channel(ha, c):
    """(profile, slope, spanwise field) as ``hartmann`` between walls of ratio c, without net spanwise current."""
    core = (1+c)/(ha*(np.tanh(ha)+c*ha))

    def shape(y, sign):
        return np.exp(ha*(abs(y)-1))*(1+sign*np.exp(-2*ha*abs(y)))/(1+np.exp(-2*ha))
    flow = 2*core*(1-np.tanh(ha)/ha)
    return (lambda y: core*(1-shape(y, 1))), (lambda y: -core*ha*np.sign(y)*shape(y, -1)), -ha*flow/(2*(1+c))


def rotation(axis, degrees=30.0):
    """The matrix of a turn about an axis (3,), or in the plane without one."""
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    if axis is None:
        return np.array([[c, -s], [s, c]])
    x, y, z = np.asarray(axis)/np.linalg.norm(axis)
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3)+s*cross+(1-c)*cross@cross


def wall_plane(n, turning=0.0, turn=None):
    """L2 errors of (velocity, pressure, current) on n x n cells with thin walls of 1 S on the right and the top.

    The walls meet in a corner and the top one ends on the electrode at the left. The field 10 + x is normal to the
    plane, and a current flows into both walls, whose equation gets a source. ``turning`` adds a potential whose wall
    current of that size turns the corner. ``turn`` (2, 2) rotates the whole problem.
    """
    half, turn = PI/2, np.eye(2) if turn is None else turn

    def back(x, y):
        return turn[0, 0]*x+turn[1, 0]*y, turn[0, 1]*x+turn[1, 1]*y

    def turned_field(f):
        return lambda x, y: f(*back(x, y))@turn.T

    def velocity(x, y):
        return np.stack([np.sin(PI*x)*np.cos(PI*y), -np.cos(PI*x)*np.sin(PI*y)], axis=-1)

    def current(x, y):
        return half*np.stack([np.sin(half*x)*np.cos(half*y), -np.cos(half*x)*np.sin(half*y)], axis=-1)

    def turned(v):
        return np.stack([v[..., 1], -v[..., 0]], axis=-1)

    def body(x, y):
        s, c, t, d = np.sin(PI*x), np.cos(PI*x), np.sin(PI*y), np.cos(PI*y)
        return (PI*np.stack([s*c, t*d], axis=-1)+2*PI**2*velocity(x, y)+PI*np.stack([-s*t, c*d], axis=-1)
                - (10+x)[..., None]*turned(current(x, y)))

    def source(x, y):
        slope = np.stack([-PI*np.sin(PI*x)*np.cos(PI*y)-turning*x, -PI*np.cos(PI*x)*np.sin(PI*y)+turning*y], axis=-1)
        return current(x, y)+slope-(10+x)[..., None]*turned(velocity(x, y))

    def potential(p):
        return np.cos(PI*p[:, 0])*np.cos(PI*p[:, 1])+turning*(p[:, 1]**2-p[:, 0]**2)/2

    def wall_source(tag, p):
        right = tag == "right"
        return (PI**2*np.cos(PI*p[:, 0])*np.cos(PI*p[:, 1])+(-turning if right else turning)
                - current(p[:, 0], p[:, 1])[:, 0 if right else 1])

    mesh = square(n)
    solution = solve2(
        Mesh(mesh.nodes@turn.T, mesh.triangles, mesh.boundary, mesh.boundary_edges), mass_density=1.0,
        body_force_density=turned_field(body), prescribed_velocity=dict.fromkeys(SIDES, turned_field(velocity)),
        magnetic_flux_density=lambda x, y: np.stack([0*x, 0*x, 10+back(x, y)[0]], axis=-1),
        impressed_field=turned_field(source), prescribed_electric_potential={"left": lambda p: potential(p@turn)},
        wall_sheet_conductance={"right": 1.0, "top": 1.0}, wall_source=lambda tag, p: wall_source(tag, p@turn))
    problem, _flow, electric, _field, _layers, (u, p, trace, _history) = solution
    (x, y), w, cells = back(problem.points[..., 0], problem.points[..., 1]), problem.weights, problem.space.cells
    found = np.stack([u[cells]@problem.p2_values.T, u[cells+problem.n2]@problem.p2_values.T], axis=-1)@turn
    gap = p[problem.t]@problem.p1_values.T-np.cos(PI*x)*np.sin(PI*y)
    flowing = np.einsum("qa,tac->tqc", problem.p1_values, electric.current(u, trace)@turn)
    errors = (_norm(w, found-velocity(x, y)), _norm(w, (gap-np.sum(w*gap))[..., None]), _norm(w, flowing-current(x, y)))
    return errors, solution


def wall_cube(n, turn=None):
    """L2 errors of (velocity, pressure, current) with thin walls of 1 S on x1, y1 and z1, which meet in a corner.

    ``turn`` (3, 3) rotates the whole problem.
    """
    b, half, share = np.array([10.0, 20.0, 20.0])/3, PI/2, np.array([1.0, 1.0, -2.0])
    turn = np.eye(3) if turn is None else turn

    def turned(f):
        return lambda p: f(p@turn)@turn.T

    def velocity(p):
        return np.sin(PI*p[:, [1, 2, 0]])

    def current(p):
        s, c = np.sin(half*p), np.cos(half*p)
        return share*np.column_stack([s[:, 0]*c[:, 1]*c[:, 2], c[:, 0]*s[:, 1]*c[:, 2], c[:, 0]*c[:, 1]*s[:, 2]])

    def body(p):
        s, c = np.sin(PI*p), np.cos(PI*p)
        convection = PI*np.column_stack([s[:, 2]*c[:, 1], s[:, 0]*c[:, 2], s[:, 1]*c[:, 0]])
        slope = -PI*np.column_stack([s[:, 0], s[:, 1], 0*s[:, 0]])
        return convection+PI**2*velocity(p)+slope-np.cross(current(p), b)

    def source(p):
        s, c = np.sin(PI*p), np.cos(PI*p)
        slope = -PI*np.column_stack([s[:, 0]*c[:, 1]*c[:, 2], c[:, 0]*s[:, 1]*c[:, 2], c[:, 0]*c[:, 1]*s[:, 2]])
        return current(p)+slope-np.cross(velocity(p), b)

    def potential(p):
        return np.prod(np.cos(PI*p), axis=1)

    mesh = cube(n)
    solution = solve3(
        Mesh3D(mesh.nodes@turn.T, mesh.tets, tagged_faces=mesh.tagged_faces), magnetic_flux_density=turn@b,
        mass_density=1.0, body_force_density=turned(body), impressed_field=turned(source),
        prescribed_velocity=dict.fromkeys(FACES, turned(velocity)),
        prescribed_electric_potential={"x0": lambda p: potential(p@turn)},
        wall_sheet_conductance={"x1": 1.0, "y1": 1.0, "z1": 1.0},
        wall_source=lambda tag, p: 2*PI**2*potential(p@turn)-current(p@turn)[:, "xyz".index(tag[0])])
    mesh, setup, _flow, electric, _field, _layers, (u, p, trace, _history) = solution
    linear, rule = mesh.linear_mesh, mhd3d.POINTS
    points = np.einsum("qk,tkd->tqd", rule, linear.nodes[linear.tets])@turn
    weights, flat = 6*setup.problem.volumes[:, None]*mhd3d.WEIGHTS, points.reshape(-1, 3)
    basis, _derivative = adapter.tet10_basis(rule)
    gap = p[linear.tets]@rule.T-(np.cos(PI*points[..., 0])+np.cos(PI*points[..., 1]))
    found = np.einsum("qn,tnd->tqd", basis, u.reshape(-1, 3)[mesh.tets])@turn
    flowing = np.einsum("qa,tac->tqc", rule, electric.current(u, trace)@turn)
    errors = (_norm(weights, found-velocity(flat).reshape(points.shape)),
              _norm(weights, (gap-np.sum(weights*gap))[..., None]),
              _norm(weights, flowing-current(flat).reshape(points.shape)))
    return errors, solution


def turned_gap(case, n, turn):
    """The largest differences of a wall case and the same one rotated, turned back: (velocity, pressure, current,
    sheet current), each over its largest value."""
    found = []
    for matrix in (np.eye(len(turn)), turn):
        solution = case(n, turn=matrix)[1]
        electric, (u, p, trace, _history) = solution[-4], solution[-1]
        speed = u.reshape(2, -1).T if len(turn) == 2 else u.reshape(-1, 3)
        found.append((speed@matrix, p, electric.current(u, trace)@matrix,
                      np.concatenate(list(electric.wall_currents(trace).values()))@matrix))
    return [np.abs(a-b).max()/np.abs(a).max() for a, b in zip(*found)]


def normal_current(solution):
    """The largest |J . n| on the insulating faces and on the thin walls, over the largest |J|."""
    electric, (u, _p, trace, _history) = solution[-4], solution[-1]
    current, faces = electric.current(u, trace), electric.faces
    normal = electric.area_normal/np.linalg.norm(electric.area_normal, axis=2, keepdims=True)
    through = np.abs(np.einsum("tac,tkc->tka", current, normal))
    through[:, np.arange(electric.dimension+1), np.arange(electric.dimension+1)] = 0.0       # the vertex opposite
    largest = through.max(axis=2)
    kind = np.where(faces.exterior, 1, 0)
    for electrode in electric.electrodes:
        kind[electrode.faces] = 0
    if electric.surface is not None:
        kind[electric.surface.faces] = 2
    scale = np.linalg.norm(current, axis=2).max()
    return tuple(np.max(largest[kind[faces.cell_faces] == k], initial=0.0)/scale for k in (1, 2))


def duct_velocity(flow, points):
    """The axial velocity of a ``solve_mhd_duct`` result on a ``rectangular_duct_mesh`` at (n, 2) points."""
    mesh = flow.mesh
    x, y = np.unique(mesh.nodes[:, 0]), np.unique(mesh.nodes[:, 1])
    i = np.clip(np.searchsorted(x, points[:, 0], side="right")-1, 0, len(x)-2)
    j = np.clip(np.searchsorted(y, points[:, 1], side="right")-1, 0, len(y)-2)
    s, t = (points[:, 0]-x[i])/np.diff(x)[i], (points[:, 1]-y[j])/np.diff(y)[j]
    upper = t > s                                                                  # the cell's second triangle, a c d
    cell = j*(len(x)-1)+i+upper*(len(x)-1)*(len(y)-1)
    bary = np.where(upper[:, None], np.column_stack([1-t, s, t-s]), np.column_stack([1-s, s-t, t]))
    return np.sum(_p2.basis(bary)*flow.axial_velocity[_p2.space(mesh).cells[cell]], axis=1)


def balances(solution):
    """The largest violations of charge, over sigma max|u| max|B| times the largest face, and of power.

    (net current of a cell or jump inside, current into all walls and electrodes, the walls' own equation)
    """
    electric, field, (u, p, trace, _history) = solution[-4], solution[-3], solution[-1]
    flow, d = solution[-5], electric.dimension
    current = electric.current(u, trace)
    outward = electric.outward(current)
    speed = np.linalg.norm(u.reshape(d, -1), axis=0).max() if d == 2 else np.linalg.norm(u.reshape(-1, 3), axis=1).max()
    scale = electric.conductivity.max()*speed*abs(field).max()*np.linalg.norm(electric.area_normal, axis=2).max()
    jump = np.bincount(electric.trace_dofs.ravel(), outward.ravel(), electric.trace_size)
    held = np.zeros(electric.trace_size, dtype=bool)
    for faces in [e.faces for e in electric.electrodes]+([electric.surface.faces] if electric.surface else []):
        held[electric.face_dofs(faces)] = True
    cells = max(np.abs(outward.sum(axis=(1, 2))).max(), np.abs(jump[~held]).max())/scale
    everything = abs(jump[held].sum())/scale
    walls = 0.0
    if electric.surface is not None:
        supply = electric.supply(current, trace)
        supply[np.concatenate([[], *electric.shared]).astype(int)] = 0
        walls = np.abs(supply[electric.trace_size:]).max()/scale
    currents, supplied = electric.electrode_currents(current, trace)
    supplied += electric.impressed(current)+float(electric.wall_load@electric.values(trace))
    power = common.power_imbalance(flow, electric, u, p, trace, electric.joule(current)+electric.wall_joule(trace),
                                   supplied)
    return cells, everything, walls, power


def walled_duct(cells, along, walls, profile):
    """A 3D duct of length 4 and half width 1 at Hartmann number 20, field along z, with thin walls (z0, z1, y0, y1).

    ``profile``: the axial velocity at (n, 2) points (y, z), imposed at both ends. Returns the pressure gradient over
    the middle half, the four wall currents counterclockwise at the walls' middles halfway along, and the solution.
    """
    s = np.tanh(1.8*np.linspace(-1, 1, cells+1))/np.tanh(1.8)
    box = box_mesh(float(along), float(cells), float(cells), along, cells, cells)
    index = np.round(box.nodes).astype(int)
    nodes = np.column_stack([4*index[:, 0]/along, s[index[:, 1]], s[index[:, 2]]])
    mesh = split_corners(Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces), FACES)

    def ends(p):
        inside = np.abs(p[:, 1:]).max(axis=1) < 1-1e-12
        return np.column_stack([np.where(inside, profile(np.clip(p[:, 1:], -1, 1)), 0.0), 0*p[:, 0], 0*p[:, 0]])

    solution = solve3(mesh, magnetic_flux_density=(0.0, 0.0, 20.0),
                      prescribed_velocity={**dict.fromkeys(FACES, (0.0, 0.0, 0.0)), "x0": ends, "x1": ends},
                      wall_sheet_conductance=dict(zip(("z0", "z1", "y0", "y1"), walls)))
    electric, (_u, p, trace, _history) = solution[3], solution[-1]
    weight = np.zeros(cells+1)
    weight[:-1] += np.diff(s)/2
    weight[1:] += np.diff(s)/2
    share = np.outer(weight, weight)[index[:, 1], index[:, 2]]/4
    mean = [np.sum((share*p[:len(index)])[index[:, 0] == k]) for k in (along//4, 3*along//4)]
    currents, sheets = [], electric.wall_currents(trace)
    for tag, axis, sign in (("z0", 1, 1), ("z1", 1, -1), ("y0", 2, -1), ("y1", 2, 1)):
        wall = [w for w in electric.surface.walls if w.tag == tag]
        if not wall:
            currents.append(0.0)
            continue
        corner = mesh.nodes[electric.faces.vertices[wall[0].faces]]
        low, high = corner.min(axis=1)-1e-9, corner.max(axis=1)+1e-9
        near = (low[:, axis] <= 0) & (high[:, axis] >= 0) & (low[:, 0] <= 2) & (high[:, 0] >= 2)
        size = np.linalg.norm(np.cross(corner[near, 1]-corner[near, 0], corner[near, 2]-corner[near, 0]), axis=1)
        currents.append(sign*np.average(sheets[tag][near, axis], weights=size))
    return (mean[0]-mean[1])/2, np.array(currents), solution


def box(x, y, z):
    """A box with the given lines, without a tetrahedron whose vertices all lie on x0, x1, y1 or z1."""
    plain = box_mesh(*(float(len(q)-1) for q in (x, y, z)), *(len(q)-1 for q in (x, y, z)))
    index = np.round(plain.nodes).astype(int)
    nodes = np.column_stack([np.asarray(q)[index[:, k]] for k, q in enumerate((x, y, z))])
    return split_corners(Mesh3D(nodes, plain.tets, tagged_faces=plain.tagged_faces), ("x0", "x1", "y1", "z1"))


def mirrored(mesh, axis):
    """The mesh and its image in the plane coordinate[axis] = 0, its own nodes, cells and faces first. Tags keep their
    names: that of the wall across ``axis`` holds both walls, and the plane's is gone."""
    plane = mesh.nodes[:, axis] == 0
    image = np.where(plane, np.arange(mesh.num_nodes), mesh.num_nodes+np.cumsum(~plane)-1)
    nodes = np.concatenate([mesh.nodes, mesh.nodes[~plane]*np.where(np.arange(3) == axis, -1.0, 1.0)])
    faces = {tag: np.concatenate([rows, image[rows][:, ::-1]]) for tag, rows in mesh.tagged_faces.items()
             if tag != "xyz"[axis]+"0"}
    return Mesh3D(nodes, np.concatenate([mesh.tets, image[mesh.tets][:, [1, 0, 2, 3]]]), tagged_faces=faces)


def quarter(mesh, field, ends, conductance=0.0, **extra):
    """Arguments of a duct |y|, |z| <= 1 along x, field along y, on the quarter y, z >= 0: ``ends`` is u(points)."""
    still = (0.0, 0.0, 0.0)
    arguments = dict(magnetic_flux_density=field,
                     prescribed_velocity={"x0": ends, "x1": ends, "y1": still, "z1": still},
                     velocity_symmetry=("y0", "z0"), prescribed_electric_potential={"z0": 0.0}, **extra)
    if np.any(conductance):
        arguments["wall_sheet_conductance"] = dict(zip(("y1", "z1"), np.broadcast_to(conductance, 2).tolist()))
    return arguments
