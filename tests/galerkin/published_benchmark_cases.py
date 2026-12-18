# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Published-value benchmarks and one measured case: meshes, solves and point quantities.

NAFEMS LE1 (elliptic membrane) and LE10 (thick plate), the Schaefer-Turek 2D-1 cylinder
flow at Re = 20 and the measured warpage of a silicon strip with a 20 um copper film
(Calabretta et al., Appl. Sci. 11, 5140, 2021). Reference values, their sources, the
criteria and the full ladders are in docs/packages/galerkin/public_benchmarks.md. Only
public solver outputs are used; meshes, point recovery and the cylinder forces are built
here. ``python tests/galerkin/published_benchmark_cases.py out.json`` runs the full ladders.
"""
import json
import sys
import time
from itertools import permutations

import numpy as np

from galerkin import QuadraticMesh3D
from galerkin.elasticity import solve_elasticity
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh import Mesh
from galerkin.mesh3d import Mesh3D
from galerkin.navier_stokes import solve_navier_stokes
from galerkin.thermoelasticity3d import solve_thermoelasticity_3d

# --- published values, quoted (see the docs page for document, page and table) -------------
LE1_SIGMA_YY_D = 92.7e6            # Pa, sigma_yy at D = (2, 0)
LE10_SIGMA_YY_D = -5.38e6          # Pa, sigma_yy at D = (2, 0, 0.6)
ST_DRAG = 5.57953523384            # C_D, DFG 2D-1 (Nabh 1998, as given by FeatFlow)
ST_LIFT = 0.010618948146           # C_L
ST_DP = 0.11752016697              # p(0.15, 0.2) - p(0.25, 0.2), Pa (rho = 1)
WARPAGE_MEASURED = 0.700e-6        # m/K, Table 2 "Experimental" (50-90 degC)

# shared NAFEMS geometry and material: inner ellipse semi-axes (2, 1), outer (3.25, 2.75), m
INNER, OUTER = (2.0, 1.0), (3.25, 2.75)
STEEL = dict(youngs_modulus=210e9, poisson_ratio=0.3)


def richardson(q1, q2, q3):
    """(extrapolated value, observed order) from three values at ratio 2; value None if p < 0.5."""
    if q3 == q2 or q2 == q1:
        return None, float('nan')
    p = np.log2(abs(q2 - q1)/abs(q3 - q2))
    if not np.isfinite(p) or p < 0.5:
        return None, p
    return q3 + (q3 - q2)/(2**p - 1), p


def orders(errors):
    e = np.abs(np.asarray(errors, dtype=float))
    return list(np.log2(e[:-1]/e[1:]))


# --- elliptic ring map ----------------------------------------------------------------------
def ring_points(n_theta, n_s):
    """(n_theta+1, n_s+1, 2) points: elliptic angle from y = 0 (index 0) to x = 0, straight
    lines from the inner (index 0) to the outer ellipse."""
    theta = np.linspace(0.0, np.pi/2, n_theta + 1)
    c, s = np.cos(theta), np.sin(theta)
    c[-1], s[0] = 0.0, 0.0
    inner = np.stack([INNER[0]*c, INNER[1]*s], axis=-1)
    outer = np.stack([OUTER[0]*c, OUTER[1]*s], axis=-1)
    t = np.linspace(0.0, 1.0, n_s + 1)
    return inner[:, None, :] + t[None, :, None]*(outer - inner)[:, None, :]


def _cells(n_a, n_b):
    """Quad cells (a, b) of an (n_a+1) x (n_b+1) node grid (index a*(n_b+1)+b), split along
    (a, b)-(a+1, b+1); returns triangles and their cell (a, b)."""
    a, b = np.meshgrid(np.arange(n_a), np.arange(n_b), indexing='ij')
    a, b = a.ravel(), b.ravel()
    v = lambda i, j: i*(n_b + 1) + j
    t1 = np.stack([v(a, b), v(a + 1, b), v(a + 1, b + 1)], axis=1)
    t2 = np.stack([v(a, b), v(a + 1, b + 1), v(a, b + 1)], axis=1)
    return np.vstack([t1, t2]), np.concatenate([a, a]), np.concatenate([b, b])


def le1_mesh(n):
    n_t, n_s = 3*n, 2*n
    nodes = ring_points(n_t, n_s).reshape(-1, 2)
    tri, ca, cb = _cells(n_t, n_s)
    v = lambda i, j: i*(n_s + 1) + j
    i, j = np.arange(n_t), np.arange(n_s)
    edges = {'inner': np.stack([v(i, 0), v(i + 1, 0)], 1), 'outer': np.stack([v(i, n_s), v(i + 1, n_s)], 1),
             'bottom': np.stack([v(0, j), v(0, j + 1)], 1), 'left': np.stack([v(n_t, j), v(n_t, j + 1)], 1)}
    boundary = {k: np.unique(e) for k, e in edges.items()}
    mesh = Mesh(nodes, tri, boundary, boundary_edges=edges)
    return mesh, ca, cb, v(0, 0)


def le1_solve(n):
    """sigma (xx, yy, xy) at D in Pa, by the registered 2x2-cell centroid fit."""
    mesh, ca, cb, d = le1_mesh(n)
    pressure = 10e6
    result = solve_elasticity(
        mesh, plane='stress', element_order=2, **STEEL,
        prescribed_displacement={('left', 0): 0.0, ('bottom', 1): 0.0},
        traction={'outer': lambda points, normals: pressure*normals})
    near = (ca <= 1) & (cb <= 1)
    centroids = mesh.nodes[mesh.triangles[near]].mean(axis=1)
    design = np.column_stack([np.ones(len(centroids)), centroids - mesh.nodes[d]])
    coeff, *_ = np.linalg.lstsq(design, result.stress[near], rcond=None)
    return coeff[0], dict(triangles=int(mesh.num_triangles))


# --- hexahedral grids split into tetrahedra -------------------------------------------------
_KUHN = [list(p) for p in permutations(range(3))]


def kuhn_tets(shape):
    """Tetrahedra (6 per box) of a structured (n0+1, n1+1, n2+1) node grid, C order."""
    n0, n1, n2 = shape
    strides = np.array([(n1 + 1)*(n2 + 1), n2 + 1, 1])
    i, j, k = np.meshgrid(np.arange(n0), np.arange(n1), np.arange(n2), indexing='ij')
    base = (i*strides[0] + j*strides[1] + k*strides[2]).ravel()
    tets = []
    for perm in _KUHN:
        step = np.cumsum(strides[perm])
        tets.append(np.stack([base, base + step[0], base + step[1], base + step[2]], axis=1))
    return np.vstack(tets), np.tile(np.stack([i.ravel(), j.ravel(), k.ravel()], 1), (6, 1))


def boundary_faces(nodes, tets):
    """Exterior faces, wound outward (normal away from the owning tetrahedron's fourth vertex)."""
    local = [([0, 1, 2], 3), ([0, 1, 3], 2), ([0, 2, 3], 1), ([1, 2, 3], 0)]
    faces = np.vstack([tets[:, f] for f, _ in local])
    opposite = np.concatenate([tets[:, o] for _, o in local])
    key = np.sort(faces, axis=1)
    _, idx, count = np.unique(key, axis=0, return_index=True, return_counts=True)
    keep = idx[count == 1]
    faces, opposite = faces[keep], opposite[keep]
    p = nodes[faces]
    normal = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
    inward = np.einsum('ij,ij->i', normal, nodes[opposite] - p[:, 0]) > 0
    faces[inward] = faces[inward][:, [0, 2, 1]]
    return faces


def quadratic_closure(solid, vertices):
    """The quadratic nodes of the vertex set: the vertices and the midpoints of edges between two of them."""
    inside = np.zeros(solid.linear_mesh.num_nodes, dtype=bool)
    inside[vertices] = True
    mids = np.flatnonzero(inside[solid.edges[:, 0]] & inside[solid.edges[:, 1]]) + solid.linear_mesh.num_nodes
    return np.concatenate([np.asarray(vertices), mids])


_TET10_EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]


def tet10_gradient_at_vertex(points, values, vertex):
    """Gradient (3, 3) [component, direction] of the ten-node field at local vertex ``vertex``."""
    corners = points[:4]
    jac = (corners[1:] - corners[0]).T
    grad_lambda = np.vstack([-np.linalg.inv(jac).sum(axis=0), np.linalg.inv(jac)])   # (4, 3)
    lam = np.zeros(4)
    lam[vertex] = 1.0
    grads = [(4*lam[i] - 1)*grad_lambda[i] for i in range(4)]
    grads += [4*(lam[i]*grad_lambda[j] + lam[j]*grad_lambda[i]) for i, j in _TET10_EDGES]
    return values.T @ np.array(grads)


def hooke(grad, youngs_modulus, poisson_ratio):
    eps = 0.5*(grad + grad.T)
    lam = youngs_modulus*poisson_ratio/((1 + poisson_ratio)*(1 - 2*poisson_ratio))
    mu = youngs_modulus/(2*(1 + poisson_ratio))
    return lam*np.trace(eps)*np.eye(3) + 2*mu*eps


def le10_mesh(n):
    n_t, n_s, n_z = 3*n, 2*n, 2*n
    plane = ring_points(n_t, n_s)
    z = np.linspace(0.0, 0.6, n_z + 1)
    nodes = np.concatenate([np.broadcast_to(plane[:, :, None, :], (n_t + 1, n_s + 1, n_z + 1, 2)),
                            np.broadcast_to(z[None, None, :, None], (n_t + 1, n_s + 1, n_z + 1, 1))],
                           axis=-1).reshape(-1, 3)
    tets, _ = kuhn_tets((n_t, n_s, n_z))
    faces = boundary_faces(nodes, tets)
    is_top = np.all(np.isclose(nodes[faces, 2], 0.6), axis=1)
    grid = np.arange(len(nodes)).reshape(n_t + 1, n_s + 1, n_z + 1)
    sets = {'x0': grid[-1].ravel(), 'y0': grid[0].ravel(), 'outer': grid[:, -1, :].ravel(),
            'midline': grid[:, -1, n]}
    return (Mesh3D(nodes, tets, tagged_faces={'top': faces[is_top], 'other': faces[~is_top]}), sets,
            int(grid[0, 0, -1]))


def le10_solve(n):
    """sigma_yy at D in Pa: mean over the tetrahedra at D of the ten-node strain at D."""
    linear, sets, d = le10_mesh(n)
    solid = QuadraticMesh3D.from_mesh(linear)
    held = {}
    for name, comps in (('x0', (0,)), ('y0', (1,)), ('outer', (0, 1)), ('midline', (2,))):
        for node in quadratic_closure(solid, sets[name]):
            for c in comps:
                held[(int(node), c)] = 0.0
    result = solve_elasticity_3d(solid, prescribed_displacement=held, traction={'top': (0.0, 0.0, -1e6)}, **STEEL)
    sigma = []
    for tet in solid.tets[np.any(solid.tets[:, :4] == d, axis=1)]:
        grad = tet10_gradient_at_vertex(solid.nodes[tet], result.displacement[tet], int(np.flatnonzero(tet[:4] == d)[0]))
        sigma.append(hooke(grad, **STEEL)[1, 1])
    return float(np.mean(sigma)), dict(tetrahedra=int(len(solid.tets)), nodes=int(solid.num_nodes),
                                       tets_at_d=len(sigma))


# --- Schaefer-Turek 2D-1 --------------------------------------------------------------------
ST_H, ST_LENGTH, ST_CENTER, ST_RADIUS, ST_UMAX, ST_MU = 0.41, 2.2, (0.2, 0.2), 0.05, 0.3, 1e-3


def st_mesh(m):
    """O-grid around the cylinder in [0, 0.41]^2 plus the downstream rectangle (m even)."""
    if m % 2:
        raise ValueError("m must be even")
    cx, cy = ST_CENTER
    # square boundary, counter-clockwise from the corner (0.41, 0), 4m points, m per side
    t = np.linspace(0.0, 1.0, m + 1)[:-1]
    sides = [np.stack([np.full(m, ST_H), ST_H*t], 1), np.stack([ST_H*(1 - t), np.full(m, ST_H)], 1),
             np.stack([np.zeros(m), ST_H*(1 - t)], 1), np.stack([ST_H*t, np.zeros(m)], 1)]
    square = np.vstack(sides)
    angle = -np.pi/4 + 2*np.pi*np.arange(4*m)/(4*m)
    circle = np.stack([cx + ST_RADIUS*np.cos(angle), cy + ST_RADIUS*np.sin(angle)], 1)
    s = np.linspace(0.0, 1.0, m + 1)
    g = (np.exp(2*s) - 1)/(np.exp(2.0) - 1)
    ring = circle[:, None, :] + g[None, :, None]*(square - circle)[:, None, :]      # (4m, m+1, 2)
    n_ring = 4*m*(m + 1)
    ring_id = lambda a, b: (a % (4*m))*(m + 1) + b
    a, b = np.meshgrid(np.arange(4*m), np.arange(m), indexing='ij')
    a, b = a.ravel(), b.ravel()
    tri = [np.stack([ring_id(a, b), ring_id(a + 1, b), ring_id(a + 1, b + 1)], 1),
           np.stack([ring_id(a, b), ring_id(a + 1, b + 1), ring_id(a, b + 1)], 1)]
    # downstream rectangle: columns 0..3m (column 0 is x = 0.41), rows 0..m
    xs = ST_H + (ST_LENGTH - ST_H)*np.linspace(0.0, 1.0, 3*m + 1)
    ys = ST_H*np.linspace(0.0, 1.0, m + 1)
    rect_nodes = np.stack(np.meshgrid(xs[1:], ys, indexing='ij'), -1).reshape(-1, 2)
    right_side = [ring_id(k, m) for k in range(m)] + [ring_id(m, m)]                 # x = 0.41, y up
    def rid(col, row):
        if col == 0:
            return np.asarray(right_side)[row]
        return n_ring + (col - 1)*(m + 1) + row
    c, r = np.meshgrid(np.arange(3*m), np.arange(m), indexing='ij')
    c, r = c.ravel(), r.ravel()
    v00 = np.array([rid(i, j) for i, j in zip(c, r)])
    v10 = np.array([rid(i + 1, j) for i, j in zip(c, r)])
    v11 = np.array([rid(i + 1, j + 1) for i, j in zip(c, r)])
    v01 = np.array([rid(i, j + 1) for i, j in zip(c, r)])
    tri += [np.stack([v00, v10, v11], 1), np.stack([v00, v11, v01], 1)]
    nodes = np.vstack([ring.reshape(-1, 2), rect_nodes])
    k = np.arange(4*m)
    cyl = np.stack([ring_id(k, 0), ring_id(k + 1, 0)], 1)
    outer = np.stack([ring_id(k, m), ring_id(k + 1, m)], 1)
    on_side = lambda lo, hi: outer[(k >= lo) & (k < hi)]
    col = np.arange(3*m)
    row = np.arange(m)
    edges = {
        'cylinder': cyl,
        'inlet': on_side(2*m, 3*m),
        'walls': np.vstack([on_side(m, 2*m), on_side(3*m, 4*m),
                            np.stack([[rid(i, 0) for i in col], [rid(i + 1, 0) for i in col]], 1),
                            np.stack([[rid(i, m) for i in col], [rid(i + 1, m) for i in col]], 1)]),
        'outlet': np.stack([[rid(3*m, j) for j in row], [rid(3*m, j + 1) for j in row]], 1),
    }
    boundary = {name: np.unique(e) for name, e in edges.items()}
    mesh = Mesh(nodes, np.vstack(tri), boundary, boundary_edges=edges)
    front, rear = ring_id(2*m + m//2, 0), ring_id(m//2, 0)
    return mesh, front, rear


def _inflow(x, y):
    u = 4*ST_UMAX*y*(ST_H - y)/ST_H**2
    return np.stack([u, np.zeros_like(u)], axis=-1)


def _outflow_traction(x, y):
    # mu (grad u)^T n for the fully developed parabola: (mu du_x/dx, mu du_x/dy) = (0, mu u'(y))
    du = 4*ST_UMAX*(ST_H - 2*y)/ST_H**2
    return np.stack([np.zeros_like(du), ST_MU*du], axis=-1)


def _p2_rule(order=6):
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = (x + 1)/2, w/2
    a, b = np.meshgrid(x, x, indexing='ij')
    bary = np.stack([(1 - a)*(1 - b), a, (1 - a)*b], axis=-1).reshape(-1, 3)
    weights = (2*w[:, None]*w[None, :]*(1 - a)).ravel()         # sums to 1 (reference area 1/2 x 2)
    return bary, weights


_P2_EDGES = [(0, 1), (1, 2), (2, 0)]


def cylinder_forces(mesh, result, rho=1.0):
    """(F_x, F_y) on the cylinder from the discrete momentum residual with w = e on its dofs."""
    n = mesh.num_nodes
    edge_index = {tuple(e): n + i for i, e in enumerate(np.asarray(result.edges).tolist())}
    on_cyl = np.zeros(len(result.velocity), dtype=bool)
    on_cyl[mesh.boundary['cylinder']] = True
    for e in np.sort(mesh.boundary_edges['cylinder'], axis=1).tolist():
        on_cyl[edge_index[tuple(e)]] = True
    bary, weights = _p2_rule()
    force = np.zeros(2)
    touching = np.flatnonzero(np.isin(mesh.triangles, mesh.boundary['cylinder']).any(axis=1))
    for t in touching:
        tri = mesh.triangles[t]
        dofs = list(tri) + [edge_index[tuple(sorted((int(tri[i]), int(tri[j]))))] for i, j in _P2_EDGES]
        p = mesh.nodes[tri]
        jac = np.array([p[1] - p[0], p[2] - p[0]]).T
        area = 0.5*abs(np.linalg.det(jac))
        inv = np.linalg.inv(jac)
        gl = np.vstack([-inv.sum(axis=0), inv])                                  # (3, 2) grad lambda
        u_loc = result.velocity[dofs]                                            # (6, 2)
        w_on = on_cyl[dofs].astype(float)                                        # (6,)
        p_loc = result.pressure[tri]
        for lam, wq in zip(bary, weights):
            phi = np.array([lam[i]*(2*lam[i] - 1) for i in range(3)] + [4*lam[i]*lam[j] for i, j in _P2_EDGES])
            dphi = np.array([(4*lam[i] - 1)*gl[i] for i in range(3)]
                            + [4*(lam[i]*gl[j] + lam[j]*gl[i]) for i, j in _P2_EDGES])   # (6, 2)
            u = phi @ u_loc
            grad_u = u_loc.T @ dphi                                              # [comp, dir]
            eps_u = 0.5*(grad_u + grad_u.T)
            pressure = lam @ p_loc
            conv = grad_u @ u                                                    # (u . grad) u
            grad_w = w_on @ dphi                                                 # d/dx_k of the weight
            w = w_on @ phi
            for c in range(2):
                grad_wc = np.zeros((2, 2))
                grad_wc[c] = grad_w
                eps_w = 0.5*(grad_wc + grad_wc.T)
                residual = 2*ST_MU*np.sum(eps_u*eps_w) + rho*conv[c]*w - pressure*grad_w[c]
                force[c] -= residual*wq*area
    return force


def st_solve(m, outflow='gradient'):
    """outflow 'gradient' (registered: the gradient-form do-nothing condition) or 'symmetric'
    (zero symmetric-stress traction, galerkin's natural condition; reported for sensitivity)."""
    mesh, front, rear = st_mesh(m)
    traction = {'outlet': _outflow_traction} if outflow == 'gradient' else None
    result = solve_navier_stokes(
        mesh, mass_density=1.0, dynamic_viscosity=ST_MU,
        prescribed_velocity={'inlet': _inflow, 'walls': (0.0, 0.0), 'cylinder': (0.0, 0.0)},
        traction=traction)
    fx, fy = cylinder_forces(mesh, result)
    scale = 2/(0.2**2*2*ST_RADIUS)
    return dict(drag=scale*fx, lift=scale*fy, dp=float(result.pressure[front] - result.pressure[rear]),
                triangles=int(mesh.num_triangles), iterations=int(result.iteration_count))


# --- measured case: Si strip with 20 um Cu (Calabretta et al. 2021) ------------------------
SI = dict(E=120e9, alpha=2.5e-6, nu=0.28)
CU = dict(E=77.5e9, alpha=16.4e-6, nu=0.364)
STRIP_LENGTH, STRIP_WIDTH, T_SI, T_CU = 50e-3, 10e-3, 730e-6, 20e-6


def strip_mesh(k):
    nx, ny, n_si, n_cu = 10*k, 2*k, 2*k, k
    x = np.linspace(0.0, STRIP_LENGTH/2, nx + 1)
    y = np.linspace(0.0, STRIP_WIDTH/2, ny + 1)
    z = np.concatenate([np.linspace(0.0, T_SI, n_si + 1), T_SI + np.linspace(0.0, T_CU, n_cu + 1)[1:]])
    nodes = np.stack(np.meshgrid(x, y, z, indexing='ij'), -1).reshape(-1, 3)
    tets, cell = kuhn_tets((nx, ny, n_si + n_cu))
    regions = (cell[:, 2] >= n_si).astype(int)
    grid = np.arange(len(nodes)).reshape(nx + 1, ny + 1, len(z))
    mesh = Mesh3D(nodes, tets, regions=regions, region_names=['silicon', 'copper'],
                  tagged_faces={'surface': boundary_faces(nodes, tets)})
    return mesh, grid


def strip_solve(k, temperature_change=40.0):
    """Peak-to-valley u_z (m) on the copper top along the centre line, per kelvin."""
    linear, grid = strip_mesh(k)
    solid = QuadraticMesh3D.from_mesh(linear)
    held = {}
    for node in quadratic_closure(solid, grid[0].ravel()):
        held[(int(node), 0)] = 0.0
    for node in quadratic_closure(solid, grid[:, 0, :].ravel()):
        held[(int(node), 1)] = 0.0
    held[(int(grid[0, 0, 0]), 2)] = 0.0
    t0 = 323.15
    result = solve_thermoelasticity_3d(
        solid, temperature=np.full(linear.num_nodes, t0 + temperature_change), stress_free_temperature=t0,
        linear_expansion_coefficient={'silicon': SI['alpha'], 'copper': CU['alpha']},
        youngs_modulus={'silicon': SI['E'], 'copper': CU['E']},
        poisson_ratio={'silicon': SI['nu'], 'copper': CU['nu']}, prescribed_displacement=held)
    line = grid[:, 0, -1]
    uz = result.displacement[line, 2]
    return float(abs(uz[-1] - uz[0])/temperature_change), dict(tetrahedra=int(len(solid.tets)),
                                                                 nodes=int(solid.num_nodes))


# --- full ladders (judgement run) -----------------------------------------------------------
def _timed(fn, *args):
    start = time.perf_counter()
    value = fn(*args)
    return value, time.perf_counter() - start


def run_all(cases=('le1', 'le10', 'st', 'm')):
    out = {}
    if 'le1' in cases:
        rows = []
        for n in (4, 8, 16, 32, 64):
            (sigma, info), sec = _timed(le1_solve, n)
            rows.append(dict(n=n, sigma_xx=sigma[0], sigma_yy=sigma[1], sigma_xy=sigma[2], seconds=sec, **info))
        out['le1'] = rows
    if 'le10' in cases:
        rows = []
        for n in (2, 3, 4, 6, 8):
            (sigma, info), sec = _timed(le10_solve, n)
            rows.append(dict(n=n, sigma_yy=sigma, seconds=sec, **info))
        out['le10'] = rows
    if 'st' in cases:
        rows = []
        for m in (8, 16, 32, 64):
            res, sec = _timed(st_solve, m)
            rows.append(dict(m=m, seconds=sec, **res))
        out['st'] = rows
        res, sec = _timed(st_solve, 32, 'symmetric')
        out['st_symmetric_outflow'] = dict(m=32, seconds=sec, **res)
    if 'm' in cases:
        rows = []
        for k in (1, 2, 4):
            (slope, info), sec = _timed(strip_solve, k)
            rows.append(dict(k=k, warpage_per_kelvin=slope, seconds=sec, **info))
        out['m'] = rows
    return out


if __name__ == '__main__':
    selected = sys.argv[2:] or ('le1', 'le10', 'st', 'm')
    data = run_all(selected)
    text = json.dumps(data, indent=1)
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w') as fh:
            fh.write(text + '\n')
    print(text)
