# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Published-value benchmarks and one measured case: meshes, solves and point quantities.

NAFEMS LE1 (elliptic membrane) and LE10 (thick plate), the Schaefer-Turek 2D-1 cylinder
flow at Re = 20 and the measured warpage of a silicon strip with a 20 um copper film
(Calabretta et al., Appl. Sci. 11, 5140, 2021); then NAFEMS LE11 (thermal stress in a solid
cylinder/taper/sphere), the Schaefer-Turek 3D-1Z cylinder flow at Re = 20 and the lid-driven
cavity at Re = 1000 (Erturk, Corke and Goekcoel, Int. J. Numer. Meth. Fluids 48, 747, 2005).
Reference values, their sources, the criteria and the full ladders are in
docs/packages/galerkin/public_benchmarks.md. Only public solver outputs are used; meshes, point
recovery and the cylinder forces are built here.
``python tests/galerkin/published_benchmark_cases.py out.json [case ...]`` runs the full ladders of
the named cases (le1, le10, st, m, le11, st3, cav; the first four by default).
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
from galerkin.navier_stokes3d import solve_navier_stokes_3d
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


# --- NAFEMS LE11: solid cylinder/taper/sphere, temperature loading ---------------------------
LE11_SIGMA_ZZ_A = -105e6           # Pa, sigma_zz at A (inner bottom point on the y axis)
LE11_ALPHA = 2.3e-4                # 1/K
_C45 = np.cos(np.pi/4)


def _arc(radius, a0, a1):
    return lambda s: radius*np.stack([np.cos(a0 + s*(a1 - a0)), np.sin(a0 + s*(a1 - a0))], -1)


def _line(p, q):
    p, q = np.asarray(p, dtype=float), np.asarray(q, dtype=float)
    return lambda s: p + np.asarray(s)[..., None]*(q - p)


# (inner, outer) boundary pieces of the r-z profile, paired block by block as the quoted input deck pairs
# its element edges: inner arc 0-15-30-45 deg and the inner straight in two halves against outer arc 0-15-30
# deg (to D), D-F, F-G and G-I. r = cos 45 deg is the figure's 0.7071.
_D, _F, _G, _I = (1.4*np.cos(np.pi/6), 0.7), (1.1062, 1.045), (1.0, 1.39), (1.0, 1.79)
LE11_BLOCKS = [
    (_arc(1.0, 0.0, np.pi/12), _arc(1.4, 0.0, np.pi/12)),
    (_arc(1.0, np.pi/12, np.pi/6), _arc(1.4, np.pi/12, np.pi/6)),
    (_arc(1.0, np.pi/6, np.pi/4), _line(_D, _F)),
    (_line((_C45, _C45), (_C45, (_C45 + 1.79)/2)), _line(_F, _G)),
    (_line((_C45, (_C45 + 1.79)/2), (_C45, 1.79)), _line(_G, _I)),
]


def le11_profile(n):
    """(5n+1, 2n+1, 2) r-z points: index 0 runs along the profile from z = 0 to z = 1.79, index 1 from the
    inner to the outer boundary."""
    s = np.linspace(0.0, 1.0, n + 1)
    t = np.linspace(0.0, 1.0, 2*n + 1)
    rows = []
    for b, (inner, outer) in enumerate(LE11_BLOCKS):
        si = s if b == 0 else s[1:]
        a, o = inner(si), outer(si)                                     # (len, 2)
        rows.append(a[:, None, :] + t[None, :, None]*(o - a)[:, None, :])
    return np.concatenate(rows, axis=0)


def le11_mesh(n):
    """Quarter model, theta from the x axis (index 0, plane y = 0) to the y axis (index 3n, plane x = 0)."""
    profile = le11_profile(n)
    n_p, n_r = profile.shape[0] - 1, profile.shape[1] - 1
    n_t = 3*n
    theta = np.linspace(0.0, np.pi/2, n_t + 1)
    c, s = np.cos(theta), np.sin(theta)
    c[-1], s[0] = 0.0, 0.0
    r, z = profile[..., 0][:, :, None], profile[..., 1][:, :, None]
    nodes = np.stack(np.broadcast_arrays(r*c, r*s, z), -1).reshape(-1, 3)
    tets, _ = kuhn_tets((n_p, n_r, n_t))
    grid = np.arange(len(nodes)).reshape(n_p + 1, n_r + 1, n_t + 1)
    sets = {'y0': grid[:, :, 0].ravel(), 'x0': grid[:, :, -1].ravel(), 'bottom': grid[0].ravel(),
            'top': grid[-1].ravel()}
    mesh = Mesh3D(nodes, tets, tagged_faces={'surface': boundary_faces(nodes, tets)})
    return mesh, sets, int(grid[0, 0, -1]), int(grid[0, 0, 0])


def le11_temperature(points):
    """T in K for the published field T = sqrt(x^2 + y^2) + z in degC, stress-free at 0 degC."""
    return 273.15 + np.hypot(points[:, 0], points[:, 1]) + points[:, 2]


def _sigma_at(solid, displacement, vertex):
    """Mean over the ten-node tetrahedra at ``vertex`` of the stress (3, 3) at that vertex, thermal part
    included (the temperature rise there is sqrt(x^2 + y^2) + z)."""
    e, nu = STEEL['youngs_modulus'], STEEL['poisson_ratio']
    rise = le11_temperature(solid.nodes[[vertex]])[0] - 273.15
    thermal = e/(1 - 2*nu)*LE11_ALPHA*rise*np.eye(3)
    out = []
    for tet in solid.tets[np.any(solid.tets[:, :4] == vertex, axis=1)]:
        grad = tet10_gradient_at_vertex(solid.nodes[tet], displacement[tet], int(np.flatnonzero(tet[:4] == vertex)[0]))
        out.append(hooke(grad, e, nu) - thermal)
    return np.mean(out, axis=0), len(out)


def le11_solve(n):
    """(sigma_zz at A, sigma_zz at A') in Pa and mesh sizes."""
    linear, sets, a, a_prime = le11_mesh(n)
    solid = QuadraticMesh3D.from_mesh(linear)
    held = {}
    for name, comp in (('y0', 1), ('x0', 0), ('bottom', 2), ('top', 2)):
        for node in quadratic_closure(solid, sets[name]):
            held[(int(node), comp)] = 0.0
    result = solve_thermoelasticity_3d(
        solid, temperature=le11_temperature(solid.nodes), stress_free_temperature=273.15,
        linear_expansion_coefficient=LE11_ALPHA, prescribed_displacement=held, preconditioner='amg', **STEEL)
    sigma_a, count = _sigma_at(solid, result.displacement, a)
    sigma_a_prime, _ = _sigma_at(solid, result.displacement, a_prime)
    return (float(sigma_a[2, 2]), float(sigma_a_prime[2, 2])), dict(
        tetrahedra=int(len(solid.tets)), nodes=int(solid.num_nodes), tets_at_a=count)


# --- Schaefer-Turek 3D-1Z: steady flow past a circular cylinder in a square channel, Re = 20 ----
ST3_DRAG = (6.05, 6.25)            # c_D, lower and upper bound (Schaefer and Turek 1996, Table 7)
ST3_LIFT = (0.008, 0.010)          # c_L
ST3_DP = (0.165, 0.175)            # P(0.45, 0.20, 0.205) - P(0.55, 0.20, 0.205), Pa (rho = 1)
ST3_H, ST3_LENGTH, ST3_CENTER, ST3_RADIUS, ST3_UM, ST3_MU = 0.41, 2.5, (0.5, 0.2), 0.05, 0.45, 1e-3
ST3_UMEAN = 4*ST3_UM/9             # the characteristic velocity, 0.2 m/s


def st3_section(m):
    """2D cross-section: the O-grid of st_mesh in [0.295, 0.705] x [0, 0.41] (circle of 4m segments, m
    stretched layers), an upstream block [0, 0.295] and a downstream block [0.705, 2.5]; m even.
    Returns nodes (N, 2), triangles and the front and rear circle vertices."""
    if m % 2:
        raise ValueError("m must be even")
    cx, cy = ST3_CENTER
    x0, x1 = cx - ST3_H/2 + 0.0, cx + ST3_H/2           # 0.295, 0.705
    t = np.linspace(0.0, 1.0, m + 1)[:-1]
    sides = [np.stack([np.full(m, x1), ST3_H*t], 1), np.stack([x1 - ST3_H*t, np.full(m, ST3_H)], 1),
             np.stack([np.full(m, x0), ST3_H*(1 - t)], 1), np.stack([x0 + ST3_H*t, np.zeros(m)], 1)]
    square = np.vstack(sides)
    angle = -np.pi/4 + 2*np.pi*np.arange(4*m)/(4*m)
    circle = np.stack([cx + ST3_RADIUS*np.cos(angle), cy + ST3_RADIUS*np.sin(angle)], 1)
    s = np.linspace(0.0, 1.0, m + 1)
    g = (np.exp(2*s) - 1)/(np.exp(2.0) - 1)
    ring = circle[:, None, :] + g[None, :, None]*(square - circle)[:, None, :]
    n_ring = 4*m*(m + 1)

    def ring_id(a, b):
        return (np.asarray(a) % (4*m))*(m + 1) + b
    a, b = np.meshgrid(np.arange(4*m), np.arange(m), indexing='ij')
    a, b = a.ravel(), b.ravel()
    tri = [np.stack([ring_id(a, b), ring_id(a + 1, b), ring_id(a + 1, b + 1)], 1),
           np.stack([ring_id(a, b), ring_id(a + 1, b + 1), ring_id(a, b + 1)], 1)]
    nodes = [ring.reshape(-1, 2)]
    right = np.array([ring_id(k, m) for k in range(m + 1)])               # x = 0.705, y up
    left = np.array([ring_id(3*m - j, m) for j in range(m + 1)])          # x = 0.295, y up
    ys = ST3_H*np.linspace(0.0, 1.0, m + 1)

    def block(xa, xb, columns, shared, shared_first, offset):
        """Structured block between x = xa and xb; the shared column (index 0 or -1) reuses ring nodes."""
        xs = np.linspace(xa, xb, columns + 1)
        own_cols = range(1, columns + 1) if shared_first else range(0, columns)
        own = np.stack(np.meshgrid(xs[list(own_cols)], ys, indexing='ij'), -1).reshape(-1, 2)
        def bid(col, row):
            if (col == 0 and shared_first) or (col == columns and not shared_first):
                return shared[row]
            k = col - 1 if shared_first else col
            return offset + k*(m + 1) + row
        cells = []
        for col in range(columns):
            for row in range(m):
                v00, v10, v11, v01 = bid(col, row), bid(col + 1, row), bid(col + 1, row + 1), bid(col, row + 1)
                if row < m//2:      # diagonals away from the corners, so no triangle has three wall vertices
                    cells += [(v00, v10, v11), (v00, v11, v01)]
                else:
                    cells += [(v00, v10, v01), (v10, v11, v01)]
        return own, np.array(cells)
    up_cols = max(1, int(round(m*x0/ST3_H)))
    down_cols = int(np.ceil(m*(ST3_LENGTH - x1)/ST3_H))
    up_nodes, up_tri = block(0.0, x0, up_cols, left, False, n_ring)
    down_nodes, down_tri = block(x1, ST3_LENGTH, down_cols, right, True, n_ring + len(up_nodes))
    nodes = np.vstack([ring.reshape(-1, 2), up_nodes, down_nodes])
    tri = np.vstack(tri + [up_tri, down_tri])
    front, rear = int(ring_id(2*m + m//2, 0)), int(ring_id(m//2, 0))
    return nodes, tri, front, rear


def extrude(nodes2, tri, z, wall):
    """Prisms over the triangles between successive z levels, each split into three tetrahedra.

    The vertices of a prism are ordered by a per-layer rank (a < b < c: tetrahedra abcc', abb'c',
    aa'b'c'). Neighbouring prisms of a layer then share the diagonals of their common side faces; layers
    share only whole triangles. ``wall`` (N2,) bool marks 2D vertices on a no-slip or inflow boundary.
    In the bottom layer such vertices rank first, so the tetrahedron abcc' on the bottom wall takes the
    top copy of an interior vertex; in the top layer they rank last, so aa'b'c' takes the bottom copy of
    one. No tetrahedron then has all four vertices on the prescribed boundary (Taylor-Hood stability)."""
    n2, layers = len(nodes2), len(z) - 1
    if layers < 2:
        raise ValueError("at least two layers")
    nodes = np.concatenate([np.column_stack([nodes2, np.full(n2, zk)]) for zk in z])
    index = np.arange(n2)
    tets = []
    for k in range(layers):
        rank = index + (n2*(~wall) if k == 0 else n2*wall if k == layers - 1 else 0)
        order = np.argsort(rank[tri], axis=1, kind='stable')
        a, b, c = np.take_along_axis(tri, order, axis=1).T
        lo, hi = k*n2, (k + 1)*n2
        tets += [np.stack([a + lo, b + lo, c + lo, c + hi], 1), np.stack([a + lo, b + lo, b + hi, c + hi], 1),
                 np.stack([a + lo, a + hi, b + hi, c + hi], 1)]
    return nodes, np.vstack(tets)


def st3_mesh(m):
    """Mesh3D with face tags inlet, outlet, walls and cylinder; m uniform layers in z (m even); the
    vertices of the two pressure points."""
    nodes2, tri, front, rear = st3_section(m)
    z = np.linspace(0.0, ST3_H, m + 1)
    x, y = nodes2.T
    wall = (np.isclose(x, 0.0) | np.isclose(y, 0.0) | np.isclose(y, ST3_H)
            | np.isclose(np.hypot(x - ST3_CENTER[0], y - ST3_CENTER[1]), ST3_RADIUS, rtol=0, atol=1e-12))
    nodes, tets = extrude(nodes2, tri, z, wall)
    faces = boundary_faces(nodes, tets)
    p = nodes[faces]
    radius = np.hypot(p[..., 0] - ST3_CENTER[0], p[..., 1] - ST3_CENTER[1])
    on = {'inlet': np.all(np.isclose(p[..., 0], 0.0), axis=1),
          'outlet': np.all(np.isclose(p[..., 0], ST3_LENGTH), axis=1),
          'cylinder': np.all(np.isclose(radius, ST3_RADIUS, rtol=0, atol=1e-12), axis=1)}
    on['walls'] = ~(on['inlet'] | on['outlet'] | on['cylinder'])
    mesh = Mesh3D(nodes, tets, tagged_faces={k: faces[v] for k, v in on.items()})
    layer = (m//2)*len(nodes2)
    return mesh, front + layer, rear + layer


def _st3_inflow(points):
    y, z = points[:, 1], points[:, 2]
    u = 16*ST3_UM*y*z*(ST3_H - y)*(ST3_H - z)/ST3_H**4
    return np.stack([u, np.zeros_like(u), np.zeros_like(u)], axis=-1)


def _tet_rule(n=4):
    """Collapsed Gauss rule on the reference tetrahedron: barycentric points and weights summing to 1."""
    x, w = np.polynomial.legendre.leggauss(n)
    x, w = (x + 1)/2, w/2
    a, b, c = np.meshgrid(x, x, x, indexing='ij')
    wa, wb, wc = np.meshgrid(w, w, w, indexing='ij')
    px, py, pz = a*(1 - b)*(1 - c), b*(1 - c), c
    return (np.stack([1 - px - py - pz, px, py, pz], -1).reshape(-1, 4),
            (6*wa*wb*wc*(1 - b)*(1 - c)**2).ravel())


def cylinder_forces_3d(result, rho=1.0):
    """(F_x, F_y) on the cylinder from the discrete momentum residual with w = e_c on its P2 nodes."""
    solid = result.mesh
    on_cyl = np.zeros(solid.num_nodes, dtype=bool)
    on_cyl[np.unique(solid.tagged_faces['cylinder'])] = True
    tets = solid.tets[np.any(on_cyl[solid.tets], axis=1)]                    # (T, 10)
    bary, weights = _tet_rule()
    lam = bary.T                                                             # (4, Q)
    phi = np.vstack([lam[i]*(2*lam[i] - 1) for i in range(4)] + [4*lam[i]*lam[j] for i, j in _TET10_EDGES])  # (10, Q)
    corners = solid.nodes[tets[:, :4]]
    jac = np.swapaxes(corners[:, 1:] - corners[:, :1], 1, 2)                 # (T, 3, 3)
    inv = np.linalg.inv(jac)                                                 # rows: grad lambda_1..3
    gl = np.concatenate([-inv.sum(axis=1, keepdims=True), inv], axis=1)      # (T, 4, 3)
    volume = np.abs(np.linalg.det(jac))/6
    # d phi_k / dx at each point: (T, Q, 10, 3)
    dphi = [(4*lam[i] - 1)[None, :, None]*gl[:, None, i, :] for i in range(4)]
    dphi += [4*(lam[i][None, :, None]*gl[:, None, j, :] + lam[j][None, :, None]*gl[:, None, i, :])
             for i, j in _TET10_EDGES]
    dphi = np.stack(dphi, axis=2)
    u_loc = result.velocity[tets]                                            # (T, 10, 3)
    w_on = on_cyl[tets].astype(float)                                        # (T, 10)
    u = np.einsum('kq,tkc->tqc', phi, u_loc)
    grad_u = np.einsum('tkc,tqkd->tqcd', u_loc, dphi)                        # [comp, dir]
    eps_u = 0.5*(grad_u + np.swapaxes(grad_u, 2, 3))
    pressure = np.einsum('iq,ti->tq', lam, result.pressure[tets[:, :4]])
    conv = np.einsum('tqcd,tqd->tqc', grad_u, u)
    grad_w = np.einsum('tk,tqkd->tqd', w_on, dphi)                           # gradient of the scalar weight
    w = np.einsum('tk,kq->tq', w_on, phi)
    force = np.zeros(2)
    for c in range(2):
        eps_w = np.zeros(grad_w.shape[:2] + (3, 3))
        eps_w[:, :, c, :] += 0.5*grad_w
        eps_w[:, :, :, c] += 0.5*grad_w
        residual = (2*ST3_MU*np.einsum('tqij,tqij->tq', eps_u, eps_w) + rho*conv[:, :, c]*w
                    - pressure*grad_w[:, :, c])
        force[c] = -np.sum(residual*weights[None, :]*volume[:, None])
    return force


def st3_solve(m, solver='direct'):
    mesh, front, rear = st3_mesh(m)
    result = solve_navier_stokes_3d(
        mesh, mass_density=1.0, dynamic_viscosity=ST3_MU,
        prescribed_velocity={'inlet': _st3_inflow, 'walls': (0.0, 0.0, 0.0), 'cylinder': (0.0, 0.0, 0.0)},
        solver=solver)
    fx, fy = cylinder_forces_3d(result)
    scale = 2/(ST3_UMEAN**2*2*ST3_RADIUS*ST3_H)
    return dict(drag=scale*fx, lift=scale*fy, dp=float(result.pressure[front] - result.pressure[rear]),
                tetrahedra=int(mesh.num_tets), unknowns=int(3*result.mesh.num_nodes + mesh.num_nodes),
                iterations=int(result.iteration_count))


# --- lid-driven cavity at Re = 1000 (Erturk, Corke and Goekcoel 2005, Tables 6 and 7) ----------
# u on the vertical centre line x = 0.5 (Table 6) and v on the horizontal centre line y = 0.5 (Table 7),
# Re = 1000 columns, the tabulated points strictly inside the cavity.
CAV_U = {0.990: 0.8486, 0.980: 0.7065, 0.970: 0.5917, 0.960: 0.5102, 0.950: 0.4582, 0.940: 0.4276,
         0.930: 0.4101, 0.920: 0.3993, 0.910: 0.3913, 0.900: 0.3838, 0.500: -0.0620, 0.200: -0.3756,
         0.180: -0.3869, 0.160: -0.3854, 0.140: -0.3690, 0.120: -0.3381, 0.100: -0.2960, 0.080: -0.2472,
         0.060: -0.1951, 0.040: -0.1392, 0.020: -0.0757}
CAV_V = {0.985: -0.0973, 0.970: -0.2173, 0.955: -0.3400, 0.940: -0.4417, 0.925: -0.5052, 0.910: -0.5263,
         0.895: -0.5132, 0.880: -0.4803, 0.865: -0.4407, 0.850: -0.4028, 0.500: 0.0258, 0.150: 0.3756,
         0.135: 0.3705, 0.120: 0.3605, 0.105: 0.3460, 0.090: 0.3273, 0.075: 0.3041, 0.060: 0.2746,
         0.045: 0.2349, 0.030: 0.1792, 0.015: 0.1019}
CAV_REYNOLDS = (100.0, 400.0, 1000.0)


def _lid(x, y):
    u = np.where((x > 0.0) & (x < 1.0), 1.0, 0.0)          # the two top corners keep the wall value 0
    return np.stack([u, np.zeros_like(u)], axis=-1)


def p2_velocity_at(result, points):
    """The P2 velocity (P, 2) at points, from a triangle containing each point."""
    mesh = result.mesh
    n = mesh.num_nodes
    edge_index = {tuple(e): n + i for i, e in enumerate(np.asarray(result.edges).tolist())}
    corners = mesh.nodes[mesh.triangles]
    jac = np.stack([corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]], axis=2)   # (T, 2, 2)
    inv = np.linalg.inv(jac)
    out = []
    for p in np.asarray(points, dtype=float):
        st = np.einsum('tij,tj->ti', inv, p - corners[:, 0])
        lam = np.column_stack([1 - st.sum(axis=1), st])
        t = int(np.argmax(lam.min(axis=1)))
        if lam[t].min() < -1e-12:
            raise ValueError(f"point {p} is outside the mesh")
        tri, l = mesh.triangles[t], lam[t]
        dofs = list(tri) + [edge_index[tuple(sorted((int(tri[i]), int(tri[j]))))] for i, j in _P2_EDGES]
        phi = np.array([l[i]*(2*l[i] - 1) for i in range(3)] + [4*l[i]*l[j] for i, j in _P2_EDGES])
        out.append(phi @ result.velocity[dofs])
    return np.array(out)


def cavity_mesh(n):
    """Unit square, n x n squares split on the diagonal that points away from the nearest corner (n even),
    so no triangle has three wall vertices (rectangle_mesh puts two corner triangles on the walls, which
    the Taylor-Hood solve refuses). Tags as rectangle_mesh: left, right, bottom, top."""
    if n % 2:
        raise ValueError("n must be even")
    x = np.linspace(0.0, 1.0, n + 1)
    nodes = np.stack(np.meshgrid(x, x, indexing='ij'), -1).reshape(-1, 2)      # node (i, j) = i (n+1) + j
    nid = lambda i, j: i*(n + 1) + j
    tri = []
    for i in range(n):
        for j in range(n):
            v00, v10, v11, v01 = nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)
            if (i < n//2) == (j < n//2):
                tri += [(v00, v10, v11), (v00, v11, v01)]
            else:
                tri += [(v00, v10, v01), (v10, v11, v01)]
    k = np.arange(n)
    edges = {'left': np.stack([nid(0, k), nid(0, k + 1)], 1), 'right': np.stack([nid(n, k), nid(n, k + 1)], 1),
             'bottom': np.stack([nid(k, 0), nid(k + 1, 0)], 1), 'top': np.stack([nid(k, n), nid(k + 1, n)], 1)}
    return Mesh(nodes, np.array(tri), {t: np.unique(e) for t, e in edges.items()}, boundary_edges=edges)


def cavity_solve(n):
    """(u at the Table 6 points, v at the Table 7 points) on cavity_mesh(n), Re = 1000 reached by
    continuation from Re = 100 and 400."""
    mesh = cavity_mesh(n)
    held = {'left': (0.0, 0.0), 'right': (0.0, 0.0), 'bottom': (0.0, 0.0), 'top': _lid}
    velocity, iterations = None, []
    for reynolds in CAV_REYNOLDS:
        result = solve_navier_stokes(mesh, mass_density=1.0, dynamic_viscosity=1.0/reynolds,
                                     prescribed_velocity=held, initial_velocity=velocity)
        velocity = np.array(result.velocity)
        iterations.append(int(result.iteration_count))
    u = p2_velocity_at(result, [(0.5, y) for y in CAV_U])[:, 0]
    v = p2_velocity_at(result, [(x, 0.5) for x in CAV_V])[:, 1]
    return (u, v), dict(triangles=int(mesh.num_triangles), unknowns=int(2*len(velocity) + mesh.num_nodes),
                        iterations=iterations)


def cavity_deviation(values):
    """max |q - q_ref| over the 42 points."""
    u, v = values
    return float(max(np.max(np.abs(u - np.array(list(CAV_U.values())))),
                     np.max(np.abs(v - np.array(list(CAV_V.values()))))))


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
    if 'le11' in cases:
        rows = []
        for n in (2, 4, 8):
            ((sigma_a, sigma_a_prime), info), sec = _timed(le11_solve, n)
            rows.append(dict(n=n, sigma_zz_a=sigma_a, sigma_zz_a_prime=sigma_a_prime, seconds=sec, **info))
        out['le11'] = rows
    if 'st3' in cases:
        rows = []
        for m in (4, 6, 8):
            res, sec = _timed(st3_solve, m)
            rows.append(dict(m=m, seconds=sec, **res))
        out['st3'] = rows
    if 'cav' in cases:
        rows = []
        for n in (32, 64, 128):
            ((u, v), info), sec = _timed(cavity_solve, n)
            rows.append(dict(n=n, u=list(map(float, u)), v=list(map(float, v)),
                             deviation=cavity_deviation((u, v)), seconds=sec, **info))
        out['cav'] = rows
    return out


if __name__ == '__main__':
    selected = sys.argv[2:] or ('le1', 'le10', 'st', 'm')
    data = run_all(selected)
    text = json.dumps(data, indent=1)
    if len(sys.argv) > 1:
        with open(sys.argv[1], 'w') as fh:
            fh.write(text + '\n')
    print(text)
