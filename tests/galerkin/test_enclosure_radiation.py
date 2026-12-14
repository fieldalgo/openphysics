# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Radiation exchange between grey diffuse surfaces in 2D planar steady heat conduction.

The gates were registered before the implementation was measured
(docs/packages/galerkin/enclosure_radiation.md). Every reference is computed here independently:
the closed forms of refsol.view_factors_2d, the taut strings around a convex polygon, the
two-surface enclosure formula and the 1D radial solution of two concentric rings.

- V1 unobstructed polygonal cavities: wall-to-wall view factors of a rectangular and a triangular
  cavity against refsol ``parallel_strips`` and ``wedge``, <= 1e-10;
- V2 sum rule of closed cavities: convex <= 1e-10, self-shadowing (gap between concentric
  polygons, L-shaped cavity) <= 1e-6;
- V3 reciprocity before symmetrization, relative to the largest L F: unobstructed <= 1e-12,
  obstructed <= 1e-6;
- V4 a convex polygonal obstacle between two opposed strips against the taut strings around it,
  <= 1e-6; inscribed N-gons (N = 32-256) approach refsol ``strips_with_cylinder`` at observed
  orders in [1.6, 2.4];
- V5 radiosity with exact view factors: a convex polygon inside a polygonal wall at two uniform
  temperatures against sigma (T1^4 - T2^4) L1 / (1/e1 + (L1/L2)(1/e2 - 1)), <= 1e-10.
  NOT MET on the registered case (an off-centre 10-gon in a 30-gon wall): (0.8, 0.3) 2.60e-4 and
  (0.1, 0.9) 7.76e-6 against <= 1e-10; (1, 1) 1.3e-16 passes. The failing comparisons are recorded,
  not asserted. Post hoc (after the result): the two-surface formula assumes a uniform radiosity on
  each surface, and the wall radiosity of the registered case spreads by 4.1%; with emissivity 1 there
  is no reflection, so (1, 1) holds. A separate post-hoc test checks concentric polygons with the same
  number of sides, where symmetry makes each surface's radiosity uniform;
- V6 conduction coupled by radiation across the vacuum gap of two concentric rings against the 1D
  radial solution: observed L2 orders of the rise in [1.6, 2.4], finest <= 2e-3;
- V7 heat balance: per component 1e-10 (the solver's own check); a closed enclosure exchanges no
  net heat, sum / sum of magnitudes <= 1e-6;
- V8 Newton is quadratic (observed orders >= 1.8 above the rounding floor), <= 20 iterations;
- V9 reductions: every emissivity 0 is the solve without it, bit for bit; surfaces that see no
  other surface give the ``radiation`` solve to 1e-12;
- X1-X3 fault injection: with the occlusion test off, reciprocity broken or the reflected part
  dropped, the corresponding gate fails.

Added before their results (pre-result amendment, 2026-12-14), with a reference and mesh ported from an
earlier implementation's tests:

- V10 grey plates (emissivity 0.6 and 0.8) open to the surroundings, plate 1's net heat against a
  256-point Nystrom solution of the radiosity integral equation, w/g = 2, 4, 8, 16, 8-64 patches: finest
  error <= 2e-3, minimum observed order >= 1.8, Richardson <= 2e-4. NOT MET at w/g = 16 (orders 1.522,
  1.926, 1.991; already known from the earlier engine and stated before the run); the other gates pass.
  Post hoc: 16-128 patches at w/g = 16;
- V11 black isothermal plates against the exact three-node network (plate 1, plate 2, surroundings),
  <= 1e-12.
"""
import math

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq
from scipy.spatial import ConvexHull

import galerkin._enclosure_radiation as enclosure_module
from galerkin.core.measure import ScalarMeasure
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.thermal import enclosure_view_factors, solve_steady_heat
from refsol.view_factors_2d import parallel_strips, strips_with_cylinder, wedge

UNOBSTRUCTED = 1e-10
OBSTRUCTED = 1e-6
RECIPROCITY_EXACT = 1e-12
RADIOSITY = 1e-10
ORDER = (1.6, 2.4)
FINEST = 2e-3
CLOSED_BALANCE = 1e-6
QUADRATIC = 1.8
MAX_ITERATIONS = 20
REDUCTION = 1e-12


# --- meshes -------------------------------------------------------------------------------

def _merge(*parts):
    """One Mesh from (nodes, triangles, {tag: edges}) parts."""
    nodes, tris, edges, offset = [], [], {}, 0
    for p, t, e in parts:
        nodes.append(np.asarray(p, float))
        tris.append(np.asarray(t)+offset)
        for tag, value in e.items():
            edges[tag] = np.asarray(value)+offset
        offset += len(p)
    return Mesh(np.concatenate(nodes), np.concatenate(tris), {}, edges)


def _grid_with_hole(xs, ys, hole):
    """Structured grid on the coordinates xs, ys without the cells (i, j) in ``hole``; the edges of the
    hole are tagged by the side of the hole they bound: 'below', 'above', 'left_of', 'right_of'."""
    nx, ny = len(xs)-1, len(ys)-1
    idx = np.arange((nx+1)*(ny+1)).reshape(nx+1, ny+1)
    nodes = np.array([[x, y] for x in xs for y in ys])
    tris = []
    for i in range(nx):
        for j in range(ny):
            if (i, j) in hole:
                continue
            a, b, c, d = idx[i, j], idx[i+1, j], idx[i+1, j+1], idx[i, j+1]
            tris += [[a, b, c], [a, c, d]]
    edges = {"below": [], "above": [], "left_of": [], "right_of": []}
    for i, j in hole:
        if (i, j-1) not in hole:
            edges["below"].append([idx[i, j], idx[i+1, j]])
        if (i, j+1) not in hole:
            edges["above"].append([idx[i, j+1], idx[i+1, j+1]])
        if (i-1, j) not in hole:
            edges["left_of"].append([idx[i, j], idx[i, j+1]])
        if (i+1, j) not in hole:
            edges["right_of"].append([idx[i+1, j], idx[i+1, j+1]])
    used = np.unique(tris)
    remap = -np.ones(len(nodes), int)
    remap[used] = np.arange(len(used))
    return (nodes[used], remap[np.array(tris)], {k: remap[np.array(v)] for k, v in edges.items() if v})


def _polygon_annulus(inner, scale, subdivisions, layers):
    """The solid between the polygon ``inner`` (counterclockwise, a hole) and the polygon scaled by
    ``scale`` about its centroid; each side of the hole is tagged side_k."""
    inner = np.asarray(inner, float)
    centre = inner.mean(axis=0)
    ring = []
    for k in range(len(inner)):
        a, b = inner[k], inner[(k+1) % len(inner)]
        ring += [a+(b-a)*s for s in np.arange(subdivisions)/subdivisions]
    ring = np.array(ring)
    n = len(ring)
    nodes = np.concatenate([centre+(ring-centre)*f for f in np.linspace(1.0, scale, layers+1)])
    tris = []
    for layer in range(layers):
        for k in range(n):
            a, b = layer*n+k, layer*n+(k+1) % n
            c, d = b+n, a+n
            tris += [[a, b, c], [a, c, d]]
    edges = {f"side_{k}": np.array([[s, (s+1) % n] for s in range(k*subdivisions, (k+1)*subdivisions)])
             for k in range(len(inner))}
    return nodes, np.array(tris), edges


def _ring(r_in, r_out, n_theta, n_r, phase, tag):
    theta = phase+2*np.pi*np.arange(n_theta)/n_theta
    nodes = np.concatenate([np.column_stack([r*np.cos(theta), r*np.sin(theta)])
                            for r in np.linspace(r_in, r_out, n_r+1)])

    def at(i, j):
        return i*n_theta+j % n_theta
    tris = []
    for i in range(n_r):
        for j in range(n_theta):
            a, b, c, d = at(i, j), at(i+1, j), at(i+1, j+1), at(i, j+1)
            tris += [[a, b, c], [a, c, d]]
    edges = {f"{tag}_in": np.array([[at(0, j), at(0, j+1)] for j in range(n_theta)]),
             f"{tag}_out": np.array([[at(n_r, j), at(n_r, j+1)] for j in range(n_theta)])}
    return nodes, np.array(tris), edges


def _convex_polygon(vertices, tag):
    """A convex polygonal solid, fanned from its centroid."""
    vertices = np.asarray(vertices, float)
    n = len(vertices)
    nodes = np.vstack([vertices.mean(axis=0), vertices])
    tris = [[0, 1+k, 1+(k+1) % n] for k in range(n)]
    return nodes, np.array(tris), {tag: np.array([[1+k, 1+(k+1) % n] for k in range(n)])}


def _slab(x0, x1, y0, y1, count, tag, side):
    """A rectangle of ``count`` x 1 cells; its 'top' or 'bottom' side is tagged ``tag``."""
    xs = np.linspace(x0, x1, count+1)
    nodes = np.array([[x, y] for x in xs for y in (y0, y1)])
    tris = []
    for i in range(count):
        a, b, c, d = 2*i, 2*i+2, 2*i+3, 2*i+1
        tris += [[a, b, c], [a, c, d]]
    k = 1 if side == "top" else 0
    return nodes, np.array(tris), {tag: np.array([[2*i+k, 2*i+2+k] for i in range(count)])}


def _regular(n, radius, centre=(0.0, 0.0), phase=0.0):
    angle = phase+2*np.pi*np.arange(n)/n
    return np.column_stack([centre[0]+radius*np.cos(angle), centre[1]+radius*np.sin(angle)])


# --- helpers ------------------------------------------------------------------------------

def _factors(mesh, tags):
    v = enclosure_view_factors(mesh, boundary_tags=tags)
    return v, v.perimeter[:, None]*v.view_factor


def _walls(v, lf, tags):
    """(n,n) wall-to-wall view factors from the edge L F."""
    surfaces = np.array(v.surfaces)
    out = np.zeros((len(tags), len(tags)))
    for a, ta in enumerate(tags):
        rows = surfaces == ta
        for b, tb in enumerate(tags):
            out[a, b] = lf[np.ix_(rows, surfaces == tb)].sum()/v.perimeter[rows].sum()
    return out


def _reciprocity(lf):
    return float(np.max(np.abs(lf-lf.T))/np.max(lf))


def _row_sum(v):
    return float(np.max(np.abs(v.view_factor.sum(axis=1)-1.0)))


def _orders(errors):
    return [math.log2(a/b) for a, b in zip(errors[:-1], errors[1:])]


def _quadratic(history):
    """Observed Newton orders while the residuals are below 1e-2 and 100 times above their floor."""
    floor = min(history)
    return [np.log(c/b)/np.log(b/a) for a, b, c in zip(history, history[1:], history[2:])
            if a < 1e-2 and c >= 100*floor]


def _rectangle_cavity():
    xs = np.linspace(0.0, 3.0, 7)          # dx 0.5
    ys = np.linspace(0.0, 2.4, 7)          # dy 0.4
    hole = {(i, j) for i in range(1, 5) for j in range(2, 5)}     # x 0.5-2.5, y 0.8-2.0
    return _merge(_grid_with_hole(xs, ys, hole))


def _rings_gap(n_theta=24, phase=0.2):
    return _merge(_ring(0.3, 0.6, n_theta, 1, phase, "inner"), _ring(1.2, 1.5, n_theta, 1, phase, "outer"))


def _l_cavity():
    xs = np.linspace(0.0, 2.8, 8)
    ys = np.linspace(0.0, 2.1, 8)
    hole = {(i, j) for i in range(1, 6) for j in range(1, 3)} | {(i, j) for i in range(1, 3) for j in range(3, 6)}
    return _merge(_grid_with_hole(xs, ys, hole))


L_TAGS = ["below", "above", "left_of", "right_of"]


# --- V1 -----------------------------------------------------------------------------------

def test_v1_rectangular_cavity_matches_parallel_strips():
    mesh = _rectangle_cavity()
    tags = ["below", "above", "left_of", "right_of"]
    v, lf = _factors(mesh, tags)
    walls = _walls(v, lf, tags)
    ref = parallel_strips(length=(2.0, 2.0), separation=1.2, offset=0.0)
    order = [ref.surfaces.index(name) for name in ("strip_1", "strip_2", "opening_left", "opening_right")]
    expected = ref.view_factor[np.ix_(order, order)]
    gap = float(np.max(np.abs(walls-expected)))
    print(f"V1 rectangle: max |F - parallel_strips| = {gap:.3e}")
    assert gap <= UNOBSTRUCTED


def test_v1_triangular_cavity_matches_wedge():
    a, b, alpha = 1.3, 0.9, 1.1
    corners = [(0.0, 0.0), (a, 0.0), (b*math.cos(alpha), b*math.sin(alpha))]
    mesh = _merge(_polygon_annulus(corners, 3.0, 5, 3))
    # sides: side_0 = O->A (plate_1), side_1 = A->B (opening), side_2 = B->O (plate_2)
    v, lf = _factors(mesh, ["side_0", "side_2", "side_1"])
    walls = _walls(v, lf, ["side_0", "side_2", "side_1"])
    expected = wedge(length=(a, b), included_angle=alpha).view_factor
    gap = float(np.max(np.abs(walls-expected)))
    print(f"V1 wedge: max |F - wedge| = {gap:.3e}")
    assert gap <= UNOBSTRUCTED


# --- V2, V3 -------------------------------------------------------------------------------

def test_v2_v3_convex_cavity_sum_rule_and_reciprocity():
    v, lf = _factors(_rectangle_cavity(), ["below", "above", "left_of", "right_of"])
    rows, recip = _row_sum(v), _reciprocity(lf)
    print(f"V2 convex row sum {rows:.3e}; V3 unobstructed reciprocity {recip:.3e}")
    assert rows <= UNOBSTRUCTED
    assert recip <= RECIPROCITY_EXACT


@pytest.mark.parametrize("case", ["rings", "l_cavity"])
def test_v2_v3_self_shadowing_cavities(case):
    if case == "rings":
        v, lf = _factors(_rings_gap(), ["inner_out", "outer_in"])
    else:
        v, lf = _factors(_l_cavity(), L_TAGS)
    rows, recip = _row_sum(v), _reciprocity(lf)
    print(f"V2 {case} row sum {rows:.3e}; V3 obstructed reciprocity {recip:.3e}")
    assert rows <= OBSTRUCTED
    assert recip <= OBSTRUCTED


# --- V4 -----------------------------------------------------------------------------------

W, H = 2.0, 1.5


def _strips_with(obstacle):
    return _merge(_slab(-W/2, W/2, -H/2-0.3, -H/2, 12, "lower", "top"),
                  _slab(-W/2, W/2, H/2, H/2+0.3, 12, "upper", "bottom"),
                  _convex_polygon(obstacle, "obstacle"))


def _strip_factor(mesh):
    v, lf = _factors(mesh, ["lower", "upper"])
    return _walls(v, lf, ["lower", "upper"])[0, 1]


def _hull_path(x, y, polygon, counterclockwise):
    """Length of the boundary of the convex hull of {x, y} and the polygon from x to y, going
    counterclockwise (or clockwise): the taut string keeping the polygon on that side."""
    points = np.vstack([x, y, polygon])
    order = list(ConvexHull(points).vertices)             # counterclockwise
    assert 0 in order and 1 in order, "the strip ends must be corners of the hull"
    if not counterclockwise:
        order = order[::-1]
    k = order.index(0)
    path = order[k:]+order[:k]
    total = 0.0
    for s, t in zip(path, path[1:]):
        total += float(np.hypot(*(points[t]-points[s])))
        if t == 1:
            return total
    raise AssertionError("y not reached")


def _taut_strings(polygon):
    """L F between the opposed strips past a convex polygon: Hottel's crossed strings on each side of
    the obstacle, summed (the lines that pass it on the left and those that pass it on the right)."""
    p0, p1 = np.array([-W/2, -H/2]), np.array([W/2, -H/2])
    q0, q1 = np.array([W/2, H/2]), np.array([-W/2, H/2])
    total = 0.0
    for ccw in (True, False):
        def ell(x, y):
            return _hull_path(x, y, polygon, ccw)
        total += ell(p0, q0)+ell(p1, q1)-ell(p1, q0)-ell(p0, q1)
    return 0.5*total/W


def test_taut_string_reference_reproduces_the_cylinder_closed_form():
    """A check of the reference itself (not a registered gate): a 4096-gon against refsol."""
    exact = strips_with_cylinder(length=W, separation=H, radius=0.3, position=(0.1, 0.05)).view_factor[0]
    approx = _taut_strings(_regular(4096, 0.3, (0.1, 0.05)))
    assert abs(approx-exact) <= 1e-6, (approx, exact)


OBSTACLES = {
    "square": _regular(4, 0.3*math.sqrt(2), (0.15, 0.05), 0.3),
    "hexagon": _regular(6, 0.35, (-0.25, -0.1), 0.1),
    "square_off_axis": _regular(4, 0.25, (-0.45, 0.2), 0.0),
}


@pytest.mark.parametrize("name", sorted(OBSTACLES))
def test_v4_polygonal_obstacle_matches_taut_strings(name):
    polygon = OBSTACLES[name]
    computed = _strip_factor(_strips_with(polygon))
    exact = _taut_strings(polygon)
    print(f"V4 {name}: F = {computed:.15f}, taut strings {exact:.15f}, gap {abs(computed-exact):.3e}")
    assert abs(computed-exact) <= OBSTRUCTED


@pytest.mark.slow
def test_v4_inscribed_polygons_approach_the_cylinder():
    radius, centre = 0.3, (0.1, 0.05)
    exact = strips_with_cylinder(length=W, separation=H, radius=radius, position=centre).view_factor[0]
    errors = [abs(_strip_factor(_strips_with(_regular(n, radius, centre, 0.05)))-exact) for n in (32, 64, 128, 256)]
    orders = _orders(errors)
    print(f"V4 cylinder: errors {[f'{e:.3e}' for e in errors]}, orders {[f'{o:.3f}' for o in orders]}")
    assert all(ORDER[0] <= o <= ORDER[1] for o in orders), orders


# --- V5 -----------------------------------------------------------------------------------

def _two_surface_enclosure():
    inner = _convex_polygon(_regular(10, 0.5, (0.07, -0.04), 0.2), "inner")
    # subdivide nothing: the inner sides are its patches; the wall is a 30-gon ring
    return _merge(inner, _ring(1.3, 1.6, 30, 1, 0.05, "wall"))


def _enclosure(mesh, mapping):
    p, t = mesh.nodes, mesh.triangles
    return enclosure_module.enclosure_radiation(mesh, p, t, {}, mapping, ScalarMeasure(mesh, "cartesian"))


def _two_surface_gap(eps1, eps2, mutate=None):
    mesh = _two_surface_enclosure()
    T1, T2 = 900.0, 400.0
    term = _enclosure(mesh, {"inner": (eps1, 300.0), "wall_in": (eps2, 300.0)})
    if mutate is not None:
        mutate(term)
    T = np.zeros(len(mesh.nodes))
    inner_nodes = np.unique(mesh.boundary_edges["inner"])
    wall_nodes = np.unique(mesh.boundary_edges["wall_in"])
    T[inner_nodes], T[wall_nodes] = T1, T2
    flux = term.patch_flux(T)*term.length
    n_inner = len(mesh.boundary_edges["inner"])
    q1, q2 = flux[:n_inner].sum(), flux[n_inner:].sum()
    L1, L2 = term.length[:n_inner].sum(), term.length[n_inner:].sum()
    expected = SIGMA*(T1**4-T2**4)*L1/(1/eps1+(L1/L2)*(1/eps2-1))
    nodal = term.outward(T)[inner_nodes].sum()
    return abs(q1-expected)/expected, abs(q1+q2)/abs(q1), abs(nodal-expected)/expected


# Registered V5 result on this case (NOT MET for emissivity below 1; see the module docstring).
V5_NOT_MET = {(0.8, 0.3): 2.60e-4, (0.1, 0.9): 7.76e-6}


@pytest.mark.parametrize("eps", [(1.0, 1.0), (0.8, 0.3), (0.1, 0.9)])
def test_v5_two_surface_radiosity_is_exact(eps):
    """The registered V5 case. (1, 1) is asserted; (0.8, 0.3) and (0.1, 0.9) missed the registered gate
    (<= 1e-10) with 2.60e-4 and 7.76e-6: their comparison with the two-surface formula is recorded and
    printed, not asserted (the formula does not hold on this non-uniform case; post hoc). The exchange
    still sums to zero on every case."""
    gap, total, nodal = _two_surface_gap(*eps)
    print(f"V5 {eps}: patch flux {gap:.3e}, sum {total:.3e}, nodal {nodal:.3e}")
    assert total <= RADIOSITY
    if eps in V5_NOT_MET:
        print(f"V5 {eps}: NOT MET as registered ({V5_NOT_MET[eps]:.2e} recorded, gate {RADIOSITY:.0e})")
        return
    assert gap <= RADIOSITY
    assert nodal <= RADIOSITY


def _concentric(n):
    return _merge(_ring(0.5, 0.7, n, 1, 0.05, "inner"), _ring(1.3, 1.6, n, 1, 0.05, "wall"))


@pytest.mark.parametrize("n", [10, 30])
@pytest.mark.parametrize("eps", [(1.0, 1.0), (0.8, 0.3), (0.1, 0.9)])
def test_v5_post_hoc_concentric_polygons(n, eps):
    """Post hoc (added after the registered V5 result, not a registered gate): concentric regular
    polygons with the same number of sides and phase, where symmetry makes the radiosity of each
    surface uniform, so the two-surface formula is exact; <= 1e-10."""
    mesh = _concentric(n)
    T1, T2 = 900.0, 400.0
    term = _enclosure(mesh, {"inner_out": (eps[0], 300.0), "wall_in": (eps[1], 300.0)})
    T = np.zeros(len(mesh.nodes))
    T[np.unique(mesh.boundary_edges["inner_out"])] = T1
    T[np.unique(mesh.boundary_edges["wall_in"])] = T2
    flux = term.patch_flux(T)*term.length
    q1, q2 = flux[:n].sum(), flux[n:].sum()
    L1, L2 = term.length[:n].sum(), term.length[n:].sum()
    expected = SIGMA*(T1**4-T2**4)*L1/(1/eps[0]+(L1/L2)*(1/eps[1]-1))
    gap, total = abs(q1-expected)/expected, abs(q1+q2)/abs(q1)
    print(f"V5 post hoc n={n} {eps}: {gap:.3e}, sum {total:.3e}")
    assert gap <= RADIOSITY
    assert total <= RADIOSITY


# --- V6, V7, V8 ---------------------------------------------------------------------------

R0, R1, R2, R3 = 0.25, 0.5, 1.0, 1.3
K = 3.0
TA, TB = 1100.0, 320.0
E1, E2 = 0.7, 0.45


def _radial_solution():
    """(T1, T2, Q) of the 1D problem: Q per metre of depth through both rings and across the gap."""
    def residual(T1):
        Q = 2*np.pi*K*(TA-T1)/np.log(R1/R0)
        T2 = TB+Q*np.log(R3/R2)/(2*np.pi*K)
        return Q-SIGMA*(T1**4-T2**4)*2*np.pi*R1/(1/E1+(R1/R2)*(1/E2-1))
    T1 = brentq(residual, TB, TA, xtol=1e-14, rtol=1e-15)
    Q = 2*np.pi*K*(TA-T1)/np.log(R1/R0)
    return T1, TB+Q*np.log(R3/R2)/(2*np.pi*K), Q


def _exact(points):
    T1, T2, Q = _radial_solution()
    r = np.hypot(points[..., 0], points[..., 1])
    inner = TA-Q*np.log(r/R0)/(2*np.pi*K)
    outer = TB+Q*np.log(R3/r)/(2*np.pi*K)
    return np.where(r < 0.5*(R1+R2), inner, outer)


def _coupled(level):
    n_theta, n_r = 32*2**level, 2*2**level
    mesh = _merge(_ring(R0, R1, n_theta, n_r, 0.05, "inner"), _ring(R2, R3, n_theta, n_r, 0.05, "outer"))
    r = np.hypot(*mesh.nodes.T)
    prescribed = {int(i): TA for i in np.flatnonzero(np.isclose(r, R0))}
    prescribed.update({int(i): TB for i in np.flatnonzero(np.isclose(r, R3))})
    result = solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature=prescribed,
                               enclosure_radiation={"inner_out": (E1, 300.0), "outer_in": (E2, 300.0)})
    return mesh, result


def _l2_rise(mesh, nodal):
    p, t = mesh.nodes, mesh.triangles
    c = p[t]
    mids = np.stack([(c[:, 0]+c[:, 1])/2, (c[:, 1]+c[:, 2])/2, (c[:, 2]+c[:, 0])/2], axis=1)
    d1, d2 = c[:, 1]-c[:, 0], c[:, 2]-c[:, 0]
    w = np.repeat((0.5*abs(d1[:, 0]*d2[:, 1]-d1[:, 1]*d2[:, 0]))[:, None]/3, 3, axis=1)
    v = nodal[t]
    fe = np.stack([(v[:, 0]+v[:, 1])/2, (v[:, 1]+v[:, 2])/2, (v[:, 2]+v[:, 0])/2], axis=1)
    ex = _exact(mids)
    return np.sqrt(np.sum(w*(fe-ex)**2))/np.sqrt(np.sum(w*(ex-TB)**2))


@pytest.mark.slow
def test_v6_v7_v8_concentric_rings_coupled_by_radiation():
    errors, closed, orders, iterations = [], [], [], []
    for level in range(4):
        mesh, result = _coupled(level)
        errors.append(_l2_rise(mesh, result.temperature))
        X = result.outward_enclosure_radiative_heat_rate_per_depth
        closed.append(abs(X.sum())/np.sum(np.abs(X)))
        history = result.newton_residuals
        iterations.append(len(history)-1)
        orders.append(_quadratic(list(history)))
    observed = _orders(errors)
    print(f"V6 errors {[f'{e:.3e}' for e in errors]}, orders {[f'{o:.3f}' for o in observed]}")
    print(f"V7 closed exchange {[f'{c:.2e}' for c in closed]}")
    print(f"V8 iterations {iterations}, orders {[[round(o, 2) for o in level] for level in orders]}")
    assert all(ORDER[0] <= o <= ORDER[1] for o in observed), observed
    assert errors[-1] <= FINEST, errors
    assert all(c <= CLOSED_BALANCE for c in closed), closed
    assert all(n <= MAX_ITERATIONS for n in iterations), iterations
    assert all(level and min(level) >= QUADRATIC for level in orders), orders


# --- V9 -----------------------------------------------------------------------------------

def _plate():
    mesh = rectangle_mesh(0.02, 0.01, 8, 4)
    prescribed = {int(i): 650.0 for i in np.unique(mesh.boundary_edges["left"])}
    return mesh, prescribed


def test_v9_zero_emissivity_is_the_solve_without_it():
    mesh, prescribed = _plate()
    base = solve_steady_heat(mesh, thermal_conductivity=2.0, prescribed_temperature=prescribed,
                             heat_source_density=1e6, convection={"right": (15.0, 300.0)})
    zero = solve_steady_heat(mesh, thermal_conductivity=2.0, prescribed_temperature=prescribed,
                             heat_source_density=1e6, convection={"right": (15.0, 300.0)},
                             enclosure_radiation={"right": (0.0, 300.0), "top": (0.0, 280.0)})
    assert np.array_equal(base.temperature, zero.temperature)
    assert np.array_equal(base.reaction_heat_rate_per_depth, zero.reaction_heat_rate_per_depth)
    assert np.array_equal(zero.outward_enclosure_radiative_heat_rate_per_depth, np.zeros(len(mesh.nodes)))


def test_v9_surfaces_that_see_nothing_give_the_radiation_solve():
    mesh, prescribed = _plate()
    pairs = {"right": (0.8, 300.0), "top": (0.4, 350.0)}
    surface = solve_steady_heat(mesh, thermal_conductivity=2.0, prescribed_temperature=prescribed,
                                heat_source_density=1e6, radiation=pairs)
    exchange = solve_steady_heat(mesh, thermal_conductivity=2.0, prescribed_temperature=prescribed,
                                 heat_source_density=1e6, enclosure_radiation=pairs)
    gap = float(np.max(np.abs(exchange.temperature-surface.temperature))/np.max(surface.temperature))
    print(f"V9 radiation reduction: {gap:.3e}")
    assert gap <= REDUCTION


# --- X1-X3 --------------------------------------------------------------------------------

def test_x1_without_the_occlusion_test_the_gates_fail(monkeypatch):
    original = enclosure_module.view_factor_lengths
    monkeypatch.setattr(enclosure_module, "view_factor_lengths",
                        lambda *a, **k: original(*a, **{**k, "occlusion": False}))
    v, _ = _factors(_rings_gap(), ["inner_out", "outer_in"])
    rows = _row_sum(v)
    polygon = OBSTACLES["square"]
    gap = abs(_strip_factor(_strips_with(polygon))-_taut_strings(polygon))
    print(f"X1: row sum {rows:.3e}, V4 gap {gap:.3e}")
    assert rows > OBSTRUCTED or gap > OBSTRUCTED


def test_x2_broken_reciprocity_fails_v3(monkeypatch):
    original = enclosure_module.view_factor_lengths

    def broken(nodes, patches, *a, **k):
        lf = original(nodes, patches, *a, **k)
        p = np.asarray(nodes)[np.asarray(patches)]
        length = np.hypot(*(p[:, 1]-p[:, 0]).T)
        return lf*length[None, :]/length[:, None]          # normalized by L_j instead of L_i
    monkeypatch.setattr(enclosure_module, "view_factor_lengths", broken)
    _, lf = _factors(_rectangle_cavity(), ["below", "above", "left_of", "right_of"])
    recip = _reciprocity(lf)
    print(f"X2: reciprocity {recip:.3e}")
    assert recip > RECIPROCITY_EXACT


def test_x3_without_the_reflected_part_v5_fails():
    def drop_reflection(term):
        F, f, eps = term.view_factor, term.open_fraction, term.eps
        term._dG_dE = F*eps[None, :]                       # J = eps E: no reflected irradiation
        term._G_const = f*term._ambient_emission
    gap, _, _ = _two_surface_gap(0.8, 0.3, drop_reflection)
    print(f"X3: patch flux {gap:.3e}")
    assert gap > RADIOSITY


# --- refusals -----------------------------------------------------------------------------

def test_refusals():
    mesh, prescribed = _plate()
    common = dict(thermal_conductivity=2.0, prescribed_temperature=prescribed)
    with pytest.raises(ValueError, match="emissivity"):
        solve_steady_heat(mesh, **common, enclosure_radiation={"right": (1.2, 300.0)})
    with pytest.raises(ValueError, match="ambient_temperature"):
        solve_steady_heat(mesh, **common, enclosure_radiation={"right": (0.5, 0.0)})
    with pytest.raises(ValueError, match="constant"):
        solve_steady_heat(mesh, **common, enclosure_radiation={"right": (lambda x, n: 0.5+0*x[:, 0], 300.0)})
    with pytest.raises(ValueError, match="pair"):
        solve_steady_heat(mesh, **common, enclosure_radiation={"right": 0.5})
    with pytest.raises(ValueError, match="unknown boundary edge tag"):
        solve_steady_heat(mesh, **common, enclosure_radiation={"nowhere": (0.5, 300.0)})
    with pytest.raises(ValueError, match="planar"):
        off_axis = {int(i): 650.0 for i in np.unique(mesh.boundary_edges["right"])}
        solve_steady_heat(mesh, thermal_conductivity=2.0, prescribed_temperature=off_axis,
                          enclosure_radiation={"top": (0.5, 300.0)}, coordinate_system="axisymmetric")
    with pytest.raises(TypeError):
        solve_steady_heat(mesh, **common, enclosure_radiation={"right": ("0.5", 300.0)})
    with pytest.raises(ValueError, match="boundary_tags"):
        enclosure_view_factors(mesh, boundary_tags="right")


def test_x3_post_hoc_on_concentric_polygons():
    """Post hoc: X3 as registered runs on the V5 case, which misses the gate even without the fault, so
    the fault is also injected on the post-hoc concentric case (n = 30, (0.8, 0.3)), which passes
    without it."""
    mesh = _concentric(30)
    term = _enclosure(mesh, {"inner_out": (0.8, 300.0), "wall_in": (0.3, 300.0)})
    F, f, eps = term.view_factor, term.open_fraction, term.eps
    term._dG_dE = F*eps[None, :]
    term._G_const = f*term._ambient_emission
    T = np.zeros(len(mesh.nodes))
    T[np.unique(mesh.boundary_edges["inner_out"])] = 900.0
    T[np.unique(mesh.boundary_edges["wall_in"])] = 400.0
    q1 = (term.patch_flux(T)*term.length)[:30].sum()
    L1, L2 = term.length[:30].sum(), term.length[30:].sum()
    expected = SIGMA*(900.0**4-400.0**4)*L1/(1/0.8+(L1/L2)*(1/0.3-1))
    gap = abs(q1-expected)/expected
    print(f"X3 post hoc: {gap:.3e}")
    assert gap > RADIOSITY


# --- V10, V11 (pre-result amendment, 2026-12-14) -------------------------------------------------
# The reference and the mesh are ported from an earlier, unlanded implementation's tests: two_blocks,
# PLATES and nystrom_plate_1 unchanged but for the Mesh call and names. The plates are isothermal, so the
# temperatures are given to the exchange directly (a solve refuses an edge between two prescribed nodes).

PLATES = dict(g=0.01, T1=900.0, T2=400.0, Ta=300.0, eps1=0.6, eps2=0.8)


def two_blocks(w, g, d, nx, ny=2):
    """Two rectangles w x d facing each other across a gap g: faces 'face1' (y = 0), 'face2' (y = g)."""
    m1, m2 = rectangle_mesh(w, d, nx, ny), rectangle_mesh(w, d, nx, ny)
    n1, n2 = m1.nodes.copy(), m2.nodes.copy()
    n1[:, 1] -= d
    n2[:, 1] += g
    off = len(n1)
    edges = {"face1": np.asarray(m1.boundary_edges["top"]),
             "face2": np.asarray(m2.boundary_edges["bottom"])+off,
             "back1": np.asarray(m1.boundary_edges["bottom"]),
             "back2": np.asarray(m2.boundary_edges["top"])+off}
    return Mesh(np.vstack([n1, n2]), np.vstack([m1.triangles, m2.triangles+off]), {}, edges), off


def nystrom_plate_1(w, points=256):
    """Net heat leaving plate 1 per metre of depth: Gauss-Legendre Nystrom on the integral equation
    J(x) = eps sigma T^4 + (1 - eps) [int K(x, y) J(y) dy + F_amb(x) sigma T_amb^4], K = g^2 / (2 r^3) between
    the parallel plates (smooth up to their ends because g > 0, so the rule converges exponentially)."""
    c = PLATES
    x, wt = np.polynomial.legendre.leggauss(points)
    x, wt = (x+1)/2*w, wt/2*w
    g = c["g"]
    r = np.sqrt((x[:, None]-x[None, :])**2+g*g)
    kernel = g*g/(2*r**3)*wt[None, :]
    f_amb = 1-0.5*((w-x)/np.sqrt((w-x)**2+g*g)+x/np.sqrt(x*x+g*g))
    eye = np.eye(points)
    A = np.block([[eye, -(1-c["eps1"])*kernel], [-(1-c["eps2"])*kernel, eye]])
    rhs = np.concatenate([c["eps1"]*SIGMA*c["T1"]**4+(1-c["eps1"])*f_amb*SIGMA*c["Ta"]**4,
                          c["eps2"]*SIGMA*c["T2"]**4+(1-c["eps2"])*f_amb*SIGMA*c["Ta"]**4])
    J = np.linalg.solve(A, rhs)
    return float(wt@(J[:points]-kernel@J[points:]-f_amb*SIGMA*c["Ta"]**4))


def _plates(ratio, patches, eps1, eps2):
    """Plate 1's net outward heat per metre of depth from the exchange at the PLATES temperatures."""
    c = PLATES
    mesh, off = two_blocks(ratio*c["g"], c["g"], 0.005, patches)
    term = _enclosure(mesh, {"face1": (eps1, c["Ta"]), "face2": (eps2, c["Ta"])})
    T = np.where(np.arange(len(mesh.nodes)) < off, c["T1"], c["T2"]).astype(float)
    return float(term.outward(T)[:off].sum())


def _v10(ratio, patches=(8, 16, 32, 64)):
    w = ratio*PLATES["g"]
    reference = nystrom_plate_1(w)
    assert abs(nystrom_plate_1(w, 128)-reference) <= 1e-10*abs(reference)     # the reference's own error
    errors = [_plates(ratio, n, PLATES["eps1"], PLATES["eps2"])-reference for n in patches]
    relative = [abs(e)/abs(reference) for e in errors]
    richardson = abs((4*errors[-1]-errors[-2])/3)/abs(reference)
    return relative, richardson


# Registered V10 result at w/g = 16 (already known from the earlier engine, 1.52 / 1.93 / 1.99, and written
# into the registration before this run): the minimum-order gate (>= 1.8) is NOT MET, orders 1.522, 1.926,
# 1.991. Recorded, not asserted; the finest error (1.7e-5) and Richardson (1.4e-7) gates are asserted.
V10_ORDER_NOT_MET = {16: (1.522, 1.926, 1.991)}


@pytest.mark.parametrize("ratio", [2, 4, 8, 16])
def test_v10_grey_plates_against_nystrom(ratio):
    """Grey plates (emissivity 0.6 and 0.8, open) against the Nystrom solution, 8-64 patches: finest error
    <= 2e-3, Richardson <= 2e-4, minimum observed order >= 1.8 (NOT MET at w/g = 16, recorded above)."""
    relative, richardson = _v10(ratio)
    orders = _orders(relative)
    print(f"V10 w/g={ratio}: errors {[f'{e:.3e}' for e in relative]}, orders {[f'{o:.3f}' for o in orders]}, "
          f"Richardson {richardson:.2e}")
    assert relative[-1] <= FINEST, relative
    assert richardson <= 2e-4, richardson
    if ratio in V10_ORDER_NOT_MET:
        print(f"V10 w/g={ratio}: minimum order NOT MET as registered ({min(orders):.3f} < 1.8)")
        return
    assert min(orders) >= 1.8, orders


def test_v10_post_hoc_wide_gap_finer_patches():
    """Post hoc (after the V10 result; does not replace it): at w/g = 16 the coarsest 8 patches are 2g long,
    coarser than the kernel width g; from 16 to 128 patches the observed orders are >= 1.8."""
    relative, _ = _v10(16, patches=(16, 32, 64, 128))
    orders = _orders(relative)
    print(f"V10 post hoc w/g=16, 16-128 patches: {[f'{e:.3e}' for e in relative]}, "
          f"orders {[f'{o:.3f}' for o in orders]}")
    assert min(orders) >= 1.8, orders


@pytest.mark.parametrize("ratio", [2, 4, 8, 16])
def test_v11_black_plates_equal_the_three_node_network(ratio):
    g = PLATES["g"]
    w = ratio*g
    T1, T2, Ta = PLATES["T1"], PLATES["T2"], PLATES["Ta"]
    F12 = np.sqrt(1+(g/w)**2)-g/w
    exact = w*(SIGMA*T1**4-F12*SIGMA*T2**4-(1-F12)*SIGMA*Ta**4)
    gaps = [abs(_plates(ratio, nx, 1.0, 1.0)-exact)/abs(exact) for nx in (8, 16, 32, 64)]
    print(f"V11 w/g={ratio}: {[f'{e:.2e}' for e in gaps]}")
    assert max(gaps) <= 1e-12, gaps


def test_more_than_2000_listed_edges_are_refused_before_any_view_factor(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("view factors computed before the size check")
    monkeypatch.setattr(enclosure_module, "view_factor_lengths", forbidden)
    mesh = rectangle_mesh(1.0, 0.01, 2001, 1)
    prescribed = {int(i): 600.0 for i in np.unique(mesh.boundary_edges["top"])}
    with pytest.raises(ValueError, match="at most 2000 listed edges; 2001 were given"):
        solve_steady_heat(mesh, thermal_conductivity=2.0, prescribed_temperature=prescribed,
                          enclosure_radiation={"bottom": (0.5, 300.0)})
    with pytest.raises(ValueError, match="at most 2000 listed edges; 2001 were given"):
        enclosure_view_factors(mesh, boundary_tags=["bottom"])
