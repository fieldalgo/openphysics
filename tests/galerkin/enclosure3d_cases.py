# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and closed-form references of the 3D enclosure radiation tests (no galerkin solver calls here)."""
import math

import numpy as np
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

from galerkin.mesh3d import Mesh3D


# --- surfaces --------------------------------------------------------------------------------

def icosphere(level):
    """(V,3) unit vectors and (F,3) outward-wound triangles of the icosahedron split ``level`` times."""
    t = (1+5**0.5)/2
    v = np.array([[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t],
                  [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]], dtype=float)
    f = np.array([[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2],
                  [10, 7, 6], [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5],
                  [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1]])
    v /= np.linalg.norm(v, axis=1)[:, None]
    for _ in range(level):
        cache, vertices = {}, list(v)

        def middle(a, b):
            key = (min(a, b), max(a, b))
            if key not in cache:
                p = (vertices[a]+vertices[b])/2
                vertices.append(p/np.linalg.norm(p))
                cache[key] = len(vertices)-1
            return cache[key]
        faces = []
        for a, b, c in f:
            ab, bc, ca = middle(a, b), middle(b, c), middle(c, a)
            faces += [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
        v, f = np.array(vertices), np.array(faces)
    return v, f


def _prisms(v, f, radii, offset):
    """Tetrahedra of the prisms between consecutive radii, three per prism by the global-index rule
    (the quadrilateral diagonals depend on the two shared nodes only, so the mesh is conforming)."""
    nv = len(v)
    nodes = np.concatenate([r*v for r in radii])
    tets = []
    for layer in range(len(radii)-1):
        for triangle in f:
            a, b, c = sorted(int(i) for i in triangle)
            A, B, C = a+layer*nv, b+layer*nv, c+layer*nv
            tets += [[A, B, C, A+nv], [B, C, A+nv, B+nv], [C, A+nv, B+nv, C+nv]]
    return nodes, np.array(tets)+offset


def two_shells(level, radii=(0.25, 0.5, 1.0, 1.3), layers=None):
    """Two concentric spherical shells radii[0]-radii[1] and radii[2]-radii[3] (icosphere ``level``,
    ``layers`` prism layers each, default 2**level) with the face tags 'inner_in', 'inner_out' (the inner
    shell's surfaces), 'outer_in', 'outer_out', each wound out of the solid."""
    v, f = icosphere(level)
    layers = 2**level if layers is None else layers
    r0, r1, r2, r3 = radii
    n1, t1 = _prisms(v, f, np.linspace(r0, r1, layers+1), 0)
    n2, t2 = _prisms(v, f, np.linspace(r2, r3, layers+1), len(n1))
    nv = len(v)
    tags = {"inner_in": f[:, ::-1], "inner_out": f+layers*nv, "outer_in": f[:, ::-1]+len(n1),
            "outer_out": f+len(n1)+layers*nv}
    return Mesh3D(np.vstack([n1, n2]), np.vstack([t1, t2]), tagged_faces=tags)


def rectangle(origin, u, w, nu, nw):
    """(N,3) nodes and (2 nu nw,3) triangles of the rectangle origin + s u + t w, wound along u x w."""
    s, t = np.meshgrid(np.linspace(0, 1, nu+1), np.linspace(0, 1, nw+1), indexing="ij")
    nodes = np.asarray(origin, float)+s.reshape(-1, 1)*np.asarray(u, float)+t.reshape(-1, 1)*np.asarray(w, float)
    index = np.arange((nu+1)*(nw+1)).reshape(nu+1, nw+1)
    a, b, c, d = index[:-1, :-1].ravel(), index[1:, :-1].ravel(), index[1:, 1:].ravel(), index[:-1, 1:].ravel()
    return nodes, np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])


def polygon_disk(radius, sides, z, up):
    """(sides+1,3) nodes and (sides,3) triangles of the regular inscribed N-gon fan at height z, wound to
    face +z when ``up``."""
    angle = 2*np.pi*np.arange(sides)/sides
    nodes = np.vstack([[0.0, 0.0, z], np.column_stack([radius*np.cos(angle), radius*np.sin(angle), np.full(sides, z)])])
    k = np.arange(sides)
    faces = np.column_stack([np.zeros(sides, int), 1+k, 1+(k+1) % sides])
    return nodes, faces if up else faces[:, ::-1]


def merge(*parts):
    nodes, faces, offset = [], [], 0
    for p, f in parts:
        nodes.append(p)
        faces.append(f+offset)
        offset += len(p)
    return np.vstack(nodes), [f for f in faces]


def cube_cavity(n):
    """(N,3) nodes and per-wall (n*n*2,3) triangles of the unit cube's walls wound into the cube; ``n`` an
    int or one count per axis (the walls normal to that axis)."""
    walls = []
    e = np.eye(3)
    counts = (n, n, n) if np.isscalar(n) else tuple(n)
    for axis in range(3):
        u, w = e[(axis+1) % 3], e[(axis+2) % 3]
        for side in (0.0, 1.0):
            p, f = rectangle(side*e[axis], u, w, counts[axis], counts[axis])
            walls.append((p, f if side == 0.0 else f[:, ::-1]))    # u x w = +axis: inward on side 0
    return merge(*walls)


# --- closed forms (Howell's catalogue) ---------------------------------------------------------

def parallel_rectangles(a, b, c):
    """C-11: directly opposed equal parallel rectangles a x b at distance c."""
    X, Y = a/c, b/c
    return 2/(math.pi*X*Y)*(math.log(math.sqrt((1+X*X)*(1+Y*Y)/(1+X*X+Y*Y)))
                            + X*math.sqrt(1+Y*Y)*math.atan(X/math.sqrt(1+Y*Y))
                            + Y*math.sqrt(1+X*X)*math.atan(Y/math.sqrt(1+X*X)) - X*math.atan(X) - Y*math.atan(Y))


def perpendicular_rectangles(length, width, height):
    """C-14: from the rectangle length x width to the rectangle length x height at right angles, sharing the
    edge of ``length``."""
    H, W = height/length, width/length
    s = H*H+W*W
    logarithm = math.log((1+W*W)*(1+H*H)/(1+s)*(W*W*(1+s)/((1+W*W)*s))**(W*W)*(H*H*(1+s)/((1+H*H)*s))**(H*H))
    return (W*math.atan(1/W)+H*math.atan(1/H)-math.sqrt(s)*math.atan(1/math.sqrt(s))+logarithm/4)/(math.pi*W)


def coaxial_disks(r1, r2, gap):
    """C-41: from the disk r1 to the parallel coaxial disk r2 at distance ``gap``."""
    R1, R2 = r1/gap, r2/gap
    X = 1+(1+R2*R2)/(R1*R1)
    return 0.5*(X-math.sqrt(X*X-4*(R2/R1)**2))


def two_spheres(t1, t2, e1, e2, r1, r2):
    """Net heat W from the sphere r1 at t1 to the concentric sphere r2 at t2 (grey, diffuse)."""
    return SIGMA*(t1**4-t2**4)*4*math.pi*r1*r1/(1/e1+(r1/r2)**2*(1/e2-1))


# --- the coupled radial reference ---------------------------------------------------------------

def radial_shells(radii, hot, cold, e1, e2, *, k0, beta=0.0, reference=300.0):
    """T(r) of the two conducting shells (k = k0 exp(beta (T - reference)), beta = 0 constant) coupled by
    the two-sphere exchange across the gap; hot at radii[0], cold at radii[3]. The Kirchhoff transform
    U = integral k dT is linear in 1/r in each shell."""
    a, b, c, d = radii

    def U(T):
        return k0*(T-reference) if beta == 0 else k0/beta*np.expm1(beta*(np.asarray(T)-reference))

    def T_of(u):
        return reference+u/k0 if beta == 0 else reference+np.log1p(beta*np.asarray(u)/k0)/beta

    def surfaces(Q):
        tb = T_of(U(hot)-Q/(4*math.pi)*(1/a-1/b))
        tc = T_of(U(cold)+Q/(4*math.pi)*(1/c-1/d))
        return float(tb), float(tc)

    def mismatch(Q):
        tb, tc = surfaces(Q)
        return two_spheres(tb, tc, e1, e2, b, c)-Q
    high = 4*math.pi*(U(hot)-U(cold))/(1/a-1/b+1/c-1/d)
    Q = brentq(mismatch, 0.0, high, xtol=1e-14*high, rtol=1e-15)

    def temperature(r):
        r = np.asarray(r, dtype=float)
        inner = T_of(U(hot)-Q/(4*math.pi)*(1/a-1/r))
        outer = T_of(U(cold)+Q/(4*math.pi)*(1/r-1/d))
        return np.where(r <= (b+c)/2, inner, outer)
    return temperature, Q


_TET = np.array([[0.5854101966249685, 0.1381966011250105, 0.1381966011250105, 0.1381966011250105]])
TET_POINTS = np.array([np.roll(_TET[0], k) for k in range(4)])     # degree-2 rule, weights 1/4


def relative_l2_rise(mesh, temperature, reference, base):
    """sqrt(integral (T_h - T)^2) / sqrt(integral (T - base)^2) by the degree-2 tetrahedron rule."""
    volume = mesh.volumes()
    points = np.einsum("qa,tad->tqd", TET_POINTS, mesh.nodes[mesh.tets])
    exact = reference(np.linalg.norm(points, axis=-1))
    approx = np.einsum("qa,ta->tq", TET_POINTS, temperature[mesh.tets])
    weight = volume[:, None]/4
    return math.sqrt(float(np.sum(weight*(approx-exact)**2))/float(np.sum(weight*(exact-base)**2)))


def orders(errors):
    return [math.log2(a/b) for a, b in zip(errors[:-1], errors[1:])]


def quadratic(history):
    """Observed Newton orders while the residuals are below 1e-2 and 100 times above their floor."""
    floor = min(history)
    return [math.log(c/b)/math.log(b/a) for a, b, c in zip(history, history[1:], history[2:])
            if a < 1e-2 and c >= 100*floor]
