# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes and independent references of the 3D thermoelectric tests (no finite elements in the references)."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from galerkin import Mesh3D, box_mesh

SIGMA, K, S0 = 1e5, 1.5, 2e-4                   # S/m, W/(m K), V/K: illustrative constants, no material's data
LENGTH, AREA = 1.6e-3, 1.6e-7                   # the bar 1.6 x 0.4 x 0.4 mm
RESISTANCE, CONDUCTANCE = LENGTH/(SIGMA*AREA), K*AREA/LENGTH
CONSTANT = dict(electrical_conductivity=SIGMA, thermal_conductivity=K, seebeck_coefficient=S0)


def bar(n, m=None, length=LENGTH):
    m = m or max(2, n//4)
    return box_mesh(length, length/4, length/4, n, m, m)


def layered_bar(ends, cells, names, side=4e-4, m=2):
    """A bar of layers along x ending at ``ends`` (m) with ``cells`` cells each."""
    x = np.concatenate([[0.]] + [np.linspace(a, b, c + 1)[1:] for a, b, c in zip([0., *ends[:-1]], ends, cells)])
    grid = box_mesh(1., side, side, len(x) - 1, m, m)
    nodes = grid.nodes.copy()
    nodes[:, 0] = x[np.rint(nodes[:, 0]*(len(x) - 1)).astype(int)]
    layer = np.searchsorted(ends, nodes[grid.tets].mean(axis=1)[:, 0])
    return Mesh3D(nodes, grid.tets, regions=layer, region_names=list(names), tagged_faces=grid.tagged_faces)


def parted_bar(lengths, cells, names, side=4e-4, m=2):
    """Boxes along x that touch without sharing nodes; the faces of the box ``name`` are ``name_x0`` and so on, and
    the numbering of every second box is reversed so that contacts cannot rely on it."""
    nodes, tets, tags, regions, start, count = [], [], {}, [], 0., 0
    for i, (name, length, c) in enumerate(zip(names, lengths, cells)):
        box = box_mesh(length, side, side, c, m, m)
        number = np.arange(box.num_nodes)[::-1 if i % 2 else 1] + count
        place = np.empty_like(box.nodes)
        place[number - count] = box.nodes
        x = place[:, 0]
        place[:, 0] = np.where(x == length, start + length, start + x)       # the same double on both sides
        nodes.append(place)
        tets.append(number[box.tets])
        tags.update({f"{name}_{t}": number[f] for t, f in box.tagged_faces.items()})
        regions += [i]*box.num_tets
        start, count = start + length, count + box.num_nodes
    return Mesh3D(np.vstack(nodes), np.vstack(tets), regions=np.array(regions), region_names=list(names),
                  tagged_faces=tags)


def shell_sector(n, inner=1e-3, outer=2e-3, half=.4):
    """A square sector of a spherical shell: |y|, |z| <= half x, inner <= r <= outer; x0 and x1 the curved faces.
    Returns the mesh and its solid angle."""
    grid = box_mesh(1., 1., 1., n, n, n)
    p = grid.nodes
    ray = np.column_stack([np.ones(len(p)), half*(2*p[:, 1] - 1), half*(2*p[:, 2] - 1)])
    radius = inner + (outer - inner)*p[:, 0]
    nodes = radius[:, None]*ray/np.linalg.norm(ray, axis=1)[:, None]
    return Mesh3D(nodes, grid.tets, tagged_faces=grid.tagged_faces), 4*np.arcsin(half**2/(1 + half**2))


def on_faces(mesh, **values):
    """{node: K} of every node of each face tag."""
    return {int(i): v for tag, v in values.items() for i in np.unique(mesh.tagged_faces[tag])}


def one_dimensional(sigma, k, seebeck, j, t0, t1):
    """Shooting for T, V and q on 0 <= phi <= 1 with J = j and q = -k T' + S T j (per unit of shape factor).

    With isothermal equipotential electrodes and insulated sides T and V of any body are functions of the
    harmonic phi of its electrodes, so this is exact in 3D: I = G j, Q = G q."""
    def slope(_, y):
        t, _, q = y
        dt = (seebeck(t)*t*j - q)/k(t)
        dv = -j/sigma(t) - seebeck(t)*dt
        return [dt, dv, -j*dv]

    def shoot(q):
        return solve_ivp(slope, (0, 1), [t0, 0., q], method="DOP853", rtol=1e-12, atol=1e-13, dense_output=True)

    middle = k(.5*(t0 + t1))
    guess = middle*(t0 - t1) + seebeck(t0)*t0*j - j*j/sigma(t0)/2
    width = abs(middle*(t0 - t1)) + abs(seebeck(t0)*t0*j) + j*j/sigma(t0) + middle
    return shoot(brentq(lambda q: shoot(q).y[0, -1] - t1, guess - width, guess + width, xtol=1e-13*width))


def series(segments, t0, t1, current, area=AREA):
    """Junction temperatures (ends included), the heat rates in at x = 0 and out at the end (W) and the voltage
    V(0) - V(end) of layers (length, sigma, k, S) in series: the parabolas matched at the junctions. A contact is
    the layer (g, h) (S/m^2, W/(m^2 K)) of zero thickness with S = 0."""
    segments = [seg if len(seg) == 4 else (1., *seg, 0.) for seg in segments]
    n = len(segments) - 1
    g = [k*area/l for l, _, k, _ in segments]
    r = [l/(s*area) for l, s, _, _ in segments]
    s = [seg[3] for seg in segments]
    matrix, load = np.zeros((n, n)), np.zeros(n)
    for i in range(n):
        matrix[i, i] = g[i] + g[i+1] - (s[i] - s[i+1])*current
        load[i] = .5*current**2*(r[i] + r[i+1]) + (g[0]*t0 if i == 0 else 0.) + (g[-1]*t1 if i == n-1 else 0.)
        if i:
            matrix[i, i-1] = -g[i]
        if i < n-1:
            matrix[i, i+1] = -g[i+1]
    t = np.r_[t0, np.linalg.solve(matrix, load), t1]
    return (t, s[0]*t0*current + g[0]*(t[0] - t[1]) - .5*current**2*r[0],
            s[-1]*t1*current + g[-1]*(t[-2] - t[-1]) + .5*current**2*r[-1],
            current*sum(r) + sum(a*(t[i+1] - t[i]) for i, a in enumerate(s)))


def order(coarse, fine):
    return float(np.log2(coarse/fine))


CAPACITY = 1.2e6                                # J/(m^3 K), illustrative
TAU = CAPACITY*LENGTH**2/K                      # s, the diffusion time of the bar


def switched_leg(current, times, places, terms=400):
    """Exact temperatures (times, places as x/L) of the leg from a uniform 300 K when ``current`` (A) is switched on:
    cold end insulated (k T' = S J T), hot end 300 K, constant properties. Steady part plus the eigenfunctions
    m cos(m s) + B sin(m s) of the Robin problem."""
    j = current/AREA
    b, q = S0*j*LENGTH/K, (j*LENGTH)**2/(SIGMA*K)
    first = (300. + q/2)/(1 + b)

    def steady(s):
        return first*(1 + b*s) - q*s*s/2

    s, w = np.polynomial.legendre.leggauss(3000)
    s, w, places = (s + 1)/2, w/2, np.asarray(places, dtype=float)
    out = np.tile(steady(places), (len(times), 1))
    for n in range(terms):
        m = brentq(lambda x: x*np.cos(x) + b*np.sin(x), (n + .5)*np.pi, (n + 1)*np.pi - 1e-12)
        phi = m*np.cos(m*s) + b*np.sin(m*s)
        weight = w@((300. - steady(s))*phi)/(w@phi**2)
        out += weight*np.exp(-m*m*np.asarray(times)/TAU)[:, None]*(m*np.cos(m*places) + b*np.sin(m*places))
    return out


def stepped_leg(currents, times, cells=400, start=None):
    """The same leg by backward Euler on ``cells`` finite volumes, one current (A) per interval: (S, cells + 1) K. Its
    difference from the 3D solve with the same steps is the 3D solve's error in space."""
    from scipy.linalg import solve_banded
    h = LENGTH/cells
    volume = np.r_[h/2, np.full(cells - 1, h)]
    out = [np.full(cells + 1, 300.) if start is None else np.asarray(start, dtype=float)]
    for current, dt in zip(currents, np.diff(times)):
        j = current/AREA
        # flux at a cell middle: -k (T[i+1] - T[i])/h + S j (T[i] + T[i+1])/2; heat j E = j^2/sigma + S j dT/dx
        lower, upper, diagonal = np.zeros(cells), np.zeros(cells), CAPACITY*volume/dt
        rhs = diagonal*out[-1][:-1] + np.r_[.5, np.ones(cells - 1)]*j*j/SIGMA*h
        a, b = K/h, S0*j/2
        diagonal = diagonal + np.r_[a + b, np.full(cells - 1, 2*a)] + np.r_[b, np.zeros(cells - 1)]
        # node i: q(i+1/2) - q(i-1/2) - h j E averaged; the S j dT/dx parts cancel the S j T transport inside
        upper[:-1] = -a
        lower[1:] = -a
        diagonal[0] = CAPACITY*volume[0]/dt + a + 2*b
        rhs[-1] += a*300.
        new = solve_banded((1, 1), np.vstack([np.r_[0., upper[:-1]], diagonal, np.r_[lower[1:], 0.]]), rhs)
        out.append(np.r_[new, 300.])
    return np.array(out)
