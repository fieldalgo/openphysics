# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cases of the 2D mesh check whose exact field is known (test_rectangle_mesh_check.py).

``CASES`` maps a name to ``(solve, sizes)``: ``solve(n)`` solves the case on the grid ``n``, and ``finer(n)`` is the grid with
every cell or triangle split. Smooth fields: refsol's sine fields and composite cylinders, and Timoshenko's cantilever under
end shear with the exact tractions. Corners: the singular fields r^L of a sector, on a fan of triangles about its apex, which
no rectangle has; they test the limit on fields that converge slowly.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import partial

import numpy as np
from scipy.linalg import eig
from scipy.optimize import brentq

from galerkin import Mesh, rectangle_mesh
from galerkin.elasticity import solve_elasticity
from galerkin.thermal import solve_steady_heat
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity
from refsol import elasticity, elasticity_multilayer, thermal, thermal_multilayer, thermoelasticity
from simcase.rectangle_mesh_check import shared_nodes

SIDES = ("left", "right", "bottom", "top")


@dataclass
class Field:
    mesh: Mesh
    same: np.ndarray                    # of each node, the same node on the finer mesh
    temperature: np.ndarray | None = None
    exact_temperature: np.ndarray | None = None
    displacement: np.ndarray | None = None
    exact_displacement: np.ndarray | None = None
    held: float | None = None           # a prescribed temperature that belongs to the range
    flux: np.ndarray | None = None      # of each triangle
    stress: np.ndarray | None = None
    stress_zz: np.ndarray | None = None
    exponent: float | None = None       # of the corner at the origin


def _outline(mesh):
    return [int(i) for i in np.unique(np.concatenate([mesh.boundary[s] for s in SIDES]))]


# ----------------------------------------------------------------------------- smooth fields

def sine_heat(aspect, n):
    mesh = rectangle_mesh(float(aspect), 1.0, n * aspect, n)
    exact = partial(thermal.sine_manufactured, length=(float(aspect), 1.0), thermal_conductivity=1.0,
                    reference_temperature=300.0, temperature_difference=50.0)
    s = solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature={i: 300.0 for i in _outline(mesh)},
                          heat_source_density=lambda p: exact(p).heat_source_density)
    return Field(mesh, shared_nodes((n * aspect, n)), s.temperature, exact(mesh.nodes).temperature, held=300.0)


def sine_elastic(plane, n):
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    material = dict(youngs_modulus=2e11, poisson_ratio=0.3, plane=plane)
    exact = partial(elasticity.sine_manufactured, **material)
    s = solve_elasticity(mesh, **material, prescribed_displacement={(i, c): 0.0 for i in _outline(mesh) for c in (0, 1)},
                         body_force_density=lambda p: exact(p).body_force_density)
    return Field(mesh, shared_nodes((n, n)), displacement=s.displacement, exact_displacement=exact(mesh.nodes).displacement)


def sine_thermoelastic(n):
    mesh = rectangle_mesh(1.0, 1.0, n, n)
    material = dict(youngs_modulus=2e11, poisson_ratio=0.3, plane="strain", stress_free_temperature=300.0,
                    linear_expansion_coefficient=1e-5)
    exact = partial(thermoelasticity.sine_manufactured, **material, temperature_difference=50.0,
                    displacement=(1e-3, 0.6e-3), length=(1.0, 1.0))
    heat = solve_steady_heat(mesh, thermal_conductivity=1.0, prescribed_temperature={i: 300.0 for i in _outline(mesh)},
                             heat_source_density=lambda p: 100 * np.pi**2 * np.sin(np.pi * p).prod(axis=1))
    s = solve_thermoelasticity(mesh, freeze_temperature(mesh, temperature=heat.temperature), **material,
                               prescribed_displacement={(i, c): 0.0 for i in _outline(mesh) for c in (0, 1)},
                               body_force_density=lambda p: exact(p).body_force_density)
    e = exact(mesh.nodes)
    return Field(mesh, shared_nodes((n, n)), heat.temperature, e.temperature, s.displacement, e.displacement, 300.0)


def cantilever_field(p, length, half, youngs_modulus, poisson_ratio, plane, load=1e6):
    """Timoshenko's displacement and stress [xx, yy, xy] of a cantilever fixed at x = length with a shear load at x = 0."""
    e, nu = youngs_modulus, poisson_ratio
    if plane == "strain":
        e, nu = e / (1 - nu**2), nu / (1 - nu)
    g, inertia, (x, y) = e / (2 * (1 + nu)), 2 * half**3 / 3, p.T
    f, s = load / (e * inertia), load / (g * inertia)
    u = -f * x**2 * y / 2 - nu * f * y**3 / 6 + s * y**3 / 6 + (f * length**2 / 2 - s * half**2 / 2) * y
    v = nu * f * x * y**2 / 2 + f * x**3 / 6 - f * length**2 * x / 2 + f * length**3 / 3
    return np.column_stack([u, v]), np.column_stack([-load * x * y / inertia, 0 * x,
                                                     -load * (half**2 - y**2) / (2 * inertia)])


def cantilever(ratio, plane, poisson_ratio, n):
    """The exact tractions on all four sides and three held values, so that no support ends on a side."""
    mesh = rectangle_mesh(float(ratio), 1.0, ratio * n, n)
    mesh.nodes[:, 1] -= 0.5
    exact = partial(cantilever_field, length=float(ratio), half=0.5, youngs_modulus=2e11, poisson_ratio=poisson_ratio,
                    plane=plane)

    def traction(p, normal):
        s = exact(p)[1]
        return np.column_stack([s[:, 0] * normal[:, 0] + s[:, 2] * normal[:, 1],
                                s[:, 2] * normal[:, 0] + s[:, 1] * normal[:, 1]])
    right = mesh.boundary["right"]
    middle, top = (int(right[i]) for i in (np.abs(mesh.nodes[right, 1]).argmin(), mesh.nodes[right, 1].argmax()))
    u = exact(mesh.nodes)[0]
    s = solve_elasticity(mesh, youngs_modulus=2e11, poisson_ratio=poisson_ratio, plane=plane,
                         prescribed_displacement={(i, c): u[i, c] for i, c in ((middle, 0), (middle, 1), (top, 0))},
                         traction=dict.fromkeys(SIDES, traction))
    return Field(mesh, shared_nodes((ratio * n, n)), displacement=s.displacement, exact_displacement=u)


def _ring(n):
    """A quarter ring of radii 1, 2, 3 in two layers, from a rectangle grid of 2 n x 3 n cells."""
    grid = rectangle_mesh(1.0, 1.0, 2 * n, 3 * n)
    r, t = 1 + 2 * grid.nodes[:, 0], np.pi / 2 * grid.nodes[:, 1]
    layers = (grid.nodes[grid.triangles].mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh = Mesh(np.column_stack([r * np.cos(t), r * np.sin(t)]), grid.triangles, grid.boundary, grid.boundary_edges,
                regions=layers, region_names=["inner", "outer"])
    return mesh, shared_nodes((2 * n, 3 * n)), (r > 2 - 1e-12).astype(int)


def ring_heat(ratio, n):
    mesh, same, layer = _ring(n)
    s = solve_steady_heat(mesh, thermal_conductivity={"inner": 1.0, "outer": float(ratio)},
                          prescribed_temperature={**{int(i): 400.0 for i in mesh.boundary["left"]},
                                                  **{int(i): 300.0 for i in mesh.boundary["right"]}})
    e = thermal_multilayer.composite_cylinder(mesh.nodes, position=(1.0, 2.0, 3.0), layer=layer,
                                              thermal_conductivity=(1.0, float(ratio)), prescribed_temperature=(400.0, 300.0))
    return Field(mesh, same, s.temperature, e.temperature)


def ring_elastic(ratio, n):
    mesh, same, layer = _ring(n)
    e = (1e11, 1e11 * ratio)
    s = solve_elasticity(mesh, youngs_modulus={"inner": e[0], "outer": e[1]}, poisson_ratio=0.3, plane="strain",
                         prescribed_displacement={**{(int(i), 1): 0.0 for i in mesh.boundary["bottom"]},
                                                  **{(int(i), 0): 0.0 for i in mesh.boundary["top"]}},
                         traction={"left": lambda p, normal: -1e7 * normal})
    exact = elasticity_multilayer.composite_cylinder(mesh.nodes, position=(1.0, 2.0, 3.0), youngs_modulus=e, layer=layer,
                                                     poisson_ratio=(0.3, 0.3), plane="strain", gauge_pressure=(1e7, 0.0))
    return Field(mesh, same, displacement=s.displacement, exact_displacement=exact.displacement)


# ----------------------------------------------------------------------------- corners

class Fan:
    """A sector of ``angle`` degrees (a multiple of 45, or 120) as a polygon of triangles about its apex, split in four ``splits``
    times. A split keeps the nodes it had first. ``first`` and ``last`` are the nodes of the two faces, ``arc`` the rest of
    the outline, ``theta`` the angle from the first face."""

    def __init__(self, angle, splits, start=0):
        k, full = -(-angle // 45), angle == 360
        a = np.radians(start + angle / k * np.arange(k if full else k + 1))
        p = np.vstack([[0, 0], np.column_stack([np.cos(a), np.sin(a)])])
        t = np.array([[0, 1 + i, 1 + (i + 1) % len(a)] for i in range(k)])
        self.wedge = np.arange(k)
        for _ in range(splits):
            edges, inverse = np.unique(self._edges(t), axis=0, return_inverse=True)
            ab, bc, ca = len(p) + inverse.reshape(3, -1)
            p = np.vstack([p, p[edges].mean(axis=1)])
            t = np.vstack([np.column_stack(c) for c in ((t[:, 0], ab, ca), (ab, t[:, 1], bc), (ca, bc, t[:, 2]), (ab, bc, ca))])
            self.wedge = np.tile(self.wedge, 4)
        self.r = np.hypot(*p.T)
        theta = np.degrees(np.arctan2(p[:, 1], p[:, 0])) - start
        theta = np.where((self.r < 1e-14) & (not full), 0.0, np.where(theta < -1e-6, theta + 360, theta))
        edges, count = np.unique(self._edges(t), axis=0, return_counts=True)
        self.outline, none = edges[count == 1], np.array([], dtype=int)
        self.first = none if full else np.flatnonzero(np.abs(theta) < 1e-7)
        self.last = none if full else np.flatnonzero((np.abs(theta - angle) < 1e-7) | (self.r < 1e-14))
        faces = [np.isin(self.outline, f).all(axis=1) for f in (self.first, self.last)]
        self.arc = np.unique(self.outline[~(faces[0] | faces[1])])
        self.p, self.t, self.theta = p, t, np.radians(theta)

    @staticmethod
    def _edges(t):
        return np.sort(np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)

    def mesh(self, regions=None):
        extra = {} if regions is None else dict(regions=regions, region_names=["inside", "outside"])
        return Mesh(self.p, self.t, {"outline": np.unique(self.outline)}, {"outline": self.outline}, **extra)


def corner_heat(faces, angle, splits):
    """r^L cos(L theta) or r^L sin(L theta): two insulated faces, two fixed ones, or the first fixed."""
    fan, w = Fan(angle, splits), np.radians(angle)
    exponent = np.pi / (2 * w if faces == "fixed-insulated" else w)
    exact = fan.r**exponent * (np.cos if faces == "insulated-insulated" else np.sin)(exponent * fan.theta)
    fixed = {*fan.arc, *(fan.first if faces.startswith("fixed") else ()), *(fan.last if faces.endswith("fixed") else ())}
    s = solve_steady_heat(fan.mesh(), thermal_conductivity=1.0, prescribed_temperature={int(i): float(exact[i]) for i in fixed})
    return Field(fan.mesh(), np.arange(len(fan.p)), s.temperature, exact, flux=s.heat_flux, exponent=exponent)


def inclusion_exponent(ratio):
    """(L, even) of a 90 degree inclusion of conductivity ``ratio``: the smallest root of the two matching conditions."""
    a, b, found = np.pi / 4, 3 * np.pi / 4, []
    for even in (True, False):
        def f(x, even=even):
            s, c = (np.sin, np.cos) if even else (np.cos, np.sin)
            return ratio * s(x * a) * c(x * b) + c(x * a) * s(x * b)
        x = np.linspace(0.02, 1.5, 3000)
        found += [(brentq(f, u, v, xtol=1e-14), even) for u, v in zip(x, x[1:]) if f(u) * f(v) < 0]
    return min(found)


def corner_inclusion(ratio, splits):
    fan = Fan(360, splits, start=-45)
    exponent, even = inclusion_exponent(ratio)
    phi = np.angle(np.exp(1j * (fan.theta - np.pi / 4)))
    inside, outside = ((lambda x: np.cos(exponent * x), lambda x: np.cos(exponent * (np.pi - np.abs(x)))) if even else
                       (lambda x: np.sin(exponent * x), lambda x: np.sign(x) * np.sin(exponent * (np.pi - np.abs(x)))))
    scale = inside(np.pi / 4) / outside(np.pi / 4)
    exact = fan.r**exponent * np.where(np.abs(phi) <= np.pi / 4 + 1e-12, inside(phi), scale * outside(phi))
    s = solve_steady_heat(fan.mesh((fan.wedge >= 2).astype(int)), thermal_conductivity={"inside": float(ratio), "outside": 1.0},
                          prescribed_temperature={int(i): float(exact[i]) for i in fan.arc})
    return Field(fan.mesh(), np.arange(len(fan.p)), s.temperature, exact, flux=s.heat_flux, exponent=exponent)


def williams(x, theta, kappa):
    """2 mu (u_r, u_theta) / r^x and (sigma_theta, tau) / r^(x-1) of the four terms of Williams's field."""
    a, b = (x + 1) * theta, (x - 1) * theta
    c, s, cc, ss = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    return ([-(x + 1) * c, -(x + 1) * s, (kappa - x) * cc, (kappa - x) * ss],
            [(x + 1) * s, -(x + 1) * c, (kappa + x) * ss, -(kappa + x) * cc],
            [x * (x + 1) * f for f in (c, s, cc, ss)],
            [x * (x + 1) * s, -x * (x + 1) * c, x * (x - 1) * ss, -x * (x - 1) * cc])


#: the entries of (u_r, u_theta, sigma_theta, tau) that vanish on a face
VANISHING = {"clamped": (0, 1), "free": (2, 3), "normal held": (1, 3), "tangential held": (0, 2)}


def corner_exponent(angle, faces, kappa):
    """(L, the four coefficients): the smallest L in (0.2, 1) with a field that meets both faces' conditions."""
    def conditions(x):
        rows = []
        for theta, face in zip((0.0, np.radians(angle)), faces):
            field = williams(x, theta, kappa)
            rows += [field[i] for i in VANISHING[face]]
        return np.array(rows, dtype=float)
    if faces == ("normal held", "normal held"):           # |k pi / w - 1|, where two fields can share an exponent
        w = np.radians(angle)
        exponent = min(v for v in (abs(k * np.pi / w - 1) for k in range(1, 6)) if v > 1e-9)
        return exponent, np.linalg.svd(conditions(exponent))[2][-1]
    x = np.linspace(0.2, 0.98, 1500)
    d = [np.linalg.det(conditions(v)) for v in x]
    exponent = min(brentq(lambda v: np.linalg.det(conditions(v)), a, b, xtol=1e-14)
                   for a, b, f, g in zip(x, x[1:], d, d[1:]) if f * g < 0)
    return exponent, np.linalg.svd(conditions(exponent))[2][-1]


def corner_elastic(angle, faces, plane, splits, nu=0.3):
    """A face that holds one component is given both of the exact field, which has the same solution."""
    fan = Fan(angle, splits)
    kappa = 3 - 4 * nu if plane == "strain" else (3 - nu) / (1 + nu)
    exponent, q = corner_exponent(angle, faces, kappa)
    ur, ut = (fan.r**exponent * (1 + nu) * sum(k * f for k, f in zip(q, term))
              for term in williams(exponent, fan.theta, kappa)[:2])
    c, s = np.cos(fan.theta), np.sin(fan.theta)
    exact = np.column_stack([ur * c - ut * s, ur * s + ut * c])
    held = {*fan.arc, *(fan.first if faces[0] != "free" else ()), *(fan.last if faces[1] != "free" else ())}
    solved = solve_elasticity(fan.mesh(), youngs_modulus=1.0, poisson_ratio=nu, plane=plane,
                              prescribed_displacement={(int(i), k): float(exact[i, k]) for i in held for k in (0, 1)})
    s = solved.stress
    return Field(fan.mesh(), np.arange(len(fan.p)), displacement=solved.displacement, exact_displacement=exact, stress=s,
                 stress_zz=nu * (s[:, 0] + s[:, 1]) * (plane == "strain"), exponent=exponent)


def exponent_by_elements(sectors, plane="strain", closed=True, elements=24):
    """The smallest exponent in (0, 1) of the fields u = r^L V(angle) by finite elements over the angle, with no closed form of
    the field: the two equations of equilibrium, weighted with V, give a quadratic eigenvalue problem for L. ``sectors``: [(degrees,
    E, nu)] of a full ring, or between two free faces. ``elements``: of three nodes in each sector."""
    nodes = 2 * elements * len(sectors) + (0 if closed else 1)
    a = np.zeros((3, 2 * nodes, 2 * nodes))                                              # the parts of L^0, L^1, L^2
    x, w = np.polynomial.legendre.leggauss(4)
    shape = np.array([x * (x - 1) / 2, 1 - x**2, x * (x + 1) / 2])
    slope = np.array([x - 0.5, -2 * x, x + 0.5])
    first = 0
    for angle, e, nu in sectors:
        half = np.radians(angle) / elements / 2
        mu = e / (2 * (1 + nu))
        lam = 2 * mu * nu / (1 - 2 * nu) if plane == "strain" else 2 * mu * nu / (1 - nu)
        for _ in range(elements):
            own = np.ravel([[2 * ((first + i) % nodes), 2 * ((first + i) % nodes) + 1] for i in range(3)])
            first += 2
            for q in range(4):
                n, d, o = shape[:, q], slope[:, q] / half, np.zeros(3)
                vr, vt, dr, dt = (np.ravel(np.column_stack(c)) for c in ((n, o), (o, n), (d, o), (o, d)))
                err, ett, shear = (o_ for o_ in ((0 * vr, vr), (vr + dt, 0 * vr), (dr - vt, vt)))   # the parts of L^0, L^1
                srr = [(lam + 2 * mu) * err[k] + lam * ett[k] for k in (0, 1)]
                stt = [(lam + 2 * mu) * ett[k] + lam * err[k] for k in (0, 1)]
                srt = [mu * shear[k] for k in (0, 1)]
                for k in (0, 1):
                    a[k][np.ix_(own, own)] += w[q] * half * (-np.outer(dr, srt[k]) - np.outer(vr, stt[k])
                                                              - np.outer(dt, stt[k]) + np.outer(vt, srt[k]))
                    a[k + 1][np.ix_(own, own)] += w[q] * half * (np.outer(vr, srr[k]) + np.outer(vt, srt[k]))
    a /= np.abs(a).max()
    m, one, zero = 2 * nodes, np.eye(2 * nodes), np.zeros((2 * nodes, 2 * nodes))
    found = eig(np.block([[zero, one], [-a[0], -a[1]]]), np.block([[one, zero], [zero, a[2]]]), right=False)
    found = found[np.isfinite(found)]
    assert len(found) > m
    return min(v.real for v in found if 0.05 < v.real < 0.95)                    # not the rigid motions at 0 and 1


# ----------------------------------------------------------------------------- finite peaks: an elliptic hole

class Ellipse:
    """An elliptic hole of half axes a (along x) and b in a plate under unit tension along y, or in a unit heat flow along y
    past an insulated rim, by the conformal map z = R (zeta + m / zeta). The peaks are 1 + 2 a / b and 1 + a / b."""

    def __init__(self, a, b):
        self.a, self.b, self.scale, self.m = a, b, (a + b) / 2, (a - b) / (a + b)

    def _zeta(self, p):
        z = (p[:, 0] + 1j * p[:, 1]) / self.scale
        root = np.sqrt(z**2 - 4 * self.m + 0j)
        one, two = (z + root) / 2, (z - root) / 2
        return np.where(np.abs(one) >= np.abs(two), one, two)

    def displacement(self, p, youngs_modulus, poisson_ratio):
        """Plane stress, by Muskhelishvili's potentials: phi from the far field, psi from the free rim."""
        zeta, r, m = self._zeta(np.asarray(p, dtype=float)), self.scale, self.m
        c, mu = -2 - m, youngs_modulus / (2 * (1 + poisson_ratio))
        kappa = (3 - poisson_ratio) / (1 + poisson_ratio)
        z, slope = r * (zeta + m / zeta), 1 - m / zeta**2
        phi, dphi = r / 4 * (zeta + c / zeta), (1 - c / zeta**2) / 4 / slope                # dphi = d phi / d z
        psi = -r / 4 * (1 / zeta + c * zeta) - r * (1 / zeta + m * zeta) * dphi
        u = (kappa * phi - z * np.conj(dphi) - np.conj(psi)) / (2 * mu)
        return np.column_stack([u.real, u.imag])

    def temperature(self, p):
        """For a conductivity of 1: minus the potential of the flow."""
        zeta = self._zeta(np.asarray(p, dtype=float))
        return -(self.scale * (-1j * zeta + 1j / zeta)).real


GRIDS, RINGS, SPLITS = (2, 4, 8, 16), (1, 2, 4), (1, 2, 3, 4)
FREE, CLAMPED = "free", "clamped"
CASES = {
    **{f"sine heat, aspect {a}": (partial(sine_heat, a), GRIDS) for a in (1, 4)},
    **{f"ring heat, ratio {k}": (partial(ring_heat, k), RINGS) for k in (1, 20)},
    **{f"sine elastic, plane {p}": (partial(sine_elastic, p), GRIDS) for p in ("stress", "strain")},
    **{f"cantilever {a}": (partial(cantilever, a, "stress", 0.3), GRIDS) for a in (5, 10, 20)},
    **{f"ring elastic, ratio {k}": (partial(ring_elastic, k), RINGS) for k in (1, 10)},
    "sine thermoelastic": (sine_thermoelastic, GRIDS),
    **{f"cantilever {a}, nu {v}": (partial(cantilever, a, "strain", v), GRIDS[:3]) for a in (5, 10) for v in (0.49, 0.499)},
    **{f"corner heat {f} {w}": (partial(corner_heat, f, w), SPLITS) for f, w in (
        ("insulated-insulated", 270), ("fixed-insulated", 180), ("fixed-insulated", 270), ("fixed-fixed", 315))},
    **{f"corner inclusion, ratio {k}": (partial(corner_inclusion, k), SPLITS) for k in (0.1, 10)},
    **{f"corner {f[0]}-{f[1]} {w}, plane {p}": (partial(corner_elastic, w, f, p), SPLITS) for w, f, p in (
        (225, (FREE, FREE), "strain"), (270, (FREE, FREE), "strain"), (315, (FREE, FREE), "strain"),
        (90, (CLAMPED, FREE), "strain"), (90, (CLAMPED, FREE), "stress"), (270, (CLAMPED, CLAMPED), "strain"))},
}


#: the corners the exponents of which the amendment of 2026-12-23 added
CORNERS = {
    **{f"corner normal-normal {w}": (partial(corner_elastic, w, ("normal held", "normal held"), "strain"), SPLITS)
       for w in (270, 135)},
    "corner normal-normal 120": (partial(corner_elastic, 120, ("normal held", "normal held"), "strain"), SPLITS),
    **{f"corner normal-clamped {w}": (partial(corner_elastic, w, ("normal held", CLAMPED), "strain"), SPLITS) for w in (135, 270)},
    "corner tangential-free 270": (partial(corner_elastic, 270, ("tangential held", FREE), "strain"), SPLITS),
    **{f"corner clamped-free 90, nu {v}": (partial(corner_elastic, 90, (CLAMPED, FREE), "strain", nu=v), SPLITS)
       for v in (0.1, 0.499)},
}


def finer(name, n):
    return n + 1 if (CASES.get(name) or CORNERS[name])[1] is SPLITS else 2 * n
