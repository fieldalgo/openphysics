# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The cases of the 3D mesh check whose exact field is known (test_solid_mesh_check.py): ``CASES`` maps a name to ``(solve,
sizes)``, and ``solve(size)`` gives the ``Pair`` of the case's mesh and of that mesh split in eight. Heat has the conductivity 1,
elasticity Young's modulus 1. The sine field of elasticity is made of harmonic functions (Papkovich and Neuber), because the
solver takes a constant body force only."""
from __future__ import annotations

from dataclasses import dataclass
from functools import partial

import numpy as np

import rectangle_mesh_check_cases as flat
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.thermal3d import solve_steady_heat_3d
from refsol import elasticity3d, thermal3d
from simcase.mechanics3d import von_mises
from simcase.mesh3d_split import split_mesh3d


@dataclass
class Pair:
    meshes: tuple                       # the case's mesh and the split one
    temperature: tuple | None = None
    exact_temperature: object = None    # of points (N, 3)
    displacement: tuple | None = None
    exact_displacement: object = None
    peak_values: tuple = ()             # |q| or von Mises of each tetrahedron
    exponent: float | None = None       # of the line x = y = 0
    peak: float | None = None           # exact


def heat(mesh, surfaces, exact, held, conductivity=1.0, **k):
    """``held(mesh)``: the nodes with a prescribed temperature, or None for the whole outside."""
    fine = split_mesh3d(mesh, surfaces)[0]
    out = []
    for m in (mesh, fine):
        nodes = np.unique(m.boundary_faces()) if held is None else held(m)
        out.append(solve_steady_heat_3d(m, thermal_conductivity=conductivity, prescribed_temperature=dict(
            zip(nodes.tolist(), exact(m.nodes[nodes]).tolist())), **k))
    return Pair((mesh, fine), temperature=tuple(np.asarray(s.temperature) for s in out), exact_temperature=exact,
                peak_values=tuple(np.linalg.norm(np.asarray(s.heat_flux), axis=1) for s in out))


def elastic(mesh, surfaces, exact, held, nu, **k):
    """``held(mesh)``: [(nodes, components)] that take the exact displacement."""
    fine = split_mesh3d(mesh, surfaces)[0]
    out = []
    for m in (mesh, fine):
        given = {}
        for nodes, components in held(m):
            u = exact(m.nodes[nodes])
            given.update({(int(i), c): float(u[j, c]) for j, i in enumerate(nodes) for c in components})
        out.append(solve_elasticity_3d(m, youngs_modulus=1.0, poisson_ratio=nu, prescribed_displacement=given, **k))
    return Pair((mesh, fine), displacement=tuple(np.asarray(s.displacement) for s in out), exact_displacement=exact,
                peak_values=tuple(von_mises(np.asarray(s.stress)) for s in out))


def outside(m):
    return [(np.unique(m.boundary_faces()), (0, 1, 2))]


# ----------------------------------------------------------------------------- S: smooth fields

def sine_heat(aspect, n):
    size = (float(aspect), 1.0, 1.0)
    f = partial(thermal3d.sine_product, length=size, thermal_conductivity=1.0, reference_temperature=300.0,
                temperature_difference=10.0)
    return heat(box_mesh(*size, n, n, n), (), lambda p: np.asarray(f(p).temperature), None,
                heat_source_density=lambda p: np.array(f(np.array(p)).heat_source_density))


def sine_displacement(p, nu):
    """4 (1 - nu) b e_z - grad(z b) for the harmonic b = sin(pi x) sin(pi y) cosh(sqrt(2) pi z) / 40."""
    (x, y, z), w = np.asarray(p, dtype=float).T, np.sqrt(2) * np.pi
    sx, cx, sy, cy, ch, sh = np.sin(np.pi * x), np.cos(np.pi * x), np.sin(np.pi * y), np.cos(np.pi * y), np.cosh(w * z), np.sinh(w * z)
    b = sx * sy * ch
    return np.column_stack([-z * np.pi * cx * sy * ch, -z * np.pi * sx * cy * ch, (3 - 4 * nu) * b - z * w * sx * sy * sh]) / 40


def sine_elastic(nu, n):
    return elastic(box_mesh(1.0, 1.0, 1.0, n, n, n), (), partial(sine_displacement, nu=nu), outside, nu)


def _bar(length, n):
    m = box_mesh(float(length), 1.0, 1.0, length * n, n, n)
    return Mesh3D(np.asarray(m.nodes) - [0, 0.5, 0.5], m.tets, tagged_faces=m.tagged_faces)


def _three_points(length):
    """The six components of three corners of one end that stop every rigid motion."""
    def held(m):
        at = lambda *p: np.array([int(np.argmin(np.abs(m.nodes - p).sum(axis=1)))])        # noqa: E731
        return [(at(0, -0.5, -0.5), (0, 1, 2)), (at(0, 0.5, -0.5), (0, 2)), (at(0, -0.5, 0.5), (0,))]
    return held


def bending_displacement(p, nu=0.3):
    x, y, z = np.asarray(p, dtype=float).T
    return np.column_stack([x * z, -nu * y * z, -(x**2 + nu * (z**2 - y**2)) / 2])


def bending(length, n):
    """Pure bending: s_xx = z, by the tractions of the two ends."""
    pull = lambda p, normal: np.column_stack([p[:, 2] * normal[:, 0], 0 * p[:, 0], 0 * p[:, 0]])        # noqa: E731
    return elastic(_bar(length, n), (), bending_displacement, _three_points(length), 0.3, traction={"x0": pull, "x1": pull})


def end_shear(length, n):
    """The plane cantilever field without a Poisson ratio, which is a field in space, with the exact tractions all round."""
    f = partial(flat.cantilever_field, length=float(length), half=0.5, youngs_modulus=1.0, poisson_ratio=0.0, plane="stress", load=1.0)

    def u(p):
        v = np.asarray(f(np.asarray(p)[:, [0, 2]])[0])
        return np.column_stack([v[:, 0], 0 * v[:, 0], v[:, 1]])

    def traction(p, normal):
        xx, zz, xz = np.asarray(f(np.asarray(p)[:, [0, 2]])[1]).T
        return np.column_stack([xx * normal[:, 0] + xz * normal[:, 2], 0 * xx, xz * normal[:, 0] + zz * normal[:, 2]])
    return elastic(_bar(length, n), (), u, _three_points(length), 0.0, traction=dict.fromkeys(("x0", "x1", "y0", "y1", "z0", "z1"), traction))


def document_mesh(features, size, half, background="m"):
    """(mesh, surfaces) of a document of lengths 1 on the box [-half, half]^3, in units of 1 m."""
    from simcase import Document
    from simcase.mesh3d_split import document_surfaces
    from simcase.thermal3d import build
    component = {"dimension": "3d", "length_unit": "m", "features": features, "background": {"material": background},
                 "domain": {f"{a}{b}": s * half for a in "xyz" for b, s in (("min", -1), ("max", 1))}}
    doc = Document.from_dict({"openphysics": "0.3", "name": "case", "geometry": {"version": 1, "components": {"c": component}},
                              "materials": {"m": {"thermal_conductivity": "1 W/(m K)"}}, "mesh": {"element_size": f"{size} m"},
                              "physics": {"p": {"type": "thermal.steady3d", "prescribed_temperature": {
                                  "z0" if background else "ball": "300 K"}}}})
    doc.validate()
    mesh, _route, built = build(doc)
    return mesh, document_surfaces(doc.component, built)


def ball(name, r, material):
    return {"name": name, "type": "sphere", "cx": 0, "cy": 0, "cz": 0, "r": r, "material": material}


def _shell(size):
    return document_mesh([ball("ball", 2, "m"), ball("inner", 1, None)], size, 3, background=None)


def _at_radius(r):
    return lambda m: np.flatnonzero(np.abs(np.linalg.norm(m.nodes, axis=1) - r) < 1e-9)


def shell_heat(size):
    mesh, surfaces = _shell(size)
    return heat(mesh, surfaces, lambda p: 300 + 200 * (1 / np.linalg.norm(p, axis=1) - 0.5),
                lambda m: np.concatenate([_at_radius(1)(m), _at_radius(2)(m)]))


def shell_pressure(size):
    mesh, surfaces = _shell(size)
    u = lambda p: np.asarray(elasticity3d.spherical_shell(p, radius=(1.0, 2.0), youngs_modulus=1.0, poisson_ratio=0.3,     # noqa: E731
                                                          gauge_pressure=(0.01, 0.0)).displacement)
    faces = np.asarray(surfaces[1].faces)
    inner = faces if abs(surfaces[1].radius - 1) < 1e-9 else np.asarray(surfaces[0].faces)
    keys = {tuple(f) for f in np.sort(inner, axis=1).tolist()}
    own = np.concatenate(list(mesh.tagged_faces.values()))
    mark = np.array([tuple(f) in keys for f in np.sort(own, axis=1).tolist()])
    mesh = Mesh3D(mesh.nodes, mesh.tets, tagged_faces={"inner": own[mark], "outer": own[~mark]})
    return elastic(mesh, surfaces, u, lambda m: [(_at_radius(2)(m), (0, 1, 2))], 0.3,
                   traction={"inner": lambda p, n: 0.01 * np.asarray(p) / np.linalg.norm(p, axis=1)[:, None]})


# ----------------------------------------------------------------------------- U: a line without an upper limit

def _prism(fan, layers, height, regions=None):
    """A ``Fan`` drawn out along z: three tetrahedra to a prism, cut the same way on both sides of every face."""
    n, z = len(fan.p), np.linspace(0, height, layers + 1)
    p = np.column_stack([np.tile(fan.p, (layers + 1, 1)), np.repeat(z, n)])
    a, b, c = np.sort(fan.t, axis=1).T
    tets = np.concatenate([np.stack(x, 1) + k * n for k in range(layers) for x in (
        (a, b, c, c + n), (a, b, b + n, c + n), (a, a + n, b + n, c + n))])
    more = {} if regions is None else dict(regions=np.tile(regions, 3 * layers), region_names=["inside", "outside"])
    q = p[tets]
    turned = np.einsum("ti,ti->t", q[:, 1] - q[:, 0], np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 0])) < 0
    tets[turned] = tets[turned][:, [0, 1, 3, 2]]
    return Mesh3D(p, tets, **more)


HEIGHT = 0.5


def _angle(p, start=0.0):
    return np.arctan2(p[:, 1], p[:, 0]) % (2 * np.pi)


def _on(p, angle, radius=1e-9):
    """The points on the plane through the line at ``angle`` (rad), the line included."""
    r = np.hypot(p[:, 0], p[:, 1])
    side = p[:, 0] * np.sin(angle) - p[:, 1] * np.cos(angle)
    return (np.abs(side) < radius) & ((p[:, 0] * np.cos(angle) + p[:, 1] * np.sin(angle) > 0) | (r < radius))


def _round_nodes(mesh, angle):
    """The nodes of the outer faces of a prism: neither its two flat ends nor the faces at 0 and ``angle``."""
    f = mesh.boundary_faces()
    c = mesh.nodes[f]
    flat_end = (np.ptp(c[:, :, 2], axis=1) < 1e-9)
    side = np.zeros(len(f), dtype=bool) if angle >= 2 * np.pi - 1e-9 else np.all(_on(c.reshape(-1, 3), 0.0).reshape(-1, 3), axis=1) | np.all(
        _on(c.reshape(-1, 3), angle).reshape(-1, 3), axis=1)
    return np.unique(f[~flat_end & ~side])


def line_heat(faces, angle, splits):
    """r^L cos or sin(L angle): insulated or fixed at the first face, insulated at the last."""
    w = np.radians(angle)
    exponent = np.pi / w if faces == "insulated-insulated" else np.pi / (2 * w)
    form = np.cos if faces == "insulated-insulated" else np.sin

    def exact(p):
        t = _angle(p)
        t = np.where((np.hypot(p[:, 0], p[:, 1]) < 1e-12) | (t > w + 1e-6), 0.0, t)
        return 300 + 10 * np.hypot(p[:, 0], p[:, 1]) ** exponent * form(exponent * t)

    def held(m):
        first = np.flatnonzero(_on(m.nodes, 0.0)) if faces == "fixed-insulated" else np.empty(0, int)
        return np.union1d(_round_nodes(m, w), first)
    out = heat(_prism(flat.Fan(angle, splits), 2 ** (splits - 1), HEIGHT), (), exact, held)
    out.exponent = exponent
    return out


def line_inclusion(ratio, splits):
    exponent, even = flat.inclusion_exponent(ratio)
    fan = flat.Fan(360, splits, start=-45)

    def exact(p):
        t = np.arctan2(p[:, 1], p[:, 0])                                                  # the inclusion lies about t = 0
        away = np.pi - np.abs(t)
        if even:
            a, b = np.cos(exponent * t), np.cos(exponent * away)
            scale = np.cos(exponent * np.pi / 4) / np.cos(exponent * 3 * np.pi / 4)
        else:
            a, b = np.sin(exponent * t), np.sign(t) * np.sin(exponent * away)
            scale = np.sin(exponent * np.pi / 4) / np.sin(exponent * 3 * np.pi / 4)
        return 300 + 10 * np.hypot(p[:, 0], p[:, 1]) ** exponent * np.where(np.abs(t) <= np.pi / 4 + 1e-12, a, scale * b)
    inside = (fan.wedge < 2).astype(int)
    mesh = _prism(fan, 2 ** (splits - 1), HEIGHT, 1 - inside)
    out = heat(mesh, (), exact, lambda m: _round_nodes(m, 2 * np.pi), conductivity={"inside": float(ratio), "outside": 1.0})
    out.exponent = exponent
    return out


def line_plane_strain(angle, faces, splits, nu=0.3):
    """The plane field of ``rectangle_mesh_check_cases.corner_elastic`` in every cross-section."""
    kappa, mu = 3 - 4 * nu, 1 / (2 * (1 + nu))
    exponent, c = flat.corner_exponent(angle, faces, kappa)
    w = np.radians(angle)

    def exact(p):
        t = _angle(p)
        t = np.where(t > w + 1e-6, 0.0, t)
        r = np.hypot(p[:, 0], p[:, 1])
        field = np.array([flat.williams(exponent, float(q), kappa) for q in t]) @ c
        ur, ut = field[:, 0] / (2 * mu), field[:, 1] / (2 * mu)
        s = np.where(r > 0, r, 1.0) ** exponent * (r > 1e-12)
        return np.column_stack([s * (ur * np.cos(t) - ut * np.sin(t)), s * (ur * np.sin(t) + ut * np.cos(t)), 0 * r])

    def held(m):
        z = m.nodes[:, 2]
        out = [(_round_nodes(m, w), (0, 1, 2)), (np.flatnonzero((z < 1e-9) | (z > HEIGHT - 1e-9)), (2,))]
        return out + [(np.flatnonzero(_on(m.nodes, a)), (0, 1, 2)) for a, f in zip((0.0, w), faces) if f == "clamped"]
    out = elastic(_prism(flat.Fan(angle, splits), 2 ** (splits - 1), HEIGHT), (), exact, held, nu)
    out.exponent = exponent
    return out


def line_antiplane(angle, faces, splits):
    """u_z = r^L cos or sin(L angle) and nothing else, a field without divergence; the ends take the exact values."""
    w, free = np.radians(angle), faces == ("free", "free")
    exponent = np.pi / w if free else np.pi / (2 * w)

    def exact(p):
        t = _angle(p)
        t = np.where(t > w + 1e-6, 0.0, t)
        u = np.hypot(p[:, 0], p[:, 1]) ** exponent * (np.cos if free else np.sin)(exponent * t)
        return np.column_stack([0 * u, 0 * u, u])

    def held(m):
        z = m.nodes[:, 2]
        out = [(np.union1d(_round_nodes(m, w), np.flatnonzero((z < 1e-9) | (z > HEIGHT - 1e-9))), (0, 1, 2))]
        return out + ([] if free else [(np.flatnonzero(_on(m.nodes, 0.0)), (0, 1, 2))])
    out = elastic(_prism(flat.Fan(angle, splits), 2 ** (splits - 1), HEIGHT), (), exact, held, 0.3)
    out.exponent = exponent
    return out


# ----------------------------------------------------------------------------- F: finite peaks

def cavity_displacement(p, nu=0.3, tension=1.0):
    """Goodier's field of a spherical cavity of radius 1 in tension along z (E = 1)."""
    p = np.asarray(p, dtype=float)
    mu, r, rho = 1 / (2 * (1 + nu)), np.linalg.norm(p, axis=1), np.hypot(p[:, 0], p[:, 1])
    unit = tension / (8 * mu * (7 - 5 * nu))
    a, b, c = -unit * (13 - 10 * nu), unit, 5 * unit * (1 - 2 * nu)
    cos, sin = p[:, 2] / r, rho / r
    two, sin2 = cos**2 - sin**2, 2 * sin * cos
    ur = -a / r**2 - 3 * b / r**4 + ((5 - 4 * nu) / (1 - 2 * nu) * c / r**2 - 9 * b / r**4) * two
    ut = -(2 * c / r**2 + 6 * b / r**4) * sin2
    away = p[:, :2] / np.where(rho > 0, rho, 1.0)[:, None]
    return np.column_stack([(away * (ur * sin + ut * cos)[:, None]), ur * cos - ut * sin]) + tension * np.column_stack(
        [-nu * p[:, 0], -nu * p[:, 1], p[:, 2]])


def hole_displacement(p, nu=0.3):
    """Kirsch's field of a hole of radius 1 along z in tension along y, in plane strain (E = 1)."""
    p = np.asarray(p, dtype=float)
    u = flat.Ellipse(1.0, 1.0).displacement(p[:, :2], 1 / (1 - nu**2), nu / (1 - nu))
    return np.column_stack([u, 0 * u[:, 0]])


BOX = 2.5


def _cavity(size):
    return document_mesh([ball("hole", 1, None)], size, BOX)


def _bore(size):
    return document_mesh([{"name": "hole", "type": "cylinder", "cx": 0, "cy": 0, "r": 1, "zmin": -BOX, "zmax": BOX, "material": None}],
                         size, BOX)


def _box_nodes(m):
    return np.flatnonzero(np.abs(m.nodes).max(axis=1) > BOX - 1e-9)


def cavity_heat(size):
    out = heat(*_cavity(size), lambda p: -p[:, 2] * (1 + 0.5 / np.linalg.norm(p, axis=1) ** 3), _box_nodes)
    out.peak = 1.5
    return out


def cavity_tension(size):
    out = elastic(*_cavity(size), cavity_displacement, lambda m: [(_box_nodes(m), (0, 1, 2))], 0.3)
    axial, hoop = 45 / 22, (15 * 0.3 - 3) / (2 * (7 - 5 * 0.3))
    out.peak = float(np.sqrt(axial**2 - axial * hoop + hoop**2))
    return out


def _side_nodes(m):
    return np.flatnonzero(np.abs(m.nodes[:, :2]).max(axis=1) > BOX - 1e-9)


def hole_heat(size):
    out = heat(*_bore(size), lambda p: flat.Ellipse(1.0, 1.0).temperature(p[:, :2]), _side_nodes)
    out.peak = 2.0
    return out


def hole_tension(size):
    ends = lambda m: np.flatnonzero(np.abs(m.nodes[:, 2]) > BOX - 1e-9)                      # noqa: E731
    out = elastic(*_bore(size), hole_displacement, lambda m: [(_side_nodes(m), (0, 1, 2)), (ends(m), (2,))], 0.3)
    out.peak = float(np.sqrt(3**2 - 3 * 0.9 + 0.9**2))
    return out


GRIDS, ACROSS, SPLITS, SIZES = (2, 4, 8), (1, 2, 4), (1, 2, 3), (1.0, 0.7, 0.5)
FREE, CLAMPED = "free", "clamped"
SMOOTH = {
    **{f"sine heat, aspect {a}": (partial(sine_heat, a), GRIDS) for a in (1, 4)},
    **{f"sine elastic, nu {v}": (partial(sine_elastic, v), GRIDS) for v in (0.3, 0.49, 0.499)},
    **{f"bending {a}": (partial(bending, a), ACROSS) for a in (5, 10, 20)},
    **{f"end shear {a}": (partial(end_shear, a), ACROSS) for a in (5, 10, 20)},
    "spherical shell, heat": (shell_heat, SIZES), "spherical shell, pressure": (shell_pressure, SIZES)}
LINES = {
    **{f"line, heat {f} {w}": (partial(line_heat, f, w), SPLITS) for f, w in (
        ("insulated-insulated", 270), ("fixed-insulated", 180), ("fixed-insulated", 270))},
    "line, heat inclusion": (partial(line_inclusion, 10), SPLITS),
    **{f"line, plane strain {f[0]}-{f[1]} {w}": (partial(line_plane_strain, w, f), SPLITS) for w, f in (
        (270, (FREE, FREE)), (90, (CLAMPED, FREE)), (270, (CLAMPED, CLAMPED)))},
    **{f"line, antiplane {f[0]}-{f[1]} {w}": (partial(line_antiplane, w, f), SPLITS) for w, f in (
        (270, (FREE, FREE)), (180, (CLAMPED, FREE)))}}
FINITE = {"cavity, heat": (cavity_heat, SIZES), "cavity, tension": (cavity_tension, SIZES), "hole, heat": (hole_heat, SIZES),
          "hole, tension": (hole_tension, SIZES)}
