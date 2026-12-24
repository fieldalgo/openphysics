# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered checks of galerkin.plate_shell_buckling: the tables of docs/packages/galerkin/plate_shell_buckling.md.

    python studies/plate_shell_buckling.py [B1 B2 ...]

prints, per case, the relative error of each load factor and the criterion.
"""
import sys
import time

import numpy as np
from scipy.sparse.linalg import eigsh

from plate_shell_modes import (EIGHTH, ROOT, SIDES, WHOLE_HELD, cross_ply, cross_ply_section, eighth, negative_pivots,
                               order, show, whole)
import plate_shell_references as reference
from galerkin import _plate_shell_pencil as pencil
from galerkin.mesh import rectangle_mesh
from galerkin.plate_shell_buckling import (solve_laminated_plate_buckling, solve_plate_buckling,
                                           solve_shell_buckling)
from refsol.buckling import plate_simply_supported

ONE = dict(youngs_modulus=1.0, poisson_ratio=0.3)
AXIAL = np.diag([-1.0, 0.0, 0.0])


def classical(h):
    return h * h / np.sqrt(3 * (1 - 0.3 ** 2))


def simple(size=(1.0, 1.0), n=16, **kw):
    mesh = rectangle_mesh(*size, int(round(n * size[0])), int(round(n * size[1])))
    return solve_plate_buckling(mesh, supports=dict.fromkeys(SIDES, "simply_supported"), **ONE, **kw)


def b1():
    for h in (0.2, 0.1, 0.01, 0.001):
        exact, *mode = reference.plate_factor(reference.isotropic_plate, h=h, force=(-1.0, 0.0))
        e = [simple(n=n, thickness=h, membrane_force_per_width=(-1, 0, 0)).load_factor / exact - 1 for n in (16, 32, 64)]
        show(f"B1 h/a={h} {mode}", *e, "order", order(*e[-2:]), met=abs(e[-1][0]) <= 1e-3 and order(*e[-2:]) >= 1.8)


def half_waves(mesh, w, size):
    """The (m, n) of the largest sine product in a deflection at the vertices."""
    x, y = mesh.nodes.T
    p = {(m, n): abs(np.sum(w * np.sin(m * np.pi * x / size[0]) * np.sin(n * np.pi * y / size[1])))
         for m in range(1, 7) for n in range(1, 4)}
    return max(p, key=p.get)


def b2():
    h, size = 0.02, (3.0, 1.0)
    for ratio in (0.0, 0.5):
        bryan = plate_simply_supported(youngs_modulus=1.0, poisson_ratio=0.3, thickness=h, length=size, load_ratio=ratio)
        m, n = (int(v) for v in np.ravel(bryan.half_wave_count))
        c = (m * np.pi / size[0]) ** 2 + (n * np.pi / size[1]) ** 2
        exact = bryan.critical_force_per_length / (1 + h ** 3 / (12 * 0.91) * c / (5 / 6 / 2.6 * h))
        e = []
        for cells in (16, 32, 64):
            r = simple(size=size, n=cells, thickness=h, membrane_force_per_width=(-1, -ratio, 0))
            e.append(r.load_factor / exact - 1)
        mesh = rectangle_mesh(*size, 192, 64)
        found = half_waves(mesh, r.buckling_displacement[0, :mesh.num_nodes, 2], size)
        show(f"B2 N_y/N_x={ratio} ({m}, {n}) found {found}", *e, met=abs(e[-1][0]) <= 2e-3 and found == (m, n))


def b3():
    for clamped in (False, True):
        kind = dict.fromkeys(SIDES, "clamped" if clamped else "simply_supported")
        for h in (0.1, 0.01):
            exact = reference.ritz_square(h=h, clamped=clamped, load=(0, 0, 1.0), count=1)[0]
            e, both = [], []
            for n in (16, 32, 64):
                r = solve_plate_buckling(rectangle_mesh(1, 1, n, n), thickness=h, supports=kind, **ONE,
                                         membrane_force_per_width=(0, 0, 1.0))
                e.append(r.load_factor / exact - 1)
            back = solve_plate_buckling(rectangle_mesh(1, 1, 16, 16), thickness=h, supports=kind, **ONE,
                                        membrane_force_per_width=(0, 0, -1.0)).load_factor[0]
            first = (e[0][0] + 1) * exact
            both = abs(back / first - 1)
            show(f"B3 {'clamped' if clamped else 'simple'} h/a={h}", *e, "order", order(*e[-2:]), "reversed", both,
                 "reversed_load_factor", r.reversed_load_factor / r.load_factor[0],
                 met=abs(e[-1][0]) <= 8e-3 and order(*e[-2:]) >= 1.8 and both <= 1e-9)


def b3_symmetric():
    """Post hoc: +N_xy against -N_xy on a mesh with alternating diagonals, which is its own mirror image. The meshes of
    rectangle_mesh have one diagonal direction, so the two shears are different discrete problems there."""
    from galerkin.mesh import Mesh, _structured
    for clamped in (False, True):
        kind = dict.fromkeys(SIDES, "clamped" if clamped else "simply_supported")
        exact = reference.ritz_square(h=0.01, clamped=clamped, load=(0, 0, 1.0), count=1)[0]
        for alternating in (False, True):
            for n in (16, 32, 64):
                mesh = rectangle_mesh(1, 1, n, n)
                if alternating:
                    nodes, triangles, edges = _structured(n, n)
                    mesh = Mesh(nodes, triangles, {}, edges)
                f = [solve_plate_buckling(mesh, thickness=0.01, supports=kind, **ONE, membrane_force_per_width=(0, 0, v))
                     for v in (1.0, -1.0)]
                show(f"B3 (post hoc) {'clamped' if clamped else 'simple'} {'alternating' if alternating else 'one'} "
                     f"diagonal n={n}", np.array([r.load_factor[0] / exact - 1 for r in f]), "difference",
                     abs(f[1].load_factor[0] / f[0].load_factor[0] - 1), "reported reversed/first",
                     f[0].reversed_load_factor / f[0].load_factor[0])


def wave_numbers(nodes, w, length, ms, ns):
    """The (m, n) with the largest sin(m pi x/L) cos/sin(n phi) content of a normal displacement at the vertices."""
    phi = np.arctan2(nodes[:, 2], nodes[:, 1])
    best = {}
    for m in ms:
        s = np.sin(m * np.pi * nodes[:, 0] / length)
        for n in ns:
            best[m, n] = np.hypot(np.sum(w * s * np.cos(n * phi)), np.sum(w * s * np.sin(n * phi))) * (0.5 if n == 0 else 1)
    return max(best, key=best.get)


def modes_of(mesh, r, length, ms, ns):
    v = mesh.nodes * [0, 1, 1]
    v = v / np.linalg.norm(v, axis=1)[:, None]
    return [wave_numbers(mesh.nodes, np.sum(d[:len(v)] * v, axis=1), length, ms, ns) for d in r.buckling_displacement]


def axial(name, h, length, meshes, limit, count=6, loads=False, judged=True):
    ms, ns = range(1, 40, 2), range(0, 40, 2)
    exact = reference.cylinder_factors(ms, ns, h=h, length=length, axial=-1.0)
    table = {(m, n): v for v, m, n in exact}
    show(f"{name} reference/classical", str([(round(v / classical(h), 4), m, n) for v, m, n in exact[:6]]))
    for n in meshes:
        mesh = eighth(n, n, length)
        if loads:
            r = solve_shell_buckling(mesh, thickness=h, held=EIGHTH, prestress_held={**EIGHTH, "left": ()},
                                     line_force_density={"left": (1.0, 0, 0)}, mode_count=count, **ONE)
            f = r.frame[:, :2, 0]
            exact_n = -np.stack([f[:, 0] ** 2, f[:, 1] ** 2, f[:, 0] * f[:, 1]], 1)
            show(f"{name} n={n} prestress error", np.max(np.abs(r.membrane_force_per_width - exact_n)),
                 met=np.max(np.abs(r.membrane_force_per_width - exact_n)) <= 1e-10)
        else:
            r = solve_shell_buckling(mesh, thickness=h, held=EIGHTH, membrane_force_per_width=AXIAL, mode_count=count,
                                     **ONE)
        found = modes_of(mesh, r, length, range(1, 20, 2), range(0, 20, 2))
        show(f"{name} n={n}", r.load_factor / exact[0][0] - 1, "of classical", r.load_factor[:1] / classical(h),
             "modes", str(found), "against the same (m, n)", np.array([v / table[k] - 1 for v, k in zip(r.load_factor, found)]),
             met=None if n < meshes[-1] or not judged else abs(r.load_factor[0] / exact[0][0] - 1) <= limit)


def b4():
    axial("B4 h/R=0.05", 0.05, 2.0, (16, 32), 1e-2)
    h, mesh = 0.05, eighth(16, 16, 2.0)
    r = solve_shell_buckling(mesh, thickness=h, held=EIGHTH, membrane_force_per_width=AXIAL, mode_count=7, **ONE)
    model = pencil.shell_model(mesh, held=EIGHTH, held_vertices=None, isotropic=(1.0, 0.3, h, 5 / 6))
    f = model.geo.frame[:, None, :2, 0] * np.ones((1, 7, 1))
    unit = -np.stack([f[..., 0] ** 2, f[..., 1] ** 2, f[..., 0] * f[..., 1]], -1)
    between = np.mean(r.load_factor[5:7]) / model.length
    below = negative_pivots(pencil.reduced(model, model.stiffness)
                            + between * pencil.reduced(model, pencil.geometric_matrix(model, unit)))
    show("N2 load factors below the seventh", str(below), met=below == 6)


def b4_thin(n=48):
    axial("B4 h/R=0.01", 0.01, 2.0, (n,), 1e-2)


def b4_coarse():
    axial("B4 h/R=0.01", 0.01, 2.0, (32,), 1e-2, judged=False)


def b5():
    axial("B5 L/R=1 h/R=0.02", 0.02, 1.0, (16, 32), 3e-2, loads=True)


def hoop(points):
    y, z = points[:, 1], points[:, 2]
    t = np.stack([np.zeros(len(y)), -z, y], 1) / np.hypot(y, z)[:, None]
    return -np.einsum("qi,qj->qij", t, t)


def b6():
    h, held = 0.02, {**EIGHTH, "left": ("ux", "ry", "rz")}
    # these facets' normals point to the axis, so a pressure from outside is negative (the first run had the wrong sign)
    for n in (16, 32):
        r = solve_shell_buckling(eighth(2, n, 0.2), youngs_modulus=1.0, poisson_ratio=0.0, thickness=h, held=held,
                                 gauge_pressure=-1.0, pressure_load="fixed_direction")
        ring = r.load_factor[0] / (4 * h ** 3 / 12) - 1
        show(f"B6 ring n={n}", ring, "N_theta", np.array([np.min(r.membrane_force_per_width), np.max(r.membrane_force_per_width)]),
             met=None if n < 32 else abs(ring) <= 2e-3)
    exact = reference.cylinder_factors(range(1, 12, 2), range(2, 30, 2), h=h, length=2.0, hoop=-1.0)[0]
    for n in (16, 32):
        r = solve_shell_buckling(eighth(n, n, 2.0), thickness=h, held=EIGHTH, membrane_force_per_width=hoop, **ONE)
        e = r.load_factor / exact[0] - 1
        show(f"B6 cylinder n={n} {exact[1:]}", e, met=None if n < 32 else abs(e[0]) <= 2e-2)


def b7():
    for h in (0.1, 0.01):
        exact, *mode = reference.plate_factor(reference.plate, **cross_ply_section((0, 90, 90, 0), h), i0=h, i2=h ** 3 / 12,
                                              force=(-1.0, 0.0))
        e = [solve_laminated_plate_buckling(rectangle_mesh(1, 1, n, n), layers=cross_ply((0, 90, 90, 0), h),
                                            supports=dict.fromkeys(SIDES, "simply_supported"),
                                            membrane_force_per_width=(-1.0, 0, 0)).load_factor / exact - 1
             for n in (16, 32, 64)]
        show(f"B7 h/a={h} {mode}", *e, "order", order(*e[-2:]), met=abs(e[-1][0]) <= 3e-3 and order(*e[-2:]) >= 1.8)


def b7_fine():
    """Post hoc: one finer mesh for the thin laminate."""
    h = 0.01
    exact = reference.plate_factor(reference.plate, **cross_ply_section((0, 90, 90, 0), h), i0=h, i2=h ** 3 / 12,
                                   force=(-1.0, 0.0))[0]
    show("B7 (post hoc) h/a=0.01 n=128", solve_laminated_plate_buckling(
        rectangle_mesh(1, 1, 128, 128), layers=cross_ply((0, 90, 90, 0), h), membrane_force_per_width=(-1.0, 0, 0),
        supports=dict.fromkeys(SIDES, "simply_supported")).load_factor / exact - 1)


def b8_flat():
    """Post hoc: a flat sheet with a self-equilibrated membrane force and no bending (a temperature that varies in the
    plane, held at one corner). With bending, as in B8, the identity needs the term of Q0 that K_sigma omits.
    The static solution balances N0 together with the drilling penalty, so the penalty's part is varied too."""
    from galerkin import shell

    def temperature(p):
        return np.sin(3 * p[:, 0]) * p[:, 1] ** 2

    lam, w7 = pencil.SEVEN_RULE
    for cells, drilling in ((8, 1.0), (16, 1.0), (32, 1.0), (8, 1e-3), (8, 1e-6)):
        model = pencil.shell_model(shell.planar_shell_mesh(rectangle_mesh(1, 1, cells, cells)), held_vertices=None,
                                   held={"left": "clamped"}, isotropic=(1.0, 0.3, 0.01, 5 / 6))
        zero = np.zeros((len(model.geo.tri), 3))
        n0 = zero + [0.01, 0.01, 0]
        g = model.geo.p2_gradients(lam)
        row = np.zeros((len(zero), 7, 33))
        row[:, :, 27:] = pencil._p2_values(lam)
        row[:, :, 15:21], row[:, :, 21:27] = 0.5 * g[..., 1], -0.5 * g[..., 0]
        part = np.einsum("q,tqi,tqj,t->tij", w7, row, row, (drilling - 1) * 0.01 / 2.6 * model.geo.area, optimize=True)
        ke = model.section[2] + np.einsum("tai,tab,tbj->tij", model.local, part, model.local, optimize=True)
        load, _, _ = shell.thermal_load(model.geo, model.local, model.element_dofs, 6 * model.geo.n_p2,
                                    (n0, zero, zero, zero), temperature, None)
        x, *_ = shell.solve_loaded(model.mesh, model.geo, ke, load, None, None, None, None, None, {0: "clamped"})
        points = np.einsum("qa,tac->tqc", lam, model.geo.nodes3[model.geo.tri])
        force = pencil.membrane_force(model, x) - temperature(points.reshape(-1, 3)).reshape(-1, 7)[..., None] * n0[:, None]
        k, rigid = pencil.geometric_matrix(model, force), shell._rigid_modes(model.geo)[:, 3:]
        largest = abs(eigsh(k, k=1, which="LM", return_eigenvectors=False)[0])
        size = np.linalg.norm(k @ rigid, axis=0) / (largest * np.linalg.norm(rigid, axis=0))
        show(f"B8 (post hoc) flat sheet n={cells} drilling x {drilling:g}", str([f"{v:.1e}" for v in size]))


def b8():
    """A prestress in equilibrium without outer loads does no work in a rigid rotation: K_sigma r = 0."""
    from galerkin import _laminate_common, shell
    mesh = eighth(8, 8, 2.0)
    model = pencil.shell_model(mesh, held=EIGHTH, held_vertices=None, laminate=(
        [*cross_ply((0,), 0.01), *cross_ply((90,), 0.01)], (1.0, 0, 0), 5 / 6))
    rigid = shell._rigid_modes(model.geo)
    # a self-equilibrated membrane force: the static shell under a temperature change, free but for rigid motions
    rng = np.random.default_rng(1)
    c, s = _laminate_common.material_rotation(model.geo.frame, (1.0, 0, 0))
    a, b, d, sm, _, thermal = shell.layer_section([*cross_ply((0,), 0.01), *cross_ply((90,), 0.01)], 5 / 6)
    n0 = shell.facet_section(c, s, (a, b, d, sm, None, (np.array([1.0, 0.3, 0]), np.zeros(3), np.zeros(3), np.zeros(3))))[4]
    load, nt, _ = shell.thermal_load(model.geo, model.local, model.element_dofs, 6 * model.geo.n_p2, n0, 1.0, None)
    x, *_ = shell.solve_loaded(model.mesh, model.geo, model.section[2], load, None, None, None, None, None, {0: "clamped"})
    force = pencil.membrane_force(model, x) - nt[:, None]
    k = pencil.geometric_matrix(model, force)
    norm = np.linalg.norm(k.toarray(), 2)
    ties = shell.tied_basis(model.geo)
    size = np.linalg.norm(ties.T @ (k @ rigid[:, 3:]), axis=0) / (norm * np.linalg.norm(rigid[:, 3:], axis=0))
    other = rng.standard_normal(len(rigid))
    show("B8 |K_sigma r| / |K_sigma||r|", size, "a random vector", np.linalg.norm(k @ other) / (norm * np.linalg.norm(other)),
         met=np.max(size) <= 1e-10)


def b9(nx=16, ny=64):
    h = 0.05
    exact = reference.cylinder_factors(range(1, 30), range(0, 30), h=h, length=2.0, axial=-1.0)[0]
    mesh = whole(nx, ny)
    edges = np.unique(np.sort(mesh.triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    mesh.boundary_edges["ring"] = edges[np.all(np.abs(mesh.nodes[edges][..., 0] - 1) < 1e-9, axis=1)]
    r = solve_shell_buckling(mesh, thickness=h, held={**WHOLE_HELD, "ring": "ux"}, membrane_force_per_width=AXIAL,
                             mode_count=2, **ONE)
    e = r.load_factor / exact[0] - 1
    show(f"B9 {nx}x{ny} {exact[1:]}", e, "of classical", r.load_factor / classical(h),
         "modes", str(modes_of(mesh, r, 2.0, range(1, 12), range(0, 12))),
         met=None if nx < 24 else abs(e[0]) <= 1e-2 and r.load_factor[0] / classical(h) < 0.93)


def b9_fine():
    b9(24, 96)


def n3():
    for force in ((-1.0, 4.0, 0.0), (1.0, -4.0, 0.0), (0.0, 0.0, 1.0), (-1.0, 0.0, 0.0)):
        r = simple(thickness=0.05, membrane_force_per_width=force)
        back = simple(thickness=0.05, membrane_force_per_width=tuple(-v for v in force)) if any(v > 0 for v in force) or force[2] else None
        text = "none" if back is None else f"{back.load_factor[0]:.6g}"
        early = back is not None and back.load_factor[0] <= r.load_factor[0] * (1 + 1e-9)
        show(f"N3 N={force} factor {r.load_factor[0]:.6g}, reversed load {text}, reported {r.reversed_load_factor:.6g}", "",
             met=abs(r.reversed_load_factor / -back.load_factor[0] - 1) <= 1e-9 if early else np.isnan(r.reversed_load_factor))


CASES = {f.__name__.upper(): f for f in (b1, b2, b3, b3_symmetric, b4, b4_coarse, b4_thin, b5, b6, b7, b7_fine, b8, b8_flat, b9, b9_fine, n3)}

if __name__ == "__main__":
    assert ROOT
    for case in sys.argv[1:] or CASES:
        start = time.time()
        CASES[case.upper()]()
        print(f"  {case} {time.time() - start:.0f} s", flush=True)
