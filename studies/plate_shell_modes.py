# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Registered checks of galerkin.plate_shell_modes: the tables of docs/packages/galerkin/plate_shell_modes.md.

    python studies/plate_shell_modes.py [M1 M2 ...]

prints, per case, the relative error of each frequency and the criterion. Each case takes up to about a minute.
"""
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests" / "_support"))

import plate_shell_references as reference  # noqa: E402
from galerkin import _plate_shell_pencil as pencil  # noqa: E402
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly  # noqa: E402
from galerkin.mesh import parametric_shell_mesh, rectangle_mesh  # noqa: E402
from galerkin.plate_shell_modes import (solve_laminated_plate_modes, solve_laminated_shell_modes,  # noqa: E402
                                        solve_plate_modes, solve_shell_modes)
from galerkin.shell import planar_shell_mesh  # noqa: E402

SIDES = ("left", "right", "top", "bottom")
ONE = dict(youngs_modulus=1.0, poisson_ratio=0.3, mass_density=1.0)
#: one eighth of a cylinder with shear diaphragms: the end at x = 0, the middle and two symmetry planes
EIGHTH = {"left": ("uy", "uz", "rx"), "right": ("ux", "ry", "rz"), "bottom": ("uz", "rx", "ry"),
          "top": ("uy", "rx", "rz")}


def order(coarse, fine, ratio=2.0):
    return np.log(np.max(np.abs(coarse)) / np.max(np.abs(fine))) / np.log(ratio)


def show(name, *values, met=None):
    text = " ".join(np.array2string(np.asarray(v), precision=3) if not isinstance(v, str) else v for v in values)
    print(f"{name}: {text}" + ("" if met is None else "  met" if met else "  NOT MET"), flush=True)


def eighth(nx, ny, length, scale=1.0):
    return parametric_shell_mesh(
        lambda p: scale * np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1), u_range=(0, length / 2),
        v_range=(0, np.pi / 2), nx=nx, ny=ny)


def omega(result):
    return 2 * np.pi * result.frequency


def m1():
    last = {}
    for h in (0.2, 0.1, 0.01, 0.001):
        exact = reference.plate_modes(reference.isotropic_plate, 6, h=h)
        errors = [omega(solve_plate_modes(rectangle_mesh(1, 1, n, n), thickness=h, mode_count=6, **ONE,
                                          supports=dict.fromkeys(SIDES, "simply_supported"))) / exact - 1
                  for n in (16, 32, 64)]
        last[h] = np.max(np.abs(errors[-1]))
        show(f"M1 h/a={h}", *errors, "order", order(*errors[-2:]),
             met=last[h] <= 1e-3 and order(*errors[-2:]) >= 1.8)
    show("M1 locking ratio", last[0.001] / last[0.1], met=last[0.001] <= 1.5 * last[0.1])


def m2():
    for h in (0.1, 0.01):
        exact, check = (reference.ritz_square(h=h, clamped=True, order=p) for p in (16, 12))
        errors = [omega(solve_plate_modes(rectangle_mesh(1, 1, n, n), thickness=h, mode_count=4, **ONE,
                                          supports=dict.fromkeys(SIDES, "clamped"))) / exact - 1 for n in (16, 32, 64)]
        show(f"M2 h/a={h}", *errors, "order", order(*errors[-2:]), "Ritz 12/16", np.max(np.abs(check / exact - 1)),
             met=np.max(np.abs(errors[-1])) <= 2.5e-3 and order(*errors[-2:]) >= 1.8)


def stored(name):
    record = json.loads((ROOT / "tests/galerkin/reference_values/scikit-fem/plate_shell_modes.json").read_text("utf-8"))
    return next(np.array(v["data"]) for v in record["values"] if v["name"] == name)


def m3():
    exact = stored("plate_angular_frequency_extrapolated")
    errors = [omega(solve_plate_modes(rectangle_mesh(1, 1, n, n), thickness=0.05, mode_count=5, **ONE,
                                      supports={"left": "clamped"})) / exact - 1 for n in (16, 32, 64)]
    show("M3", *errors, "order", order(*errors[-2:]), met=np.max(np.abs(errors[-1])) <= 3e-3)


def cross_ply(angles, h):
    return [OrthotropicPly(thickness=h / len(angles), youngs_modulus=(25.0, 1.0), poisson_ratio=0.25,
                           shear_modulus=(0.5, 0.5, 0.2), rotation=np.deg2rad(a)) for a in angles]


def cross_ply_section(angles, h):
    """A, B, D, A_s of 0/90 plies of the material above, for the Navier reference."""
    den = 1 - 0.25 ** 2 / 25
    zero = np.array([[25, 0.25, 0], [0.25, 1, 0], [0, 0, 0.5 * den]]) / den
    z = np.linspace(-h / 2, h / 2, len(angles) + 1)
    out = [np.zeros((3, 3)) for _ in range(3)] + [np.zeros((2, 2))]
    for angle, lo, hi in zip(angles, z[:-1], z[1:]):
        q, s = (zero, np.diag([0.5, 0.2])) if angle == 0 else (zero[[1, 0, 2]][:, [1, 0, 2]], np.diag([0.2, 0.5]))
        for i in range(3):
            out[i] += q * (hi ** (i + 1) - lo ** (i + 1)) / (i + 1)
        out[3] += 5 / 6 * s * (hi - lo)
    return dict(a_mat=out[0], b_mat=out[1], d_mat=out[2], s_mat=out[3])


def m4():
    for angles in ((0, 90), (0, 90, 90, 0)):
        for h in (0.1, 0.01):
            section = cross_ply_section(angles, h)
            exact = reference.plate_modes(reference.plate, 4, **section, i0=h, i2=h ** 3 / 12)
            errors = [omega(solve_laminated_plate_modes(
                rectangle_mesh(1, 1, n, n), layers=cross_ply(angles, h), mass_density=1.0, mode_count=4,
                supports=dict.fromkeys(SIDES, "simply_supported"),
                membrane_supports=dict.fromkeys(SIDES, "tangential"))) / exact - 1 for n in (16, 32, 64)]
            show(f"M4 {angles} h/a={h}", *errors, "order", order(*errors[-2:]),
                 met=np.max(np.abs(errors[-1])) <= 3e-3 and order(*errors[-2:]) >= 1.8)


def cylinder(length, h, limit, name):
    exact = reference.cylinder_modes(range(1, 16, 2), range(0, 40, 2), h=h, length=length)[:6]
    errors = [omega(solve_shell_modes(eighth(n, n, length), thickness=h, held=EIGHTH, mode_count=6, **ONE))
              / [w for w, _, _ in exact] - 1 for n in (16, 32)]
    show(f"{name} L/R={length} h/R={h}", str([(m, n) for _, m, n in exact]), *errors, "order", order(*errors),
         met=np.max(np.abs(errors[-1])) <= limit and order(*errors) >= 1.8)


def m5():
    cylinder(2.0, 0.05, 5e-3, "M5")
    cylinder(2.0, 0.01, 1.5e-2, "M5")


def m6():
    cylinder(1.0, 0.02, 1e-2, "M6")
    exact = [w for w, _, _ in reference.cylinder_modes(range(1, 16, 2), range(0, 40, 2), h=0.02, length=1.0)[:6]]
    show("M6 (post hoc) 32 along x 64 around", omega(solve_shell_modes(
        eighth(32, 64, 1.0), thickness=0.02, held=EIGHTH, mode_count=6, **ONE)) / exact - 1)


def octant(n):
    return parametric_shell_mesh(
        lambda p: np.stack([np.sin(p[:, 0]) * np.cos(p[:, 1]), np.sin(p[:, 0]) * np.sin(p[:, 1]), np.cos(p[:, 0])], 1),
        u_range=(0, np.pi / 2), v_range=(0, np.pi / 2), nx=n, ny=n)


OCTANT_HELD = {"right": ("uz", "rx", "ry"), "bottom": ("uy", "rx", "rz"), "top": ("ux", "ry", "rz")}


def negative_pivots(matrix):
    """The number of negative eigenvalues of a symmetric matrix, from a sparse factorization without pivoting."""
    from scipy.sparse.linalg import splu
    lu = splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})
    if not np.array_equal(lu.perm_r, lu.perm_c):
        raise ValueError("the factorization pivoted, so its diagonal does not give the inertia")
    return int(np.sum(lu.U.diagonal() < 0))


def m7():
    exact = np.repeat([reference.sphere_mode(n, h=0.05) for n in (2, 4, 6)], (2, 3, 4))
    for n in (8, 16, 32):
        r = solve_shell_modes(octant(n), thickness=0.05, held=OCTANT_HELD, mode_count=10, **ONE)
        e = omega(r)[:9] / exact - 1
        model = pencil.shell_model(octant(n), held=OCTANT_HELD, held_vertices=None, isotropic=(1.0, 0.3, 0.05, 5 / 6))
        t = 0.05 / model.length
        k = pencil.reduced(model, model.stiffness)
        m = pencil.reduced(model, pencil.mass_matrix(model, t, 0.0, t ** 3 / 12))
        between = (np.mean(omega(r)[8:10]) * model.length) ** 2
        show(f"M7 n={n}", e, "tenth", omega(r)[9:], "S8", reference.sphere_mode(8, h=0.05),
             met=None if n < 32 else np.max(np.abs(e)) <= 2.5e-3)
        show(f"N2 n={n} modes below", str(negative_pivots(k - between * m)), met=negative_pivots(k - between * m) == 9)


def whole(nx, ny, length=2.0):
    return parametric_shell_mesh(lambda p: np.stack([p[:, 0], np.cos(p[:, 1]), np.sin(p[:, 1])], 1),
                                 u_range=(0, length), v_range=(0, 2 * np.pi), nx=nx, ny=ny)


WHOLE_HELD = {"left": ("uy", "uz", "rx"), "right": ("uy", "uz", "rx")}


def m8():
    found = reference.cylinder_modes(range(1, 8), range(0, 16), h=0.05, length=2.0)
    exact = np.array([w for w, _, n in found for _ in range(1 if n == 0 else 2)][:12])
    for nx, ny in ((8, 32), (16, 64)):
        w = omega(solve_shell_modes(whole(nx, ny), thickness=0.05, held=WHOLE_HELD, held_vertices={0: "ux"},
                                    mode_count=12, **ONE))
        e, split = w / exact - 1, np.abs(w[1::2] / w[::2] - 1)
        show(f"M8 {nx}x{ny}", e, "split", split,
             met=None if nx < 16 else np.max(np.abs(e)) <= 1.2e-2 and np.max(split) <= 1e-3)


def m8_ring():
    """Post hoc: the axial translation held on the middle ring, where the modes with an odd number of half waves
    have no axial displacement. A single held point (M8) is a support: it changes the modes that move it."""
    found = reference.cylinder_modes(range(1, 8, 2), range(0, 16), h=0.05, length=2.0)
    exact = np.array([w for w, _, n in found for _ in range(1 if n == 0 else 2)][:8])
    for nx, ny in ((8, 32), (16, 64)):
        mesh = whole(nx, ny)
        edges = np.unique(np.sort(mesh.triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
        mesh.boundary_edges["ring"] = edges[np.all(np.abs(mesh.nodes[edges][..., 0] - 1) < 1e-9, axis=1)]
        w = omega(solve_shell_modes(mesh, thickness=0.05, held={**WHOLE_HELD, "ring": "ux"}, mode_count=8, **ONE))
        show(f"M8 ring (post hoc) {nx}x{ny}", w / exact - 1, "split", np.abs(w[1::2] / w[::2] - 1),
             met=None if nx < 16 else np.max(np.abs(w / exact - 1)) <= 1.2e-2 and np.max(np.abs(w[1::2] / w[::2] - 1)) <= 1e-3)


def m9():
    exact = stored("solid_angular_frequency_extrapolated")
    errors = [omega(solve_shell_modes(eighth(n, n, 2.0), thickness=0.1, held=EIGHTH, mode_count=3, **ONE)) / exact - 1
              for n in (16, 32)]
    show("M9", *errors, "shell theory", np.array([w for w, _, _ in reference.cylinder_modes(
        range(1, 8, 2), range(0, 12, 2), h=0.1, length=2.0)[:3]]) / exact - 1, met=np.max(np.abs(errors[-1])) <= 1.5e-2)


def m10():
    from galerkin import shell
    from galerkin._plate_common import SEVEN_RULE
    for name, mesh, held, limit in (("cylinder", eighth(16, 16, 2.0), EIGHTH, 2.5e-2),
                                    ("plate", planar_shell_mesh(rectangle_mesh(1, 1, 16, 16)), {"left": "clamped"}, 1e-9)):
        base = None
        for factor in (1.0, 1e-4, 1e-2, 1e2):
            model = pencil.shell_model(mesh, held=held, held_vertices=None, isotropic=(1.0, 0.3, 0.01, 5 / 6))
            t = 0.01 / model.length
            g = model.geo.p2_gradients(SEVEN_RULE[0])
            row = np.zeros((len(model.geo.tri), 7, 33))
            row[:, :, 27:] = pencil._p2_values(SEVEN_RULE[0])
            row[:, :, 15:21], row[:, :, 21:27] = 0.5 * g[..., 1], -0.5 * g[..., 0]
            model.stiffness = model.stiffness + model.assemble(np.einsum(
                "q,tqi,tqj,t->tij", SEVEN_RULE[1], row, row, (factor - 1) * t / 2.6 * model.geo.area, optimize=True))
            value = np.sqrt(pencil.lowest_frequencies(model, pencil.mass_matrix(model, t, 0.0, t ** 3 / 12), 12)[0])
            base = value if base is None else base
            change = value / base - 1
            show(f"M10 {name} drilling x {factor:g}", np.max(np.abs(change)), "lowest change", np.min(change),
                 met=np.max(np.abs(change)) <= limit and np.min(change) > -0.05)
    assert shell


def m11():
    turn = np.linalg.qr(np.array([[1.0, 2, 3], [0, 1, 4], [5, 6, 0]]))[0]
    turn *= np.sign(np.linalg.det(turn))
    flat = rectangle_mesh(1, 1, 16, 16)
    for h, limit in ((0.1, 1e-9), (0.001, 1e-6)):
        plate = solve_plate_modes(flat, thickness=h, mode_count=5, supports={"left": "clamped"}, **ONE).frequency
        ply = [IsotropicPly(thickness=h, youngs_modulus=1.0, poisson_ratio=0.3)]
        others = {
            "laminated plate": solve_laminated_plate_modes(flat, layers=ply, mass_density=1.0, mode_count=5,
                                                           supports={"left": "clamped"})}
        for name, mesh in (("flat shell", planar_shell_mesh(flat)),
                           ("turned shell", planar_shell_mesh(flat, orientation=turn, offset=(1, 2, 3)))):
            others[name] = solve_shell_modes(mesh, thickness=h, mode_count=5, held={"left": "clamped"}, **ONE)
            others["laminated " + name] = solve_laminated_shell_modes(mesh, layers=ply, material_axis=turn[:, 0] + turn[:, 1],
                                                                      mass_density=1.0, mode_count=5, held={"left": "clamped"})
        for name, r in others.items():
            # a shell also has in-plane modes, which the plate function leaves out (a correction after the first run)
            size = np.max(np.abs(r.mode_displacement), axis=1)
            normal = np.max(np.abs(r.mode_displacement @ (turn[:, 2] if "turned" in name else np.eye(3)[2])), axis=1)
            bending = r.frequency[normal > 0.5 * np.max(size, axis=1)]
            d = np.max(np.abs(bending / plate[:len(bending)] - 1))
            show(f"M11 h/a={h} {name}", d, met=d <= limit)


def locking():
    for h in (0.1, 0.03, 0.01, 0.003, 0.001):
        exact = [w for w, _, _ in reference.cylinder_modes(range(1, 16, 2), range(0, 60, 2), h=h, length=2.0)[:4]]
        show(f"locking h/R={h}", "largest error of four at 8, 16, 32", np.array([np.max(np.abs(omega(solve_shell_modes(
            eighth(n, n, 2.0), thickness=h, held=EIGHTH, mode_count=4, **ONE)) / exact - 1)) for n in (8, 16, 32)]))


CASES = {f.__name__.upper(): f for f in (m1, m2, m3, m4, m5, m6, m7, m8, m8_ring, m9, m10, m11, locking)}

if __name__ == "__main__":
    for case in sys.argv[1:] or CASES:
        start = time.time()
        CASES[case.upper()]()
        print(f"  {case} {time.time() - start:.0f} s", flush=True)
