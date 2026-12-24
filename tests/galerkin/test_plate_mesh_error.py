# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The mesh error estimated from one plate solve (``galerkin._plate_mesh_error``) against closed forms."""
import math

import numpy as np
import pytest

from galerkin import rectangle_mesh
from galerkin.kernels import plate_mesh_error, plate_output_error, plate_point_force_error
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, solve_laminated_plate
from galerkin.mindlin_plate import solve_mindlin_plate
from galerkin.plate_shell_buckling import solve_plate_buckling
from galerkin.plate_shell_modes import solve_plate_modes

E, NU = 2.0e11, 0.3
PINNED = {side: "simply_supported" for side in ("left", "right", "bottom", "top")}


def _mesh(a, b, nx, ny):
    return rectangle_mesh(a, b, nx, ny)


def _plate(mesh, thickness, nu, supports):
    kw = dict(youngs_modulus=E, poisson_ratio=nu, thickness=thickness, gauge_pressure=1.0, supports=supports)
    result = solve_mindlin_plate(mesh, **kw)
    return result, plate_mesh_error(mesh, result, kw)[0]


@pytest.mark.parametrize("cells", [8, 16])
def test_a_square_plate_against_its_series(cells):
    a, t = 1.0, 0.01
    result, parts = _plate(_mesh(a, a, cells, cells), t, NU, PINNED)
    d, g = E * t ** 3 / 12.0 / (1.0 - NU ** 2), 5.0 / 6.0 * E / 2.0 / (1.0 + NU) * t
    work = centre = 0.0
    for m in range(1, 60, 2):
        for n in range(1, 60, 2):
            r, q = math.pi ** 2 * (m * m + n * n), 16.0 / math.pi ** 2 / m / n
            term = q * (1.0 / (d * r * r) + 1.0 / (g * r))
            work += q * term / 4.0
            centre += (-1) ** ((m + n) // 2 - 1) * term
    # the work of the load, and the deflection at the vertices, which the third part does not enter
    assert parts.sum() == pytest.approx(2.0 * result.strain_energy / work - 1.0, abs=0.1 * np.abs(parts).sum())
    error = np.abs(result.deflection).max() / centre - 1.0
    assert error == pytest.approx(2.0e-2 * (8 / cells) ** 2, rel=0.1)
    assert parts[[0, 1, 3]].sum() == pytest.approx(error, rel=0.2)


def test_long_cells_are_seen():
    # a strip between simple supports, bent along its short cells while the cells are 14 times as long across
    length, width, t = 0.1, 1.0, 0.0154
    result, parts = _plate(_mesh(width, length, 14, 20), t, 0.0, {"bottom": "simply_supported_soft", "top": "simply_supported_soft"})
    work = width * (length ** 5 / 120.0 / (E * t ** 3 / 12.0) + length ** 3 / 12.0 / (5.0 / 6.0 * E / 2.0 * t))
    exact = 1.0 - work / (2.0 * result.strain_energy)
    assert exact > 0.05
    assert parts.sum() == pytest.approx(exact, rel=0.35)
    _, square = _plate(_mesh(width, length, 100, 10), t, 0.0, {"bottom": "simply_supported_soft", "top": "simply_supported_soft"})
    assert abs(square.sum()) < 0.01


def test_a_twisted_thick_plate_whose_edge_layer_is_not_resolved():
    # two adjacent free sides: the plate twists, and the twisting moment at them drops over a third of the thickness
    kw = dict(youngs_modulus=E, poisson_ratio=0.04, thickness=0.13, gauge_pressure=1.0,
              supports={"right": "simply_supported_soft", "top": "simply_supported"})
    runs = {n: solve_mindlin_plate(_mesh(1.0, 2.6, n, n), **kw) for n in (6, 48)}
    off = 1.0 - runs[48].strain_energy / runs[6].strain_energy
    parts = plate_mesh_error(_mesh(1.0, 2.6, 6, 6), runs[6], kw)[0]
    assert off < -0.03 and parts[3] < -0.03
    assert parts.sum() == pytest.approx(off, abs=0.03)
    assert abs(plate_mesh_error(_mesh(1.0, 2.6, 48, 48), runs[48], kw)[0]).sum() < 0.01


def test_frequencies_and_load_factors():
    a, t, rho, mesh = 1.0, 0.005, 7800.0, _mesh(1.0, 1.0, 10, 10)
    kw = dict(youngs_modulus=E, poisson_ratio=NU, thickness=t, supports=PINNED, mode_count=4)
    d, g = E * t ** 3 / 12.0 / (1.0 - NU ** 2), 5.0 / 6.0 * E / 2.0 / (1.0 + NU) * t
    waves = np.sort([math.pi ** 2 * (m * m + n * n) / a ** 2 for m in (1, 2, 3) for n in (1, 2, 3)])[:4]
    exact = d * waves ** 2 / (1.0 + d / g * waves) / (rho * t)               # rotary inertia: 1e-4 here
    modes = solve_plate_modes(mesh, mass_density=rho, **kw)
    error = (2.0 * math.pi * modes.frequency) ** 2 / exact - 1.0
    parts = plate_mesh_error(mesh, modes, {**kw, "mass_density": rho})
    assert np.abs(error).max() > 0.02
    assert np.allclose(parts.sum(1), error, atol=0.35 * np.abs(error).max())
    kw["mode_count"], kw["membrane_force_per_width"] = 1, (-1.0, -1.0, 0.0)
    buckled = solve_plate_buckling(mesh, **kw)
    exact = d * waves[0] / (1.0 + d / g * waves[0])
    parts = plate_mesh_error(mesh, buckled, kw)
    assert parts.sum() == pytest.approx(buckled.load_factor[0] / exact - 1.0, abs=0.01)


def test_a_laminate_of_one_material_is_the_isotropic_plate():
    mesh, t = _mesh(1.0, 0.7, 6, 5), 0.02
    result, parts = _plate(mesh, t, NU, PINNED)
    shear = E / 2.0 / (1.0 + NU)
    ply = OrthotropicPly(youngs_modulus=(E, E), poisson_ratio=NU, shear_modulus=(shear,) * 3, thickness=t / 2.0)
    kw = dict(layers=[ply, ply], gauge_pressure=1.0, supports=PINNED)
    laminate = solve_laminated_plate(mesh, **kw)
    assert laminate.deflection == pytest.approx(result.deflection, rel=1e-9)
    assert np.allclose(plate_mesh_error(mesh, laminate, kw)[0], parts, atol=1e-9)


def test_a_free_unsymmetric_laminate_under_a_temperature_has_no_error():
    # it bends to a constant curvature, which the element holds exactly, and its free edges carry no moment
    ply = dict(youngs_modulus=(1.4e11, 9e9), poisson_ratio=0.3, shear_modulus=(5e9, 5e9, 3e9), thickness=1e-3,
               linear_expansion_coefficient=(1e-7, 3e-5))
    mesh = _mesh(0.2, 0.1, 6, 3)
    kw = dict(layers=[OrthotropicPly(rotation=math.radians(a), **ply) for a in (30.0, -30.0, 90.0)],
              temperature_change=-100.0, temperature_gradient=2e3)
    result = solve_laminated_plate(mesh, held={0: ("deflection", "rotation_x", "rotation_y", "displacement_x", "displacement_y"),
                                               1: ("displacement_y",)}, **kw)
    assert np.abs(result.curvature[:, 2]).min() > 1e-3
    assert np.abs(plate_mesh_error(mesh, result, kw)).max() < 1e-9


def test_what_values_at_vertices_and_centroids_lose():
    # an odd number of cells has no vertex at the middle of a square plate, where the deflection is largest
    kw = dict(youngs_modulus=E, poisson_ratio=NU, thickness=0.01, gauge_pressure=1.0, supports=PINNED)
    runs = {n: solve_mindlin_plate(_mesh(1.0, 1.0, n, n), **kw) for n in (7, 32)}
    top = {n: np.abs(r.deflection).max() for n, r in runs.items()}
    peak, moments = plate_output_error(_mesh(1.0, 1.0, 7, 7), runs[7], kw)
    found = plate_mesh_error(_mesh(1.0, 1.0, 7, 7), runs[7], kw)[0, [0, 1, 3]].sum() - peak
    assert peak > 0.03 and found == pytest.approx(top[7] / top[32] - 1.0, abs=0.02)
    assert -0.06 < moments < -0.01
    peak, moments = plate_output_error(_mesh(1.0, 1.0, 32, 32), runs[32], kw)
    assert abs(peak) < 1e-6 and -0.003 < moments < 0.0


def test_a_temperature_of_a_symmetric_laminate_leaves_the_estimate_alone():
    # the plate of the review: its deflection does not depend on the temperature, its strain energy does by far
    plies = [OrthotropicPly(thickness=0.0025, youngs_modulus=(140e9, 9e9), poisson_ratio=0.3,
                            shear_modulus=(5e9, 5e9, 3e9), linear_expansion_coefficient=(1e-7, 3e-5),
                            rotation=math.radians(t)) for t in (0, 90, 90, 0)]
    mesh = rectangle_mesh(1.0, 1.0, 16, 16)
    given = dict(layers=plies, supports={s: "clamped" for s in ("left", "right", "bottom", "top")},
                 membrane_supports={"left": "fixed"}, gauge_pressure=1e3)
    cold = {**given, "temperature_change": -100.0}
    one, two = solve_laminated_plate(mesh, **given), solve_laminated_plate(mesh, **cold)
    assert two.strain_energy > 500.0 * one.strain_energy
    assert plate_mesh_error(mesh, two, cold) == pytest.approx(plate_mesh_error(mesh, one, given), rel=1e-6)
    assert plate_mesh_error(mesh, one, given).sum() > 0.03


def test_a_plate_bent_by_a_temperature_gradient_alone_is_judged():
    plies = [IsotropicPly(thickness=0.005, youngs_modulus=70e9, poisson_ratio=0.3, linear_expansion_coefficient=2e-5)] * 2
    held = {"supports": {s: "simply_supported" for s in ("left", "right", "bottom", "top")},
            "membrane_supports": {"left": "fixed"}}
    off = []
    for n in (4, 32):
        mesh, given = rectangle_mesh(1.0, 1.0, n, n), dict(layers=plies, temperature_gradient=100.0, **held)
        off.append(abs(plate_mesh_error(mesh, solve_laminated_plate(mesh, **given), given).sum()))
    assert off[1] < off[0] / 16.0 and off[0] > 0.005
    clamped = {**held, "supports": {s: "clamped" for s in held["supports"]}}
    mesh, given = rectangle_mesh(1.0, 1.0, 4, 4), dict(layers=plies, temperature_gradient=100.0, **clamped)
    assert not np.any(plate_mesh_error(mesh, solve_laminated_plate(mesh, **given), given))                # it stays flat


def test_what_a_point_force_loses_beside_it():
    # a clamped square, Kirchhoff: w = 0.005612 P a^2/D under the force; the recovered part sees half of what is lost, with this it is all
    t, d = 1e-3, E * 1e-9 / 12.0 / (1.0 - NU ** 2)
    for cells in (8, 16):
        mesh = _mesh(1.0, 1.0, cells, cells)
        middle = int(np.argmin(np.linalg.norm(mesh.nodes - 0.5, axis=1)))
        kw = dict(youngs_modulus=E, poisson_ratio=NU, thickness=t, force={middle: 1.0}, supports=dict.fromkeys(PINNED, "clamped"))
        result = solve_mindlin_plate(mesh, **kw)
        ((vertex, short, growth),) = plate_point_force_error(mesh, result, kw)
        w = float(result.deflection[middle])
        off = w - 0.005612 / d
        recovered = float(plate_mesh_error(mesh, result, kw)[0].sum()) * w
        assert vertex == middle and recovered < 0.55 * off < off < recovered + short < 1.35 * off
        assert short == pytest.approx(0.04 / cells ** 2 / d) and growth < 1e-3 * w


def test_a_point_force_on_a_side_and_at_a_corner():
    mesh = _mesh(1.0, 1.0, 4, 4)
    at = [int(np.argmin(np.linalg.norm(mesh.nodes - p, axis=1))) for p in ((0.5, 0.5), (1.0, 0.5), (1.0, 1.0))]
    kw = dict(youngs_modulus=E, poisson_ratio=NU, thickness=0.2, force=dict.fromkeys(at, 1.0), supports={"left": "clamped"})
    found = plate_point_force_error(mesh, solve_mindlin_plate(mesh, **kw), kw)
    assert [short > 0.0 for _, short, _ in found] == [True, False, False]
    shear = 5.0 / 6.0 * E / 2.0 / (1.0 + NU) * 0.2
    assert [g * shear / math.log(2.0) for _, _, g in found] == pytest.approx([1 / (2 * math.pi), 1 / math.pi, 2 / math.pi])
