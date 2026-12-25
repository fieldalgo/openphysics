# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stiff layers that buckle on a soft one in short waves (``galerkin._face_wrinkling``)."""
import numpy as np
import pytest

from galerkin._face_wrinkling import wrinkling
from galerkin.kernels import face_wrinkling
from galerkin.laminated_plate import IsotropicPly, OrthotropicPly, laminate_stiffness, solve_laminated_plate
from galerkin.mesh import Mesh, parametric_shell_mesh
from galerkin.shell import solve_laminated_shell

SIDES = ("left", "right", "bottom", "top")
SKIN, CORE = 70e9, 70e6


def panel(core=CORE, skin=1e-3, depth=48e-3):
    face = IsotropicPly(thickness=skin, youngs_modulus=SKIN, poisson_ratio=0.33)
    return [face, IsotropicPly(thickness=depth, youngs_modulus=core, poisson_ratio=0.3), face]


def pushed(layers, force=1e7, angle=0.0):
    """The strain of a uniform compression along ``angle``, N/m."""
    c, s = np.cos(angle), np.sin(angle)
    return np.linalg.solve(laminate_stiffness(layers).extensional_stiffness, -force * np.array([c * c, s * s, c * s]))


def surface(n=12):
    return parametric_shell_mesh(lambda p: np.column_stack([p, 0.0 * p[:, 0]]), u_range=(0.0, 1.0), v_range=(0.0, 1.0), nx=n, ny=n)


@pytest.mark.parametrize("core, skin", [(70e6, 0.5e-3), (700e6, 1.5e-3)])
def test_a_thin_skin_on_a_deep_core_has_the_stress_of_the_closed_form(core, skin):
    """0.85 (E_f E_c G_c)^(1/3): the 0.91 of Hoff and Mautner is for a skin that is a beam and a core simpler than this one."""
    layers = panel(core, skin, 50e-3 - 2 * skin)
    strain = pushed(layers)
    found = wrinkling(layers, strain, np.zeros(3))
    stress = -found.factor * SKIN / (1 - 0.33**2) * (strain[0] + 0.33 * strain[1])
    assert stress == pytest.approx(0.855 * (SKIN * core * core / 2.6) ** (1 / 3), rel=0.02)
    assert found.assumed is None and 4 * skin < found.wave_length < 0.05


def test_the_values_of_a_second_writing():
    """The harmonic 3D solution of the study in the lab, 60 wave lengths: 0.0091236 and 0.14006 of 1 GPa mean stress."""
    for skin, core, exact in ((0.01, 7e7, 0.0091236), (0.03, 7e8, 0.14006)):
        layers = panel(core, skin * 0.05, (1 - 2 * skin) * 0.05)
        assert wrinkling(layers, pushed(layers, 1e9 * 0.05), np.zeros(3)).factor == pytest.approx(exact, rel=2e-3)


def test_the_direction_of_the_push_does_not_matter_where_the_plies_are_isotropic():
    layers = panel()
    factors = [wrinkling(layers, pushed(layers, angle=np.deg2rad(a)), np.zeros(3)).factor for a in (0.0, 20.0, 90.0)]
    assert factors == pytest.approx([factors[0]] * 3, rel=2e-3)


def test_a_turned_stack_pushed_along_its_turned_axis():
    core = OrthotropicPly(thickness=40e-3, youngs_modulus=(1e6, 1e6), poisson_ratio=0.3, shear_modulus=(1e6, 40e6, 20e6))
    found = []
    for turn in (0.0, 35.0):
        plies = [OrthotropicPly(thickness=t, youngs_modulus=e, poisson_ratio=0.3, shear_modulus=g, rotation=np.deg2rad(a + turn))
                 for t, e, g, a in ((1e-3, (140e9, 10e9), (5e9, 5e9, 3.5e9), 0.0), (40e-3, core.youngs_modulus, core.shear_modulus, 0.0),
                                    (1e-3, (140e9, 10e9), (5e9, 5e9, 3.5e9), 90.0))]
        found.append(wrinkling(plies, pushed(plies, 1e6, np.deg2rad(turn)), np.zeros(3)))
    assert found[0].factor == pytest.approx(found[1].factor, rel=0.01)
    assert found[0].assumed == pytest.approx(2 * 1.3 * 20e6)


def test_nothing_is_said_of_tension_a_small_load_or_a_solid():
    layers = panel()
    assert wrinkling(layers, pushed(layers, -1e7), np.zeros(3)) is None
    assert wrinkling(layers, pushed(layers, 1e3), np.zeros(3)) is None
    mesh = surface()
    flat = Mesh(mesh.nodes[:, :2], mesh.triangles, {}, mesh.boundary_edges)
    kw = dict(layers=[IsotropicPly(thickness=0.01, youngs_modulus=SKIN, poisson_ratio=0.3)] * 2, gauge_pressure=1e7,
              supports=dict.fromkeys(SIDES, "clamped"))
    assert face_wrinkling(flat, solve_laminated_plate(flat, **kw), kw) is None


def test_the_free_expansion_of_a_heated_sheet_is_no_stress():
    hot = [IsotropicPly(thickness=p.thickness, youngs_modulus=p.youngs_modulus, poisson_ratio=p.poisson_ratio, linear_expansion_coefficient=2e-5)
           for p in panel()]
    free = np.array([1.0, 1.0, 0.0]) * 2e-5 * 200.0
    assert wrinkling(hot, free, np.zeros(3), (200.0, 0.0)) is None
    held = wrinkling(hot, np.zeros(3), np.zeros(3), (200.0, 0.0))
    assert held.factor == pytest.approx(wrinkling(hot, -free, np.zeros(3)).factor, rel=1e-9)


def test_a_plate_and_a_flat_shell_find_the_same_load():
    """The skins of a pressed plate: the shell's facets have frames of their own, and its material axis is turned with the plies."""
    mesh = surface()
    flat = Mesh(mesh.nodes[:, :2], mesh.triangles, {}, mesh.boundary_edges)
    plate = dict(layers=panel(), gauge_pressure=3e5, supports=dict.fromkeys(SIDES, "clamped"), shear_correction_factor=None)
    shell = dict(layers=panel(), gauge_pressure=3e5, held=dict.fromkeys(SIDES, "clamped"), material_axis=(0.6, 0.8, 0.0), shear_correction_factor=None)
    one, two = (face_wrinkling(mesh_, solve(mesh_, **kw), kw) for mesh_, solve, kw in (
        (flat, solve_laminated_plate, plate), (mesh, solve_laminated_shell, shell)))
    assert one.factor == pytest.approx(two.factor, rel=0.02)
    # the largest moment is carried by the skins, 49 mm apart
    moment = np.abs(solve_laminated_plate(flat, **plate).moment_per_width).max()
    assert one.factor * moment / (0.049 * 1e-3) == pytest.approx(0.855 * (SKIN * CORE * CORE / 2.6) ** (1 / 3), rel=0.03)


def test_a_thin_stiff_ply_under_a_soft_one_sets_the_shortest_wave():
    """A 0.41 mm layer of 100 GPa under 2.16 mm of 0.11 GPa buckles in waves of 4.3 mm, half of the outer ply's four thicknesses."""
    layers = [IsotropicPly(thickness=t, youngs_modulus=e, poisson_ratio=0.3) for t, e in
              ((1.93e-3, 34e6), (1.65e-3, 100e9), (7.52e-3, 6.2e9), (0.41e-3, 100e9), (2.16e-3, 110e6))]
    strain = pushed(layers, 1e6)
    found = wrinkling(layers, strain, np.array([-2.0 * strain[0] / 6e-3, 0.0, 0.0]))
    print(found)
    assert 4.0e-3 < found.wave_length < 4.6e-3
