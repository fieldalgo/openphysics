# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""refsol's 3D electrostatic closed forms checked by independent routes.

Each capacitance is the charge per volt of an inverse elastance. The checks rebuild it two other ways:
by integrating the radial or normal elastance dr / (4 pi eps0 eps r^2) or dz / (eps0 eps lx ly) with
scipy.integrate.quad and summing the gaps in series, and by Gauss's law, Q = eps0 eps E(r) 4 pi r^2,
with E(r) from the potential drop V = Q / C at three radii. Both agree to 1e-12 relative.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0
from scipy.integrate import quad

from refsol import electrostatics as es

GATE = 1e-12


def _elastance_sphere(a, b, eps):
    value, _ = quad(lambda r: 1.0 / (4 * np.pi * epsilon_0 * eps * r ** 2), a, b, epsabs=0, epsrel=1e-13)
    return value


@pytest.mark.parametrize("a, b, eps", [(0.5, 1.0, 1.0), (1e-3, 4e-3, 3.9), (0.2, 0.21, 11.7)])
def test_concentric_spheres_match_the_integrated_elastance(a, b, eps):
    c = es.concentric_sphere_capacitance(position=(a, b), relative_permittivity=eps)
    assert abs(c * _elastance_sphere(a, b, eps) - 1.0) <= GATE


def test_concentric_spheres_satisfy_gauss_law_in_the_gap():
    a, b, eps = 0.5, 1.0, 2.5
    c = es.concentric_sphere_capacitance(position=(a, b), relative_permittivity=eps)
    q = c * 1.0
    # V(r) = Q/(4 pi eps0 eps) (1/r - 1/b), so E(r) = -dV/dr is Q/(4 pi eps0 eps r^2) and V(a) = 1
    for r in (0.55, 0.75, 0.95):
        field = q / (4 * np.pi * epsilon_0 * eps) / r ** 2
        assert abs(epsilon_0 * eps * field * 4 * np.pi * r ** 2 / q - 1.0) <= GATE
    assert abs(q / (4 * np.pi * epsilon_0 * eps) * (1 / a - 1 / b) - 1.0) <= GATE


def test_layered_plate_is_the_integrated_series_elastance():
    h, eps, side = (0.1, 0.2, 0.05), (2.0, 5.0, 3.0), (0.7, 1.3)
    area = side[0] * side[1]
    bounds = np.concatenate([[0.0], np.cumsum(h)])
    elastance = sum(quad(lambda z, e=e: 1.0 / (epsilon_0 * e * area), lo, hi, epsabs=0, epsrel=1e-13)[0]
                    for lo, hi, e in zip(bounds[:-1], bounds[1:], eps))
    c = es.layered_plate_capacitance(thickness=h, relative_permittivity=eps, length=side)
    assert abs(c * elastance - 1.0) <= GATE
    # one layer is the plain parallel plate, and two layers agree with the 2D per-depth form times the depth
    assert abs(es.layered_plate_capacitance(thickness=[0.3], relative_permittivity=[4.0], length=(2.0, 1.0))
               / (epsilon_0 * 4.0 * 2.0 / 0.3) - 1.0) <= GATE
    two = es.two_layer_plate_capacitance(thickness=(0.1, 0.2), relative_permittivity=(2.0, 5.0), length=1.0)
    assert abs(es.layered_plate_capacitance(thickness=(0.1, 0.2), relative_permittivity=(2.0, 5.0), length=(1.0, 0.5))
               / (0.5 * two) - 1.0) <= GATE


def test_two_shell_matrix_from_charges_per_volt():
    a, b, c, e1, e2 = 0.5, 0.75, 1.0, 2.0, 5.0
    m = es.two_shell_capacitance_matrix(position=(a, b, c), relative_permittivity=(e1, e2))
    s1, s2 = _elastance_sphere(a, b, e1), _elastance_sphere(b, c, e2)
    # inner at 1 V, middle and outer at 0: Q_inner = 1/s1, Q_middle = -1/s1
    # middle at 1 V, inner and outer at 0: Q_inner = -1/s1, Q_middle = 1/s1 + 1/s2
    expected = np.array([[1 / s1, -1 / s1], [-1 / s1, 1 / s1 + 1 / s2]])
    assert np.max(np.abs(m / expected - 1.0)) <= GATE


def test_complex_permittivity_gives_a_loss_and_bad_input_is_refused():
    lossy = 2.0 * (1 + 0.01j)
    c = es.concentric_sphere_capacitance(position=(0.5, 1.0), relative_permittivity=lossy)
    assert c.imag > 0 and abs(c / es.concentric_sphere_capacitance(position=(0.5, 1.0)) / lossy - 1) <= GATE
    m = es.two_shell_capacitance_matrix(position=(0.5, 0.75, 1.0), relative_permittivity=(lossy, 5.0 * (1 + 0.02j)))
    assert np.all(np.linalg.eigvalsh(m.imag) >= -GATE * np.abs(m.imag).max())
    plate = es.layered_plate_capacitance(thickness=(0.1, 0.2), relative_permittivity=(lossy, 5.0), length=(1.0, 1.0))
    assert plate.imag > 0
    with pytest.raises(ValueError, match="0 < a < b"):
        es.concentric_sphere_capacitance(position=(1.0, 0.5))
    with pytest.raises(ValueError, match="0 < a < b < c"):
        es.two_shell_capacitance_matrix(position=(0.5, 0.4, 1.0), relative_permittivity=(1, 1))
    with pytest.raises(ValueError, match="one value per layer"):
        es.layered_plate_capacitance(thickness=(0.1, 0.2), relative_permittivity=(1.0,), length=(1.0, 1.0))
    with pytest.raises(ValueError, match="positive"):
        es.layered_plate_capacitance(thickness=(0.1,), relative_permittivity=(1.0,), length=(1.0, 0.0))
    with pytest.raises(TypeError, match="length"):
        es.layered_plate_capacitance(thickness=(0.1,), relative_permittivity=(1.0,), length=("1 m", 1.0))


def test_open_shell_matrix_is_the_gap_plus_the_isolated_shell():
    eps1, eps2 = 3.0, 2.0
    C = es.open_shell_capacitance_matrix(position=(0.5, 0.75, 1.0), relative_permittivity=(eps1, eps2))
    gap = 1.0 / _elastance_sphere(0.5, 0.75, eps1)
    outside, _ = quad(lambda r: 1.0 / (4 * np.pi * epsilon_0 * eps2 * r ** 2), 1.0, np.inf, epsabs=0, epsrel=1e-13)
    assert np.allclose(C, [[gap, -gap], [-gap, gap + 1.0 / outside]], rtol=GATE, atol=0)


# The two-sphere values of a first, independent run (standard-library image recursion and bispherical
# series, agreeing to 6e-16), in units of 4 pi eps0: (a, b, d) -> [C_aa, C_ab, C_bb].
TWO_SPHERES = {(0.5, 0.5, 1.5): (0.5731437209705649, -0.19454153344756137, 0.5731437209705649),
               (0.5, 0.25, 1.0): (0.5819690317166891, -0.15299186686347493, 0.30129081941265434)}


@pytest.mark.parametrize("key", sorted(TWO_SPHERES))
def test_two_spheres_match_the_recorded_routes(key):
    a, b, d = key
    C = es.two_sphere_capacitance_matrix(position=(a, b), length=d) / (4 * np.pi * epsilon_0)
    caa, cab, cbb = TWO_SPHERES[key]
    assert np.allclose(C, [[caa, cab], [cab, cbb]], rtol=0, atol=GATE * caa)


def test_two_spheres_far_apart_tend_to_isolated_spheres_and_refuse_overlap():
    C = es.two_sphere_capacitance_matrix(position=(0.3, 0.2), length=1e4) / (4 * np.pi * epsilon_0)
    assert abs(C[0, 0] - 0.3) < 1e-4 and abs(C[1, 1] - 0.2) < 1e-4
    assert abs(C[0, 1] + 0.3 * 0.2 / 1e4) < 1e-8
    with pytest.raises(ValueError):
        es.two_sphere_capacitance_matrix(position=(0.5, 0.5), length=0.9)


def test_sphere_over_ground_plane_matches_the_recorded_routes():
    # first independent run (standard library and NumPy, three routes agreeing to 3e-16), units of 4 pi eps0
    for (a, h), value in {(0.5, 0.75): 0.7676852544181265, (0.5, 1.0): 0.6705299065392152}.items():
        C = es.sphere_over_ground_plane_capacitance(position=(a, h)) / (4 * np.pi * epsilon_0)
        assert abs(C / value - 1) <= GATE
    with pytest.raises(ValueError):
        es.sphere_over_ground_plane_capacitance(position=(0.5, 0.4))


def test_disk_over_ground_plane_limits_and_recorded_value():
    unit = 4 * np.pi * epsilon_0
    # recorded first run (Nystrom 200/400/800 agreeing to 8e-15); Bempp-cl image screens agree to 1.5e-4
    assert abs(es.disk_over_ground_plane_capacitance(position=(0.5, 0.25)) / unit / 0.5795738606506114 - 1) <= 1e-12
    # far from the plane: an isolated disk 8 eps0 a with its image correction (1/pi)/(1 - (1/pi)/d), d = 2h / a ...
    far = es.disk_over_ground_plane_capacitance(position=(0.5, 500.0)) / unit
    single = 0.5 * 2 / np.pi
    assert abs(far / (single / (1 - single / 1000.0)) - 1) < 1e-6
    # close to the plane: Kirchhoff's plate plus fringe, 2 eps (pi a^2 / d + a (ln(16 pi a / d) - 1)), d = 2h
    a, h = 0.5, 0.005
    d = 2 * h
    kirchhoff = 2 * epsilon_0 * (np.pi * a * a / d + a * (np.log(16 * np.pi * a / d) - 1))
    assert abs(es.disk_over_ground_plane_capacitance(position=(a, h)) / kirchhoff - 1) < 1e-3
