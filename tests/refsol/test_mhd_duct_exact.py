"""refsol.mhd_duct against a published table, against each other and against flow without a field."""
import math

import numpy as np
import pytest

from refsol.mhd_duct import hartmann_channel, mhd_duct, mhd_duct_with_thick_walls, mhd_pipe
from refsol.stokes3d import rectangular_duct

UNIT = dict(dynamic_viscosity=1.0, electrical_conductivity=1.0, pressure_gradient=1.0)

# Smolentsev et al., Fusion Eng. Des. (2015), Table I, analytic column: (Ha, c of the Hartmann walls, Q)
TABLE = [(500, 0.0, 7.680e-3), (5000, 0.0, 7.902e-4), (10000, 0.0, 3.965e-4), (15000, 0.0, 2.648e-4),
         (500, 0.01, 1.405e-3), (5000, 0.01, 1.907e-5), (10000, 0.01, 5.169e-6), (15000, 0.01, 2.425e-6)]


def duct(ha, walls, points=((0.0, 0.0),), **extra):
    return mhd_duct(points, **{**dict(length=(2.0, 2.0), magnetic_flux_density=ha,
                                      wall_sheet_conductance=walls), **UNIT, **extra})


@pytest.mark.parametrize("ha, c, published", TABLE)
def test_the_published_table_within_one_unit_of_its_last_digit(ha, c, published):
    digit = 10.0**(math.floor(math.log10(published))-3)
    assert abs(duct(ha, (c, 0.0)).volumetric_flow_rate-published) <= digit


@pytest.mark.parametrize("ha", [20, 200])
def test_the_two_series_agree_where_both_apply(ha):
    points = [(0.0, 0.0), (0.9, 0.3), (0.2, -0.95), (-0.97, 0.8)]
    one = duct(ha, (math.inf, 0.0), points)
    p = np.array(points)
    other = duct(ha, (math.inf, 1e-14), points, terms=200000)
    np.testing.assert_allclose(one.axial_velocity, other.axial_velocity, atol=1e-9*np.abs(one.axial_velocity).max())
    assert one.volumetric_flow_rate == pytest.approx(other.volumetric_flow_rate, rel=1e-9)
    np.testing.assert_allclose(duct(ha, (math.inf, 0.0), -p).axial_velocity, one.axial_velocity, rtol=1e-12)


def test_without_a_field_the_duct_is_poiseuille_flow():
    fluid = dict(dynamic_viscosity=1e-3, pressure_gradient=2.0)
    points = [(0.001, 0.002), (-0.007, 0.01)]
    flow = mhd_duct(points, electrical_conductivity=1e6, magnetic_flux_density=0.0,
                    wall_sheet_conductance=(0.0, 0.0), length=(0.02, 0.03), **fluid)
    plain = rectangular_duct(points, length=(0.02, 0.03), **fluid)
    np.testing.assert_allclose(flow.axial_velocity, plain.velocity, rtol=1e-7)
    assert flow.volumetric_flow_rate == pytest.approx(plain.volumetric_flow_rate, rel=1e-7)


@pytest.mark.parametrize("c", [0.0, 0.05, math.inf])
def test_a_wide_duct_approaches_the_channel(c):
    y = np.array([0.0, 0.4, 0.9, -0.99])
    channel = hartmann_channel(position=y, length=2.0, magnetic_flux_density=30.0, wall_sheet_conductance=c, **UNIT)
    wide = duct(30, (c, 0.0), np.column_stack([np.zeros(4), y]), length=(60.0, 2.0))
    np.testing.assert_allclose(wide.axial_velocity, channel.axial_velocity, rtol=2e-5)
    fine = np.linspace(-1, 1, 20001)
    profile = hartmann_channel(position=fine, length=2.0, magnetic_flux_density=30.0, wall_sheet_conductance=c, **UNIT)
    assert np.trapezoid(profile.axial_velocity, fine) == pytest.approx(channel.volumetric_flow_rate, rel=1e-5)


def thick(thickness, ratio, points=((0.0, 0.0),), ha=20.0, **extra):
    return mhd_duct_with_thick_walls(points, **{**dict(
        length=(2.0, 2.0), thickness=thickness, dynamic_viscosity=1.0, electrical_conductivity=(1.0, ratio/thickness),
        magnetic_flux_density=ha, pressure_gradient=1.0), **extra})


def test_thick_walls_approach_the_thin_wall_with_the_square_of_the_thickness():
    points = [(0.0, 0.0), (0.9, 0.3), (0.2, -0.95)]
    thin = duct(20, (0.1, 0.0), points)
    gaps = [thick(t, 0.1).volumetric_flow_rate-thin.volumetric_flow_rate for t in (0.1, 0.05, 0.025)]
    assert np.all(np.log2(np.array(gaps[:-1])/gaps[1:]) > 1.95)
    near = thick(1e-5, 0.1, points)
    np.testing.assert_allclose(near.axial_velocity, thin.axial_velocity, rtol=1e-6)
    assert near.potential_difference == pytest.approx(thin.potential_difference, rel=1e-6)


def test_the_wall_field_of_a_thick_wall_solves_its_equation():
    """Mode by mode: sinh in the wall, equal b and equal (1/sigma) db/dy at the interface, against the ratio used."""
    a, t, k = np.pi*(np.arange(5)+0.5), 0.3, 2.5
    inside, slope = np.sinh(a*t), -a*np.cosh(a*t)                        # b and db/dy at the interface, b(1+t) = 0
    np.testing.assert_allclose(-inside/(slope/k), k*np.tanh(a*t)/a)       # b + c db/dy = 0 on the liquid's side


def pipe(ha, wall, points=((0.0, 0.0),), **extra):
    return mhd_pipe(points, **{**dict(radius=1.0, magnetic_flux_density=ha, wall_sheet_conductance=wall), **UNIT,
                               **extra})


def test_a_pipe_without_field_and_its_equations():
    assert pipe(0.0, 0.0).volumetric_flow_rate == pytest.approx(np.pi/8, rel=3e-7)
    assert pipe(0.0, 0.0, [(0.3, 0.4)]).axial_velocity[0] == pytest.approx((1-0.25)/4, rel=3e-7)
    # no slip, symmetry, and the momentum equation where b is eliminated: (lap^2 - Ha^2 d2/dy2) U = 0
    rim = np.linspace(0, 2*np.pi, 13)
    for wall in (0.0, 0.1, math.inf):
        flow = pipe(20.0, wall, np.column_stack([np.sin(rim), np.cos(rim)]))
        assert np.abs(flow.axial_velocity).max() < 1e-6*pipe(20.0, wall).axial_velocity[0]
    mirrored = pipe(20.0, 0.1, [(0.3, 0.6), (-0.3, 0.6), (0.3, -0.6)]).axial_velocity
    np.testing.assert_allclose(mirrored, pipe(20.0, 0.1, [(0.3, 0.6)], terms=50).axial_velocity[0], rtol=1e-6)
    h, offsets = 0.05, np.arange(-2, 3)
    grid = np.array([(0.2+h*i, 0.3+h*j) for i in offsets for j in offsets])
    u = pipe(5.0, 0.1, grid).axial_velocity.reshape(5, 5)
    lap = (u[2:, 1:-1]+u[:-2, 1:-1]+u[1:-1, 2:]+u[1:-1, :-2]-4*u[1:-1, 1:-1])/h**2
    biharmonic = (lap[2, 1]+lap[0, 1]+lap[1, 2]+lap[1, 0]-4*lap[1, 1])/h**2
    bend = 25*(u[2, 3]+u[2, 1]-2*u[2, 2])/h**2
    assert biharmonic == pytest.approx(bend, rel=1e-2)


@pytest.mark.parametrize("wall, extrapolated", [(0.0, 1.110450e-1), (0.1, 4.8025e-2)])
def test_a_pipe_against_finite_differences(wall, extrapolated):
    """Own finite differences in polar coordinates, 40 to 160 rings: 1.110450e-1, and 4.801e-2 to 4.804e-2."""
    assert pipe(20.0, wall).volumetric_flow_rate == pytest.approx(extrapolated, rel=4e-4)


def test_refusals():
    with pytest.raises(ValueError, match="no series"):
        duct(20, (0.1, 0.1))
    with pytest.raises(ValueError, match="lie in the duct"):
        duct(20, (0.0, 0.0), [(1.1, 0.0)])
    with pytest.raises(ValueError, match="between the walls"):
        hartmann_channel(position=[1.5], length=2.0, magnetic_flux_density=1.0, wall_sheet_conductance=0.0, **UNIT)
    with pytest.raises(TypeError):
        duct("20 T", (0.0, 0.0))
    with pytest.raises(ValueError, match="up to Hartmann number 20"):
        pipe(21.0, 0.0)
    with pytest.raises(ValueError, match="lie in the pipe"):
        pipe(1.0, 0.0, [(0.8, 0.8)])
    with pytest.raises(ValueError, match="terms"):
        pipe(1.0, 0.0, terms=5)
    with pytest.raises(ValueError, match="lie in the liquid"):
        thick(0.1, 0.1, [(0.0, 1.05)])
