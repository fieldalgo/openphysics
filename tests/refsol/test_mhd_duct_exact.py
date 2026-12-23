"""refsol.mhd_duct against a published table, against each other and against flow without a field."""
import math

import numpy as np
import pytest

from refsol.mhd_duct import hartmann_channel, mhd_duct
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


def test_refusals():
    with pytest.raises(ValueError, match="no series"):
        duct(20, (0.1, 0.1))
    with pytest.raises(ValueError, match="lie in the duct"):
        duct(20, (0.0, 0.0), [(1.1, 0.0)])
    with pytest.raises(ValueError, match="between the walls"):
        hartmann_channel(position=[1.5], length=2.0, magnetic_flux_density=1.0, wall_sheet_conductance=0.0, **UNIT)
    with pytest.raises(TypeError):
        duct("20 T", (0.0, 0.0))
