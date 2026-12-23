# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.buoyant_flow: relative_energy_balance measures the net enthalpy flow from the mixed mean temperature of
the fluid entering, so it is the same at any temperature level, and a balance above 1e-2 is warned.

An independent check found an open box of air at 300 K whose wall heat was 7 % missing with a
relative_energy_balance of 1e-5 and no warning: the scale held the gross enthalpy flow int rho_c T u . n at the
absolute level, which grows with the zero of temperature."""
import numpy as np
import pytest

import buoyant_flow_cases as cases
from galerkin.buoyant_flow import BALANCE_WARN, solve_buoyant_flow

# air near 300 K: rho, mu, k, rho_c, beta
AIR = (1.2, 1.8e-5, 0.026, 1200.0, 1 / 300)


def _inflow(speed):
    return lambda x, y: np.stack([0 * x, speed * 6 * (x / 0.02) * (1 - x / 0.02)], axis=-1)


def _open_box(level, rayleigh=1e5, inlet=None, n=3, speed=0.02, viscosity=AIR[1]):
    """A 20 mm square of air (n x n, corners split) with an open top: air enters through the bottom with a
    parabolic profile of mean ``speed`` m/s held at ``level`` K (``level + inlet`` with ``inlet``), the left wall
    takes in 1.3 W/m^2 (k x 1 K / L, gravity scaled to ``rayleigh`` on that 1 K); the right wall is held at ``level``
    K, or with ``inlet`` cooled by convection (h 10 W/(m^2 K)) to ``level`` K."""
    rho, mu, k, rho_c, beta = AIR
    g = rayleigh * (mu / rho) * (k / rho_c) / (beta * 0.02 ** 3)
    heat = (dict(prescribed_temperature={"right": level, "bottom": level}) if inlet is None else
            dict(prescribed_temperature={"bottom": level + inlet}, convection={"right": (10.0, level)}))
    return solve_buoyant_flow(cases.square(n, width=0.02, height=0.02), fluid_regions=("fluid",), mass_density=rho,
                              dynamic_viscosity=viscosity, isobaric_expansion_coefficient=beta, thermal_conductivity=k,
                              volumetric_heat_capacity=rho_c, reference_temperature=level,
                              gravitational_acceleration=(0.0, -g),
                              prescribed_velocity={"left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": _inflow(speed)},
                              inward_heat_flux={"left": k / 0.02}, **heat)


def _sum(rates):
    return 0.0 if rates is None else float(np.sum(rates))


def _missing(result):
    """|heat in - net enthalpy out| (W/m) from the heat result at a level near 0 K, where the enthalpy flow's level
    term is negligible, and the largest of the heat rates and the net enthalpy flow."""
    h = result.heat
    rates = [_sum(h.generated_heat_rate_per_depth), _sum(h.reaction_heat_rate_per_depth),
             -_sum(h.outward_prescribed_heat_rate_per_depth), -_sum(h.outward_convective_heat_rate_per_depth)]
    outflow = float(h.exterior_enthalpy_outflow_per_depth)
    return abs(sum(rates) - outflow), max(abs(x) for x in rates + [outflow])


def _warned(result):
    return [w for w in result.warnings if w.startswith("energy balance")]


def test_the_balance_of_an_open_box_is_the_same_at_300_k_and_warned():
    # air, Ra 1e5, 3 x 3: 7.1 % of the wall heat is missing (Taylor–Hood's -int rho_c T div u); at 0 K the balance
    # was 7.1e-2, at 300 K 1.3e-5, measured against the inflow's 144 W/m of enthalpy at the absolute level, and
    # neither warned. Registered: the same number to 1e-6 at both levels, warned above 1e-2
    cold, warm = _open_box(0.0), _open_box(300.0)
    missing, largest = _missing(cold)
    print(f"balance: open box, 0 K {cold.relative_energy_balance:.4e}, 300 K {warm.relative_energy_balance:.4e}; "
          f"missing {missing:.4e} W/m of the wall's {largest:.4e}")
    assert abs(warm.relative_energy_balance - cold.relative_energy_balance) <= 1e-6 * cold.relative_energy_balance
    assert cold.relative_energy_balance == pytest.approx(missing / largest, rel=1e-6)    # the wall heat sets the scale
    assert warm.relative_energy_balance > BALANCE_WARN
    for result in (cold, warm):
        assert len(_warned(result)) == 1, result.warnings


@pytest.mark.parametrize("inlet", [10.0, -10.0])
def test_an_inlet_far_from_the_wall_temperatures_still_reports_the_missing_heat(inlet):
    # the air enters 10 K hotter or colder than the walls (Ra 1e3 on the wall flux): the missing heat is 2.6 and 1.4
    # times the wall's heat. At 300 K the absolute enthalpy flow (149 and 139 W/m) made it 4.5e-4 and 2.7e-4 of the
    # scale. Measured from the mixed mean of the entering air the number is the same at 0 K and 300 K (to 1e-6), at
    # least a tenth of the missing heat over the largest heat rate (post hoc; with the hot inlet a backflow through
    # the top carries 1.2 W/m in and out, the largest term), and warned
    cold, warm = _open_box(0.0, rayleigh=1e3, inlet=inlet), _open_box(300.0, rayleigh=1e3, inlet=inlet)
    missing, largest = _missing(cold)
    print(f"balance: inlet {inlet:+g} K, 0 K {cold.relative_energy_balance:.4e}, 300 K "
          f"{warm.relative_energy_balance:.4e}; missing {missing:.4e} W/m, largest rate {largest:.4e}")
    assert abs(warm.relative_energy_balance - cold.relative_energy_balance) <= 1e-6 * cold.relative_energy_balance
    assert warm.relative_energy_balance >= 0.1 * missing / largest
    assert warm.relative_energy_balance <= missing / largest * (1 + 1e-9)
    assert len(_warned(warm)) == 1, warm.warnings


def test_an_isothermal_through_flow_at_300_k_stays_quiet():
    # every temperature 300 K: the enthalpy terms are rounding of 144 W/m, and the scale's floor (eps / 1e-10 of their
    # absolute size, so their rounding reads at most about 1e-10) keeps that rounding from reading as a missing heat
    # (2.0e-15 measured; the bound is post hoc)
    rho, mu, k, rho_c, beta = AIR
    result = solve_buoyant_flow(cases.square(3, width=0.02, height=0.02), fluid_regions=("fluid",), mass_density=rho,
                                dynamic_viscosity=mu, isobaric_expansion_coefficient=beta, thermal_conductivity=k,
                                volumetric_heat_capacity=rho_c, reference_temperature=300.0,
                                gravitational_acceleration=(0.0, -9.81),
                                prescribed_velocity={"left": (0.0, 0.0), "right": (0.0, 0.0), "bottom": _inflow(0.02)},
                                prescribed_temperature={"bottom": 300.0, "left": 300.0, "right": 300.0})
    print(f"balance: isothermal through-flow at 300 K {result.relative_energy_balance:.1e}")
    assert result.relative_energy_balance <= 1e-10 and not _warned(result)


@pytest.mark.parametrize("level", [0.0, 300.0])
def test_closed_side_heated_cavities_do_not_warn(level):
    # a closed cavity has no enthalpy flow through its walls: the balance is the side-heated cavity's (1.6e-15 and
    # 2.5e-15 here, 8 x 8, Ra 1e4), unchanged, and quiet
    _m, result = cases.cavity(8, 1e4, prescribed_temperature={"left": level + 1.0, "right": level},
                              reference_temperature=level + 0.5)
    print(f"balance: closed cavity at {level:g} K {result.relative_energy_balance:.1e}")
    assert result.relative_energy_balance <= 1e-12 and not _warned(result)


def test_the_balance_with_a_temperature_dependent_viscosity_is_measured_the_same_way():
    # the property-law path (galerkin.buoyant_flow's _VariableCoupled) shares the balance: the open box at 300 K with
    # Sutherland's viscosity (mu 1.8e-5 Pa s at 300 K) read 1.3e-5 and the cold inlet 2.7e-4, unwarned. A law has a
    # temperature range, so there is no 0 K case; the registered check is the constant path's: the number is the
    # missing heat over the largest term (here the wall's, and the convective heat's) to 1e-6, and it is warned
    from galerkin.property_laws import SutherlandLaw

    law = SutherlandLaw(reference_value=1.8e-5, reference_temperature=300.0, sutherland_temperature=110.4,
                        temperature_range=(250.0, 350.0))
    for kwargs in (dict(), dict(rayleigh=1e3, inlet=-10.0)):
        result = _open_box(300.0, viscosity=law, **kwargs)
        missing, largest = _missing(result)
        print(f"balance: open box with a viscosity law {kwargs}: {result.relative_energy_balance:.4e}, missing "
              f"{missing:.4e} W/m over {largest:.4e}; mu {result.dynamic_viscosity['fluid']}")
        assert result.dynamic_viscosity["fluid"][0] < result.dynamic_viscosity["fluid"][1]       # the law path
        assert result.relative_energy_balance == pytest.approx(missing / largest, rel=1e-6)
        assert len(_warned(result)) == 1, result.warnings
