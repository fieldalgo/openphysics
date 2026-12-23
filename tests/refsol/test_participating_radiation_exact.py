# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact solutions of radiation in a participating slab and square (refsol.participating_radiation)."""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from refsol.participating_radiation import (conduction_radiation_slab, equilibrium_slab, isothermal_slab_flux,
                                            isothermal_square_flux)

#: B. Rutily, L. Chevallier, J. Pelkowski, "K. Schwarzschild's problem in radiation transfer theory" (2006),
#: arXiv astro-ph/0601340, Table 1: optical thickness, depth, source function
TABLE = [(0.1, 0.0, 0.5710110310), (0.1, 0.02, 0.5397404273), (0.5, 0.0, 0.6873318619), (0.5, 0.1, 0.6034439404),
         (1.0, 0.0, 0.7581464585), (1.0, 0.1, 0.6945631359), (1.0, 0.3, 0.5941703217), (10.0, 0.0, 0.9494478780),
         (10.0, 2.0, 0.7628978526), (10.0, 4.0, 0.5875728676)]


@pytest.mark.parametrize("tau", [0.1, 0.5, 1.0, 10.0])
def test_the_equilibrium_slab_converges_to_the_published_table(tau):
    errors = []
    for intervals in (100, 200):
        slab = equilibrium_slab(optical_thickness=tau, intervals=intervals)
        errors.append(max(abs(np.interp(depth, slab.depth, slab.emissive_power)-value)
                          for t, depth, value in TABLE if t == tau))
    assert errors[1] <= 3e-5 and 3 <= errors[0]/errors[1] <= 5.5


def test_the_flux_agrees_with_the_textbook_to_its_last_digits():
    # Howell et al., Thermal Radiation Heat Transfer, 7th ed., on-line appendix Table C.1, "Text Table 11.2":
    # 0.8491, 0.7458, 0.6672, 0.5532, 0.4572, 0.3900, 0.3016; the solution is up to 2.1e-4 above them
    for tau, printed in ((0.2, 0.8491), (0.4, 0.7458), (0.6, 0.6672), (1.0, 0.5532), (1.5, 0.4572), (2.0, 0.3900),
                         (3.0, 0.3016)):
        assert 0 <= equilibrium_slab(optical_thickness=tau).flux-printed <= 3e-4


def test_grey_walls_add_their_resistances():
    black = equilibrium_slab(optical_thickness=1.0, intervals=100)
    grey = equilibrium_slab(optical_thickness=1.0, emissivity=(0.5, 0.25), intervals=100)
    assert 1/grey.flux == pytest.approx(1/black.flux+1+3, rel=1e-12)
    # each wall's jump grows by its resistance times the flux
    assert grey.emissive_power[-1]-grey.flux*3 == pytest.approx(black.emissive_power[-1]*grey.flux/black.flux)


def test_the_isothermal_square_between_its_limits():
    # thin: the flux is the mean chord; thick: 1 away from the corners
    assert isothermal_square_flux(optical_side=60.0, position=0.5) == pytest.approx(1.0, abs=1e-9)
    x, w = np.polynomial.legendre.leggauss(60)
    mean = sum(v/2*isothermal_square_flux(optical_side=1e-4, position=(a+1)/2) for a, v in zip(x, w))
    assert mean/1e-4 == pytest.approx(1.0, abs=2e-3)        # 4 kappa A over the perimeter
    assert isothermal_slab_flux(optical_thickness=1e-6)/2e-6 == pytest.approx(1.0, abs=1e-5)


def test_the_coupled_slab_between_its_limits():
    common = dict(length=1.0, absorption_coefficient=0.4, scattering_coefficient=0.6, temperature=(1000.0, 500.0),
                  intervals=80)
    conducting = conduction_radiation_slab(thermal_conductivity=1e9, **common)
    assert conducting.heat_flux == pytest.approx(5e11, rel=1e-5)
    radiating = conduction_radiation_slab(thermal_conductivity=1e-2, **common)
    equilibrium = equilibrium_slab(optical_thickness=1.0, intervals=80).flux*SIGMA*(1000.0**4-500.0**4)
    assert radiating.heat_flux == pytest.approx(equilibrium, rel=1e-2)


def test_refusals():
    with pytest.raises(ValueError, match="optical_thickness"):
        isothermal_slab_flux(optical_thickness=0.0)
    with pytest.raises(ValueError, match="position"):
        isothermal_square_flux(optical_side=1.0, position=1.5)
    with pytest.raises(ValueError, match="scattering_coefficient"):
        conduction_radiation_slab(length=1.0, absorption_coefficient=1.0, scattering_coefficient=-1.0,
                                  thermal_conductivity=1.0, temperature=(2.0, 1.0))
    with pytest.raises(ValueError, match="emissivity"):
        equilibrium_slab(optical_thickness=1.0, emissivity=(1.0, 1.5))
    with pytest.raises(TypeError, match="optical_thickness"):
        equilibrium_slab(optical_thickness="1")
