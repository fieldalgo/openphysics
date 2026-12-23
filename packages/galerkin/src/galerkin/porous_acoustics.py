# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Porous sound absorbers as equivalent fluids: a complex density and bulk modulus at each frequency.

Time dependence exp(-i omega t). Both are per unit of the material's TOTAL area and volume, so the velocity outside a
surface is continuous with the one inside and a mesh region can carry them like any other fluid.

- ``DelanyBazleyMiki``: one parameter, the airflow resistivity; a fit to fibrous materials (Miki, J. Acoust. Soc. Jpn.
  (E) 11, 19, 1990, eqs. 29-34).
- ``JohnsonChampouxAllard``: the pore geometry's parameters; with ``static_thermal_permeability`` the form of Lafarge,
  with ``frame_mass_density`` a limp frame, one without stiffness that moves with the air.

Used with ``porous_regions`` of ``acoustics3d.solve_acoustic_pressure_3d`` and
``thermoviscous_acoustics.solve_boundary_layer_acoustics``. See docs/packages/galerkin/porous_acoustics.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass
import warnings

import numpy as np

from ._public import refuse_text
from .core.checks import positive_real

__all__ = ["DelanyBazleyMiki", "JohnsonChampouxAllard", "PorousMaterialWarning", "frame_resonance_frequency"]

#: frequency over airflow resistivity (m^3/kg) of Miki's fitted data: a warning outside, a refusal where Re rho <= 0
MIKI_RANGE = (0.01, 1.0)
#: 1 + c^2 / (cp T0) above this is no gas, and an ambient temperature below this many kelvin was meant in degrees Celsius
LARGEST_GAS_HEAT_CAPACITY_RATIO = 1.70
COLDEST_GAS = 60.0
#: 8 eta alpha_inf / (sigma phi Lambda^2), 1 for round pores: a warning outside. The Cuenca foam of the tests has 1.5 and the 24 sets
#: identified for the foams of FOAM 02 have 0.05 to 2.8; a resistivity or a length in the wrong unit moves it by 1000 or more.
SHAPE_RANGE = (0.03, 30.0)
#: the Prandtl number of the gas: a warning outside. Gases have 0.6 to 1.1 and mixtures of light and heavy noble gases down to 0.2;
#: a conductivity in mW/(m K) or a heat capacity in kJ/(kg K) moves it by 1000.
PRANDTL_RANGE = (0.1, 3.0)
#: thermal over viscous static permeability, k0' sigma / eta, 1 for round pores: a warning outside. The FOAM 02 sets have 0.46 to 35,
#: and 0.14 to 580 where k0' is left to the thermal length; k0' or that length in the wrong unit moves it by 1e6 or more.
PERMEABILITY_RANGE = (0.05, 1e4)
#: relative difference between the gas a material was made with and the solver's above which a 2D solve warns
GAS_TOLERANCE = 1e-2
#: |k| h of an element in a porous region, k the material's wavenumber, above which a solve warns: linear, quadratic
LARGEST_MATERIAL_STEP = {1: 0.3, 2: 1.0}
#: -Im Z over Re Z of a thin layer on an absorber from which it is taken for a sheet with a mass
SHEET_RATIO = 10.0


class PorousMaterialWarning(UserWarning):
    """A porous material outside its model's range, or a mesh too coarse for it."""


def _positive(name, value):
    refuse_text(name, value)
    return positive_real(value, name)


class _Porous:
    def surface_impedance(self, *, frequency, mass_density, speed_of_sound, thickness):
        """The specific acoustic impedance (Pa s/m, complex) seen by sound arriving along the normal at a layer of
        ``thickness`` (m) on a rigid back: i Z cot(k thickness)."""
        rho, bulk = self.effective_fluid(frequency=frequency, mass_density=mass_density, speed_of_sound=speed_of_sound)
        k = 2 * np.pi * frequency * np.sqrt(rho / bulk)
        return complex(1j * np.sqrt(rho * bulk) / np.tan(k * _positive("thickness", thickness)))


@dataclass(frozen=True, init=False)
class DelanyBazleyMiki(_Porous):
    """A fibrous absorber by its airflow resistivity (Pa s/m^2) alone, the fit of Delany and Bazley as revised by Miki.

    Its density is unphysical (negative real part) at low frequency: refused below frequency / airflow_resistivity =
    0.0065 m^3/kg, warned below 0.01, where the fitted data end, and above 1."""
    airflow_resistivity: float

    def __init__(self, *, airflow_resistivity):
        object.__setattr__(self, "airflow_resistivity", _positive("airflow_resistivity", airflow_resistivity))

    def effective_fluid(self, *, frequency, mass_density, speed_of_sound):
        """(density in kg/m^3, bulk modulus in Pa), complex, per unit of total volume, in air of ``mass_density``
        (kg/m^3) and ``speed_of_sound`` (m/s) at ``frequency`` (Hz)."""
        f, rho0, c = (_positive(n, v) for n, v in (("frequency", frequency), ("mass_density", mass_density),
                                                   ("speed_of_sound", speed_of_sound)))
        x = f / self.airflow_resistivity
        ratio = 1 + (0.070 + 0.107j) * x ** -0.632                           # Z / (rho0 c)
        slow = 1 + (0.109 + 0.160j) * x ** -0.618                            # k c / omega
        if (ratio * slow).real <= 0:
            raise ValueError(f"frequency / airflow_resistivity = {x:.3g} m^3/kg is below 0.0065, where the density of the "
                             "Delany-Bazley-Miki fit has a negative real part: use JohnsonChampouxAllard")
        if not MIKI_RANGE[0] <= x <= MIKI_RANGE[1]:
            warnings.warn(f"frequency / airflow_resistivity = {x:.3g} m^3/kg is outside {MIKI_RANGE[0]:g} to {MIKI_RANGE[1]:g}, "
                          "the range of the Delany-Bazley-Miki fit", PorousMaterialWarning, stacklevel=2)
        return complex(rho0 * ratio * slow), complex(rho0 * c * c * ratio / slow)


@dataclass(frozen=True, init=False)
class JohnsonChampouxAllard(_Porous):
    """A porous material by its pores: porosity (0 to 1], airflow_resistivity (Pa s/m^2), tortuosity (>= 1), the viscous
    and thermal characteristic lengths (m), and the air's dynamic_viscosity (Pa s), thermal_conductivity (W/(m K)),
    specific_heat_capacity (J/(kg K)) and ambient_temperature (K).

    static_thermal_permeability (m^2) is Lafarge's extra parameter; without it porosity thermal_characteristic_length^2 / 8.
    frame_mass_density (kg/m^3), the bulk density of the dry frame, makes the frame limp; without it the frame is rigid."""
    porosity: float
    airflow_resistivity: float
    tortuosity: float
    viscous_characteristic_length: float
    thermal_characteristic_length: float
    dynamic_viscosity: float
    thermal_conductivity: float
    specific_heat_capacity: float
    ambient_temperature: float
    static_thermal_permeability: float = None
    frame_mass_density: float = None

    def __init__(self, *, porosity, airflow_resistivity, tortuosity, viscous_characteristic_length,
                 thermal_characteristic_length, dynamic_viscosity, thermal_conductivity, specific_heat_capacity,
                 ambient_temperature, static_thermal_permeability=None, frame_mass_density=None):
        values = dict(porosity=porosity, airflow_resistivity=airflow_resistivity, tortuosity=tortuosity,
                      viscous_characteristic_length=viscous_characteristic_length,
                      thermal_characteristic_length=thermal_characteristic_length, dynamic_viscosity=dynamic_viscosity,
                      thermal_conductivity=thermal_conductivity, specific_heat_capacity=specific_heat_capacity,
                      ambient_temperature=ambient_temperature)
        for name, value in values.items():
            object.__setattr__(self, name, _positive(name, value))
        for name, value in (("static_thermal_permeability", static_thermal_permeability),
                            ("frame_mass_density", frame_mass_density)):
            object.__setattr__(self, name, None if value is None else _positive(name, value))
        if self.porosity > 1:
            raise ValueError(f"porosity is a share of the volume, at most 1, not {self.porosity:g}")
        if self.tortuosity < 1:
            raise ValueError(f"tortuosity is at least 1, not {self.tortuosity:g}")
        if self.ambient_temperature < COLDEST_GAS:
            raise ValueError(f"ambient_temperature is in K; {self.ambient_temperature:g} K was perhaps given in degrees Celsius")
        if self.viscous_characteristic_length > self.thermal_characteristic_length:
            warnings.warn("viscous_characteristic_length is above thermal_characteristic_length, which no pore geometry "
                          "gives; fitted parameters sometimes do", PorousMaterialWarning, stacklevel=2)
        shape = 8 * self.dynamic_viscosity * self.tortuosity / (self.airflow_resistivity * self.porosity
                                                                * self.viscous_characteristic_length ** 2)
        if not SHAPE_RANGE[0] <= shape <= SHAPE_RANGE[1]:
            warnings.warn("8 dynamic_viscosity tortuosity / (airflow_resistivity porosity viscous_characteristic_length^2) = "
                          f"{shape:.3g}, 1 for round pores and 0.05 to 3 for measured foams: check the units (Pa s/m^2, m, Pa s)",
                          PorousMaterialWarning, stacklevel=2)
        prandtl = self.dynamic_viscosity * self.specific_heat_capacity / self.thermal_conductivity
        if not PRANDTL_RANGE[0] <= prandtl <= PRANDTL_RANGE[1]:
            warnings.warn(f"dynamic_viscosity specific_heat_capacity / thermal_conductivity = {prandtl:.3g}, 0.6 to 1.1 for gases: check "
                          "the units (Pa s, J/(kg K), W/(m K))", PorousMaterialWarning, stacklevel=2)
        ratio = self._thermal_permeability() * self.airflow_resistivity / self.dynamic_viscosity
        if not PERMEABILITY_RANGE[0] <= ratio <= PERMEABILITY_RANGE[1]:
            own = self.static_thermal_permeability is not None
            warnings.warn(("static_thermal_permeability" if own else "porosity thermal_characteristic_length^2 / 8") + f" is {ratio:.3g} "
                          "times dynamic_viscosity / airflow_resistivity, 1 for round pores and 0.1 to 600 for measured foams: check the "
                          f"units ({'m^2' if own else 'm'}, Pa s/m^2)", PorousMaterialWarning, stacklevel=2)

    def _thermal_permeability(self):
        given = self.static_thermal_permeability
        return self.porosity * self.thermal_characteristic_length ** 2 / 8 if given is None else given

    def effective_fluid(self, *, frequency, mass_density, speed_of_sound):
        """(density in kg/m^3, bulk modulus in Pa), complex, per unit of total volume, in a gas of ``mass_density``
        (kg/m^3) and ``speed_of_sound`` (m/s) at ``frequency`` (Hz)."""
        f, rho0, c = (_positive(n, v) for n, v in (("frequency", frequency), ("mass_density", mass_density),
                                                   ("speed_of_sound", speed_of_sound)))
        w, phi, sigma, eta = 2 * np.pi * f, self.porosity, self.airflow_resistivity, self.dynamic_viscosity
        gamma = 1 + c * c / (self.specific_heat_capacity * self.ambient_temperature)
        if gamma > LARGEST_GAS_HEAT_CAPACITY_RATIO:
            raise ValueError(f"speed_of_sound, specific_heat_capacity and ambient_temperature give a ratio of specific heats of "
                             f"{gamma:.3g}, which no gas has: the pores have to hold a gas")
        prandtl = eta * self.specific_heat_capacity / self.thermal_conductivity
        heat, turn = self._thermal_permeability(), self.tortuosity
        root = np.sqrt(1 - 4j * turn ** 2 * eta * rho0 * w / (sigma * self.viscous_characteristic_length * phi) ** 2)
        density = (rho0 * turn + 1j * phi * sigma / w * root) / phi
        root = np.sqrt(1 - 4j * heat ** 2 * prandtl * rho0 * w / (eta * phi ** 2 * self.thermal_characteristic_length ** 2))
        slowed = 1 + 1j * eta * phi / (w * prandtl * rho0 * heat) * root
        bulk = rho0 * c * c / phi / (gamma - (gamma - 1) / slowed)
        if self.frame_mass_density is not None:
            if self.frame_mass_density < rho0:
                warnings.warn(f"frame_mass_density, {self.frame_mass_density:.3g} kg/m^3, is below the gas's, {rho0:.3g} kg/m^3: "
                              "check the unit (kg/m^3)", PorousMaterialWarning, stacklevel=2)
            # Biot's inertia, a frame without stiffness
            total = self.frame_mass_density + phi * rho0
            density = (total * density - rho0 ** 2) / (total + density - 2 * rho0)
        return complex(density), complex(bulk)


def frame_resonance_frequency(*, thickness, frame_mass_density, youngs_modulus, poisson_ratio):
    """The first resonance (Hz) of the frame of a layer of ``thickness`` (m) that is bonded to a wall and free at its face:
    sqrt(P / frame_mass_density) / (4 thickness), P = E (1 - nu) / ((1 + nu) (1 - 2 nu)), in vacuum and without losses.

    Rigid and limp frames have no such resonance: with a stiff foam and this frequency in the band their absorption can be wrong
    by up to about 0.5."""
    nu = poisson_ratio
    refuse_text("poisson_ratio", nu)
    if isinstance(nu, (bool, np.bool_)) or not -1 < nu < 0.5:
        raise ValueError(f"poisson_ratio lies between -1 and 0.5, not {nu!r}")
    stiff = _positive("youngs_modulus", youngs_modulus) * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
    return float(np.sqrt(stiff / _positive("frame_mass_density", frame_mass_density)) / (4 * _positive("thickness", thickness)))


def lies_on(sides, cells):
    """Whether any of ``sides`` (S, d) is a side of one of ``cells`` (C, d + 1), node numbers. For the solvers; not in ``__all__``."""
    cells, d = np.asarray(cells), np.asarray(sides).shape[1]
    own = {tuple(sorted(s)) for s in np.asarray(sides).tolist()}
    near = cells[np.isin(cells, np.asarray(sides)).sum(axis=1) >= d]
    return any(tuple(sorted(c[:i] + c[i + 1:])) in own for c in near.tolist() for i in range(d + 1))


def moving_wall_text(region):
    """What a velocity-driven face on ``region`` means for a frame that is rigid or limp. For the solvers; not in ``__all__``."""
    return (f"it drives the porous region {region!r}, whose model has a frame that does not follow a wall. If this is a wall that vibrates "
            "with the absorber on it, the frame moves too and can ring: the sound was found 1 dB off for soft wool and 10 dB or more for "
            "stiff foam. For gas that enters the absorber there is nothing to change")


def sheet_text(region):
    """The same for a thin layer whose impedance is a mass."""
    return (f"it is a mass on the porous region {region!r}. If it is a film or sheet bonded to the absorber, it sits on the spring of the "
            "frame, which a rigid or limp frame leaves out: the absorption was found up to 0.9 off, for soft wool too. For a sheet that "
            "touches it loosely, or with a gap, there is nothing to change")


def region_fluids(porous_regions, regions, region_names, longest_edge, frequency, fluid, order, stacklevel):
    """{region name: (cells, rho, K)} of a solver's ``porous_regions``, checked, with the mesh warning.

    ``fluid(cells)`` is the (mass density, speed of sound) of the air there and ``longest_edge(cells)`` the longest element
    edge; ``stacklevel`` makes the warnings point at the solver's caller. A name that several regions share means all of
    them. For the solvers; not in ``__all__``."""
    if not isinstance(porous_regions, Mapping):
        raise ValueError("porous_regions must map region names to porous materials")
    if regions is None or region_names is None:
        raise ValueError("porous_regions needs a mesh with regions and region_names")
    names, out = list(region_names), {}
    for name, material in porous_regions.items():
        if not isinstance(material, _Porous):
            raise ValueError(f"porous_regions[{name!r}] must be a DelanyBazleyMiki or a JohnsonChampouxAllard")
        if name not in names:
            raise ValueError(f"porous_regions: unknown region {name!r}; the mesh has {names}")
        cells = np.flatnonzero(np.isin(regions, [i for i, other in enumerate(names) if other == name]))
        if not len(cells):
            warnings.warn(f"porous_regions: region {name!r} has no elements, so its material is not used", PorousMaterialWarning,
                          stacklevel=stacklevel)
            continue
        rho0, c = fluid(cells)
        rho, bulk = material.effective_fluid(frequency=frequency, mass_density=rho0, speed_of_sound=c)
        k = abs(2 * np.pi * frequency * np.sqrt(rho / bulk))
        step, limit = longest_edge(cells), LARGEST_MATERIAL_STEP[order]
        if k * step > limit * (1 + 1e-9):
            warnings.warn(f"the longest edge in porous region {name!r}, {step:.3g} m, is {k * step:.3g} times 1/|k| of the "
                          f"material, {1 / k:.3g} m (at most {limit:g} for elements of order {order}): use edges of at most "
                          f"{limit / k:.3g} m there", PorousMaterialWarning, stacklevel=stacklevel)
        out[name] = (cells, rho, bulk)
    return out
