# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Perforated and microperforated plates as a transfer impedance Z = (p1 - p2) / v_n, exp(-i omega t).

phi Z = Z_hole + beta Rs - i omega rho m_end, with phi the open share, Z_hole the exact impedance of a length of a long
round tube, Rs = sqrt(2 eta omega rho) / 2, and beta and m_end the friction and the mass of both ends of a hole. The plate
is used with ``interior_impedances`` of ``thermoviscous_acoustics.solve_boundary_layer_acoustics`` and of
``acoustics3d.solve_acoustic_pressure_3d``.

beta has no default: published values run from 1 to 8 and none holds for holes of every width. See
docs/packages/galerkin/perforated_plates.md.
"""
from collections.abc import Callable
from dataclasses import dataclass
import warnings

import numpy as np
from scipy.special import jve

from ._acoustics3d_common import complex_value
from ._public import refuse_text
from .core.checks import positive_real

__all__ = ["PerforatedPlate", "PerforatedPlateWarning", "computed_sharp_edge_end_mass_factor",
           "computed_sharp_edge_end_resistance_factor"]

#: Fok's series for the mass at the end of a hole in a round cell, in powers of sqrt(open share)
FOK = (1, -1.40925, 0, 0.33818, 0, 0.06793, -0.02287, 0.03015, -0.01641, 0.01729, -0.01248, 0.01205, -0.00985)
#: ten mean free paths of air at 1 atm (m): in a narrower hole the gas slips along the wall
NARROWEST_HOLE = 7e-7
#: the spacing of the holes over the wavelength above which a solve warns
LARGEST_SPACING = 0.1
#: the thickness of a plate over the wavelength of the sound in its holes above which a solve warns
LARGEST_THICKNESS = 0.1
#: x = hole_diameter sqrt(omega rho / (4 eta)) and open share of the runs behind the computed factors
COMPUTED_X, COMPUTED_SHARE = (0.3, 30.0), (0.01, 0.04)


class PerforatedPlateWarning(UserWarning):
    """A plate outside the range of its model."""


def _interaction(open_area_ratio):
    root = np.sqrt(open_area_ratio)
    return float(sum(c * root ** n for n, c in enumerate(FOK)))


def _in_range(name, value, limits, what):
    if not limits[0] * (1 - 1e-9) <= value <= limits[1] * (1 + 1e-9):
        warnings.warn(f"{name}: {what} = {value:.3g} is outside {limits[0]:g} to {limits[1]:g}, the runs behind this formula",
                      PerforatedPlateWarning, stacklevel=3)


def computed_sharp_edge_end_resistance_factor(*, perforation_constant):
    """beta of sharp-edged holes, computed with this package's thermoviscous solver: sqrt(3.458^2 + (12.788 / x)^2), x the
    ``perforation_constant`` hole_diameter sqrt(omega rho / (4 eta)).

    A formula fitted afterwards to runs of x 0.3 to 30, plate thickness 0.5 to 2 diameters and open share 1 to 4 %, within
    3 %; no measurement was compared. Warns outside that x."""
    refuse_text("perforation_constant", perforation_constant)
    x = positive_real(perforation_constant, "perforation_constant")
    _in_range("computed_sharp_edge_end_resistance_factor", x, COMPUTED_X, "perforation_constant")
    return float(np.hypot(3.458, 12.788 / x))


def computed_sharp_edge_end_mass_factor(*, perforation_constant, open_area_ratio):
    """The end mass over rho hole_diameter of sharp-edged holes, computed as
    ``computed_sharp_edge_end_resistance_factor`` is, within 2 %: 0.85 psi + 0.4708 / (1 + (x / 4.117)^1.502), psi Fok's
    interaction of neighbouring holes. Warns outside x 0.3 to 30 and an open share of 1 to 4 %."""
    refuse_text("perforation_constant", perforation_constant)
    refuse_text("open_area_ratio", open_area_ratio)
    x, share = positive_real(perforation_constant, "perforation_constant"), positive_real(open_area_ratio, "open_area_ratio")
    _in_range("computed_sharp_edge_end_mass_factor", x, COMPUTED_X, "perforation_constant")
    _in_range("computed_sharp_edge_end_mass_factor", share, COMPUTED_SHARE, "open_area_ratio")
    return float(0.85 * _interaction(share) + 0.4708 / (1 + (x / 4.117) ** 1.502))


def _factor(name, value, **arguments):
    """The number behind an end factor: itself, or what the callable gives for the keywords ``arguments``."""
    made = value(**arguments) if callable(value) else value
    at = f" at x = {arguments['perforation_constant']:.4g}" if callable(value) else ""
    if isinstance(made, (str, bytes, bool, np.bool_)) or np.ndim(made) or np.iscomplexobj(made):
        raise ValueError(f"{name}{at} must be one real number, not {made!r}")
    try:
        number = float(made)
    except (TypeError, ValueError):
        raise ValueError(f"{name}{at} must be one real number, not {made!r}") from None
    if not np.isfinite(number) or number < 0:
        raise ValueError(f"{name}{at} must be finite and not negative, not {number!r}")
    return number


def spacing(plate):
    """The side of the square of plate that holds one hole (m). For the solvers; not in ``__all__``."""
    return plate.hole_diameter * np.sqrt(np.pi / (4 * plate.open_area_ratio))


def hole_wavelength(plate, omega, density, speed):
    """The wavelength in a hole (m), shorter than outside where the walls slow the gas. For the solvers; not in ``__all__``."""
    b = np.sqrt(1j) * plate.hole_diameter * np.sqrt(omega * density / (4 * plate.dynamic_viscosity))
    return 2 * np.pi * speed / omega * float(np.sqrt(abs(1 - 2 * jve(1, b) / (b * jve(0, b)))))


def contact_impedance(plate, omega, density, excess_density, sides):
    """What absorbers that touch ``sides`` (1 or 2) of ``plate`` add to Z in a gas of ``density``. The gas that moves outside the
    holes there, half of 0.85 psi rho d for potential flow, has rho_absorber - rho (complex) more; ``excess_density`` is their sum.
    The friction of that end, half of beta Rs, goes: it is that of free gas on the face, and the absorber's density holds its own.
    For the solvers; not in ``__all__``."""
    x = plate.hole_diameter * np.sqrt(omega * density / (4 * plate.dynamic_viscosity))
    beta = _factor("end_resistance_factor", plate.end_resistance_factor, perforation_constant=x)
    moved = -1j * omega * excess_density * 0.425 * _interaction(plate.open_area_ratio) * plate.hole_diameter
    return (moved - sides * beta / 2 * np.sqrt(2 * plate.dynamic_viscosity * omega * density) / 2) / plate.open_area_ratio


def layer_impedance(where, given, omega, density, speed, stacklevel):
    """The complex Z of ``given``, one value of a solver's ``interior_impedances``: a number, or a PerforatedPlate in a gas of
    ``density`` and ``speed``, with a warning where it is outside its model. For the solvers; not in ``__all__``."""
    if isinstance(given, PerforatedPlate):
        frequency = omega / (2 * np.pi)
        if spacing(given) > LARGEST_SPACING * speed / frequency:
            warnings.warn(f"{where}: the holes are {spacing(given):.3g} m apart, over {LARGEST_SPACING:g} wavelengths: the plate is no "
                          "uniform surface for the sound", PerforatedPlateWarning, stacklevel=stacklevel + 1)
        wave = hole_wavelength(given, omega, density, speed)
        if given.plate_thickness > LARGEST_THICKNESS * wave * (1 + 1e-9):
            warnings.warn(f"{where}: the plate is {given.plate_thickness:.3g} m thick, {given.plate_thickness / wave:.3g} times the wavelength of the "
                          f"sound in its holes, {wave:.3g} m (at most {LARGEST_THICKNESS:g}): the model lets the gas in a hole move as one piece. "
                          "Is plate_thickness in metres?", PerforatedPlateWarning, stacklevel=stacklevel + 1)
        given = given.transfer_impedance(frequency=frequency, mass_density=density)
    z = complex_value(given, where)
    if z == 0 or z.real < 0:
        raise ValueError(f"{where} must be nonzero with a nonnegative real part (a negative one would feed power in; "
                         "without a jump leave it out)")
    return z


def absorber_contact(where, plate, omega, density, excess):
    """What the absorbers that touch ``plate`` add to its Z, by its ``porous_contact``, in a gas of ``density``. ``excess``
    (2, F): the complex density less the gas's on both sides of each piece of the plate. For the solvers; not in ``__all__``."""
    touching = bool(np.any(excess))
    if touching and plate.porous_contact is None:
        raise ValueError(f"{where}: the plate lies on a porous region. Give PerforatedPlate porous_contact=True when the absorber touches "
                         "it, which can multiply its resistance, or False when a gap of about a hole diameter or more is between them")
    if not plate.porous_contact:
        return 0.0
    if not touching:
        raise ValueError(f"{where} has porous_contact=True, and no porous region lies beside the plate")
    total, sides = excess.sum(axis=0), np.count_nonzero(excess, axis=0)          # Z is the same from both sides
    if np.any(np.abs(total - total[0]) > 1e-12 * np.abs(total).max()) or np.ptp(sides):
        raise ValueError(f"{where}: the absorbers beside the plate change along it, so it has no single impedance: give each part "
                         "a tag of its own")
    return contact_impedance(plate, omega, density, total[0], int(sides[0]))


@dataclass(frozen=True, init=False)
class PerforatedPlate:
    """A rigid plate with round holes: hole_diameter and plate_thickness (m), open_area_ratio (0 to 1), the gas's
    dynamic_viscosity (Pa s), and the ends of the holes.

    end_resistance_factor is beta, the friction of both ends over sqrt(2 eta omega rho) / 2: a number, or a callable such as
    ``computed_sharp_edge_end_resistance_factor``, called with the keyword perforation_constant = x = hole_diameter
    sqrt(omega rho / (4 eta)). Required. end_mass_factor is the mass of both ends over rho hole_diameter: a number, or a
    callable of the keywords perforation_constant and open_area_ratio. None is the literature's 0.85 psi, which is too small for x under about 10.

    porous_contact says whether a porous absorber beside the plate touches it: True puts the gas that moves outside the holes
    there into the absorber, False stands for a gap of about a hole diameter or more that the mesh leaves
    out. A plate beside a porous region needs one of them; ``transfer_impedance`` is without that part."""
    hole_diameter: float
    plate_thickness: float
    open_area_ratio: float
    dynamic_viscosity: float
    end_resistance_factor: float | Callable
    end_mass_factor: float | Callable | None = None
    porous_contact: bool | None = None

    def __init__(self, *, hole_diameter, plate_thickness, open_area_ratio, dynamic_viscosity, end_resistance_factor,
                 end_mass_factor=None, porous_contact=None):
        for name, value in (("hole_diameter", hole_diameter), ("plate_thickness", plate_thickness),
                            ("open_area_ratio", open_area_ratio), ("dynamic_viscosity", dynamic_viscosity)):
            refuse_text(name, value)
            object.__setattr__(self, name, positive_real(value, name))
        if not self.open_area_ratio < 1:
            raise ValueError(f"open_area_ratio is the open share of the plate, below 1, not {self.open_area_ratio:g}")
        for name, value in (("end_resistance_factor", end_resistance_factor), ("end_mass_factor", end_mass_factor)):
            refuse_text(name, value)
            if value is None and name == "end_resistance_factor":
                raise ValueError("end_resistance_factor has no default: published values run from 1 to 8")
            object.__setattr__(self, name, value if value is None or callable(value) else _factor(name, value))
        if porous_contact is not None and not isinstance(porous_contact, (bool, np.bool_)):
            raise ValueError(f"porous_contact must be True, False or None, not {porous_contact!r}")
        object.__setattr__(self, "porous_contact", None if porous_contact is None else bool(porous_contact))
        if self.hole_diameter < NARROWEST_HOLE:
            warnings.warn(f"hole_diameter, {self.hole_diameter:.3g} m, is under ten mean free paths of air at 1 atm: the gas slips "
                          "along the walls, which the model leaves out", PerforatedPlateWarning, stacklevel=2)

    def transfer_impedance(self, *, frequency, mass_density):
        """Z = (p1 - p2) / v_n in Pa s/m, complex, in a gas of ``mass_density`` (kg/m^3) at ``frequency`` (Hz), v_n the
        velocity averaged over the plate, from side 1 to side 2. Its real part is positive, a mass is negative imaginary."""
        for name, value in (("frequency", frequency), ("mass_density", mass_density)):
            refuse_text(name, value)
        w, rho = 2 * np.pi * positive_real(frequency, "frequency"), positive_real(mass_density, "mass_density")
        d, eta = self.hole_diameter, self.dynamic_viscosity
        x = d * np.sqrt(w * rho / (4 * eta))
        b = np.sqrt(1j) * x
        hole = -1j * w * rho * self.plate_thickness / (1 - 2 * jve(1, b) / (b * jve(0, b)))
        beta = _factor("end_resistance_factor", self.end_resistance_factor, perforation_constant=x)
        mass = (0.85 * _interaction(self.open_area_ratio) if self.end_mass_factor is None else
                _factor("end_mass_factor", self.end_mass_factor, perforation_constant=x, open_area_ratio=self.open_area_ratio))
        return complex((hole + beta * np.sqrt(2 * eta * w * rho) / 2 - 1j * w * rho * mass * d) / self.open_area_ratio)
