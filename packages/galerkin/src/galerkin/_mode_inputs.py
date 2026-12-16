# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Input checks shared by the public mode solvers (galerkin.waveguide, galerkin.stress_optic).

Package-private: moved verbatim from galerkin.waveguide so that galerkin.stress_optic reads them
without importing another module's private names.
"""

from __future__ import annotations

import numpy as np

from ._public import refuse_text
from .core.backend import is_live, to_numpy
from .core.checks import contains_live

__all__ = ["finite_real", "material", "wavenumber", "target"]


def finite_real(value, name, *, positive=False):
    """A finite real Python or NumPy number as float (``refuse_text`` first: a str is a TypeError)."""
    refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: a JAX or PyTorch value carries no derivative here; pass a number")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"{name} must be a finite real number" + (" > 0" if positive else "") + " in SI units")
    value = float(value)
    if not np.isfinite(value) or (positive and value <= 0):
        raise ValueError(f"{name} must be a finite real number" + (" > 0" if positive else "") + " in SI units")
    return value


def material(value, name, count):
    """A relative permittivity or permeability: a number, a (T,) array or a live value; text is a TypeError."""
    refuse_text(name, value)
    if is_live(value):
        return value
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a finite number or one per triangle")
    if isinstance(value, (int, float, complex, np.number)):
        if not np.isfinite(value):
            raise ValueError(f"{name} must be finite")
        return value
    if contains_live(value):
        raise TypeError(f"{name}: pass one JAX or PyTorch array, not a list of them")
    a = np.asarray(value)
    if a.dtype.kind not in "iufc" or a.shape not in ((), (count,)):
        raise ValueError(f"{name} must be a finite number or an array of one value per triangle, shape ({count},)")
    if not np.isfinite(a).all():
        raise ValueError(f"{name} must be finite")
    return a


def wavenumber(vacuum_wavelength, vacuum_angular_wavenumber):
    """k0 in rad/m from exactly one of the two: k0 = 2 pi / vacuum_wavelength."""
    refuse_text("vacuum_wavelength", vacuum_wavelength)
    refuse_text("vacuum_angular_wavenumber", vacuum_angular_wavenumber)
    if (vacuum_wavelength is None) == (vacuum_angular_wavenumber is None):
        raise ValueError("give exactly one of vacuum_wavelength (m) and vacuum_angular_wavenumber (rad/m)")
    name, value = (("vacuum_wavelength", vacuum_wavelength) if vacuum_wavelength is not None
                   else ("vacuum_angular_wavenumber", vacuum_angular_wavenumber))
    if is_live(value):
        number = to_numpy(value)
        if number.shape != () or number.dtype.kind not in "iuf" or not np.isfinite(number) or not number > 0:
            raise ValueError(f"{name} must be a finite real number > 0 in SI units")
    else:
        value = finite_real(value, name, positive=True)
    return 2 * np.pi / value if name == "vacuum_wavelength" else value


def target(value):
    refuse_text("target_effective_index", value)
    if contains_live(value):
        raise TypeError("target_effective_index only selects the modes and carries no derivative; pass a number")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, complex, np.number)) \
            or not np.isfinite(value) or not value.real > 0:
        raise ValueError("target_effective_index must be a finite number with a positive real part")
    return value
