# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Temperature-dependent thermal conductivity k(T) (package-private).

``ThermalConductivityModel`` (public through ``galerkin.thermal``) and ``ConductivityLaw``, which evaluates
k on each cell's mean nodal temperature (triangles in 2D, tetrahedra in 3D) for a model or a region table
of models and constants, with its derivative for the Newton tangent (``galerkin._heat_newton``). The 2D
and 3D, steady and transient heat solves read it here; internal, NumPy, consistent SI units.
"""
from collections.abc import Mapping
from contextlib import contextmanager
from dataclasses import dataclass

import numpy as np

from ._heat_newton import MaterialStateError
from .core.backend import is_live
from .core.checks import readonly_copy, real_array, real_value
from .mesh import refuse_untagged

__all__ = ["ConductivityLaw", "ThermalConductivityModel", "has_model"]


@dataclass(frozen=True)
class ThermalConductivityModel:
    """Vector k(T) callback in W/(m K) and its inclusive valid Kelvin interval.

    ``evaluate`` takes a read-only one-dimensional array of element-mean temperatures (K) and returns
    k > 0 of that shape; ``derivative`` (optional) returns dk/dT in W/(m K^2) on the same array. The
    solve evaluates k on each triangle's mean nodal temperature, once per triangle, after checking
    that its three nodes lie in ``temperature_range``; without ``derivative`` the Newton tangent uses
    central differences of ``evaluate`` (one-sided at the ends of the range). Callbacks must be
    deterministic and must not mutate their input. No clipping or extrapolation occurs.
    """
    evaluate: object
    temperature_range: tuple
    derivative: object = None

    def __post_init__(self):
        if not callable(self.evaluate):
            raise ValueError("evaluate must be a deterministic vector callback")
        if self.derivative is not None and not callable(self.derivative):
            raise ValueError("derivative must be None or a deterministic vector callback")
        bounds = real_array(self.temperature_range, "temperature_range")
        if bounds.shape != (2,) or not 0 <= bounds[0] < bounds[1]:
            raise ValueError("temperature_range requires 0 <= min < max in K")
        object.__setattr__(self, "temperature_range", tuple(map(float, bounds)))


def has_model(conductivity):
    """Whether ``conductivity`` is a ThermalConductivityModel or a region table holding one."""
    if isinstance(conductivity, ThermalConductivityModel):
        return True
    return isinstance(conductivity, Mapping) and any(isinstance(v, ThermalConductivityModel)
                                                     for v in conductivity.values())


#: central-difference step of dk/dT relative to max(1 K, |T|): eps**(1/3), the 2D Joule rule
_DIFFERENCE_STEP = np.finfo(float).eps**(1/3)


class ConductivityLaw:
    """k(T) per cell (triangle, or tetrahedron with ``cells=mesh.tets``) for a model or a region table of
    models and constants (NumPy); k is evaluated on each cell's mean nodal temperature."""

    def __init__(self, mesh, conductivity, cells=None):
        cells = np.asarray(mesh.triangles if cells is None else cells)
        self.cells = cells
        self.power = 1.0                             # below 1 only within ``softened``
        if isinstance(conductivity, Mapping):
            names = getattr(mesh, "region_names", None)
            regions = getattr(mesh, "regions", None)
            if names is None or regions is None:
                raise ValueError("thermal_conductivity per region needs mesh.regions and mesh.region_names")
            unknown = [k for k in conductivity if k not in names]
            missing = [n for n in names if n not in conductivity]
            if unknown or missing:
                raise ValueError(f"thermal_conductivity regions must match mesh.region_names exactly; missing "
                                 f"{missing}, unknown {unknown}")
            regions = np.asarray(regions)
            refuse_untagged(regions, "cells")
            self.groups = [(name, regions == i, conductivity[name]) for i, name in enumerate(names)]
        else:
            self.groups = [("all", slice(None), conductivity)]
        for name, _cells, law in self.groups:
            if isinstance(law, ThermalConductivityModel):
                continue
            value = real_value(law, f"thermal_conductivity[{name!r}]")
            if is_live(value):
                raise TypeError("a thermal conductivity model takes NumPy values only; a JAX or PyTorch value "
                                "is not supported with it")
            if tuple(value.shape) != () or not np.isfinite(float(value)) or float(value) <= 0:
                raise ValueError(f"thermal_conductivity[{name!r}] must be a finite scalar > 0")

    def models(self):
        return [(name, law) for name, _c, law in self.groups if isinstance(law, ThermalConductivityModel)]

    def models_with_cells(self):
        return [(name, cells, law) for name, cells, law in self.groups if isinstance(law, ThermalConductivityModel)]

    def admissible(self, temperature):
        for _name, cells, law in self.groups:
            if isinstance(law, ThermalConductivityModel):
                values = temperature[self.cells[cells]]
                lo, hi = law.temperature_range
                if values.size and (np.any(values < lo) or np.any(values > hi)):
                    return False
        return True

    def _means(self, temperature, cells, name, law):
        values = temperature[self.cells[cells]]
        lo, hi = law.temperature_range
        if values.size and (not np.all(np.isfinite(values)) or np.any(values < lo) or np.any(values > hi)):
            found = f"[{float(np.min(values))!r}, {float(np.max(values))!r}]"
            raise MaterialStateError(f"thermal conductivity model {name!r}: temperature {found} K outside "
                                     f"[{lo!r}, {hi!r}] K")
        return values.mean(axis=1)

    @staticmethod
    def _checked(values, shape, what):
        try:
            out = real_array(values, what)
        except (TypeError, ValueError) as exc:
            raise MaterialStateError(f"{what}: {exc}") from exc
        if out.shape != shape or not np.all(np.isfinite(out)):
            raise MaterialStateError(f"{what} must be finite with shape {shape}")
        return out

    @contextmanager
    def softened(self, power):
        """Within it every model's k(T) is k(T)^power k_0^(1 - power), k_0 its value in the middle of its range."""
        self.power = power
        try:
            yield
        finally:
            self.power = 1.0

    def _middle(self, name, law):
        lo, hi = law.temperature_range
        return float(self._checked(law.evaluate(readonly_copy(np.array([0.5*(lo+hi)]))), (1,),
                                   f"thermal conductivity of model {name!r}")[0])

    def values(self, temperature):
        """(M,) k at the element-mean temperatures."""
        k = np.empty(len(self.cells))
        for name, cells, law in self.groups:
            if not isinstance(law, ThermalConductivityModel):
                k[cells] = float(law)
                continue
            mean = self._means(temperature, cells, name, law)
            if not mean.size:
                continue
            out = self._checked(law.evaluate(readonly_copy(mean)), mean.shape,
                                f"thermal conductivity of model {name!r}")
            if np.any(out <= 0):
                raise MaterialStateError(f"thermal conductivity of model {name!r} must be > 0")
            k[cells] = out if self.power == 1.0 else out**self.power*self._middle(name, law)**(1.0-self.power)
        return k

    def slopes(self, temperature):
        """(M,) dk/dT at the element-mean temperatures (0 for a constant)."""
        if self.power != 1.0:
            power, softened = self.power, self.values(temperature)
            with self.softened(1.0):
                own = self.slopes(temperature)/self.values(temperature)
            self.power = power
            return power*softened*own
        d = np.zeros(len(self.cells))
        for name, cells, law in self.groups:
            if not isinstance(law, ThermalConductivityModel):
                continue
            mean = self._means(temperature, cells, name, law)
            if not mean.size:
                continue
            what = f"thermal conductivity derivative of model {name!r}"
            if law.derivative is not None:
                d[cells] = self._checked(law.derivative(readonly_copy(mean)), mean.shape, what)
                continue
            lo, hi = law.temperature_range
            step = _DIFFERENCE_STEP*np.maximum(1.0, np.abs(mean))
            up = np.minimum(mean+step, hi)
            down = np.maximum(mean-step, lo)
            k_up = self._checked(law.evaluate(readonly_copy(up)), mean.shape, what)
            k_down = self._checked(law.evaluate(readonly_copy(down)), mean.shape, what)
            d[cells] = (k_up-k_down)/(up-down)
        return d
