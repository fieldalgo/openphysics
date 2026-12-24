# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Temperature laws of a material property: a value of T (K) with its derivative, refused outside a stated range.

``SutherlandLaw`` is Sutherland's law

    value(T) = reference_value (T / T_0)^(3/2) (T_0 + S) / (T + S),
    d value / dT = value(T) (3 / (2 T) - 1 / (T + S)),

with T_0 = ``reference_temperature`` and S = ``sutherland_temperature`` (both in K): the form of the dynamic
viscosity of a dilute gas, and of its thermal conductivity at constant Prandtl number. ``TemperatureLaw`` is a
general law: a deterministic vector callback with an inclusive Kelvin range and an optional derivative (central
differences of the callback when absent), the form of ``galerkin.thermal.ThermalConductivityModel`` for any property.
``TemperatureLaw.from_model`` wraps such a model unchanged (it stays a separate type) and ``TemperatureLaw.from_table``
a temperature table such as physmat's (``temperature``, ``values``, ``range_k`` and ``interpolation``): linear between
its points, with the slope of the segment that holds T (at a tabulated temperature, the segment above it; at the top
end, the last segment), so the derivative jumps at each breakpoint. A law from a table keeps the table's ``unit`` and
property key (``property_key``, physmat's ``key``), and ``galerkin.buoyant_flow`` refuses it in a slot of another unit or
property; a law from plain callbacks or points (and ``SutherlandLaw``) has no unit: nothing checks that its values are in
the unit of the property it is given as.

``values(temperature=...)`` and ``slopes(temperature=...)`` evaluate a law on an array of temperatures. Both refuse
(``ValueError``) a temperature that is not finite, at or below 0 K, or outside ``temperature_range``, and a result that
is not finite, of the wrong shape, or (for ``values``) not positive. Nothing is clipped or extrapolated. galerkin holds
no material data: constants and tables come from the caller. NumPy only.

Used by ``galerkin.buoyant_flow`` (``dynamic_viscosity`` and ``thermal_conductivity``). See
docs/packages/galerkin/buoyant_flow.md.
"""
from dataclasses import dataclass

import numpy as np

from ._conductivity_law import ThermalConductivityModel
from ._public import refuse_text
from .core.backend import is_live
from .core.checks import finite_scalar, readonly_copy, real_array

__all__ = ["SutherlandLaw", "TemperatureLaw"]

#: central-difference step relative to max(1 K, |T|): eps**(1/3), as ThermalConductivityModel's tangent
_DIFFERENCE_STEP = np.finfo(float).eps ** (1 / 3)


def _range(value):
    bounds = real_array(value, "temperature_range")
    if bounds.shape != (2,) or not 0 <= bounds[0] < bounds[1]:
        raise ValueError("temperature_range requires 0 <= min < max in K")
    return tuple(map(float, bounds))


def _temperatures(temperature, bounds, what):
    """The temperatures as a float array, refused when not finite, at or below 0 K or outside ``bounds``."""
    if is_live(temperature):
        raise TypeError(f"{what}: NumPy values only")
    if isinstance(temperature, (str, bytes)):
        raise TypeError(f"{what}: temperature must be numbers in K, not text")
    T = np.asarray(temperature, dtype=float)
    if not np.all(np.isfinite(T)):
        raise ValueError(f"{what}: temperature must be finite")
    if np.any(T <= 0):
        raise ValueError(f"{what}: temperature {float(np.min(T))!r} K is at or below 0 K")
    lo, hi = bounds
    if np.any(T < lo) or np.any(T > hi):
        found = f"[{float(np.min(T))!r}, {float(np.max(T))!r}]"
        raise ValueError(f"{what}: temperature {found} K outside its range [{lo!r}, {hi!r}] K (no extrapolation)")
    return T


def _checked(values, shape, what, positive):
    try:
        out = np.asarray(values, dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{what}: {exc}") from exc
    if out.shape != shape:
        raise ValueError(f"{what} must have the shape {shape} of the temperatures, got {out.shape}")
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{what} must be finite")
    if positive and np.any(out <= 0):
        raise ValueError(f"{what} must be > 0")
    return out


def _sutherland(T, reference_value, reference_temperature, sutherland_temperature):
    """Sutherland's law at the temperatures T (K)."""
    return (reference_value * (T / reference_temperature) ** 1.5
            * (reference_temperature + sutherland_temperature) / (T + sutherland_temperature))


def _sutherland_slope(T, value, sutherland_temperature):
    """d value / dT of Sutherland's law, from its value at T."""
    return value * (1.5 / T - 1.0 / (T + sutherland_temperature))


@dataclass(frozen=True, kw_only=True)
class SutherlandLaw:
    """Sutherland's law value(T) = reference_value (T/T_0)^(3/2) (T_0 + S)/(T + S), with its exact derivative.

    reference_value: the property at T_0, > 0, in the property's unit (Pa s for a viscosity, W/(m K) for a
    conductivity); reference_temperature T_0 > 0 and sutherland_temperature S >= 0, in K; temperature_range
    (min, max) in K, 0 <= min < max, inclusive: the only temperatures the law answers for. For air, the constants
    1.716e-5 Pa s, 273.15 K and 110.4 K (often attributed to White, Viscous Fluid Flow) agree with NBS Circular 564's
    viscosity table to 7.0e-4 at its 65 printed points from 200 to 1000 K, the range to give them.
    """
    reference_value: float
    reference_temperature: float
    sutherland_temperature: float
    temperature_range: tuple

    def __post_init__(self):
        for name in ("reference_value", "reference_temperature", "sutherland_temperature", "temperature_range"):
            refuse_text(name, getattr(self, name))
        value = finite_scalar(self.reference_value, "reference_value")
        t0 = finite_scalar(self.reference_temperature, "reference_temperature")
        s = finite_scalar(self.sutherland_temperature, "sutherland_temperature")
        if value <= 0:
            raise ValueError("reference_value must be > 0")
        if t0 <= 0:
            raise ValueError("reference_temperature must be > 0 K (an absolute temperature)")
        if s < 0:
            raise ValueError("sutherland_temperature must be >= 0 K")
        object.__setattr__(self, "reference_value", value)
        object.__setattr__(self, "reference_temperature", t0)
        object.__setattr__(self, "sutherland_temperature", s)
        object.__setattr__(self, "temperature_range", _range(self.temperature_range))

    def values(self, *, temperature):
        """The law at ``temperature`` (K, any shape), refused outside its range and at or below 0 K."""
        T = _temperatures(temperature, self.temperature_range, "SutherlandLaw")
        return _checked(_sutherland(T, self.reference_value, self.reference_temperature, self.sutherland_temperature),
                        T.shape, "SutherlandLaw value", True)

    def slopes(self, *, temperature):
        """The exact derivative d value / dT at ``temperature`` (K), refused as ``values``."""
        T = _temperatures(temperature, self.temperature_range, "SutherlandLaw")
        value = _sutherland(T, self.reference_value, self.reference_temperature, self.sutherland_temperature)
        return _checked(_sutherland_slope(T, value, self.sutherland_temperature), T.shape,
                        "SutherlandLaw derivative", False)


def _table_points(table):
    for attribute in ("temperature", "values", "range_k"):
        if not hasattr(table, attribute):
            raise ValueError("table must be a temperature table with temperature, values, range_k and interpolation "
                             "(such as a physmat TemperatureTable)")
    t = real_array(table.temperature, "table temperature")
    v = real_array(table.values, "table values")
    if t.ndim != 1 or len(t) < 2 or t.shape != v.shape or not np.all(np.diff(t) > 0) or t[0] <= 0:
        raise ValueError("table needs two or more points with positive, strictly increasing temperatures")
    interpolation = getattr(table, "interpolation", "linear")
    if interpolation not in ("linear", "reciprocal_of_linear"):
        raise ValueError(f"table interpolation {interpolation!r}: 'linear' or 'reciprocal_of_linear' only")
    if interpolation == "reciprocal_of_linear":
        if not np.all(v > 0):
            raise ValueError("a reciprocal table needs positive values")
        v = 1.0 / v
    if tuple(map(float, table.range_k)) != (float(t[0]), float(t[-1])):
        raise ValueError("table range_k must be its first and last temperature")
    return t, v, interpolation


def _segment_slopes(t, v, T):
    """The slope of the segment [t_i, t_i+1] holding each T: at a tabulated t_i the segment above it, at the top end
    the last segment (the one-sided derivative of the linear interpolant)."""
    i = np.clip(np.searchsorted(t, T, side="right") - 1, 0, len(t) - 2)
    return (v[i + 1] - v[i]) / (t[i + 1] - t[i])


@dataclass(frozen=True)
class TemperatureLaw:
    """A property versus temperature: a vector callback with its inclusive Kelvin range and optional derivative.

    ``evaluate`` takes a read-only one-dimensional array of temperatures (K) and returns the property (> 0) at each;
    ``derivative`` (optional) returns d property / dT on the same array; without it the derivative is the central
    difference of ``evaluate`` with the step eps^(1/3) max(1 K, |T|), one-sided at the ends of the range. Callbacks
    must be deterministic and must not mutate their input. ``temperature_range`` (min, max) K, 0 <= min < max. The law
    is the form of ``galerkin.thermal.ThermalConductivityModel`` for any property; ``from_model`` wraps such a model
    and ``from_table`` a temperature table.
    """
    evaluate: object
    temperature_range: tuple
    derivative: object = None

    @property
    def unit(self):
        """The SI unit of the table the law was made from (``from_table``), or None: a law of plain callbacks has no
        unit, and nothing checks that its values are in the unit of the property it is given as."""
        return getattr(self, "_unit", None)

    @property
    def property_key(self):
        """The property key of the table the law was made from (physmat's ``key``, such as "dynamic_viscosity"), or
        None."""
        return getattr(self, "_key", None)

    def __post_init__(self):
        if not callable(self.evaluate):
            raise ValueError("evaluate must be a deterministic vector callback")
        if self.derivative is not None and not callable(self.derivative):
            raise ValueError("derivative must be None or a deterministic vector callback")
        object.__setattr__(self, "temperature_range", _range(self.temperature_range))

    @classmethod
    def from_model(cls, model):
        """The law of a ``galerkin.thermal.ThermalConductivityModel`` (its callbacks and range, unchanged)."""
        if not isinstance(model, ThermalConductivityModel):
            raise ValueError("model must be a galerkin.thermal.ThermalConductivityModel")
        return cls(model.evaluate, model.temperature_range, model.derivative)

    @classmethod
    def from_table(cls, table):
        """The law of a temperature table (physmat's ``TemperatureTable`` or one with its attributes ``temperature``,
        ``values`` in SI, ``range_k`` and ``interpolation`` "linear" or "reciprocal_of_linear"): linear between the
        points in the tabulated quantity, refused outside them; the derivative is the slope of the segment holding T
        (at a tabulated temperature the segment above it, at the top end the last one). The law keeps the table's
        ``unit`` and ``key`` (``unit``, ``property_key``): a table in another unit or of another property is refused
        where the law is given for a property."""
        t, v, interpolation = _table_points(table)

        if interpolation == "linear":
            def evaluate(T):
                return np.interp(T, t, v)

            def derivative(T):
                return _segment_slopes(t, v, T)
        else:
            def evaluate(T):
                return 1.0 / np.interp(T, t, v)

            def derivative(T):
                return -_segment_slopes(t, v, T) / np.interp(T, t, v) ** 2
        law = cls(evaluate, (float(t[0]), float(t[-1])), derivative)
        unit, key = getattr(table, "unit", None), getattr(table, "key", None)
        object.__setattr__(law, "_unit", None if unit is None else str(unit))
        object.__setattr__(law, "_key", None if key is None else str(key))
        return law

    def values(self, *, temperature):
        """The law at ``temperature`` (K, any shape), refused outside its range and at or below 0 K."""
        T = _temperatures(temperature, self.temperature_range, "TemperatureLaw")
        flat = T.ravel()
        return _checked(self.evaluate(readonly_copy(flat)), flat.shape, "TemperatureLaw value", True).reshape(T.shape)

    def slopes(self, *, temperature):
        """d property / dT at ``temperature`` (K): ``derivative``, or central differences of ``evaluate``."""
        T = _temperatures(temperature, self.temperature_range, "TemperatureLaw")
        flat = T.ravel()
        what = "TemperatureLaw derivative"
        if self.derivative is not None:
            return _checked(self.derivative(readonly_copy(flat)), flat.shape, what, False).reshape(T.shape)
        lo, hi = self.temperature_range
        step = _DIFFERENCE_STEP * np.maximum(1.0, np.abs(flat))
        up = np.minimum(flat + step, hi)
        down = np.maximum(flat - step, max(lo, 0.0))
        down = np.where(down <= 0, flat, down)
        k_up = _checked(self.evaluate(readonly_copy(up)), flat.shape, what, True)
        k_down = _checked(self.evaluate(readonly_copy(down)), flat.shape, what, True)
        return ((k_up - k_down) / (up - down)).reshape(T.shape)


def refuse_mismatch(law, quantity, unit, where):
    """ValueError when ``law`` (from a table) carries a unit other than ``unit`` or a property key other than
    ``quantity``; ``where`` names the slot (such as "dynamic_viscosity of region 'fluid'")."""
    found_unit, found_key = getattr(law, "unit", None), getattr(law, "property_key", None)
    if found_unit is not None and found_unit != unit:
        raise ValueError(f"{where}: the law's table is in {found_unit!r}, not {unit!r} ({quantity} takes {unit!r}); "
                         "give a table of that property")
    if found_key is not None and found_key != quantity:
        raise ValueError(f"{where}: the law's table is of {found_key!r}, not {quantity!r}; give a table of that "
                         "property")


def as_law(value):
    """The law of a SutherlandLaw, TemperatureLaw or ThermalConductivityModel; None for anything else."""
    if isinstance(value, (SutherlandLaw, TemperatureLaw)):
        return value
    if isinstance(value, ThermalConductivityModel):
        return TemperatureLaw.from_model(value)
    return None
