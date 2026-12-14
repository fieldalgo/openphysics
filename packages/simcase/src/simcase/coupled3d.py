# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Temperature tables and the coupled Joule solve on P1 tetrahedra (cad_document_v14.md sections 4 and 9).

A ``TemperatureTable`` is a material property given at increasing temperatures and linear between them. It is
evaluated at each tetrahedron's mean nodal temperature and never outside its points (``TableRangeError``).
``TemperatureTable.integral`` is the exact integral of the table, the thermal strain of an instantaneous
expansion coefficient.

``solve_joule3d_coupled`` (steady) and ``solve_transient_joule3d_coupled`` (one Picard loop per interval)
iterate the electric solve with sigma(T) and the heat solve heated by its Joule power, with galerkin's test:
the largest undamped temperature update at most ``tolerance_k`` and the largest relative change of sigma
over the conducting tetrahedra, ``|s1 - s0| / max(s1, s0)``, at most ``CONDUCTIVITY_TOLERANCE``. The loop is
simcase's (cad_document_v14.md question Q7) and written as galerkin's ``solve_transient_joule_heat_3d``, so
that it can move there unchanged; it evaluates and refuses on tetrahedron means, as the contract says,
where galerkin's checks every node. The converged state is galerkin's: the electric solve at sigma(T_k) and
the heat solution T* it gives, so the power and heat balances hold to the solvers' precision and sigma(T*)
differs from the sigma used by at most the tolerance.
"""
import math

import numpy as np

#: the largest relative change of sigma between iterations at convergence (cad_document_v14.md section 9)
CONDUCTIVITY_TOLERANCE = 1e-8


class TableRangeError(ValueError):
    """A temperature outside a table: ``region`` (the region name, when known), ``kelvin`` (the hottest
    offending tetrahedron mean when one is above the table, else the coldest below it) and ``range``
    (the table's first and last temperatures)."""

    def __init__(self, kelvin, range_, region=None):
        self.kelvin, self.range, self.region = float(kelvin), (float(range_[0]), float(range_[1])), region
        where = f" in {region!r}" if region is not None else ""
        super().__init__(f"temperature {self.kelvin} K{where} outside the table's [{self.range[0]}, {self.range[1]}] K")


class CouplingError(ValueError):
    """The coupled solve did not converge within its iterations: ``iterations``, ``temperature_change_k``,
    ``conductivity_change_rel`` (the last iteration's) and ``interval`` (a transient run's, from 1; None
    for a steady run)."""

    def __init__(self, iterations, temperature_change_k, conductivity_change_rel, interval=None):
        self.iterations, self.interval = int(iterations), interval
        self.temperature_change_k = float(temperature_change_k)
        self.conductivity_change_rel = float(conductivity_change_rel)
        at = f" in interval {interval}" if interval is not None else ""
        super().__init__(f"the coupled solve did not converge in {iterations} iterations{at}: temperature change "
                         f"{self.temperature_change_k} K, conductivity change {self.conductivity_change_rel}")


class TemperatureTable:
    """A property at ``kelvin`` (two or more, strictly increasing) given by ``values``, linear between them."""

    def __init__(self, kelvin, values):
        self.kelvin = np.asarray(kelvin, dtype=float)
        self.values = np.asarray(values, dtype=float)
        if self.kelvin.ndim != 1 or len(self.kelvin) < 2 or self.values.shape != self.kelvin.shape:
            raise ValueError("a temperature table needs two or more temperatures and as many values")
        if not (np.all(np.isfinite(self.kelvin)) and np.all(np.isfinite(self.values))
                and np.all(np.diff(self.kelvin) > 0)):
            raise ValueError("a temperature table needs finite values at strictly increasing temperatures")
        slope = np.diff(self.values) / np.diff(self.kelvin)
        self._slope = slope
        # the integral from the first point to each point
        self._cumulative = np.concatenate([[0.0], np.cumsum(np.diff(self.kelvin) * (self.values[:-1] + self.values[1:]) / 2)])

    @property
    def range(self):
        return float(self.kelvin[0]), float(self.kelvin[-1])

    def check(self, temperature, region=None):
        """Raise ``TableRangeError`` when a temperature lies outside the table: the hottest above it, else
        the coldest below it."""
        t = np.asarray(temperature, dtype=float)
        lo, hi = self.range
        if t.size and t.max() > hi:
            raise TableRangeError(t.max(), (lo, hi), region)
        if t.size and t.min() < lo:
            raise TableRangeError(t.min(), (lo, hi), region)

    def at(self, temperature, region=None):
        """The property at each temperature, linear between the points; outside them ``TableRangeError``."""
        self.check(temperature, region)
        return np.interp(np.asarray(temperature, dtype=float), self.kelvin, self.values)

    def _primitive(self, t):
        j = np.clip(np.searchsorted(self.kelvin, t, side="right") - 1, 0, len(self.kelvin) - 2)
        d = t - self.kelvin[j]
        return self._cumulative[j] + d * (self.values[j] + 0.5 * self._slope[j] * d)

    def integral(self, start, temperature, region=None):
        """The exact integral of the table from ``start`` to each temperature (``TableRangeError`` when
        either lies outside the table)."""
        t = np.asarray(temperature, dtype=float)
        self.check(t, region)
        self.check(np.asarray([start], dtype=float), region)
        return self._primitive(t) - self._primitive(np.asarray(float(start)))


def element_values(mesh, by_region, temperature, property_name=None):
    """A property per tetrahedron from ``by_region`` ({region name: number, None or ``TemperatureTable``}):
    a table evaluated at each tetrahedron's mean nodal ``temperature``, a number as given, None as NaN.
    Raises ``TableRangeError`` with the region name for the first region (in mesh region order) whose
    tetrahedra leave its table."""
    tets = np.asarray(mesh.tets, dtype=np.int64)
    regions = np.asarray(mesh.regions)
    names = list(mesh.region_names)
    out = np.full(len(tets), np.nan)
    mean = None
    for i, name in enumerate(names):
        law = by_region.get(name)
        mine = regions == i
        if law is None:
            continue
        if isinstance(law, TemperatureTable):
            if mean is None:
                mean = np.asarray(temperature, dtype=float)[tets].mean(axis=1)
            out[mine] = law.at(mean[mine], region=name)
        else:
            out[mine] = float(law)
    return out


def _relative_change(a, b):
    keep = np.isfinite(a) & np.isfinite(b)
    if not keep.any():
        return 0.0
    a, b = a[keep], b[keep]
    return float(np.max(np.abs(a - b) / np.maximum(np.abs(a), np.abs(b))))


def has_table(by_region):
    return any(isinstance(v, TemperatureTable) for v in by_region.values())


def _electric(mesh, potentials, conductivity, sigma):
    from .joule3d import solve_electric3d
    plain = {r: (None if v is None else (float(v) if not isinstance(v, TemperatureTable) else 1.0))
             for r, v in conductivity.items()}
    return solve_electric3d(mesh, potentials, plain, element_conductivity=sigma)


def solve_joule3d_coupled(mesh, prescribed_electric_potential, electrical_conductivity, heat, *, initial_temperature,
                          tolerance_k=1e-6, iterations=50, relaxation=1.0):
    """The steady coupled Joule solve (cad_document_v14.md section 9) on ``mesh`` (``mesh3d_from_mesher``).

    ``electrical_conductivity`` maps each region name to S/m, a ``TemperatureTable`` or None (an insulator);
    ``heat`` holds ``solve_steady_heat3d``'s inputs: ``prescribed`` ({node: K}), ``thermal_conductivity``
    ({region: W/(m K)}), ``heat_source_density`` ((T,) W/m³ or None, without the Joule heat),
    ``inward_heat_flux`` and ``convection``. ``initial_temperature`` is a number or (N,) K; the prescribed
    temperatures are imposed on it. Returns ``(electric, heat_solution, history, versions)``: the electric
    solution at the sigma of the last iterate, the heat solution it gives, ``history`` {"iterations",
    "temperature_change_k", "conductivity_change_rel"} (one entry per iteration) and the solvers' version.
    Raises ``TableRangeError`` (an iterate outside a table) or ``CouplingError``."""
    from .thermal3d import solve_steady_heat3d
    n = mesh.num_nodes
    T = np.full(n, float(initial_temperature)) if np.ndim(initial_temperature) == 0 else np.array(initial_temperature, float)
    for node, kelvin in heat["prescribed"].items():
        T[int(node)] = float(kelvin)
    base = heat.get("heat_source_density")
    base = np.zeros(mesh.num_tets) if base is None else np.asarray(base, dtype=float)
    changes, sigma_changes = [], []
    for k in range(1, int(iterations) + 1):
        sigma = element_values(mesh, electrical_conductivity, T)
        electric, electric_version = _electric(mesh, prescribed_electric_potential, electrical_conductivity, sigma)
        source = base + np.asarray(electric.joule_power_density, dtype=float)
        solved, heat_version = solve_steady_heat3d(mesh, heat["prescribed"], heat["thermal_conductivity"],
                                                   heat_source_density=source if source.any() else None,
                                                   inward_heat_flux=heat.get("inward_heat_flux"),
                                                   convection=heat.get("convection"))
        T_star = np.asarray(solved.temperature, dtype=float)
        change = float(np.max(np.abs(T_star - T), initial=0.0))
        sigma_change = _relative_change(element_values(mesh, electrical_conductivity, T_star), sigma)
        changes.append(change)
        sigma_changes.append(sigma_change)
        if change <= tolerance_k and sigma_change <= CONDUCTIVITY_TOLERANCE:
            history = dict(iterations=k, temperature_change_k=changes, conductivity_change_rel=sigma_changes)
            return electric, solved, history, dict(electric=electric_version, heat=heat_version)
        T = T + float(relaxation) * (T_star - T)
    raise CouplingError(iterations, changes[-1], sigma_changes[-1])


def solve_transient_joule3d_coupled(mesh, times, initial_temperature, prescribed_electric_potential,
                                    electrical_conductivity, heat, *, tolerance_k=1e-6, iterations=50,
                                    relaxation=1.0, report=None):
    """The transient coupled Joule solve (cad_document_v14.md section 9): backward Euler on ``times``, one
    Picard loop per interval from the previous interval's temperature, as ``solve_joule3d_coupled``.

    ``heat`` holds ``solve_transient_heat3d``'s inputs: ``prescribed``, ``thermal_conductivity``,
    ``volumetric_heat_capacity`` ({region: J/(m³ K)}), ``heat_source_density`` ((T,) without the Joule heat,
    or None), ``inward_heat_flux`` and ``convection``. ``report(interval)`` is called after each interval.
    Returns ``(temperatures (S, N), joule (S - 1, T) per interval, electric (the last interval's solution),
    history, levels, versions)``: ``history`` {"iterations", "temperature_change_k",
    "conductivity_change_rel"} one entry per interval (its count and its last changes), ``levels`` the heat
    solver's level errors per interval. Raises ``TableRangeError`` or ``CouplingError`` with ``interval``."""
    from .thermal_transient3d import solve_transient_heat3d
    times = np.asarray(times, dtype=float)
    history = np.empty((len(times), mesh.num_nodes))
    history[0] = initial_temperature
    base = heat.get("heat_source_density")
    base = np.zeros(mesh.num_tets) if base is None else np.asarray(base, dtype=float)
    counts, last_changes, last_sigma, joules, levels = [], [], [], [], []
    electric = versions = None
    for s in range(1, len(times)):
        previous = history[s - 1]
        T = previous.copy()
        for node, kelvin in heat["prescribed"].items():
            T[int(node)] = float(kelvin)
        for k in range(1, int(iterations) + 1):
            sigma = element_values(mesh, electrical_conductivity, T)
            electric, electric_version = _electric(mesh, prescribed_electric_potential, electrical_conductivity, sigma)
            joule = np.asarray(electric.joule_power_density, dtype=float)
            source = base + joule
            solved, heat_version, level = solve_transient_heat3d(
                mesh, times[s - 1:s + 1], previous, heat["prescribed"], heat["thermal_conductivity"],
                heat["volumetric_heat_capacity"], heat_source_density=source if source.any() else None,
                inward_heat_flux=heat.get("inward_heat_flux"), convection=heat.get("convection"))
            T_star = np.asarray(solved.temperature, dtype=float)[-1]
            change = float(np.max(np.abs(T_star - T), initial=0.0))
            sigma_change = _relative_change(element_values(mesh, electrical_conductivity, T_star), sigma)
            if change <= tolerance_k and sigma_change <= CONDUCTIVITY_TOLERANCE:
                break
            if k == int(iterations):
                raise CouplingError(iterations, change, sigma_change, interval=s)
            T = T + float(relaxation) * (T_star - T)
        history[s] = T_star
        counts.append(k)
        last_changes.append(change)
        last_sigma.append(sigma_change)
        joules.append(joule)
        levels.extend(np.atleast_1d(level))
        versions = dict(electric=electric_version, heat=heat_version)
        if report:
            report(s)
    out = dict(iterations=counts, temperature_change_k=last_changes, conductivity_change_rel=last_sigma)
    return history, np.array(joules), electric, out, np.array(levels), versions
