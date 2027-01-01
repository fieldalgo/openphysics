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
over the conducting tetrahedra, ``|s1 - s0| / max(s1, s0)``, at most ``CONDUCTIVITY_TOLERANCE``. Both loops
run in galerkin's coupling layer (``galerkin.coupling.picard``, moved there unchanged; cad_document_v14.md
question Q7) and are called here with this contract's solves and tolerances, as is the thermo-elastic loop of
``solve_transient_thermoelastic3d_coupled``. They evaluate and refuse on tetrahedron means, as the contract
says, where galerkin's ``solve_transient_joule_heat_3d`` checks every node. The converged state
is galerkin's: the electric solve at sigma(T_k) and the heat solution T* it gives, so the power and heat
balances hold to the solvers' precision and sigma(T*) differs from the sigma used by at most the tolerance.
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


def has_table(by_region):
    return any(isinstance(v, TemperatureTable) for v in by_region.values())


def _electric(mesh, potentials, conductivity, sigma, cache=None):
    """``solve_electric3d`` with the per-tetrahedron ``sigma``; ``cache`` (a dict the caller keeps for one run)
    keeps the conducting sub-mesh between the loop's iterations and intervals."""
    from .joule3d import solve_electric3d
    plain = {r: (None if v is None else (float(v) if not isinstance(v, TemperatureTable) else 1.0))
             for r, v in conductivity.items()}
    return solve_electric3d(mesh, potentials, plain, element_conductivity=sigma, cache=cache)


def solve_joule3d_coupled(mesh, prescribed_electric_potential, electrical_conductivity, heat, *, initial_temperature,
                          tolerance_k=1e-6, iterations=50, relaxation=1.0, heat_mesh=None, phase=None,
                          transfer=None):
    """The steady coupled Joule solve (cad_document_v14.md section 9) on ``mesh`` (``mesh3d_from_mesher``).

    ``electrical_conductivity`` maps each region name to S/m, a ``TemperatureTable`` or None (an insulator);
    ``heat`` holds ``solve_steady_heat3d``'s inputs: ``prescribed`` ({node: K}), ``thermal_conductivity``
    ({region: W/(m K)}), ``heat_source_density`` ((T,) W/m³ or None, without the Joule heat),
    ``inward_heat_flux`` and ``convection``. ``initial_temperature`` is a number or (N,) K; the prescribed
    temperatures are imposed on it. ``heat_mesh`` (default ``mesh``) is the heat solve's mesh: the same nodes,
    tetrahedra and regions with its own face names (an electrode's faces may be named together for the electric
    solve only). Returns ``(electric, heat_solution, history, versions, sigma)``: the electric
    solution at the sigma of the last iterate, the heat solution it gives, ``history`` {"iterations",
    "temperature_change_k", "conductivity_change_rel"} (one entry per iteration), the solvers' version and the
    conductivity per tetrahedron that the electric solution used. ``phase(name)`` as for
    ``solve_transient_thermoelastic3d_coupled``. Raises ``TableRangeError`` (an iterate outside a table) or ``CouplingError``.

    ``transfer`` (cad_document_v15.md section 9.5), for a ``heat_mesh`` with other nodes than ``mesh``: an object
    with ``to_electric(T)``, the heat mesh's nodal temperatures at the electric mesh's nodes, and ``to_heat(q)``,
    a density per electric tetrahedron on the heat mesh's tetrahedra. Every iterate then evaluates sigma at
    ``to_electric(T_k)`` and heats with ``to_heat`` of its Joule heat; the temperature change is judged on the
    heat mesh and the conductivity change on the electric mesh, each part's own."""
    from .thermal3d import solve_steady_heat3d
    to_electric, to_heat = _transfers(transfer)
    n = (heat_mesh or mesh).num_nodes
    T = np.full(n, float(initial_temperature)) if np.ndim(initial_temperature) == 0 else np.array(initial_temperature, float)
    for node, kelvin in heat["prescribed"].items():
        T[int(node)] = float(kelvin)
    base = heat.get("heat_source_density")
    base = np.zeros((heat_mesh or mesh).num_tets) if base is None else np.asarray(base, dtype=float)
    cache = {}                                    # the conducting sub-mesh, kept for every iteration
    # the loop is galerkin's (coupling.picard); the solves, the table and the tolerances are this contract's.
    # element_values and _electric are looked up at each call, as the loop did when it was written here;
    # CONDUCTIVITY_TOLERANCE and CouplingError are read once, here, where the loop read them at each use
    from galerkin.coupling.picard import steady_joule
    return steady_joule(
        T, base,
        conductivity=lambda T: element_values(mesh, electrical_conductivity, to_electric(T)),
        solve_electric=lambda sigma: _electric(mesh, prescribed_electric_potential, electrical_conductivity, sigma,
                                               cache),
        solve_heat=lambda source: solve_steady_heat3d(heat_mesh or mesh, heat["prescribed"], heat["thermal_conductivity"],
                                                      heat_source_density=source if source.any() else None,
                                                      inward_heat_flux=heat.get("inward_heat_flux"),
                                                      convection=heat.get("convection")),
        to_heat=to_heat, tolerance_k=tolerance_k, conductivity_tolerance=CONDUCTIVITY_TOLERANCE,
        iterations=iterations, relaxation=relaxation, phase=phase, error=CouplingError)


def solve_transient_joule3d_coupled(mesh, times, initial_temperature, prescribed_electric_potential,
                                    electrical_conductivity, heat, *, tolerance_k=1e-6, iterations=50,
                                    relaxation=1.0, report=None, heat_mesh=None, phase=None, transfer=None, on_electric=None):
    """The transient coupled Joule solve (cad_document_v14.md section 9): backward Euler on ``times``, one
    Picard loop per interval from the previous interval's temperature, as ``solve_joule3d_coupled``.

    ``heat`` holds ``solve_transient_heat3d``'s inputs: ``prescribed``, ``thermal_conductivity``,
    ``volumetric_heat_capacity`` ({region: J/(m³ K)}), ``heat_source_density`` ((T,) without the Joule heat,
    or None), ``inward_heat_flux`` and ``convection``. ``report(interval)`` is called after each interval.
    Returns ``(temperatures (S, N), joule (S - 1, T) per interval, electric (the last interval's solution),
    history, levels, versions, sigma)``, ``sigma`` (T,) the conductivity of that last solution: ``history`` {"iterations", "temperature_change_k",
    "conductivity_change_rel"} one entry per interval (its count and its last changes), ``levels`` the heat
    solver's level errors per interval. ``heat_mesh``, ``phase(name)`` and ``transfer`` as for
    ``solve_joule3d_coupled`` (``joule`` is then the heat mesh's, what the heat solve received). ``on_electric(sigma,
    solution)`` is called after every electric solve; the last one before ``report`` is the interval's. Raises
    ``TableRangeError`` or ``CouplingError`` with ``interval``.

    The heat solve is one galerkin transient solve over ``times`` whose ``interval_iteration`` runs the loop: every
    iterate of every interval solves against that solve's factorizations (one per step size; the conductivity,
    capacity and prescribed temperatures do not change), and its checks run once per interval on the accepted
    iterate, the state kept."""
    from .thermal_transient3d import _iterated_heat3d
    to_electric, to_heat = _transfers(transfer)
    times = np.asarray(times, dtype=float)
    base = heat.get("heat_source_density")
    base = np.zeros((heat_mesh or mesh).num_tets) if base is None else np.asarray(base, dtype=float)
    cache = {}                                    # the conducting sub-mesh, kept for every interval and iteration
    # the loop of each interval is galerkin's (coupling.picard), as the steady one, with the same look-ups
    from galerkin.coupling.picard import transient_joule

    def solve(sigma):
        solved = _electric(mesh, prescribed_electric_potential, electrical_conductivity, sigma, cache)
        if on_electric is not None:
            on_electric(sigma, solved[0])
        return solved
    return transient_joule(
        base,
        conductivity=lambda T: element_values(mesh, electrical_conductivity, to_electric(T)),
        solve_electric=solve,
        to_heat=to_heat,
        run_heat=lambda interval: _iterated_heat3d(
            heat_mesh or mesh, times, np.asarray(initial_temperature, dtype=float), heat["prescribed"],
            heat["thermal_conductivity"], heat["volumetric_heat_capacity"], interval,
            inward_heat_flux=heat.get("inward_heat_flux"), convection=heat.get("convection")),
        tolerance_k=tolerance_k, conductivity_tolerance=CONDUCTIVITY_TOLERANCE, iterations=iterations,
        relaxation=relaxation, phase=phase, report=report, error=CouplingError)


def _transfers(transfer):
    """``(to_electric, to_heat)`` of a ``transfer`` between an electric and a heat mesh, identities without one."""
    if transfer is None:
        return (lambda T: T), (lambda q: q)
    return transfer.to_electric, transfer.to_heat


#: the largest change of a displacement component at convergence, relative to the largest displacement, and
#: its floor in metres (cad_document_v14.md section 9)
DISPLACEMENT_TOLERANCE, DISPLACEMENT_FLOOR_M = 1e-8, 1e-18


class CapacityError(ValueError):
    """``rho c - 3 T0 alpha beta`` is not positive on a tetrahedron (cad_document_v14.md section 9):
    ``element`` (its index), ``capacity_j_m3_k`` (the value found) and ``kelvin`` (its mean temperature)."""

    def __init__(self, element, capacity, kelvin):
        self.element, self.capacity_j_m3_k, self.kelvin = int(element), float(capacity), float(kelvin)
        super().__init__(f"the capacity at constant strain is {self.capacity_j_m3_k} J/(m3 K), not positive, on "
                         f"tetrahedron {self.element} at {self.kelvin} K")


def strain_capacity(rho_c, reference_kelvin, alpha, beta):
    """``rho c_eps = rho c - 3 T0 alpha beta`` per tetrahedron (NaN where a tetrahedron takes no elastic term)."""
    return np.asarray(rho_c, dtype=float) - 3.0 * float(reference_kelvin) * np.nan_to_num(alpha) * np.nan_to_num(beta)


def solve_transient_thermoelastic3d_coupled(mesh, times, initial_temperature, *, heat_step, elastic, moduli,
                                            rho_c, reference_kelvin, base_source=None, electric=None,
                                            tolerance_k=1e-6, iterations=50, relaxation=1.0, report=None,
                                            heat_run=None, phase=None, keep=None, thermo_heat=None):
    """The coupled thermo-elasticity of cad_document_v14.md section 9 on backward Euler ``times``: per interval a
    staggered Picard loop of the heat step with the thermoelastic heat ``-T0 beta (tr eps_k - tr eps_(n-1)) / dt``
    and the elastic solve at the new temperature (and, with ``electric``, the electric solve first).

    Callbacks (T nodal temperatures, per-tetrahedron arrays in ``mesh.tets`` order):
    - ``heat_step(previous_T, t0, t1, source, capacity)`` -> T at t1 (``source`` W/m³ and ``capacity``
      J/(m³ K) per tetrahedron);
    - ``elastic(T)`` -> (solution, trace) with ``trace`` the total strain's trace per tetrahedron (NaN where the
      structure does not reach) and ``solution`` having ``displacement`` (N, 3);
    - ``moduli(T)`` -> (alpha, beta) per tetrahedron at the tetrahedra's mean temperatures, NaN where a
      tetrahedron takes no thermoelastic heat (``beta = E alpha / (1 - 2 nu)``);
    - ``electric(T)`` -> (joule (T,), sigma (T,), sigma_at) with ``sigma_at(T*)`` the conductivity at another
      temperature, for a coupled Joule heat study (one loop for the three fields, question Q12).
    ``rho_c`` is the volumetric heat capacity per tetrahedron (rho times c, at constant stress); the equation
    uses ``rho c_eps = rho c - 3 T0 alpha beta`` (``CapacityError`` when not positive).

    The loop stops when ``max |T* - T_k| <= tolerance_k``, the largest relative change of sigma is at most
    ``CONDUCTIVITY_TOLERANCE`` (with ``electric``) and the largest change of a displacement component is at most
    ``DISPLACEMENT_TOLERANCE`` of the largest displacement (or ``DISPLACEMENT_FLOOR_M``); otherwise
    ``CouplingError`` with the interval. The first iterate of an interval takes the previous interval's strain.
    Each iterate's structure is solved at the relaxed temperature ``T_k + relaxation (T* - T_k)``, so that
    relaxation damps the thermoelastic heat as well. The state kept is T*, the source that gave it, and the
    structure at the last relaxed iterate (within the tolerances of T*; at relaxation 1, at T* itself).

    The loop contracts at the rate of the coupling: for a body free to expand, ``3 T0 alpha beta / rho c_eps``
    per iterate (alternating in sign: 0.9 for R8's synthetic material, so 50 iterations reach about 5e-3 of
    the first change, and a relaxation near ``1 / (1 + 0.9)`` converges in a few); for uniaxial strain
    ``delta = T0 beta^2 / (rho c_eps (lambda + 2 mu))``.

    Returns ``(temperatures (S, N), structures (S solutions, the first at the initial temperature),
    sources (S - 1, T) the thermoelastic heat density used, capacities (S - 1, T), joules (S - 1, T) or None,
    history)``: ``history`` one entry per interval of "iterations", "temperature_change_k",
    "displacement_change_rel" and, with ``electric``, "conductivity_change_rel".

    ``phase(name)``, when given, is called as each iterate enters its ``electric``, ``heat`` and ``structure`` solves
    (a timing callback). ``keep`` (a set of time indices, or None for all) limits the full structure results kept
    to those times: the others are None in ``structures``, so that memory does not grow with every interval's
    stress and strain. ``heat_run(times, initial_temperature, capacity, interval_iteration)``, given when ``moduli`` does not depend on
    the temperature (no table of E or alpha), runs every interval in one transient heat solve with that fixed
    capacity (``simcase.thermal_transient3d._iterated_heat3d``): every iterate's heat solve then reuses that
    solve's factorization, and each iterate checks that its capacity is that one (a ValueError otherwise). Without
    it each iterate calls ``heat_step``.

    On two meshes (cad_document_v15.md section 9.5) ``mesh`` and every per-tetrahedron array are the heat mesh's
    and the callbacks move the fields: ``elastic(T)`` solves the structure at the heat mesh's T interpolated onto
    its own mesh, its ``trace`` that mesh's; ``moduli(T)`` is evaluated on the heat mesh; and
    ``thermo_heat(T_k, trace_k, trace_prev, dt)`` gives the thermoelastic heat density on the heat mesh (the
    structure's ``-T0 beta (trace_k - trace_prev) / dt`` projected onto it), which replaces the expression above."""
    # the loop is galerkin's (coupling.picard); strain_capacity is looked up at each call, as the loop did here;
    # the three tolerances and the two error classes are read once, here, where the loop read them at each use
    from galerkin.coupling.picard import transient_thermoelastic
    return transient_thermoelastic(
        mesh, times, initial_temperature, heat_step=heat_step, elastic=elastic, moduli=moduli, rho_c=rho_c,
        reference_kelvin=reference_kelvin, base_source=base_source, electric=electric, tolerance_k=tolerance_k,
        iterations=iterations, relaxation=relaxation, report=report, heat_run=heat_run, phase=phase, keep=keep,
        thermo_heat=thermo_heat,
        strain_capacity=lambda rho_c, reference_kelvin, alpha, beta: strain_capacity(rho_c, reference_kelvin, alpha,
                                                                                    beta),
        conductivity_tolerance=CONDUCTIVITY_TOLERANCE, displacement_tolerance=DISPLACEMENT_TOLERANCE,
        displacement_floor=DISPLACEMENT_FLOOR_M, error=CouplingError, capacity_error=CapacityError)
