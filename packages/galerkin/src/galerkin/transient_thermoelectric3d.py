# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Transient thermoelectric conduction on tetrahedra, such as pulsed supercooling, in SI units.

    c dT/dt + div q = -J . grad V,   div J = 0,   J and q as in ``thermoelectric3d``

by backward Euler on the steady solver's discrete equations with a consistent heat capacity matrix: every interval is
one Newton solve for the potential and the temperature at its end. The potential is quasi-static: charge
relaxation and induction are left out. See docs/packages/galerkin/thermoelectric3d.md#transients.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._public import ResultSurface, refuse_text
from ._tetra_materials import refuse_live_3d, region_property
from .assembly3d import assemble_mass_3d as _assemble_mass_3d
from .core.checks import finite_scalar, readonly_copy, real_array
from .mesh3d import Mesh3D
from .thermoelectric3d import ThermoelectricConvergenceError, ThermoelectricProblem3D

__all__ = ["ThermoelectricStepError", "TransientThermoelectric3DResult", "solve_transient_thermoelectric_3d"]


class ThermoelectricStepError(ThermoelectricConvergenceError):
    """An interval has no solution; there is no result.

    ``time_index`` is the index into the requested times of the interval's end and ``time`` that time (s);
    ``completed_temperature`` (time_index, N) K holds the temperatures at the earlier times. ``history`` and
    ``last_temperature`` are those of the failed interval's Newton iteration."""

    def __init__(self, reason, history, *, temperature, time_index, time):
        refuse_text("time", time)
        super().__init__(reason, history, temperature=temperature)
        self.time_index, self.time = int(time_index), float(time)
        self.completed_temperature = None


@dataclass(frozen=True, eq=False)
class TransientThermoelectric3DResult(ResultSurface):
    """Histories in SI for the times time (S,) s; every rate is that of an interval, at its end.

    temperature (S, N) K and stored_heat (S,) J (the capacity times T, integrated) are at the times;
    electric_potential (S-1, N) V, terminal_electric_potential {tag: (S-1,) V}, inward_current {tag: (S-1,) A},
    inward_electric_power, resistor_power and contact_joule_power (S-1,) W and contact_current
    {pair: (S-1,) A} are at the ends of the intervals. reaction_heat_rate, outward_convective_heat_rate,
    outward_prescribed_heat_rate, heat_storage_rate and contact_heat_rate are (S-1, N) W, with the steady
    result's signs. heat_rate_imbalance (S-1,) W is heat entering plus electric power minus heat stored, and
    relative_conservation_residual that over the absolute rates. iteration_count (S-1,) counts Newton steps.
    """
    mesh: Mesh3D
    time: np.ndarray
    temperature: np.ndarray
    stored_heat: np.ndarray
    electric_potential: np.ndarray
    terminal_electric_potential: Mapping
    inward_current: Mapping
    inward_electric_power: np.ndarray
    resistor_power: np.ndarray
    reaction_heat_rate: np.ndarray
    outward_convective_heat_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray
    heat_storage_rate: np.ndarray
    contact_heat_rate: np.ndarray
    contact_current: Mapping
    contact_joule_power: np.ndarray
    heat_rate_imbalance: np.ndarray
    relative_conservation_residual: np.ndarray
    iteration_count: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({
        "time": "s", "temperature": "K", "stored_heat": "J", "electric_potential": "V",
        "terminal_electric_potential": "V", "inward_current": "A", "inward_electric_power": "W",
        "resistor_power": "W", "reaction_heat_rate": "W", "outward_convective_heat_rate": "W",
        "outward_prescribed_heat_rate": "W", "heat_storage_rate": "W", "contact_heat_rate": "W",
        "contact_current": "A", "contact_joule_power": "W", "heat_rate_imbalance": "W",
        "relative_conservation_residual": "1", "iteration_count": "1"})

    def reaction_heat_rate_on(self, tags):
        """(S-1,) W entering through the prescribed temperatures of the nodes of a face tag, or of several."""
        names = [tags] if isinstance(tags, str) else list(tags)
        faces = [self.mesh.tagged_faces.get(tag) for tag in names]
        if not names or any(f is None or not len(f) for f in faces):
            raise ValueError(f"{tags!r} must name nonempty face tags of the mesh")
        return self.reaction_heat_rate[:, np.unique(np.concatenate(faces))].sum(axis=1)


def _at(data, time, name):
    """The terminal values of one interval: callbacks sampled at ``time``."""
    if not isinstance(data, Mapping):
        return data                                         # refused by the solver's own check
    return {tag: finite_scalar(value(time), f"{name}[{tag!r}] at {time!r} s") if callable(value) else value
            for tag, value in data.items()}


def solve_transient_thermoelectric_3d(
        mesh, *, electrical_conductivity, thermal_conductivity, seebeck_coefficient, volumetric_heat_capacity,
        time, initial_temperature, prescribed_temperature=None, prescribed_electric_potential=None,
        inward_current=None, external_resistor=None, inward_heat_flux=None, convection=None,
        electrical_contact_conductance=None, thermal_contact_conductance=None, temperature_tolerance=None,
        iteration_limit=50):
    """Temperature and potential histories of a thermoelectric body on a metre-based ``Mesh3D``.

    The inputs of ``solve_steady_thermoelectric_3d``, and: ``volumetric_heat_capacity`` (J/(m^3 K)), a positive
    constant or {region name: constant}; ``time``, at least two increasing times (s); ``initial_temperature`` (K, a
    scalar or (N,)) at time[0], equal to the prescribed temperatures on their nodes. A value of
    ``prescribed_electric_potential`` or ``inward_current`` may be a callback of the time, sampled once per
    interval at its middle: put every switching time in ``time``. No temperature reference is needed.

    Backward Euler, first order in the step. Each interval is accepted by the steady solver's criteria, its
    energy balance with the stored heat included. ``ThermoelectricStepError`` names an interval that has no
    solution at a positive temperature or inside the material ranges.
    """
    refuse_text("time", time)
    refuse_text("volumetric_heat_capacity", volumetric_heat_capacity)
    refuse_live_3d(time, "time")
    times = real_array(time, "time")
    if times.ndim != 1 or len(times) < 2 or np.any(np.diff(times) <= 0):
        raise ValueError("time must hold at least two strictly increasing finite times in s")
    refuse_text("initial_temperature", initial_temperature)
    middle = .5*(times[1:] + times[:-1])
    drives = (("prescribed_electric_potential", prescribed_electric_potential), ("inward_current", inward_current))
    volts, amperes = (_at(data, float(middle[0]), name) for name, data in drives)
    problem = ThermoelectricProblem3D(
        mesh, electrical_conductivity=electrical_conductivity, thermal_conductivity=thermal_conductivity,
        seebeck_coefficient=seebeck_coefficient, prescribed_temperature=prescribed_temperature or {},
        initial_temperature=initial_temperature, prescribed_electric_potential=volts, inward_current=amperes,
        external_resistor=external_resistor, inward_heat_flux=inward_heat_flux, convection=convection,
        electrical_contact_conductance=electrical_contact_conductance,
        thermal_contact_conductance=thermal_contact_conductance, temperature_tolerance=temperature_tolerance,
        iteration_limit=iteration_limit, stores_heat=True)
    given = np.broadcast_to(real_array(initial_temperature, "initial_temperature"), (mesh.num_nodes,))
    if np.any(given[problem.held] != problem.start[problem.held]):
        raise ValueError("initial_temperature must match prescribed_temperature at the prescribed nodes")
    capacity = region_property(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=True)
    mass = _assemble_mass_3d(mesh, capacity).tocsr()

    temperature, potential = problem.start, np.zeros(mesh.num_nodes)
    temperatures, rows, sums = [temperature], [], [float((mass@temperature).sum())]
    for index, (start, end) in enumerate(zip(times[:-1], times[1:]), 1):
        volts, amperes = (_at(data, float(middle[index - 1]), name) or {} for name, data in drives)
        problem.drive(volts, amperes)
        storage = (mass/(end - start), temperature)
        try:
            potential, temperature, _, rates, history = problem.newton(
                problem.held_potential(potential), temperature, storage, "state", reuse=True)
        except ThermoelectricConvergenceError as exc:
            error = ThermoelectricStepError(f"interval {index} (to {float(end)!r} s): {exc.reason}", exc.history,
                                            temperature=exc.last_temperature, time_index=index, time=end)
            error.completed_temperature = readonly_copy(temperatures)
            raise error from exc
        temperatures.append(temperature)
        sums.append(float((mass@temperature).sum()))
        rows.append((*problem.outputs(potential, temperature), rates, len(history)))

    absolute_v, terminal, taken, crossing, passed, dissipated, rates, counts = zip(*rows)
    histories = {name: np.array([rate[name] for rate in rates])
                 for name in ("power", "reaction", "convected", "stored", "imbalance", "throughput")}

    def by_key(items):
        return MappingProxyType({key: readonly_copy([item[key] for item in items]) for key in items[0]})

    return TransientThermoelectric3DResult(
        mesh, *map(readonly_copy, (times, temperatures, sums, absolute_v)), by_key(terminal),
        by_key([rate["currents"] for rate in rates]), *map(readonly_copy, (
            histories["power"], taken, histories["reaction"], histories["convected"],
            np.tile(problem.outward, (len(rows), 1)), histories["stored"], crossing)),
        by_key(passed), *map(readonly_copy, (
            dissipated, histories["imbalance"],
            np.abs(histories["imbalance"])/np.maximum(histories["throughput"], np.finfo(float).tiny), counts)))
