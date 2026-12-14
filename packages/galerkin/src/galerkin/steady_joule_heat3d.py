# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady Joule heating on tetrahedra with a temperature-dependent electrical conductivity.

Relaxed Picard iteration over the existing 3D steady solvers: sigma(T_i) on each tetrahedron's mean nodal
temperature, the electric solve, the heat solve heated by its Joule power density (H(T_i)), then
T_(i+1) = T_i + relaxation_factor (H(T_i) - T_i). The stopping test is the 2D one
(``temperature_joule_heating``): the unrelaxed defect and the conductivity change. See
docs/packages/galerkin/steady_joule_heat3d.md for the contract.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._public import ResultSurface, refuse_text
from ._tetra_materials import conductivity_at_temperature, refuse_live_3d
from .core.checks import finite_scalar, positive_integer, positive_real, readonly_copy, real_array
from .electric3d import SteadyElectric3DResult, solve_steady_electric_3d
from .mesh3d import Mesh3D
from .temperature_joule_heating import ConductivityModel, JouleConvergenceError
from .thermal3d import SteadyHeat3DResult, solve_steady_heat_3d

__all__ = ["SteadyJouleIteration3D", "SteadyTemperatureJouleHeat3DResult",
           "solve_steady_temperature_joule_heat_3d"]


@dataclass(frozen=True)
class SteadyJouleIteration3D(ResultSurface):
    """One Picard iteration, judged at the temperature T_i it starts from.

    iteration_count is its number (1-based); temperature_change the largest |H(T_i) - T_i| (K);
    relative_electrical_conductivity_change the largest |sigma(H) - sigma(T_i)| / max(sigma(H), sigma(T_i));
    minimum_temperature and maximum_temperature bound H(T_i) (K); joule_power and inward_electric_power
    (W) are the electric solve's at sigma(T_i)."""
    iteration_count: int
    temperature_change: float
    relative_electrical_conductivity_change: float
    minimum_temperature: float
    maximum_temperature: float
    joule_power: float
    inward_electric_power: float

    BASIS = "3d"
    UNITS = MappingProxyType({
        "iteration_count": "1", "temperature_change": "K", "relative_electrical_conductivity_change": "1",
        "minimum_temperature": "K", "maximum_temperature": "K", "joule_power": "W", "inward_electric_power": "W"})


@dataclass(frozen=True, eq=False)
class SteadyTemperatureJouleHeat3DResult(ResultSurface):
    """The converged state: ``electric`` at sigma(T_i), ``heat`` = H(T_i) heated by it,
    ``evaluation_temperature`` T_i (N,) K (read-only) and ``history`` the records in order."""
    electric: SteadyElectric3DResult
    heat: SteadyHeat3DResult
    evaluation_temperature: np.ndarray
    history: tuple

    BASIS = "3d"
    UNITS = MappingProxyType({"evaluation_temperature": "K"})


def _same_mesh(mesh, heat_mesh):
    if not isinstance(heat_mesh, Mesh3D):
        raise TypeError("heat_mesh takes a galerkin.Mesh3D")
    if (heat_mesh.num_nodes != mesh.num_nodes or not np.array_equal(heat_mesh.nodes, mesh.nodes)
            or not np.array_equal(heat_mesh.tets, mesh.tets)
            or not np.array_equal(heat_mesh.regions if heat_mesh.regions is not None else [],
                                  mesh.regions if mesh.regions is not None else [])):
        raise ValueError("heat_mesh must have the nodes, tetrahedra and regions of mesh (only its face tags differ)")


def solve_steady_temperature_joule_heat_3d(
        mesh, *, electrical_conductivity, prescribed_electric_potential, thermal_conductivity,
        prescribed_temperature, initial_temperature, temperature_tolerance, relative_tolerance=1e-10,
        iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None,
        thermal_contact_conductance=None, heat_mesh=None):
    """Steady 3D Joule heating with sigma(T), by relaxed Picard iteration, in SI.

    ``electrical_conductivity`` is a constant S/m, a ``ConductivityModel`` or {region name: either};
    ``prescribed_electric_potential`` maps face tags of ``mesh`` to V (``solve_steady_electric_3d``);
    ``thermal_conductivity``, ``prescribed_temperature`` ({node: K}), ``inward_heat_flux``, ``convection``
    and ``thermal_contact_conductance`` are ``solve_steady_heat_3d``'s, on ``heat_mesh`` (default ``mesh``:
    the same nodes, tetrahedra and regions with its own face tags). ``initial_temperature`` (K, a scalar
    or (N,)) is required: there is no implicit choice of a thermal branch; prescribed temperatures are
    imposed on it before the first evaluation. ``temperature_tolerance`` (K) is required.

    Each iteration evaluates sigma at each tetrahedron's mean nodal T_i (every node inside the model's
    range), solves the electric field and the heat H(T_i). It stops when
    max |H - T_i| <= temperature_tolerance + relative_tolerance max(|T_i|, |H|) (nodewise) and
    max |sigma(H) - sigma(T_i)| / max(sigma(H), sigma(T_i)) <= relative_tolerance; the result holds the
    electric solve at sigma(T_i) and H(T_i). Otherwise T_(i+1) = T_i + relaxation_factor (H - T_i). With no
    ``ConductivityModel`` the first iteration is returned (one pass). Any Exception during an evaluation,
    and reaching ``iteration_limit``, raise ``JouleConvergenceError`` with the records so far and the
    state (``temperature_joule_heating``'s table: the evaluated state, or H(T_i) when it fails after the
    heat solve, or the relaxed next state at the limit); the original exception is ``__cause__``.
    """
    for name, value in (("electrical_conductivity", electrical_conductivity),
                        ("prescribed_electric_potential", prescribed_electric_potential),
                        ("thermal_conductivity", thermal_conductivity),
                        ("prescribed_temperature", prescribed_temperature),
                        ("initial_temperature", initial_temperature),
                        ("temperature_tolerance", temperature_tolerance),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit),
                        ("relaxation_factor", relaxation_factor), ("inward_heat_flux", inward_heat_flux),
                        ("convection", convection), ("thermal_contact_conductance", thermal_contact_conductance)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("mesh takes a galerkin.Mesh3D")
    heat_mesh = mesh if heat_mesh is None else heat_mesh
    if heat_mesh is not mesh:
        _same_mesh(mesh, heat_mesh)
    for name, value in (("initial_temperature", initial_temperature), ("temperature_tolerance", temperature_tolerance),
                        ("relative_tolerance", relative_tolerance), ("relaxation_factor", relaxation_factor)):
        refuse_live_3d(value, name)
    atol = positive_real(temperature_tolerance, "temperature_tolerance")
    rtol = positive_real(relative_tolerance, "relative_tolerance")
    limit = positive_integer(iteration_limit, "iteration_limit")
    omega = positive_real(relaxation_factor, "relaxation_factor")
    if omega > 1:
        raise ValueError("relaxation_factor must be in (0, 1]")
    if np.ndim(initial_temperature) == 0:
        state = np.full(mesh.num_nodes, finite_scalar(initial_temperature, "initial_temperature"))
    else:
        state = real_array(initial_temperature, "initial_temperature").astype(float, copy=True)
        if state.shape != (mesh.num_nodes,) or not np.all(np.isfinite(state)):
            raise ValueError("initial_temperature must be a finite scalar or (N,) array in K")
    if not isinstance(prescribed_temperature, Mapping):
        raise ValueError("prescribed_temperature maps node indices to K")
    for node, value in prescribed_temperature.items():
        state[int(node)] = finite_scalar(value, f"prescribed_temperature[{node}]")
    laws = (electrical_conductivity.values() if isinstance(electrical_conductivity, Mapping)
            else (electrical_conductivity,))
    dependent = any(isinstance(law, ConductivityModel) for law in laws)
    heat_kw = {"thermal_conductivity": thermal_conductivity, "prescribed_temperature": prescribed_temperature,
               "inward_heat_flux": inward_heat_flux, "convection": convection,
               "thermal_contact_conductance": thermal_contact_conductance}
    voltages = dict(prescribed_electric_potential)

    history = []
    failed = state
    try:
        for count in range(1, limit + 1):
            failed = state
            sigma = conductivity_at_temperature(mesh, electrical_conductivity, state)
            electric = solve_steady_electric_3d(mesh, electrical_conductivity=sigma,
                                                prescribed_electric_potential=voltages)
            heat = solve_steady_heat_3d(heat_mesh, heat_source_density=np.asarray(electric.joule_power_density),
                                        **heat_kw)
            trial = np.asarray(heat.temperature, dtype=float)
            failed = trial
            sigma_trial = conductivity_at_temperature(mesh, electrical_conductivity, trial)
            defect = np.abs(trial - state)
            change = float(np.max(np.abs(sigma_trial - sigma) / np.maximum(sigma_trial, sigma)))
            history.append(SteadyJouleIteration3D(
                count, float(defect.max()), change, float(trial.min()), float(trial.max()),
                float(electric.joule_power), float(electric.inward_electric_power)))
            converged = (np.all(defect <= atol + rtol * np.maximum(np.abs(state), np.abs(trial)))
                         and change <= rtol)
            if converged or not dependent:
                return SteadyTemperatureJouleHeat3DResult(electric, heat, readonly_copy(state), tuple(history))
            state = state + omega * (trial - state)
            failed = state
    except Exception as exc:
        raise JouleConvergenceError(f"steady 3D Joule iteration {len(history) + 1}: {exc}", history,
                                    temperature=failed) from exc
    last = history[-1]
    raise JouleConvergenceError(
        f"steady 3D Joule heating did not converge after {limit} iterations (temperature change "
        f"{last.temperature_change:.6g} K, relative conductivity change "
        f"{last.relative_electrical_conductivity_change:.6g})", history, temperature=state)
