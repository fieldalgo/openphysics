# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Backward Euler heat conduction with consistent P1 tetrahedral capacity."""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import weakref

import numpy as np

from . import _temperature_bounds
from ._public import ResultSurface, refuse_text
from ._radiation import RadiationNewtonError
from ._tetra_materials import has_tensor, refuse_with_tensor
from ._radiation3d import integrate_radiating as _integrate_radiating
from ._radiation3d import bound_radiation as _bound_radiation
from ._radiation3d import surface_radiation_3d as _surface_radiation_3d
from ._radiation3d import timed_radiation as _timed_radiation
from ._thermal3d import RATE_FIELDS, StepFactorizations, solve_transient_fields, time_steps
from ._thermal3d import uniform_shift_terms as _uniform_shift_terms

__all__ = ["IntervalTrial", "TransientHeat3DFactorizationPlan", "TransientHeat3DResult", "solve_transient_heat_3d",
           "transient_heat_3d_factorization_plan", "uniform_shift_terms", "RadiationNewtonError"]


@dataclass(frozen=True, eq=False)
class TransientHeat3DResult(ResultSurface):
    """Read-only histories: time (S,) s, temperature (S,N) K, stored heat (S,) J.

    The six heat-rate arrays are nodal (S-1,N) in W, with one row per interval.
    Generation and reaction are positive into the body. Prescribed and convective
    rates are outward-positive. The change in stored heat is dt times the sum
    of the nodal storage rates. Reaction is zero on free nodes. With ``radiation``,
    outward_radiative_heat_rate (S-1,N) W is the outward surface radiation (storage = generated +
    reaction - prescribed - convective - radiative) and newton_residuals one Newton record per
    interval (None when every emissivity is 0); both are None without ``radiation``. With a
    ThermalConductivityModel, thermal_conductivity is the (S,M) history of k in W/(m K) on the
    tetrahedra and newton_residuals one Newton record per interval (thermal_conductivity is None
    otherwise).
    """

    time: np.ndarray
    temperature: np.ndarray
    stored_heat: np.ndarray
    generated_heat_rate: np.ndarray
    outward_prescribed_heat_rate: np.ndarray
    outward_convective_heat_rate: np.ndarray
    reaction_heat_rate: np.ndarray
    heat_storage_rate: np.ndarray
    residual_heat_rate: np.ndarray
    contact_heat_rate: np.ndarray | None = None
    outward_radiative_heat_rate: np.ndarray | None = None
    thermal_conductivity: np.ndarray | None = None
    newton_residuals: tuple | None = None
    temperature_bounds: dict | None = None

    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "temperature": "K", "stored_heat": "J",
                              **dict.fromkeys(RATE_FIELDS, "W"), "contact_heat_rate": "W",
                              "outward_radiative_heat_rate": "W", "thermal_conductivity": "W/(m K)"})


class IntervalTrial:
    """One trial of an interval under ``interval_iteration``: ``temperature`` (N,) K at the interval's end,
    read-only, for the heat source density the trial was given. Return the trial to accept as the
    interval's step; its source is the interval's generated heat."""

    __slots__ = ("temperature", "__weakref__")


#: each issued IntervalTrial's ``(step, interval)``, kept only as long as the trial itself
_ISSUED = weakref.WeakKeyDictionary()


def _trial(temperature, step, interval):
    """An IntervalTrial (built here only: users receive trials, never construct them)."""
    trial = object.__new__(IntervalTrial)
    temperature = np.array(temperature, dtype=float)
    temperature.flags.writeable = False
    trial.temperature = temperature
    _ISSUED[trial] = (step, interval)
    return trial


def solve_transient_heat_3d(mesh, *, thermal_conductivity, volumetric_heat_capacity,
                            time, initial_temperature, prescribed_temperature=None,
                            heat_source_density=None, inward_heat_flux=None, convection=None,
                            thermal_contact_conductance=None, radiation=None, interval_iteration=None):
    """Solve on a Mesh3D in metres with stationary coefficients and boundaries.

    Conductivity (W/(m K)) and volumetric heat capacity (J/(m^3 K)) are positive
    scalars or mappings covering the named regions; the capacity may also be a
    positive (T,) array, one value per tetrahedron. The conductivity may also be
    a symmetric positive definite (3, 3) tensor on the global axes, alone or in the
    region table beside scalars, with a heat source, inward_heat_flux and convection;
    thermal contact, radiation, interval_iteration and a conductivity model are
    refused with it. Time is a strictly
    increasing sequence of at least two finite seconds. Initial temperature
    is a nodal vector in K and matches any fixed exterior-node temperatures.
    Flux and convection use the steady solver's exterior face tags and signs.
    Contact conductance maps matched pairs of face tags to W/(m² K), as in
    the steady solver. The optional contact_heat_rate is outward-positive on
    both traces and sampled at the end of each time interval.

    The source in W/m^3 is a scalar, regional map or one value per
    tetrahedron. A callable is evaluated once per interval at its midpoint
    in seconds and returns one of those forms. Include every switch time in
    the time grid. Unspecified boundaries are insulated.

    radiation maps exterior face tags to (emissivity, ambient_temperature K) pairs, as
    solve_steady_heat_3d takes them, except that the ambient temperature may also be a
    callback(time) -> scalar K, sampled at time[0] for validation and then at the END of every
    interval (a thermal cycle of the surroundings): the faces also lose
    emissivity*sigma*(T^4-ambient^4). With
    a positive emissivity every interval is solved by Newton's method on the exact tangent from
    the previous state, with direct sparse solves and one reference temperature per connected
    component (RadiationNewtonError, a RuntimeError, if an interval does not converge); the initial
    temperature of every radiating node and every prescribed temperature must be > 0 K, and
    thermal contact is refused. Every emissivity 0 gives the solve without radiation bit for bit,
    with a zero radiative rate. See docs/packages/galerkin/thermal_radiation.md.

    thermal_conductivity may also be a galerkin.thermal.ThermalConductivityModel
    (alone or in the region table): k(T) on each tetrahedron's mean nodal
    temperature, the capacity constant. Every interval is then solved by
    Newton's method on the exact tangent from the previous state
    (galerkin._heat_newton), with one reference temperature for the mesh. An
    initial or prescribed temperature outside a model's range raises ValueError
    before any interval; an interval whose Newton fails raises HeatNewtonError
    naming it. Thermal contact is refused with a model; a JAX or PyTorch value
    raises TypeError. See docs/packages/galerkin/thermal_nonlinear_conductivity.md.
    With radiation, the faces enter the same Newton solve as the model (constant emissivity and
    ambient temperature; a callback(time) ambient is refused with a model), and the result also has
    outward_radiative_heat_rate. See docs/packages/galerkin/thermal_radiation.md.

    interval_iteration(index, start_temperature, attempt) lets the caller choose each interval's heat
    source by iteration, as solve_transient_joule_heat_3d does for its Joule heat: for interval
    ``index`` (from 0), starting at the read-only nodal ``start_temperature``, ``attempt(density)``
    solves the interval with that source density (W/m^3: a scalar, region map or one value per
    tetrahedron) and returns an IntervalTrial with the end temperature; the callback may attempt any
    number of densities and returns the one trial of this interval it accepts, which becomes the
    step (its rates, stored heat and free-residual check are those of the accepted source). Every
    attempt of every interval reuses the solve's factorizations, one per step-size group as without
    the callback: the conductivity, capacity and prescribed temperatures are fixed for the whole
    call. heat_source_density must then be None (the attempts give the whole source); radiation, a
    ThermalConductivityModel and a callable source are refused (ValueError), and returning anything
    but a trial of the same interval raises ValueError. An interval accepted from its first attempt
    is the interval the solve gives for that source without the callback, except that the callback's
    intervals keep the increment form where the plain solve may refine a stiff interval once (its
    end state rounding above 1e-12 of its heat rates), so the two agree to that rounding.
    """
    if has_tensor(thermal_conductivity):
        refuse_with_tensor("solve_transient_heat_3d", {
            "thermal_contact_conductance": thermal_contact_conductance, "radiation": radiation,
            "interval_iteration": interval_iteration}, thermal_conductivity)
    if interval_iteration is not None:
        return _iterated(mesh, thermal_conductivity, volumetric_heat_capacity, time, initial_temperature,
                         prescribed_temperature, heat_source_density, inward_heat_flux, convection,
                         thermal_contact_conductance, radiation, interval_iteration)
    if radiation is not None:
        from ._conductivity_law import has_model
        if has_model(thermal_conductivity):
            refuse_text("radiation", radiation)
            fields = solve_transient_fields(
                mesh, thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
                time=time, initial_temperature=initial_temperature, prescribed_temperature=prescribed_temperature,
                heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux, convection=convection,
                thermal_contact_conductance=thermal_contact_conductance, radiation=radiation)
            return TransientHeat3DResult(**fields)
        return _radiating_transient(mesh, thermal_conductivity, volumetric_heat_capacity, time, initial_temperature,
                                    prescribed_temperature, heat_source_density, inward_heat_flux, convection,
                                    thermal_contact_conductance, radiation)
    fields = solve_transient_fields(
        mesh, thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
        time=time, initial_temperature=initial_temperature, prescribed_temperature=prescribed_temperature,
        heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux, convection=convection,
        thermal_contact_conductance=thermal_contact_conductance, tensors=True,
    )
    return TransientHeat3DResult(**fields)



def _iterated(mesh, thermal_conductivity, volumetric_heat_capacity, time, initial_temperature, prescribed_temperature,
              heat_source_density, inward_heat_flux, convection, thermal_contact_conductance, radiation, callback):
    """solve_transient_heat_3d with ``interval_iteration`` (its docstring): the integrator's coupled step."""
    from ._conductivity_law import has_model
    if not callable(callback):
        raise TypeError("interval_iteration must be callable")
    if radiation is not None:
        raise ValueError("interval_iteration is not supported with radiation")
    if heat_source_density is not None:
        raise ValueError("with interval_iteration the attempts give the heat source; heat_source_density must be None")
    if has_model(thermal_conductivity):
        raise ValueError("interval_iteration is not supported with a thermal conductivity model")

    def coupled_step(index, midpoint, previous_temperature, trial):
        def attempt(density):
            if callable(density):
                raise ValueError("interval_iteration takes a source density, not a callable")
            temperature, step = trial(density)
            return _trial(temperature, step, index)

        start = np.array(previous_temperature, dtype=float)
        start.flags.writeable = False
        accepted = callback(index, start, attempt)
        issued = _ISSUED.get(accepted) if isinstance(accepted, IntervalTrial) else None
        if issued is None or issued[1] != index:
            raise ValueError(f"interval_iteration must return a trial of interval {index}")
        return issued[0]

    fields = solve_transient_fields(
        mesh, thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
        time=time, initial_temperature=initial_temperature, prescribed_temperature=prescribed_temperature,
        heat_source_density=None, inward_heat_flux=inward_heat_flux, convection=convection,
        thermal_contact_conductance=thermal_contact_conductance, coupled_step=coupled_step,
    )
    return TransientHeat3DResult(**fields)


def _radiating_transient(mesh, thermal_conductivity, volumetric_heat_capacity, time, initial_temperature,
                         prescribed_temperature, heat_source_density, inward_heat_flux, convection,
                         thermal_contact_conductance, radiation):
    """The radiating transient solve; every emissivity 0 runs the linear solve with a zero radiative rate."""
    from .assembly3d import assemble_mass_3d, assemble_stiffness_3d
    from .core.checks import real_array
    from .core.tets import refuse_subnormal_volumes
    from .mesh3d import Mesh3D
    from ._thermal3d import natural_faces, prescribed_nodes, refuse_nonconservative
    from ._tetra_materials import region_property
    plain = dict(thermal_conductivity=thermal_conductivity, volumetric_heat_capacity=volumetric_heat_capacity,
                 time=time, initial_temperature=initial_temperature, prescribed_temperature=prescribed_temperature,
                 heat_source_density=heat_source_density, inward_heat_flux=inward_heat_flux, convection=convection,
                 thermal_contact_conductance=thermal_contact_conductance)
    for name, value in (*plain.items(), ("radiation", radiation)):
        refuse_text(name, value)
    # The checks of the linear solve (solve_transient_fields), before any radiation value is read.
    if not isinstance(mesh, Mesh3D):
        raise TypeError("solve_transient_heat_3d takes a galerkin.Mesh3D")
    mesh.check()
    if not mesh.num_tets or np.unique(mesh.tets).size != mesh.num_nodes:
        raise ValueError("mesh must contain tetrahedra and every node must belong to a tetrahedron")
    volumes = mesh.volumes()
    if not np.all(np.isfinite(volumes) & (volumes > 0)):
        raise ValueError("mesh tetrahedra must have finite positive volumes")
    refuse_subnormal_volumes(volumes)
    times, steps = time_steps(time)
    initial = real_array(initial_temperature, "initial_temperature")
    if initial.shape != (mesh.num_nodes,):
        raise ValueError("initial_temperature must have shape (N,)")
    exterior = mesh.boundary_faces()
    prescribed = prescribed_nodes(mesh, exterior, {} if prescribed_temperature is None else prescribed_temperature)
    fixed = np.array(list(prescribed), dtype=int)
    if not np.array_equal(initial[fixed], list(prescribed.values())):
        raise ValueError("initial_temperature must match prescribed_temperature at fixed nodes")
    timed = _timed_radiation(radiation)
    if timed:
        for tag, value in radiation.items():
            if isinstance(value, (tuple, list)) and value and callable(value[0]):
                raise ValueError(f"radiation on {tag!r} emissivity must be a constant")
    radiating = _surface_radiation_3d(mesh, exterior, prescribed,
                                      _bound_radiation(radiation, float(times[0])) if timed else radiation)
    if radiating is None or not radiating.active:
        fields = solve_transient_fields(mesh, **plain)
        steps = len(fields["time"]) - 1
        return TransientHeat3DResult(**fields, outward_radiative_heat_rate=np.zeros((steps, mesh.num_nodes)))
    if thermal_contact_conductance is not None and (
            not isinstance(thermal_contact_conductance, Mapping) or thermal_contact_conductance):
        raise ValueError("radiation is not supported with thermal contact")
    if np.any(~(initial[radiating.nodes] > 0)):
        raise ValueError("radiation needs absolute temperatures > 0 K on radiating nodes; initial_temperature gives "
                         f"{float(np.min(initial[radiating.nodes]))!r} K")
    if any(value <= 0 for value in prescribed.values()):
        raise ValueError("radiation needs absolute temperatures > 0 K; prescribed_temperature gives "
                         f"{min(prescribed.values())!r} K")
    k = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
    capacity = region_property(mesh, volumetric_heat_capacity, "volumetric_heat_capacity", positive=True,
                               elements=True)
    conduction = assemble_stiffness_3d(mesh, k).tocsr()
    refuse_nonconservative(conduction)
    samples = list(natural_faces(mesh, exterior, prescribed, inward_heat_flux, convection))
    fields = _integrate_radiating(mesh, times=times, steps=steps, initial=initial, prescribed=prescribed,
                                  conduction=conduction, capacity_mass=assemble_mass_3d(mesh, capacity),
                                  samples=samples, radiating=radiating,
                                  source=0.0 if heat_source_density is None else heat_source_density,
                                  radiating_at=(lambda now: _surface_radiation_3d(
                                      mesh, exterior, prescribed, _bound_radiation(radiation, now))) if timed else None)
    return TransientHeat3DResult(**fields)


def uniform_shift_terms(mesh, *, thermal_conductivity, volumetric_heat_capacity, prescribed_temperature=None,
                        convection=None):
    """The three sums that make the heat rate needed to raise every free node by 1 K, for the inputs
    ``solve_transient_heat_3d`` takes (same meaning and units; a (3, 3) conductivity too, but no
    ThermalConductivityModel):

    - ``1^T M_FF 1`` (J/K): the free nodes' consistent capacity;
    - ``1^T H_FF 1`` (W/K): the convection conductance among free nodes;
    - ``-1^T K_FD 1`` (W/K): the conduction from free to prescribed nodes.

    Over an interval dt that rate is ``free capacity / dt + convection + fixed coupling``. The matrices are
    assembled as the solve assembles them; each value is a sum of their entries, exactly 0.0 with no
    convection or no prescribed node. The solve's other inputs do not enter the three sums: the heat
    source, the inward heat flux, the time grid, the initial temperature, the prescribed temperatures'
    values (only which nodes are prescribed) and the convection ambient temperatures."""
    return _uniform_shift_terms(mesh, thermal_conductivity=thermal_conductivity,
                                volumetric_heat_capacity=volumetric_heat_capacity,
                                prescribed_temperature=prescribed_temperature, convection=convection)


@dataclass(frozen=True)
class TransientHeat3DFactorizationPlan:
    """What a transient 3D heat solve on a time grid factors: counts, dimensionless.

    step_size_groups: distinct step sizes after the solver's grouping (sizes that differ only
    by rounding count as one); the factorizations a solve builds when none is dropped.
    factorizations: the sparse factorizations the solve builds. held_at_most: the most
    factorizations it holds at once.
    """

    step_size_groups: int
    factorizations: int
    held_at_most: int


def transient_heat_3d_factorization_plan(*, time, thermal_contact=False) -> TransientHeat3DFactorizationPlan:
    """The factorizations solve_transient_heat_3d builds on a time grid.

    time is the solver's time argument in seconds, checked as the solver checks it (the same
    errors; text is refused with TypeError). thermal_contact says whether the study has a thermal contact, which keeps exact
    step sizes. The counts come from the solver's own factorization cache run over the steps,
    so they are the solver's counts exactly. They depend only on the time grid and on the
    contact, not on the mesh: a study in which every node has a prescribed temperature builds
    no factorization, and the plan, which does not know the mesh, still reports the grid's
    counts. On a single step all three counts are 1. solve_transient_joule_heat_3d asks for an
    interval's factorization once per coupling iteration, so its counts depend on its iterations
    per interval and are not given by this plan.
    """
    refuse_text("time", time)
    if not isinstance(thermal_contact, (bool, np.bool_)):
        raise TypeError("thermal_contact must be True or False")
    times, steps = time_steps(time)
    held = StepFactorizations(times[0], thermal_contact)
    for i, dt in enumerate(steps):
        held.factor(float(dt), float(times[i + 1]))
    return TransientHeat3DFactorizationPlan(held.group_count(times, steps), held.made, held.held_at_most)


# after the solve, the temperature bound check and the heat warning of the convective faces (they change no number)
solve_transient_heat_3d = _temperature_bounds.checked(_temperature_bounds.transient_3d)(
    solve_transient_heat_3d)
