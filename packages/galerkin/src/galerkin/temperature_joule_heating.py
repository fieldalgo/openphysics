# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Temperature-dependent 2D DC heating using the existing steady solvers.

Two methods share one convergence judgment: relaxed Picard iteration (the
default) and Newton's method on the potential and the temperature together
(``method="newton"``), whose Jacobian is sparse. See
docs/packages/galerkin/temperature_joule_heating.md for the contract.
"""
import copy
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from .electric import ElementConductivity, solve_steady_electric_outward
from .joule_heating import solve_steady_joule_heat_outward, SteadyJouleHeatResult
from .materials import region_index, region_property
from .core.materials import evaluate_conductivity as _sigma
from .core import forms, kernels
from .core import solve as core_solve
from .core.backend import is_live
from .core.boundary import scalar_boundary_samples
from .core.checks import finite_scalar, one_of, readonly_copy, real_array, refuse_live
from .core.sparse import CooMatrix
from .core.triangles import triangle_geometry
from ._heat_kernels import scalar_boundary_system as _scalar_boundary_system
from ._public import ResultSurface, outward_from_inward, refuse_text

# Public names. Internal (outside __all__): solve_temperature_joule_heat_outward, the outward-form body,
# and the Newton pieces galerkin.steady_joule_heat3d shares (see the end of the Newton helpers).
__all__ = ["METHODS", "ConductivityModel", "JouleIteration", "TemperatureJouleHeatResult",
           "JouleConvergenceError", "solve_temperature_joule_heat"]

METHODS = ("picard", "newton")
# Difference step for dsigma/dT, relative to max(1 K, |T|): eps**(1/3), about
# 1.8e-3 K at 300 K. The relative truncation error grows as (step/L)**2, with L
# the temperature over which sigma changes: about 3e-10 for L = 100 K; for the
# steepest contract thermistor (L = 1/9 K) about 3e-4 central and 5e-4 at the
# one-sided start from 300 K. A model's derivative avoids it.
_DIFFERENCE_STEP = float(np.cbrt(np.finfo(float).eps))
# Complex step for the element Jacobian: no subtraction, so any tiny step is exact.
_COMPLEX_STEP = 1e-30
# A Newton step is halved at most this many times (to 2**-30 of its length).
_HALVINGS = 30


@dataclass(frozen=True)
class ConductivityModel:
    """Vector sigma(T) callback in S/m and inclusive valid Kelvin interval.

    ``derivative`` is an optional vector callback dsigma/dT in S/(m K) on the same
    element-mean temperatures. Only ``method="newton"`` uses it, and only to form
    its step: without it, differences of ``evaluate`` at the element mean and at
    points inside the material range are used. It never enters the convergence
    tests or the returned result.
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


@dataclass(frozen=True)
class JouleIteration(ResultSurface):
    """One iteration of solve_temperature_joule_heat, judged at the temperature T_i it starts from.

    iteration_count is the iteration's number (1-based). temperature_change is the
    largest |H(T_i) - T_i| (K) and relative_electrical_conductivity_change the
    largest relative change of sigma between T_i and H(T_i); minimum_temperature and
    maximum_temperature bound H(T_i). The free-node residuals are the largest
    nodal ones, maximum_residual_current_per_depth (A/m) and
    maximum_residual_heat_rate_per_depth (W/m); relative_residual is the nonlinear
    heat residual at H(T_i), relative to the Joule and thermal boundary loads.
    current_imbalance_per_depth (A/m) is the net prescribed-node and prescribed
    current; inward_electric_power_per_depth, joule_power_per_depth and
    outward_heat_rate_per_depth (W/m) are the supplied, dissipated and outgoing
    power, and electric_power_imbalance_per_depth and heat_rate_imbalance_per_depth
    their differences from the dissipated power. Every rate is per metre of depth.
    """
    iteration_count: int
    temperature_change: float
    relative_electrical_conductivity_change: float
    minimum_temperature: float
    maximum_temperature: float
    maximum_residual_current_per_depth: float
    maximum_residual_heat_rate_per_depth: float
    relative_residual: float
    current_imbalance_per_depth: float
    inward_electric_power_per_depth: float
    joule_power_per_depth: float
    outward_heat_rate_per_depth: float
    electric_power_imbalance_per_depth: float
    heat_rate_imbalance_per_depth: float

    BASIS = "planar"
    UNITS = MappingProxyType({
        "iteration_count": "1", "temperature_change": "K", "relative_electrical_conductivity_change": "1",
        "minimum_temperature": "K", "maximum_temperature": "K", "maximum_residual_current_per_depth": "A/m",
        "maximum_residual_heat_rate_per_depth": "W/m", "relative_residual": "1",
        "current_imbalance_per_depth": "A/m", "inward_electric_power_per_depth": "W/m",
        "joule_power_per_depth": "W/m", "outward_heat_rate_per_depth": "W/m",
        "electric_power_imbalance_per_depth": "W/m", "heat_rate_imbalance_per_depth": "W/m"})


@dataclass(frozen=True)
class TemperatureJouleHeatResult(ResultSurface):
    """The converged state of solve_temperature_joule_heat (planar).

    ``coupled`` is the SteadyJouleHeatResult at the returned temperature,
    evaluation_temperature (N,) K the temperature at which sigma was evaluated for
    it, and ``history`` the JouleIteration records in order. ``.units`` maps
    evaluation_temperature to K.
    """
    coupled: SteadyJouleHeatResult
    evaluation_temperature: np.ndarray
    history: tuple[JouleIteration, ...]

    BASIS = "planar"
    UNITS = MappingProxyType({"evaluation_temperature": "K"})


class JouleConvergenceError(RuntimeError):
    """No successful result; completed iterations and failed state are retained.

    ``reason`` is the message, ``history`` the completed JouleIteration records and
    ``last_temperature`` a read-only copy of the failed state's nodal temperature in K
    (the keyword ``temperature``).
    """
    def __init__(self, reason, history, *, temperature):
        refuse_text("temperature", temperature)
        super().__init__(reason)
        self.reason = reason
        self.history = tuple(history)
        self.last_temperature = readonly_copy(temperature)


def _live_leaves(value):
    """The JAX and PyTorch arrays in ``value``, searching mapping values, lists and tuples.

    ``core.checks.contains_live`` does not look inside mappings, and boundary
    data here are tables such as ``{node: volts}`` and ``{tag: (h, ambient)}``.
    """
    if isinstance(value, Mapping):
        return [leaf for v in value.values() for leaf in _live_leaves(v)]
    if isinstance(value, (list, tuple)):
        return [leaf for v in value for leaf in _live_leaves(v)]
    return [value] if is_live(value) else []


def _refuse_live_inputs(**inputs):
    """TypeError for any input holding a JAX or PyTorch value, before anything copies or checks it.

    Both methods find their solution by iteration and return NumPy numbers; a
    derivative needs the implicit derivative of the coupled residual
    (docs/packages/galerkin/differentiation.md#iterative-solvers), which this
    solver does not provide. Values a callback returns (conductivity or
    boundary condition) are seen only when it runs, inside the iteration.
    """
    for name, value in inputs.items():
        refuse_live(_live_leaves(value), f"solve_temperature_joule_heat {name}")


def _models(mesh, value):
    if isinstance(value, ConductivityModel):
        return [("all", np.arange(mesh.num_triangles), value)]
    if not isinstance(value, Mapping):
        raise ValueError("electrical_conductivity must be a ConductivityModel or region table")
    regions, names = region_index(mesh)
    if set(value) != set(names) or not all(isinstance(v, ConductivityModel) for v in value.values()):
        raise ValueError("electrical_conductivity models must match mesh region names exactly")
    return [(name, np.flatnonzero(regions == i), value[name]) for i, name in enumerate(names)]


def _conductivity(mesh, models, temperature):
    nodal = real_array(temperature, "temperature")
    sigma = np.empty(mesh.num_triangles)
    for name, cells, model in models:
        if not len(cells):
            continue
        values = nodal[mesh.triangles[cells]]
        lo, hi = model.temperature_range
        if np.any(values < lo) or np.any(values > hi):
            raise ValueError(f"material {name!r}: temperature [{values.min()}, {values.max()}] K "
                             f"outside [{lo}, {hi}] K")
        # Divide before summing to avoid overflow of otherwise valid Kelvin inputs.
        mean = np.sum(values/3., axis=1)
        sigma[cells] = _sigma(model, mean, name)
    return sigma


def _conductivity_derivative(mesh, models, temperature):
    """dsigma/dT at the element-mean temperatures, S/(m K).

    The model's ``derivative`` when given. Otherwise differences of ``evaluate``:
    central, second-order one-sided where the mean lies within a step of a range
    end, and first order where that two-step stencil does not fit in the range
    (ranges narrower than three steps). Apart from the element mean, every point
    lies inside the range.
    """
    out = np.empty(mesh.num_triangles)
    for name, cells, model in models:
        if not len(cells):
            continue
        mean = np.sum(temperature[mesh.triangles[cells]]/3., axis=1)
        if model.derivative is not None:
            values = real_array(model.derivative(readonly_copy(mean)), f"dsigma/dT in material {name!r}")
            if values.shape != mean.shape:
                raise ValueError(f"dsigma/dT in material {name!r} must have shape {mean.shape}")
        else:
            values = _difference(model, mean, name)
            if not np.all(np.isfinite(values)):
                raise ValueError(f"dsigma/dT in material {name!r} exceeds floating-point range")
        out[cells] = values
    return out


def _difference(model, mean, name):
    """dsigma/dT by differences of ``model.evaluate``; apart from ``mean``, every point is in range."""
    lo, hi = model.temperature_range
    step = _DIFFERENCE_STEP*np.maximum(1., np.abs(mean))
    up, down = np.minimum(mean+step, hi), np.maximum(mean-step, lo)
    values = (_sigma(model, up, name)-_sigma(model, down, name))/(up-down)
    # Within a step of an end: (-3 s(T) + 4 s(T+h) - s(T+2h))/(2h), mirrored at the top.
    for side, ends in ((1., (mean-step < lo) & (mean+2*step <= hi)),
                       (-1., (mean+step > hi) & (mean-2*step >= lo))):
        if np.any(ends):
            at, h = mean[ends], side*step[ends]
            values[ends] = (-3*_sigma(model, at, name)+4*_sigma(model, at+h, name)
                            - _sigma(model, at+2*h, name))/(2*h)
    return values


def _norm(a):
    return float(np.max(np.abs(a), initial=0.))


def _euclidean(a):
    """The line search's merit: the Euclidean norm of a temperature defect."""
    return float(np.linalg.norm(a))


# Internal, outside __all__: the Newton pieces galerkin.steady_joule_heat3d shares.
COMPLEX_STEP, HALVINGS = _COMPLEX_STEP, _HALVINGS
conductivity_difference, merit_norm = _difference, _euclidean


class _JointNewton:
    """Newton steps for R(V, T) = 0, the electric and heat equations of this workflow together.

    R_V = K_e(sigma(T)) V + outward and R_T = (K_t + H) T - Q(V, T) - (B - G),
    with Q the Joule load, on the nodes free of electric Dirichlet or gauge and
    thermal Dirichlet values. Element blocks of the Jacobian come from a complex
    step through ``core.kernels`` (sigma extended to first order by dsigma/dT,
    as sigma depends on the mean of the three nodal temperatures); the heat
    operator K_t + H is the one the heat solve uses. One sparse direct solve
    per step. NumPy only.
    """

    def __init__(self, mesh, thermal_conductivity, thermal_dirichlet, electric_fixed,
                 outward_flux, convection):
        p, t, _, _, count, labels = triangle_geometry(mesh)
        n = mesh.num_nodes
        samples = scalar_boundary_samples(mesh, p, t, thermal_dirichlet, outward_flux, convection)
        H, G, B, _ = _scalar_boundary_system(samples, n, labels, [0.]*count, np.zeros(count, dtype=bool))
        k = region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)
        cells = np.asarray(mesh.triangles)
        heat = forms.matrix(cells, cells, kernels.p1_stiffness(mesh, k), (n, n)).to_scipy_array()+H
        self.mesh, self.n, self.cells = mesh, n, cells
        self.heat_operator = heat.tocsr()
        self.heat_rhs = np.asarray(B)-np.asarray(G)
        self.gradients, _ = kernels.triangle_gradients(mesh)
        coo = self.heat_operator.tocoo()
        self.heat_block = CooMatrix(n+coo.row, n+coo.col, coo.data, (2*n, 2*n))
        self.dofs = np.concatenate([cells, n+cells], axis=1)
        fixed = sorted({int(i) for i in electric_fixed} | {n+int(i) for i in thermal_dirichlet})
        self.fixed = np.array(fixed, dtype=int)

    def element_residuals(self, sigma, local):
        """Element electric residuals K_e V_e and Joule loads, (T, 3) each, from element potentials (T, 3).

        Analytic in sigma and the potentials (no absolute value or conjugate).
        """
        r_electric = np.einsum("tij,tj->ti", kernels.p1_stiffness(self.mesh, sigma), local)
        field = -np.einsum("tad,ta->td", self.gradients, local)
        _, _, load = kernels.p1_joule(self.mesh, sigma, field)
        return r_electric, load

    def element_jacobian(self, sigma, dsigma, potential):
        """(T, 6, 6): rows (R_V, R_T) of each element, columns (V, T) of its nodes; complex step."""
        h = _COMPLEX_STEP
        out = np.empty((len(self.cells), 6, 6))
        local = potential[self.cells].astype(complex)
        for j in range(3):
            moved = local.copy()
            moved[:, j] += 1j*h
            r_v, load = self.element_residuals(sigma.astype(complex), moved)
            out[:, :3, j], out[:, 3:, j] = r_v.imag/h, -load.imag/h
        # sigma depends on the mean of the element's three nodal temperatures:
        # moving any one of them moves the mean by a third, so the T columns agree.
        r_v, load = self.element_residuals(sigma+1j*h*dsigma/3., local)
        for j in range(3, 6):
            out[:, :3, j], out[:, 3:, j] = r_v.imag/h, -load.imag/h
        return out

    def jacobian(self, sigma, dsigma, potential):
        """The joint Jacobian (2N, 2N) as a CooMatrix (duplicates add)."""
        blocks = self.element_jacobian(sigma, dsigma, potential)
        return forms.matrix(self.dofs, self.dofs, blocks, (2*self.n, 2*self.n))+self.heat_block

    def step(self, temperature, sigma, dsigma, electrical, heat_load):
        """Temperature increment of one Newton step from (V(T), T); zero at thermal Dirichlet nodes.

        ``electrical`` is the electric solve at sigma(T) and ``heat_load`` the
        Joule load the heat solve used, so R_V vanishes up to that solve and
        R_T is the heat residual of T itself.
        """
        potential = np.asarray(electrical.electric_potential)
        residual = np.concatenate([np.asarray(electrical.residual_current_per_depth),
                                   self.heat_operator@temperature-heat_load-self.heat_rhs])
        jacobian = self.jacobian(sigma, dsigma, potential)
        try:
            update = core_solve.solve_dirichlet(jacobian, -residual, {tuple(self.fixed): 0.})
        except (RuntimeError, ValueError) as exc:
            raise ValueError("singular or ill-conditioned Newton system") from exc
        if not np.all(np.isfinite(update)):
            raise ValueError("nonfinite Newton step")
        return update[self.n:]


def solve_temperature_joule_heat(
        mesh, *, electrical_conductivity, thermal_conductivity,
        prescribed_electric_potential, prescribed_temperature, initial_temperature,
        temperature_tolerance, inward_current_density=None, reference_electric_potential=None,
        inward_heat_flux=None, convection=None, relaxation_factor=0.5,
        relative_tolerance=1e-10, iteration_limit=100, method="picard"):
    """Coupled solve by relaxed Picard or by Newton, in SI; see temperature_joule_heating.md for the contract.

    electrical_conductivity is a ConductivityModel or {region name: ConductivityModel};
    thermal_conductivity W/(m K), a scalar or {region name: value};
    prescribed_electric_potential maps exterior nodes to V and prescribed_temperature
    to K; initial_temperature is K (a scalar or (N,)); inward_current_density (A/m^2)
    and inward_heat_flux (W/m^2) are positive into the body, as in
    galerkin.electric.solve_steady_electric and galerkin.thermal.solve_steady_heat;
    reference_electric_potential is the gauge of a component without a prescribed
    potential. temperature_tolerance (K) is required: the absolute part of the
    temperature test |H(T) - T| <= temperature_tolerance + relative_tolerance *
    max(|T|, |H(T)|). relaxation_factor in (0, 1] relaxes Picard steps;
    iteration_limit is the most iterations taken. ``method`` defaults to
    ``"picard"``; the contract page says when to choose ``"newton"``. Returns a
    TemperatureJouleHeatResult (rates per metre of depth); failures raise
    JouleConvergenceError with its history.

    A str for a quantity raises TypeError (SI numbers only), and so does a JAX or
    PyTorch value (NumPy only, below). The two inward values are negated once, as
    0.0 - x (a callback's checked float result likewise), and the outward-form
    solve runs exactly as before; see galerkin._public.
    """
    quantities = (("electrical_conductivity", electrical_conductivity),
                  ("thermal_conductivity", thermal_conductivity),
                  ("prescribed_electric_potential", prescribed_electric_potential),
                  ("prescribed_temperature", prescribed_temperature), ("initial_temperature", initial_temperature),
                  ("temperature_tolerance", temperature_tolerance),
                  ("inward_current_density", inward_current_density),
                  ("reference_electric_potential", reference_electric_potential),
                  ("inward_heat_flux", inward_heat_flux), ("convection", convection),
                  ("relaxation_factor", relaxation_factor), ("relative_tolerance", relative_tolerance),
                  ("iteration_limit", iteration_limit))
    for name, value in quantities:
        refuse_text(name, value)
    # NumPy only: refuse a live value under its public name before anything negates it.
    _refuse_live_inputs(**{name: value for name, value in quantities if name != "electrical_conductivity"})
    outward_current = outward_from_inward(inward_current_density, "inward_current_density")
    outward_flux = outward_from_inward(inward_heat_flux, "inward_heat_flux")
    return solve_temperature_joule_heat_outward(
        mesh, electrical_conductivity=electrical_conductivity, thermal_conductivity=thermal_conductivity,
        electric_dirichlet=prescribed_electric_potential, thermal_dirichlet=prescribed_temperature,
        initial_temperature=initial_temperature, outward_current=outward_current,
        reference_potential=reference_electric_potential, outward_flux=outward_flux, convection=convection,
        relaxation=relaxation_factor, temperature_atol=temperature_tolerance,
        relative_tolerance=relative_tolerance, max_iterations=iteration_limit, method=method)


def solve_temperature_joule_heat_outward(
        mesh, *, electrical_conductivity, thermal_conductivity,
        electric_dirichlet, thermal_dirichlet, initial_temperature,
        outward_current=None, reference_potential=None, outward_flux=None,
        convection=None, relaxation=0.5, temperature_atol=1e-8,
        relative_tolerance=1e-10, max_iterations=100, method="picard"):
    """Coupled solve by relaxed Picard or by Newton (the outward form); see temperature_joule_heating.md.

    The body of solve_temperature_joule_heat before the galerkin step, for galerkin's own callers.

    ``method`` defaults to ``"picard"``; the contract page says when to choose ``"newton"``.

    Temperature defects are unrelaxed. Both temperature and sigma must converge;
    nonlinear heat residual at the returned temperature must be <= 1e-8 relative
    to the Joule and thermal boundary loads. Failures raise JouleConvergenceError with history.
    method="newton" takes Newton steps of the potential and temperature together,
    halving a step whose candidate fails to evaluate, or neither converges nor
    reduces the temperature defect; relaxation applies to Picard only. The same
    tests decide convergence.

    NumPy only: a JAX or PyTorch value in any input raises TypeError before
    anything is copied or solved; one returned by a callback surfaces as a
    JouleConvergenceError caused by that TypeError.
    """
    # the public names; the flux and current density are the public layer's negated (outward) values
    _refuse_live_inputs(
        thermal_conductivity=thermal_conductivity, prescribed_electric_potential=electric_dirichlet,
        prescribed_temperature=thermal_dirichlet, initial_temperature=initial_temperature,
        inward_current_density=outward_current, reference_electric_potential=reference_potential,
        inward_heat_flux=outward_flux, convection=convection, relaxation_factor=relaxation,
        temperature_tolerance=temperature_atol, relative_tolerance=relative_tolerance,
        iteration_limit=max_iterations)
    one_of(method, METHODS, "method")
    relaxation = finite_scalar(relaxation, "relaxation_factor")
    atol = finite_scalar(temperature_atol, "temperature_tolerance")
    rtol = finite_scalar(relative_tolerance, "relative_tolerance")
    if not 0 < relaxation <= 1 or atol <= 0 or rtol <= 0:
        raise ValueError("relaxation_factor must be in (0,1]; temperature_tolerance and relative_tolerance "
                         "must be positive")
    if isinstance(max_iterations, (bool, np.bool_)) or not isinstance(max_iterations, (int, np.integer)) or max_iterations < 1:
        raise ValueError("iteration_limit must be a positive integer")
    mesh = copy.deepcopy(mesh)
    _, _, _, boundary, _, _ = triangle_geometry(mesh)
    models = _models(mesh, electrical_conductivity)
    temperature = real_array(initial_temperature, "initial_temperature")
    if temperature.shape == ():
        temperature = np.full(mesh.num_nodes, float(temperature))
    elif temperature.shape == (mesh.num_nodes,):
        temperature = temperature.copy()
    else:
        raise ValueError("initial_temperature must be scalar or shape (N,) in K")
    if not isinstance(thermal_dirichlet, Mapping):
        raise ValueError("prescribed_temperature must map exterior node indices to K")
    thermal_dirichlet = dict(thermal_dirichlet)
    electric_dirichlet = copy.deepcopy(electric_dirichlet)
    thermal_conductivity = copy.deepcopy(thermal_conductivity)
    outward_current, reference_potential, outward_flux, convection = copy.deepcopy(
        (outward_current, reference_potential, outward_flux, convection))
    for node, value in thermal_dirichlet.items():
        if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)) or node not in boundary:
            raise ValueError("prescribed_temperature nodes must be exterior integer indices")
        temperature[node] = finite_scalar(value, "prescribed_temperature value")
    free_t = np.setdiff1d(np.arange(mesh.num_nodes), list(thermal_dirichlet))
    history = []
    # Each iteration calls the outward-form bodies (rule 6): the public function negated the inward data once.
    def electric(sigma):
        return solve_steady_electric_outward(mesh, conductivity=ElementConductivity(mesh, sigma),
            dirichlet=electric_dirichlet, outward_current=outward_current,
            reference_potential=reference_potential)

    def evaluate(iteration, temperature):
        """The convergence judgment at T_i: sigma(T_i), H(T_i), its history row and test.

        Failures raise JouleConvergenceError with the completed history and the
        trial heat solution once it exists, otherwise T_i.
        """
        failed_temperature = temperature
        try:
            sigma = _conductivity(mesh, models, temperature)
            electrical = electric(sigma)
            coupled = solve_steady_joule_heat_outward(mesh, electrical_result=electrical,
                conductivity=thermal_conductivity, dirichlet=thermal_dirichlet,
                outward_flux=outward_flux, convection=convection)
            heat = coupled.thermal
            trial = heat.temperature
            failed_temperature = trial
            trial_sigma = _conductivity(mesh, models, trial)
            defect = _norm(trial-temperature)
            sigma_defect = _norm((trial_sigma-sigma)/np.maximum(sigma, trial_sigma))
            # Independent electrical refresh measures the nonlinear heat equation
            # at H(T_i), rather than only reporting linear subsolve residuals.
            refreshed = electric(trial_sigma)
            nonlinear = (heat.residual_heat_rate_per_depth + heat.generated_heat_rate_per_depth
                         - refreshed.generated_heat_rate_per_depth)
            nonlinear_scale = max(_norm(heat.generated_heat_rate_per_depth),
                _norm(refreshed.generated_heat_rate_per_depth),
                _norm(heat.reaction_heat_rate_per_depth), _norm(heat.outward_prescribed_heat_rate_per_depth),
                _norm(heat.outward_convective_heat_rate_per_depth), np.finfo(float).tiny)
            nonlinear_residual = _norm(nonlinear[free_t])/nonlinear_scale
            free_e = np.setdiff1d(np.arange(mesh.num_nodes), list(electric_dirichlet))
            row = JouleIteration(iteration, defect, sigma_defect,
                float(trial.min()), float(trial.max()),
                _norm(electrical.residual_current_per_depth[free_e]),
                _norm(heat.residual_heat_rate_per_depth[free_t]),
                nonlinear_residual,
                float(np.sum(electrical.reaction_current_per_depth-electrical.outward_prescribed_current_per_depth)),
                electrical.inward_electric_power_per_depth, coupled.generated_heat_rate_per_depth,
                coupled.outward_heat_rate_per_depth,
                electrical.inward_electric_power_per_depth-coupled.generated_heat_rate_per_depth,
                coupled.outward_heat_rate_per_depth-coupled.generated_heat_rate_per_depth)
            converged = (defect <= atol + rtol*max(_norm(temperature), _norm(trial))
                         and sigma_defect <= rtol and nonlinear_residual <= 1e-8)
            return sigma, electrical, coupled, trial, row, converged
        except Exception as exc:
            raise JouleConvergenceError(str(exc), history, temperature=failed_temperature) from exc

    if method == "picard":
        for iteration in range(1, max_iterations+1):
            _, _, coupled, trial, row, converged = evaluate(iteration, temperature)
            history.append(row)
            if converged:
                return TemperatureJouleHeatResult(coupled, readonly_copy(temperature), tuple(history))
            # the same conductivity in every triangle gives the same H again: H itself is the fixed point
            temperature = (trial if row.relative_electrical_conductivity_change == 0
                           else (1-relaxation)*temperature + relaxation*trial)
        raise JouleConvergenceError("maximum iterations exceeded", history, temperature=temperature)

    sigma, electrical, coupled, trial, row, converged = evaluate(1, temperature)
    history.append(row)
    newton = None
    while not converged:
        if len(history) >= max_iterations:
            raise JouleConvergenceError("maximum iterations exceeded", history, temperature=temperature)
        try:
            if newton is None:
                newton = _JointNewton(mesh, thermal_conductivity, thermal_dirichlet,
                                      set(electric_dirichlet) | set(reference_potential or {}),
                                      outward_flux, convection)
            dsigma = _conductivity_derivative(mesh, models, temperature)
            increment = newton.step(temperature, sigma, dsigma, electrical,
                                    coupled.thermal.generated_heat_rate_per_depth)
        except Exception as exc:
            raise JouleConvergenceError(str(exc), history, temperature=temperature) from exc
        merit = _euclidean(trial-temperature)
        failure, accepted = None, None
        for halving in range(_HALVINGS+1):
            alpha = .5**halving
            candidate = temperature + alpha*increment
            if halving and np.array_equal(candidate, temperature):
                break   # shorter steps no longer change T
            try:
                state = evaluate(len(history)+1, candidate)
            except JouleConvergenceError as exc:
                failure = exc   # e.g. a material range or a subsolve gate at the candidate
                continue
            failure = None
            # state[5]: the convergence judgment; state[3]: H(candidate).
            if state[5] or _euclidean(state[3]-candidate) <= (1-1e-4*alpha)*merit:
                accepted = candidate, state
                break
        if accepted is None:
            reason = (f"Newton step does not reduce the temperature defect "
                      f"({history[-1].temperature_change:.3g} K)")
            if failure is not None:
                reason += f"; last candidate failed: {failure.reason}"
            raise JouleConvergenceError(reason, history, temperature=temperature) from (
                failure.__cause__ if failure is not None else None)
        temperature, state = accepted
        sigma, electrical, coupled, trial, row, converged = state
        history.append(row)
    return TemperatureJouleHeatResult(coupled, readonly_copy(temperature), tuple(history))
