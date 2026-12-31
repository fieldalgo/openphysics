# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Steady Joule heating on tetrahedra with a temperature-dependent electrical conductivity.

Relaxed Picard iteration over the existing 3D steady solvers: sigma(T_i) on each tetrahedron's mean nodal
temperature, the electric solve, the heat solve heated by its Joule power density (H(T_i)), then
T_(i+1) = T_i + relaxation_factor (H(T_i) - T_i). ``method="newton"`` takes Newton steps of the potential
and the temperature together instead (the 2D ``temperature_joule_heating`` rule, step halving included).
The stopping test is the 2D one: the unrelaxed defect and the conductivity change. See
docs/packages/galerkin/steady_joule_heat3d.md for the contract.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from ._public import ResultSurface, refuse_text
from ._tetra_materials import conductivity_at_temperature, refuse_live_3d, refuse_tensor
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import finite_scalar, one_of, positive_integer, positive_real, readonly_copy, real_array
from .core.tets import tet_gradients as _tet_gradients
from .electric3d import SteadyElectric3DResult, factorized_electric_3d, solve_steady_electric_3d
from .mesh3d import Mesh3D
from .temperature_joule_heating import METHODS, ConductivityModel, JouleConvergenceError
from .temperature_joule_heating import COMPLEX_STEP as _COMPLEX_STEP, HALVINGS as _HALVINGS
from .temperature_joule_heating import conductivity_difference as _difference, merit_norm as _euclidean
from .thermal3d import SteadyHeat3DResult, solve_steady_heat_3d
from ._thermal3d import boundary_system, natural_faces, prescribed_nodes
from ._thermal_contact3d import contact_faces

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


def _conductivity_derivative_3d(mesh, electrical_conductivity, temperature):
    """dsigma/dT (T,) S/(m K) at each tetrahedron's mean nodal temperature: the model's ``derivative``,
    otherwise the 2D differences of ``evaluate``; 0 for constant conductivities."""
    if isinstance(electrical_conductivity, Mapping):
        names = list(mesh.region_names or ())
        regions = np.asarray(mesh.regions)
        groups = [(name, regions == i, electrical_conductivity[name]) for i, name in enumerate(names)
                  if name in electrical_conductivity]
    else:
        groups = [("all", slice(None), electrical_conductivity)]
    out = np.zeros(mesh.num_tets)
    for name, cells, law in groups:
        if not isinstance(law, ConductivityModel):
            continue
        mean = np.sum(temperature[mesh.tets[cells]]/4., axis=1)
        if not mean.size:
            continue
        if law.derivative is not None:
            values = real_array(law.derivative(readonly_copy(mean)), f"dsigma/dT in material {name!r}")
            if values.shape != mean.shape:
                raise ValueError(f"dsigma/dT in material {name!r} must have shape {mean.shape}")
        else:
            values = _difference(law, mean, name)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"dsigma/dT in material {name!r} exceeds floating-point range")
        out[cells] = values
    return out


class _JointNewton3D:
    """Newton steps for R(V, T) = 0, the electric and heat equations together, on P1 tetrahedra.

    R_V = K_e(sigma(T)) V and R_T = A T - Q(V, T) - b, with A the operator of the heat solve (conduction,
    convection Robin terms and thermal contact) and Q the Joule load (each tetrahedron's sigma |grad V|^2
    volume shared equally by its four nodes). At a state T_i evaluated as Picard evaluates it, R_V vanishes
    up to the electric solve and R_T = A (T_i - H(T_i)), so b is not needed. Element blocks come from a
    complex step (sigma extended to first order by dsigma/dT, a quarter per node of the mean); electric
    terminal nodes and prescribed temperatures are held. One sparse direct solve per step.
    """

    def __init__(self, mesh, heat_mesh, thermal_conductivity, prescribed_temperature, inward_heat_flux,
                 convection, thermal_contact_conductance, terminals):
        from ._tetra_materials import region_property
        n = mesh.num_nodes
        k = region_property(heat_mesh, thermal_conductivity, "thermal_conductivity", positive=True)
        operator = _assemble_stiffness_3d(heat_mesh, k).tocsr()
        exterior = heat_mesh.boundary_faces()
        prescribed = prescribed_nodes(heat_mesh, exterior, prescribed_temperature)
        samples = list(natural_faces(heat_mesh, exterior, prescribed, inward_heat_flux, convection))
        if samples:
            operator = operator + boundary_system(samples, np.zeros(n, dtype=int), np.zeros(1))[0]
        contact = contact_faces(heat_mesh, thermal_contact_conductance, samples)
        if contact is not None:
            _, _, side, face_mass = contact.face_operators(n)
            operator = operator + side.T @ face_mass @ side
        self.n, self.tets = n, np.asarray(mesh.tets)
        self.heat_operator = sp.csr_matrix(operator)
        self.gradients, self.volumes = _tet_gradients(mesh)
        electric_fixed = np.unique(np.concatenate([np.unique(mesh.tagged_faces[tag]) for tag in terminals]))
        thermal_fixed = np.array(sorted(int(i) for i in prescribed), dtype=int)
        fixed = np.zeros(2*n, dtype=bool)
        fixed[electric_fixed] = True
        fixed[n + thermal_fixed] = True
        self.free = np.flatnonzero(~fixed)
        self.dofs = np.concatenate([self.tets, n + self.tets], axis=1)
        coo = self.heat_operator.tocoo()
        self.heat_block = sp.coo_matrix((coo.data, (n + coo.row, n + coo.col)), shape=(2*n, 2*n))

    def element_residuals(self, sigma, local):
        """(T, 4) electric residuals K_e V_e and (T, 4) Joule loads from element potentials (T, 4)."""
        field = np.einsum("tad,ta->td", self.gradients, local)             # grad V
        r_electric = (sigma*self.volumes)[:, None]*np.einsum("tad,td->ta", self.gradients, field)
        power = sigma*self.volumes*np.einsum("td,td->t", field, field)      # analytic: no conjugate
        return r_electric, np.repeat(power[:, None]/4., 4, axis=1)

    def element_jacobian(self, sigma, dsigma, potential):
        """(T, 8, 8): rows (R_V, R_T) of each tetrahedron, columns (V, T) of its nodes; complex step."""
        h = _COMPLEX_STEP
        out = np.empty((len(self.tets), 8, 8))
        local = potential[self.tets].astype(complex)
        for j in range(4):
            moved = local.copy()
            moved[:, j] += 1j*h
            r_v, load = self.element_residuals(sigma.astype(complex), moved)
            out[:, :4, j], out[:, 4:, j] = r_v.imag/h, -load.imag/h
        # sigma depends on the mean of the four nodal temperatures: each moves it by a quarter.
        r_v, load = self.element_residuals(sigma + 1j*h*dsigma/4., local)
        for j in range(4, 8):
            out[:, :4, j], out[:, 4:, j] = r_v.imag/h, -load.imag/h
        return out

    def jacobian(self, sigma, dsigma, potential):
        """The joint Jacobian (2N, 2N), CSC."""
        blocks = self.element_jacobian(sigma, dsigma, potential)
        rows = np.repeat(self.dofs, 8, axis=1).ravel()
        cols = np.tile(self.dofs, (1, 8)).ravel()
        elements = sp.coo_matrix((blocks.ravel(), (rows, cols)), shape=(2*self.n, 2*self.n))
        return (elements + self.heat_block).tocsc()

    def step(self, temperature, trial, sigma, dsigma, potential):
        """Temperature increment of one Newton step from (V(T_i), T_i), with H(T_i) = ``trial``;
        zero at prescribed temperatures."""
        residual = np.concatenate([np.zeros(self.n), self.heat_operator @ (temperature - trial)])
        jacobian = self.jacobian(sigma, dsigma, potential)
        update = np.zeros(2*self.n)
        free = self.free
        try:
            update[free] = splu(jacobian[free][:, free].tocsc()).solve(-residual[free])
        except RuntimeError as exc:
            raise ValueError("singular or ill-conditioned Newton system") from exc
        if not np.all(np.isfinite(update)):
            raise ValueError("nonfinite Newton step")
        return update[self.n:]


def solve_steady_temperature_joule_heat_3d(
        mesh, *, electrical_conductivity, prescribed_electric_potential, thermal_conductivity,
        prescribed_temperature, initial_temperature, temperature_tolerance, relative_tolerance=1e-10,
        iteration_limit=100, relaxation_factor=0.5, inward_heat_flux=None, convection=None,
        thermal_contact_conductance=None, heat_mesh=None, method="picard", preconditioner=None):
    """Steady 3D Joule heating with sigma(T), by relaxed Picard iteration or by Newton, in SI.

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
    electric solve at sigma(T_i) and H(T_i). Otherwise T_(i+1) = T_i + relaxation_factor (H - T_i), or H itself
    where sigma(H) equals sigma(T_i) in every tetrahedron (a model that does not change here). With no
    ``ConductivityModel`` the first iteration is returned (one pass). Any Exception during an evaluation,
    and reaching ``iteration_limit``, raise ``JouleConvergenceError`` with the records so far and the
    state (``temperature_joule_heating``'s table: the evaluated state, or H(T_i) when it fails after the
    heat solve, or the relaxed next state at the limit); the original exception is ``__cause__``.

    ``method="newton"`` (default ``"picard"``) evaluates every state the same way and judges it by the same
    tests; the next state is T_i + alpha dT, dT from one Newton step of the potential and the temperature
    together, alpha the first of 1, 1/2, ..., 2**-30 whose evaluation succeeds and that either converges or
    has a Euclidean defect |H(T) - T| at most (1 - 1e-4 alpha) times that of T_i (``relaxation_factor`` does
    not apply). A candidate whose evaluation raises is shortened. When no alpha qualifies,
    ``JouleConvergenceError`` reports "Newton step does not reduce the temperature defect" with the last
    accepted state; ``iteration_limit`` bounds the accepted states.

    ``preconditioner``: ``solve_steady_electric_3d``'s, for every electric solve; "diagonal" and "amg" are also the heat
    solves'. Not with ``method="newton"``, whose steps are factorized, and its electric solves with them.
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
    refuse_tensor(thermal_conductivity, "thermal_conductivity", "solve_steady_temperature_joule_heat_3d")
    one_of(method, METHODS, "method")
    if preconditioner is not None and method == "newton":
        raise ValueError('method "newton" takes no preconditioner: its steps are factorized')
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
    if preconditioner is not None:
        heat_kw["preconditioner"] = preconditioner
    voltages = dict(prescribed_electric_potential)

    if method == "newton":
        return _newton(mesh, heat_mesh, electrical_conductivity, voltages, heat_kw, state, atol, rtol, limit,
                       dependent)
    history = []
    failed = state
    try:
        for count in range(1, limit + 1):
            failed = state
            sigma = conductivity_at_temperature(mesh, electrical_conductivity, state)
            electric = solve_steady_electric_3d(mesh, electrical_conductivity=sigma,
                                                prescribed_electric_potential=voltages, preconditioner=preconditioner)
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
            # the same conductivity in every tetrahedron gives the same H again: H itself is the fixed point
            state = trial if np.array_equal(sigma_trial, sigma) else state + omega * (trial - state)
            failed = state
    except Exception as exc:
        raise JouleConvergenceError(f"steady 3D Joule iteration {len(history) + 1}: {exc}", history,
                                    temperature=failed) from exc
    last = history[-1]
    raise JouleConvergenceError(
        f"steady 3D Joule heating did not converge after {limit} iterations (temperature change "
        f"{last.temperature_change:.6g} K, relative conductivity change "
        f"{last.relative_electrical_conductivity_change:.6g})", history, temperature=state)


def _newton(mesh, heat_mesh, electrical_conductivity, voltages, heat_kw, state, atol, rtol, limit, dependent):
    """``method="newton"`` of solve_steady_temperature_joule_heat_3d."""
    history = []

    def evaluate(count, temperature):
        """(sigma, electric, heat, H(T), record, converged) at T, as a Picard iteration evaluates it."""
        failed = temperature
        try:
            sigma = conductivity_at_temperature(mesh, electrical_conductivity, temperature)
            electric = factorized_electric_3d(mesh, electrical_conductivity=sigma,
                                              prescribed_electric_potential=voltages)
            heat = solve_steady_heat_3d(heat_mesh, heat_source_density=np.asarray(electric.joule_power_density),
                                        **heat_kw)
            trial = np.asarray(heat.temperature, dtype=float)
            failed = trial
            sigma_trial = conductivity_at_temperature(mesh, electrical_conductivity, trial)
        except Exception as exc:
            raise JouleConvergenceError(f"steady 3D Joule iteration {count}: {exc}", history,
                                        temperature=failed) from exc
        defect = np.abs(trial - temperature)
        change = float(np.max(np.abs(sigma_trial - sigma) / np.maximum(sigma_trial, sigma)))
        record = SteadyJouleIteration3D(count, float(defect.max()), change, float(trial.min()), float(trial.max()),
                                        float(electric.joule_power), float(electric.inward_electric_power))
        converged = bool(np.all(defect <= atol + rtol * np.maximum(np.abs(temperature), np.abs(trial)))
                         and change <= rtol)
        return sigma, electric, heat, trial, record, converged

    sigma, electric, heat, trial, record, converged = evaluate(1, state)
    history.append(record)
    newton = None
    while dependent and not converged:
        if len(history) >= limit:
            raise JouleConvergenceError(
                f"steady 3D Joule heating did not converge after {limit} iterations (temperature change "
                f"{record.temperature_change:.6g} K, relative conductivity change "
                f"{record.relative_electrical_conductivity_change:.6g})", history, temperature=state)
        try:
            if newton is None:
                newton = _JointNewton3D(mesh, heat_mesh, heat_kw["thermal_conductivity"],
                                        heat_kw["prescribed_temperature"], heat_kw["inward_heat_flux"],
                                        heat_kw["convection"], heat_kw["thermal_contact_conductance"], voltages)
            dsigma = _conductivity_derivative_3d(mesh, electrical_conductivity, state)
            increment = newton.step(state, trial, sigma, dsigma, np.asarray(electric.electric_potential))
        except Exception as exc:
            raise JouleConvergenceError(f"steady 3D Joule iteration {len(history) + 1}: {exc}", history,
                                        temperature=state) from exc
        merit = _euclidean(trial - state)
        failure, accepted = None, None
        for halving in range(_HALVINGS + 1):
            alpha = .5**halving
            candidate = state + alpha * increment
            if halving and np.array_equal(candidate, state):
                break   # shorter steps no longer change T
            try:
                evaluated = evaluate(len(history) + 1, candidate)
            except JouleConvergenceError as exc:
                failure = exc   # e.g. a material range or a subsolve gate at the candidate
                continue
            failure = None
            # evaluated[5]: the convergence judgment; evaluated[3]: H(candidate).
            if evaluated[5] or _euclidean(evaluated[3] - candidate) <= (1 - 1e-4 * alpha) * merit:
                accepted = candidate, evaluated
                break
        if accepted is None:
            reason = (f"Newton step does not reduce the temperature defect "
                      f"({history[-1].temperature_change:.3g} K)")
            if failure is not None:
                reason += f"; last candidate failed: {failure.reason}"
            raise JouleConvergenceError(reason, history, temperature=state) from (
                failure.__cause__ if failure is not None else None)
        state, (sigma, electric, heat, trial, record, converged) = accepted
        history.append(record)
    return SteadyTemperatureJouleHeat3DResult(electric, heat, readonly_copy(state), tuple(history))
