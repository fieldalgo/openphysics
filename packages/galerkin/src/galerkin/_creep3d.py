# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quasistatic 3D creep on linear tetrahedra: Garofalo or Anand per element, global Newton, SI units.

Private. It joins the material points of ``_creep`` and ``_anand`` to the tetrahedral elastic geometry
without changing the elastic solvers: from ``_elasticity3d`` it only reads ``element_geometry`` and
``applied_load``. One state per element (P1 strain is constant); each element takes the mean of its
four nodal temperatures. Each step solves equilibrium by full Newton with the consistent tangent and a
sparse direct solve; there is no automatic step cutting.

Constraints: prescribed displacement components with a value per time instant, and ``tied`` groups,
each a set of nodes whose one Cartesian component shares a single unknown (a face kept plane and
free to move: its equation is the zero resultant of that component on the group).
"""
import warnings
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from . import _anand, _creep
from ._creep import CreepConvergenceError, CreepSolid, GarofaloCreep
from ._creep import array as _array
from ._creep import scalar as _scalar
from ._elasticity3d import applied_load, element_geometry
from ._history3d import Constraints, stiff_layer, strain_operator
from .mesh3d import Mesh3D

__all__ = []

# A step also stops once its residual has fallen to rounding: 16 eps times the larger of the step's first
# residual and the internal force of the total strain through the elastic stiffness (the size of the
# rounding in B^T C (eps - eps_th - eps_in) V, which does not vanish at a stress-free state where the
# internal force itself is rounding noise and the relative test cannot be met).
_ROUNDING_FLOOR = 16.0 * np.finfo(float).eps
#: a step that does not converge is solved again with corrections cut down to this part, in this many times the iterations
SMALLEST_PART, DAMPED_ITERATIONS = 2.0**-10, 3
#: a strain above which the small-strain theory no longer holds: said of a history, and of a step that does not converge
SMALL_STRAIN = 0.1
_ONE = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])


class CreepStrainWarning(UserWarning):
    """The strain of a creep history leaves the range of the small-strain theory (``SMALL_STRAIN``)."""


class CreepLayerWarning(UserWarning):
    """A thin part that bends has too few linear tetrahedra through its thickness and is far too stiff."""


@dataclass(frozen=True)
class Creep3DHistory:
    """Per time instant k: displacement (K, N, 3) m; element stress, strain and inelastic strain
    (K, T, 6) Mandel; resistance (K, T) Pa (Anand; None otherwise); equivalent inelastic strain and
    cumulative dissipation density (K, T); reaction force (K, N, 3) N on the constrained components
    (prescribed and tied); residual histories, one tuple of free-residual norms per step."""

    time: np.ndarray
    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    inelastic_strain: np.ndarray
    resistance: np.ndarray | None
    equivalent_inelastic_strain: np.ndarray
    dissipation: np.ndarray
    reaction_force: np.ndarray
    residual_history: tuple


class _Model:
    """Geometry, constraints and material of one history; ``state`` and ``forces`` are its kernels."""

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio, linear_expansion_coefficient,
                 stress_free_temperature, law, initial_resistance, prescribed, tied, count):
        self.mesh = mesh
        self.gradients, self.volumes = element_geometry(mesh)
        self.b = strain_operator(self.gradients)
        self.dofs = (3 * mesh.tets[:, :, None] + np.arange(3)).reshape(-1, 12)
        n_dof = 3 * mesh.num_nodes
        if law is not None and not isinstance(law, (GarofaloCreep, _anand.AnandLaw)):
            raise TypeError("law must be a GarofaloCreep, an AnandLaw or None")
        self.law = law
        self.solid = CreepSolid(youngs_modulus, poisson_ratio, linear_expansion_coefficient, stress_free_temperature,
                                law if isinstance(law, GarofaloCreep) else None)
        self.elastic = CreepSolid(youngs_modulus, poisson_ratio, linear_expansion_coefficient,
                                  stress_free_temperature)
        self.anand = isinstance(law, _anand.AnandLaw)
        if self.anand:
            self.s0 = _scalar(initial_resistance, "initial_resistance", positive=True)
        elif initial_resistance is not None:
            raise ValueError("initial_resistance belongs to an AnandLaw")
        c = Constraints(mesh, prescribed, tied, count)
        self.fixed, self.fixed_values = c.fixed, c.fixed_values
        self.unknowns, self.constrained, self.p = c.unknowns, c.constrained, c.p
        rows = np.repeat(self.dofs, 12, axis=1).ravel()
        cols = np.tile(self.dofs, (1, 12)).ravel()
        self.pattern = rows, cols
        self.n_dof = n_dof

    def initial_state(self):
        t = self.mesh.num_tets
        s = np.full(t, self.s0) if self.anand else None
        return np.zeros((t, 6)), s

    def update(self, u, inelastic, resistance, cell_temperature, time_step):
        strain = np.einsum("tij,tj->ti", self.b, u[self.dofs])
        if self.anand:
            out = _anand.update_many(self.elastic, self.law, strain, inelastic, resistance, cell_temperature,
                                      time_step)
            return strain, out.stress, out.tangent, out.plastic_strain, out.resistance, out.plastic_increment, \
                out.dissipation_increment
        out = _creep.update_many(self.solid, strain, inelastic, cell_temperature, time_step)
        return strain, out.stress, out.tangent, out.creep_strain, None, out.creep_increment, out.dissipation_increment

    def internal_force(self, stress):
        f_el = np.einsum("tji,tj->ti", self.b, stress) * self.volumes[:, None]
        force = np.zeros(self.n_dof)
        np.add.at(force, self.dofs, f_el)
        return force

    def strain_force(self, strain):
        """Internal force of the total strain through the elastic stiffness: the scale of the rounding floor."""
        return self.internal_force(strain @ self.elastic.elastic_tangent())

    def stiffness(self, tangent):
        k_el = np.einsum("tki,tkl,tlj->tij", self.b, tangent, self.b) * self.volumes[:, None, None]
        return sparse.csr_matrix((k_el.ravel(), self.pattern), shape=(self.n_dof, self.n_dof))


def _time_inputs(time, temperature, num_nodes):
    t = _array(time, "time", None)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.diff(t) > 0.0):
        raise ValueError("time must be a strictly increasing 1D array of at least two instants")
    temp = _array(temperature, "temperature", (len(t), num_nodes))
    if not np.all(temp > 0.0):
        raise ValueError("temperature must be > 0 K")
    return t, temp


def _newton(model, u, evaluate, known, relative_tolerance, max_iterations, step, damped=False):
    """The displacement of one step from the start ``u``, with evaluate's fields and internal force there and the residual norms.

    known: strains that are known before the step, whose size bounds the rounding floor together with that of the start; the
    strains of a diverging iterate grow without bound. damped: each correction is halved until it lowers the residual."""
    out, internal, residual = evaluate(u)
    floor = max(float(np.linalg.norm(model.strain_force(eps))) for eps in (out[0], *known))
    history = [float(np.linalg.norm(residual))]
    while True:
        norm = history[-1]
        if norm <= relative_tolerance * float(np.linalg.norm(internal)) or norm <= _ROUNDING_FLOOR * history[0] \
                or norm <= _ROUNDING_FLOOR * min(floor, float(np.linalg.norm(model.strain_force(out[0])))):
            return u, out, internal, history
        if len(history) > max_iterations:
            break
        kt = model.stiffness(out[2])
        correction = model.p @ spsolve((model.p.T @ kt @ model.p).tocsc(), residual)
        if not damped:
            u = u - correction
            out, internal, residual = evaluate(u)
        else:
            part = 1.0
            while part >= SMALLEST_PART:
                trial = u - part * correction
                try:
                    found = evaluate(trial)
                    if float(np.linalg.norm(found[2])) <= (1 - 1e-4 * part) * norm:
                        break
                except CreepConvergenceError:                 # the law itself has no answer that far off
                    pass
                part /= 2
            else:
                break
            u, (out, internal, residual) = trial, found
        history.append(float(np.linalg.norm(residual)))
    reason = f"global Newton: maximum iterations exceeded at step {step}"
    strain = float(np.abs(out[0]).max())
    if damped and strain > SMALL_STRAIN:
        reason += (f"; the strain has reached {strain:.2g}, where this small-strain theory does not hold: the load creeps the body too "
                   "far within the step. Lower the load or the temperature, or end the history earlier")
    raise CreepConvergenceError(reason, history, displacement=u.reshape(-1, 3))


def solve_creep_history_3d(mesh, *, time, temperature, youngs_modulus, poisson_ratio, linear_expansion_coefficient,
                           stress_free_temperature, law, prescribed_displacement, tied=None, initial_resistance=None,
                           body_force_density=None, traction=None, load_factor=None, relative_tolerance=1e-10,
                           max_iterations=30):
    """Quasistatic creep history on a ``Mesh3D`` of linear tetrahedra from a stress-free, creep-free state.

    time (K,) s; temperature (K, N) nodal K; scalar elastic constants and expansion; law a GarofaloCreep,
    an AnandLaw (with initial_resistance in Pa) or None (linear thermoelasticity); prescribed_displacement
    {(node, component): scalar or (K,) m}; tied [(nodes, component)]; body_force_density (3,) N/m^3 and
    traction {tag: (3,) Pa} scaled by load_factor (K,) (1 when omitted). The state at time[0] is the
    elastic response to the loads there. Each step is converged when the norm of the residual on the
    unknowns is <= relative_tolerance times the norm of the internal force over all components, or
    <= 16 eps times max(norm of the step's first residual, norm of the internal force of the total strain
    through the elastic stiffness) over all components. That strain counts up to the size of the strains known at
    the start of the step (the last step's, those with the new prescribed displacements, and the thermal ones), so
    that a diverging iteration does not pass by its own size. The second test is a rounding floor: at a
    stress-free solution the internal force is rounding noise and the relative test cannot be met. It
    can also end a step earlier than the relative test when relative_tolerance is set below rounding
    (such as 1e-14). A step that meets neither within max_iterations is solved again with each
    correction halved until it lowers the residual (DAMPED_ITERATIONS times as many iterations); then it raises
    CreepConvergenceError (last_displacement) of the first attempt, or of the second with the reason when its strain is above
    SMALL_STRAIN. Issues one CreepStrainWarning when a strain component passes SMALL_STRAIN, and one CreepLayerWarning when a body bends on cells too large for linear
    tetrahedra.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("3D creep takes a galerkin.Mesh3D")
    if getattr(mesh, "order", 1) != 1:
        raise ValueError("3D creep takes linear tetrahedra")
    t, temp = _time_inputs(time, temperature, mesh.num_nodes)
    count = len(t)
    relative_tolerance = _scalar(relative_tolerance, "relative_tolerance", positive=True)
    if isinstance(max_iterations, (bool, np.bool_)) or not isinstance(max_iterations, (int, np.integer)) \
            or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer")
    model = _Model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                   linear_expansion_coefficient=linear_expansion_coefficient,
                   stress_free_temperature=stress_free_temperature, law=law, initial_resistance=initial_resistance,
                   prescribed=prescribed_displacement, tied=tied, count=count)
    factor = np.ones(count) if load_factor is None else _array(load_factor, "load_factor", (count,))
    unit_load = applied_load(mesh, model.volumes, body_force_density, traction).ravel()
    cell_temp = temp[:, mesh.tets].mean(axis=2)                     # (K, T)
    n_t = mesh.num_tets
    disp = np.zeros((count, model.n_dof))
    strain = np.zeros((count, n_t, 6))
    stress = np.zeros((count, n_t, 6))
    inelastic = np.zeros((count, n_t, 6))
    resist = None
    pe = np.zeros((count, n_t))
    work = np.zeros((count, n_t))
    reaction = np.zeros((count, model.n_dof))
    state_in, s_in = model.initial_state()
    if model.anand:
        resist = np.zeros((count, n_t))
        resist[0] = s_in
    histories = []
    u = np.zeros(model.n_dof)
    elastic = model.elastic
    for k in range(count):
        dt = t[k] - t[k - 1] if k else t[1] - t[0]
        u[model.fixed] = model.fixed_values[k]
        external = factor[k] * unit_load
        old_inelastic = inelastic[k - 1] if k else state_in
        old_s = resist[k - 1] if (k and model.anand) else s_in
        th = elastic.linear_expansion_coefficient * (cell_temp[k] - elastic.stress_free_temperature)[:, None] * _ONE

        def evaluate(u):
            if k:
                out = model.update(u, old_inelastic, old_s, cell_temp[k], dt)
            else:                                   # the instant time[0]: elastic, no inelastic increment
                eps = np.einsum("tij,tj->ti", model.b, u[model.dofs])
                c = elastic.elastic_tangent()
                out = eps, (eps - th) @ c, np.broadcast_to(c, (n_t, 6, 6)), old_inelastic, old_s, np.zeros(n_t), np.zeros(n_t)
            internal = model.internal_force(out[1])
            return out, internal, model.p.T @ (internal - external)

        known = (th, strain[max(k - 1, 0)])
        try:
            u, out, internal, history = _newton(model, u, evaluate, known, relative_tolerance, max_iterations, k)
        except CreepConvergenceError as diverged:
            try:
                u, out, internal, history = _newton(model, u, evaluate, known, relative_tolerance,
                                                    DAMPED_ITERATIONS * max_iterations, k, damped=True)
            except CreepConvergenceError as damped:
                raise (damped if "small-strain" in str(damped) else diverged) from None
        eps, sig, _, new_in, new_s, dp, dw = out
        histories.append(tuple(history))
        disp[k], strain[k], stress[k], inelastic[k] = u, eps, sig, new_in
        if model.anand:
            resist[k] = new_s
        pe[k] = (pe[k - 1] if k else 0.0) + dp
        work[k] = (work[k - 1] if k else 0.0) + dw
        r = internal - external
        reaction[k, model.constrained] = r[model.constrained]
    disp = disp.reshape(count, -1, 3)
    largest = np.abs(strain).max(axis=(1, 2))
    if largest.max() > SMALL_STRAIN:
        first = int(np.argmax(largest > SMALL_STRAIN))
        warnings.warn(f"the strain reaches {largest.max():.2g}, and passes {SMALL_STRAIN:g} at time {t[first]:.6g} s (instant {first}): from there on "
                      "this small-strain theory does not hold, and displacements and stresses can be far off. Use the history up to there, or "
                      "lower the load or the temperature", CreepStrainWarning, stacklevel=2)
    found = stiff_layer(mesh, disp, strain)
    if found:
        warnings.warn(found, CreepLayerWarning, stacklevel=2)
    return Creep3DHistory(t.copy(), disp, strain, stress, inelastic, resist, pe, work,
                          reaction.reshape(count, -1, 3), tuple(histories))


def residual_and_tangent(mesh, u, *, youngs_modulus, poisson_ratio, linear_expansion_coefficient,
                         stress_free_temperature, law, inelastic, resistance, cell_temperature, time_step):
    """Internal force (3N,) and assembled tangent (3N, 3N) at displacement u (3N,), for checks."""
    model = _Model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                   linear_expansion_coefficient=linear_expansion_coefficient,
                   stress_free_temperature=stress_free_temperature, law=law,
                   initial_resistance=(float(np.min(resistance)) if isinstance(law, _anand.AnandLaw) else None),
                   prescribed={(0, 0): 0.0}, tied=None, count=2)
    _, sig, tangent, *_ = model.update(np.asarray(u, dtype=float), inelastic, resistance, cell_temperature,
                                      time_step)
    return model.internal_force(sig), model.stiffness(tangent)
