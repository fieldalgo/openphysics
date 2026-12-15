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
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from . import _anand, _creep
from ._creep import CreepConvergenceError, CreepSolid, GarofaloCreep, array as _array, scalar as _scalar
from ._elasticity3d import applied_load, element_geometry
from .mesh3d import Mesh3D

__all__ = []

_SQ2 = np.sqrt(2.0)
# A step also stops once its residual has fallen to rounding: 16 eps times the larger of the step's first
# residual and the internal force of the total strain through the elastic stiffness (the size of the
# rounding in B^T C (eps - eps_th - eps_in) V, which does not vanish at a stress-free state where the
# internal force itself is rounding noise and the relative test cannot be met).
_ROUNDING_FLOOR = 16.0 * np.finfo(float).eps
_ONE = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])


def strain_operator(gradients):
    """(T, 6, 12) Mandel strain of the twelve nodal displacement components of each tetrahedron."""
    t = len(gradients)
    b = np.zeros((t, 6, 12))
    for a in range(4):
        gx, gy, gz = gradients[:, a, 0], gradients[:, a, 1], gradients[:, a, 2]
        c = 3 * a
        b[:, 0, c] = gx
        b[:, 1, c + 1] = gy
        b[:, 2, c + 2] = gz
        b[:, 3, c + 1], b[:, 3, c + 2] = gz / _SQ2, gy / _SQ2
        b[:, 4, c], b[:, 4, c + 2] = gz / _SQ2, gx / _SQ2
        b[:, 5, c], b[:, 5, c + 1] = gy / _SQ2, gx / _SQ2
    return b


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
        # prescribed components: {(node, component): (K,) values}
        if not isinstance(prescribed, Mapping) or not prescribed:
            raise ValueError("prescribed_displacement must map (node, component) to a value per time instant")
        fixed, values = [], []
        for key, value in prescribed.items():
            if not isinstance(key, tuple) or len(key) != 2 or any(
                    isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer)) for i in key):
                raise ValueError("prescribed_displacement keys must be integer (node, component) pairs")
            node, axis = map(int, key)
            if not 0 <= node < mesh.num_nodes or not 0 <= axis < 3:
                raise ValueError("prescribed_displacement node or component is out of range")
            series = _array(value, "prescribed_displacement", None)
            if series.ndim == 0:
                series = np.full(count, float(series))
            if series.shape != (count,):
                raise ValueError("each prescribed displacement is a scalar or one value per time instant")
            fixed.append(3 * node + axis)
            values.append(series)
        self.fixed = np.array(fixed, dtype=int)
        self.fixed_values = np.array(values).T                    # (K, F)
        # unknowns: free dofs, with each tied group sharing one
        master = np.full(n_dof, -1, dtype=int)
        is_fixed = np.zeros(n_dof, dtype=bool)
        is_fixed[self.fixed] = True
        tied_dofs = []
        for group in tied or ():
            if not isinstance(group, tuple) or len(group) != 2:
                raise ValueError("tied must be a sequence of (nodes, component) pairs")
            nodes = np.unique(np.asarray(group[0], dtype=int))
            axis = group[1]
            if isinstance(axis, (bool, np.bool_)) or not isinstance(axis, (int, np.integer)) or not 0 <= axis < 3:
                raise ValueError("a tied component is 0, 1 or 2")
            if nodes.size < 2 or nodes.min() < 0 or nodes.max() >= mesh.num_nodes:
                raise ValueError("a tied group holds at least two valid nodes")
            dofs = 3 * nodes + int(axis)
            if is_fixed[dofs].any() or (master[dofs] >= 0).any():
                raise ValueError("a tied component may not also be prescribed or in another tied group")
            master[dofs] = -2                                     # placeholder: numbered below
            tied_dofs.append(dofs)
        free = np.flatnonzero(~is_fixed & (master == -1))
        master[free] = np.arange(free.size)
        for k, dofs in enumerate(tied_dofs):
            master[dofs] = free.size + k
        self.unknowns = free.size + len(tied_dofs)
        self.constrained = np.flatnonzero(is_fixed | (master >= free.size))
        active = master >= 0
        self.p = sparse.csr_matrix((np.ones(int(active.sum())), (np.flatnonzero(active), master[active])),
                                   shape=(n_dof, self.unknowns))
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
    through the elastic stiffness) over all components. The second test is a rounding floor: at a
    stress-free solution the internal force is rounding noise and the relative test cannot be met. It
    can also end a step earlier than the relative test when relative_tolerance is set below rounding
    (such as 1e-14). A step that meets neither within max_iterations raises CreepConvergenceError
    (last_displacement).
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
    for k in range(count):
        dt = t[k] - t[k - 1] if k else t[1] - t[0]
        u[model.fixed] = model.fixed_values[k]
        external = factor[k] * unit_load
        old_inelastic = inelastic[k - 1] if k else state_in
        old_s = resist[k - 1] if (k and model.anand) else s_in
        history = []
        elastic_start = k == 0
        for iteration in range(max_iterations + 1):
            if elastic_start:
                # the instant time[0]: elastic, no inelastic increment
                eps = np.einsum("tij,tj->ti", model.b, u[model.dofs])
                th = model.elastic.linear_expansion_coefficient * (
                    cell_temp[0] - model.elastic.stress_free_temperature)[:, None] * _ONE
                sig = (eps - th) @ model.elastic.elastic_tangent()
                tangent = np.broadcast_to(model.elastic.elastic_tangent(), (n_t, 6, 6))
                new_in, new_s, dp, dw = old_inelastic, old_s, np.zeros(n_t), np.zeros(n_t)
            else:
                eps, sig, tangent, new_in, new_s, dp, dw = model.update(u, old_inelastic, old_s, cell_temp[k], dt)
            internal = model.internal_force(sig)
            residual = model.p.T @ (internal - external)
            norm = float(np.linalg.norm(residual))
            history.append(norm)
            if norm <= relative_tolerance * float(np.linalg.norm(internal)) or norm <= _ROUNDING_FLOOR * history[0] \
                    or norm <= _ROUNDING_FLOOR * float(np.linalg.norm(model.strain_force(eps))):
                break
            if iteration == max_iterations:
                raise CreepConvergenceError(f"global Newton: maximum iterations exceeded at step {k}", history,
                                            displacement=u.reshape(-1, 3))
            kt = model.stiffness(tangent)
            reduced = (model.p.T @ kt @ model.p).tocsc()
            u = u - model.p @ spsolve(reduced, residual)
        histories.append(tuple(history))
        disp[k], strain[k], stress[k], inelastic[k] = u, eps, sig, new_in
        if model.anand:
            resist[k] = new_s
        pe[k] = (pe[k - 1] if k else 0.0) + dp
        work[k] = (work[k - 1] if k else 0.0) + dw
        r = internal - external
        reaction[k, model.constrained] = r[model.constrained]
    return Creep3DHistory(t.copy(), disp.reshape(count, -1, 3), strain, stress, inelastic, resist, pe, work,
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
