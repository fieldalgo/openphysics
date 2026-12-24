# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Assembly and load path shared by the small-strain Chaboche and Drucker-Prager solvers.

Both use the geometry, loads and Newton iteration of ``_plasticity3d_common``. A model is a ``ModelBody``
with its own ``initial_state`` and ``update``; its state is a tuple of (T, Q, ...) arrays, the plastic
strain first and the accumulated equivalent plastic strain last. The tangents need not be symmetric:
the assembly keeps stress indices on rows and strain indices on columns, and Newton factors with LU.
"""
import numpy as np
from scipy import sparse

from ._plasticity3d_common import (EYE, Body, LoadPath, Newton, describe_increment, part_way,
                                   positive_integer, recorded_factors)
from ._public import refuse_text
from .core.checks import refuse_live
from .plasticity3d import STEP_CUT_LIMIT, PlasticityConvergenceError

SYMMETRIC = 0.5 * (np.einsum("ik,jl->ijkl", EYE, EYE) + np.einsum("il,jk->ijkl", EYE, EYE))
VOLUMETRIC = np.einsum("ij,kl->ijkl", EYE, EYE)
DEVIATORIC = SYMMETRIC - VOLUMETRIC / 3
#: a point yields when its trial function exceeds this rounding of its own size
YIELD_ROUNDING = 64 * np.finfo(float).eps


def deviator(tensor):
    return tensor - np.trace(tensor, axis1=-2, axis2=-1)[..., None, None] / 3 * EYE


def von_mises(tensor):
    """sqrt(3/2) |tensor| of deviatoric tensors."""
    return np.sqrt(1.5 * np.einsum("...ij,...ij->...", tensor, tensor))


def refuse_inputs(**inputs):
    """TypeError for text or JAX/PyTorch values in any quantity, also inside a sequence or mapping."""
    for name, value in inputs.items():
        refuse_text(name, value)
        if not callable(value):
            refuse_live(value, name)


class ModelBody(Body):
    """One mesh with a point update ``update(strain, state, part, tangent) -> stress, new state, tangent``."""

    def initial_state(self):
        raise NotImplementedError

    def update(self, strain, state, part, *, tangent):
        raise NotImplementedError

    def _force(self, stress, part):
        return np.einsum("tq,tqij,tqaj->tai", self._weight(part), stress, self.grad[part])

    def internal(self, u, state, *, tangent=False):
        """Internal force (3N,), new state, None and, with tangent=True, the sparse tangent (Newton's interface)."""
        force, elastic = np.zeros(self.size), np.zeros(self.size)
        states, data = [], []
        for part in self._parts():
            strain = self.strain(u, part)
            stress, new, c = self.update(strain, tuple(field[part] for field in state), part, tangent=tangent)
            states.append(new)
            local = self._force(stress, part)
            np.add.at(force, self.dofs[part], local.reshape(len(local), -1))
            # The size of the rounding in a stress C (strain - plastic strain), which does not vanish at a
            # stress-free plastic state: the elastic force of the total strain.
            shear, bulk = self.shear[part, None, None, None], self.bulk[part, None]
            trial = 2 * shear * strain + ((bulk - 2 / 3 * self.shear[part, None])
                                          * np.trace(strain, axis1=-2, axis2=-1))[..., None, None] * EYE
            np.add.at(elastic, self.dofs[part], np.abs(self._force(trial, part)).reshape(len(local), -1))
            if tangent:
                weighted = self.grad[part] * self._weight(part)[:, :, None, None]
                left = np.einsum("tqaj,tqijkl->tqaikl", weighted, c, optimize=True)
                k = np.einsum("tqaikl,tqbl->taibk", left, self.grad[part], optimize=True)
                data.append(k.reshape(len(k), -1))
        new_state = tuple(np.concatenate(fields) for fields in zip(*states))
        self.rounding_scale = float(np.linalg.norm(elastic))
        if not tangent:
            return force, new_state, None
        matrix = sparse.coo_matrix((np.concatenate(data).ravel(), (self.rows.ravel(), self.cols.ravel())),
                                   shape=(self.size, self.size)).tocsr()
        return force, new_state, None, matrix

    def plastic_rounding_scale(self, state):
        """Norm of the absolutely assembled elastic force of the plastic strain, its volume part included."""
        force = np.zeros(self.size)
        for part in self._parts():
            plastic = state[0][part]
            volume = np.abs(np.trace(plastic, axis1=-2, axis2=-1)) * self.bulk[part, None]
            stress = 2 * self.shear[part, None, None, None] * np.abs(deviator(plastic)) + volume[..., None, None] * EYE
            local = np.abs(self._force(stress, part))
            np.add.at(force, self.dofs[part], local.reshape(len(local), -1))
        return float(np.linalg.norm(force))

    def element_means(self, u, state):
        """Element means of the strain, the stress and every state field."""
        strains, stresses = [], []
        for part in self._parts():
            strain = self.strain(u, part)
            # A converged state is a fixed point of the update: no further yielding.
            stress, _, _ = self.update(strain, tuple(field[part] for field in state), part, tangent=False)
            strains.append(strain)
            stresses.append(stress)
        fields = [np.concatenate(strains), np.concatenate(stresses), *state]
        if self.curved:
            return [self.mean(field) for field in fields]
        return [np.einsum("q,tq...->t...", self.weights, field) for field in fields]


def solve_path(body, mesh, prescribed_displacement, factors, load_cases, body_force_density, traction,
               relative_tolerance, iteration_limit):
    """Follow the load factors; the fields of the results common to both models, the state and element means."""
    path = LoadPath(body, mesh, prescribed_displacement, factors, load_cases, body_force_density, traction)
    fixed = path.fixed
    if isinstance(relative_tolerance, (bool, np.bool_)) \
            or not isinstance(relative_tolerance, (int, float, np.integer, np.floating)) \
            or not np.isfinite(relative_tolerance) or relative_tolerance <= 0:
        raise ValueError("relative_tolerance must be a positive finite number")
    newton = Newton(body, fixed, path.values, float(relative_tolerance),
                    positive_integer(iteration_limit, "iteration_limit", minimum=1))
    u, state, done = np.zeros(body.size), body.initial_state(), path.start
    history = {name: [] for name in ("load_factor", "displacement_history", "equivalent_plastic_strain_history",
                                     "reaction_force_history", "residual_history")}
    for target in path.targets:
        cuts = 0
        while not np.array_equal(done, target):
            factor = part_way(done, target, cuts)
            new, residuals = newton.step(u, state, done, factor)
            if new is None:
                cuts += 1
                if cuts > STEP_CUT_LIMIT:
                    raise PlasticityConvergenceError(
                        f"no convergence from {describe_increment(done, target, path.names)}", load_factor=done,
                        displacement=u.reshape(-1, 3).copy(), residual_history=tuple(residuals))
                continue
            (u, state), done, cuts = new, factor, 0
            reaction = np.zeros(body.size)
            reaction[fixed] = (body.internal(u, state)[0] - newton.load(done))[fixed]
            for name, value in (("load_factor", done), ("displacement_history", u.reshape(-1, 3).copy()),
                                ("equivalent_plastic_strain_history", body.mean(state[-1])),
                                ("reaction_force_history", reaction.reshape(-1, 3)),
                                ("residual_history", tuple(residuals))):
                history[name].append(value)
    residual = body.internal(u, state)[0] - newton.load(done)
    reaction = np.zeros(body.size)
    reaction[fixed] = residual[fixed]
    strain, stress, *means = body.element_means(u, state)
    common = {name: tuple(value) if name == "residual_history" else np.array(value)
              for name, value in history.items()}
    common |= dict(displacement=u.reshape(-1, 3), strain=strain, stress=stress, plastic_strain=means[0],
                   equivalent_plastic_strain=means[-1], von_mises_stress=von_mises(deviator(stress)),
                   applied_force=body.applied.reshape(body.applied.shape[:-1] + (-1, 3)),
                   reaction_force=reaction.reshape(-1, 3), residual_force=residual.reshape(-1, 3),
                   geometry_nodes=np.array(body.geometry, dtype=float), load_case_names=path.names,
                   load_factor=recorded_factors(history["load_factor"], path.names),
                   stopping_correction_history=tuple(newton.corrections))
    return common, state, means
