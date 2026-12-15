# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Large-deformation static equilibrium of a compressible Neo-Hookean solid on tetrahedra in SI units.

Total Lagrangian: every quantity is measured on the reference (undeformed) mesh. The strain energy
per unit reference volume is

    W(F) = mu/2 (tr(F^T F) - 3) - mu ln J + lambda/2 (ln J)^2,    J = det F,

with mu and lambda the Lame constants of the given Young's modulus and Poisson ratio, so a small
deformation is the material of ``solve_elasticity_3d``. Linear tetrahedra (``Mesh3D``) take one
point per element; straight-sided ten-node tetrahedra (``QuadraticMesh3D``) take the positive
four-point degree-two rule. Loads are dead: they keep their reference direction and size, and
they all grow with one load factor from 0 to 1. Each load step is solved by Newton's method with
the exact tangent, a backtracking line search and step halving. See
docs/packages/galerkin/hyperelasticity3d.md.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import _elasticity3d
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import tet10_basis
from .buckling3d import RULE14
from .core.checks import refuse_live
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["HyperelasticConvergenceError", "NeoHookean3DResult", "solve_neo_hookean_3d"]

# The positive four-point degree-two rule of the quadratic elastic solver: barycentric points, equal weights.
_GAUSS2 = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)
_N2, _D2 = tet10_basis(_GAUSS2)
_N14, _D14 = tet10_basis(RULE14[0])
# Shape-function integrals of a constant over a ten-node tetrahedron, per unit volume.
_BODY_WEIGHTS = np.repeat([-1 / 20, 1 / 5], [4, 6])
_CHUNK = 512
_ARMIJO = 1e-4
_SMALLEST_STEP = 2.0 ** -8
#: consecutive halvings of a load step before HyperelasticConvergenceError
STEP_CUT_LIMIT = 8
_ROUNDING = 16 * np.finfo(float).eps
_EYE = np.eye(3)


class HyperelasticConvergenceError(RuntimeError):
    """A load step that no Newton iteration, line search or step halving could converge.

    load_factor is the last converged load factor (0 before the first step), displacement the
    (N, 3) displacement there in m, and residual_history the free-residual norms in N of the
    attempts of the failed step.
    """

    def __init__(self, message, *, load_factor, displacement, residual_history):
        super().__init__(message)
        self.load_factor = load_factor
        self.displacement = displacement
        self.residual_history = residual_history


@dataclass(frozen=True, eq=False)
class NeoHookean3DResult(ResultSurface):
    """Converged state at load factor 1 and the converged history of the load steps.

    Per-element fields are (T, ...) arrays: constant on linear tetrahedra, reference-volume means
    of the four integration points on ten-node tetrahedra (also for the Cauchy stress, which is
    averaged over the reference element). Force arrays are (N, 3) in N: applied_force is the full
    dead load, residual_force is internal minus applied force, and reaction_force is the support
    force on the prescribed components (zero elsewhere). History arrays have one entry per
    converged load factor; residual_history and line_search_history hold one tuple per step: the
    free-residual norms (N) from the start of the step and the accepted line-search fractions.
    """

    displacement: np.ndarray
    deformation_gradient: np.ndarray
    jacobian: np.ndarray
    first_piola_kirchhoff_stress: np.ndarray
    second_piola_kirchhoff_stress: np.ndarray
    cauchy_stress: np.ndarray
    strain_energy_density: np.ndarray
    strain_energy: float
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    load_factor: np.ndarray
    displacement_history: np.ndarray
    strain_energy_history: np.ndarray
    residual_history: tuple
    line_search_history: tuple

    BASIS = "3d"
    UNITS = MappingProxyType({
        "displacement": "m", "deformation_gradient": "1", "jacobian": "1",
        "first_piola_kirchhoff_stress": "Pa", "second_piola_kirchhoff_stress": "Pa", "cauchy_stress": "Pa",
        "strain_energy_density": "J/m^3", "strain_energy": "J", "applied_force": "N", "reaction_force": "N",
        "residual_force": "N", "load_factor": "1", "displacement_history": "m", "strain_energy_history": "J",
        "residual_history": "N", "line_search_history": "1"})


def neo_hookean_stress(deformation_gradient, shear_modulus, lame_parameter, *, tangent=False):
    """Energy density W (Pa), first Piola-Kirchhoff stress P (Pa) and optionally dP/dF (Pa).

    deformation_gradient is (..., 3, 3) with det F > 0; the moduli broadcast against its leading
    shape. The tangent A[..., i, J, k, L] = dP_iJ / dF_kL has the major symmetry A_iJkL = A_kLiJ.
    """
    f = np.asarray(deformation_gradient, dtype=float)
    mu = np.asarray(shear_modulus, dtype=float)
    lam = np.asarray(lame_parameter, dtype=float)
    j = np.linalg.det(f)
    if not np.all(j > 0):
        raise ValueError("the deformation gradient must have a positive determinant")
    finv = np.linalg.inv(f)
    finv_t = np.swapaxes(finv, -1, -2)
    log_j = np.log(j)
    energy = mu / 2 * (np.einsum("...ij,...ij->...", f, f) - 3) - mu * log_j + lam / 2 * log_j ** 2
    m = mu[..., None, None]
    piola = m * (f - finv_t) + (lam * log_j)[..., None, None] * finv_t
    if not tangent:
        return energy, piola
    a = (m[..., None, None] * np.einsum("ik,JL->iJkL", _EYE, _EYE)
         + (mu - lam * log_j)[..., None, None, None, None] * np.einsum("...Li,...Jk->...iJkL", finv, finv)
         + lam[..., None, None, None, None] * np.einsum("...Ji,...Lk->...iJkL", finv, finv))
    return energy, piola, a


class _Solid:
    """Reference geometry, integration points, material and dead loads of one mesh."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio, body_force_density, traction):
        if isinstance(mesh, QuadraticMesh3D):
            linear, self.order = mesh.linear_mesh, 2
        elif isinstance(mesh, Mesh3D):
            linear, self.order = mesh, 1
        else:
            raise TypeError("hyperelasticity takes a galerkin.Mesh3D or a straight-sided QuadraticMesh3D")
        self.mesh = mesh
        gradients, self.volumes = _elasticity3d.element_geometry(linear)
        _, _, shear, lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
        self.shear = np.broadcast_to(np.asarray(shear, dtype=float), (linear.num_tets,))
        self.lame = np.broadcast_to(np.asarray(lame, dtype=float), (linear.num_tets,))
        self.tets = mesh.tets
        self.corners = linear.tets
        self.nodes = mesh.nodes
        if self.order == 1:
            self.grad = gradients[:, None]                                  # (T, 1, 4, 3)
            self.weights = np.ones(1)
        else:
            self.grad = np.einsum("qak,tkj->tqaj", _D2, gradients)          # (T, 4, 10, 3)
            self.weights = np.full(4, 0.25)
        self.local = self.tets.shape[1]
        dofs = (3 * self.tets[:, :, None] + np.arange(3)).reshape(len(self.tets), -1)
        self.dofs = dofs
        self.rows = np.repeat(dofs, dofs.shape[1], axis=1)
        self.cols = np.tile(dofs, (1, dofs.shape[1]))
        self.size = 3 * len(self.nodes)
        self.applied = self._load(linear, body_force_density, traction)

    def _load(self, linear, body_force_density, traction):
        load = np.zeros((len(self.nodes), 3))
        if body_force_density is not None:
            if callable(body_force_density):
                load += self._callable_body(body_force_density)
            else:
                body = _elasticity3d.load_vector(body_force_density, "body_force_density")
                weights = (np.full(4, 1 / 4) if self.order == 1 else _BODY_WEIGHTS)
                np.add.at(load, self.tets, (self.volumes[:, None] * weights)[:, :, None] * body)
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map exterior face tags to Cartesian vectors")
            for tag, value in traction.items():
                faces, area = _elasticity3d.traction_geometry(linear, tag)
                lifted = faces if self.order == 1 else self.mesh.tagged_faces[tag]
                if callable(value):
                    load += _elasticity3d.callable_traction_load(self.nodes, self.corners, lifted, value,
                                                                 quadratic=self.order == 2)
                    continue
                vector = _elasticity3d.load_vector(value, "traction")
                if self.order == 1:
                    np.add.at(load, faces, area[:, None, None] * vector / 3)
                else:
                    # corner shape functions integrate to zero on a triangle, edge ones to area/3
                    np.add.at(load, lifted[:, 3:], area[:, None, None] * vector / 3)
        if not np.isfinite(load).all():
            raise ValueError("the mechanical load exceeds floating-point range")
        return load.ravel()

    def _callable_body(self, field):
        bary, weights = RULE14
        shape = bary if self.order == 1 else _N14                            # (Q, local)
        points = np.einsum("qk,tkd->tqd", bary, self.nodes[self.corners])
        count = points.shape[0] * points.shape[1]
        values = np.asarray(field(points.reshape(-1, 3).copy()))
        if values.dtype.kind not in "iuf" or values.shape != (count, 3) or not np.all(np.isfinite(values)):
            raise ValueError(f"a body force callback must return finite real values of shape ({count}, 3) in N/m^3")
        values = values.astype(float).reshape(points.shape)
        local = np.einsum("t,q,qa,tqd->tad", self.volumes, weights, shape, values)
        load = np.zeros((len(self.nodes), 3))
        np.add.at(load, self.tets, local)
        return load

    def gradient(self, u, part):
        """(t, Q, 3, 3) deformation gradients of elements ``part``; relative displacements first."""
        local = u.reshape(-1, 3)[self.tets[part]]
        return _EYE + np.einsum("tai,tqaj->tqij", local - local[:, :1], self.grad[part])

    def jacobians_positive(self, u):
        for part in self._parts():
            if not np.all(np.linalg.det(self.gradient(u, part)) > 0):
                return False
        return True

    def _parts(self):
        for first in range(0, len(self.tets), _CHUNK):
            yield slice(first, first + _CHUNK)

    def _weight(self, part):
        return self.volumes[part, None] * self.weights                     # (t, Q)

    def internal(self, u, *, tangent=False):
        """Internal force (3N,), strain energy (J) and, with tangent=True, the sparse tangent."""
        force = np.zeros(self.size)
        energy = 0.0
        data = [] if tangent else None
        for part in self._parts():
            f = self.gradient(u, part)
            mu = np.broadcast_to(self.shear[part, None], f.shape[:2])
            lam = np.broadcast_to(self.lame[part, None], f.shape[:2])
            out = neo_hookean_stress(f, mu, lam, tangent=tangent)
            w = self._weight(part)
            energy += float(np.sum(w * out[0]))
            local = np.einsum("tq,tqiJ,tqaJ->tai", w, out[1], self.grad[part])
            np.add.at(force, self.dofs[part], local.reshape(len(local), -1))
            if tangent:
                grad = self.grad[part]
                weighted = grad * w[:, :, None, None]                                       # (t, Q, a, J)
                # (t, Q, a, i, k, L) = sum_J w N_a,J A_iJkL, then contract L with N_b,L
                left = np.einsum("tqaJ,tqiJkL->tqaikL", weighted, out[2], optimize=True)
                k = np.einsum("tqaikL,tqbL->taibk", left, grad, optimize=True)
                data.append(k.reshape(len(k), -1))
        if not tangent:
            return force, energy
        values = np.concatenate(data).ravel()
        matrix = sparse.coo_matrix((values, (self.rows.ravel(), self.cols.ravel())),
                                   shape=(self.size, self.size)).tocsr()
        return force, energy, matrix

    def fields(self, u):
        """Reference-volume means per element of F, J, P, S, sigma and W."""
        out = {name: [] for name in ("f", "j", "p", "s", "sigma", "w")}
        for part in self._parts():
            f = self.gradient(u, part)
            mu = np.broadcast_to(self.shear[part, None], f.shape[:2])
            lam = np.broadcast_to(self.lame[part, None], f.shape[:2])
            w_density, p = neo_hookean_stress(f, mu, lam)
            j = np.linalg.det(f)
            finv = np.linalg.inv(f)
            s = finv @ p
            sigma = p @ np.swapaxes(f, -1, -2) / j[..., None, None]
            q = self.weights
            for name, value in (("f", f), ("p", p), ("s", s), ("sigma", sigma)):
                out[name].append(np.einsum("q,tqij->tij", q, value))
            out["j"].append(j @ q)
            out["w"].append(w_density @ q)
        return {name: np.concatenate(value) for name, value in out.items()}


def _load_factors(load_steps):
    if isinstance(load_steps, (bool, np.bool_)):
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    if isinstance(load_steps, (int, np.integer)):
        if load_steps < 1:
            raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
        return np.arange(1, int(load_steps) + 1) / int(load_steps)
    if not isinstance(load_steps, (Sequence, np.ndarray)) or isinstance(load_steps, str):
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    factors = np.asarray(load_steps)
    if (factors.ndim != 1 or not len(factors) or factors.dtype.kind not in "iuf"
            or not np.all(np.isfinite(factors))):
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    factors = factors.astype(float)
    if factors[0] <= 0 or np.any(np.diff(factors) <= 0) or factors[-1] != 1.0:
        raise ValueError("load_steps must be a positive integer or an increasing sequence ending at 1")
    return factors


def _positive_integer(value, name, *, minimum):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError(f"{name} must be an integer of at least {minimum}")
    return int(value)


class _Newton:
    """Newton iterations of one load step on the free components."""

    def __init__(self, solid, fixed, values, rtol, max_iterations):
        self.solid, self.fixed, self.values = solid, fixed, values
        mask = np.ones(solid.size, dtype=bool)
        mask[fixed] = False
        self.free = np.flatnonzero(mask)
        self.rtol, self.max_iterations = rtol, max_iterations

    def _residual(self, u, s):
        force, _ = self.solid.internal(u)
        return force - s * self.solid.applied, force

    def _converged(self, norm, internal, s, history):
        scale = max(float(np.linalg.norm(internal)), float(np.linalg.norm(s * self.solid.applied)))
        if norm <= self.rtol * scale or norm <= _ROUNDING * max(history[0], scale):
            return True
        # a rounding plateau: far below the start of the step and no longer halving
        return len(history) > 2 and norm <= 1e-9 * history[0] and norm >= 0.5 * history[-2]

    def step(self, u_start, s_start, s):
        """Converged displacement at load factor s from the converged state at s_start, or None."""
        solid, free, fixed = self.solid, self.free, self.fixed
        force, _, k = solid.internal(u_start, tangent=True)
        residual = force - s * solid.applied
        history = [float(np.linalg.norm(residual[free]))]
        fractions = []
        increment = np.zeros(solid.size)
        increment[fixed] = (s - s_start) * self.values
        k_free = k[free][:, free]
        try:
            lu = splu(k_free.tocsc())
            increment[free] = lu.solve(-(residual[free] + k[free][:, fixed] @ increment[fixed]))
        except RuntimeError:
            return None, history, fractions
        del lu, k, k_free                     # one factorization in memory at a time
        u = u_start + increment
        if not np.all(np.isfinite(u)) or not solid.jacobians_positive(u):
            return None, history, fractions
        fractions.append(1.0)
        residual, internal = self._residual(u, s)
        history.append(float(np.linalg.norm(residual[free])))
        for _ in range(self.max_iterations):
            if self._converged(history[-1], internal, s, history):
                return u, history, fractions
            _, _, k = solid.internal(u, tangent=True)
            try:
                direction = splu(k[free][:, free].tocsc()).solve(-residual[free])
            except RuntimeError:
                return None, history, fractions
            if not np.all(np.isfinite(direction)):
                return None, history, fractions
            alpha, accepted = 1.0, False
            while alpha >= _SMALLEST_STEP:
                trial = u.copy()
                trial[free] += alpha * direction
                if solid.jacobians_positive(trial):
                    trial_residual, trial_internal = self._residual(trial, s)
                    norm = float(np.linalg.norm(trial_residual[free]))
                    if norm <= (1 - _ARMIJO * alpha) * history[-1]:
                        accepted = True
                        break
                alpha /= 2
            if not accepted:
                return None, history, fractions
            u, residual, internal = trial, trial_residual, trial_internal
            fractions.append(alpha)
            history.append(norm)
        if self._converged(history[-1], internal, s, history):
            return u, history, fractions
        return None, history, fractions


def solve_neo_hookean_3d(mesh, *, youngs_modulus, poisson_ratio, prescribed_displacement, body_force_density=None,
                         traction=None, load_steps=10, relative_tolerance=1e-10, iteration_limit=25):
    """Static large deformation of a compressible Neo-Hookean solid, in metres and SI units.

    mesh is a Mesh3D (linear tetrahedra) or a straight-sided QuadraticMesh3D. Give E in Pa and the
    Poisson ratio in (-1, 0.5), as scalars or mappings from region names; mu and lambda follow as in
    linear elasticity. prescribed_displacement maps (node, component) to the displacement in m at
    load factor 1; each disconnected component must have its six rigid modes held. Loads are dead
    loads on the reference configuration: body_force_density (N/m^3 of reference volume) is a
    Cartesian vector or a callable field(points (Q, 3)) -> (Q, 3) integrated with a 14-point
    degree-5 rule; traction maps exterior face tags to a nominal traction (Pa of reference area),
    a vector or a callable field(points, outward_normals) as in solve_elasticity_3d. Every load
    and prescribed displacement is multiplied by the load factor.

    load_steps is a number of equal steps or an increasing sequence of load factors ending at 1.
    A step starts from the previous converged state with the prescribed increment spread through
    the tangent, then iterates Newton's method. An iterate is converged when the norm of the free
    residual is at most relative_tolerance times the larger of the norms of the internal and the
    applied force, at most 16 eps times the larger of that scale and the first residual of the
    step, or once it is 1e-9 below the first residual of the step and no longer halves (rounding).
    Each update tries the fractions 1, 1/2, ... 1/256 and takes the first with J > 0 at every
    integration point and a free residual norm reduced by at least 1e-4 times the fraction. A
    step that fails, or does not converge in iteration_limit updates, is halved, at most
    8 times in a row (STEP_CUT_LIMIT); then HyperelasticConvergenceError is raised.

    Volumetric locking: linear tetrahedra become too stiff as the Poisson ratio approaches 0.5;
    prefer the ten-node mesh there. Follower (pressure) loads, contact, a mixed nearly
    incompressible formulation and path following through limit points are outside this solver.
    JAX and PyTorch values are refused (TypeError).
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit)):
        refuse_text(name, value)
        if not callable(value):
            refuse_live(value, name)
    solid = _Solid(mesh, youngs_modulus, poisson_ratio, body_force_density, traction)
    fixed_map = _elasticity3d.constrained_dofs(mesh, prescribed_displacement)
    fixed = np.array(sorted(fixed_map), dtype=int)
    values = np.array([fixed_map[d] for d in fixed], dtype=float)
    targets = _load_factors(load_steps)
    rtol = relative_tolerance
    if isinstance(rtol, (bool, np.bool_)) or not isinstance(rtol, (int, float, np.integer, np.floating)) \
            or not np.isfinite(rtol) or rtol <= 0:
        raise ValueError("relative_tolerance must be a positive finite number")
    newton = _Newton(solid, fixed, values, float(rtol),
                     _positive_integer(iteration_limit, "iteration_limit", minimum=1))
    u = np.zeros(solid.size)
    s_done = 0.0
    factors, displacements, energies, residuals, fractions = [], [], [], [], []
    for target in targets:
        cuts = 0
        while s_done < target:
            s = target if cuts == 0 else s_done + (target - s_done) / 2 ** cuts
            new, history, accepted = newton.step(u, s_done, s)
            if new is None:
                cuts += 1
                if cuts > STEP_CUT_LIMIT:
                    raise HyperelasticConvergenceError(
                        f"no convergence from load factor {s_done:.6g} towards {target:.6g}",
                        load_factor=s_done, displacement=u.reshape(-1, 3).copy(), residual_history=tuple(history))
                continue
            u, s_done, cuts = new, s, 0
            force, energy = solid.internal(u)
            factors.append(s)
            displacements.append(u.reshape(-1, 3).copy())
            energies.append(energy)
            residuals.append(tuple(history))
            fractions.append(tuple(accepted))
    force, energy = solid.internal(u)
    residual = force - solid.applied
    reaction = np.zeros(solid.size)
    reaction[fixed] = residual[fixed]
    fields = solid.fields(u)
    return NeoHookean3DResult(
        displacement=u.reshape(-1, 3), deformation_gradient=fields["f"], jacobian=fields["j"],
        first_piola_kirchhoff_stress=fields["p"], second_piola_kirchhoff_stress=fields["s"],
        cauchy_stress=fields["sigma"], strain_energy_density=fields["w"], strain_energy=energy,
        applied_force=solid.applied.reshape(-1, 3), reaction_force=reaction.reshape(-1, 3),
        residual_force=residual.reshape(-1, 3), load_factor=np.array(factors),
        displacement_history=np.array(displacements), strain_energy_history=np.array(energies),
        residual_history=tuple(residuals), line_search_history=tuple(fractions))
