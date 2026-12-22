# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The state, return map, body and Newton iteration shared by galerkin's 3D J2 plasticity solvers.

``plasticity3d`` (small strain) and ``finite_strain_plasticity3d`` both use them; the code is that of
``plasticity3d``, moved here unchanged so that neither module imports the other's private names.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import _elasticity3d, _tetra_materials
from ._quadratic_bulk3d import tet10_basis
from .buckling3d import RULE14
from .core.quadrature import triangle_symmetric_rule
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

_GAUSS2 = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)
_, _D2 = tet10_basis(_GAUSS2)
_N14, _D14 = tet10_basis(RULE14[0])
_BODY_WEIGHTS = np.repeat([-1 / 20, 1 / 5], [4, 6])
_CHUNK = 512
_ARMIJO = 1e-4
_SMALLEST_STEP = 2.0 ** -8
_ROUNDING = 16 * np.finfo(float).eps
_EYE = np.eye(3)
_SYM = 0.5 * (np.einsum("ik,jl->ijkl", _EYE, _EYE) + np.einsum("il,jk->ijkl", _EYE, _EYE))
_ONE = np.einsum("ij,kl->ijkl", _EYE, _EYE)
_DEV = _SYM - _ONE / 3
_ROOT_2_3 = np.sqrt(2 / 3)


@dataclass(frozen=True)
class _State:
    plastic_strain: np.ndarray      # (T, Q, 3, 3)
    back_stress: np.ndarray         # (T, Q, 3, 3)
    equivalent: np.ndarray          # (T, Q)


def _return_map(strain, state, bulk, shear, yield_stress, h_iso, h_kin, *, tangent):
    """Backward Euler radial return at every point of a chunk: stress, new state, tangent, active mask.

    strain (t, Q, 3, 3); state arrays of the same leading shape; material arrays (t,) per element.
    """
    k, g = bulk[:, None], shear[:, None]
    sy, hi, hk = yield_stress[:, None], h_iso[:, None], h_kin[:, None]
    trace = np.trace(strain, axis1=-2, axis2=-1)
    deviator = strain - trace[..., None, None] / 3 * _EYE
    s_trial = 2 * g[..., None, None] * (deviator - state.plastic_strain)
    xi = s_trial - state.back_stress
    norm = np.sqrt(np.einsum("...ij,...ij->...", xi, xi))
    f = norm - _ROOT_2_3 * (sy + hi * state.equivalent)
    # a point yields when the trial function is positive beyond rounding of its own size
    active = f > 64 * np.finfo(float).eps * np.maximum(norm, _ROOT_2_3 * sy)
    dgamma = np.where(active, f / (2 * g + 2 / 3 * (hi + hk)), 0.0)
    safe = np.where(norm > 0, norm, 1.0)
    n = xi / safe[..., None, None]
    s = s_trial - (2 * g * dgamma)[..., None, None] * n
    stress = s + (k * trace)[..., None, None] * _EYE
    new = _State(state.plastic_strain + dgamma[..., None, None] * n,
                 state.back_stress + (2 / 3 * hk * dgamma)[..., None, None] * n,
                 state.equivalent + _ROOT_2_3 * dgamma)
    if not tangent:
        return stress, new, None, active
    theta = np.where(active, 1 - 2 * g * dgamma / safe, 1.0)
    thetabar = np.where(active, 1 / (1 + (hi + hk) / (3 * g)) - (1 - theta), 0.0)
    c = ((k[..., None, None, None, None] * _ONE + (2 * g * theta)[..., None, None, None, None] * _DEV)
         - (2 * g * thetabar)[..., None, None, None, None] * np.einsum("...ij,...kl->...ijkl", n, n))
    return stress, new, c, active


def _nonnegative(mesh, value, name):
    values = _tetra_materials.region_property(mesh, value, name, positive=False)
    if np.any(np.asarray(values) < 0):
        raise ValueError(f"{name} must be >= 0")
    return values


#: tolerance on the distance of a curved face's vertices from its sphere, relative to the radius
CURVE_TOLERANCE = 1e-8
_FACE_EDGES = ((0, 1), (1, 2), (2, 0))       # a lifted face lists corners 0, 1, 2 then the midpoints of these edges


def _curved_nodes(mesh, curved_faces):
    """(N, 3) node coordinates with the edge midpoints of the tagged faces moved onto their spheres."""
    if not isinstance(curved_faces, Mapping) or not curved_faces:
        raise ValueError("curved_faces must map exterior face tags to (center, radius) spheres")
    nodes = np.array(mesh.nodes, dtype=float)
    moved = {}
    for tag, spec in curved_faces.items():
        if not isinstance(tag, str) or tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
            raise ValueError(f"curved_faces tag {tag!r} is not a nonempty exterior face tag of the mesh")
        try:
            center, radius = spec
            center = np.asarray(center, dtype=float).reshape(3)
            radius = float(radius)
        except (TypeError, ValueError):
            raise ValueError(f"curved_faces[{tag!r}] must be (center (3,), radius) in metres") from None
        if not np.all(np.isfinite(center)) or not np.isfinite(radius) or not radius > 0:
            raise ValueError(f"curved_faces[{tag!r}] needs a finite center and a radius > 0")
        faces = np.asarray(mesh.tagged_faces[tag])
        corners = nodes[faces[:, :3]] - center
        if np.max(np.abs(np.linalg.norm(corners, axis=-1) - radius)) > CURVE_TOLERANCE * radius:
            raise ValueError(f"the vertices of curved_faces[{tag!r}] must lie on its sphere")
        for k, (i, j) in enumerate(_FACE_EDGES):
            mid = (corners[:, i] + corners[:, j]) / 2
            length = np.linalg.norm(mid, axis=1)
            if np.any(length <= 1e-3 * radius):
                raise ValueError(f"an edge of curved_faces[{tag!r}] spans half its sphere or more")
            points = center + radius * mid / length[:, None]
            for node, point in zip(faces[:, 3 + k], points):
                node = int(node)
                if node in moved and np.max(np.abs(moved[node] - point)) > CURVE_TOLERANCE * radius:
                    raise ValueError("an edge midpoint is listed on two different spheres")
                moved[node] = point
    for node, point in moved.items():
        nodes[node] = point
    return nodes


def _reference_derivatives(derivatives):
    """(Q, 10, 3) derivatives with respect to (xi1, xi2, xi3) from those with respect to the barycentrics."""
    return derivatives[:, :, 1:] - derivatives[:, :, :1]


def _iso_geometry(element_nodes, derivatives):
    """Basis gradients (T, Q, 10, 3) and |det J| (T, Q) of the quadratic map of element nodes (T, 10, 3)."""
    reference = _reference_derivatives(derivatives)
    jacobian = np.einsum("tka,qkb->tqab", element_nodes, reference)
    det = np.linalg.det(jacobian)
    if not np.all(det > 0):
        raise ValueError("a curved face folds its tetrahedron (refine the mesh at the curved face or check "
                         "curved_faces)")
    grad = np.einsum("qkb,tqba->tqka", reference, np.linalg.inv(jacobian))
    return grad, det


class _Body:
    """Reference geometry, integration points, material constants and loads of one mesh."""

    def __init__(self, mesh, youngs_modulus, poisson_ratio, yield_stress, h_iso, h_kin, body_force_density,
                 traction, curved_faces=None):
        if isinstance(mesh, QuadraticMesh3D):
            linear, self.order = mesh.linear_mesh, 2
        elif isinstance(mesh, Mesh3D):
            linear, self.order = mesh, 1
        else:
            raise TypeError("plasticity takes a galerkin.Mesh3D or a straight-sided QuadraticMesh3D")
        self.mesh = mesh
        gradients, self.volumes = _elasticity3d.element_geometry(linear)
        young, poisson, shear, lame = _elasticity3d.elastic_moduli(linear, youngs_modulus, poisson_ratio)
        count = linear.num_tets
        full = lambda v: np.broadcast_to(np.asarray(v, dtype=float), (count,))  # noqa: E731
        self.shear = full(shear)
        self.bulk = full(lame) + 2 / 3 * self.shear
        self.yield_stress = full(_tetra_materials.region_property(linear, yield_stress, "yield_stress", positive=True))
        self.h_iso = full(_nonnegative(linear, h_iso, "isotropic_hardening_modulus"))
        self.h_kin = full(_nonnegative(linear, h_kin, "kinematic_hardening_modulus"))
        self.tets = mesh.tets
        self.corners = linear.tets
        self.nodes = mesh.nodes
        self.curved = curved_faces is not None
        if self.curved and self.order != 2:
            raise ValueError("curved_faces needs a QuadraticMesh3D")
        self.geometry = _curved_nodes(mesh, curved_faces) if self.curved else mesh.nodes
        if self.order == 1:
            self.grad = gradients[:, None]
            self.weights = np.ones(1)
        elif self.curved:
            self.grad, det = _iso_geometry(self.geometry[self.tets], _D2)
            self.weights = np.full(4, 0.25)
            self.point_weights = det / 6 * self.weights          # the reference tetrahedron has volume 1/6
        else:
            self.grad = np.einsum("qak,tkj->tqaj", _D2, gradients)
            self.weights = np.full(4, 0.25)
        self.points = len(self.weights)
        dofs = (3 * self.tets[:, :, None] + np.arange(3)).reshape(len(self.tets), -1)
        self.dofs = dofs
        self.rows = np.repeat(dofs, dofs.shape[1], axis=1)
        self.cols = np.tile(dofs, (1, dofs.shape[1]))
        self.size = 3 * len(self.nodes)
        self.applied = self._load(linear, body_force_density, traction)

    def initial_state(self):
        shape = (len(self.tets), self.points)
        return _State(np.zeros(shape + (3, 3)), np.zeros(shape + (3, 3)), np.zeros(shape))

    def _load(self, linear, body_force_density, traction):
        if self.curved:
            return self._curved_load(linear, body_force_density, traction)
        load = np.zeros((len(self.nodes), 3))
        if body_force_density is not None:
            if callable(body_force_density):
                load += self._callable_body(body_force_density)
            else:
                body = _elasticity3d.load_vector(body_force_density, "body_force_density")
                weights = np.full(4, 1 / 4) if self.order == 1 else _BODY_WEIGHTS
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
                    np.add.at(load, lifted[:, 3:], area[:, None, None] * vector / 3)
        if not np.isfinite(load).all():
            raise ValueError("the mechanical load exceeds floating-point range")
        return load.ravel()

    def _curved_load(self, linear, body_force_density, traction):
        """Loads on the isoparametric geometry: the 14-point rule in the volume (exact for N |det J| of
        degree 5), Dunavant's degree-6 rule on every traction face through its six-node surface map."""
        load = np.zeros((len(self.nodes), 3))
        if body_force_density is not None:
            if callable(body_force_density):
                field = body_force_density
            else:
                body = _elasticity3d.load_vector(body_force_density, "body_force_density")
                field = lambda points: np.broadcast_to(body, points.shape)  # noqa: E731
            _, det = _iso_geometry(self.geometry[self.tets], _D14)
            points = np.einsum("qk,tkd->tqd", _N14, self.geometry[self.tets])
            count = points.shape[0] * points.shape[1]
            values = np.asarray(field(points.reshape(-1, 3).copy()))
            if values.dtype.kind not in "iuf" or values.shape != (count, 3) or not np.all(np.isfinite(values)):
                raise ValueError(f"a body force callback must return finite real values of shape ({count}, 3) "
                                 "in N/m^3")
            values = values.astype(float).reshape(points.shape)
            local = np.einsum("tq,q,qa,tqd->tad", det / 6, RULE14[1], _N14, values)
            np.add.at(load, self.tets, local)
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map exterior face tags to Cartesian vectors")
            bary, weights = triangle_symmetric_rule(_elasticity3d.TRACTION_RULE_DEGREE)
            lam = bary
            shape = np.concatenate([lam * (2 * lam - 1), 4 * np.stack([lam[:, i] * lam[:, j] for i, j in _FACE_EDGES],
                                                                     axis=1)], axis=1)
            # derivatives with respect to (u, v), lambda = (1 - u - v, u, v)
            dlam = np.array([[-1.0, -1.0], [1.0, 0.0], [0.0, 1.0]])
            dshape = np.concatenate([(4 * lam - 1)[:, :, None] * dlam[None],
                                     np.stack([4 * (lam[:, j, None] * dlam[i] + lam[:, i, None] * dlam[j])
                                               for i, j in _FACE_EDGES], axis=1)], axis=1)       # (Q, 6, 2)
            for tag, value in traction.items():
                _elasticity3d.traction_geometry(linear, tag)                  # checks the tag
                faces = np.asarray(self.mesh.tagged_faces[tag])
                x = self.geometry[faces]                                          # (F, 6, 3)
                points = np.einsum("qk,fkd->fqd", shape, x)
                tangents = np.einsum("qkb,fkd->fqbd", dshape, x)
                normal_area = np.cross(tangents[:, :, 0], tangents[:, :, 1])     # outward for outward-wound faces
                jac = np.linalg.norm(normal_area, axis=-1)
                if callable(value):
                    count = points.shape[0] * points.shape[1]
                    values = np.asarray(value(points.reshape(-1, 3).copy(),
                                              (normal_area / jac[..., None]).reshape(-1, 3).copy()))
                    if values.dtype.kind not in "iuf" or values.shape != (count, 3) or not np.all(np.isfinite(values)):
                        raise ValueError(f"a traction callback must return finite real values of shape ({count}, 3) "
                                         "in Pa")
                    values = values.astype(float).reshape(points.shape)
                else:
                    values = np.broadcast_to(_elasticity3d.load_vector(value, "traction"), points.shape)
                local = np.einsum("fq,q,qa,fqd->fad", jac / 2, weights, shape, values)
                np.add.at(load, faces, local)
        if not np.isfinite(load).all():
            raise ValueError("the mechanical load exceeds floating-point range")
        return load.ravel()

    def _callable_body(self, field):
        bary, weights = RULE14
        shape = bary if self.order == 1 else _N14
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

    def _parts(self):
        for first in range(0, len(self.tets), _CHUNK):
            yield slice(first, first + _CHUNK)

    def strain(self, u, part):
        local = u.reshape(-1, 3)[self.tets[part]]
        grad = np.einsum("tai,tqaj->tqij", local - local[:, :1], self.grad[part])
        return (grad + np.swapaxes(grad, -1, -2)) / 2

    def _weight(self, part):
        if self.curved:
            return self.point_weights[part]
        return self.volumes[part, None] * self.weights

    def mean(self, values, part=slice(None)):
        """Element means (t, ...) of point values (t, Q, ...): equal weights, or |det J| on curved elements."""
        if not self.curved:
            return values @ self.weights
        w = self.point_weights[part]
        return np.einsum("tq,tq...->t...", w / w.sum(axis=1, keepdims=True), values)

    def _material(self, part):
        return (self.bulk[part], self.shear[part], self.yield_stress[part], self.h_iso[part], self.h_kin[part])

    def internal(self, u, state, *, tangent=False):
        """Internal force (3N,), updated state, active point count and, with tangent=True, the sparse tangent."""
        force = np.zeros(self.size)
        elastic = np.zeros(self.size)
        data = [] if tangent else None
        parts_state = ([], [], [])
        active_count = 0
        for part in self._parts():
            eps = self.strain(u, part)
            old = _State(state.plastic_strain[part], state.back_stress[part], state.equivalent[part])
            stress, new, c, active = _return_map(eps, old, *self._material(part), tangent=tangent)
            active_count += int(active.sum())
            for store, value in zip(parts_state, (new.plastic_strain, new.back_stress, new.equivalent)):
                store.append(value)
            w = self._weight(part)
            local = np.einsum("tq,tqij,tqaj->tai", w, stress, self.grad[part])
            np.add.at(force, self.dofs[part], local.reshape(len(local), -1))
            # the internal force of the total strain through the elastic stiffness: the size of the rounding
            # in a stress 2G (dev eps - eps_p), which does not vanish at a stress-free plastic state
            trial = (2 * self.shear[part, None, None, None] * eps
                     + ((self.bulk[part] - 2 / 3 * self.shear[part])[:, None] * np.trace(eps, axis1=-2, axis2=-1))
                     [..., None, None] * _EYE)
            np.add.at(elastic, self.dofs[part], np.abs(np.einsum("tq,tqij,tqaj->tai", w, trial, self.grad[part]))
                      .reshape(len(local), -1))
            if tangent:
                weighted = self.grad[part] * w[:, :, None, None]
                left = np.einsum("tqaj,tqijkl->tqaikl", weighted, c, optimize=True)
                k = np.einsum("tqaikl,tqbl->taibk", left, self.grad[part], optimize=True)
                data.append(k.reshape(len(k), -1))
        new_state = _State(*(np.concatenate(s) for s in parts_state))
        self.rounding_scale = float(np.linalg.norm(elastic))
        if not tangent:
            return force, new_state, active_count
        matrix = sparse.coo_matrix((np.concatenate(data).ravel(), (self.rows.ravel(), self.cols.ravel())),
                                   shape=(self.size, self.size)).tocsr()
        return force, new_state, active_count, matrix

    def plastic_rounding_scale(self, state):
        """Norm of the absolutely assembled force of 2G |eps_p|: the rounding of the stress 2G (dev eps - eps_p) at
        a stress-free state whose total strain has reached the plastic strain of state."""
        force = np.zeros(self.size)
        for part in self._parts():
            stress = 2 * self.shear[part, None, None, None] * np.abs(state.plastic_strain[part])
            local = np.abs(np.einsum("tq,tqij,tqaj->tai", self._weight(part), stress, self.grad[part]))
            np.add.at(force, self.dofs[part], local.reshape(len(local), -1))
        return float(np.linalg.norm(force))

    def fields(self, u, state):
        """Per-element means of strain, stress, plastic strain, back stress and equivalent plastic strain."""
        q = self.weights
        out = {name: [] for name in ("strain", "stress", "plastic", "back", "ep")}
        if self.curved:
            for part in self._parts():
                eps = self.strain(u, part)
                old = _State(state.plastic_strain[part], state.back_stress[part], state.equivalent[part])
                stress, _, _, _ = _return_map(eps, old, *self._material(part), tangent=False)
                for name, value in (("strain", eps), ("stress", stress), ("plastic", old.plastic_strain),
                                    ("back", old.back_stress), ("ep", old.equivalent)):
                    out[name].append(self.mean(value, part))
            return {name: np.concatenate(value) for name, value in out.items()}
        for part in self._parts():
            eps = self.strain(u, part)
            old = _State(state.plastic_strain[part], state.back_stress[part], state.equivalent[part])
            # the converged state is a fixed point of the return map: no further yielding
            stress, _, _, _ = _return_map(eps, old, *self._material(part), tangent=False)
            for name, value in (("strain", eps), ("stress", stress), ("plastic", old.plastic_strain),
                                ("back", old.back_stress)):
                out[name].append(np.einsum("q,tqij->tij", q, value))
            out["ep"].append(old.equivalent @ q)
        return {name: np.concatenate(value) for name, value in out.items()}


def _positive_integer(value, name, *, minimum):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError(f"{name} must be an integer of at least {minimum}")
    return int(value)


def _load_factors(load_factors):
    if (not isinstance(load_factors, (Sequence, np.ndarray)) or isinstance(load_factors, str)
            or isinstance(load_factors, (bool, np.bool_))):
        raise ValueError("load_factors must be a nonempty sequence of finite load factors")
    factors = np.asarray(load_factors)
    if factors.ndim != 1 or not len(factors) or factors.dtype.kind not in "iuf" or not np.all(np.isfinite(factors)):
        raise ValueError("load_factors must be a nonempty sequence of finite load factors")
    return factors.astype(float)


class InadmissibleState(ValueError):
    """A trial displacement the body cannot evaluate (an element inverts); Newton shortens the step instead."""


class _Newton:
    def __init__(self, body, fixed, values, rtol, iteration_limit):
        self.body, self.fixed, self.values = body, fixed, values
        mask = np.ones(body.size, dtype=bool)
        mask[fixed] = False
        self.free = np.flatnonzero(mask)
        self.rtol, self.iteration_limit = rtol, iteration_limit
        self.rounding_cap = 0.0

    def _converged(self, norm, internal, s, history):
        scale = max(float(np.linalg.norm(internal)), float(np.linalg.norm(s * self.body.applied)))
        # the rounding scale of the iterate, at most that of the converged start of the increment: a diverging
        # displacement makes the iterate's own rounding scale grow without bound, and with it the floor
        rounding = min(self.body.rounding_scale, self.rounding_cap)
        if norm <= self.rtol * scale or norm <= _ROUNDING * max(history[0], scale, rounding):
            return True
        return len(history) > 2 and norm <= 1e-9 * history[0] and norm >= 0.5 * history[-2]

    def _evaluate(self, u, state):
        """(internal force, trial state) at u, or None where the body cannot evaluate u."""
        try:
            force, trial, _ = self.body.internal(u, state)
        except InadmissibleState:
            return None
        return force, trial

    def step(self, u_start, state, s_start, s):
        """Converged (displacement, state) at load factor s from the converged state at s_start, or None."""
        body, free, fixed = self.body, self.free, self.fixed
        force, _, _, k = body.internal(u_start, state, tangent=True)
        self.rounding_cap = max(body.rounding_scale, body.plastic_rounding_scale(state))
        residual = force - s * body.applied
        history = [float(np.linalg.norm(residual[free]))]
        increment = np.zeros(body.size)
        increment[fixed] = (s - s_start) * self.values
        try:
            increment[free] = splu(k[free][:, free].tocsc()).solve(
                -(residual[free] + k[free][:, fixed] @ increment[fixed]))
        except RuntimeError:
            return None, history
        del k
        u = u_start + increment
        evaluated = self._evaluate(u, state)
        alpha = 1.0
        while evaluated is None:            # an element inverts: shorten the free part, keep the prescribed values
            alpha /= 2
            if alpha < _SMALLEST_STEP:
                return None, history
            u = u_start.copy()
            u[fixed] += increment[fixed]
            u[free] += alpha * increment[free]
            evaluated = self._evaluate(u, state)
        force, trial = evaluated
        residual = force - s * body.applied
        history.append(float(np.linalg.norm(residual[free])))
        for _ in range(self.iteration_limit):
            if not np.isfinite(history[-1]):
                return None, history
            if self._converged(history[-1], force, s, history):
                return (u, trial), history
            _, _, _, k = body.internal(u, state, tangent=True)
            try:
                direction = splu(k[free][:, free].tocsc()).solve(-residual[free])
            except RuntimeError:
                return None, history
            del k
            alpha = 1.0
            while alpha >= _SMALLEST_STEP:
                candidate = u.copy()
                candidate[free] += alpha * direction
                evaluated = self._evaluate(candidate, state)
                if evaluated is None:         # an element inverts: a failed step length
                    alpha /= 2
                    continue
                c_force, c_trial = evaluated
                c_residual = c_force - s * body.applied
                norm = float(np.linalg.norm(c_residual[free]))
                if norm <= (1 - _ARMIJO * alpha) * history[-1]:
                    break
                alpha /= 2
            else:
                return None, history
            u, force, trial, residual = candidate, c_force, c_trial, c_residual
            history.append(norm)
        if self._converged(history[-1], force, s, history):
            return (u, trial), history
        return None, history


# The names the solvers import.
State = _State
return_map = _return_map
Body = _Body
Newton = _Newton
positive_integer = _positive_integer
load_factors = _load_factors
curved_nodes = _curved_nodes
ROUNDING = _ROUNDING
EYE = _EYE
