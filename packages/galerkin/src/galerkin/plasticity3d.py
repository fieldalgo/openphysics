# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain J2 (von Mises) elastoplasticity of 3D solids on tetrahedra in SI units.

Isotropic linear elasticity, the von Mises yield function with linear isotropic and linear
(Prager) kinematic hardening and associative flow:

    f = |dev(sigma) - alpha| - sqrt(2/3) (sigma_y + H_iso ep),
    d eps_p = dgamma n,  d alpha = (2/3) H_kin dgamma n,  d ep = sqrt(2/3) dgamma.

Each integration point is updated by the backward Euler radial return, closed form for linear
hardening, and the global system is solved at every load factor by Newton's method with the
consistent (algorithmic) tangent. Linear tetrahedra (``Mesh3D``) take one point; straight-sided
ten-node tetrahedra (``QuadraticMesh3D``) take the positive four-point degree-two rule with a
state per point. With curved_faces, the edge midpoints of tagged faces move onto spheres and those
elements use the isoparametric (curved) map, a three-dimensional counterpart of the curved-edge
triangles of galerkin's two-dimensional P2 solvers. See docs/packages/galerkin/plasticity3d.md.
"""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import _elasticity3d, _tetra_materials
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import tet10_basis
from .buckling3d import RULE14
from .core.checks import refuse_live
from .core.quadrature import triangle_symmetric_rule
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

__all__ = ["J2Plasticity3DResult", "PlasticityConvergenceError", "solve_j2_plasticity_3d"]

_GAUSS2 = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)
_, _D2 = tet10_basis(_GAUSS2)
_N14, _D14 = tet10_basis(RULE14[0])
_BODY_WEIGHTS = np.repeat([-1 / 20, 1 / 5], [4, 6])
_CHUNK = 512
_ARMIJO = 1e-4
_SMALLEST_STEP = 2.0 ** -8
_ROUNDING = 16 * np.finfo(float).eps
#: consecutive halvings of a load increment before PlasticityConvergenceError
STEP_CUT_LIMIT = 8
_EYE = np.eye(3)
_SYM = 0.5 * (np.einsum("ik,jl->ijkl", _EYE, _EYE) + np.einsum("il,jk->ijkl", _EYE, _EYE))
_ONE = np.einsum("ij,kl->ijkl", _EYE, _EYE)
_DEV = _SYM - _ONE / 3
_ROOT_2_3 = np.sqrt(2 / 3)


class PlasticityConvergenceError(RuntimeError):
    """A load increment that Newton's method, the line search and halving could not converge.

    load_factor is the last converged load factor (0 before the first), displacement its (N, 3)
    displacement in m, and residual_history the free-residual norms (N) of the failed attempt.
    """

    def __init__(self, message, *, load_factor, displacement, residual_history):
        super().__init__(message)
        self.load_factor = load_factor
        self.displacement = displacement
        self.residual_history = residual_history


@dataclass(frozen=True, eq=False)
class J2Plasticity3DResult(ResultSurface):
    """State at the last load factor and the converged history of every load factor.

    Per-element fields are (T, ...) arrays: constant on linear tetrahedra, the means of the four
    integration points on ten-node tetrahedra. strain is the total small strain, plastic_strain
    and back_stress the plastic state, equivalent_plastic_strain the accumulated
    sqrt(2/3) |d eps_p|, von_mises_stress sqrt(3/2) |dev(sigma)| (of the mean stress); on curved
    elements the means are |det J|-weighted. geometry_nodes (N, 3) are the node coordinates used. Force
    arrays are (N, 3) in N: applied_force is the given load at load factor 1, residual_force is
    internal minus applied force at the last factor, reaction_force the support force on the
    prescribed components. History arrays have one entry per converged load factor, halved
    increments included; residual_history holds one tuple of free-residual norms (N) per factor.
    """

    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    plastic_strain: np.ndarray
    back_stress: np.ndarray
    equivalent_plastic_strain: np.ndarray
    von_mises_stress: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    residual_force: np.ndarray
    load_factor: np.ndarray
    displacement_history: np.ndarray
    equivalent_plastic_strain_history: np.ndarray
    reaction_force_history: np.ndarray
    residual_history: tuple
    geometry_nodes: np.ndarray

    BASIS = "3d"
    UNITS = MappingProxyType({
        "displacement": "m", "strain": "1", "stress": "Pa", "plastic_strain": "1", "back_stress": "Pa",
        "equivalent_plastic_strain": "1", "von_mises_stress": "Pa", "applied_force": "N", "reaction_force": "N",
        "residual_force": "N", "load_factor": "1", "displacement_history": "m",
        "equivalent_plastic_strain_history": "1", "reaction_force_history": "N", "residual_history": "N",
        "geometry_nodes": "m"})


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
        force, trial, _ = body.internal(u, state)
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
                c_force, c_trial, _ = body.internal(candidate, state)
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


def solve_j2_plasticity_3d(mesh, *, youngs_modulus, poisson_ratio, yield_stress, isotropic_hardening_modulus=None,
                           kinematic_hardening_modulus=None, prescribed_displacement, load_factors,
                           body_force_density=None, traction=None, curved_faces=None, relative_tolerance=1e-10,
                           iteration_limit=25):
    """Quasistatic small-strain J2 plasticity along a load-factor path, in metres and SI units.

    mesh is a Mesh3D (linear tetrahedra) or a straight-sided QuadraticMesh3D. E (Pa) and the
    Poisson ratio give the elasticity; yield_stress (Pa, > 0) and the isotropic and kinematic
    hardening moduli (Pa, >= 0; None is 0, and both 0 is perfect plasticity) give the von Mises surface and its
    linear hardening; each is a scalar or a mapping from region names. The loads are the
    prescribed displacement {(node, component): m}, body_force_density (N/m^3, a vector or a
    callable field(points (Q, 3)) -> (Q, 3)) and traction (exterior face tag to a vector or a
    callable field(points, outward_normals) in Pa), each multiplied by the load factor.

    load_factors is the path after the stress-free state at factor 0, in order; it may rise,
    fall and change sign (loading, unloading, reversed loading). At each factor the integration
    points are updated by the radial return from the previous converged factor and the free
    displacements by Newton's method with the consistent tangent: an iterate is converged when
    its free-residual norm is at most relative_tolerance times the larger of the norms of the
    internal and the applied force, at most 16 eps times the largest of that scale, the first
    residual and the norm of the elastic force of the total strain (the rounding of a stress-free
    plastic state; at most the larger of that norm and the norm of the elastic force 2G |eps_p| of
    the plastic strain at the converged start of the increment, so that a diverging iterate does not
    raise its own floor), or once 1e-9 below the first residual and no longer halving. An update takes the
    first fraction 1, 1/2, ..., 1/256 that lowers the free-residual norm by 1e-4 times the
    fraction. An increment that fails, or does not converge in iteration_limit updates, is
    halved, at most 8 times in a row (STEP_CUT_LIMIT); then PlasticityConvergenceError is raised.
    curved_faces maps exterior face tags of a QuadraticMesh3D to spheres (center (3,), radius) in
    metres; the vertices of those faces must lie on their sphere (to 1e-8 of the radius), and the
    midpoints of their edges move onto it. Elements touching them use the isoparametric map: per
    integration point Jacobians in the volume, the six-node surface map for tractions, and
    |det J|-weighted element means. A map that folds an element is refused (ValueError). The
    result's geometry_nodes are the node coordinates used (mesh.nodes when nothing is curved).
    Each disconnected part must have its six rigid modes held. JAX and PyTorch values are
    refused (TypeError).
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("yield_stress", yield_stress), ("isotropic_hardening_modulus", isotropic_hardening_modulus),
                        ("kinematic_hardening_modulus", kinematic_hardening_modulus),
                        ("prescribed_displacement", prescribed_displacement), ("load_factors", load_factors),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("curved_faces", curved_faces),
                        ("relative_tolerance", relative_tolerance), ("iteration_limit", iteration_limit)):
        refuse_text(name, value)
        if not callable(value):
            refuse_live(value, name)
    body = _Body(mesh, youngs_modulus, poisson_ratio, yield_stress,
                 0.0 if isotropic_hardening_modulus is None else isotropic_hardening_modulus,
                 0.0 if kinematic_hardening_modulus is None else kinematic_hardening_modulus,
                 body_force_density, traction, curved_faces)
    fixed_map = _elasticity3d.constrained_dofs(mesh, prescribed_displacement)
    fixed = np.array(sorted(fixed_map), dtype=int)
    values = np.array([fixed_map[d] for d in fixed], dtype=float)
    targets = _load_factors(load_factors)
    rtol = relative_tolerance
    if isinstance(rtol, (bool, np.bool_)) or not isinstance(rtol, (int, float, np.integer, np.floating)) \
            or not np.isfinite(rtol) or rtol <= 0:
        raise ValueError("relative_tolerance must be a positive finite number")
    newton = _Newton(body, fixed, values, float(rtol), _positive_integer(iteration_limit, "iteration_limit", minimum=1))
    u = np.zeros(body.size)
    state = body.initial_state()
    s_done = 0.0
    factors, displacements, plastic, reactions, residuals = [], [], [], [], []
    for target in targets:
        cuts = 0
        while s_done != target:
            s = target if cuts == 0 else s_done + (target - s_done) / 2 ** cuts
            new, history = newton.step(u, state, s_done, s)
            if new is None:
                cuts += 1
                if cuts > STEP_CUT_LIMIT:
                    raise PlasticityConvergenceError(
                        f"no convergence from load factor {s_done:.6g} towards {target:.6g}",
                        load_factor=s_done, displacement=u.reshape(-1, 3).copy(), residual_history=tuple(history))
                continue
            (u, state), s_done, cuts = new, s, 0
            force, _, _ = body.internal(u, state)
            reaction = np.zeros(body.size)
            reaction[fixed] = (force - s * body.applied)[fixed]
            factors.append(s)
            displacements.append(u.reshape(-1, 3).copy())
            plastic.append(body.mean(state.equivalent))
            reactions.append(reaction.reshape(-1, 3))
            residuals.append(tuple(history))
    force, _, _ = body.internal(u, state)
    residual = force - s_done * body.applied
    reaction = np.zeros(body.size)
    reaction[fixed] = residual[fixed]
    fields = body.fields(u, state)
    stress = fields["stress"]
    deviator = stress - np.trace(stress, axis1=1, axis2=2)[:, None, None] / 3 * _EYE
    return J2Plasticity3DResult(
        displacement=u.reshape(-1, 3), strain=fields["strain"], stress=stress, plastic_strain=fields["plastic"],
        back_stress=fields["back"], equivalent_plastic_strain=fields["ep"],
        von_mises_stress=np.sqrt(1.5 * np.einsum("tij,tij->t", deviator, deviator)),
        applied_force=body.applied.reshape(-1, 3), reaction_force=reaction.reshape(-1, 3),
        residual_force=residual.reshape(-1, 3), load_factor=np.array(factors),
        displacement_history=np.array(displacements), equivalent_plastic_strain_history=np.array(plastic),
        reaction_force_history=np.array(reactions), residual_history=tuple(residuals),
        geometry_nodes=np.array(body.geometry, dtype=float))
