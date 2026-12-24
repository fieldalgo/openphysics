# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Surface radiation to the surroundings on tetrahedral heat meshes (package-private).

The 3D counterpart of ``galerkin._radiation``: exterior triangles of a tagged face lose
q = emissivity * sigma * (T**4 - T_ambient**4) (absolute K, no view factors). ``radiation`` maps
``mesh.tagged_faces`` tags to constant (emissivity, ambient_temperature) pairs, as 3D convection
takes constants. The radiated rate and its exact tangent are integrated with Radon's seven-point
triangle rule, exact for the degree-5 integrands of a linear face temperature.
``solve_steady_radiating`` is the Newton solve of ``galerkin.thermal3d.solve_steady_heat_3d`` and
``integrate_radiating`` the backward-Euler histories of ``galerkin.transient_heat3d.solve_transient_heat_3d``
when an emissivity is positive; internal, consistent SI units.
"""
from collections.abc import Mapping

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from ._radiation import SIGMA, newton
from ._heat_balance import balance_accepted
from ._tetra_materials import refuse_live_3d
from ._thermal3d import boundary_system, fully_prescribed_tag
from .core.checks import finite_scalar
from .core.solve import spd_factor
from .core.tets import tet_gradients

__all__ = ["SurfaceRadiation3D", "surface_radiation_3d", "solve_steady_radiating", "integrate_radiating",
           "bound_radiation", "timed_radiation"]

_R15 = np.sqrt(15.0)
_A1, _B1 = (6 - _R15) / 21, (9 + 2 * _R15) / 21
_A2, _B2 = (6 + _R15) / 21, (9 - 2 * _R15) / 21
#: Radon's 7-point rule (degree 5): barycentric points (7, 3) and weights summing to 1.
RULE_POINTS = np.array([[1 / 3, 1 / 3, 1 / 3],
                        [_A1, _A1, _B1], [_A1, _B1, _A1], [_B1, _A1, _A1],
                        [_A2, _A2, _B2], [_A2, _B2, _A2], [_B2, _A2, _A2]])
RULE_WEIGHTS = np.array([9 / 40, *[(155 - _R15) / 1200] * 3, *[(155 + _R15) / 1200] * 3])


class SurfaceRadiation3D:
    """Radiating triangles: (F,3) nodes, (F,) areas, emissivity and ambient temperature per face.

    The interface of ``galerkin._radiation.SurfaceRadiation`` (outward, magnitude, tangent,
    linearized, nodes, active, emissivity), so that ``galerkin._radiation.newton`` drives it.
    """

    def __init__(self, n, faces, area, emissivity, ambient):
        self.n, self.faces = n, np.asarray(faces, dtype=int)
        self.weights = area[:, None] * RULE_WEIGHTS[None, :]          # (F, 7)
        self.emissivity = np.repeat(emissivity[:, None], len(RULE_WEIGHTS), axis=1)
        self.ambient = np.repeat(ambient[:, None], len(RULE_WEIGHTS), axis=1)
        self.nodes = np.unique(self.faces)
        self.active = bool(np.any(emissivity > 0))
        self._rows = np.repeat(self.faces, 3, axis=1).ravel()
        self._cols = np.tile(self.faces, (1, 3)).ravel()

    def _at_points(self, T):
        return np.asarray(T)[self.faces] @ RULE_POINTS.T                 # (F, 7)

    def _vector(self, density):
        local = np.einsum("fq,qa,fq->fa", self.weights, RULE_POINTS, density)
        return np.bincount(self.faces.ravel(), local.ravel(), minlength=self.n)

    def _matrix(self, density):
        local = np.einsum("fq,qa,qb,fq->fab", self.weights, RULE_POINTS, RULE_POINTS, density)
        return sp.coo_matrix((local.ravel(), (self._rows, self._cols)), shape=(self.n, self.n)).tocsr()

    def outward(self, T):
        return self._vector(self.emissivity * SIGMA * (self._at_points(T) ** 4 - self.ambient ** 4))

    def magnitude(self, T):
        return self._vector(self.emissivity * SIGMA * (self._at_points(T) ** 4 + self.ambient ** 4))

    def tangent(self, T):
        return self._matrix(4 * self.emissivity * SIGMA * self._at_points(T) ** 3)

    def linearized(self):
        h = 4 * self.emissivity * SIGMA * self.ambient ** 3
        return self._matrix(h), self._vector(h * self.ambient)

    def net_magnitude(self, T):
        """The face vector of emissivity sigma |T^4 - T_amb^4|: the size of the net rate as it drives a step."""
        return self._vector(self.emissivity * SIGMA * np.abs(self._at_points(T) ** 4 - self.ambient ** 4))

    def bounding_tangent(self, temperature):
        """The consistent face matrix of 4 emissivity sigma temperature^3, one temperature (K) for every face: with
        the largest temperature it bounds ``tangent`` from above."""
        return self._matrix(4 * self.emissivity * SIGMA * float(temperature) ** 3 * np.ones_like(self.ambient))


def surface_radiation_3d(mesh, exterior_faces, prescribed, radiation):
    """The validated ``SurfaceRadiation3D`` of ``radiation``, or None.

    Faces are validated as the convection faces are (nonempty exterior tag, no duplicate
    triangle within ``radiation``, not every triangle fully prescribed); values are finite
    real NumPy scalars with 0 <= emissivity <= 1 and ambient_temperature > 0 K.
    """
    if radiation is None:
        return None
    if not isinstance(radiation, Mapping):
        raise ValueError("radiation must map exterior face tags to (emissivity, ambient_temperature) pairs")
    exterior = {tuple(face) for face in np.sort(exterior_faces, axis=1)}
    used = set()
    faces_all, area_all, eps_all, ambient_all = [], [], [], []
    for tag, value in radiation.items():
        label = f"radiation on {tag!r}"
        if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
            raise ValueError(f"{label} needs a nonempty exterior face tag")
        faces = np.asarray(mesh.tagged_faces[tag])
        effective = False
        for face in np.sort(faces, axis=1):
            key = tuple(int(i) for i in face)
            if key not in exterior:
                raise ValueError(f"{label} includes a non-exterior face")
            if key in used:
                raise ValueError(f"{label} includes a duplicate face")
            effective = effective or not all(node in prescribed for node in key)
            used.add(key)
        if not effective:
            raise ValueError(fully_prescribed_tag(label))
        refuse_live_3d(value, label)
        if isinstance(value, (str, bytes, Mapping)) or not isinstance(value, (tuple, list)) or len(value) != 2:
            raise ValueError(f"{label} must be an (emissivity, ambient_temperature) pair")
        if callable(value[0]):
            raise ValueError(f"{label} emissivity must be a constant")
        if callable(value[1]):
            raise ValueError(f"{label} ambient temperature: a callback(time) is taken by solve_transient_heat_3d "
                             "only; a steady solve takes a constant")
        emissivity = finite_scalar(value[0], f"{label} emissivity")
        ambient = finite_scalar(value[1], f"{label} ambient temperature")
        if not 0 <= emissivity <= 1:
            raise ValueError(f"{label} emissivity must lie in [0, 1]")
        if ambient <= 0:
            raise ValueError(f"{label} ambient temperature must be an absolute temperature > 0 K")
        points = mesh.nodes[faces]
        area = 0.5 * np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
        if not np.all(np.isfinite(area) & (area > 0)):
            raise ValueError(f"{label} requires finite, positive face areas")
        faces_all.append(faces)
        area_all.append(area)
        eps_all.append(np.full(len(faces), emissivity))
        ambient_all.append(np.full(len(faces), ambient))
    if not faces_all:
        return None
    return SurfaceRadiation3D(mesh.num_nodes, np.concatenate(faces_all), np.concatenate(area_all),
                              np.concatenate(eps_all), np.concatenate(ambient_all))


def solve_steady_radiating(mesh, radiating, *, stiffness, k, load, prescribed, samples, labels, offsets,
                           anchored, balance_tolerance, residual_tolerance, own_faces=True):
    """The steady radiating solve on one reference temperature per connected component.

    Returns (temperature, heat_flux, reaction, residual, outward, convective, radiative,
    balance_error, fixed, newton_residuals). A component without prescribed temperature or
    positive convection is anchored at the ambient of its first radiating face. Direct sparse
    solves; Newton from the solution linearized at the ambient temperature. ``own_faces``: whether every
    face term acts on its own face alone, so that the tangents are symmetric positive definite and are
    factored with a symmetric ordering without pivoting (``core.solve.spd_factor``); the radiation
    exchanged in an enclosure couples the faces and is not symmetric.
    """
    n = mesh.num_nodes
    offsets, anchored = offsets.copy(), anchored.copy()
    for face, eps, ambient in zip(radiating.faces, radiating.emissivity[:, 0], radiating.ambient[:, 0]):
        component = labels[face[0]]
        if eps > 0 and not anchored[component]:
            offsets[component], anchored[component] = ambient, True
    if not anchored.all():
        raise ValueError("each connected component of the mesh needs a Dirichlet node, positive convection or "
                         f"positive radiation; components {np.flatnonzero(~anchored).tolist()} have none")
    robin, outward, ambient = boundary_system(samples, labels, offsets)
    node_offsets = offsets[labels]
    system = (stiffness + robin).tocsr()
    rhs = load - outward + ambient
    if not (np.all(np.isfinite(system.data)) and np.all(np.isfinite(rhs))):
        raise ValueError("assembled heat system exceeds floating-point range")
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)
    start = np.zeros(n)
    start[fixed] = [prescribed[node] - node_offsets[node] for node in fixed]

    def solve_free(matrix, right):
        out = np.zeros(n)
        if len(free):
            block = matrix[free][:, free].tocsc()
            out[free] = (spd_factor(splu, block) if own_faces else splu(block)).solve(right[free])
        return out

    linear_matrix, linear_load = radiating.linearized()
    first_rhs = rhs + linear_load - linear_matrix @ node_offsets - (system + linear_matrix) @ start
    try:
        increment = start + solve_free((system + linear_matrix).tocsr(), first_rhs)
    except (RuntimeError, ValueError) as exc:
        raise ValueError("singular or ill-conditioned constrained heat system") from exc

    def residual_of(u):
        return system @ u - rhs + radiating.outward(u + node_offsets)

    def scale_of(u):
        return max(float(np.max(abs(system) @ np.abs(u) + np.abs(rhs) + radiating.magnitude(u + node_offsets))),
                   np.finfo(float).tiny)

    def solve_increment(tangent, residual):
        return solve_free((system + tangent).tocsr(), -residual)

    # natural convection (galerkin._natural_convection3d) brings its own call of the shared Newton loop
    step = getattr(radiating, "newton", None)
    if step is not None:
        increment, history = step(node_offsets, increment, fixed, free, residual_of, solve_increment, scale_of)
    else:
        increment, history = newton(radiating, node_offsets, increment, fixed, free, residual_of, solve_increment,
                                    scale_of)
    temperature = increment + node_offsets
    temperature[fixed] = [prescribed[node] for node in fixed]
    radiative = radiating.outward(temperature)
    residual = system @ increment - rhs + radiative
    if not (np.all(np.isfinite(temperature)) and np.all(np.isfinite(residual))):
        raise ValueError("nonfinite heat solution or residual")
    scale = scale_of(increment)
    if len(free) and np.linalg.norm(residual[free], np.inf) > residual_tolerance * scale:
        raise ValueError("heat solve failed the normalized free residual tolerance")
    reaction = np.zeros(n)
    reaction[fixed] = residual[fixed]
    convective = robin @ increment - ambient
    rates = (load, reaction, -outward, -convective, -radiative)
    balance_scale = max(sum(float(np.abs(rate).sum()) for rate in rates)
                        + float(radiating.magnitude(temperature).sum()), np.finfo(float).tiny)
    imbalance = sum(float(rate.sum()) for rate in rates)
    balance_error = abs(imbalance) / balance_scale
    # the solve's tolerance of the throughput plus the rounding floor of the sum (galerkin._heat_balance)
    nodal_scale = abs(system) @ np.abs(increment) + np.abs(rhs) + radiating.magnitude(temperature)
    if not np.isfinite(balance_error) or not balance_accepted(imbalance, balance_scale, float(nodal_scale.sum()),
                                                                balance_tolerance):
        raise ValueError("heat solve failed the normalized heat balance tolerance")
    gradients, _ = tet_gradients(mesh)
    local = increment[mesh.tets] + (node_offsets[mesh.tets] - node_offsets[mesh.tets[:, :1]])
    flux = -k[:, None] * np.einsum("tnd,tn->td", gradients, local)
    return temperature, flux, reaction, residual, outward, convective, radiative, balance_error, fixed, tuple(history)


def bound_radiation(radiation, now):
    """``radiation`` with every callback(time) ambient temperature evaluated at ``now`` (seconds).

    A callable ambient must take exactly one required positional parameter, the time, and return a
    finite real scalar; the result is then validated by ``surface_radiation_3d`` (> 0 K).
    """
    import inspect
    out = {}
    for tag, value in radiation.items():
        if isinstance(value, (tuple, list)) and len(value) == 2 and callable(value[1]):
            try:
                parameters = inspect.signature(value[1]).parameters.values()
            except (TypeError, ValueError):
                raise ValueError(f"radiation on {tag!r} ambient temperature callback has no introspectable "
                                 "signature; it must be callback(time) -> scalar") from None
            required = [q for q in parameters if q.kind in (q.POSITIONAL_ONLY, q.POSITIONAL_OR_KEYWORD)
                        and q.default is q.empty]
            if len(required) != 1 or any(q.kind is q.VAR_POSITIONAL for q in parameters):
                raise ValueError(f"radiation on {tag!r} ambient temperature callback must be callback(time) -> scalar")
            sampled = value[1](now)
            refuse_live_3d(sampled, f"radiation on {tag!r} ambient temperature")
            out[tag] = (value[0], finite_scalar(sampled, f"radiation on {tag!r} ambient temperature at t = {now!r} s"))
        else:
            out[tag] = value
    return out


def timed_radiation(radiation):
    """Whether any ambient temperature of ``radiation`` is a callback(time)."""
    return isinstance(radiation, Mapping) and any(
        isinstance(v, (tuple, list)) and len(v) == 2 and callable(v[1]) for v in radiation.values())


def integrate_radiating(mesh, *, times, steps, initial, prescribed, conduction, capacity_mass, samples,
                        radiating, source, radiating_at=None):
    """Backward-Euler histories of a radiating tetrahedral solve, Newton at every interval.

    The fields of ``galerkin._thermal3d.solve_transient_fields`` plus ``outward_radiative_heat_rate``
    and ``newton_residuals``. The increment u = T - T_ref takes one reference per connected
    component (its first node's initial temperature); each interval solves
    M (u - u_prev)/dt + K u + H u - f + G - B + R(u + T_ref) = 0 on the free nodes by
    ``galerkin._radiation.newton`` from u_prev, with the conduction applied to the field centered
    on the component's first node (K annihilates constants). A callable source is evaluated at
    each interval's midpoint, as in the linear solve. Then the 1e-10 free-residual and per-component
    balance checks of the 2D radiating solve apply. ``radiating_at(t)``, when given, rebuilds the
    radiating faces with the ambient temperature at the end of each interval (t_{n+1}).
    """
    from ._thermal3d import source_load        # package-private: the linear solve's source load
    n = mesh.num_nodes
    pairs = mesh.tets[:, [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]]].reshape(-1, 2)
    graph = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    count, labels = connected_components(graph, directed=False)
    _, first = np.unique(labels, return_index=True)
    offsets = initial[first]
    reference = offsets[labels]
    robin, outward, ambient = boundary_system(samples, labels, offsets)
    mass = capacity_mass.tocsr()
    fixed = np.array(sorted(prescribed), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)
    abs_mass, abs_conduction, abs_robin = abs(mass), abs(conduction), abs(robin)

    def centered(u):
        return u - u[first][labels]

    dynamic = callable(source)
    load = None if dynamic else source_load(mesh, source)
    temperature = np.empty((len(times), n))
    temperature[0] = initial
    stored = np.empty(len(times))
    stored[0] = (mass @ initial).sum()
    names = ("generated_heat_rate", "outward_prescribed_heat_rate", "outward_convective_heat_rate",
             "reaction_heat_rate", "heat_storage_rate", "residual_heat_rate", "outward_radiative_heat_rate")
    histories = {name: np.empty((len(steps), n)) for name in names}
    newton_history = []
    previous = initial - reference
    for i, dt in enumerate(steps):
        if radiating_at is not None:
            radiating = radiating_at(float(times[i + 1]))
        if dynamic:
            load = source_load(mesh, source(float(times[i] + dt / 2)))
        forcing = load - outward + ambient
        if not np.all(np.isfinite(forcing)):
            raise ValueError(f"nonfinite heat load on interval {i}")
        system = (mass / dt + conduction + robin).tocsr()

        def residual_of(u, previous=previous, forcing=forcing, dt=dt):
            return (mass @ ((u - previous) / dt) + conduction @ centered(u) + robin @ u - forcing
                    + radiating.outward(u + reference))

        def scale_of(u, previous=previous, forcing=forcing, dt=dt):
            return max(float(np.max(abs_mass @ np.abs((u - previous) / dt) + abs_conduction @ np.abs(centered(u))
                                    + abs_robin @ np.abs(u) + np.abs(forcing)
                                    + radiating.magnitude(u + reference))), np.finfo(float).tiny)

        def solve_increment(tangent, residual, system=system):
            correction = np.zeros(n)
            if len(free):
                # symmetric positive definite: a symmetric ordering, no pivoting
                correction[free] = spd_factor(splu, (system + tangent)[free][:, free].tocsc()).solve(-residual[free])
            return correction

        current, history = newton(radiating, reference, previous.copy(), fixed, free, residual_of,
                                  solve_increment, scale_of)
        storage = mass @ (current - previous) / dt
        convective = robin @ current - ambient
        radiative = radiating.outward(current + reference)
        residual = storage + conduction @ centered(current) + robin @ current - forcing + radiative
        absolute = current + reference
        absolute[fixed] = initial[fixed]
        if not all(np.all(np.isfinite(a)) for a in (absolute, residual, convective, radiative)):
            raise ValueError(f"nonfinite transient heat solution on interval {i}")
        # The nodal scale of the linear 3D solve (galerkin._thermal3d._integrate): |M| |du| / dt +
        # |K + H| |du| + |its right-hand side|, du the interval's increment, plus the radiated magnitude.
        delta = current - previous
        linear_rhs = forcing - conduction @ centered(previous) - robin @ previous
        nodal_scale = (abs_mass @ np.abs(delta) / dt + (abs_conduction + abs_robin) @ np.abs(delta)
                       + np.abs(linear_rhs) + radiating.magnitude(current + reference))
        if len(free) and np.max(np.abs(residual[free])) > 1e-10 * max(float(np.max(nodal_scale)),
                                                                        np.finfo(float).tiny):
            raise ValueError(f"transient heat solve failed the free residual tolerance on interval {i}")
        reaction = np.zeros(n)
        reaction[fixed] = residual[fixed]
        # The rounding floor of the balance sums scales with the products the residual forms: the conduction
        # multiplies the centered temperature, not the interval's increment (galerkin._heat_balance).
        balance_scale = (abs_mass @ np.abs(delta) / dt + abs_conduction @ np.abs(centered(current))
                         + abs_robin @ np.abs(current) + np.abs(forcing) + radiating.magnitude(current + reference))
        rates = (load, reaction, -outward, -convective, -radiative, -storage)
        magnitude = radiating.magnitude(absolute)
        for component in range(count):
            nodes = labels == component
            imbalance = sum(float(r[nodes].sum()) for r in rates)
            throughput = sum(float(np.abs(r[nodes]).sum()) for r in rates) + float(magnitude[nodes].sum())
            # 1e-10 of the throughput plus the rounding floor of the sum (galerkin._heat_balance)
            if not balance_accepted(imbalance, throughput, float(balance_scale[nodes].sum())):
                raise ValueError(f"transient heat solve failed the heat balance tolerance on interval {i}")
        temperature[i + 1] = absolute
        stored[i + 1] = stored[i] + dt * storage.sum()
        for name, values in zip(names, (load, outward, convective, reaction, storage, residual, radiative)):
            histories[name][i] = values
        newton_history.append(tuple(history))
        previous = current
    for values in (times, temperature, stored, *histories.values()):
        values.setflags(write=False)
    return dict(time=times, temperature=temperature, stored_heat=stored, **histories,
                newton_residuals=tuple(newton_history))
