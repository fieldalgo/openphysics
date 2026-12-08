# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Derivatives of static 3D linear elasticity with respect to its materials and loads (JAX or PyTorch).

Internal: reached through ``elasticity3d.solve_elasticity_3d`` on a P1 ``Mesh3D`` without interfaces when
``youngs_modulus``, ``poisson_ratio``, ``body_force_density``, a ``traction`` value or a
``prescribed_displacement`` value is a JAX or PyTorch array. The ordinary NumPy solve on the numbers of those
inputs gives every number and every check (supports, rigid modes, the iterative or direct path). One more
solve then attaches the derivative: the P1 stiffness K(mu, lambda) (the block formula of
``_elasticity3d.stiffness_matrix``) and the load f(b, t) are assembled in the inputs' library on the fixed
mesh, and u = u0 + K^-1 (f - K u0) on the free components with the prescribed values live, solved by
``core.solve`` (SciPy's sparse LU, the adjoint for the derivative). u equals the ordinary displacement up to
rounding.
"""
from collections.abc import Mapping

import numpy as np

from ._elasticity3d import callable_traction_load
from .core import solve as core_solve
from .core.backend import is_live, lift, live_namespace, require_float64, scatter_add, to_numpy
from .core.sparse import CooMatrix
from .core.tets import tet_gradients

#: the inputs this path differentiates
LIVE_INPUTS = ("youngs_modulus", "poisson_ratio", "body_force_density", "traction", "prescribed_displacement")


def live_leaves(value):
    """The JAX or PyTorch arrays inside an input: itself, a mapping's values, a sequence's members."""
    if is_live(value):
        return [value]
    if isinstance(value, Mapping):
        return [leaf for v in value.values() for leaf in live_leaves(v)]
    if isinstance(value, (tuple, list)):
        return [leaf for v in value for leaf in live_leaves(v)]
    return []


def _numbers(value):
    """The input with each live leaf replaced by its NumPy numbers (a float for a scalar)."""
    if is_live(value):
        out = to_numpy(value)
        return float(out) if out.shape == () else out
    if isinstance(value, Mapping):
        return {k: _numbers(v) for k, v in value.items()}
    if isinstance(value, tuple):
        return tuple(_numbers(v) for v in value)
    if isinstance(value, list):
        return [_numbers(v) for v in value]
    return value


def _plain_callable(tag, field):
    """A traction callable that must return NumPy numbers: a live return would be converted silently."""
    def plain(points, normals):
        values = field(points, normals)
        if live_leaves(values):
            raise TypeError(f"traction[{tag!r}]: a traction callable returning JAX or PyTorch values carries no "
                            "derivative here; return NumPy numbers (constant traction vectors may be live)")
        return values
    return plain


def _per_tet(xp, mesh, value):
    """(T,) live or lifted values from a scalar or a region table."""
    if isinstance(value, Mapping):
        table = xp.stack([xp.reshape(lift(xp, value[name], xp.float64), ()) for name in mesh.region_names])
        return table[np.asarray(mesh.regions, dtype=int)]
    return xp.ones(mesh.num_tets, dtype=xp.float64) * xp.reshape(lift(xp, value, xp.float64), ())


def _vector(xp, value):
    """A 3-vector in the inputs' library from an array or a sequence that may mix live and NumPy entries."""
    if isinstance(value, (list, tuple)):
        return xp.stack([xp.reshape(lift(xp, v, xp.float64), ()) for v in value])
    return xp.reshape(lift(xp, value, xp.float64), (3,))


def solve_elasticity_3d_live(mesh, *, solve, youngs_modulus, poisson_ratio, prescribed_displacement,
                             body_force_density=None, traction=None):
    """``elasticity3d.solve_elasticity_3d`` with derivatives with respect to its live materials and loads.

    ``solve`` is the ordinary NumPy solve; it receives the numbers of every input and decides every check."""
    from .elasticity3d import Elasticity3DResult

    inputs = dict(youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                  prescribed_displacement=prescribed_displacement, body_force_density=body_force_density,
                  traction=traction)
    leaves = [leaf for value in inputs.values() for leaf in live_leaves(value)]
    xp = live_namespace(*leaves)                 # JAX and PyTorch together: TypeError
    require_float64(xp, "solve_elasticity_3d")
    for leaf in leaves:
        dtype = str(leaf.dtype).removeprefix("torch.")
        if dtype != "float64":
            raise TypeError(f"solve_elasticity_3d: live inputs must be real float64, got {dtype}")
    numbers = {name: _numbers(value) for name, value in inputs.items()}
    if traction:                                  # callables: their numbers only (a live return is refused)
        numbers["traction"] = {tag: _plain_callable(tag, value) if callable(value) else numbers["traction"][tag]
                               for tag, value in traction.items()}
    base = solve(mesh, **numbers)

    n, tets = mesh.num_nodes, mesh.tets
    gradients, volumes = tet_gradients(mesh)
    E = _per_tet(xp, mesh, youngs_modulus)
    nu = _per_tet(xp, mesh, poisson_ratio)
    shear = E / (2 * (1 + nu))
    lame = E * nu / ((1 + nu) * (1 - 2 * nu))
    direct = np.einsum("tai,tbj->taibj", gradients, gradients)
    swapped = direct.transpose(0, 1, 4, 3, 2)
    dot = np.einsum("tai,tbi->tab", gradients, gradients)
    rotation = swapped + dot[:, :, None, :, None] * np.eye(3)[None, :, None, :]
    V = lift(xp, volumes)
    blocks = ((lame * V)[:, None, None, None, None] * lift(xp, direct)
              + (shear * V)[:, None, None, None, None] * lift(xp, rotation))
    indices = (3 * tets[:, :, None] + np.arange(3)).reshape(-1, 12)
    K = CooMatrix(np.repeat(indices, 12, axis=1).ravel(), np.tile(indices, (1, 12)).ravel(),
                  xp.reshape(blocks, (-1,)), (3 * n, 3 * n))

    force = xp.zeros((n, 3), dtype=xp.float64)
    if body_force_density is not None:
        body = _vector(xp, body_force_density)
        per_node = xp.reshape((V / 4.0)[:, None, None] * body[None, None, :] * xp.ones((1, 4, 1), dtype=xp.float64),
                              (-1, 3))
        force = scatter_add(xp, n, tets.ravel(), per_node, base=force)
    for tag, value in (traction or {}).items():
        faces = mesh.tagged_faces[tag]
        if callable(value):                       # a NumPy load: constant with respect to the live inputs
            load = callable_traction_load(mesh.nodes, tets, faces, numbers["traction"][tag], quadratic=False)
            force = force + lift(xp, load)
            continue
        p = mesh.nodes[faces]
        area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2
        t = _vector(xp, value)
        per_node = xp.reshape(lift(xp, np.repeat(area / 3.0, 3))[:, None] * t[None, :], (-1, 3))
        force = scatter_add(xp, n, faces.ravel(), per_node, base=force)
    f = xp.reshape(force, (-1,))

    u0_numbers = np.asarray(base.displacement, dtype=float).ravel()
    u0 = lift(xp, u0_numbers)
    fixed = {(3 * int(node) + int(component),): lift(xp, value, xp.float64) - float(u0_numbers[3 * int(node) + int(component)])
             for (node, component), value in prescribed_displacement.items()}
    delta = core_solve.solve_dirichlet([K], f - K.matvec(u0), fixed)
    u = u0 + delta
    displacement = xp.reshape(u, (n, 3))

    G = lift(xp, gradients)
    differences = displacement[tets[:, 1:]] - displacement[tets[:, :1]]
    gradient = xp.sum(differences[:, :, :, None] * G[:, 1:, None, :], axis=1)          # (T, 3, 3): u_i,j
    strain = (gradient + xp.permute_dims(gradient, (0, 2, 1))) / 2
    trace = strain[:, 0, 0] + strain[:, 1, 1] + strain[:, 2, 2]
    identity = lift(xp, np.eye(3))
    stress = 2 * shear[:, None, None] * strain + (lame * trace)[:, None, None] * identity
    residual = xp.reshape(K.matvec(u) - f, (n, 3))
    supports = np.array(sorted(3 * int(node) + int(component) for node, component in prescribed_displacement),
                        dtype=int)
    reaction = xp.reshape(scatter_add(xp, 3 * n, supports, xp.reshape(residual, (-1,))[supports]), (n, 3))
    return Elasticity3DResult(displacement, strain, stress, force, reaction, residual, None)
