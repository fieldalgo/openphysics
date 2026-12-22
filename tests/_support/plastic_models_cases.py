# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, supports and checks shared by the Chaboche and Drucker-Prager tests."""
import numpy as np

import test_plasticity3d as sphere
from galerkin._plasticity3d_common import Newton
from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D

CURVED = {"inner": ((0, 0, 0), sphere.A_IN), "outer": ((0, 0, 0), sphere.B_OUT)}


def block(order=1, cells=1):
    mesh = box_mesh(1, 1, 1, cells, cells, cells)
    return mesh if order == 1 else QuadraticMesh3D(mesh)


def rollers(mesh, end=None, *, axis=0):
    """The faces x = 0, y = 0, z = 0 held along their normals and, with end, the face opposite axis moved."""
    held = {(int(n), c): 0. for c, tag in enumerate(("x0", "y0", "z0")) for n in mesh.boundary[tag]}
    if end is not None:
        held |= {(int(n), axis): end for n in mesh.boundary[("x1", "y1", "z1")[axis]]}
    return held


def homogeneous(mesh, gradient):
    """Every node on the displacement gradient @ x."""
    u = mesh.nodes @ np.asarray(gradient).T
    return {(n, c): float(u[n, c]) for n in range(len(mesh.nodes)) for c in range(3)}


def relative(a, b, scale=None):
    scale = np.max(np.abs(b)) if scale is None else scale
    return np.max(np.abs(np.asarray(a) - b))/scale


def material_tangent_error(body, state, strain, step):
    """Largest difference of the update's tangent and central differences, over the bulk modulus."""
    part = slice(0, 1)
    tangent = body.update(strain[None, None], state, part, tangent=True)[2][0, 0]
    numeric = np.zeros((3, 3, 3, 3))
    for k in range(3):
        for l in range(3):
            d = np.zeros((3, 3))
            d[k, l] += step/2
            d[l, k] += step/2
            up, down = (body.update((strain + s*d)[None, None], state, part, tangent=False)[0][0, 0] for s in (1, -1))
            numeric[:, :, k, l] = (up - down)/(2*step)
    return np.max(np.abs(tangent - numeric))/body.bulk[0]


def assembled_tangent_error(body, u, state, rng, step):
    """Tangent times random directions against central differences of the internal force."""
    tangent = body.internal(u, state, tangent=True)[3]
    worst = 0.
    for _ in range(3):
        d = rng.standard_normal(body.size)
        d /= np.max(np.abs(d))
        numeric = (body.internal(u + step*d, state)[0] - body.internal(u - step*d, state)[0])/(2*step)
        worst = max(worst, relative(tangent @ d, numeric))
    return worst, abs(tangent - tangent.T).max()/abs(tangent).max()


def newton_orders(histories, scale):
    """Order estimates of all residual triples in (1e-12, 1e-1] of the force scale."""
    orders = []
    for history in histories:
        e = np.array(history)/scale
        for a, b, c in zip(e, e[1:], e[2:]):
            if 1e-12 < c < b < a <= 1e-1:
                orders.append(np.log(c/b)/np.log(b/a))
    return np.array(orders)


def quadratic_constants(histories, scale):
    """e_(k+1) / e_k^2 of the residual pairs with e_k <= 1e-1 and e_(k+1) > 1e-12 of the force scale."""
    pairs = [(a, b) for history in histories for a, b in zip(np.array(history)/scale, np.array(history)[1:]/scale)]
    return np.array([b/a**2 for a, b in pairs if a <= 1e-1 and b > 1e-12])


def follow(body, mesh, displacements, state=None):
    """States after each prescribed displacement of every node, through the shared Newton step."""
    state, u, out = body.initial_state() if state is None else state, np.zeros(body.size), []
    everything = np.arange(body.size)
    for target in displacements:
        # The whole increment is the prescribed value; the load factor runs from 0 to 1 within it.
        new, _ = Newton(body, everything, target - u, 1e-12, 5).step(u, state, 0., 1.)
        u, state = new
        out.append((u, state))
    return out


def radial_means(mesh, displacement):
    return np.array(sphere.radial_means(mesh, displacement))
