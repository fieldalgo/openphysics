# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and helpers of the 2D reacting-species verification (registration and amendments 1-2)."""
import numpy as np

from galerkin import species_transport as st
from galerkin.mesh import rectangle_mesh

# 6-point degree-4 rule on the reference triangle (Strang and Fix), for L2 and H1 errors against closed forms
_X = np.array([[0.091576213509771, 0.091576213509771], [0.816847572980459, 0.091576213509771],
               [0.091576213509771, 0.816847572980459], [0.445948490915965, 0.445948490915965],
               [0.108103018168070, 0.445948490915965], [0.445948490915965, 0.108103018168070]])
_W = np.array([0.109951743655322] * 3 + [0.223381589678011] * 3)


def _quadrature(mesh):
    p = mesh.nodes[mesh.triangles]
    lam = np.column_stack([1 - _X.sum(1), _X[:, 0], _X[:, 1]])
    points = np.einsum("qa,tai->tqi", lam, p)
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    return lam, points, area


def l2_error(mesh, nodal, exact):
    """``||c_h - c|| / ||c||`` with the degree-4 rule on every triangle."""
    lam, points, area = _quadrature(mesh)
    fh = np.einsum("qa,ta->tq", lam, np.asarray(nodal)[mesh.triangles])
    fe = exact(points)
    return float(np.sqrt(np.einsum("t,q,tq->", area, _W, (fh - fe) ** 2) / np.einsum("t,q,tq->", area, _W, fe ** 2)))


def h1_error(mesh, nodal, exact_gradient):
    """``|c_h - c|_1 / |c|_1`` (seminorm), the P1 gradient constant per triangle."""
    lam, points, area = _quadrature(mesh)
    p = mesh.nodes[mesh.triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    g1 = np.stack([d2[:, 1], -d2[:, 0]], -1) / det[:, None]
    g2 = np.stack([-d1[:, 1], d1[:, 0]], -1) / det[:, None]
    grads = np.stack([-(g1 + g2), g1, g2], axis=1)
    gh = np.einsum("tai,ta->ti", grads, np.asarray(nodal)[mesh.triangles])
    ge = exact_gradient(points)                                          # (T, q, 2)
    num = np.einsum("t,q,tqi->", area, _W, (gh[:, None, :] - ge) ** 2)
    den = np.einsum("t,q,tqi->", area, _W, ge ** 2)
    return float(np.sqrt(num / den))


def orders(errors):
    """Observed orders between successive refinements by two."""
    e = np.asarray(errors, dtype=float)
    return np.log2(e[:-1] / e[1:])


def strip(length, height, nx, ny):
    return rectangle_mesh(length, height, nx, ny)


def first_order(name="A", k=1.0):
    return st.MassActionReaction(stoichiometry={name: -1}, forward_rate_constant=k, forward_orders={name: 1})


def central_gradient(f, points, h):
    """The gradient of a scalar closed form by central differences (for the H1 error of a 1D profile)."""
    e = np.zeros(points.shape)
    out = np.zeros(points.shape)
    for axis in (0, 1):
        e[...] = 0.0
        e[..., axis] = h
        out[..., axis] = (f(points + e) - f(points - e)) / (2 * h)
    return out


def rotating(nx, stabilization):
    """V8: one revolution of the rotating, diffusing Gaussian on [-0.5, 0.5]^2 (the exact field on the boundary)."""
    from refsol import reacting_species as rs
    from galerkin import species_transport as st
    from galerkin.mesh import rectangle_mesh
    ref = rs.rotating_gaussian(angular_velocity=2 * np.pi, diffusion_coefficient=1e-4, length=0.05,
                               position=(0.25, 0.0), reference_concentration=1.0)
    mesh = rectangle_mesh(1.0, 1.0, nx, nx)
    mesh.nodes[:] -= 0.5                                                 # the domain [-0.5, 0.5]^2
    tags = list(mesh.boundary)
    result = st.solve_species_transport(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=1e-4)],
        advection_velocity=lambda X, Y, T: np.stack([-2 * np.pi * Y, 2 * np.pi * X], -1),
        prescribed_concentration={tag: {"A": lambda p: ref.concentration(p, time=0.0)} for tag in tags},
        initial_concentration={"A": lambda p: ref.concentration(p, time=0.0)}, time=[0.0, 1.0],
        relative_tolerance=1e-5, stabilization=stabilization)
    c = result.states[-1].concentration["A"]
    return mesh, c, l2_error(mesh, c, lambda p: ref.concentration(p, time=1.0)), result
