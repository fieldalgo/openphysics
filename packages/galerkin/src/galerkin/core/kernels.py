# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Closed-form element kernels for the lowest-order spaces.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

Each kernel returns element matrices ``(T, i, j)`` or vectors ``(T, i)`` in the
array library of its coefficient (NumPy for Python scalars), ready for
``galerkin.core.forms.matrix`` or ``vector``; ``p1_joule`` also takes a field
and returns the current and the heating with their load. Mesh geometry is static and
computed with NumPy; only coefficients may be live, so a JAX or PyTorch
coefficient carries its derivative into the element matrices.

The assembly functions (galerkin.assembly, assembly3d, edge, edge3d) assemble
these kernels with ``forms``; each kernel names the function built from it.
This module is not ``galerkin.kernels``: that internal namespace re-exports the
assembly and solve functions built from these element matrices, with the physics
modules' helpers, for callers outside galerkin; this one holds the element
matrices themselves, for galerkin's own modules. The edge kernels take an ``EdgeSpace`` or ``EdgeSpace3D`` from
``core.spaces``. tests/galerkin/test_crosscheck_symfem_coefficients.py checks them
against exact integrals for every coefficient form those functions accept.

``forms.matrix`` checks only shapes, so each kernel must be placed with the
cell-to-DOF tables of the mesh or space it was given (a table of the right
shape from another space gives a wrong matrix without an error):

- P1 triangles (``p1_stiffness``, ``p1_mass``, ``p1_load``): ``mesh.triangles``;
  ``p1_boundary_mass``: the ``edges`` it was given; P1 tetrahedra: ``mesh.tets``.
- Edge kernels: ``space.tri_edges`` (2D) or ``space.tet_edges`` (3D) for rows
  and columns, except ``nedelec_grad`` and ``nedelec3d_grad``, whose columns
  are ``mesh.triangles`` or ``mesh.tets``.
- ``vector_p1_stiffness``: the ``dofs`` of ``core.triangles.vector_strain``.

docs/packages/galerkin/differentiation.md tabulates them.
"""
import math

import numpy as np

from .backend import Backend, backend_of, namespace
from .spaces import TET_LOCAL_EDGES, TRI_LOCAL_EDGES
from .tets import tet_gradients

# Endpoints of the local edges, in the edge order of core.spaces.
_TRI_I, _TRI_J = zip(*TRI_LOCAL_EDGES)
_TET_I = np.array([e[0] for e in TET_LOCAL_EDGES])
_TET_J = np.array([e[1] for e in TET_LOCAL_EDGES])


def coefficient(value):
    """``(xp, value)`` with value in its own library, keeping double precision.

    A Python scalar or a NumPy array stays NumPy (float64 or complex128); a JAX or
    PyTorch array stays where it is.
    """
    if isinstance(value, (bool, int, float, complex, list, tuple)):
        value = np.asarray(value)
    return namespace(value), value


def _einsum(xp, spec, *operands):
    """``xp.einsum``; on PyTorch the operands are first brought to one dtype.

    NumPy and JAX promote mixed real and complex operands themselves; PyTorch's
    einsum refuses them (a real basis with a complex coefficient).
    """
    if backend_of(xp) is Backend.TORCH:
        dtype = operands[0].dtype
        for operand in operands[1:]:
            dtype = xp.result_type(dtype, operand.dtype)
        operands = [xp.astype(operand, dtype) for operand in operands]
    return xp.einsum(spec, *operands)


def _lift(xp, array):
    return xp.asarray(array)


def _real_coefficient(xp, coeff):
    """The coefficient as float64; a complex one is refused (the 3D edge kernels are real)."""
    if xp.isdtype(coeff.dtype, "complex floating"):
        raise TypeError("this 3D edge kernel takes a real coefficient")
    return xp.astype(coeff, xp.float64)


# -- P1 triangles (galerkin.assembly) ------------------------------------------

def triangle_bc(mesh):
    """The differences b, c (T, 3) of the P1 gradients (b, c)/(2 area), and the areas (T,) the stiffness divides by."""
    p = mesh.nodes[mesh.triangles]
    x, y = p[:, :, 0], p[:, :, 1]
    b = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1)
    c = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1)
    area = np.abs(0.5 * (b[:, 0] * c[:, 1] - b[:, 1] * c[:, 0]))
    return b, c, area


def p1_stiffness(mesh, eps=1.0):
    """``int eps grad phi_j . grad phi_i``; eps scalar, (T,) or (T, 2, 2). Used by assemble_stiffness."""
    xp, eps = coefficient(eps)
    b, c, area = triangle_bc(mesh)
    if eps.ndim == 3:
        g = _lift(xp, np.stack([b, c], axis=2))
        return _einsum(xp, "tie,tef,tjf->tij", g, eps, g) / _lift(xp, 4.0 * area)[:, None, None]
    eps = xp.broadcast_to(eps, (len(area),))
    bb = _lift(xp, b[:, :, None] * b[:, None, :] + c[:, :, None] * c[:, None, :])
    return (eps / _lift(xp, 4.0 * area))[:, None, None] * bb


_P1_MASS = np.array([[2.0, 1.0, 1.0], [1.0, 2.0, 1.0], [1.0, 1.0, 2.0]]) / 12.0


def p1_mass(mesh, coeff=1.0):
    """``int c phi_i phi_j``; coeff scalar or (T,). Used by assemble_mass."""
    xp, coeff = coefficient(coeff)
    area = mesh.areas()
    coeff = xp.broadcast_to(coeff, (len(area),))
    return (coeff * _lift(xp, area))[:, None, None] * _lift(xp, _P1_MASS)


def _p1_cubic_moments():
    """``int_T phi_i phi_j phi_m / |T|``: a!b!c!/60 for the multiplicities of the vertices."""
    moments = np.empty((3, 3, 3))
    for i in range(3):
        for j in range(3):
            for m in range(3):
                counts = np.bincount([i, j, m], minlength=3)
                moments[i, j, m] = math.prod(math.factorial(int(c)) for c in counts) / 60.0
    return moments


_P1_MASS_RADIAL = _p1_cubic_moments()


def p1_mass_axisymmetric(mesh, coeff=1.0):
    """``int c phi_i phi_j 2 pi r`` with r the first coordinate; coeff scalar or (T,).

    The radius is linear on a P1 triangle, r = sum_m r_m phi_m, so the weighted
    mass is the exact cubic moment ``2 pi |T| sum_m r_m int phi_i phi_j phi_m``
    (no quadrature). Used by galerkin.transient_heat for coordinate_system="axisymmetric".
    """
    xp, coeff = coefficient(coeff)
    area = mesh.areas()
    radius = mesh.nodes[mesh.triangles][:, :, 0]
    moments = 2.0 * np.pi * area[:, None, None] * np.einsum("ijm,tm->tij", _P1_MASS_RADIAL, radius)
    coeff = xp.broadcast_to(coeff, (len(area),))
    return coeff[:, None, None] * _lift(xp, moments)


def p1_boundary_mass(mesh, edges, coeff=1.0):
    """``int_edge c phi_i phi_j ds`` on boundary edges (E, 2); coeff scalar or (E,). Used by assemble_boundary_mass."""
    xp, coeff = coefficient(coeff)
    edges = np.asarray(edges, dtype=int)
    p = mesh.nodes[edges]
    length = np.linalg.norm(p[:, 1] - p[:, 0], axis=1)
    coeff = xp.broadcast_to(coeff, (len(edges),))
    base = np.array([[2.0, 1.0], [1.0, 2.0]]) / 6.0
    return (coeff * _lift(xp, length))[:, None, None] * _lift(xp, base)


def p1_load(mesh, rho=0.0):
    """``int rho phi_i`` with the centroid rule; rho scalar, (T,) or callable(x, y).

    Used by assemble_load, which assembles it with ``forms.vector(..., order="columns")``.
    """
    tris = mesh.triangles
    area = mesh.areas()
    if callable(rho):
        centroid = mesh.nodes[tris].mean(axis=1)
        xp, rho_e = coefficient(rho(centroid[:, 0], centroid[:, 1]))
    else:
        xp, rho_e = coefficient(rho)
        rho_e = xp.broadcast_to(_real_coefficient(xp, rho_e), (len(tris),))
    return _centroid_load(xp, rho_e, area)


def _centroid_load(xp, values, area):
    """``int f phi_i`` by the centroid rule for f constant on each triangle: (T, 3)."""
    contrib = values * _lift(xp, area) / 3.0
    return xp.stack([contrib, contrib, contrib], axis=1)


def p1_joule(mesh, sigma, field):
    """Joule heating of a P1 potential: current sigma E (T, 2), heating sigma E . E (T,) and its load (T, 3).

    ``sigma`` (T,) in S/m and ``field`` E (T, 2) in V/m share one array
    library; the load is the centroid rule of ``p1_load`` in W/m. No absolute
    value or conjugate is taken, so the result is analytic in sigma and E: a
    complex step through it gives exact first derivatives (the Newton step of
    galerkin.temperature_joule_heating). Used by galerkin.electric.
    """
    xp = namespace(sigma, field)
    current = sigma[:, None] * field
    heat = _einsum(xp, "ij,ij->i", current, field)
    return current, heat, _centroid_load(xp, heat, mesh.areas())


# -- P1 tetrahedra (galerkin.assembly3d) ---------------------------------------

def tet_stiffness(mesh, eps=1.0):
    """``int eps grad phi_n . grad phi_m``; eps scalar, (T,) or (T, 3, 3). Used by assemble_stiffness_3d."""
    xp, eps = coefficient(eps)
    g, vol = tet_gradients(mesh)
    if eps.ndim == 3:
        return _einsum(xp, "tmd,tde,tne->tmn", _lift(xp, g), eps, _lift(xp, g)) * _lift(xp, vol)[:, None, None]
    c = xp.broadcast_to(eps, (mesh.num_tets,))
    return _lift(xp, np.einsum("tmd,tnd->tmn", g, g)) * (c * _lift(xp, vol))[:, None, None]


def tet_mass(mesh, coeff=1.0):
    """``int c phi_m phi_n``; coeff scalar or (T,). Used by assemble_mass_3d."""
    xp, coeff = coefficient(coeff)
    vol = mesh.volumes()
    c = xp.broadcast_to(coeff, (mesh.num_tets,))
    return (c * _lift(xp, vol))[:, None, None] * _lift(xp, (np.ones((4, 4)) + np.eye(4)) / 20.0)


# -- Lowest-order Nédélec on triangles (galerkin.edge) -------------------------

def triangle_gradients(mesh):
    """Barycentric gradients grad lambda (T, 3, 2) and triangle areas (T,), NumPy."""
    b, c, area = triangle_bc(mesh)
    return np.stack([b, c], axis=2) / (2.0 * area)[:, None, None], area


def nedelec_curlcurl(space, coeff=1.0):
    """``int c curl W_e curl W_f``; coeff scalar or (T,). Used by assemble_curlcurl."""
    xp, coeff = coefficient(coeff)
    g, area = triangle_gradients(space.mesh)
    coeff = xp.broadcast_to(coeff, (len(area),))
    curls = np.stack([2.0 * (g[:, i, 0] * g[:, j, 1] - g[:, i, 1] * g[:, j, 0])
                      for i, j in zip(_TRI_I, _TRI_J)], axis=1) * space.signs
    curls = _lift(xp, curls)
    return (coeff * _lift(xp, area))[:, None, None] * curls[:, :, None] * curls[:, None, :]


def _nedelec_midpoint_values(space, g):
    """W_e at the three edge midpoints, signs applied: (T, 3 edges, 3 points, 2)."""
    lam = 0.5 * (np.ones((3, 3)) - np.eye(3))
    W = np.stack([lam[None, :, i, None] * g[:, None, j, :] - lam[None, :, j, None] * g[:, None, i, :]
                  for i, j in zip(_TRI_I, _TRI_J)], axis=1)
    return W * space.signs[:, :, None, None]


def nedelec_mass(space, coeff=1.0):
    """``int c W_e . W_f`` (exact edge-midpoint rule); coeff scalar, (T,) or (T, 2, 2). Used by assemble_edge_mass."""
    xp, coeff = coefficient(coeff)
    g, area = triangle_gradients(space.mesh)
    W = _nedelec_midpoint_values(space, g)
    if coeff.ndim == 3:
        return _einsum(xp, "teqd,tdk,tfqk->tef", _lift(xp, W), coeff, _lift(xp, W)) * _lift(xp, area / 3.0)[:, None, None]
    coeff = xp.broadcast_to(coeff, (len(area),))
    return _lift(xp, np.einsum("teqd,tfqd->tef", W, W)) * (coeff * _lift(xp, area) / 3.0)[:, None, None]


def nedelec_grad(space, coeff=1.0):
    """``int c W_e . grad phi_n``, element shape (T, 3 edges, 3 nodes). Used by assemble_edge_grad.

    Rows are ``space.tri_edges``, columns ``space.mesh.triangles``.
    """
    xp, coeff = coefficient(coeff)
    g, area = triangle_gradients(space.mesh)
    diff = np.stack([g[:, j, :] - g[:, i, :] for i, j in zip(_TRI_I, _TRI_J)], axis=1)   # (T, 3, 2)
    if coeff.ndim == 3:
        Ge = _einsum(xp, "ted,tdf,tkf->tek", _lift(xp, diff), coeff, _lift(xp, g))
        scale = _lift(xp, area) / 3.0
    else:
        coeff = xp.broadcast_to(coeff, (len(area),))
        Ge = _lift(xp, np.einsum("ted,tkd->tek", diff, g))
        scale = coeff * _lift(xp, area) / 3.0
    return Ge * scale[:, None, None] * _lift(xp, space.signs)[:, :, None]


# -- Lowest-order Nédélec on tetrahedra (galerkin.edge3d) ----------------------

def nedelec3d_curlcurl(space, coeff=1.0):
    """``int c curl W_e . curl W_f``; coeff scalar or (T,). Used by assemble_curlcurl_3d."""
    xp, coeff = coefficient(coeff)
    g, vol = tet_gradients(space.mesh)
    c = xp.broadcast_to(_real_coefficient(xp, coeff), (space.mesh.num_tets,))
    curls = 2.0 * np.cross(g[:, _TET_I, :], g[:, _TET_J, :]) * space.signs[:, :, None]
    return _lift(xp, np.einsum("ted,tfd->tef", curls, curls)) * (c * _lift(xp, vol))[:, None, None]


def _whitney_mass(G):
    """20/V times the unsigned Whitney mass matrix (T, 6, 6) from G[t, a, b] = grad lam_a . grad lam_b.

    With int_T lam_a lam_b dV = V (1 + delta_ab) / 20, for edges e = (i, j), f = (k, l).
    """
    d = np.eye(4)
    i, j = _TET_I[:, None], _TET_J[:, None]
    k, l = _TET_I[None, :], _TET_J[None, :]
    return ((1 + d[i, k]) * G[:, j, l] - (1 + d[i, l]) * G[:, j, k]
            - (1 + d[j, k]) * G[:, i, l] + (1 + d[j, l]) * G[:, i, k])


def nedelec3d_mass(space, coeff=1.0):
    """``int c W_e . W_f`` (exact); coeff scalar or (T,). Used by assemble_edge_mass_3d."""
    xp, coeff = coefficient(coeff)
    g, vol = tet_gradients(space.mesh)
    c = xp.broadcast_to(_real_coefficient(xp, coeff), (space.mesh.num_tets,))
    Me = _whitney_mass(np.einsum("tad,tbd->tab", g, g))
    return (_lift(xp, Me) * (c * _lift(xp, vol) / 20.0)[:, None, None]
            * _lift(xp, space.signs[:, :, None] * space.signs[:, None, :]))


def nedelec3d_components(space):
    """Curl-curl and mass element matrices split by Cartesian component: NumPy (3, T, 6, 6) each.

    Summed over the component they are ``nedelec3d_curlcurl`` and
    ``nedelec3d_mass`` with coefficient 1. Scaling the mesh along the axes,
    x_a -> d_a x_a, maps them exactly to sum_a d_a^2 / (d_x d_y d_z) K_a and
    (d_x d_y d_z) sum_a M_a / d_a^2 (edge functions transform covariantly).
    """
    g, vol = tet_gradients(space.mesh)
    curls = 2.0 * np.cross(g[:, _TET_I, :], g[:, _TET_J, :]) * space.signs[:, :, None]
    signs = space.signs[:, :, None] * space.signs[:, None, :]
    stiffness, mass = [], []
    for a in range(3):
        stiffness.append(np.einsum("te,tf->tef", curls[:, :, a], curls[:, :, a]) * vol[:, None, None])
        mass.append(_whitney_mass(g[:, :, None, a] * g[:, None, :, a]) * (vol / 20.0)[:, None, None] * signs)
    return np.stack(stiffness), np.stack(mass)


def nedelec3d_grad(space, coeff=1.0):
    """``int c W_e . grad phi_n``, element shape (T, 6 edges, 4 nodes). Used by assemble_edge_grad_3d."""
    xp, coeff = coefficient(coeff)
    g, vol = tet_gradients(space.mesh)
    c = xp.broadcast_to(_real_coefficient(xp, coeff), (space.mesh.num_tets,))
    Ge = _lift(xp, np.einsum("ted,tnd->ten", g[:, _TET_J, :] - g[:, _TET_I, :], g))
    return Ge * (c * _lift(xp, vol) / 4.0)[:, None, None] * _lift(xp, space.signs)[:, :, None]


# -- Vector P1 (galerkin.elasticity) -------------------------------------------

def vector_p1_stiffness(bmat, d, area):
    """``int B^T D B`` from strain matrices (T, 3, 6), D (3, 3) or (T, 3, 3), areas (T,).

    Mirrors the stiffness half of galerkin.elasticity.stiffness_and_stress.
    """
    xp, d = coefficient(d)
    if d.ndim == 2:
        return _einsum(xp, "tji,jk,tkl,t->til", _lift(xp, bmat), d, _lift(xp, bmat), _lift(xp, area))
    return _einsum(xp, "tji,tjk,tkl,t->til", _lift(xp, bmat), d, _lift(xp, bmat), _lift(xp, area))
