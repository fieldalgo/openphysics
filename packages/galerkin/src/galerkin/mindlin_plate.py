# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Reissner-Mindlin plate bending on a triangle mesh of the mid-surface, without shear locking.

Import this submodule explicitly; docs/packages/galerkin/mindlin_plate.md holds the contract.
Static, linear, isotropic, one layer. The unknowns are the deflection w (along +z, P1 on the
vertices) and the section rotation beta = (beta_x, beta_y) (P2: vertices and edge midpoints),
defined by the in-plane displacement u_a = -z beta_a, so beta -> grad w for thin plates.

Element (Duran-Liberman type): the transverse shear strain grad w - beta enters the energy only
through its projection onto the lowest-order Nedelec (first kind) space, fixed by the tangential
moments of every edge e, int_e (beta - grad w) . tau ds, which P2 beta and P1 w give exactly
(Simpson's rule on the edge). Because grad P1 lies in that space, the Kirchhoff constraint can be
met exactly by the discrete fields, so thin plates do not lock. Bending
1/2 int D [(1 - nu) kappa : kappa + nu tr(kappa)^2], kappa = sym grad beta, D = E t^3 / (12 (1 - nu^2)),
and shear 1/2 int k G t |gamma_h|^2 are integrated exactly; 15 unknowns per triangle.

SI units, keyword-only registry names. youngs_modulus (Pa), poisson_ratio and thickness (m) are
scalars or {region name: value}; shear_correction_factor k (default 5/6). gauge_pressure p acts on the
top face (outward normal +z): positive p pushes the plate towards -z (load per area q = -p); a scalar,
{region name: value} or callable(points (Q, 2)) -> (Q,). force = {vertex index: N along +z}.
supports = {boundary_edges tag: "clamped" | "simply_supported" | "simply_supported_soft"}; prescribed =
{tag: (deflection(points) -> (n,), rotation(points) -> (n, 2))} sets every node of those edges.
JAX or PyTorch values raise TypeError (no derivatives in this step).
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp

from .core.checks import contains_live
from .core.quadrature import congruence_integral
from ._public import ResultSurface, refuse_text
from ._plate_common import (MID_RULE as _MID, SUPPORTS,
                            PlateGeometry as _Geometry, bending_matrix as _constitutive,
                            bending_operator as _bending_operator, check_rigid as _check_rigid,
                            element_values as _element_values, plate_constraints as _constraints,
                            pressure_load as _pressure_load, shear_operator as _shear_operator,
                            element_unknowns as _element_unknowns, positive_solver as _positive_solver, settle as _settle, strain_forces as _strain_forces)

__all__ = ["SUPPORTS", "MindlinPlateResult", "solve_mindlin_plate"]


@dataclass(frozen=True)
class MindlinPlateResult(ResultSurface):
    """Deflection and rotation at the nodes, element curvature, moments and shear forces.

    deflection (N,) m at the vertices. rotation (N + E, 2): beta at the vertices, then at the
    midpoints of ``edges`` (E, 2 vertex indices) in that order. curvature [k_xx, k_yy, k_xy] (1/m),
    moment_per_width [M_xx, M_yy, M_xy] (N m/m) with M = -D [(1 - nu) kappa + nu tr(kappa) I], and
    shear_force_per_width [Q_x, Q_y] (N/m) = k G t transverse_shear_strain, (T, 3) and (T, 2):
    element averages (the curvature and the reduced shear strain are linear on a triangle, so these
    are the values at the centroid). applied_force and reaction_force (N,) are the vertical nodal
    forces in N (reaction nonzero only at vertices whose deflection is held); strain_energy in J.
    rounding_error_estimate is the last correction of the refinement as a part of the answer: about what rounding,
    not the mesh, still leaves in the deflection and rotation.
    """
    UNITS = MappingProxyType({"deflection": "m", "rotation": "rad", "curvature": "1/m",
                              "moment_per_width": "N", "shear_force_per_width": "N/m",
                              "transverse_shear_strain": "1", "applied_force": "N", "reaction_force": "N",
                              "strain_energy": "J", "rounding_error_estimate": "1"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces"

    deflection: np.ndarray
    rotation: np.ndarray
    edges: np.ndarray
    curvature: np.ndarray
    moment_per_width: np.ndarray
    shear_force_per_width: np.ndarray
    transverse_shear_strain: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    strain_energy: float
    rounding_error_estimate: float


_QUANTITIES = ("youngs_modulus", "poisson_ratio", "thickness", "shear_correction_factor", "gauge_pressure",
               "force", "prescribed")


def assemble(geo, e, nu, t, k):
    d = e * t**3 / (12.0 * (1.0 - nu**2))
    s = k * e / (2.0 * (1.0 + nu)) * t
    lam, wq = _MID
    bb = _bending_operator(geo.p2_gradients(lam))                       # (T, Q, 3, 12)
    cb = d[:, None, None] * _constitutive(nu)
    kb = congruence_integral(wq, bb, cb) * geo.area[:, None, None]
    nw = geo.whitney(lam)                                               # (T, Q, 3, 2)
    mw = np.einsum("q,tqac,tqbc->tab", wq, nw, nw) * geo.area[:, None, None]
    bs = _shear_operator(geo)
    ke = (np.swapaxes(bs, 1, 2) @ mw @ bs) * s[:, None, None]
    ke[:, 3:, 3:] += kb
    rows = np.repeat(geo.dofs, 15, axis=1).ravel()
    cols = np.tile(geo.dofs, (1, 15)).ravel()
    return sp.csr_matrix((ke.ravel(), (rows, cols)), shape=(geo.ndof, geo.ndof)), d, s, bs, mw


def stiffness_matrix(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor=5.0 / 6.0):
    """The unconstrained global stiffness (sparse, J per unknown^2) and the P2 node count.

    Unknowns: w at the N vertices, then beta_x and beta_y at the N + E P2 nodes (vertices, then
    the midpoints of the result's ``edges``). Internal helper for checks; not in ``__all__``.
    """
    geo = _Geometry(mesh)
    e, nu, t, k = materials(mesh, youngs_modulus, poisson_ratio, thickness, shear_correction_factor)
    return assemble(geo, e, nu, t, k)[0], geo


def materials(mesh, youngs_modulus, poisson_ratio, thickness, shear_correction_factor):
    e = _element_values(mesh, youngs_modulus, "youngs_modulus", lambda v: np.all(v > 0))
    nu = _element_values(mesh, poisson_ratio, "poisson_ratio", lambda v: np.all((v > -1) & (v < 0.5)))
    t = _element_values(mesh, thickness, "thickness", lambda v: np.all(v > 0))
    k = float(shear_correction_factor)
    if not np.isfinite(k) or k <= 0:
        raise ValueError("shear_correction_factor must be a finite number above zero")
    return e, nu, t, k


def solve_mindlin_plate(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor=5.0 / 6.0,
                        gauge_pressure=None, force=None, supports=None, prescribed=None) -> MindlinPlateResult:
    """Solve the static Reissner-Mindlin plate on ``mesh`` (galerkin.Mesh, coordinates in m).

    See the module docstring for the quantities; docs/packages/galerkin/mindlin_plate.md for the
    element, the support kinds and the validation. A str for a quantity raises TypeError; a JAX or
    PyTorch value raises TypeError.
    """
    for name, value in zip(_QUANTITIES, (youngs_modulus, poisson_ratio, thickness, shear_correction_factor,
                                         gauge_pressure, force, prescribed)):
        refuse_text(name, value)
        inner = list(value.values()) if isinstance(value, Mapping) else [value]
        if any(contains_live(v) for v in inner):
            raise TypeError(f"{name}: solve_mindlin_plate takes NumPy or Python numbers (no JAX or PyTorch values)")
    geo = _Geometry(mesh)
    e, nu, t, k = materials(mesh, youngs_modulus, poisson_ratio, thickness, shear_correction_factor)
    stiffness, d, s, bs, mw = assemble(geo, e, nu, t, k)
    n = len(geo.nodes)
    load = np.zeros(geo.ndof)
    load[:n] = _pressure_load(geo, mesh, gauge_pressure)
    for v, value in (force or {}).items():
        if not (isinstance(v, (int, np.integer)) and not isinstance(v, bool) and 0 <= v < n):
            raise ValueError(f"force: {v!r} is not a vertex index of the mesh")
        value = float(value)
        if not np.isfinite(value):
            raise ValueError("force values must be finite")
        load[int(v)] += value
    fixed, rotated = _constraints(mesh, geo, supports, prescribed)
    _check_rigid(geo, fixed, rotated)

    # rotated constraints: beta = n a_n + tau a_tau at those nodes, a_tau held at 0 (stored in the beta_y slot)
    tr = sp.lil_matrix((geo.ndof, geo.ndof))
    tr.setdiag(1.0)
    for node, tau in rotated.items():
        bx, by = n + node, n + geo.n_p2 + node
        normal = np.array([-tau[1], tau[0]])
        tr[bx, bx], tr[bx, by] = normal[0], tau[0]
        tr[by, bx], tr[by, by] = normal[1], tau[1]
        fixed[by] = 0.0
    tr = tr.tocsr()
    kr = (tr.T @ stiffness @ tr).tocsr()
    fr = tr.T @ load
    held = np.fromiter(fixed.keys(), dtype=int, count=len(fixed))
    vals = np.fromiter(fixed.values(), dtype=float, count=len(fixed))
    free = np.setdiff1d(np.arange(geo.ndof), held)
    a = np.zeros(geo.ndof)
    a[held] = vals
    rhs = fr[free] - kr[free][:, held] @ vals
    element = _strain_forces(geo, d[:, None, None] * _constitutive(nu), s[:, None, None] * np.eye(2))

    def unknowns(x, low):
        """All unknowns of the free ones, and the element's own."""
        fine = np.zeros(geo.ndof)
        a[free], fine[free] = x, low
        v = tr @ a
        return v, _element_unknowns(geo.dofs, v, tr @ fine, (slice(0, 3),))

    def forces(ue):
        out = np.zeros(geo.ndof)
        np.add.at(out, geo.dofs, element(ue))
        return out

    def residual(x, low):
        return (tr.T @ (load - forces(unknowns(x, low)[1])))[free]

    weight = np.ones(geo.ndof)
    weight[n:] = np.ptp(geo.nodes, axis=0).max()
    solve = _positive_solver(kr[free][:, free].tocsc())
    x, low, estimate = _settle(solve, rhs, residual, weight[free], "plate")
    u, ue = unknowns(x, low)
    if not np.all(np.isfinite(u)):
        raise ValueError("the plate solve produced non-finite values")
    internal = forces(ue)
    reaction = np.zeros(n)
    held_w = held[held < n]
    reaction[held_w] = internal[held_w] - load[held_w]

    w = u[:n]
    beta = np.stack([u[n:n + geo.n_p2], u[n + geo.n_p2:]], axis=1)
    centroid = np.full((1, 3), 1.0 / 3.0)
    bb = _bending_operator(geo.p2_gradients(centroid))[:, 0]            # (T, 3, 12)
    kv = np.einsum("tai,ti->ta", bb, ue[:, 3:])                         # [k_xx, k_yy, 2 k_xy]
    curvature = kv * np.array([1.0, 1.0, 0.5])
    trace = curvature[:, 0] + curvature[:, 1]
    moment = -d[:, None] * np.stack([(1 - nu) * curvature[:, 0] + nu * trace,
                                     (1 - nu) * curvature[:, 1] + nu * trace,
                                     (1 - nu) * curvature[:, 2]], axis=1)
    m = np.einsum("tai,ti->ta", bs, ue)                                  # edge moments of beta - grad w
    gamma = -np.einsum("ta,tac->tc", m, geo.whitney(centroid)[:, 0])     # grad w - beta at the centroid
    energy = 0.5 * float(u @ internal)
    return MindlinPlateResult(w, beta, geo.edges.copy(), curvature, moment, s[:, None] * gamma, gamma,
                              load[:n].copy(), reaction, energy, estimate)
