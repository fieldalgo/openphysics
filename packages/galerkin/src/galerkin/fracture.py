# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Crack-tip J-integral and stress intensity factors of a 2D P1 elasticity result.

Import this submodule explicitly; see docs/packages/galerkin/fracture2d.md for the contract.

``crack_tip_integrals`` post-processes a ``galerkin.elasticity.solve_elasticity`` result on a mesh
whose crack is a slit (the nodes of the two crack faces are distinct, so the faces are boundary
edges). In crack-tip coordinates (x1 along ``crack_direction``), with q = 1 inside r_in, 0 outside
r_out and linear between as a P1 nodal field:

- J, the equivalent domain integral, J = sum over triangles of area (sigma_ij du_i/dx1 - W delta_1j) dq/dxj,
  W = sigma:epsilon / 2. Stress, strain and the displacement gradient are constant on a P1 triangle and q
  is its P1 interpolant, so one point per triangle integrates it exactly.
- K_I and K_II from the interaction integral with the Williams near-tip fields of unit K_I and unit K_II,
  I = integral of (sigma_ij du^aux_i/dx1 + sigma^aux_ij du_i/dx1 - sigma:epsilon^aux delta_1j) dq/dxj,
  K = E' I / 2, E' = E (plane stress) or E / (1 - nu^2) (plane strain). The auxiliary fields are smooth
  where dq/dx is not zero (r_in <= r <= r_out) and are integrated with Dunavant's 7-point degree-5 rule.

Valid for a straight crack in a homogeneous isotropic linear elastic body without body force or
crack-face traction inside r_out; the conditions that can be checked are refused when they fail.
NumPy inputs only.
"""
from __future__ import annotations

from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from ._mechanics_kernels import PLANES, constitutive as _constitutive
from ._public import ResultSurface, refuse_text
from .core.checks import one_of
from .mesh import Mesh

__all__ = ["CrackTipResult", "crack_tip_integrals"]

# Dunavant's 7-point rule (degree 5) on a triangle: barycentric points and weights summing to 1.
_A1, _B1 = 0.059715871789770, 0.470142064105115
_A2, _B2 = 0.797426985353087, 0.101286507323456
_BARY = np.array([[1 / 3, 1 / 3, 1 / 3],
                  [_A1, _B1, _B1], [_B1, _A1, _B1], [_B1, _B1, _A1],
                  [_A2, _B2, _B2], [_B2, _A2, _B2], [_B2, _B2, _A2]])
_WEIGHTS = np.array([0.225] + [0.132394152788506] * 3 + [0.125939180544827] * 3)
_UNIT = 1e-12            # tolerance of the unit crack direction
_FACE = 1e-6             # crack faces within this fraction of the tip element size of the crack line
_CONSISTENT = 1e-9       # stress vs E, nu times strain inside the annulus (relative to the largest stress)


@dataclass(frozen=True)
class CrackTipResult(ResultSurface):
    """J and the stress intensity factors at a crack tip, one value per annulus (r_in, r_out) in m.

    ``energy_release_rate`` is (K_I^2 + K_II^2) / E', E' = E (plane stress) or E / (1 - nu^2) (plane
    strain): the energy release rate from the stress intensity factors, beside the domain integral's
    ``j_integral``. ``loads_checked`` is False when no load definition was given, so body force and
    crack-face traction inside r_out were not checked.
    """
    UNITS = MappingProxyType({"j_integral": "N/m", "opening_stress_intensity_factor": "N/m^(3/2)",
                              "sliding_stress_intensity_factor": "N/m^(3/2)", "energy_release_rate": "N/m",
                              "integration_annulus_radii": "m"})
    BASIS = "planar"

    j_integral: np.ndarray
    opening_stress_intensity_factor: np.ndarray
    sliding_stress_intensity_factor: np.ndarray
    energy_release_rate: np.ndarray
    integration_annulus_radii: np.ndarray
    plane: str
    loads_checked: bool


def _kappa(nu, plane):
    return 3.0 - 4.0 * nu if plane == "strain" else (3.0 - nu) / (1.0 + nu)


def _angular(theta, mode, kappa):
    """(g1, g2, dg1/dtheta, dg2/dtheta) of the Williams displacement u = K/(2 mu) sqrt(r/(2 pi)) g(theta)."""
    s, c = np.sin(theta / 2), np.cos(theta / 2)
    if mode == 1:
        g1 = c * (kappa - 1 + 2 * s * s)
        g2 = s * (kappa + 1 - 2 * c * c)
        d1 = -0.5 * s * (kappa - 1 + 2 * s * s) + 2 * s * c * c
        d2 = 0.5 * c * (kappa + 1 - 2 * c * c) + 2 * s * s * c
    else:
        g1 = s * (kappa + 1 + 2 * c * c)
        g2 = -c * (kappa - 1 - 2 * s * s)
        d1 = 0.5 * c * (kappa + 1 + 2 * c * c) - 2 * s * s * c
        d2 = 0.5 * s * (kappa - 1 - 2 * s * s) + 2 * s * c * c
    return g1, g2, d1, d2


def _williams_displacement(points, *, mode, stress_intensity, shear_modulus, kappa):
    """(P, 2) near-tip displacement in tip coordinates (crack along theta = +-pi) of mode 1 or 2."""
    x = np.asarray(points, dtype=float)
    r, theta = np.hypot(x[:, 0], x[:, 1]), np.arctan2(x[:, 1], x[:, 0])
    g1, g2, _, _ = _angular(theta, mode, kappa)
    f = stress_intensity / (2 * shear_modulus) * np.sqrt(r / (2 * np.pi))
    return np.column_stack([f * g1, f * g2])


def _williams_stress(points, *, mode, stress_intensity):
    """(P, 3) near-tip stress [s11, s22, s12] in tip coordinates of mode 1 or 2."""
    x = np.asarray(points, dtype=float)
    r, theta = np.hypot(x[:, 0], x[:, 1]), np.arctan2(x[:, 1], x[:, 0])
    s, c = np.sin(theta / 2), np.cos(theta / 2)
    s3, c3 = np.sin(1.5 * theta), np.cos(1.5 * theta)
    a = stress_intensity / np.sqrt(2 * np.pi * r)
    if mode == 1:
        return np.column_stack([a * c * (1 - s * s3), a * c * (1 + s * s3), a * s * c * c3])
    return np.column_stack([-a * s * (2 + c * c3), a * s * c * c3, a * c * (1 - s * s3)])


def _williams_gradient_x1(points, mode, shear_modulus, kappa):
    """(P, 2) du^aux_i/dx1 of the unit-K Williams field: (f / r) (cos theta g/2 - sin theta g')."""
    r, theta = np.hypot(points[:, 0], points[:, 1]), np.arctan2(points[:, 1], points[:, 0])
    g1, g2, d1, d2 = _angular(theta, mode, kappa)
    f_over_r = 1.0 / (2 * shear_modulus) / np.sqrt(2 * np.pi * r)
    return np.column_stack([f_over_r * (np.cos(theta) * g1 / 2 - np.sin(theta) * d1),
                            f_over_r * (np.cos(theta) * g2 / 2 - np.sin(theta) * d2)])


def _compliance_strain(stress, e, nu, plane):
    """(P, 3) [e11, e22, gamma12] of stress [s11, s22, s12] for the in-plane state of ``plane``."""
    s11, s22, s12 = stress[:, 0], stress[:, 1], stress[:, 2]
    if plane == "strain":
        e11 = (1 + nu) / e * ((1 - nu) * s11 - nu * s22)
        e22 = (1 + nu) / e * ((1 - nu) * s22 - nu * s11)
    else:
        e11, e22 = (s11 - nu * s22) / e, (s22 - nu * s11) / e
    return np.column_stack([e11, e22, 2 * (1 + nu) / e * s12])


def _real_vector(name, value, size):
    refuse_text(name, value)
    if not isinstance(value, (np.ndarray, list, tuple)):
        raise TypeError(f"{name}: a ({size},) NumPy array or sequence of numbers (NumPy inputs only)")
    array = np.asarray(value, dtype=float).reshape(-1)
    if array.shape != (size,) or not np.all(np.isfinite(array)):
        raise ValueError(f"{name}: {size} finite numbers")
    return array


def _positive(name, value):
    refuse_text(name, value)
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name}: a real number (NumPy inputs only)")
    value = float(value)
    if not (np.isfinite(value) and value > 0):
        raise ValueError(f"{name}: a finite number above zero")
    return value


def _exterior_edges(triangles):
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    return unique[counts == 1]


def crack_tip_integrals(result, mesh, *, position, crack_direction, youngs_modulus, poisson_ratio, plane,
                        integration_annulus_radii, body_force_density=None, traction=None) -> CrackTipResult:
    """J, K_I and K_II at the crack tip ``position`` for each annulus (r_in, r_out) of
    ``integration_annulus_radii`` (m).

    result: the ``solve_elasticity`` result on ``mesh`` (a ``galerkin.Mesh``; the crack is a slit).
    position: (2,) coordinates of the crack tip in m, a mesh node; crack_direction: (2,) unit vector along
    which the crack would extend. youngs_modulus (Pa), poisson_ratio and plane ("strain" or
    "stress") are the material of the body around the tip; the result's stress there must be that
    material times its strain (a region of another material, a thermal strain or another plane is
    refused). body_force_density and traction are the solve's own arguments, if given: a non-zero
    body force on a triangle inside r_out, or a non-zero traction on a crack face inside r_out, is
    refused; when neither is given ``loads_checked`` is False.
    """
    for name, value in (("position", position), ("crack_direction", crack_direction), ("youngs_modulus", youngs_modulus),
                        ("poisson_ratio", poisson_ratio), ("integration_annulus_radii", integration_annulus_radii),
                        ("body_force_density", body_force_density), ("traction", traction)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh):
        raise TypeError("crack_tip_integrals takes a 2D galerkin.Mesh (a 3D mesh is not supported)")
    one_of(plane, PLANES, "plane")
    e = _positive("youngs_modulus", youngs_modulus)
    refuse_text("poisson_ratio", poisson_ratio)
    if isinstance(poisson_ratio, bool) or not isinstance(poisson_ratio, (int, float, np.integer, np.floating)):
        raise TypeError("poisson_ratio: a real number (NumPy inputs only)")
    nu = float(poisson_ratio)
    if not (-1.0 < nu < 0.5):
        raise ValueError("poisson_ratio: -1 < poisson_ratio < 0.5")
    displacement = getattr(result, "displacement", None)
    stress = getattr(result, "stress", None)
    if type(displacement) is not np.ndarray or type(stress) is not np.ndarray:
        raise TypeError("result: a solve_elasticity result with NumPy arrays (JAX or PyTorch values are not "
                        "supported here)")
    nodes, triangles = mesh.nodes, mesh.triangles
    if displacement.shape != (len(nodes), 2) or stress.shape != (len(triangles), 3):
        raise ValueError("result does not belong to mesh (displacement (N, 2) and stress (T, 3) expected)")
    tip = _real_vector("position", position, 2)
    direction = _real_vector("crack_direction", crack_direction, 2)
    if abs(float(np.hypot(*direction)) - 1.0) > _UNIT:
        raise ValueError("crack_direction: a unit vector (length 1 within 1e-12)")
    rings = np.asarray(integration_annulus_radii, dtype=float)
    if rings.ndim != 2 or rings.shape[1] != 2 or len(rings) == 0 or not np.all(np.isfinite(rings)):
        raise ValueError("integration_annulus_radii: one or more (r_in, r_out) pairs of finite lengths in m")
    tip_node = np.flatnonzero(np.all(nodes == tip, axis=1))
    if len(tip_node) == 0:
        raise ValueError("position: not a mesh node (give the coordinates of the crack-tip node exactly)")

    # crack-tip coordinates: rows of q are e1 (along the crack extension) and e2
    rotation = np.array([direction, [-direction[1], direction[0]]])
    local = (nodes - tip) @ rotation.T
    radius = np.hypot(local[:, 0], local[:, 1])
    at_tip = np.isin(triangles, tip_node).any(axis=1)
    lengths = np.linalg.norm(nodes[triangles] - nodes[np.roll(triangles, 1, axis=1)], axis=2)
    tip_size = float(lengths[at_tip].max())

    p = nodes[triangles]                                                     # (T, 3, 2)
    area2 = ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
             - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))
    area = 0.5 * np.abs(area2)
    # gradients of the P1 basis: (T, 3, 2)
    grad = np.stack([np.column_stack([p[:, 1, 1] - p[:, 2, 1], p[:, 2, 0] - p[:, 1, 0]]),
                     np.column_stack([p[:, 2, 1] - p[:, 0, 1], p[:, 0, 0] - p[:, 2, 0]]),
                     np.column_stack([p[:, 0, 1] - p[:, 1, 1], p[:, 1, 0] - p[:, 0, 0]])], axis=1) / area2[:, None, None]
    du = np.einsum("tad,tai->tid", grad, displacement[triangles])          # du_i/dx_d, global
    du_local = np.einsum("ij,tjk,lk->til", rotation, du, rotation)         # Q du Q^T
    sig = np.empty((len(triangles), 2, 2))
    sig[:, 0, 0], sig[:, 1, 1] = stress[:, 0], stress[:, 1]
    sig[:, 0, 1] = sig[:, 1, 0] = stress[:, 2]
    sig_local = np.einsum("ij,tjk,lk->til", rotation, sig, rotation)
    strain_local = 0.5 * (du_local + np.transpose(du_local, (0, 2, 1)))
    w = 0.5 * np.einsum("tij,tij->t", sig_local, strain_local)

    d = _constitutive(np, np.float64(e), np.float64(nu), plane)
    strain_voigt = np.column_stack([du[:, 0, 0], du[:, 1, 1], du[:, 0, 1] + du[:, 1, 0]])
    exterior = _exterior_edges(triangles)
    edge_local = local[exterior]                                             # (E, 2, 2)
    # a crack face: an exterior edge behind the tip within _FACE of the tip's element size of the crack
    # line, so that a thin notch (the faces a small distance apart) counts as a crack
    on_ray = (np.all(np.abs(edge_local[:, :, 1]) <= _FACE * tip_size, axis=1)
              & np.all(edge_local[:, :, 0] <= 0.0, axis=1))
    shear = e / (2 * (1 + nu))
    kappa = _kappa(nu, plane)
    effective = e if plane == "stress" else e / (1 - nu * nu)

    j_values, k1_values, k2_values = [], [], []
    for r_in, r_out in rings:
        if not (r_in > tip_size):
            raise ValueError(f"annulus ({r_in:g}, {r_out:g}): r_in must exceed the largest edge of the triangles "
                             f"at the tip ({tip_size:g} m)")
        if not (r_out > r_in):
            raise ValueError(f"annulus ({r_in:g}, {r_out:g}): r_out must exceed r_in")
        q = np.clip((r_out - radius) / (r_out - r_in), 0.0, 1.0)
        inside = (q[triangles] > 0).any(axis=1)                              # every triangle of the disc r < r_out
        support_nodes = q > 0
        # the annulus may meet the boundary only along the crack faces
        touching = support_nodes[exterior].any(axis=1)
        if np.any(touching & ~on_ray):
            raise ValueError(f"annulus ({r_in:g}, {r_out:g}) reaches a boundary that is not a crack face "
                             "(make r_out smaller)")
        # the slit: crack-face edges on both sides cover the ray up to r_out
        faces = exterior[touching & on_ray]
        sides = []
        for edge in faces:
            owner = np.flatnonzero(np.isin(triangles, edge).sum(axis=1) == 2)
            centroid = local[triangles[owner[0]]].mean(axis=0)
            sides.append(np.sign(centroid[1]))
        sides = np.array(sides)
        covered = []
        for side in (1.0, -1.0):
            chosen = faces[sides == side] if len(faces) else faces
            span = np.clip(-local[chosen][:, :, 0], 0.0, r_out) if len(chosen) else np.zeros((0, 2))
            covered.append(float(np.abs(span[:, 0] - span[:, 1]).sum()))
        if min(covered) < r_out * (1 - 1e-9):
            raise ValueError(f"annulus ({r_in:g}, {r_out:g}): no slit behind the tip up to r_out (the two crack "
                             "faces must be boundary edges with distinct nodes)")
        # one homogeneous material, as given: stress = D(E, nu) strain on every triangle inside r_out
        # Regions are not counted: a slit mesh is often two regions of one material. The material is
        # checked instead: every triangle inside r_out must have the given E, nu and plane.
        scale = max(float(np.abs(stress[inside]).max()), np.finfo(float).tiny)
        mismatch = float(np.abs(stress[inside] - strain_voigt[inside] @ d.T).max())
        if not mismatch <= _CONSISTENT * scale:
            raise ValueError(f"annulus ({r_in:g}, {r_out:g}): the result's stress is not the given youngs_modulus, "
                             f"poisson_ratio and plane times its strain (relative {mismatch / scale:.2e}): another "
                             "material, a thermal strain or another plane")
        if body_force_density is not None:
            centroids = nodes[triangles[inside]].mean(axis=1)
            force = (np.asarray(body_force_density(centroids), dtype=float) if callable(body_force_density)
                     else np.broadcast_to(np.asarray(body_force_density, dtype=float), centroids.shape))
            if np.any(force != 0):
                raise ValueError(f"annulus ({r_in:g}, {r_out:g}): a body force acts inside r_out (J needs none)")
        if traction is not None:
            face_set = {tuple(edge) for edge in faces.tolist()}
            for tag, value in dict(traction).items():
                tagged = {tuple(sorted(edge)) for edge in np.asarray(mesh.boundary_edges.get(tag, ()), int).reshape(-1, 2).tolist()}
                if tagged & face_set and (callable(value) or np.any(np.asarray(value, dtype=float) != 0)):
                    raise ValueError(f"annulus ({r_in:g}, {r_out:g}): traction {tag!r} acts on a crack face inside "
                                     "r_out (J needs traction-free faces)")

        dq = np.einsum("ta,tad->td", q[triangles], grad)                     # (T, 2) global
        active = np.flatnonzero(np.any(dq != 0, axis=1))
        dq_local = dq[active] @ rotation.T
        s, g, a = sig_local[active], du_local[active], area[active]
        # J: (sigma_ij du_i/dx1 - W delta_1j) dq/dxj, one point per triangle
        flux = np.einsum("tij,ti->tj", s, g[:, :, 0])
        flux[:, 0] -= w[active]
        j_values.append(float(np.sum(a * np.einsum("tj,tj->t", flux, dq_local))))
        # interaction integrals at Dunavant points, in tip coordinates
        points = np.einsum("qa,tad->tqd", _BARY, local[triangles[active]]).reshape(-1, 2)
        sv = s.reshape(len(active), 4)
        k = []
        for mode in (1, 2):
            aux_stress = _williams_stress(points, mode=mode, stress_intensity=1.0)
            aux_strain = _compliance_strain(aux_stress, e, nu, plane)
            aux_du1 = _williams_gradient_x1(points, mode, shear, kappa)
            fe_s = np.repeat(sv, len(_WEIGHTS), axis=0)                    # [s11, s12, s21, s22]
            fe_du1 = np.repeat(g[:, :, 0], len(_WEIGHTS), axis=0)          # du_i/dx1
            sx = np.column_stack([fe_s[:, 0], fe_s[:, 1]])                  # sigma_1j
            sy = np.column_stack([fe_s[:, 2], fe_s[:, 3]])                  # sigma_2j
            # sigma_ij du^aux_i/dx1 for j = 1, 2
            term1 = aux_du1[:, :1] * sx + aux_du1[:, 1:] * sy
            aux_x = np.column_stack([aux_stress[:, 0], aux_stress[:, 2]])
            aux_y = np.column_stack([aux_stress[:, 2], aux_stress[:, 1]])
            term2 = fe_du1[:, :1] * aux_x + fe_du1[:, 1:] * aux_y
            mutual = fe_s[:, 0] * aux_strain[:, 0] + fe_s[:, 3] * aux_strain[:, 1] + fe_s[:, 1] * aux_strain[:, 2]
            integrand = term1 + term2
            integrand[:, 0] -= mutual
            weights = (a[:, None] * _WEIGHTS[None, :]).reshape(-1)
            dq_points = np.repeat(dq_local, len(_WEIGHTS), axis=0)
            value = float(np.sum(weights * np.einsum("pj,pj->p", integrand, dq_points)))
            k.append(effective * value / 2)
        k1_values.append(k[0])
        k2_values.append(k[1])
    k1, k2 = np.array(k1_values), np.array(k2_values)
    return CrackTipResult(np.array(j_values), k1, k2, (k1 * k1 + k2 * k2) / effective, rings.copy(), plane,
                          body_force_density is not None or traction is not None)
