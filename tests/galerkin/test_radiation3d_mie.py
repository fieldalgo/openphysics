# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Scattering by a perfectly conducting sphere (case M) through galerkin.radiation3d against the Mie series:
criteria M1-M3 of docs/packages/galerkin/radiation3d.md (Validation), registered before the code was measured.

Sphere radius a = 1/(2 pi) m (ka = 1), incident x_hat exp(i k0 z) V/m, wavelength 1 m. Gmsh (the pinned
wheel) meshes the ball of radius R_out minus the ball a: size a/5 on the sphere up to 0.05 m from it, rising
linearly to 0.1 m at 0.25 m. Outer sphere absorbing, inner sphere a perfect conductor. Scattered-field
unknown: on the sphere's edges x_e = -int_e E_inc . dl (closed form). The operator is the edge-current
solve's (the maxwell3d matrix without ports). S: tetrahedra with centroid radius < 0.3 m. The analytical
reference is mie_pec_series.py (checked against stored miepython values in test_reference_mie_pec.py).
"""
import hashlib
from functools import lru_cache

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D
from galerkin.maxwell3d import _factor
from galerkin.radiation3d import _edge_current_system, far_field_pattern_3d

import mie_pec_series
from magnetostatics3d_cases import gmsh_command, outward_faces, run_geo
from radiation3d_cases import ETA0, FREQUENCY, K0, relative_l2, sphere_grid

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")

RADIUS = 1.0 / (2.0 * np.pi)
HUYGENS = 0.3
GRID, WEIGHTS = sphere_grid(16, 32)


def canonical_sha256(mesh):
    """Order-free mesh hash: per tet vertices sorted by (x, y, z), rows sorted, (T, 12) float64 C-order."""
    p = mesh.nodes[mesh.tets]
    keys = np.lexsort((p[:, :, 2], p[:, :, 1], p[:, :, 0]), axis=1)
    rows = np.take_along_axis(p, keys[:, :, None], axis=1).reshape(-1, 12)
    rows = rows[np.lexsort(rows.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(rows, dtype=np.float64).tobytes()).hexdigest()


@lru_cache(maxsize=None)
def shell_mesh(outer, near=RADIUS / 5, far=0.1):
    a = RADIUS
    geo = f"""SetFactory("OpenCASCADE");
Sphere(1) = {{0,0,0,{outer!r}}}; Sphere(2) = {{0,0,0,{a!r}}};
BooleanDifference(3) = {{ Volume{{1}}; Delete; }}{{ Volume{{2}}; Delete; }};
Physical Volume("air") = {{3}};
e = {a * 1.01!r};
inner() = Surface In BoundingBox{{-e,-e,-e,e,e,e}};
Field[1] = Distance; Field[1].SurfacesList = {{inner()}}; Field[1].Sampling = 60;
Field[2] = Threshold; Field[2].InField = 1; Field[2].SizeMin = {near!r}; Field[2].SizeMax = {far!r};
Field[2].DistMin = 0.05; Field[2].DistMax = 0.25;
Background Field = 2;
Mesh.MeshSizeExtendFromBoundary = 0; Mesh.MeshSizeFromPoints = 0; Mesh.MeshSizeFromCurvature = 0;
"""
    raw = run_geo(geo, far)
    p = raw.nodes
    faces = outward_faces(p, raw.tets)
    radius = np.linalg.norm(p[faces].mean(axis=1), axis=1)
    middle = 0.5 * (a + outer)
    return Mesh3D(p, raw.tets, tagged_faces={"sphere": faces[radius < middle], "outer": faces[radius >= middle]})


def incident_line_integrals(mesh, edges):
    """int_e x_hat exp(i k0 z) . dl along edges (low -> high), closed form."""
    a = mesh.nodes[edges[:, 0]]
    d = mesh.nodes[edges[:, 1]] - a
    beta = K0 * d[:, 2]
    small = np.abs(beta) < 1e-8
    safe = np.where(small, 1.0, beta)
    shape = np.where(small, 1.0 + 0.5j * beta, (np.exp(1j * safe) - 1.0) / (1j * safe))
    return d[:, 0] * np.exp(1j * K0 * a[:, 2]) * shape


@lru_cache(maxsize=None)
def scatter(outer, near=RADIUS / 5, far=0.1):
    mesh = shell_mesh(outer, near, far)
    space, system, fixed = _edge_current_system(mesh, K0, np.ones(mesh.num_tets, dtype=complex), ("outer",))
    x = np.zeros(space.num_edges, dtype=complex)
    x[fixed] = -incident_line_integrals(mesh, space.edges[fixed])
    free = np.flatnonzero(~fixed)
    matrix = system.tocsr()
    rhs = -(matrix[free][:, np.flatnonzero(fixed)] @ x[fixed])
    x[free] = _factor(matrix, free, (mesh.nodes[space.edges].mean(axis=1), None)).solve(rhs)
    enclosed = np.linalg.norm(mesh.nodes[mesh.tets].mean(axis=1), axis=1) < HUYGENS
    far_field = far_field_pattern_3d(mesh, x, frequency=FREQUENCY, enclosed=enclosed,
                                     directions=np.concatenate([GRID, [[0.0, 0.0, 1.0]]]))
    exact = mie_pec_series.far_field(K0, RADIUS, far_field.directions)
    e = relative_l2(far_field.far_field[:-1], exact[:-1], WEIGHTS)
    sigma_mie = mie_pec_series.scattering_efficiency(K0 * RADIUS) * np.pi * RADIUS ** 2
    sigma = 2.0 * ETA0 * far_field.radiated_power
    sigma_ext = 4.0 * np.pi / K0 * float(np.imag(far_field.far_field[-1, 0]))         # optical theorem (reported)
    print(f"M R_out={outer} near={near:.4f} far={far}: tets {mesh.num_tets} edges {space.num_edges} "
          f"hash {canonical_sha256(mesh)[:16]} e={e:.4e} sigma rel={abs(sigma - sigma_mie) / sigma_mie:.4e} "
          f"sigma_ext/sigma={sigma_ext / sigma:.4f}")
    return e, abs(sigma - sigma_mie) / sigma_mie


@needs_gmsh
@pytest.mark.slow
def test_m1_m2_far_boundary():
    e, sigma = scatter(0.9)
    assert e <= 1.0e-1                                                                 # M1
    assert sigma <= 1.0e-1                                                             # M2


@needs_gmsh
@pytest.mark.slow
def test_m3_boundary_distance():
    e = {outer: scatter(outer)[0] for outer in (0.5, 0.7, 0.9)}
    print("M monotone 0.5 > 0.7 > 0.9:", e[0.5] > e[0.7] > e[0.9], e)
    assert e[0.9] <= 0.8 * e[0.5]                                                      # M3


@needs_gmsh
@pytest.mark.slow
def test_m_refinement_reported():
    # reported only: R_out = 0.7 with sizes (a/4, 0.125) and (a/6, 0.083)
    for near, far in ((RADIUS / 4, 0.125), (RADIUS / 6, 0.083)):
        scatter(0.7, near, far)
