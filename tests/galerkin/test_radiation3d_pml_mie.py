# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Scattering by a perfectly conducting sphere with a Cartesian perfectly matched layer against the Mie series:
criteria M1p-M3p of docs/packages/galerkin/radiation3d.md (Perfectly matched layer), registered before the layer
was written.

As case M of test_radiation3d_mie.py (sphere a = 1/(2 pi) m, ka = 1, incident x_hat exp(i k0 z) V/m, size a/5
within 0.05 m of the sphere rising linearly to 0.1 m at 0.25 m, S = centroid radius < 0.3 m), but the outer
boundary is the box [-(h + d), h + d]^3 with a conforming inner box of half side h, d = 0.3 m of layer on all
six sides (continuous normal-incidence reflection 1e-6) and perfectly conducting outer faces. Baseline (outer
absorbing sphere, C32): best e = 3.46e-2 and sigma error 3.20e-2 at R_out = 0.9 m.

M1p-M3p registered, not met (2026-12-19): e = 7.72e-2 and sigma error 1.43e-1 at h = 0.45 m, e = 6.75e-2 and
sigma error 5.64e-2 at h = 0.6 m. The registered inequalities are printed, not asserted; the verdicts stay
"not met". The measured values are asserted as a post hoc pin (MIE_PIN), not the gates.
"""
from functools import lru_cache

import numpy as np
import pytest

from galerkin.mesh3d import Mesh3D
from galerkin.maxwell3d import PMLBox, _factor
from galerkin.radiation3d import _edge_current_system, far_field_pattern_3d
from galerkin import _maxwell3d_pml

import mie_pec_series
from magnetostatics3d_cases import gmsh_command, outward_faces, run_geo
from radiation3d_cases import C0, ETA0, FREQUENCY, K0, relative_l2, sphere_grid
from test_radiation3d_mie import HUYGENS, RADIUS, canonical_sha256, incident_line_integrals

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")

GRID, WEIGHTS = sphere_grid(16, 32)
THICKNESS = 0.3
SIDES = ("x0", "x1", "y0", "y1", "z0", "z1")


@lru_cache(maxsize=None)
def box_shell_mesh(half, near=RADIUS / 5, far=0.1):
    a, outer = RADIUS, half + THICKNESS
    geo = f"""SetFactory("OpenCASCADE");
Box(1) = {{{-outer!r},{-outer!r},{-outer!r},{2 * outer!r},{2 * outer!r},{2 * outer!r}}};
Box(2) = {{{-half!r},{-half!r},{-half!r},{2 * half!r},{2 * half!r},{2 * half!r}}};
Sphere(3) = {{0,0,0,{a!r}}};
BooleanDifference(4) = {{ Volume{{1}}; Delete; }}{{ Volume{{2}}; }};
BooleanDifference(5) = {{ Volume{{2}}; Delete; }}{{ Volume{{3}}; Delete; }};
BooleanFragments{{ Volume{{4, 5}}; Delete; }}{{}}
Physical Volume("air") = {{Volume{{:}}}};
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
    return Mesh3D(p, raw.tets, tagged_faces={"sphere": faces[radius < 2 * a], "outer": faces[radius >= 2 * a]})


def layer(half):
    rate = 3.0 * C0 * np.log(1e6) / (2.0 * THICKNESS)
    return PMLBox(lower_corner_position=(-half,) * 3, upper_corner_position=(half,) * 3,
                  pml_thickness={s: THICKNESS for s in SIDES}, pml_absorption_rate={s: rate for s in SIDES})


@lru_cache(maxsize=None)
def scatter(half, near=RADIUS / 5, far=0.1):
    mesh = box_shell_mesh(half, near, far)
    eps = np.ones(mesh.num_tets, dtype=complex)
    pml = _maxwell3d_pml.Layer(mesh, layer(half), eps)
    space, system, fixed = _edge_current_system(mesh, K0, eps, (), pml)
    from galerkin.core.spaces import edge_ids
    sphere = np.asarray(mesh.tagged_faces["sphere"])
    on_sphere = np.zeros(space.num_edges, dtype=bool)
    on_sphere[edge_ids(space, np.concatenate([sphere[:, [0, 1]], sphere[:, [0, 2]], sphere[:, [1, 2]]]))] = True
    x = np.zeros(space.num_edges, dtype=complex)
    x[on_sphere] = -incident_line_integrals(mesh, space.edges[on_sphere])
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
    print(f"Mp h={half} near={near:.4f} far={far}: tets {mesh.num_tets} edges {space.num_edges} "
          f"hash {canonical_sha256(mesh)[:16]} e={e:.4e} sigma rel={abs(sigma - sigma_mie) / sigma_mie:.4e} "
          f"sigma_ext/sigma={sigma_ext / sigma:.4f}")
    return e, abs(sigma - sigma_mie) / sigma_mie, far_field.far_field[:-1]


@needs_gmsh
@pytest.mark.slow
def test_m1p_m2p_m3p():
    e45, s45, f45 = scatter(0.45)
    e60, s60, f60 = scatter(0.6)
    print(f"reported: far fields h = 0.45 vs 0.6 relative L2 {relative_l2(f45, f60, WEIGHTS):.3e}")
    for name, value, gate in (("M1p e(0.45)", e45, 3.46e-2), ("M2p sigma(0.45)", s45, 3.20e-2),
                              ("M3p e(0.6)", e60, 3.46e-2), ("M3p sigma(0.6)", s60, 3.20e-2)):
        verdict = "met" if value <= gate else "registered, not met"
        print(f"{name} = {value:.4e}, gate {gate:.2e}: {verdict} (printed, not asserted)")
    measured = {"e45": e45, "s45": s45, "e60": e60, "s60": s60}
    for key, value in measured.items():                                                # post hoc pin, not M1p-M3p
        assert value == pytest.approx(MIE_PIN[key], rel=1e-3)


#: post hoc pin of the measured values, not the M1p-M3p gates (Gmsh 4.15.2, Linux, 2026-12-19); relative tolerance
#: 1e-3 because the unstructured mesh comes from Gmsh, whose output may differ by platform in the last digits
MIE_PIN = {"e45": 7.7247e-02, "s45": 1.4325e-01, "e60": 6.7464e-02, "s60": 5.6437e-02}
