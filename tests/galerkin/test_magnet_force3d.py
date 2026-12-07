# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D permanent magnets and magnetic force: registered gates that were met, at the coarse end.

Registered before any code (the pre-registration, 2026-12-07, with its mesh-definition supplement:
numbers as repr(round(x, 12)), -clmax = h_out). Full series in docs/packages/galerkin/magnetostatics_3d.md
(permanent magnets and force); criteria not met are asserted in test_magnet_force3d_registered.py,
kept out of batches.
"""
import numpy as np
import pytest
from scipy.constants import mu_0

from galerkin.core.tets import tet_gradients
from galerkin.magnetostatics import FrohlichBH
from galerkin.magnetostatics3d import magnetic_force_3d, region_permeability, solve_magnetostatics_3d
from galerkin.mesh3d import Mesh3D
from magnetostatics3d_cases import (dipole_force, dipole_vector_potential, gmsh_command, magnet_spheres_mesh,
                                    magnet_surface_load, sphere_moment)

needs_gmsh = pytest.mark.skipif(gmsh_command() is None, reason="gmshio or Gmsh not found")
A_R, BR = 0.1, np.array([0.0, 0.0, 1.2])
M = sphere_moment(A_R, BR)
ALL = ["x0", "x1", "y0", "y1", "z0", "z1"]


def _p1():
    mesh = magnet_spheres_mesh([(0, 0, 0)], A_R, (-.3, -.3, -.3), (.3, .3, .3), 1.0)
    r = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)), flux_walls=ALL,
                                wall_vector_potential=dipole_vector_potential(M, (0, 0, 0)),
                                permanent_magnet={"sphere0": (BR, 1.0)})
    return mesh, r


@needs_gmsh
def test_magnet_sphere_field_and_load_paths():
    """P1 at s = 1: mean B_z inside within 3e-2 of 2 B_r/3 (record -2.29e-2; finest -6.6e-3); the
    magnet load equals the independent surface-current integral (M x n on the faceted surface) to
    1e-12 (record 2.9e-15); the load is compatible (record 3.2e-16)."""
    mesh, r = _p1()
    _, vol = tet_gradients(mesh)
    inside = mesh.regions == 0
    mean = np.sum(vol[inside] * r.magnetic_flux_density[inside, 2]) / vol[inside].sum()
    assert abs(mean / (2 * BR[2] / 3) - 1) <= 3e-2
    surface = magnet_surface_load(r.space, inside, BR / mu_0)
    assert np.abs(surface - r.magnet_load).max() <= 1e-12 * np.abs(r.magnet_load).max()
    assert r.compatibility <= 1e-12


@needs_gmsh
def test_two_spheres_force_and_virtual_work():
    """P2 at s = 1: the force on sphere 2 within 1e-1 of the dipole formula (record -6.5e-2 / -3.5e-2
    for the 0.03 / 0.06 m shells; finest -9.2e-3 / -6.0e-3), and the shell force and moment equal to
    the central difference of the discrete functional under the shell motion (translation; rotation
    turning the body's magnetisation with it), steps 1e-4 a and 5e-5 a with Richardson, to 1e-6
    (records 2.5e-9 and 5.6e-8)."""
    c2 = (0, 0, 0.35)
    mesh = magnet_spheres_mesh([(0, 0, 0), c2], A_R, (-.3, -.3, -.3), (.3, .3, .65), 1.0)
    A1, A2 = dipole_vector_potential(M, (0, 0, 0)), dipole_vector_potential(M, c2)
    kw = dict(flux_walls=ALL, wall_vector_potential=lambda p: A1(p) + A2(p),
              permanent_magnet={"sphere0": (BR, 1.0), "sphere1": (BR, 1.0)})
    J = np.zeros((mesh.num_tets, 3))
    r = solve_magnetostatics_3d(mesh, current_density=J, **kw)
    origin = np.array(c2)
    f = magnetic_force_3d(r, body="sphere1", thickness=0.03, moment_origin=origin)
    ref = dipole_force(M, (0, 0, 0), M, c2)
    assert abs(f.force[2] / ref[2] - 1) <= 1e-1
    g = np.asarray(f.shell_weight)

    def functional(nodes, mags):
        m2 = Mesh3D(nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names,
                    tagged_faces=mesh.tagged_faces)
        rr = solve_magnetostatics_3d(m2, current_density=J, **dict(kw, permanent_magnet=mags))
        return rr.magnetic_energy - rr.source_work

    fd_force, fd_moment = [], []
    for k in range(3):
        for kind, out in (("force", fd_force), ("moment", fd_moment)):
            D = {}
            for d in (1e-4 * A_R, 5e-5 * A_R):
                vals = []
                for sgn in (1, -1):
                    nodes = mesh.nodes.copy()
                    mags = dict(kw["permanent_magnet"])
                    if kind == "force":
                        nodes[:, k] += sgn * d * g
                        step = d
                    else:
                        w = np.eye(3)[k] * sgn * d / A_R
                        rel = nodes - origin
                        nodes = nodes + g[:, None] * np.cross(np.broadcast_to(w, rel.shape), rel)
                        mags["sphere1"] = (BR + np.cross(w, BR), 1.0)
                        step = d / A_R
                    vals.append(functional(nodes, mags))
                D[d] = -(vals[0] - vals[1]) / (2 * step)
            out.append((4 * D[5e-5 * A_R] - D[1e-4 * A_R]) / 3)
    assert np.abs(np.array(fd_force) - f.force).max() <= 1e-6 * np.abs(f.force).max()
    assert np.abs(np.array(fd_moment) - f.moment).max() <= 1e-6 * np.abs(f.moment).max()


@needs_gmsh
def test_torque_in_a_uniform_field():
    """P4 at s = 1: the moment within 2e-2 of m x B0 (record -1.39e-2 at s = 1;
    finest -3.7e-3 / -3.6e-3), the two shells agreeing to 2e-2 (record 1.7e-5) and the force
    below 1e-2 |tau|/a (record 3.4e-4)."""
    B0 = np.array([0.5, 0.0, 0.0])
    mesh = magnet_spheres_mesh([(0, 0, 0)], A_R, (-.3, -.3, -.3), (.3, .3, .3), 1.0)
    A1 = dipole_vector_potential(M, (0, 0, 0))
    r = solve_magnetostatics_3d(mesh, current_density=np.zeros((mesh.num_tets, 3)), flux_walls=ALL,
                                wall_vector_potential=lambda p: 0.5 * np.cross(np.broadcast_to(B0, p.shape), p) + A1(p),
                                permanent_magnet={"sphere0": (BR, 1.0)})
    tau = np.cross(M, B0)
    f1 = magnetic_force_3d(r, body="sphere0", thickness=0.03)
    f2 = magnetic_force_3d(r, body="sphere0", thickness=0.06)
    assert abs(f1.moment[1] / tau[1] - 1) <= 2e-2      # bound of the registered final error
    assert abs(f1.moment[1] - f2.moment[1]) <= 2e-2 * abs(tau[1])
    assert np.abs(f1.force).max() <= 1e-2 * abs(tau[1]) / A_R


@needs_gmsh
def test_refusals():
    mesh, r = _p1()
    J = np.zeros((mesh.num_tets, 3))
    with pytest.raises(ValueError, match="cannot be combined"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=ALL, permanent_magnet={"sphere0": (BR, 1.0)},
                                magnetic_material={"sphere0": FrohlichBH(initial_relative_permeability=100.0,
                                                                         saturation_flux_density=1.0)})
    with pytest.raises(ValueError, match="both a relative_permeability"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=ALL, permanent_magnet={"sphere0": (BR, 1.0)},
                                relative_permeability=region_permeability(mesh, {"sphere0": 2.0}))
    with pytest.raises(ValueError, match="three components"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=ALL, permanent_magnet={"sphere0": (BR[:2], 1.0)})
    with pytest.raises(ValueError, match="real"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=ALL, permanent_magnet={"sphere0": (BR * 1j, 1.0)})
    with pytest.raises(ValueError, match="positive scalar"):
        solve_magnetostatics_3d(mesh, current_density=J, flux_walls=ALL, permanent_magnet={"sphere0": (BR, 0.0)})
    with pytest.raises(ValueError, match="outer boundary"):
        magnetic_force_3d(r, body="sphere0", thickness=0.25)
    with pytest.raises(ValueError, match="thickness"):
        magnetic_force_3d(r, body="sphere0", thickness=0.0)
    # a shell that reaches the other magnet is not vacuum
    c2 = (0, 0, 0.35)
    two = magnet_spheres_mesh([(0, 0, 0), c2], A_R, (-.3, -.3, -.3), (.3, .3, .65), 1.0)
    A1, A2 = dipole_vector_potential(M, (0, 0, 0)), dipole_vector_potential(M, c2)
    r2 = solve_magnetostatics_3d(two, current_density=np.zeros((two.num_tets, 3)), flux_walls=ALL,
                                 wall_vector_potential=lambda p: A1(p) + A2(p),
                                 permanent_magnet={"sphere0": (BR, 1.0), "sphere1": (BR, 1.0)})
    with pytest.raises(ValueError, match="vacuum"):
        magnetic_force_3d(r2, body="sphere0", thickness=0.17)
