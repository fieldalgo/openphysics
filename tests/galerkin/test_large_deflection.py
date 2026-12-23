# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.large_deflection against the finite-deformation solver on the same mesh."""
import numpy as np
import pytest

from galerkin import large_deflection
from galerkin.elasticity import solve_elasticity
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.hyperelasticity3d import solve_hyperelastic_3d
from galerkin.large_deflection import LargeDeflection, estimate_large_deflection
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh

MATERIAL = {"youngs_modulus": 1.0, "poisson_ratio": 0.3}


def large_deflection_ratio(*args, **more):
    found = estimate_large_deflection(*args, **more)
    assert found.second_solve
    return found.ratio


def strip(rise=0.0, right=(0, 1, 2)):
    """20 x 1 x 1 in plane strain, held at both ends (at the right in the components ``right``); ``rise`` bows it up."""
    mesh = box_mesh(20.0, 1.0, 1.0, 40, 1, 4)
    x = mesh.nodes.copy()
    x[:, 2] += rise*4*x[:, 0]/20*(1 - x[:, 0]/20)
    mesh = Mesh3D(x, mesh.tets, tagged_faces=mesh.tagged_faces)
    sides = {"x0": (0, 1, 2), "x1": right, "y0": (1,), "y1": (1,)}
    return mesh, {(int(n), c): 0.0 for tag, cs in sides.items() for n in np.unique(mesh.tagged_faces[tag]) for c in cs}


@pytest.mark.parametrize("rise, right, load, true", [
    (0, (0, 1, 2), -1e-4, .96), (0, (0, 1, 2), -4e-4, .71), (0, (1, 2), -1e-4, .96),
    (1.5, (0, 1, 2), -2e-4, 1.31), (1.5, (0, 1, 2), 8e-4, .64)])
def test_against_large_deformation(rise, right, load, true):
    """A strip that stretches, one whose end slides in, and a shallow arch pushed down and pulled up."""
    mesh, held = strip(rise, right)
    traction = {"z1": np.array([0, 0, load])}
    linear = solve_elasticity_3d(mesh, prescribed_displacement=held, traction=traction, **MATERIAL).displacement
    large = solve_hyperelastic_3d(mesh, prescribed_displacement=held, traction=traction, load_steps=4, **MATERIAL).displacement
    ratio = np.abs(np.asarray(large)).max()/np.abs(linear).max()
    assert ratio == pytest.approx(true, abs=.01)
    assert large_deflection_ratio(mesh, linear, prescribed_displacement=held, **MATERIAL) == pytest.approx(ratio, abs=.02)


def test_triangles_agree_with_tetrahedra():
    """Plane strain; both meshes have 4 cells through the thickness, and the ratio is compared at the same deflection."""
    mesh, held = strip()
    solid = np.asarray(solve_elasticity_3d(mesh, prescribed_displacement=held, traction={"z1": np.array([0, 0, -4e-4])}, **MATERIAL).displacement)
    flat = rectangle_mesh(20.0, 1.0, 80, 4)
    ends = {(int(n), c): 0.0 for t in ("left", "right") for n in np.unique(flat.boundary_edges[t]) for c in (0, 1)}
    plane = np.asarray(solve_elasticity(flat, plane="strain", prescribed_displacement=ends, traction={"top": (0, -4e-4)}, **MATERIAL).displacement)
    plane = plane*np.abs(solid).max()/np.abs(plane).max()
    regions = Mesh3D(mesh.nodes, mesh.tets, tagged_faces=mesh.tagged_faces, regions=(mesh.nodes[mesh.tets].mean(axis=1)[:, 0] > 7).astype(int),
                     region_names=["a", "b"])
    one = large_deflection_ratio(mesh, solid, prescribed_displacement=held, **MATERIAL)
    assert large_deflection_ratio(flat, plane, plane="strain", prescribed_displacement=ends, **MATERIAL) == pytest.approx(one, abs=.02)
    assert large_deflection_ratio(regions, solid, prescribed_displacement=held, youngs_modulus={"a": 1.0, "b": 1.0},
                                  poisson_ratio={"a": .3, "b": .3}) == pytest.approx(one, rel=1e-9)


def test_when_the_second_solve_is_made(monkeypatch):
    """Not for a small deflection, nor at rest, nor below a third of 2 volume/surface; not above the bound on unknowns."""
    mesh, held = strip()
    u = np.asarray(solve_elasticity_3d(mesh, prescribed_displacement=held, traction={"z1": np.array([0, 0, -4e-4])}, **MATERIAL).displacement)
    estimate = lambda shape: estimate_large_deflection(mesh, shape, prescribed_displacement=held, **MATERIAL)       # noqa: E731
    assert large_deflection._thickness(mesh.nodes, mesh.tets) == pytest.approx(2*20/82)
    monkeypatch.setattr(large_deflection, "_relaxed", None)
    assert estimate(u/400) == estimate(0*u) == LargeDeflection(1.0, False)
    monkeypatch.setattr(large_deflection, "LEAST_DEFLECTION", 10)
    assert estimate(u) == LargeDeflection(1.0, False)
    monkeypatch.setattr(large_deflection, "LEAST_DEFLECTION", 1/3)
    monkeypatch.setattr(large_deflection, "UNKNOWNS", 100)
    assert estimate(u) == LargeDeflection(None, False)
    with pytest.raises(ValueError, match="must be zero"):
        estimate_large_deflection(mesh, u, prescribed_displacement={(0, 0): 1.0}, **MATERIAL)
