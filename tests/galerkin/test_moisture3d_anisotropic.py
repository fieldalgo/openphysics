# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Moisture diffusion with a different coefficient along each material axis.

Registered before the implementation (2026-12-23): F1, D I is D (1e-12); F4, uptake of a cube from all six faces against
the product of three one-dimensional series, L2 <= 1 % at 1e4 and 5e4 s; F5, the turned mesh and axes give the same
answer (1e-11); F8, the refusals. The independent assembly (F6) is in ``test_crosscheck_skfem_moisture3d.py``."""
import numpy as np
import pytest

from galerkin.anisotropic_material import principal_tensor
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.moisture3d import solve_steady_moisture_3d, solve_transient_moisture_3d
from refsol import moisture as ref
from tensor_conductivity3d_cases import AXES, face, l2_error, two_regions

HALF, PRINCIPAL = 0.5e-3, (4e-12, 2e-12, 1e-12)
TIMES = np.arange(0.0, 5e4 + 1, 250.0)


def close(got, want, tolerance):
    assert np.max(np.abs(got - want)) <= tolerance * np.max(np.abs(want))


def octant():
    """An eighth of the 1 mm cube, its three outer faces at x, y, z = HALF; and the nodes on them."""
    mesh = box_mesh(HALF, HALF, HALF, 16, 16, 16)
    return mesh, np.flatnonzero((mesh.nodes == HALF).any(axis=1)).tolist()


def uptake(mesh, nodes, tensor):
    return solve_transient_moisture_3d(mesh, diffusion_coefficient=tensor, saturated_moisture_concentration=4.0, time=TIMES,
                                       initial_relative_humidity=0.0, prescribed_relative_humidity=dict.fromkeys(nodes, 1.0))


def series(points, time):
    """1 minus the product of the dry parts 1 - w along x, y and z; each w is exposed at HALF and sealed at 0."""
    dry = 1.0
    for x, d in zip(points.T, PRINCIPAL):
        w, _curvature = ref.one_sided_uptake(HALF - x, thickness=HALF, diffusion_coefficient=d, time=time, strain=0.0)
        dry = dry * (1 - w)
    return 1 - dry


def test_f4_f5_uptake_of_a_cube_and_of_the_turned_one():
    mesh, nodes = octant()
    result = uptake(mesh, nodes, principal_tensor(principal_values=PRINCIPAL))
    for time in (1e4, 5e4):
        k = int(np.flatnonzero(TIMES == time)[0])
        assert l2_error(mesh, result.relative_humidity[k], lambda points: series(points, time)) <= 0.01
    turned = Mesh3D(mesh.nodes @ AXES.T, mesh.tets)
    again = uptake(turned, nodes, principal_tensor(principal_values=PRINCIPAL, orientation=AXES))
    close(again.relative_humidity, result.relative_humidity, 1e-11)
    close(again.moisture_mass, result.moisture_mass, 1e-11)


def test_f1_a_scalar_times_the_identity_is_the_scalar():
    mesh = two_regions(5, 1e-3)
    held = {**face(mesh, 2, 0.0, 0.1), **face(mesh, 2, 1e-3, 0.85)}
    d, saturated = {"a": 1e-12, "b": 3e-12}, {"a": 4.0, "b": 10.0}
    for tensor in ({n: v * np.eye(3) for n, v in d.items()}, {"a": 1e-12, "b": 3e-12 * np.eye(3)}):
        data = dict(saturated_moisture_concentration=saturated, prescribed_relative_humidity=held)
        plain, got = (solve_steady_moisture_3d(mesh, diffusion_coefficient=v, **data) for v in (d, tensor))
        close(got.relative_humidity, plain.relative_humidity, 1e-12)
        data.update(time=[0.0, 1e4, 5e4], initial_relative_humidity=0.1)
        plain, got = (solve_transient_moisture_3d(mesh, diffusion_coefficient=v, **data) for v in (d, tensor))
        close(got.relative_humidity, plain.relative_humidity, 1e-12)
    # a die takes no coefficient, a tensor neither
    data["saturated_moisture_concentration"] = {"b": 10.0}
    data["prescribed_relative_humidity"] = face(mesh, 2, 1e-3, 0.85)
    plain, got = (solve_transient_moisture_3d(mesh, diffusion_coefficient={"b": v}, impermeable_regions=["a"], **data)
                  for v in (3e-12, 3e-12 * np.eye(3)))
    close(got.relative_humidity, plain.relative_humidity, 1e-12)


@pytest.mark.parametrize("value,words", [
    (np.ones((2, 3)), r"diffusion_coefficient must be a scalar or have shape \(3, 3\)"),
    (1e-12 * (np.eye(3) + 1e-9 * np.eye(3, k=1)), r"diffusion_coefficient must be symmetric: entry .* m\^2/s"),
    (np.diag([1e-12, 1e-12, -1e-12]), "diffusion_coefficient must be positive definite"),
    ({"a": np.eye(3), "b": 0.0}, r"diffusion_coefficient\['b'\] must be > 0.*impermeable_regions"),
    ({"a": np.eye(3), "b": np.zeros((3, 3))}, r"diffusion_coefficient\['b'\] must be positive definite"),
    ({"a": np.eye(3)}, "diffusion_coefficient regions must match.*missing")])
def test_f8_refusals(value, words):
    mesh = two_regions(2)
    with pytest.raises(ValueError, match=words):
        solve_steady_moisture_3d(mesh, diffusion_coefficient=value, saturated_moisture_concentration=1.0,
                                 prescribed_relative_humidity=face(mesh, 2, 0.0, 0.1))
    with pytest.raises(ValueError, match="saturated_moisture_concentration|real scalar"):
        solve_steady_moisture_3d(mesh, diffusion_coefficient=1.0, saturated_moisture_concentration=np.eye(3),
                                 prescribed_relative_humidity=face(mesh, 2, 0.0, 0.1))
