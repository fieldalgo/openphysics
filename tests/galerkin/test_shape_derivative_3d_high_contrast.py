# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The shape-derivative path of steady 3D heat across two solids of conductivity ratio up to 1e8.

The two-solid cube of test_thermal3d_high_contrast.py (k = 1 and r on the halves of a 1 m cube,
300 K and 340 K on the ends) with the design velocity W = (x, 0, 0): at t the cube is 1 + t long and
Q(t) = 40 / ((1 + t) (0.5 + 0.5 / r)), so the hot-face reaction's derivative at t = 0 is exactly -Q.

``motion=`` recomputes the reactions and the flux by one more live solve on the base solution. With
one reference per component it rebuilt the stiff side from the rounded stored temperature: at r = 1e8
the hot-face reaction was 1.4e-8 (4 elements per edge) and the flux 4.9e-8 (8) of Q off, and the
derivative 5.5e-7 (8). It now uses the ordinary solve's regional references, and its correction
restores what the stored temperature rounded away.

Checks: each face reaction within 1e-10 Q, element flux within 1e-8 Q, the derivative of the
hot-face reaction within 1e-10 Q of -Q (JAX, 64-bit).
"""

import numpy as np
import pytest

from galerkin import box_mesh
from galerkin.kernels import dirichlet_from_faces
from galerkin.shape import MeshMotion
from galerkin.thermal3d import solve_steady_heat_3d

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)
jnp = jax.numpy


@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e8])
@pytest.mark.parametrize("n", [4, 8])
def test_the_moving_solve_and_its_derivative_match_the_series_resistance(n, ratio):
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    mesh.region_names = ["left", "right"]
    mesh.regions = (mesh.nodes[mesh.tets, 0].mean(axis=1) > 0.5).astype(int)
    velocity = np.zeros_like(mesh.nodes)
    velocity[:, 0] = mesh.nodes[:, 0]
    fixed = dirichlet_from_faces(mesh, {"x0": 300.0, "x1": 340.0})
    hot_nodes, cold_nodes = mesh.boundary["x1"], mesh.boundary["x0"]

    def solve(t):
        return solve_steady_heat_3d(mesh, thermal_conductivity={"left": 1.0, "right": ratio},
                                    prescribed_temperature=fixed, motion=MeshMotion(design_velocity=velocity, t=t))

    Q = 40.0 / (0.5 + 0.5 / ratio)
    heat = solve(jnp.asarray(0.0))
    reaction = np.asarray(heat.reaction_heat_rate)
    hot, cold = reaction[hot_nodes].sum(), reaction[cold_nodes].sum()
    assert abs(hot - Q) <= 1e-10 * Q and abs(cold + Q) <= 1e-10 * Q
    assert np.max(np.abs(np.asarray(heat.heat_flux)[:, 0] + Q)) <= 1e-8 * Q
    derivative = jax.grad(lambda t: solve(t).reaction_heat_rate[hot_nodes].sum())(0.0)
    assert abs(float(derivative) + Q) <= 1e-10 * Q
