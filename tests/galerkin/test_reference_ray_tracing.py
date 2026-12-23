# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.ray_tracing against stored Optiland 0.7.0 values (registered check G12).

Optiland intersects the exact spheres of a glass ball, without a mesh. The difference on the focal plane must fall
with the mesh size and end within 1e-3 of the focal length. Optiland is not imported here."""
from pathlib import Path

import numpy as np

import ray_lens_cases as lens
from galerkin.ray_tracing import trace_rays_3d
from reference_loader import load_reference


def test_sphere_lens_against_optiland(record_property):
    ref = load_reference(Path(__file__).parent / "reference_values" / "optiland" / "ball_lens.json")
    x, d = lens.bundle()
    theirs, gaps = np.asarray(ref.arrays["focal_plane_yz"]), []
    exact = lens.at_plane(*lens.exact_trace(x, d))                  # the same rays: the two exact traces agree
    assert np.abs(exact[:, 1:] - theirs).max() <= 1e-14
    for n in (8, 16, 32):
        r = trace_rays_3d(lens.lens_mesh(n), position=x, ray_direction=d, refractive_index={"air": 1.0, "glass": lens.GLASS},
                          surface_normals={("air", "glass"): lens.surface_normal()})
        ours = lens.at_plane(r.position, r.ray_direction)[:, 1:]       # x is that of the plane
        gaps.append(float(np.sqrt(np.sum((ours - theirs) ** 2, axis=1).mean())))
    record_property("ball_lens_optiland", gaps)
    assert gaps[0] > gaps[1] > gaps[2] and gaps[2] <= 1e-3 * lens.FOCUS, gaps
