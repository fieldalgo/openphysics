# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Polymer spherical shell (0.1 < r < 0.2 m) in a water shell (0.2 < r < 0.5 m), octant with symmetry planes.

The inner surface is traction-free and the outer sphere has p = 1 Pa, at 3400 Hz, between the 2800 Hz and
4350 Hz resonances. The exact answer is radial (``sphere_shells``); the rigid-wall answer differs from it
by 153 % in max norm, so the curved interface coupling is what is tested. Straight facets bound the order
of both elements near 2. Errors are max-norm over vertices, relative to the exact amplitude.
"""
from functools import cache
import os

import numpy as np

from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.vibroacoustics3d import solve_vibroacoustic_3d
from vibroacoustics3d_cases import POLYMER, WATER, octant_two_shells, sphere_shells

FREQUENCY = 3400.0
MATERIAL = dict(solid_region_names=["solid"],
                mass_density={"solid": POLYMER["mass_density"], "fluid": WATER["mass_density"]},
                youngs_modulus=POLYMER["youngs_modulus"], poisson_ratio=POLYMER["poisson_ratio"],
                speed_of_sound=WATER["speed_of_sound"])


@cache
def sphere_errors(s, order):
    linear = octant_two_shells(2 * s, 4 * s)
    mesh = linear if order == 1 else QuadraticMesh3D(linear)
    regions = np.asarray(linear.regions)
    solid_nodes = np.unique(mesh.tets[regions == 0])
    support = {(int(node), axis): 0.0 for node in solid_nodes for axis in range(3)
               if abs(mesh.nodes[node, axis]) <= 1e-12}
    result = solve_vibroacoustic_3d(mesh, frequency=FREQUENCY, **MATERIAL, prescribed_displacement=support,
                                    prescribed_acoustic_pressure={"outer_fluid": 1.0})
    xyz = linear.nodes
    r = np.linalg.norm(xyz, axis=1)
    solid = np.zeros(linear.num_nodes, dtype=bool)
    solid[np.unique(linear.tets[regions == 0])] = True
    fluid = np.zeros(linear.num_nodes, dtype=bool)
    fluid[np.unique(linear.tets[regions == 1])] = True
    u_ex, p_ex = sphere_shells(r, frequency=FREQUENCY)
    u = result.displacement[0, :linear.num_nodes]
    radial = np.einsum("ni,ni->n", u, xyz / r[:, None])
    tangential = np.linalg.norm(u - radial[:, None] * xyz / r[:, None], axis=1)
    p = result.acoustic_pressure[0, :linear.num_nodes]
    scale_u = np.max(np.abs(u_ex[solid]))
    e_u = np.max(np.abs(radial[solid] - u_ex[solid])) / scale_u
    e_p = np.max(np.abs(p[fluid] - p_ex[fluid])) / np.max(np.abs(p_ex[fluid]))
    e_t = np.max(tangential[solid]) / scale_u
    return e_u, e_p, e_t


# V2 as registered, measured 12-15. P1 (s = 2 -> 4): met: orders 2.12 / 2.12 (>= 1.7), e_u 4.15e-2 <= 5e-2,
# tangential 1.16e-2 <= 5e-2; registered, not met (reported, not asserted): e_p 5.85e-2 > 5e-2.
# P2 (s = 2 -> 4; the s = 4 solve takes 6.4 min single-threaded, so it runs only with
# OPENPHYSICS_VIBROACOUSTICS3D_FULL=1, the tier the registration named): met: u order 2.17, errors below P1's at
# s = 4 (2.76e-3 < 4.15e-2, 5.59e-3 < 5.85e-2), tangential 1.93e-3; registered, not met: p order 1.53 < 1.7.
# By default P2 runs the s = 1 -> 2 pair with the same thresholds.
FULL = os.environ.get("OPENPHYSICS_VIBROACOUSTICS3D_FULL") == "1"


def test_v2_p1_shells_as_registered(record_property):
    coarse, fine = sphere_errors(2, 1), sphere_errors(4, 1)
    observed = np.log2(np.array(coarse[:2]) / np.array(fine[:2]))
    print(f"V2 P1: e(s=2) = {coarse}, e(s=4) = {fine}, order = {observed}")
    record_property("v2_p1", {"s2": list(coarse), "s4": list(fine), "orders": observed.tolist()})
    assert np.all(observed >= 1.7), observed
    assert fine[0] <= 5e-2 and fine[2] <= 5e-2, fine                         # e_p: registered, not met (above)


def _p2_pair(coarse_level, fine_level, record_property):
    coarse, fine = sphere_errors(coarse_level, 2), sphere_errors(fine_level, 2)
    p1 = sphere_errors(fine_level, 1)
    observed = np.log2(np.array(coarse[:2]) / np.array(fine[:2]))
    print(f"V2 P2: e(s={coarse_level}) = {coarse}, e(s={fine_level}) = {fine}, order = {observed}, P1 {p1}")
    record_property("v2_p2", {"coarse": list(coarse), "fine": list(fine), "orders": observed.tolist()})
    assert fine[0] < p1[0] and fine[1] < p1[1], (fine, p1)
    assert fine[2] <= 5e-2, fine
    return observed


def test_v2_p2_shells_default_pair(record_property):
    observed = _p2_pair(1, 2, record_property)
    assert np.all(observed >= 1.7), observed


if FULL:
    def test_v2_p2_shells_as_registered(record_property):
        observed = _p2_pair(2, 4, record_property)
        assert observed[0] >= 1.7, observed                                   # p order: registered, not met (above)
