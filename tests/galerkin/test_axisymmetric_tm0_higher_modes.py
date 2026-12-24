# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``higher_mode_error`` of ``solve_axisymmetric_tm0``: ports near a step of a coaxial line, against mode matching."""
import numpy as np
import pytest
from scipy.constants import c as LIGHT
from scipy.special import kv

from galerkin.axisymmetric_tm0 import solve_axisymmetric_tm0
from refsol import axisymmetric_tm0 as ref
from test_axisymmetric_tm0_solver import MM, _close, grid

RADII = (0.2 * MM, 0.5 * MM, 1.0 * MM)


def step(distance, frequency, size=0.05 * MM):
    """The largest error of S and the result, both ports at ``distance`` from the step."""
    tags = {"p1": lambda p, q: _close(p[1], -distance) and _close(q[1], -distance),
            "p2": lambda p, q: _close(p[1], distance) and _close(q[1], distance)}
    mesh = grid(list(RADII), [-distance, 0, distance], size, lambda r, z: "air" if z > 0 or r < RADII[1] else None, 0, tags)
    result = solve_axisymmetric_tm0(mesh, frequency=frequency, ports=("p1", "p2"))
    exact = ref.coax_step(position=RADII, frequency=frequency, terms=100, length=(distance, distance)).scattering_parameter
    return abs(result.scattering_parameter[0] - exact).max(), result


def test_the_estimate_follows_the_error_of_near_ports():
    near, far = step(0.2 * MM, 1.0e11), step(1.6 * MM, 1.0e11)
    # the wall doubles the mode it throws back, so the estimate is up to twice the error
    assert near[0] > 0.05 and near[0] < near[1].higher_mode_error[0].sum(axis=0).max() < 2.2 * near[0]
    assert far[0] < 0.01 and far[1].higher_mode_error.max() < 1e-3
    # the decay is that of TM01 on the wide side: chi from the cutoffs of the reference
    chi = ref.tm0_cutoff_wavenumbers(position=(RADII[0], RADII[2]), terms=1)[0]
    assert near[1].higher_mode_attenuation_constant[0, 1] == pytest.approx(np.sqrt(chi ** 2 - (2 * np.pi * 1e11 / LIGHT) ** 2), rel=1e-9)
    assert not near[1].higher_mode_error.flags.writeable


def test_a_radial_port_counts_the_modes_between_its_plates():
    """A step of the plates' distance from 0.2 to 0.4 mm at r = 2 mm: moving the port out lowers the estimate as the square
    of cos(pi z / d) K_0(kappa r)."""
    frequency, size, d = 3e10, 0.05 * MM, 0.4 * MM

    def solve(outer):
        tags = {"in": lambda p, q: _close(p[0], 0.5 * MM) and _close(q[0], 0.5 * MM),
                "out": lambda p, q: _close(p[0], outer) and _close(q[0], outer)}
        mesh = grid([0.5 * MM, 2 * MM, outer], [0, 0.5 * d, d], size,
                    lambda r, z: "air" if r > 2 * MM or z < 0.5 * d else None, 0, tags)
        return solve_axisymmetric_tm0(mesh, frequency=frequency, ports=("in", "out"))
    kappa = np.sqrt((np.pi / d) ** 2 - (2 * np.pi * frequency / LIGHT) ** 2)
    one, two = solve(2.2 * MM), solve(2.35 * MM)
    ratio = two.higher_mode_error[0, 1, 0] / one.higher_mode_error[0, 1, 0]
    # a magnetic wall doubles the mode there; E falls as K_0, dA grows as r, |H/E| = K_1 / K_0
    expected = (kv(0, kappa * 2.35 * MM) / kv(0, kappa * 2.2 * MM)) ** 2 * 2.35 / 2.2
    assert one.higher_mode_error[0, 1, 0] > 1e-3 and ratio == pytest.approx(expected, rel=0.15)
