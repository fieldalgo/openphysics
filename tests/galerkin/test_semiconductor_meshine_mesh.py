# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.semiconductor on meshine meshes (meshine gate M7, a later evaluation of the semiconductor gates G5, G6).

meshine's final mesh is conforming Delaunay, so the box method accepts it. G5: zero current at zero bias on the
two-region diode with a partial top contact, <= 1e-10 I_s, the currents balanced. G6: the resistor limit on a
meshine bar, within 1e-10 of e (mu_n n0 + mu_p p0) V H / L. The semiconductor piece recorded both as registered, not
met on meshine meshes, which it refused; that verdict stays in its record, and this is the later evaluation.
"""
import numpy as np
import pytest
from scipy.constants import e, k

from galerkin.mesh import Mesh
from galerkin.semiconductor import solve_drift_diffusion
from meshine import Domain, box_sides, generate, rectangle

T = 300.0
VT = k * T / e
SILICON = dict(relative_permittivity=11.7, temperature=T, intrinsic_carrier_concentration=1e16,
               electron_mobility=0.14, hole_mobility=0.045)


def as_galerkin(tm):
    return Mesh(tm.nodes, tm.triangles, boundary=tm.boundary_nodes, boundary_edges=tm.boundary_edges,
                regions=tm.regions, region_names=tm.region_names)


def balanced(result):
    currents = result.inward_current_per_depth
    bound = 1e-12 * max(abs(v) for v in currents.values()) + sum(
        result.solver["current_rounding_scale_per_depth"].values())
    return abs(sum(currents.values())) <= bound


def test_m7_g5_zero_current_at_zero_bias_on_a_meshine_diode():
    width, height = 4e-6, 2e-6
    d = Domain(size=0.15e-6)
    d.add_region("n", rectangle(0, 1.5e-6, 1.5e-6, height), size=0.05e-6)
    d.add_region("p", [(0, 0), (width, 0), (width, height), (1.5e-6, height), (1.5e-6, 1.5e-6), (0, 1.5e-6)])
    sides = box_sides(0, width, 0, height)

    def names(point):
        x, y = point
        if abs(y - height) < 1e-12 and 0.2e-6 <= x <= 1.0e-6:
            return "cathode"
        return sides(point)

    mesh = as_galerkin(generate(d, names, min_angle=28))
    sweep = solve_drift_diffusion(mesh, donor_concentration={"n": 1e23, "p": 0.0},
                                  acceptor_concentration={"n": 0.0, "p": 1e22}, electron_lifetime=1e-7,
                                  hole_lifetime=1e-7, ohmic_contacts={"cathode": 0.0, "bottom": [0.0, 0.3]}, **SILICON)
    scale = e * 0.14 * VT * 1e23
    for result in (sweep.equilibrium, sweep[0]):
        largest = max(abs(v) for v in result.inward_current_per_depth.values())
        print(f"M7 G5: largest |I| {largest:.3g} A/m = {largest / scale:.3g} I_s")
        assert largest <= 1e-10 * scale
        assert balanced(result)
    assert sweep[1].inward_current_per_depth["bottom"] > 0.0 and balanced(sweep[1])


@pytest.mark.parametrize("volts", [0.01, 1.0])
def test_m7_g6_the_resistor_limit_on_a_meshine_bar(volts):
    length, height, donors = 10e-6, 1e-6, 1e22
    d = Domain(size=0.25e-6)
    d.add_region("bar", rectangle(0, 0, length, height))
    mesh = as_galerkin(generate(d, box_sides(0, length, 0, height), min_angle=28))
    result = solve_drift_diffusion(mesh, donor_concentration=donors, ohmic_contacts={"left": volts, "right": 0.0},
                                   **SILICON)[0]
    n0 = donors / 2 + np.hypot(donors / 2, 1e16)
    p0 = 1e16 ** 2 / n0
    expected = e * (0.14 * n0 + 0.045 * p0) * volts * height / length
    got = result.inward_current_per_depth["left"]
    print(f"M7 G6 at {volts} V: {got / expected - 1:.3g} relative")
    assert got == pytest.approx(expected, rel=1e-10, abs=0.0)
    assert balanced(result)
