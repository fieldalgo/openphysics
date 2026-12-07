# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""C4 of ``thermal.steady3d`` with ``convection``: a source against the quadratic answer. **This test fails
its registered bound; the user's decision is pending** (HQ ``work/openphysics-thermal-steady3d-convection.md``).

Registered on 2026-12-07 before the results: a 1 mm plate, k = 2 W/(m K), a source q = 1e9 W/m^3, z0 at
300 K, convection on z1 with h = 5000 W/(m^2 K) and 350 K. Exact: T = T0 + a z - q z^2 / (2k),
a = (q L + h q L^2 / (2k) - h (T0 - Ta)) / (k + h L). The heat balance to 1e-10 on every mesh; the nodal
error at element sizes 0.25, 0.125 and 0.0625 mm: when the finest exceeds 1e-10 of the rise, the observed
order between neighbours must be at least 1.8 and the finest error at most 1e-3 of the rise; otherwise
(nodal superconvergence of a 1D field) 1e-10 is the criterion. Whether the 1D P1 nodal exactness holds on
a tetrahedral 3D mesh is decided by the result, and the branch is taken as registered.

Measured (2026-12-07): nodal error / rise 2.49e-2, 7.04e-3, 1.92e-3 (rise 127.6 K); observed orders 1.82 and
1.87; balance at most 3.6e-15. The order and the balance pass; the finest error misses the registered 1e-3:
**below the registered criterion, the user's decision is pending.** The error sits next to the convective
face: with both faces fixed the same mesh is exact to 1e-14, a 1D P1 Robin solve is nodally exact, and the
same size of error appears with an exact inward heat flux instead of convection and on galerkin's
structured box_mesh (n = 4: 4.3e-2 Robin, 6.7e-2 flux; n = 8: 1.4e-2, 2.1e-2). It is the P1 tetrahedra's
error for a quadratic field next to a natural face, not the convection term.

Changed after running: the footprint is 1 x 1 mm, not the registered 10 x 10 mm, whose 0.0625 mm mesh is
about 2.6 million tetrahedra, over the 600,000 limit; the answer is 1D in z, so the width does not enter it.
"""

import numpy as np

from test_thermal3d_convection import H, K, L, ONE_FACE, T0, TA, nodal_error, plate, solve


def test_c4_a_source_against_the_quadratic_answer():
    q = 1e9
    a = (q * L + H * q * L ** 2 / (2 * K) - H * (T0 - TA)) / (K + H * L)

    def exact(z):
        return T0 + a * z - q * z ** 2 / (2 * K)
    rise = float(np.ptp(exact(np.linspace(0, L, 1001))))
    errors = []
    for size in ("0.25 mm", "0.125 mm", "0.0625 mm"):
        # a 1 x 1 mm footprint: at 0.0625 mm the registered 10 x 10 mm one needs about 2.6 million tetrahedra,
        # over the 600,000 limit; the answer is 1D in z, so the footprint's width does not enter it
        result = solve(plate({**ONE_FACE, "heat_source_density": f"{q} W/m^3"}, h=size, side=1))
        balance = result.summary()["relative_conservation_residual"]["value"]
        errors.append(nodal_error(result, exact) / rise)
        print(f"C4 h={size}: nodes {errors[-1]:.3e} of the rise {rise:.4g} K; balance {balance:.3e}")
        assert balance <= 1e-10
    if errors[-1] > 1e-10:
        orders = [np.log2(errors[i] / errors[i + 1]) for i in range(2)]
        print(f"C4 observed orders {orders}")
        assert min(orders) >= 1.8 and errors[-1] <= 1e-3
    else:
        assert errors[-1] <= 1e-10
