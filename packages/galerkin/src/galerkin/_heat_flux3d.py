# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heat flux of a steady 3D solve inside a good conductor beside a poor one, for galerkin.thermal3d.

Package-private. In a layer that conducts 1e7 times better than its neighbours the temperature varies by a tiny part of
the variation across the whole body. A solve that balances the heat of the body to rounding can leave that small
variation, and with it the flux inside the layer, wrong by a large part. ``K T`` as a product does not see it: its
rounding is as large. The heat that the temperature differences bring to each node does.
"""
import numpy as np

from ._potential_differences import edge_differences, flux

#: the largest net heat rate of a free node, over the largest sum of the magnitudes it adds up: above START the
#: temperature is corrected, and a correction that ends above ACCEPT is refused
START, ACCEPT, ROUNDING = 1e-10, 1e-8, 1e-14
CORRECTIONS = 20


def temperature_correction(conduction, robin, given, increment, references, free, solve):
    """None, or an array (N,) to add to the temperature ``increment + references`` where its differences are taken.

    ``conduction`` (N, N) CSR whose rows sum to zero, ``robin`` the convection matrix or None; ``given`` (N,) W the rate
    the nodes must pass on, ``conduction @ (increment + references) + robin @ increment = given`` on ``free``.
    ``solve(rates)`` solves the same system for a correction that is zero on the other nodes. The correction is an
    array of its own: next to the temperature it is below rounding."""
    drops = edge_differences(conduction, increment)
    if np.any(references != references[0]):
        drops = drops + edge_differences(conduction, references)
    scale = flux(abs(conduction), np.abs(drops)) + np.abs(given)
    net = flux(conduction, drops) - given
    if robin is not None:
        net = net + robin @ increment
        scale = scale + abs(robin) @ np.abs(increment)
    scale = max(float(np.max(scale)), np.finfo(float).tiny)

    def largest(rates):
        return float(np.max(np.abs(rates[free]), initial=0.0))/scale

    left = largest(net)
    if not left > START:
        return None
    correction, start = np.zeros_like(increment), net
    best, kept, stalled = left, correction, 0
    for _ in range(CORRECTIONS):
        correction = correction + solve(-net)
        net = start + flux(conduction, edge_differences(conduction, correction))
        if robin is not None:
            net = net + robin @ correction
        left = largest(net)
        stalled = 0 if left <= 0.5*best else stalled + 1
        if left < best:
            best, kept = left, correction
        if best <= ROUNDING or stalled == 3 or not np.isfinite(left):
            break
    if not best <= ACCEPT:
        raise ValueError("heat solve left a node with a net heat rate of "
                         f"{best:.1e} of the rates it adds up: the thermal conductivities or the sizes of neighbouring "
                         "elements are too far apart for double precision, and the heat flux inside the better "
                         "conductor would be wrong; bring them closer together")
    return kept
