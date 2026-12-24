# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a conjugate heat result says about its own mesh, for the warnings of conjugate_heat and conjugate_heat3d.

Private. Two findings, both read from a finished result:

- linear elements, a cell Peclet number above 1, and a temperature that changes by at least ``CELL_CHANGE`` of its range
  inside such a cell. The Peclet number alone says little: a flow along its isotherms is accurate at any value.
- a temperature outside the prescribed and ambient temperatures where the equation allows none. The lower limit holds
  without a heat sink (a negative source or inward flux), the upper one without a heat source.
"""
import numpy as np

__all__ = []

CELL_PECLET = 1.0       # above it a linear element does not resolve a layer across the stream or along it
CELL_CHANGE = 0.1       # of the temperature range, inside one cell
OUTSIDE = 0.01          # of the temperature range, beyond the data
FLAT = 20.0             # streamline length over cell height above which quadratic SUPG overshoots a step (1:50 did,
                        # 1:20 did not: a heated channel, docs/packages/galerkin/conjugate_heat.md, Limits)
_ROUNDING = 1e-9        # a uniform result has no range; cells made to the size named here are not named again


class ResolutionWarning(UserWarning):
    """Base of the two public classes. ``coarse`` is the text about linear elements and ``outside`` the text about a
    temperature its data do not allow; either may be None."""

    def __init__(self, coarse=None, outside=None):
        super().__init__(coarse, outside)
        self.coarse, self.outside = coarse, outside

    def __str__(self):
        return "; ".join(text for text in (self.coarse, self.outside) if text)


def finding(cells, temperature, element_order, peclet, streamline_length, data, source_range, cell_height=None,
            stabilized=False):
    """(coarse, outside), the two texts of the warning; each may be None.

    cells (T, n) dofs per cell; peclet and streamline_length (T,); data the prescribed temperatures and the ambient
    temperatures of positive convection coefficients; source_range (least, largest) of the heat sources and inward fluxes.
    cell_height (T,), the smallest altitude, and stabilized (SUPG on) let the second text name the case where quadratic
    SUPG itself overshoots: the extreme lies in a cell more than FLAT times longer along the flow than its height.
    """
    low, high = min(data), max(data)
    coldest, hottest = float(temperature.min()), float(temperature.max())
    span = max(hottest, high) - min(coldest, low)
    if not span > _ROUNDING*max(abs(low), abs(high), abs(coldest), abs(hottest)):
        return None, None
    first = second = None
    if element_order == 1:
        change = np.ptp(temperature[cells], axis=1)
        coarse = np.flatnonzero((peclet > CELL_PECLET*(1 + _ROUNDING)) & (change >= CELL_CHANGE*span))
        if len(coarse):
            worst = coarse[np.argmax(peclet[coarse])]
            first = (
                f"the mesh may be too coarse for linear elements: the cell Peclet number reaches {peclet[worst]:.3g} in cells "
                f"where the temperature changes by up to {100*change[coarse].max()/span:.0f} % of its range. Use "
                f"element_order=2, or cells of about {streamline_length[worst]*CELL_PECLET/peclet[worst]:.2g} m there "
                "(cell Peclet number 1), where a thin layer can still be 5 to 10 % off")
    outside = []
    if source_range[0] >= 0 and low - coldest > OUTSIDE*span:
        outside.append(f"falls to {coldest:.6g} K, below the lowest prescribed or ambient temperature, {low:.6g} K")
    if source_range[1] <= 0 and hottest - high > OUTSIDE*span:
        outside.append(f"rises to {hottest:.6g} K, above the highest prescribed or ambient temperature, {high:.6g} K")
    if outside:
        flat = 0.0
        if element_order == 2 and stabilized and cell_height is not None and streamline_length is not None:
            extremes = ([int(np.argmin(temperature))] if source_range[0] >= 0 and low - coldest > OUTSIDE*span else []) \
                + ([int(np.argmax(temperature))] if source_range[1] <= 0 and hottest - high > OUTSIDE*span else [])
            holding = np.flatnonzero(np.isin(cells, extremes).any(axis=1))
            height = np.asarray(cell_height, dtype=float)[holding]
            ratio = np.where(height > 0, np.asarray(streamline_length, dtype=float)[holding] / np.where(height > 0, height, 1), 0)
            flat = float(ratio.max()) if len(ratio) else 0.0
        if flat > FLAT:
            second = (f"the temperature {' and '.join(outside)}, which these data do not allow. It lies in a cell "
                      f"{flat:.0f} times longer along the flow than its height, where quadratic SUPG overshoots a "
                      "temperature step: use element_order=1, stabilization=\"none\", or cells there no more than 20 "
                      "times longer along the flow than across it")
        else:
            second = (f"the temperature {' and '.join(outside)}, which these data do not allow: a layer is not "
                      "resolved. Smaller cells across it remove this and quadratic elements only reduce it; a heat flow "
                      "at a wall may be right all the same")
    return first, second
