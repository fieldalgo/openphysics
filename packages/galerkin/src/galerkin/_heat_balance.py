# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heat-balance acceptance of the heat solves, with the rounding floor of the sum it checks (package-private).

A heat solve sums its nodal rates (load, reaction, boundary and storage rates) over a body and accepts the solution
when the imbalance is small against the throughput. The rates come from residuals computed in floating point, each
carrying a rounding of order eps times its node's scale (|K||u| + |rhs|, the scale the free-residual check already
uses), so the computed imbalance of even the exact discrete solution has a floor of order eps * sum(nodal scale).
That floor grows with the ratio of the conductance terms to the throughput (as (L/h)^2 along a long rod), and a
purely relative tolerance then refuses exact solutions. The accepted imbalance is therefore

    |sum rates| <= 1e-10 * sum |rates| + 4 * eps * sum(nodal scale).

The relative tolerance is unchanged; the second term bounds the rounding of the sum itself (the thermal-contact
balances already add 32 eps * sum(nodal scale), unchanged). Measured on a 3D rod (500 to 8000 cells), the exact
discrete solution's imbalance is 0.10 to 0.20 of eps * sum(nodal scale).

The floor counts at most 1e-6 of the throughput (FLOOR_CAP). A floor larger than that means the rates themselves are
dominated by rounding, so the balance certifies nothing: a conductivity of 1e300 or 1e-300 W/(m K) gives nodal scales
of about 1e14 against a throughput of 1e-3 to 1 and a floor 28 to 124 times the throughput, and an imbalance equal to
the throughput was accepted. The cap leaves every measured legitimate floor unchanged (the largest, a 3D P2 rod of
4000 cells, is 3.6e-8 of its throughput); 1e-6 is also the level at which simcase refuses a run's relative
conservation residual.

A body at its ambient temperature has net rates of rounding size: its convective rate h (T - T_a) is formed from
summands of size h A |T| (the Robin matrix times the temperature and the ambient load), which round at about
eps h A |T| however small the net rate is. The transient and phase-change solves therefore also accept an imbalance
within CONVECTION_ROUNDING eps of those summands (``within_convective_rounding``), uncapped by the rates. That adds an
acceptance only where the cap binds, at net rates below about 1e-9 of the convective summands; without convection
nothing changes.
"""
import numpy as np

__all__ = ["BALANCE_TOLERANCE", "ROUNDING_FACTOR", "FLOOR_CAP", "CONVECTION_ROUNDING", "FloorOnlyAcceptance",
           "balance_accepted", "balance_decision", "within_convective_rounding",
           "SHIFT_MISMATCH", "level_shift"]

BALANCE_TOLERANCE = 1e-10
ROUNDING_FACTOR = 4
FLOOR_CAP = 1e-6
#: the convection term's own cancellation, in eps of its summands (h A |T| and the ambient load)
CONVECTION_ROUNDING = 4
#: a uniform shift (``level_shift``) is taken only where the imbalance and the sum of the free rows agree within this
#: share of the imbalance: otherwise heat is lost outside the rows
SHIFT_MISMATCH = 0.1


def balance_accepted(imbalance, throughput, nodal_scale_sum, tolerance=BALANCE_TOLERANCE) -> bool:
    """Whether |imbalance| <= tolerance * throughput + min(4 eps * nodal_scale_sum, 1e-6 * throughput) (False for a
    non-finite input; ``tolerance`` 1e-10 unless a solve passes its own).

    ``throughput`` is the sum of the absolute rates (floored at the smallest normal double, as the solves did);
    ``nodal_scale_sum`` the sum over the same nodes of each node's residual scale.
    """
    values = (float(imbalance), float(throughput), float(nodal_scale_sum))
    if not all(np.isfinite(v) for v in values):
        return False
    imbalance, throughput, nodal_scale_sum = values
    scale = max(throughput, np.finfo(float).tiny)
    limit = tolerance * scale + min(ROUNDING_FACTOR * np.finfo(float).eps * nodal_scale_sum, FLOOR_CAP * scale)
    return bool(abs(imbalance) <= limit)


def within_convective_rounding(imbalance, convective_level) -> bool:
    """|imbalance| <= CONVECTION_ROUNDING eps x ``convective_level`` (False for a non-finite input)."""
    imbalance, convective_level = float(imbalance), float(convective_level)
    if not (np.isfinite(imbalance) and np.isfinite(convective_level)):
        return False
    return bool(abs(imbalance) <= CONVECTION_ROUNDING * np.finfo(float).eps * convective_level)


class FloorOnlyAcceptance(ValueError):
    """A balance the relative test refuses and only the rounding floor accepts, raised where another solve may
    follow in the same call. A retry (a second reference, the direct solve after the iteration) runs on it exactly
    as on the refusal it used to be; when none follows, the call returns ``result``."""

    def __init__(self, result):
        super().__init__("heat solve failed the normalized heat balance tolerance")
        self.result = result


def balance_decision(balance_error, balance_scale, imbalance, nodal_scale_sum, tolerance=BALANCE_TOLERANCE):
    """The decision of a heat-balance gate that may be followed by another solve: ``"relative"`` when the relative
    test of before accepts (``balance_error <= tolerance``, both finite), ``"floor"`` when only the rounding floor
    accepts, None when refused."""
    if not (np.isfinite(balance_scale) and np.isfinite(balance_error)):
        return None
    if balance_error <= tolerance:
        return "relative"
    return "floor" if balance_accepted(imbalance, balance_scale, nodal_scale_sum, tolerance) else None


def level_shift(state, imbalance, free_row_sum, unit, evaluate, accept, probe=1e-6):
    """``state`` shifted along ``unit`` (the change of the unknowns for 1 K on every free node) so that the step's
    summed imbalance vanishes, with what ``evaluate`` gives for it, or None.

    At its ambient a body with a small h L/k keeps a uniform error that its rows cannot see (they round above the
    error's part of each row) but their sum does, the conduction terms cancelling exactly in it. The shift may only
    cover that remainder of the solver: it is refused unless the imbalance equals the sum of the free rows within
    SHIFT_MISMATCH (where they differ, heat is lost outside the rows), and kept only if ``accept`` holds for the
    shifted step (its rows still at their rounding floor). ``evaluate(state)`` returns (imbalance, anything); the
    shift is the secant through ``state + probe * unit``.
    """
    imbalance, free_row_sum = float(imbalance), float(free_row_sum)
    if not (np.isfinite(imbalance) and imbalance != 0.0
            and abs(imbalance - free_row_sum) <= SHIFT_MISMATCH * abs(imbalance)):
        return None
    moved, _ = evaluate(state + probe * unit)
    if not np.isfinite(moved) or moved == imbalance:
        return None
    shifted = state - imbalance * probe / (moved - imbalance) * unit
    _, found = evaluate(shifted)
    if found is None or not accept(found):
        return None
    return shifted, found
