# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The coupled energy check of the transient fluid–structure engines (``galerkin.fsi.solve_transient_fsi_2d`` and
``galerkin.fsi3d_transient.solve_transient_fsi_3d``): W-FSI-ENERGY.

After every step a run adds the step's dissipation, outflow, inflow and load work (trapezoid rule on the instants)
and computes the excess (E + int dissipation + int outflow + int inflow - int load_power - E(0)) over its reference
energy, the larger of E(0) and int |load_power|. Against E(0) it warns at the first step above ENERGY_EXCESS;
against the loads' work (a driven run) when the excess has stayed above ENERGY_EXCESS_DRIVEN for ENERGY_DRIVEN_STEPS
steps in a row. The cause it names follows the options in use.
The untied transfer's work is told apart by its share's trend (TRANSFER_TREND_STEPS, TRANSFER_GROWTH,
TRANSFER_STEADY): growing, steady in a driven run, or neither; a case is named only when the share raises the excess
and is at least TRANSFER_FLOOR of it.
"""
import warnings

import numpy as np

#: a run warns (EnergyBalanceWarning) at the first step whose energy excess exceeds this fraction of its reference
#: energy while that reference is the start energy E(0) (the result's ``energy_excess`` is the largest over the run)
ENERGY_EXCESS = 1e-2
#: while the reference is the work of the given loads (a driven run), the bound on the excess: the run warns when the
#: excess has stayed above it for ENERGY_DRIVEN_STEPS steps in a row
ENERGY_EXCESS_DRIVEN = 2e-2
ENERGY_DRIVEN_STEPS = 5
#: the untied transfer's two cases, told apart by the transfer's share, int (P_s - P_f) over the reference energy, now
#: against TRANSFER_TREND_STEPS steps before: at least TRANSFER_GROWTH times larger, the transfer's mode grows (below
#: a critical time step: a larger step removes it); at most TRANSFER_STEADY times in a driven run, it is the transfer
#: at a coarse step (a smaller step reduces it); in between, or with too few steps, neither is advised
TRANSFER_TREND_STEPS = 5
TRANSFER_GROWTH = 1.1
TRANSFER_STEADY = 0.95
#: a case of the transfer is named only when its share raises the excess (is positive) and is at least this fraction
#: of the excess; otherwise the text says to compare two runs with different time steps. Chosen after the runs: the
#: warned runs whose case was right had 0.80 to 7.2, a 3D inflow plate at a coarse step -0.001
TRANSFER_FLOOR = 0.5


class EnergyBalanceWarning(UserWarning):
    """The coupled energy grew beyond what the given loads supplied (W-FSI-ENERGY): E(t) + the fluid's dissipation
    + its outflow - the work of the given loads exceeded E(0) by more than its bound of the reference energy (see
    the ``energy_excess`` of the transient FSI results)."""


def interface_work_mismatch(time, solid_power, fluid_power):
    """The largest |int_0^t (P_s - P_f) dt| over the run, relative to the larger of int |P_s| dt and int |P_f| dt
    (trapezoid rule on the instants; 0 when both powers vanish): the rule of the 2D document kind's
    W-FSI-INTERFACE-POWER. A step-to-step alternation that cancels does not count; a drift of the exchanged work does."""
    t = np.asarray(time, dtype=float)

    def cumulative(f):
        f = np.asarray(f, dtype=float)
        return np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(t))])
    ps, pf = np.asarray(solid_power, dtype=float), np.asarray(fluid_power, dtype=float)
    gap = float(np.max(np.abs(cumulative(ps - pf))))
    scale = float(max(cumulative(np.abs(ps))[-1], cumulative(np.abs(pf))[-1]))
    return gap / scale if scale > 0 else 0.0


class EnergyCheck:
    """The energy check of a coupled run, mixed into the engine's state. The host keeps the lists t, skin, sstrain,
    fke (energies), diss, flux, influx, p_solid, p_fluid (powers, one per instant: influx the kinetic energy carried
    through the boundaries with a prescribed velocity, which the loads' work, the reaction times the velocity, does
    not hold), appends the step's load power to
    ``load`` before calling ``_check_energy(step)``, and calls ``start_energy_check`` once."""

    def start_energy_check(self, consistent_start, tied, generalized_alpha, untied_remedy):
        self.load = [0.0]
        self.consistent, self.tied, self.generalized_alpha = consistent_start, tied, generalized_alpha
        self.untied_remedy = untied_remedy
        self.balance = {"dissipated": 0.0, "outflow": 0.0, "inflow": 0.0, "load": 0.0, "load_abs": 0.0, "transfer": 0.0}
        self.excess, self.warned, self.above = [0.0], None, 0
        self.share = [0.0]

    def energy_state(self):
        """(E/E(0) or None, the excess over the reference energy, the reference energy) at the last instant."""
        e0 = self.skin[0] + self.sstrain[0] + self.fke[0]
        e = self.skin[-1] + self.sstrain[-1] + self.fke[-1]
        b = self.balance
        reference = max(e0, b["load_abs"])
        excess = e + b["dissipated"] + b["outflow"] + b["inflow"] - b["load"] - e0
        return (e / e0 if e0 > 0 else None), (excess / reference if reference > 0 else 0.0), reference

    def transfer_trend(self):
        """The transfer's share |int (P_s - P_f)| / the reference energy at the last step over that share
        TRANSFER_TREND_STEPS steps before (None with fewer steps, inf when the earlier share is zero)."""
        n = TRANSFER_TREND_STEPS
        if len(self.share) < n + 1:
            return None
        before, last = abs(self.share[-1 - n]), abs(self.share[-1])
        return last / before if before > 0 else (float("inf") if last > 0 else 1.0)

    def driven(self):
        """Whether the reference energy is the work of the given loads (above the start energy) at the last step."""
        return self.balance["load_abs"] > self.skin[0] + self.sstrain[0] + self.fke[0]

    def limit(self):
        return ENERGY_EXCESS_DRIVEN if self.driven() else ENERGY_EXCESS

    def _check_energy(self, step):
        """Adds the step's dissipation, outflow and load work (trapezoid) and warns at the first step whose energy
        excess passes ENERGY_EXCESS."""
        half, b = 0.5 * self.dt, self.balance
        b["dissipated"] += half * (self.diss[-1] + self.diss[-2])
        b["outflow"] += half * (self.flux[-1] + self.flux[-2])
        b["inflow"] += half * (self.influx[-1] + self.influx[-2])
        b["load"] += half * (self.load[-1] + self.load[-2])
        b["load_abs"] += half * (abs(self.load[-1]) + abs(self.load[-2]))
        b["transfer"] += half * (self.p_solid[-1] - self.p_fluid[-1] + self.p_solid[-2]
                                                         - self.p_fluid[-2])
        _ratio, excess, reference = self.energy_state()
        self.excess.append(excess)
        self.share.append(b["transfer"] / reference if reference > 0 else 0.0)
        self.above = self.above + 1 if excess > ENERGY_EXCESS_DRIVEN else 0
        # against the start energy the excess is judged at once; against the loads' work done so far (small early in
        # a driven run, and the balance of a driven run holds to about 1 %) only when it stays above the bound
        if self.warned is None and (excess > ENERGY_EXCESS if not self.driven()
                                    else self.above >= ENERGY_DRIVEN_STEPS):
            self.warn(step, 5)

    def warn(self, step, stacklevel):
        self.warned = step
        held = f"; it has stayed above {ENERGY_EXCESS_DRIVEN:g} for {self.above} steps" if self.driven() else ""
        warnings.warn("W-FSI-ENERGY: " + self.energy_note(step) + held + "; " + self.energy_remedy(step),
                      EnergyBalanceWarning, stacklevel=stacklevel)

    def energy_note(self, step):
        """The energy balance and the interface work mismatch at the last committed step, in words."""
        ratio, excess, _reference = self.energy_state()
        steps = len(self.p_solid)
        mismatch = interface_work_mismatch(self.t[:steps], self.p_solid, self.p_fluid)
        grown = "" if ratio is None else f", E(t)/E(0) = {ratio:.3g}"
        reference = "the work of the given loads so far" if self.driven() else "the start energy E(0)"
        return (f"by time step {steps - 1} (t = {self.t[steps - 1]:.6g} s) the coupled energy plus the fluid's "
                f"dissipation and the kinetic energy it carried through its boundaries, less the work of the given "
                f"loads and less E(0), is {excess:.3g} of the "
                f"reference energy ({reference}; the bound is {self.limit():g}{grown}); the two interface works "
                f"part by {mismatch:.3g}")

    def energy_remedy(self, step):
        """The likely cause for the options in use."""
        early = len(self.p_solid) - 1 <= 2
        overshoot = ("the generalized-alpha step overshoots in its first steps on modes it does not resolve "
                     "(its velocity by about omega dt; a start out of the solid's discrete equilibrium carries them)")
        if early and self.consistent:
            return ("with consistent_start=True this is the start force working on the first step's motion, which "
                    "the fluid's first (backward Euler) step does not return; it is large when the start displacement "
                    "is not in the solid's discrete equilibrium (a shape from a formula, not a static solution of "
                    "this discretization)" + ("; also, " + overshoot if self.generalized_alpha else "")
                    + ". Start from such a static shape")
        if early and self.generalized_alpha:
            return ("with a spectral radius " + overshoot + ". Start from a static shape of this discretization, or "
                    "use Newmark (spectral_radius=None)")
        if not self.tied:
            trend = self.transfer_trend()
            share, excess = self.share[-1], self.excess[-1]
            if not (share > 0 and share >= TRANSFER_FLOOR * excess):
                return (f"the default (untied) transfer's work is not the main part of it (it added {share:.3g} of the "
                        f"reference energy against the excess {excess:.3g}), so the step's direction is not known "
                        "from this run: compare two runs with different time steps")
            said = ("" if trend is None else f" (the work the transfer added, {self.share[-1]:.3g} of the reference "
                    f"energy, is {trend:.3g} times its share {TRANSFER_TREND_STEPS} steps before)")
            if trend is not None and trend >= TRANSFER_GROWTH:
                return self.untied_remedy + said
            if trend is not None and trend <= TRANSFER_STEADY and self.driven():
                return ("with the default (untied) transfer at this time step the fluid's midpoint forces work on the "
                        "bowing of the solid's interface edges in a driven run, and the work does not grow" + said
                        + ": this is the step's own error; rerun with half the time step and compare the values you "
                        "read")
            return ("with the default (untied) transfer the fluid's midpoint forces work on the bowing of the solid's "
                    "interface edges" + said + ": below a critical time step that work grows (a larger step removes "
                    "it), at a coarse step it is the step's own error (a smaller step reduces it); compare two runs "
                    "with different time steps")
        return ("the transfer is tied (straight_interface=True), so the midpoint work is not the cause: check that "
                "the start is in the solid's discrete equilibrium and rerun with a smaller time step")

    def _failure_note(self, step):
        """For a failing step: the energy balance reached before it, and the likely cause if it had grown."""
        if len(self.p_solid) < 2:
            return ""
        note = "; before it, " + self.energy_note(step)
        if self.warned is not None:
            note += f" (the run warned at step {self.warned}): " + self.energy_remedy(step)
        elif self.energy_state()[1] > self.limit():
            note += ": " + self.energy_remedy(step)
        return note

