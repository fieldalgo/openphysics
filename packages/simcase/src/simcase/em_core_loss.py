# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The optional ``core_loss`` block of the 2D eddy-current kinds: ``galerkin.core_loss`` on the solved flux density.

``core_loss: {"regions": {region: law}, "period": T}``. A law is ``{"law": "steinmetz", ...}`` or
``{"law": "bertotti", ...}`` with its loss at a reference frequency and peak flux density. ``em.eddy_current2d`` uses
``sinusoidal_core_loss`` at each frequency and takes no ``period``; ``em.transient_eddy2d`` uses ``waveform_core_loss`` over
the last ``period`` of the run. It is post-processing: the field does not change, and the loss is reported beside the Joule
loss, never added to it. A region that conducts in the solve is refused: both laws already contain eddy-current loss.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from physmat.kernels import told_apart

from . import em_axisymmetric as common
from . import em_harmonic as harmonic
from . import results_common

KEY = "core_loss"
COMMON = {"reference_frequency": "reference_frequency", "reference_magnetic_flux_density": "reference_magnetic_flux_density",
          "flux_density_exponent": "flux_density_exponent"}
LAWS = {"steinmetz": {"reference_core_loss_density": "reference_core_loss_density", **COMMON,
                      "frequency_exponent": "frequency_exponent"},
        "bertotti": {"reference_hysteresis_loss_density": "reference_hysteresis_loss_density",
                     "reference_excess_loss_density": "reference_excess_loss_density", **COMMON,
                     "electrical_conductivity": "electrical_conductivity", "thickness": "thickness"}}
PARTS = ("hysteresis_loss_density", "classical_loss_density", "excess_loss_density")
#: a window whose ends differ by more than this part of the range of B, or whose loss differs by more than ``SETTLED``
#: from the period before, is reported (the engine refuses a gap above 1e-2)
GAP_WARNING = 1e-3
SETTLED = 1e-2
#: a drive that differs from itself one period earlier by more than this part of its range does not repeat: refused
REPEATS = 1e-3
#: B that differs from the period before by more than this part of its range has not settled: reported
SETTLED_FIELD = 5e-3
#: a table drive whose own loss changes by more than this when it is read at the time steps only is reported
SAMPLING = 1e-2
#: how closely a period is a whole number of steps, and a sine's cycles a whole number in it
WHOLE = 1e-9
CYCLES = 1e-6
#: the fewest time steps in a cycle of a sine drive: the loss of a settled sine is then within 0.6 % of the time-harmonic
#: one (8 % at 4 steps, and below 2 the drive is another frequency)
STEPS_PER_CYCLE = 20
#: B that varies by less than this part of its size over the window is constant: rounding, not a waveform
CONSTANT = 1e-9
#: the classical part of a Bertotti law assumes sheets thinner than the skin depth; a sheet of this many skin depths under
#: a sine, or a waveform with the same error, is reported
SKIN_DEPTHS = 1.0
LINEAR = "relative_permeability is constant: the core does not saturate (electrical steel does near 2 T, ferrite near 0.4 T)"
NOTE = "beside the Joule loss, not part of it; no stacking factor is applied"


# ----------------------------------------------------------------------------- slots

def slots(p, period):
    """The slots of the block under the entry pattern ``p``; ``period`` False refuses the key."""
    r = f"{p}.{KEY}.regions.*"
    out = [{"pattern": f"{p}.{KEY}", "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{p}.{KEY}.regions", "kind": "structural", "forms": ["OBJECT"], "required": True},
           {"pattern": r, "kind": "structural", "forms": ["OBJECT"]},
           {"pattern": f"{r}.law", "kind": "enum", "values": sorted(LAWS), "required": True}]
    for key, quantity in {**LAWS["steinmetz"], **LAWS["bertotti"]}.items():
        forms = ["BD", "AV"] if key.endswith("_exponent") else ["QS", "AV"]
        out.append({"pattern": f"{r}.{key}", "kind": "quantity", "quantity": quantity, "forms": forms})
    if period:
        out.append({"pattern": f"{p}.{KEY}.period", "kind": "quantity", "quantity": "period", "forms": ["QS", "AV"],
                    "required": True})
    else:
        out.append({"pattern": f"{p}.{KEY}.period", "kind": "refused", "code": "E-CONTRACT",
                    "message": "a time-harmonic field is sinusoidal at its frequency; it takes no period"})
    return out


# ----------------------------------------------------------------------------- validation

def _law(spec):
    from galerkin.core_loss import BertottiLoss, SteinmetzLoss
    kind = SteinmetzLoss if spec["law"] == "steinmetz" else BertottiLoss
    return kind(**{key: float(spec[key]) for key in LAWS[spec["law"]]})


def laws(p) -> dict:
    """``{region: SteinmetzLoss or BertottiLoss}`` of a validated entry."""
    return {region: _law(spec) for region, spec in p[KEY]["regions"].items()}


def refuse_conducting(doc, h, p, path):
    """Refuse a core region that conducts. Called before the conductors are checked: they ask for every conducting region
    to be named as one, which is no way out for a core."""
    regions = harmonic.region_materials(h)
    for region in (p.get(KEY) or {}).get("regions") or {}:
        if region in regions and common.material_value(doc, regions[region], "electrical_conductivity", 0.0) > 0:
            at = f"{path}.{KEY}.regions.{region}"
            common.refuse(f"{at}: region {region!r} conducts (material {regions[region]!r}): the solve already gives its eddy "
                          "loss, which a loss law contains too. Give a laminated or ferrite core a material with "
                          "electrical_conductivity 0; the conductivity of its sheets belongs in a bertotti law", at)


def validate(doc, h, p, path):
    """The regions, laws and coefficients of the block (nothing to do without one)."""
    if KEY not in p:
        return
    regions = harmonic.region_materials(h)
    given = p[KEY]["regions"]
    if not given:
        common.refuse(f"{path}.{KEY}.regions: name at least one region with its loss law", f"{path}.{KEY}.regions",
                      "E-KEY-MISSING")
    for region, spec in given.items():
        at = f"{path}.{KEY}.regions.{region}"
        if region not in regions:
            common.refuse(f"{at}: {region!r} is not a material region of the component, or later "
                          f"features cover it (its regions: {sorted(regions)})", at,
                          "E-SELECTION-UNKNOWN")
        keys = LAWS[spec["law"]]
        extra = sorted(set(spec) - set(keys) - {"law"})
        if extra:
            common.refuse(f"{at}.{extra[0]}: a {spec['law']} law takes {', '.join(keys)}", f"{at}.{extra[0]}", "E-KEY-UNKNOWN")
        for key in keys:
            if key not in spec:
                common.refuse(f"{at}.{key}: a {spec['law']} law needs its {key}", f"{at}.{key}", "E-KEY-MISSING")
        try:
            _law(spec)
        except ValueError as exc:
            common.refuse(f"{at}: {exc}", at, "E-DOMAIN")


# ----------------------------------------------------------------------------- sheets against the skin depth

def skin_factor(ratio):
    """The classical loss of a sheet ``ratio`` skin depths thick over that of the thin-sheet term, at the same mean flux
    density: ``3 (sinh x - sin x) / (x (cosh x - cos x))``, 1 for a thin sheet and ``3 / x`` for a thick one."""
    x = np.asarray(ratio, dtype=float)
    y = np.clip(x, 0.1, 50.0)                                                  # the differences cancel below, exp overflows above
    exact = 3 * (np.sinh(y) - np.sin(y)) / (y * (np.cosh(y) - np.cos(y)))
    return np.where(x < 0.1, 1 - x ** 4 / 630, np.where(x > 50.0, 3 / np.maximum(x, 50.0), exact))


def _sheets(doc, p, region_materials):
    """``(region, spec, relative permeability, frequency at which the sheet is one skin depth thick)`` of each region
    with a Bertotti law."""
    from scipy.constants import mu_0
    for region, spec in p[KEY]["regions"].items():
        if spec["law"] == "bertotti" and region in region_materials:
            mu = float(np.real(common.material_value(doc, region_materials[region], "relative_permeability", 1.0)))
            yield region, spec, mu, 1 / (np.pi * mu_0 * mu * float(spec["electrical_conductivity"])
                                         * float(spec["thickness"]) ** 2)


def _warn_thick(doc, path, region, spec, mu, what, excess, fits):
    large = f"{excess:.3g} times too large" if excess >= 2 else f"{100 * (excess - 1):.3g} % too large"
    harmonic.warn(doc, "W-LAMINATION-THICK", f"{path}.{KEY}.regions.{region}.thickness", (
        f"region {region!r}: {what}. The classical part of the bertotti law assumes a sheet thinner than the skin depth; at "
        f"this relative_permeability ({mu:.6g}) it comes out {large}, and the hysteresis and excess parts "
        f"leave out the uneven flux too. {fits}. Otherwise use a thinner sheet, or a steinmetz law fitted at these frequencies"))


def check_sheets(doc, h, p, path, frequencies):
    """``W-LAMINATION-THICK`` of a time-harmonic document, at its highest frequency (found before the solve)."""
    if KEY not in p:
        return
    top = max(frequencies)
    for region, spec, mu, limit in _sheets(doc, p, harmonic.region_materials(h)):
        ratio = float(np.sqrt(top / limit))
        if ratio > SKIN_DEPTHS:
            d = float(spec["thickness"])
            _warn_thick(doc, path, region, spec, mu, f"its sheets are {d:.4g} m thick, {ratio:.3g} times the skin depth "
                        f"at {top:.6g} Hz ({d / ratio:.3g} m)", 1 / float(skin_factor(ratio)),
                        f"The law fits below about {limit:.4g} Hz here")


def waveform_excess(b, period, weight, limit) -> float:
    """How many times too large the classical part is for one period of ``b`` (S+1, M, 2), uniform steps, in elements of
    volume ``weight``: the thin-sheet loss of each harmonic is weighed with its own ``skin_factor``."""
    harmonics = np.fft.rfft(b[:-1], axis=0)[1:]
    order = np.arange(1, len(harmonics) + 1)
    loss = order ** 2 * ((np.abs(harmonics) ** 2).sum(axis=2) @ weight)
    true = float(loss @ skin_factor(np.sqrt(order / (period * limit))))
    return float(loss.sum()) / true if true > 0 else 1.0


def _check_sheets_in_time(doc, p, path, mesh, window, axisymmetric):
    """``W-LAMINATION-THICK`` from the solved flux density of the last period."""
    materials = harmonic.region_materials(_handoff(doc))
    points = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    side = points[:, 1:] - points[:, :1]
    weight = np.abs(side[:, 0, 0] * side[:, 1, 1] - side[:, 0, 1] * side[:, 1, 0])
    if axisymmetric:
        weight = weight * points[:, :, 0].mean(axis=1)
    period = float(p[KEY]["period"])
    for region, spec, mu, limit in _sheets(doc, p, materials):
        mine = _used(mesh, [region])
        excess = waveform_excess(window[:, mine], period, weight[mine], limit)
        if excess > 1 / float(skin_factor(SKIN_DEPTHS)):
            d = float(spec["thickness"])
            _warn_thick(doc, path, region, spec, mu, f"its sheets are {d:.4g} m thick and the skin depth at the "
                        f"{1 / period:.6g} Hz of the period is {d * np.sqrt(limit * period):.3g} m, less at its harmonics",
                        excess, f"The law fits a flux density whose harmonics that carry loss all lie below about {limit:.4g} Hz")


def _handoff(doc):
    from .thermal_regions import handoff_03
    return handoff_03(doc)


def check_width(doc, p, path, mesh):
    """``W-LAMINATION-THICK`` for a sheet thicker than its meshed region is wide (the shorter side of the box around it):
    usually a thickness in the wrong unit, though sheets stacked along the depth can be."""
    for region, spec in p[KEY]["regions"].items():
        if spec["law"] != "bertotti" or region not in mesh.region_names:
            continue
        nodes = np.asarray(mesh.nodes)[np.unique(np.asarray(mesh.triangles)[_used(mesh, [region])])]
        width, d = float(np.ptp(nodes, axis=0).min()), float(spec["thickness"])
        if d > width * (1 + WHOLE):
            harmonic.warn(doc, "W-LAMINATION-THICK", f"{path}.{KEY}.regions.{region}.thickness", (
                f"region {region!r}: one sheet is {d:.6g} m thick and the region only {width:.6g} m wide. Give the thickness of "
                "one lamination, not of the stack, and check its unit. Sheets stacked along the depth of a narrow region can be "
                "this thick; the classical part then takes them as wide sheets and is too large"))


def _drives(p):
    """``(where, drive)`` of every drive of the entry, ``where`` as ``group.name.key``."""
    for group in ("conductors", "coils"):
        for name, source in (p.get(group) or {}).items():
            for key in ("current", "electric_field", "electric_potential"):
                if key in source:
                    yield f"{group}.{name}.{key}", source[key]


def window_steps(doc, p, path) -> int:
    """The number of time steps in ``core_loss.period``: whole, at least 2 and inside the run; every sine drive has a
    whole number of cycles in it and at least ``STEPS_PER_CYCLE`` steps in each, and every drive repeats. 0 when the times are not uniform: the engine
    refuses those."""
    where = f"{path}.{KEY}.period"
    times = np.asarray(doc.si["study"]["time"], dtype=float)
    if np.ptp(np.diff(times)) > 1e-6 * np.diff(times).max():
        return 0
    period, step = float(p[KEY]["period"]), float(times[-1] - times[0]) / (len(times) - 1)
    count = round(period / step)
    if count < 2 or abs(count * step - period) > WHOLE * period:
        common.refuse(f"{where}: {period:.9g} s is {period / step:.9g} time steps; a period is a whole number of steps, at "
                      "least 2", where, "E-DOMAIN")
    if count > len(times) - 1:
        told = told_apart(period, times[-1] - times[0], spec=".9g")
        common.refuse(f"{where}: {told[0]} s is longer than the run ({told[1]} s)", where, "E-DOMAIN")
    for drive_, spec in _drives(p):
        if isinstance(spec, dict) and spec["waveform"] == "sine":
            cycles = float(spec["frequency"]) * period
            if round(cycles) < 1 or abs(cycles - round(cycles)) > CYCLES:
                common.refuse(f"{where}: {drive_} makes {cycles:.6g} cycles in {period:.9g} s; the period holds a whole "
                              "number of cycles of every sine drive", where, "E-DOMAIN")
            if count < STEPS_PER_CYCLE * round(cycles):
                common.refuse(f"study.time: {count / round(cycles):.4g} time steps in a cycle of {drive_}; a core loss needs "
                              f"at least {STEPS_PER_CYCLE} (use shorter steps)", "study.time", "E-DOMAIN")
        elif isinstance(spec, dict):
            values = np.interp(times, spec["time"], spec["values"])
            last = values[-count - 1:]
            earlier = min(len(times) - 1 - count, count) + 1                   # the steps that have one a period earlier
            off = np.abs(values[-earlier:] - values[-earlier - count:len(values) - count]).max()
            scale = np.ptp(last) or np.abs(values[-count - earlier:]).max()
            if scale and off > REPEATS * scale:
                common.refuse(f"{where}: {drive_} does not repeat after {period:.9g} s: in the last period it differs from the "
                              f"period before by {off / scale:.3g} of its range. The period is wrong, or the drive still "
                              "changes (then run at least two equal periods at the end)", where, "E-DOMAIN")
    return count


def sampled_loss_ratio(times, count, spec, law) -> float:
    """The loss ``law`` gives a table drive's own last period when it is read at the time steps only, over the loss with
    its corners. In a linear, nonconducting core B follows the current, and the loss has this ratio."""
    from galerkin.core_loss import waveform_core_loss
    start, end = times[-count - 1], times[-1]
    corners = np.asarray(spec["time"], dtype=float)
    steps = times[-count - 1:]
    corners = corners[(corners > start) & (corners < end)]
    corners = corners[np.abs(corners[:, None] - steps).min(axis=1) > 1e-6 * (end - start) / count] if len(corners) else corners
    exact = np.union1d(steps, corners)

    def loss(at):
        x = np.interp(at, spec["time"], spec["values"])
        x = x - 0.5 * (scale_high + scale_low)
        b = np.stack([x, np.zeros(len(x))], axis=1)[:, None, :] * (2 * law.reference_magnetic_flux_density
                                                                  / (scale_high - scale_low))
        return float(waveform_core_loss(magnetic_flux_density=b, time=at, loss=law).core_loss_density[0])
    shape = np.interp(exact, spec["time"], spec["values"])
    scale_high, scale_low = shape.max(), shape.min()
    if scale_high <= scale_low:
        return 1.0
    whole = loss(exact)
    return loss(steps) / whole if whole > 0 else 1.0


def check_sampling(doc, p, path):
    """``W-WAVEFORM-SAMPLING`` for the table drive whose own loss the time steps change most (found before the solve)."""
    count = window_steps(doc, p, path)
    if not count:
        return
    times = np.asarray(doc.si["study"]["time"], dtype=float)
    worst = (0.0, 1.0, None)
    for drive_, spec in _drives(p):
        if isinstance(spec, dict) and spec["waveform"] == "table":
            for law in laws(p).values():
                try:
                    ratio = sampled_loss_ratio(times, count, spec, law)
                except ValueError:                                             # the period does not close: said after the solve
                    continue
                worst = max(worst, (abs(ratio - 1), ratio, drive_), key=lambda x: x[0])
    if worst[0] > SAMPLING:
        harmonic.warn(doc, "W-WAVEFORM-SAMPLING", "study.time", (
            f"the {count} time steps in a period do not follow the table of {worst[2]}: read at the steps only, its own core "
            f"loss is {worst[1]:.3g} times that of the table. Put the table's corners on time steps, or use shorter steps"))


# ----------------------------------------------------------------------------- the loss

@dataclass
class CoreLoss:
    """The core loss of a run: ``results`` holds galerkin's ``CoreLossResult`` at each frequency (time-harmonic) or the one of
    the last period (transient); ``window`` is None or the transient window's data."""
    mesh: object
    laws: dict
    results: list
    axisymmetric: bool
    depth: float | None
    #: the largest flux density in the regions with a law (T), at any instant
    peak: float
    #: the regions with a Bertotti law whose material has a relative_permeability of 1
    nonmagnetic: list
    window: dict | None = None

    @property
    def total_name(self) -> str:
        return "core_loss" if self.axisymmetric else "core_loss_per_depth"

    def total(self, density, regions=None) -> float:
        """W (axisymmetric) or W/m of a density (M,) W/m^3, over ``regions`` or the whole mesh."""
        from galerkin.core_loss import core_loss_total
        return core_loss_total(self.mesh, core_loss_density=density, regions=regions, axisymmetric=self.axisymmetric)

    def _shape(self, values):
        return np.asarray(values[0]) if self.window is not None else np.stack([np.asarray(v) for v in values])

    def arrays(self) -> dict:
        """``core_loss_density``, its three parts when every law is Bertotti's, and the total: with the frequency as first
        axis for a time-harmonic run."""
        out = {"core_loss_density": self._shape([r.core_loss_density for r in self.results])}
        if self.results[0].hysteresis_loss_density is not None:
            out.update({k: self._shape([getattr(r, k) for r in self.results]) for k in PARTS})
        out[self.total_name] = self._shape([self.total(r.core_loss_density) for r in self.results])
        return out

    def field_specs(self) -> dict:
        axis = "" if self.window is not None else "frequencies"
        return {k: {"quantity": k, "shape": list(np.shape(a)), "location": (
            (axis or "run") if k == self.total_name else f"{axis}_triangles" if axis else "triangles")}
            for k, a in self.arrays().items()}

    def _value(self, values):
        if self.window is not None:
            return results_common.value_object(values[0], self.total_name)
        return results_common.tagged_array(values, self.total_name)

    def summary(self) -> dict:
        def totals(regions, **first):
            row = {**first, self.total_name: self._value([self.total(r.core_loss_density, regions) for r in self.results])}
            results_common.add_depth_totals(row, self.depth)
            return row
        out = totals(None)
        out["regions"] = {r: totals(r, law="steinmetz" if type(law).__name__ == "SteinmetzLoss" else "bertotti")
                          for r, law in self.laws.items() if r in self.mesh.region_names}
        out["maximum_magnetic_flux_density"] = results_common.value_object(self.peak, "magnetic_flux_density")
        out["note"], out["material"] = NOTE, LINEAR
        if self.nonmagnetic:
            out["skin_depth_of_the_sheets"] = self._nonmagnetic()
        if self.window is not None:
            out["window"] = self.window
        return out

    def _nonmagnetic(self) -> str:
        return (f"{', '.join(self.nonmagnetic)}: relative_permeability is 1 (the default), so the sheets are compared with the "
                "skin depth of a nonmagnetic metal; give the material the relative_permeability of its steel")

    def result_lines(self) -> list:
        unit = "W" if self.axisymmetric else "W/m"
        values = ", ".join(f"{self.total(r.core_loss_density):.8g}" for r in self.results)
        more = [f"largest flux density in the core regions {self.peak:.4g} T; {LINEAR}"]
        if self.nonmagnetic:
            more.append(self._nonmagnetic())
        if self.window is None:
            return [f"core loss {values} {unit} (sinusoidal, not in the Joule loss)", *more]
        w = self.window
        before = w["change_from_previous_period"]
        return [f"core loss {values} {unit} (not in the Joule loss), over {w['start']['value']:.8g} s to "
                f"{w['end']['value']:.8g} s; ends of B differ by {w['largest_periodicity_gap']:.3g} of its range; " + (
                    "settling not checked" if before is None else f"{before:.3g} from the period before"), *more]


def _nonmagnetic(doc, p) -> list:
    return [region for region, _spec, mu, _limit in _sheets(doc, p, harmonic.region_materials(_handoff(doc))) if mu == 1]


def time_harmonic(doc, p, path, mesh, solved, depth) -> CoreLoss:
    from galerkin.core_loss import sinusoidal_core_loss
    table = laws(p)
    b = np.stack([np.asarray(s.magnetic_flux_density) for s in solved])[:, _used(mesh, table)]
    # the semi-major axis of the ellipse that B traces
    peak = np.sqrt((np.sum(np.abs(b) ** 2, axis=2) + np.abs(np.sum(b ** 2, axis=2))) / 2).max(initial=0.0)
    return CoreLoss(mesh, table, [sinusoidal_core_loss(magnetic_flux_density=s.magnetic_flux_density, frequency=s.frequency,
                                                       loss=table, mesh=mesh) for s in solved], False, depth, float(peak), _nonmagnetic(doc, p))


def transient(doc, p, path, mesh, solved, axisymmetric, depth) -> CoreLoss:
    """The loss over the last period; findings on a field that has not settled go to ``doc.diagnostics``."""
    from galerkin.core_loss import NEGLIGIBLE_RANGE, waveform_core_loss
    where = f"{path}.{KEY}.period"
    n, table = window_steps(doc, p, path), laws(p)
    b, t = np.asarray(solved.magnetic_flux_density), np.asarray(solved.time)
    window, used = b[-n - 1:], _used(mesh, table)
    span = np.ptp(window, axis=0).max(axis=1)
    if span[used].max(initial=0.0) <= CONSTANT * np.abs(window[:, used]).max(initial=0.0) and np.any(window[:, used]):
        common.refuse(f"{path}.{KEY}: the flux density of the core regions is constant over the period; a constant flux has "
                      "no core loss. Leave core_loss out", f"{path}.{KEY}")
    try:
        last = waveform_core_loss(magnetic_flux_density=b[-n - 1:], time=t[-n - 1:], loss=table, mesh=mesh)
    except ValueError as exc:
        common.refuse(f"{where}: the last {float(p[KEY]['period']):.9g} s of the run are not one period: {exc}. Run longer, "
                      "or correct the period", where)
    peak = float(np.sqrt(np.sum(b[:, used] ** 2, axis=2)).max(initial=0.0))
    out = CoreLoss(mesh, table, [last], axisymmetric, depth, peak, _nonmagnetic(doc, p), {})
    check_width(doc, p, path, mesh)
    _check_sheets_in_time(doc, p, path, mesh, window, axisymmetric)
    # the elements the engine judges: those whose B varies by more than NEGLIGIBLE_RANGE of the largest variation
    judged = used & (span > NEGLIGIBLE_RANGE * span[used].max(initial=0.0))
    gap, total = float(np.max(last.periodicity_gap[judged], initial=0.0)), out.total(last.core_loss_density)
    change, moved, reason = None, None, "the run holds one period only"
    first = max(len(t) - 1 - 2 * n, 1)                                         # index 0 is the rest state, not the field
    if len(t) > 2 * n and np.any(judged):
        now, then = b[first + n:][:, judged], b[first:len(t) - n][:, judged]
        moved = float((np.abs(now - then).max(axis=(0, 2)) / span[judged]).max())
    if len(t) > 2 * n:
        try:
            before = waveform_core_loss(magnetic_flux_density=b[-2 * n - 1:-n], time=t[-2 * n - 1:-n], loss=table, mesh=mesh)
            previous = out.total(before.core_loss_density)
            change = abs(total - previous) / max(total, previous) if max(total, previous) > 0 else 0.0
        except ValueError:
            reason = "the period before does not close"
    vo = results_common.value_object
    out.window = {"start": vo(t[-n - 1], "time"), "end": vo(t[-1], "time"), "steps": n, "largest_periodicity_gap": gap,
                  "largest_difference_from_previous_period": moved, "change_from_previous_period": change}
    found = []
    if gap > GAP_WARNING:
        found.append(f"the flux density at the two ends of the core-loss window differs by {gap:.3g} of its range")
    if change is None:
        tables = [drive for drive, spec in _drives(p) if isinstance(spec, dict) and spec["waveform"] == "table"]
        what = "settling was not checked"
        if tables and len(t) == n + 1:
            what = (f"neither settling nor the period of {', '.join(tables)} was checked (a wrong period gives a wrong loss; "
                    "two periods or more in the run check it)")
        found.append(f"{what}: {reason}")
    elif change > SETTLED:
        found.append(f"the core loss changed by {change:.3g} from the period before")
    if moved is not None and moved > SETTLED_FIELD:
        found.append(f"the drives repeat, but the flux density differs from the period before by {moved:.3g} of its range: the "
                     "field has not settled")
    if found:
        harmonic.warn(doc, "W-PERIODIC-STATE", where, "; ".join(found) + ". The core loss is that of a settled periodic "
                      "field; run more periods and compare")
    return out


def _used(mesh, table):
    names = list(mesh.region_names)
    return np.isin(np.asarray(mesh.regions), [names.index(r) for r in table if r in names])
