# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.crack_growth``: the fatigue life of the crack of a ``mechanics.crack3d`` document.

The run meshes and solves the document again at crack lengths between its own and ``final_crack_length``, takes the
mean K_I along the front at each and integrates the Paris law over that table (``galerkin.crack_growth_life``).

One length describes the crack only while its front keeps its shape. So a crack across the whole width (assumed to keep
a straight front) and an embedded circular crack (assumed to stay a circle) are taken, and the run stops when K_I along
the front differs by more than ``EVEN`` or K_II or K_III reach that part of K_I. Embedded ellipses are refused. A
surface crack has two lengths and a method of its own (``surface_crack_life``).
"""

from __future__ import annotations

import time
import warnings
from dataclasses import dataclass

import numpy as np
from physmat.kernels import told_apart

from . import surface_crack_life as surface
from .diagnostics import DocumentError

WHERE = "results.crack_growth"
TYPES = ("mechanics.crack3d",)
#: K_I may differ along the front, and K_II and K_III may reach, this part of the mean K_I
EVEN = 0.05
#: the crack lengths solved, the document's own and the final one included
DEFAULT_LENGTHS, FEWEST_LENGTHS, MOST_LENGTHS = 6, 3, 50
LAW_KEYS = ("reference_growth_rate", "reference_stress_intensity_range", "paris_exponent")
SCALE = "W-CRACK-GROWTH-SCALE"
LENGTHS = "W-CRACK-LENGTHS"
#: a relative change of the life with every other length left out, either half of them, above this is warned about; the life itself is off by about a third of
#: the change, since the interpolation of ln K is of second order
ESTIMATE_WARNED = 0.05
OPTIONAL_KEYS = ("threshold_stress_intensity_range", "fracture_toughness", "walker_exponent")
MATERIAL_KEYS = LAW_KEYS + OPTIONAL_KEYS
#: the arrays a run with results.crack_growth adds, after its own: name -> (registry quantity, location)
FIELDS = {
    "table_crack_length": ("crack_length", "crack_growth_table"),
    "table_mean_opening_stress_intensity_factor": ("opening_stress_intensity_factor", "crack_growth_table"),
    "table_largest_opening_stress_intensity_factor": ("opening_stress_intensity_factor", "crack_growth_table"),
    **surface.FIELDS,
    "life_crack_length": ("crack_length", "crack_growth_curve"),
    "life_load_repeats": ("load_repeats", "crack_growth_curve"),
}


def _refuse(message, path=WHERE, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


def slots() -> list[dict]:
    """The rows of ``results.crack_growth``; a document of another physics type is refused by name."""
    return [{"pattern": WHERE, "kind": "structural", "forms": ["OBJECT"], "read_types": list(TYPES),
             "unread_message": f"{WHERE} grows the crack of {TYPES[0]}, the only type that has one"},
            {"pattern": f"{WHERE}.final_crack_length", "kind": "quantity", "quantity": "crack_length",
             "forms": ["QS", "AV"], "required": True},
            {"pattern": f"{WHERE}.crack_length_count", "kind": "index", "default": DEFAULT_LENGTHS,
             "default_reason": "structural default: the crack lengths solved, spaced by a constant ratio"},
            {"pattern": f"{WHERE}.load_factor", "kind": "quantity", "quantity": "load_factor", "forms": ["SL", "TA"],
             "required": True},
            {"pattern": f"{WHERE}.periodic", "kind": "bool", "required": True},
            {"pattern": f"{WHERE}.{surface.RATIO_KEY}", "kind": "quantity", "quantity": surface.RATIO_KEY,
             "forms": ["BD", "AV"]}]


def requested(doc):
    """The document's ``results.crack_growth``, or None."""
    return (doc.si.get("results") or {}).get("crack_growth")


def _entry(doc):
    (name, p), = doc.si["physics"].items()
    return p, f"physics.{name}.crack"


def is_surface_crack(doc) -> bool:
    """Whether the crack is a semi-ellipse that opens into a side which is not a symmetry plane."""
    from . import mechanics_crack3d as c3
    crack, mouths = c3.box_crack(doc)
    return crack.across is None and len(mouths) > len(c3._halves(_entry(doc)[0], mouths))


def _depth_and_surface(doc) -> tuple[str, str]:
    """The names of the axes along a surface crack's depth and along the surface."""
    from . import mechanics_crack3d as c3
    crack, mouths = c3.box_crack(doc)
    return tuple("xyz"[axis] for axis in surface.axes_of(mouths, c3._halves(_entry(doc)[0], mouths), crack))


def assumption(doc) -> str:
    if is_surface_crack(doc):
        return surface.SurfaceCrackGrowth.assumption
    return ("the crack across the whole width keeps a straight front" if _entry(doc)[0]["crack"]["shape"] == "through"
            else "the circular crack stays a circle")


def crack_length(doc) -> float:
    """The length of a crack across the width, the radius of a circular one or the depth of a surface crack, in m."""
    crack = _entry(doc)[0]["crack"]
    if is_surface_crack(doc):
        return float(crack["semi_axes"][_depth_and_surface(doc)[0]])
    return float(crack["length"] if crack["shape"] == "through" else next(iter(crack["semi_axes"].values())))


def lengths(doc) -> np.ndarray:
    """(P,) m: the crack lengths to solve, from the document's own to the final one, spaced by a constant ratio."""
    spec, first = requested(doc), crack_length(doc)
    last, count = float(spec["final_crack_length"]), int(spec["crack_length_count"])
    out = first * (last / first) ** (np.arange(count) / (count - 1))
    out[0], out[-1] = first, last
    return out


def _scale(crack) -> float:
    """The smaller of a crack's length (or radius) and the distance from its front to the nearest side, in m."""
    low, high, centre = (np.array(v) for v in (crack.lower, crack.upper, crack.centre))
    sides = [centre[crack.axis] - low[crack.axis], high[crack.axis] - centre[crack.axis]]
    if crack.across is not None:                        # ``centre`` is on the front
        grow = 3 - crack.axis - crack.across
        return float(min(*sides, centre[grow] - low[grow], high[grow] - centre[grow]))
    return float(min(*sides, *(v for a, r in crack.semi_axes for v in (
        r, *(room - r for room in (centre[a] - low[a], high[a] - centre[a]) if room > 0)))))


def at_length(doc, length, surface_half_length=None):
    """A copy of the validated document with a crack of ``length``, for a surface crack the depth, with its half length
    at the surface (by default the document's). The element size keeps its ratio to the smaller of the crack's length and
    the distance from the front to the nearest side, within what the integration tubes take."""
    from . import mechanics_crack3d as c3
    out = doc.copy()                                    # the resolved values too; ``data`` stays what the author wrote
    crack = _entry(out)[0]["crack"]
    if is_surface_crack(doc):
        depth, along = _depth_and_surface(doc)
        axes = {depth: float(length), along: float(crack["semi_axes"][along] if surface_half_length is None
                                                   else surface_half_length)}
        if axes == {k: float(v) for k, v in crack["semi_axes"].items()}:
            return out
        crack["semi_axes"] = {axis: axes[axis] for axis in crack["semi_axes"]}
    elif length == crack_length(doc):
        return out
    elif crack["shape"] == "through":
        crack["length"] = float(length)
    else:
        crack["semi_axes"] = {axis: float(length) for axis in crack["semi_axes"]}
    shorter, longer = c3.box_crack(doc)[0], c3.box_crack(out)[0]
    size = float(doc.si["mesh"]["element_size"]) * _scale(longer) / _scale(shorter)
    out.si["mesh"]["element_size"] = min(size, 0.98 * c3.largest_element_size(longer))
    return out


def validate(doc, mouths, halves) -> None:
    """Refuse growth constants no one asked for, a crack one length does not describe, and lengths out of the box."""
    from . import mechanics_crack3d as c3
    spec, name = requested(doc), doc.component.background["material"]
    if spec is None:
        for key, record in doc.si["materials"].items():
            for constant in MATERIAL_KEYS:
                if constant in record:
                    _refuse(f"read by {WHERE} only, which this document does not ask for", f"materials.{key}.{constant}")
        return
    record, (p, path) = doc.si["materials"][name], _entry(doc)
    for key in LAW_KEYS:
        if key not in record:
            _refuse(f"{WHERE} needs the constants of the Paris law, {', '.join(LAW_KEYS)}", f"materials.{name}.{key}",
                    "E-PROPERTY-MISSING")
    crack = p["crack"]
    instead = (f". Without {WHERE} the run gives K along the front of this crack; run it for each size you choose")
    at_surface = is_surface_crack(doc)
    if at_surface:
        surface.validate(doc, spec, record, name, c3.box_crack(doc)[0], mouths, halves)
    elif surface.RATIO_KEY in spec:
        _refuse("read for a surface crack only; this crack meets no free surface that would slow it, or is taken to keep "
                "a straight front", f"{WHERE}.{surface.RATIO_KEY}")
    if crack["shape"] == "elliptical" and not at_surface:
        axes = [float(v) for v in crack["semi_axes"].values()]
        if max(axes) > min(axes) * (1 + 1e-9):
            _refuse("K differs along the front of an ellipse, so its shape changes as it grows and one length does not "
                    "describe it; an embedded crack must be a circle (equal semi_axes)" + instead)
    if "integration_annulus_radii" in crack:
        _refuse(f"the default tubes are used with {WHERE}, because they follow the crack's length",
                f"{path}.integration_annulus_radii")
    count = int(spec["crack_length_count"])
    if not FEWEST_LENGTHS <= count <= MOST_LENGTHS:
        _refuse(f"give from {FEWEST_LENGTHS} to {MOST_LENGTHS} crack lengths", f"{WHERE}.crack_length_count", "E-DOMAIN")
    load = np.asarray(spec["load_factor"], dtype=float)
    if not load.size or not np.isfinite(load).all():
        _refuse("give one or more finite numbers", f"{WHERE}.load_factor", "E-DOMAIN")
    if np.ptp(np.maximum(load, 0.0)) == 0:
        _refuse("the history has no cycle that opens the crack: a load factor below zero closes it, and a constant "
                "load does not grow it", f"{WHERE}.load_factor", "E-DOMAIN")
    first, last, at = crack_length(doc), float(spec["final_crack_length"]), f"{WHERE}.final_crack_length"
    if not last > first * (1 + 1e-9):
        told = told_apart(last, first)
        _refuse(f"{told[0]} m must be above the crack's own length, {told[1]} m", at, "E-DOMAIN")
    # the box takes every shorter crack when it takes the longest
    try:
        c3.box_crack(at_length(doc, last))
    except DocumentError as exc:
        _refuse(f"the box does not take the crack at this length: {exc}", at, exc.code)


def summary_lines(doc) -> list[str]:
    spec = requested(doc)
    if spec is None:
        return []
    return [f"  crack growth: from {crack_length(doc):.6g} to {float(spec['final_crack_length']):.6g} m, "
            f"{int(spec['crack_length_count'])} lengths solved, "
            f"{'one period of a repeating history' if spec['periodic'] else 'the history once'}; assumes that "
            f"{assumption(doc)}"]


def vertices_used(front) -> np.ndarray:
    """(P,) bool: every vertex of the front but the ends without a K and the vertices next to them."""
    used = np.ones(len(front.position), dtype=bool)
    no_value = front.front_end & ~front.on_symmetry_plane | np.isnan(front.opening_stress_intensity_factor[0])
    for i in np.flatnonzero(no_value):
        used[max(i - 1, 0):i + 2] = False
    return used


def mean_opening(front) -> tuple[float, np.ndarray]:
    """``(mean K_I along the front weighted by length, the vertices used)``, first tube."""
    k, used = front.opening_stress_intensity_factor[0], vertices_used(front)
    if used.sum() < 2:
        _refuse("fewer than two vertices of the crack front have a K to average; use a smaller mesh.element_size",
                "mesh.element_size", "E-DOMAIN")
    step = np.linalg.norm(np.diff(front.position, axis=0), axis=1) * (used[1:] & used[:-1])
    weight = np.zeros(len(k))
    weight[1:] += step / 2
    weight[:-1] += step / 2
    if not front.front_end.any():                                   # a closed front: the last vertex meets the first
        weight[[0, -1]] += np.linalg.norm(front.position[-1] - front.position[0]) / 2
    return float(weight[used] @ k[used] / weight[used].sum()), used


def largest_change(life, others) -> float:
    """The largest relative change of ``repeats_to_end`` from ``life`` to ``others``; nan when none has a number, inf when one
    ends in another way."""
    if any(other.status != life.status for other in others):
        return float("inf")
    if not 0 < life.repeats_to_end < np.inf:
        return float("nan")
    return max(abs(other.repeats_to_end / life.repeats_to_end - 1) for other in others)


@dataclass
class CrackGrowth:
    """Growth of the document's crack. ``crack_length`` (P,), ``mean_stress_intensity_factor`` and
    ``largest_stress_intensity_factor`` are the table; ``life`` is the ``galerkin.crack_growth.CrackGrowthLife`` of the
    mean K_I and ``life_from_largest`` that of the largest K_I on the front. ``lives_from_half`` are those of the mean over
    every other length (``surface.halves``), which tell whether the lengths are close enough."""

    spec: dict
    assumption: str
    crack_length: np.ndarray
    mean_stress_intensity_factor: np.ndarray
    largest_stress_intensity_factor: np.ndarray
    variation: np.ndarray
    other_modes: np.ndarray
    element_size: np.ndarray
    life: object
    life_from_largest: object
    lives_from_half: tuple
    seconds: float

    @property
    def warnings(self) -> list[str]:
        change = self.interval_estimate
        if not change > ESTIMATE_WARNED:                                 # nan: a life without a number
            return []
        return [f"without every other crack length the life {surface.ends_otherwise(change)} (more than {100 * ESTIMATE_WARNED:g} %); "
                f"raise {WHERE}.crack_length_count"]

    @property
    def interval_estimate(self) -> float:
        """The larger relative change of the life when every other length is left out; nan when the lives have no number, inf
        when one of them ends in another way."""
        return largest_change(self.life, self.lives_from_half)

    def arrays(self) -> dict:
        return {"table_crack_length": self.crack_length,
                "table_mean_opening_stress_intensity_factor": self.mean_stress_intensity_factor,
                "table_largest_opening_stress_intensity_factor": self.largest_stress_intensity_factor,
                "life_crack_length": np.asarray(self.life.crack_length, dtype=float),
                "life_load_repeats": np.asarray(self.life.repeats, dtype=float)}

    def lines(self) -> list[str]:
        def told(life):
            end = f"at {life.final_crack_length:.6g} m"
            return {"final_length": f"{life.repeats_to_end:.6g} repeats of the history to the final length",
                    "fracture": f"{life.repeats_to_end:.6g} repeats of the history to fracture {end}",
                    "arrested": f"the crack stops {end}: every cycle is at or below the threshold"}[life.status]
        estimate = self.interval_estimate
        return [f"crack growth: {told(self.life)}",
                f"  with the largest K_I on the front instead of the mean: {told(self.life_from_largest)}",
                f"  assumed: {self.assumption}; K_I along the front differs by {100 * self.variation.max():.2g} % at most "
                f"(refused above {100 * EVEN:g} %)",
                "  without every other crack length the life "
                + ("has no number to compare" if np.isnan(estimate) else f"{surface.ends_otherwise(estimate)}")]

    def summary(self) -> dict:
        from .results_common import tagged_array as ta, value_object as vo

        def told(life):
            return {"status": life.status, "repeats_to_end": vo(life.repeats_to_end, "load_repeats"),
                    "final_crack_length": vo(life.final_crack_length, "crack_length")}
        k = "opening_stress_intensity_factor"
        return {**told(self.life), "from_the_largest_k_on_the_front": told(self.life_from_largest),
                "assumption": self.assumption, "allowed_variation_along_front": EVEN,
                "largest_variation_along_front": float(self.variation.max()),
                "relative_change_without_every_other_length": (
                    self.interval_estimate if np.isfinite(self.interval_estimate) else None),
                "load_below_zero": "closes the crack; only the part of a cycle above zero load grows it",
                "periodic": bool(self.spec["periodic"]),
                "load_factor": ta(self.spec["load_factor"], "load_factor"),
                "table": {"crack_length": ta(self.crack_length, "crack_length"),
                          "mean_" + k: ta(self.mean_stress_intensity_factor, k),
                          "largest_" + k: ta(self.largest_stress_intensity_factor, k),
                          "variation_along_front": [float(v) for v in self.variation],
                          "largest_other_mode_over_mean_opening": [float(v) for v in self.other_modes],
                          "element_size": ta(self.element_size, "element_size")}}


def _row(result, length):
    """(mean K_I, largest K_I, variation, other modes) at one length; refused where the assumption does not hold."""
    front, at = result.front, f"at the crack length {length:.6g} m"
    k1, k2, k3 = (getattr(front, f"{m}_stress_intensity_factor")[0] for m in ("opening", "sliding", "tearing"))
    mean, used = mean_opening(front)
    if not mean > 0:
        _refuse(f"{at} the mean K_I along the front is {mean:.6g} N/m^(3/2): the document's loads close the crack. Give "
                f"loads that open it, and the sign of the history in {WHERE}.load_factor", WHERE, "E-DOMAIN")
    variation = float(np.ptp(k1[used])) / mean
    other = float(np.abs([k2[used], k3[used]]).max()) / mean
    if variation > EVEN:
        _refuse(f"{at} K_I differs along the front by {100 * variation:.3g} % of its mean, from {k1[used].min():.6g} to "
                f"{k1[used].max():.6g} N/m^(3/2) (at most {100 * EVEN:g} %): the front does not keep its shape, so one "
                f"length does not describe the growth. A shorter final_crack_length may still be taken. Without {WHERE} "
                "the run gives K along the front", WHERE, "E-DOMAIN")
    if other > EVEN:
        _refuse(f"{at} K_II or K_III reaches {100 * other:.3g} % of the mean K_I (at most {100 * EVEN:g} %): the crack "
                "would leave its plane, which this growth law does not describe. A shorter final_crack_length may still be "
                "taken", WHERE, "E-DOMAIN")
    return mean, float(k1[used].max()), variation, other


def prepare(doc) -> list:
    """``[(document, (mesh, front vertices))]`` of the lengths after the document's own: every mesh is made, and refused
    when it is too large, before the first solve. Empty when the document does not ask."""
    from . import mechanics_crack3d as c3
    if requested(doc) is None or is_surface_crack(doc):          # the shapes of a surface crack come from its solves
        return []
    out = []
    for a in lengths(doc)[1:]:
        longer = at_length(doc, a)
        try:
            out.append((longer, c3.build_mesh(longer)))
        except DocumentError as exc:
            path = f"{WHERE}.final_crack_length"
            raise DocumentError(f"{path}: at the crack length {a:.6g} m, with elements of "
                                f"{longer.si['mesh']['element_size']:.3g} m at the front: {exc}. A shorter "
                                "final_crack_length may be enough: elements shrink as the front nears a side",
                                path=path, code=exc.code) from exc
    return out


def grow(doc, first, longer, solve):
    """``_grow``; what the engine says of the scales of its input becomes one ``W-CRACK-GROWTH-SCALE`` of the document,
    however many lives were computed, and lengths too far apart a ``W-CRACK-LENGTHS``."""
    if requested(doc) is None:
        return None
    from galerkin.crack_growth import CrackGrowthScaleWarning
    from physmat.units import Diagnostic
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", CrackGrowthScaleWarning)
        growth = _grow(doc, first, longer, solve)
    told = []
    for w in caught:
        if issubclass(w.category, CrackGrowthScaleWarning):
            told.append(str(w.message))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    if told:
        doc.diagnostics.append(Diagnostic(SCALE, WHERE, told[0]))
    for text in growth.warnings if growth is not None else ():
        doc.diagnostics.append(Diagnostic(LENGTHS, f"{WHERE}.crack_length_count", text))
    return growth


def _grow(doc, first, longer, solve):
    """``CrackGrowth``, or ``SurfaceCrackGrowth`` for a surface crack, from the run ``first`` at the document's own length
    and ``solve(document, mesh)`` at the others."""
    spec = requested(doc)
    from galerkin.crack_growth import crack_growth_life
    start, a = time.perf_counter(), lengths(doc)
    record = doc.si["materials"][doc.component.background["material"]]
    history = np.asarray(spec["load_factor"], dtype=float)
    law = dict(load_factor=history, periodic=bool(spec["periodic"]),
               **{key: float(record[key]) for key in MATERIAL_KEYS if key in record})
    if is_surface_crack(doc):
        from . import mechanics_crack3d as c3
        toughness = law.pop("fracture_toughness", None)
        return surface.grow(doc, {**spec, "load_factor": history.tolist()}, a, first,
                            lambda depth, half: at_length(doc, depth, half),
                            lambda document: solve(document, c3.build_mesh(document)[0]), law, toughness)
    rows = [_row(first, a[0])]
    for length, (document, (mesh, _front)) in zip(a[1:], longer):
        rows.append(_row(solve(document, mesh), length))
    mean, largest, variation, other = (np.array(v) for v in zip(*rows))
    life, from_largest, *from_half = [
        crack_growth_life(crack_length=a[i], stress_intensity_factor=k[i], **law)
        for k, i in ((mean, slice(None)), (largest, slice(None)), *((mean, half) for half in surface.halves(len(a))))]
    sizes = np.array([float(d.si["mesh"]["element_size"]) for d in (doc, *(d for d, _m in longer))])
    return CrackGrowth({**spec, "load_factor": history.tolist()}, assumption(doc), a, mean, largest, variation, other,
                       sizes, life, from_largest, tuple(from_half), time.perf_counter() - start)
