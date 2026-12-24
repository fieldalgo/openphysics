# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.crack_growth`` of a surface crack: its depth a and half length c grow at rates of their own.

The method is Newman and Raju's (NASA TP-1578, 1979, appendix A; NASA TM-85787, 1984, equations (3) and (4)): the crack
stays a semi-ellipse, and the Paris law holds separately at the deepest point A and at the surface B,

    da/dN = v (dK_A / K_ref)^m,     dc/dN = v (beta dK_B / K_ref)^m,

so the shape follows dc/da = (beta K_B / K_A)^m, whatever the rate v and the size of the load. ``beta`` is the
document's ``surface_growth_ratio``.

K has no value at a free surface, so K_B is extrapolated from the vertices inside (``surface_opening``). The path is
found in ln a by Heun's method, two solves a step (``follow``), and three more solves with c longer by ``NUDGE`` give
how K depends on c. A step is shortened where the surface would grow by more than ``LARGEST_STEP`` in ln c: a crack
deeper than it is wide grows much faster along the surface than in depth. With the solved K the path is integrated again
in small steps (``NearPath``, ``integrate``), which costs no solve, and once more with K_B changed, without beta and
without every other solved depth (``path_and_life``).
"""

from __future__ import annotations

import dataclasses
import time
from dataclasses import dataclass

import numpy as np

from .diagnostics import DocumentError

WHERE = "results.crack_growth"
RATIO_KEY = "surface_growth_ratio"
#: the deepest final crack, over the thickness: the range of TP-1578's finite-element results
DEEPEST = 0.8
#: the largest a / c at the start: the path was compared with direct integration up to 2.8
DEEPEST_SHAPE = 3.0
#: the largest change of ln c in one step of the path
LARGEST_STEP = 0.5
#: the depths solved at most, the steps shortened at the start included
MOST_DEPTHS = 50
#: a relative change of the life or of c without every other solved depth above this is warned about
ESTIMATE_WARNED = 0.01
#: vertices needed to extrapolate K to the surface
FEWEST_VERTICES = 4
#: the relative step in c of the three solves that measure the sensitivity
NUDGE = 0.05
#: steps of the second integration in each interval between two solved depths
FINER = 16
#: the change of K_B whose effect on the life is told
K_BAND = 0.05
RATIO_NOTE = ("0.9 is Newman and Raju's value for a load ratio R <= 0, and 0.9 + 0.2 R^2 - 0.1 R^4 theirs for R >= 0 "
              "(NASA TM-85787, 1984), fitted to tests of aluminium alloys; 1 means no correction")
K_NOTE = ("extrapolated from the vertices inside, with the shape of Newman and Raju's equation; it is no "
          "independent value of K at the surface, where the singularity is not the square-root one")
FIELDS = {
    "table_surface_half_length": ("crack_length", "crack_growth_table"),
    "table_deepest_opening_stress_intensity_factor": ("opening_stress_intensity_factor", "crack_growth_table"),
    "table_surface_opening_stress_intensity_factor": ("opening_stress_intensity_factor", "crack_growth_table"),
    "life_surface_half_length": ("crack_length", "crack_growth_curve"),
}


def _refuse(message, path=WHERE, code="E-CONTRACT"):
    raise DocumentError(f"{path}: {message}", path=path, code=code)


# ---- the document ----------------------------------------------------------------------------------------------------

def axes_of(mouths, halves, crack) -> tuple[int, int]:
    """(axis along the depth, axis along the surface)."""
    depth = "xyz".index(next(m for m in mouths if m not in halves)[0])
    return depth, 3 - crack.axis - depth


def one_load_ratio(load_factor, periodic) -> bool:
    """Whether every cycle that opens the crack has the same ratio of its lowest to its highest load, cut at zero."""
    from galerkin.fatigue import rainflow_count
    cycles = rainflow_count(np.asarray(load_factor, dtype=float), periodic=periodic)
    top = np.maximum(cycles.mean + cycles.range / 2, 0.0)
    bottom = np.maximum(cycles.mean - cycles.range / 2, 0.0)
    ratio = bottom[top > bottom] / top[top > bottom]
    return bool(np.ptp(ratio) <= 1e-9) if len(ratio) else True


def validate(doc, spec, record, material, crack, mouths, halves) -> None:
    """What only a surface crack needs; ``crack_life.validate`` checks the rest."""
    if RATIO_KEY not in spec:
        _refuse(f"a surface crack needs the factor on K at the surface, where a crack grows more slowly than K alone "
                f"says: {RATIO_NOTE}", f"{WHERE}.{RATIO_KEY}", "E-KEY-MISSING")
    for key, why in (("threshold_stress_intensity_range", "a threshold can stop the crack at the surface and not in "
                      "depth, and its shape would depend on the size of the load"),
                     ("walker_exponent", "surface_growth_ratio already holds the effect of the load ratio on the shape")):
        if key in record:
            _refuse(f"not taken for a surface crack: {why}", f"materials.{material}.{key}")
    if not one_load_ratio(spec["load_factor"], bool(spec["periodic"])):
        _refuse("a surface crack takes a history whose cycles all have one load ratio, because surface_growth_ratio "
                "depends on it", f"{WHERE}.load_factor")
    depth, along = axes_of(mouths, halves, crack)
    thickness, last = crack.upper[depth] - crack.lower[depth], float(spec["final_crack_length"])
    if last > DEEPEST * thickness * (1 + 1e-9):
        _refuse(f"a depth of {last:.6g} m is above {DEEPEST:g} of the thickness, {thickness:.6g} m; the method is "
                "compared up to there", f"{WHERE}.final_crack_length", "E-DOMAIN")
    axes = dict(crack.semi_axes)
    if axes[depth] > DEEPEST_SHAPE * axes[along] * (1 + 1e-9):
        _refuse(f"the crack is {axes[depth] / axes[along]:.3g} times as deep as its half length at the surface; the "
                f"growth of a surface crack is taken up to {DEEPEST_SHAPE:g} times", WHERE, "E-DOMAIN")


# ---- K at the two points ---------------------------------------------------------------------------------------------

def surface_opening(angle, opening, shape) -> tuple[float, float]:
    """``(K_I at the surface, its relative change for a relative change of the nearest vertex's K_I)`` from vertices at parametric angles ``angle`` (0 at the surface) of a semi-ellipse with
    ``shape`` = a / c: K_I / (shape^2 cos^2 + sin^2)^(1/4), the part of Newman and Raju's equation that bends sharply near
    the surface, is fitted by a quadratic in sin(angle) and read at 0. Their equation is reproduced exactly."""
    angle, opening = np.asarray(angle, dtype=float), np.asarray(opening, dtype=float)
    part = (shape ** 2 * np.cos(angle) ** 2 + np.sin(angle) ** 2) ** 0.25
    weight = np.linalg.pinv(np.vander(np.sin(angle), 3))[-1] / part * np.sqrt(shape)
    value, nearest = float(weight @ opening), int(np.argmin(angle))
    return value, float(weight[nearest] * opening[nearest] / value)


def two_points(front, centre, depth, along, a, c, used) -> tuple[float, float, float, float]:
    """``(K_I at the deepest point, K_I extrapolated to the surface, the leverage of the vertex nearest to it, how far
    the two ends differ)``; for a whole crack the mean K_I of its two ends, the larger leverage and the ends' difference
    over the mean, which is 0 for half a crack. What makes the ends differ goes with cos(angle), which a quadratic in
    sin(angle) sees to a third only; it cancels in the mean, and the difference is fitted with it."""
    k, x = front.opening_stress_intensity_factor[0], front.position - np.asarray(centre)
    angle = np.arctan2(np.abs(x[:, depth]) / a, np.abs(x[:, along]) / c)
    deepest = int(np.argmax(angle))
    at_surface = []
    for side in (-1, 1):
        half = used & ((np.sign(x[:, along]) == side) | (np.arange(len(k)) == deepest))
        if half.sum() == 1:                                     # half a model: the symmetry plane is on this side
            continue
        if half.sum() < FEWEST_VERTICES:
            _refuse(f"{int(half.sum())} vertices are left to extrapolate K_I to the surface, fewer than "
                    f"{FEWEST_VERTICES}; use a smaller mesh.element_size", "mesh.element_size", "E-DOMAIN")
        at_surface.append(surface_opening(angle[half], k[half], a / c))
    values, leverage = zip(*at_surface)
    mean, apart = float(np.mean(values)), 0.0
    if len(values) == 2 and mean:
        part = ((a / c) ** 2 * np.cos(angle[used]) ** 2 + np.sin(angle[used]) ** 2) ** 0.25
        sine, cosine = np.sin(angle[used]), np.sign(x[used, along]) * np.cos(angle[used])
        fit = np.linalg.lstsq(np.column_stack([sine ** 0, sine, sine ** 2, cosine]), k[used] / part, rcond=None)[0]
        apart = float(2 * abs(fit[3]) * np.sqrt(a / c) / abs(mean))
    return float(k[deepest]), mean, float(np.max(np.abs(leverage))), apart


# ---- the path --------------------------------------------------------------------------------------------------------

def slope(a, c, deepest, surface, ratio, power) -> float:
    """d ln c / d ln a."""
    return a / c * (ratio * surface / deepest) ** power


def heun(opening, a, start, ratio, power):
    """The path through the depths ``a`` from the half length ``start``: ``(c, K_A, K_B)`` at every depth.
    ``opening(a, c)`` gives (K_A, K_B)."""
    c, rows = [float(start)], [opening(a[0], float(start))]
    for i in range(len(a) - 1):
        _step(opening, a[i], a[i + 1], c, rows, ratio, power)
    return np.array(c), *np.array(rows).T


def _step(opening, a, following, c, rows, ratio, power):
    step, first = np.log(following / a), slope(a, c[-1], *rows[-1], ratio, power)
    guess = c[-1] * np.exp(step * first)
    second = slope(following, guess, *opening(following, guess), ratio, power)
    c.append(float(c[-1] * np.exp(step * (first + second) / 2)))
    rows.append(opening(following, c[-1]))


def follow(opening, depths, start, ratio, power):
    """``(a, c, K_A, K_B)`` of the path through ``depths`` with steps of at most ``LARGEST_STEP`` in ln c, as the slope
    at their start tells it. More depths than ``MOST_DEPTHS`` are refused."""
    a, c, rows = [float(depths[0])], [float(start)], [opening(float(depths[0]), float(start))]
    for target in depths[1:]:
        while a[-1] < target:
            left = np.log(target / a[-1])
            parts = max(1, int(np.ceil(slope(a[-1], c[-1], *rows[-1], ratio, power) * left / LARGEST_STEP - 1e-9)))
            if len(a) >= MOST_DEPTHS:
                _refuse(f"at the depth {a[-1]:.6g} m {MOST_DEPTHS} depths are solved and the final one is not reached: the "
                        "crack grows much faster along the surface than in depth. Start from a longer crack", WHERE,
                        "E-DOMAIN")
            following = float(target) if parts == 1 else float(a[-1] * np.exp(left / parts))
            _step(opening, a[-1], following, c, rows, ratio, power)
            a.append(following)
    return np.array(a), np.array(c), *np.array(rows).T


class NearPath:
    """K at the two points near a solved path: ln K between the path's depths by a cubic in ln a, and for another c the
    power laws whose exponents were measured at three depths, by a quadratic in the count of depths passed (the shape
    changes most where the depths lie close). ``surface_factor`` multiplies K_B."""

    def __init__(self, a, c, deepest, surface, at, powers, surface_factor=1.0):
        from scipy.interpolate import CubicSpline
        self._given = a, c, deepest, surface, at, powers
        x = self._x = np.log(np.asarray(a) / a[0])
        self._first, self._passed, self._factor = float(a[0]), np.arange(len(x)) / (len(x) - 1), surface_factor
        self._c, *self._k = (CubicSpline(x, np.log(v)) for v in (c, deepest, surface))
        where = np.interp(np.log(np.asarray(at) / a[0]), x, self._passed)
        self._powers = [np.polyfit(where, p, 2) for p in np.asarray(powers, dtype=float).T]

    def with_surface(self, factor):
        """The same with K_B times ``factor``."""
        return NearPath(*self._given, surface_factor=factor)

    def __call__(self, a, c):
        x = np.log(a / self._first)
        away, passed = np.log(c) - self._c(x), np.interp(x, self._x, self._passed)
        deepest, surface = (float(np.exp(k(x) + np.polyval(p, passed) * away)) for k, p in zip(self._k, self._powers))
        return deepest, surface * self._factor


def life_of(a, deepest, surface, law, toughness):
    """``CrackGrowthLife`` of the depth: it grows with K_A and ends where the larger of K_A and K_B reaches the
    toughness."""
    from galerkin.crack_growth import crack_growth_life
    life = crack_growth_life(crack_length=a, stress_intensity_factor=deepest, fracture_toughness=toughness, **law)
    if toughness is None:
        return life, "deepest"
    level = np.log(toughness / max(law["load_factor"]))
    x, y = np.log(a), np.log(surface)
    if y[0] >= level:
        at = a[0]
    else:
        over = np.flatnonzero(y >= level)
        if not len(over):
            return life, "deepest"
        i = over[0]
        at = float(np.exp(np.interp(level, y[i - 1:i + 1], x[i - 1:i + 1])))
    if at >= life.final_crack_length:
        return life, "deepest"
    if at == a[0]:                                              # the deepest point is told to break where it starts
        life = crack_growth_life(crack_length=a, stress_intensity_factor=deepest, **law,
                                 fracture_toughness=deepest[0] * max(law["load_factor"]))
        return life, "surface"
    keep = a < at
    k_at = np.exp(np.interp(np.log(at), x, np.log(deepest)))
    life = crack_growth_life(crack_length=np.append(a[keep], at), stress_intensity_factor=np.append(deepest[keep], k_at),
                             **law)
    return dataclasses.replace(life, status="fracture"), "surface"


def integrate(near, depths, start, ratio, power, law, toughness):
    """``(depths, c, life, where it ends)`` of the path integrated again on ``near``, ``FINER`` steps between two of the
    solved ``depths``."""
    parts = np.arange(FINER) / FINER
    a = np.append(np.concatenate([low * (high / low) ** parts for low, high in zip(depths, depths[1:])]), depths[-1])
    c, deepest, surface = heun(near, a, start, ratio, power)
    return a, c, *life_of(a, deepest, surface, law, toughness)


def halves(count) -> list[np.ndarray]:
    """Every other of ``count`` rows, and the others; both keep the first and the last, so each interval but at an end is doubled
    in one of them."""
    return [np.unique(np.concatenate([[0], np.arange(start, count, 2), [count - 1]])) for start in (0, 1)]


def ends_otherwise(change) -> str:
    return "ends in another way" if change == np.inf else f"changes by {100 * change:.2g} %"


#: the names in ``others`` of the lives with every other solved depth left out
EVERY_OTHER = ("every other depth", "the other depths")


def path_and_life(opening, depths, start, ratio, law, toughness) -> dict:
    """Everything of a ``SurfaceCrackGrowth`` that comes from the K of ``opening(a, c)`` alone, by the names of its
    fields. ``depths`` are the depths asked for."""
    power = law["paris_exponent"]
    a, c, deepest, surface = follow(opening, depths, start, ratio, power)
    at = np.array([0, (len(a) - 1) // 2, len(a) - 1])
    powers = np.array([[np.log(new / old) / np.log1p(NUDGE) for new, old in zip(
        opening(float(a[i]), float(c[i] * (1 + NUDGE))), (deepest[i], surface[i]))] for i in at])
    near, even, odd = (NearPath(a[i], c[i], deepest[i], surface[i], a[at], powers) for i in (slice(None), *halves(len(a))))
    path, half, life, ends_at = integrate(near, a, start, ratio, power, law, toughness)
    # another K_B changes the shape and where the toughness is reached; no correction changes the shape only
    others = {name: integrate(model, a, start, factor, power, law, toughness) for name, model, factor in (
        ("surface K lower", near.with_surface(1 - K_BAND), ratio),
        ("surface K higher", near.with_surface(1 + K_BAND), ratio),
        ("no correction", near, 1.0), ("every other depth", even, ratio),
        ("the other depths", odd, ratio))}
    coarse = [others[name] for name in EVERY_OTHER]
    return dict(crack_length=a, surface_half_length=c, deepest_stress_intensity_factor=deepest,
                surface_stress_intensity_factor=surface, sensitivity_depth=a[at], sensitivity=powers,
                path_crack_length=path, path_surface_half_length=half, life=life, ends_at=ends_at,
                others={name: float(v[2].repeats_to_end) for name, v in others.items()},
                ends_alike=all(v[2].status == life.status for v in coarse),
                half_length_change=max(abs(float(v[1][-1]) / float(half[-1]) - 1) for v in coarse))


def _even() -> float:
    from .crack_life import EVEN
    return EVEN


# ---- the result ------------------------------------------------------------------------------------------------------

@dataclass
class SurfaceCrackGrowth:
    """Growth of the document's surface crack. ``crack_length`` (P,) is the depth a, ``surface_half_length`` c, both in
    m, both where the run solved; ``deepest_stress_intensity_factor`` and ``surface_stress_intensity_factor`` are K_A and the extrapolated K_B.
    ``path_crack_length`` and ``path_surface_half_length`` are the shape on the finely integrated path, and ``life`` is
    the ``galerkin.crack_growth.CrackGrowthLife`` of its depth; ``ends_at`` says at which of the two points the
    toughness was reached. ``others`` are the repeats for a changed K_B, for no correction and without every other
    solved depth."""

    spec: dict
    crack_length: np.ndarray
    surface_half_length: np.ndarray
    deepest_stress_intensity_factor: np.ndarray
    surface_stress_intensity_factor: np.ndarray
    sensitivity_depth: np.ndarray
    sensitivity: np.ndarray
    element_size: np.ndarray
    path_crack_length: np.ndarray
    path_surface_half_length: np.ndarray
    life: object
    ends_at: str
    others: dict
    half_length_change: float
    ends_alike: bool
    ends_differ: float
    leverage: float
    power: float
    solves: int
    seconds: float
    assumption: str = "the crack stays a semi-ellipse and grows by the K at its deepest point and at the surface"

    def _rate_leverage(self) -> float:
        """% on dc/dN for 1 % on K_I at the vertex nearest to the surface."""
        return 100 * ((1 + 0.01 * self.leverage) ** self.power - 1)

    @property
    def interval_estimate(self) -> float:
        """The larger relative change of the life when every other solved depth is left out; inf when it then ends in another way."""
        n = self.life.repeats_to_end
        if not self.ends_alike:
            return float("inf")
        return max(abs(self.others[name] / n - 1) for name in EVERY_OTHER) if 0 < n < np.inf else float("nan")

    @property
    def warnings(self) -> list[str]:
        life, half = self.interval_estimate, self.half_length_change
        if not max(np.nan_to_num(life, posinf=np.inf), half) > ESTIMATE_WARNED:
            return []
        return [f"without every other solved depth the life {ends_otherwise(np.nan_to_num(life, posinf=np.inf))} and "
                f"the half length changes by {100 * half:.2g} % (more than {100 * ESTIMATE_WARNED:g} %); raise "
                f"{WHERE}.crack_length_count"]

    def arrays(self) -> dict:
        return {"table_crack_length": self.crack_length, "table_surface_half_length": self.surface_half_length,
                "table_deepest_opening_stress_intensity_factor": self.deepest_stress_intensity_factor,
                "table_surface_opening_stress_intensity_factor": self.surface_stress_intensity_factor,
                "life_crack_length": np.asarray(self.life.crack_length, dtype=float),
                "life_load_repeats": np.asarray(self.life.repeats, dtype=float),
                "life_surface_half_length": self.half_length_at(self.life.crack_length)}

    def half_length_at(self, depth):
        """c in m where the crack is ``depth`` deep."""
        return np.exp(np.interp(np.log(depth), np.log(self.path_crack_length), np.log(self.path_surface_half_length)))

    def lines(self) -> list[str]:
        life, n = self.life, self.life.repeats_to_end
        shape = f"{life.final_crack_length:.6g} m deep, half length {float(self.half_length_at(life.final_crack_length)):.6g} m at the surface"
        end = (f"{n:.6g} repeats of the history to the final depth, {shape}" if life.status == "final_length" else
               f"{n:.6g} repeats of the history to fracture, first at the {self.ends_at} point, {shape}")
        low, high = sorted(self.others[k] for k in ("surface K lower", "surface K higher"))
        return [f"crack growth: {end}",
                f"  assumed: {self.assumption}",
                f"  {RATIO_KEY} {float(self.spec[RATIO_KEY]):g} is the document's; with 1, no correction, "
                f"{self.others['no correction']:.6g} repeats",
                f"  K_I at the surface is {K_NOTE}. With it {100 * K_BAND:g} % lower or higher: {low:.6g} to {high:.6g} "
                "repeats",
                f"  1 % on K_I at the vertex nearest to the surface moves it by {self.leverage:.2g} % and the rate there by "
                f"{self._rate_leverage():.2g} %",
                *([f"  the K_I at the two ends differ by {100 * self.ends_differ:.2g} % at most; their mean is used (refused "
                   f"above {100 * _even():g} %)"] if self.ends_differ else []),
                "  without every other solved depth the life "
                + ("has no number to compare" if np.isnan(self.interval_estimate) else
                   f"{ends_otherwise(self.interval_estimate)}, the half length changes by "
                   f"{100 * self.half_length_change:.2g} %")]

    def summary(self) -> dict:
        from .results_common import tagged_array as ta, value_object as vo
        life, k, n = self.life, "opening_stress_intensity_factor", self.life.repeats_to_end
        repeats = lambda name: vo(self.others[name], "load_repeats")
        return {"status": life.status, "repeats_to_end": vo(n, "load_repeats"),
                "final_crack_length": vo(life.final_crack_length, "crack_length"),
                "final_surface_half_length": vo(float(self.half_length_at(life.final_crack_length)), "crack_length"),
                "ends_at": self.ends_at if life.status == "fracture" else None,
                "assumption": self.assumption,
                RATIO_KEY: float(self.spec[RATIO_KEY]), "surface_growth_ratio_note": RATIO_NOTE,
                "repeats_to_end_without_surface_correction": repeats("no correction"),
                "surface_stress_intensity_factor_note": K_NOTE,
                "largest_difference_of_the_two_ends": self.ends_differ,
                "surface_stress_intensity_factor_band": K_BAND,
                "percent_on_surface_k_for_one_percent_at_the_nearest_vertex": self.leverage,
                "percent_on_surface_growth_rate_for_one_percent_at_the_nearest_vertex": self._rate_leverage(),
                "repeats_to_end_with_surface_k_lower": repeats("surface K lower"),
                "repeats_to_end_with_surface_k_higher": repeats("surface K higher"),
                "relative_change_without_every_other_depth": (
                    self.interval_estimate if np.isfinite(self.interval_estimate) else None),
                "relative_change_of_half_length_without_every_other_depth": self.half_length_change,
                "load_below_zero": "closes the crack; only the part of a cycle above zero load grows it",
                "periodic": bool(self.spec["periodic"]),
                "load_factor": ta(self.spec["load_factor"], "load_factor"), "solves": self.solves,
                "table": {"crack_length": ta(self.crack_length, "crack_length"),
                          "surface_half_length": ta(self.surface_half_length, "crack_length"),
                          "deepest_" + k: ta(self.deepest_stress_intensity_factor, k),
                          "surface_" + k: ta(self.surface_stress_intensity_factor, k),
                          "element_size": ta(self.element_size, "element_size")},
                "sensitivity": {"crack_length": ta(self.sensitivity_depth, "crack_length"),
                                "deepest_k_to_half_length": [float(v) for v in self.sensitivity[:, 0]],
                                "surface_k_to_half_length": [float(v) for v in self.sensitivity[:, 1]]}}


def grow(doc, spec, depths, first, at_shape, solve, law, toughness) -> SurfaceCrackGrowth:
    """The growth over ``depths``. ``first`` is the run at the document's own shape, ``at_shape(a, c)`` the document of
    another shape and ``solve(document)`` its run."""
    from . import mechanics_crack3d as c3
    from .crack_life import EVEN, vertices_used
    start_time, solves, sizes, leverages, differ = time.perf_counter(), [0], {}, [], [0.0]
    crack, mouths = c3.box_crack(doc)
    p = next(iter(doc.si["physics"].values()))
    depth, along = axes_of(mouths, c3._halves(p, mouths), crack)
    start = dict(crack.semi_axes)[along]

    def opening(a, c):
        if (a, c) == (depths[0], start):
            document, result = doc, first
        else:
            try:
                document = at_shape(a, c)
                c3.box_crack(document)
                result = solve(document)
            except DocumentError as exc:
                raise DocumentError(f"{WHERE}: at the depth {a:.6g} m the half length at the surface is {c:.6g} m: {exc}",
                                    path=WHERE, code=exc.code) from exc
            solves[0] += 1
        sizes[a, c] = float(document.si["mesh"]["element_size"])
        front = result.front
        used = vertices_used(front)
        if used.sum() < FEWEST_VERTICES:
            _refuse("too few vertices of the crack front have a K; use a smaller mesh.element_size", "mesh.element_size",
                    "E-DOMAIN")
        *pair, pull, apart = two_points(front, crack.centre, depth, along, a, c, used)
        leverages.append(pull), differ.append(apart)
        shape = f"at the depth {a:.6g} m and half length {c:.6g} m"
        if min(pair) <= 0:
            _refuse(f"{shape} K_I is {pair[0]:.6g} at the deepest point and {pair[1]:.6g} N/m^(3/2) at the surface: the "
                    f"document's loads close the crack there. Give loads that open it, and the sign of the history in "
                    f"{WHERE}.load_factor", WHERE, "E-DOMAIN")
        if apart > EVEN:
            _refuse(f"{shape} K_I at the two ends of the crack differs by {100 * apart:.3g} % of its mean (at most "
                    f"{100 * EVEN:g} %): the ends grow at rates of their own, and one half length does not describe the "
                    "crack. Put the crack in the middle of the width", WHERE, "E-DOMAIN")
        other = max(float(np.abs(getattr(front, f"{m}_stress_intensity_factor")[0][used]).max())
                    for m in ("sliding", "tearing")) / min(pair)
        if other > EVEN:
            _refuse(f"{shape} K_II or K_III reaches {100 * other:.3g} % of K_I (at most {100 * EVEN:g} %): the crack "
                    "would leave its plane, which this growth law does not describe", WHERE, "E-DOMAIN")
        return tuple(pair)

    found = path_and_life(opening, depths, start, float(spec[RATIO_KEY]), law, toughness)
    on_path = zip(found["crack_length"].tolist(), found["surface_half_length"].tolist())
    return SurfaceCrackGrowth(spec=spec, element_size=np.array([sizes[pair] for pair in on_path]), ends_differ=max(differ),
                              leverage=max(leverages), power=law["paris_exponent"], solves=solves[0],
                              seconds=time.perf_counter() - start_time, **found)
