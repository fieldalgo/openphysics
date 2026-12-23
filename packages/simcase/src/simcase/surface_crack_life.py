# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.crack_growth`` of a surface crack: its depth a and half length c grow at rates of their own.

The method is Newman and Raju's (NASA TP-1578, 1979, appendix A; NASA TM-85787, 1984, equations (3) and (4)): the crack
stays a semi-ellipse, and the Paris law holds separately at the deepest point A and at the surface B,

    da/dN = v (dK_A / K_ref)^m,     dc/dN = v (beta dK_B / K_ref)^m,

so the shape follows dc/da = (beta K_B / K_A)^m, whatever the rate v and the size of the load. ``beta`` is the
document's ``surface_growth_ratio``.

K has no value at a free surface, so K_B is extrapolated from the vertices inside (``surface_opening``). The path is
found in ln a by Heun's method, two solves an interval, and three more solves with c longer by ``NUDGE`` give how K
depends on c. With these K the path is integrated again in small steps (``NearPath``, ``integrate``), which costs no
solve, and once more with K_B changed, without beta and without every other solved depth.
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
    depth, _along = axes_of(mouths, halves, crack)
    thickness, last = crack.upper[depth] - crack.lower[depth], float(spec["final_crack_length"])
    if last > DEEPEST * thickness * (1 + 1e-9):
        _refuse(f"a depth of {last:.6g} m is above {DEEPEST:g} of the thickness, {thickness:.6g} m; the method is "
                "compared up to there", f"{WHERE}.final_crack_length", "E-DOMAIN")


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


def two_points(front, centre, depth, along, a, c, used) -> tuple[float, float, float]:
    """``(K_I at the deepest point, K_I extrapolated to the surface, the leverage of the vertex nearest to it)``; for a
    whole crack the mean K_I of its two ends and the larger leverage."""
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
    return float(k[deepest]), float(np.mean(values)), float(np.max(np.abs(leverage)))


# ---- the path --------------------------------------------------------------------------------------------------------

def slope(a, c, deepest, surface, ratio, power) -> float:
    """d ln c / d ln a."""
    return a / c * (ratio * surface / deepest) ** power


def heun(opening, a, start, ratio, power):
    """The path through the depths ``a`` from the half length ``start``: ``(c, K_A, K_B)`` at every depth.
    ``opening(a, c)`` gives (K_A, K_B)."""
    c, rows = [float(start)], [opening(a[0], float(start))]
    for i in range(len(a) - 1):
        step, first = np.log(a[i + 1] / a[i]), slope(a[i], c[-1], *rows[-1], ratio, power)
        guess = c[-1] * np.exp(step * first)
        second = slope(a[i + 1], guess, *opening(a[i + 1], guess), ratio, power)
        c.append(float(c[-1] * np.exp(step * (first + second) / 2)))
        rows.append(opening(a[i + 1], c[-1]))
    return np.array(c), *np.array(rows).T


class NearPath:
    """K at the two points near a solved path: ln K between the path's depths by a cubic in ln a, and for another c the
    power laws whose exponents were measured at three depths, by a quadratic in ln a."""

    def __init__(self, a, c, deepest, surface, at, powers):
        self.a, self.c, self.k = np.asarray(a), np.asarray(c), (np.asarray(deepest), np.asarray(surface))
        self._at, self._powers = np.log(np.asarray(at) / a[0]), np.asarray(powers, dtype=float)

    def _between(self, values, a):
        from scipy.interpolate import CubicSpline
        x = np.log(self.a / self.a[0])
        return np.exp(CubicSpline(x, np.log(values))(np.log(np.asarray(a) / self.a[0])))

    def __call__(self, a, c):
        power = np.array([np.polyval(np.polyfit(self._at, p, 2), np.log(a / self.a[0])) for p in self._powers.T])
        away = np.log(c / self._between(self.c, a))
        return tuple(float(self._between(k, a) * np.exp(p * away)) for k, p in zip(self.k, power))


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
    """``(depths, c, life, where it ends)`` of the path integrated again on ``near``, ``FINER`` steps an interval."""
    count = FINER * (len(depths) - 1)
    a = depths[0] * (depths[-1] / depths[0]) ** (np.arange(count + 1) / count)
    a[-1] = depths[-1]
    c, deepest, surface = heun(near, a, start, ratio, power)
    return a, c, *life_of(a, deepest, surface, law, toughness)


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
        n = self.life.repeats_to_end
        return abs(self.others["every other depth"] / n - 1) if n else float("nan")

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
                "  without every other solved depth the life "
                + ("has no number to compare" if np.isnan(self.interval_estimate) else
                   f"changes by {100 * self.interval_estimate:.2g} %, the half length by "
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
                "surface_stress_intensity_factor_band": K_BAND,
                "percent_on_surface_k_for_one_percent_at_the_nearest_vertex": self.leverage,
                "percent_on_surface_growth_rate_for_one_percent_at_the_nearest_vertex": self._rate_leverage(),
                "repeats_to_end_with_surface_k_lower": repeats("surface K lower"),
                "repeats_to_end_with_surface_k_higher": repeats("surface K higher"),
                "relative_change_without_every_other_depth": (
                    None if np.isnan(self.interval_estimate) else self.interval_estimate),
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
    start_time, solves, sizes, leverages = time.perf_counter(), [0], {}, []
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
        *pair, pull = two_points(front, crack.centre, depth, along, a, c, used)
        leverages.append(pull)
        shape = f"at the depth {a:.6g} m and half length {c:.6g} m"
        if min(pair) <= 0:
            _refuse(f"{shape} K_I is {pair[0]:.6g} at the deepest point and {pair[1]:.6g} N/m^(3/2) at the surface: the "
                    f"document's loads close the crack there. Give loads that open it, and the sign of the history in "
                    f"{WHERE}.load_factor", WHERE, "E-DOMAIN")
        other = max(float(np.abs(getattr(front, f"{m}_stress_intensity_factor")[0][used]).max())
                    for m in ("sliding", "tearing")) / min(pair)
        if other > EVEN:
            _refuse(f"{shape} K_II or K_III reaches {100 * other:.3g} % of K_I (at most {100 * EVEN:g} %): the crack "
                    "would leave its plane, which this growth law does not describe", WHERE, "E-DOMAIN")
        return tuple(pair)

    ratio, power = float(spec[RATIO_KEY]), law["paris_exponent"]
    c, deepest, surface = heun(opening, depths, start, ratio, power)
    sizes_on_path = np.array([sizes[pair] for pair in zip(depths, c)])
    at = np.array([0, (len(depths) - 1) // 2, len(depths) - 1])
    powers = np.array([[np.log(new / old) / np.log1p(NUDGE) for new, old in zip(
        opening(depths[i], float(c[i] * (1 + NUDGE))), (deepest[i], surface[i]))] for i in at])
    few = np.unique(np.append(np.arange(0, len(depths), 2), len(depths) - 1))
    near, coarse = (NearPath(depths[i], c[i], deepest[i], surface[i], depths[at], powers) for i in (slice(None), few))
    path, half, life, ends_at = integrate(near, depths, start, ratio, power, law, toughness)
    others = {name: integrate(model, depths, start, factor, power, law, toughness) for name, model, factor in (
        ("surface K lower", near, ratio * (1 - K_BAND)), ("surface K higher", near, ratio * (1 + K_BAND)),
        ("no correction", near, 1.0), ("every other depth", coarse, ratio))}
    change = abs(float(others["every other depth"][1][-1]) / float(half[-1]) - 1)
    return SurfaceCrackGrowth(spec, depths, c, deepest, surface, depths[at], powers, sizes_on_path, path, half, life,
                              ends_at, {name: float(v[2].repeats_to_end) for name, v in others.items()}, change,
                              max(leverages), power, solves[0], time.perf_counter() - start_time)
