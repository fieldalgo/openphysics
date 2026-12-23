# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Built-in nonlinear material data: magnetization curves and hyperelastic constants (private module).

The records are read from ``nonlinear_materials.json`` next to this module. Each property is one
source's printed numbers (points or constants, as printed, with the exact decimal scale to SI), the
source's condition, its redistribution notice and an independent second source. Loading compares
the two sources with the file's class tolerance: within it the record enters, up to twice it enters
flagged *wide* in ``cross_check``, beyond that (or without an independent second source) it does not
enter, and loading refuses a file that breaks this. A candidate that did not enter is kept under
``not_entered`` with its numbers and the reason; it is not a record.

Each value is an object, not a function of temperature: ``Property.value`` is a ``MagnetizationCurve``
or an ``OgdenConstants``, valid at the source's condition
(``reference_temperature``, ``condition``). Every evaluation refuses an argument outside the source's
range with ``OutOfRange`` naming the record, the property and the range; nothing is extrapolated and
there is no switch to do so.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from fractions import Fraction
from importlib import resources

import numpy as np
from scipy.constants import mu_0

from . import _si
from ._material import Material, Property
from .dispersion import OutOfRange
from ._wording import told_apart

KINDS = ("magnetization_curve", "hyperelastic_ogden")
#: the uniaxial stretches at which two hyperelastic fits are compared: 1.25, 1.5, ... (step 0.25)
STRETCH_STEP = Fraction(1, 4)
_MU0 = Fraction(mu_0)


def _data() -> dict:
    text = resources.files(__package__).joinpath("nonlinear_materials.json").read_text(encoding="utf-8")
    return json.loads(text)


def si_value(text: str, scale: str) -> float:
    """One printed value in SI: the exact decimal product, rounded once."""
    return float(Fraction(text) * Fraction(scale))


def flux_density_from_polarization(polarization: str, field: str, scale: str = "1", field_scale: str = "1") -> float:
    """B = J + mu0 H from a printed polarization J and field strength H, exact in ``Fraction`` and rounded once
    (mu0 is ``scipy.constants.mu_0``)."""
    return float(Fraction(polarization) * Fraction(scale) + _MU0 * Fraction(field) * Fraction(field_scale))


def _refuse_nan(name: str, key: str, what: str, x: np.ndarray):
    if np.any(np.isnan(x)):
        raise ValueError(f"{name}.{key}: {what} is NaN")


def _refuse_outside(name: str, key: str, what: str, unit: str, x: np.ndarray, lo: float, hi: float, note: str):
    _refuse_nan(name, key, what, x)
    if np.any(x < lo) or np.any(x > hi):
        bad = float(x[(x < lo) | (x > hi)].flat[0])
        told = told_apart(bad, lo, hi)
        raise OutOfRange(f"{name}.{key}: {what} {told[0]} {unit} outside the source's range [{told[1]}, {told[2]}] {unit}; "
                         f"{note}")


@dataclass(frozen=True)
class MagnetizationCurve:
    """A single-valued magnetization curve of a source: field strength H (A/m) and flux density B (T).

    ``magnetic_field`` and ``magnetic_flux_density`` are the source's points in SI, both strictly
    increasing; where the source prints the polarization J, ``polarization`` keeps it and B = J + mu0 H.
    ``flux_density(H)`` is linear in H between the points and ``field_strength(B)`` is its exact inverse
    (linear in B between the same points). Outside the first and last point both raise ``OutOfRange``;
    no origin is added and nothing is extrapolated. ``bh_points()`` gives the arrays to build a solver's
    curve from (see the documentation for what a solver adds below the first and above the last point).
    """
    name: str
    key: str
    magnetic_field: tuple[float, ...]
    magnetic_flux_density: tuple[float, ...]
    polarization: tuple[float, ...] | None = None

    def __post_init__(self):
        h = np.asarray(self.magnetic_field, dtype=float)
        b = np.asarray(self.magnetic_flux_density, dtype=float)
        if h.ndim != 1 or len(h) < 2 or h.shape != b.shape:
            raise ValueError(f"{self.name}.{self.key}: a curve needs at least two points and one B per H")
        if not (np.all(np.isfinite(h)) and np.all(np.isfinite(b))):
            raise ValueError(f"{self.name}.{self.key}: the points must be finite")
        if not (np.all(np.diff(h) > 0) and np.all(np.diff(b) > 0)) or h[0] < 0 or b[0] < 0:
            raise ValueError(f"{self.name}.{self.key}: H and B must be nonnegative and strictly increasing")

    @property
    def range_h(self) -> tuple[float, float]:
        """The first and last field strength, A/m: the only H the curve answers for."""
        return (self.magnetic_field[0], self.magnetic_field[-1])

    @property
    def range_b(self) -> tuple[float, float]:
        """The first and last flux density, T: the only B ``field_strength`` answers for."""
        return (self.magnetic_flux_density[0], self.magnetic_flux_density[-1])

    @property
    def points(self) -> list[tuple[float, float]]:
        """The points ``(H A/m, B T)`` in SI."""
        return list(zip(self.magnetic_field, self.magnetic_flux_density))

    def bh_points(self) -> tuple[np.ndarray, np.ndarray]:
        """``(B, H)``: the source's flux densities (T) and field strengths (A/m) as arrays."""
        return np.array(self.magnetic_flux_density), np.array(self.magnetic_field)

    def flux_density(self, *, magnetic_field):
        """B (T) at H (A/m): linear in H between the source's points; ``OutOfRange`` outside them."""
        _si.refuse_text("magnetic_field", magnetic_field)
        h = np.asarray(magnetic_field, dtype=float)
        _refuse_outside(self.name, self.key, "field strength", "A/m", h, *self.range_h,
                        "a magnetization curve is not extrapolated")
        return np.interp(h, self.magnetic_field, self.magnetic_flux_density)

    def field_strength(self, *, magnetic_flux_density):
        """H (A/m) at B (T): the exact inverse of ``flux_density``; ``OutOfRange`` outside the points."""
        _si.refuse_text("magnetic_flux_density", magnetic_flux_density)
        b = np.asarray(magnetic_flux_density, dtype=float)
        _refuse_outside(self.name, self.key, "flux density", "T", b, *self.range_b,
                        "a magnetization curve is not extrapolated")
        return np.interp(b, self.magnetic_flux_density, self.magnetic_field)


def _stretch(name: str, key: str, stretch_range, stretch) -> np.ndarray:
    _si.refuse_text("stretch", stretch)
    lam = np.asarray(stretch, dtype=float)
    _refuse_outside(name, key, "stretch", "", lam, *stretch_range, "the constants hold only on the fitted range")
    return lam


@dataclass(frozen=True)
class OgdenConstants:
    """Incompressible Ogden constants of a source: W = sum_p mu_p/alpha_p (l1^a_p + l2^a_p + l3^a_p - 3).

    ``moduli`` mu_p (Pa) and ``exponents`` alpha_p as printed; ``stretch_range`` the uniaxial stretches of
    the fitted data. ``shear_modulus`` = sum(mu_p alpha_p)/2. ``terms`` are the pairs (mu_p, alpha_p) that
    ``galerkin.hyperelasticity3d.Ogden`` takes as (weight, exponent): its weights are relative and its
    shear modulus comes from the Young's modulus and Poisson ratio given to the solver.
    ``uniaxial_nominal_stress(stretch)`` is the incompressible uniaxial nominal (first Piola-Kirchhoff)
    stress, refused outside ``stretch_range``.
    """
    name: str
    key: str
    moduli: tuple[float, ...]
    exponents: tuple[float, ...]
    stretch_range: tuple[float, float]

    def __post_init__(self):
        if not 1 <= len(self.moduli) == len(self.exponents) <= 6:
            raise ValueError(f"{self.name}.{self.key}: 1 to 6 Ogden terms, one exponent per modulus")
        if any(a == 0 or not m * a > 0 for m, a in zip(self.moduli, self.exponents)):
            raise ValueError(f"{self.name}.{self.key}: each term needs alpha_p != 0 and mu_p alpha_p > 0")

    @property
    def shear_modulus(self) -> float:
        """sum(mu_p alpha_p) / 2, Pa: the small-strain shear modulus."""
        return float(sum(m * a for m, a in zip(self.moduli, self.exponents)) / 2)

    @property
    def terms(self) -> tuple[tuple[float, float], ...]:
        """((mu_p, alpha_p), ...) for ``galerkin.hyperelasticity3d.Ogden``."""
        return tuple(zip(self.moduli, self.exponents))

    def uniaxial_nominal_stress(self, *, stretch):
        """P = sum_p mu_p (l^(a_p - 1) - l^(-a_p/2 - 1)), Pa, incompressible uniaxial; refused outside the range."""
        lam = _stretch(self.name, self.key, self.stretch_range, stretch)
        return sum(m * (lam ** (a - 1) - lam ** (-a / 2 - 1)) for m, a in zip(self.moduli, self.exponents))


# --- reading the file ----------------------------------------------------------------------------------------

def build(name: str, key: str, entry: dict):
    """The object of one stored property (the primary's numbers, or a ``second`` block's own)."""
    if key == "magnetization_curve":
        hs = tuple(si_value(h, entry["field_scale"]) for h, _ in entry["source_points"])
        if entry["printed"] == "polarization":
            js = tuple(si_value(j, entry["scale"]) for _, j in entry["source_points"])
            bs = tuple(flux_density_from_polarization(j, h, entry["scale"], entry["field_scale"])
                       for h, j in entry["source_points"])
            return MagnetizationCurve(name, key, hs, bs, js)
        if entry["printed"] == "flux_density":
            return MagnetizationCurve(name, key, hs, tuple(si_value(b, entry["scale"]) for _, b in entry["source_points"]))
        raise ValueError(f"{name}.{key}: printed {entry['printed']!r}; 'polarization' or 'flux_density'")
    if key == "hyperelastic_ogden":
        rng = tuple(float(Fraction(x)) for x in entry["stretch_range"])
        p = entry["parameters"]
        alphas = tuple(Fraction(a) for a in p["alpha"])
        moduli = tuple(Fraction(m) * Fraction(entry["scale"]) for m in p["mu"])
        if entry.get("moduli_convention", "ogden") == "abaqus":     # W = sum 2 mu_i / a_i^2 (...): mu_p = 2 mu_i / a_i
            moduli = tuple(2 * m / a for m, a in zip(moduli, alphas))
        elif entry.get("moduli_convention", "ogden") != "ogden":
            raise ValueError(f"{name}.{key}: moduli_convention {entry['moduli_convention']!r}; 'ogden' or 'abaqus'")
        return OgdenConstants(name, key, tuple(float(m) for m in moduli), tuple(float(a) for a in alphas), rng)
    raise ValueError(f"{name}: unknown property key {key!r}; one of {KINDS}")


def compared_points(key: str, primary, second) -> list[tuple[float, float, float]]:
    """``(abscissa, primary value, second value)`` at the points the registration fixes for each kind."""
    if key == "magnetization_curve":
        lo, hi = second.range_h
        return [(h, b, float(second.flux_density(magnetic_field=h))) for h, b in primary.points if lo <= h <= hi]
    if key == "hyperelastic_ogden":
        top = min(primary.stretch_range[1], second.stretch_range[1])
        start = max(primary.stretch_range[0], second.stretch_range[0])
        out, lam = [], 1 + STRETCH_STEP
        while lam <= top:
            if lam >= start:
                x = float(lam)
                out.append((x, float(primary.uniaxial_nominal_stress(stretch=x)),
                            float(second.uniaxial_nominal_stress(stretch=x))))
            lam += STRETCH_STEP
        return out
    raise ValueError(key)


def spread(a: float, b: float) -> float:
    """|a - b| over their mean."""
    return abs(a - b) / ((a + b) / 2)


def assess(name: str, key: str, klass: str, entry: dict, primary, tolerances: dict):
    """``(largest spread, where, points compared, relative_uncertainty, wide, second object)``; ValueError
    beyond twice the class tolerance, without a second source, or with no point to compare."""
    if "second" not in entry:
        raise ValueError(f"{name}.{key}: no independent second source: not entered")
    second = build(name, key, entry["second"])
    pairs = compared_points(key, primary, second)
    if not pairs:
        raise ValueError(f"{name}.{key}: the second source covers none of the compared points")
    tol = float(tolerances[klass][key])
    worst, at = max((spread(p, s), x) for x, p, s in pairs)
    if worst > 2 * tol:
        raise ValueError(f"{name}.{key}: spread {worst:.4g} at {at:g} exceeds twice the class {klass} "
                         f"tolerance {tol}: not entered")
    stated = float(entry.get("stated_relative_uncertainty") or 0.0)
    return worst, at, len(pairs), max(worst, stated), worst > tol, second


_WHERE = {"magnetization_curve": "H = {:g} A/m", "hyperelastic_ogden": "stretch {:g}"}


def _cross_check(key: str, entry: dict, worst: float, at: float, count: int, wide: bool) -> str:
    second = entry["second"]
    text = (f"{second['source']}" + (f" <{second['url']}>" if second.get("url") else "")
            + f": largest relative spread {worst:.2%} at {_WHERE[key].format(at)} over {count} compared points")
    independence = entry.get("independence", "").lower()
    if "not independent" in independence or "partly" in independence:
        text += " (possibly not independent of the primary source)"
    return text + (" (wide: beyond the class tolerance)" if wide else "")


@dataclass
class _Loaded:
    materials: list[Material] = field(default_factory=list)
    assessments: dict = field(default_factory=dict)


def load(data: dict) -> _Loaded:
    """Every record of a data file as ``Material``; ValueError for a record that breaks the entry rule."""
    out = _Loaded()
    tolerances = {k: v for k, v in data["tolerances"].items() if k != "note"}
    for record in data["materials"]:
        name = record["name"]
        unknown = sorted(set(record["properties"]) - set(KINDS))
        if unknown:
            raise ValueError(f"{name}: unknown property keys {unknown}")
        props = {}
        for key, entry in record["properties"].items():
            primary = build(name, key, entry)
            worst, at, count, uncertainty, wide, second = assess(name, key, record["class"], entry, primary, tolerances)
            out.assessments[(name, key)] = (worst, at, count, wide)
            source = entry["source"] + (f" <{entry['url']}>" if entry.get("url") else "")
            props[key] = Property(primary, entry["unit"], source,
                                  reference_temperature=(None if record.get("reference_temperature") is None
                                                         else float(Fraction(record["reference_temperature"]))),
                                  condition=entry["condition"], relative_uncertainty=uncertainty,
                                  cross_check=_cross_check(key, entry, worst, at, count, wide))
        out.materials.append(Material(name, None, "nonlinear material data: each property one source's printed "
                                      "numbers at its condition, refused outside its range, with an independent "
                                      "cross-check", properties=props, description=record["description"]))
    return out


DATA = _data()
_LOADED = load(DATA)
MATERIALS: list[Material] = _LOADED.materials
BY_NAME: dict[str, Material] = {m.name: m for m in MATERIALS}


def names() -> list[str]:
    """The names of the nonlinear records, in file order."""
    return [m.name for m in MATERIALS]
