# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``W-MATERIAL-PAIR``: properties that no ordinary uniform material has together.

``W-MAGNITUDE`` judges one value at a time, so its bands must hold a gas and a metal, a rubber and a diamond: 7.85 kg/m^3
and 200 MPa both pass, and steel written with either has a wrong answer without a word. Here the properties of one material
(or of one physics entry) are judged together, by a combination whose range over ordinary materials is narrow: the speed of sound
of a solid, the thermal diffusivity, the ratio of the two conductivities, and so on (``pairs``). Nothing about the solve changes.

The bands and what they were judged on are in docs/packages/simcase/document_format.md. A combination is not judged when one
of its values is already outside its own band, and one is left alone where a real use cannot be told from a slip: a density of
exactly 1, the way dimensionless flow benchmarks are written. Below 100 K the heat capacities fall to zero and so does the
ratio of the two conductivities, so a document with such a temperature gets no combination with either, nor one with the
viscosity of a gas, which is that of helium and hydrogen vapour there.

What stands for several materials at once (a winding, a filled polymer, a foam) or is no ordinary matter (a plasma) can lie outside a
band and be right. The message says so, and ``accept`` on one of the values settles it.
"""

from __future__ import annotations

import math
import warnings

from physmat import units
from physmat.units import Diagnostic, Suggestion

from .reader import display_path

CODE = "W-MATERIAL-PAIR"
INF = math.inf
FACTORS = (1e3, 1e-3, 1e6, 1e-6)
CRYOGENIC = 100.0
#: sizes beyond these are no property in SI units, and their products could leave the range of a double: not judged here
SMALLEST, LARGEST = 1e-40, 1e40

E, G, NU = "youngs_modulus", "mass_density", "dynamic_viscosity"
C, CV, K = "specific_heat_capacity", "volumetric_heat_capacity", "thermal_conductivity"
ALPHA, SIGMA, SEEBECK = "linear_expansion_coefficient", "electrical_conductivity", "seebeck_coefficient"
YIELD, SPEED = "yield_stress", "speed_of_sound"
#: a common value of each property, only to put the likelier of two repairs first
COMMON = {E: 5e10, G: 3e3, NU: 1e-3, C: 1e3, CV: 2e6, K: 10.0, ALPHA: 1e-5, SIGMA: 1e6, SEEBECK: 1e-4, YIELD: 2e8, SPEED: 1e3}


def _interval(value):
    """(smallest, largest) size of a scalar, a list or a temperature table; None for what has no nonzero number."""
    if isinstance(value, dict):
        if value.get("model") != "temperature_table":
            return None
        value = next((v for k, v in value.items() if k not in ("model", "temperature") and not isinstance(v, str)), None)
    if hasattr(value, "tolist"):
        value = value.tolist()
    found = value if isinstance(value, (list, tuple)) else [value]
    if any(isinstance(v, bool) or not isinstance(v, (int, float)) for v in found):
        return None
    found = [abs(float(v)) for v in found if v]
    return (min(found), max(found)) if found and max(found) < INF else None


def _record(entry: dict) -> dict:
    """{property: interval} of one material; an anisotropic one by its stiffest direction, without its expansion."""
    out = {name: _interval(entry.get(name)) for name in COMMON}
    tensor = _interval(entry.get("elasticity_tensor"))
    if tensor:
        out[E] = (tensor[1], tensor[1])
    return {k: v for k, v in out.items() if v and v[0] >= SMALLEST and v[1] <= LARGEST}


def _times(*factors):
    return math.prod(f[0] for f in factors), math.prod(f[1] for f in factors)


def _over(x):
    return 1 / x[1], 1 / x[0]


def _power(x, p):
    return x[0] ** p, x[1] ** p


def pairs(r: dict, thermal: bool = True) -> list[tuple]:
    """(what it is, its unit, the properties, the interval of the combination, low, high) of all that apply to ``r``."""
    out = []

    def judge(what, unit, names, x, low, high):
        out.append((what, unit, names, x, low, high))

    def has(*names):
        return all(n in r for n in names)

    density = r.get(G)
    if has(E, G):
        judge("the speed of sound in this solid", "m/s", (E, G), _power(_times(r[E], _over(density)), 0.5),
              700.0 if density[0] > 4500 else 5.0, 2.5e4)
    if has(E, K) and r[K][0] >= 50:
        judge("the Young's modulus of so good a heat conductor", "Pa", (E, K), r[E], 5e8, INF)
    if has(E, ALPHA):
        judge("youngs_modulus times linear_expansion_coefficient", "Pa/K", (E, ALPHA), _times(r[E], r[ALPHA]), 0.0, 1e7)
    if has(ALPHA, K) and r[K][0] >= 8:
        judge("the thermal expansion of so good a heat conductor", "1/K", (ALPHA, K), r[ALPHA], 2e-7, INF)
    if has(E, YIELD):
        judge("the elastic strain at yield", "", (YIELD, E), _times(r[YIELD], _over(r[E])), 3e-6,
              0.3 if r[E][0] >= 1e8 else INF)
    if thermal:
        heat, names = (r[CV], (CV,)) if CV in r else (_times(density, r[C]), (G, C)) if has(G, C) else (None, ())
        if heat and K in r:
            judge("the thermal diffusivity", "m^2/s", (K, *names), _times(r[K], _over(heat)), 1e-8, 3e-3)
            if r[K][0] >= 2:
                judge("the heat capacity per volume of so good a heat conductor", "J/(m^3 K)", (K, *names), heat, 3e4, INF)
        if has(G, C) and density[0] >= 500:
            judge("the heat capacity per volume of so dense a material", "J/(m^3 K)", (G, C), _times(density, r[C]), 4e5, INF)
        if has(NU, K) and (C in r or has(CV, G)):
            c, names = (r[C], (NU, K, C)) if C in r else (_times(r[CV], _over(density)), (NU, K, CV, G))
            gas = density is not None and density[1] < 100
            judge("the Prandtl number of this gas" if gas else "the Prandtl number", "", names,
                  _times(r[NU], c, _over(r[K])), 0.1 if gas else 2e-3, 5.0 if gas else INF)
    if has(G, K) and r[K][0] >= 2:
        judge("the density of so good a heat conductor", "kg/m^3", (G, K), density, 30.0, INF)
    if has(NU, G) and density != (1.0, 1.0):
        if density[1] < 100 and thermal:
            judge("the viscosity of so light a fluid", "Pa s", (NU, G), r[NU], 3e-6, 3e-4)
        elif density[0] >= 100:
            judge("the viscosity of so dense a fluid", "Pa s", (NU, G), r[NU], 3e-5 if density[0] >= 600 else 2e-6, INF)
    if SPEED in r:
        judge("the speed of sound", "m/s", (SPEED,), r[SPEED], 50.0, 1.2e4)
        if density and density[0] >= 900:
            judge("the speed of sound in so dense a fluid", "m/s", (SPEED, G), r[SPEED], 400.0, INF)
        elif density and density[1] < 50:
            judge("density times the speed of sound squared", "Pa", (SPEED, G), _times(density, _power(r[SPEED], 2)), 1e2, 1e8)
    if thermal and has(SIGMA, K) and r[SIGMA][0] >= 1e5:
        judge("thermal over electrical conductivity of this conductor", "V^2/K", (SIGMA, K),
              _times(r[K], _over(r[SIGMA])), 5e-7, 2e-3 if r[SIGMA][0] >= 1e6 else INF)
    if has(SIGMA, SEEBECK, K):
        judge("the thermoelectric figure of merit S^2 sigma/k", "1/K", (SEEBECK, SIGMA, K),
              _times(_power(r[SEEBECK], 2), r[SIGMA], _over(r[K])), 0.0, 1e-2)
    if SIGMA in r and r[SIGMA][0] >= 2e6:
        if density:
            judge("the density of a metallic conductor", "kg/m^3", (SIGMA, G), density, 200.0, INF)
        if E in r:
            judge("the Young's modulus of a metallic conductor", "Pa", (SIGMA, E), r[E], 5e8, INF)
    return out


def broken(r: dict, thermal: bool = True, told=()) -> list[tuple]:
    """The combinations that lie outside their band altogether, without those of a property in ``told``."""
    return [p for p in pairs(r, thermal) if (p[3][1] < p[4] or p[3][0] > p[5]) and not set(p[2]) & set(told)]


def _within_its_band(name: str, x) -> bool:
    unit = units.quantity(name).unit
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return not any(units.convert(f"{v:.17g} {unit}", name).diagnostics for v in x)


def repairs(r: dict, wrong: list[tuple], names, thermal: bool = True) -> list[tuple[str, float]]:
    """(property, factor) for the single values that, a thousand or a million times larger or smaller, mend every combination."""
    found = []
    for name in dict.fromkeys(n for p in wrong for n in p[2]):
        for factor in FACTORS if name in names else ():
            mended = {**r, name: (r[name][0] * factor, r[name][1] * factor)}
            if not broken(mended, thermal) and _within_its_band(name, mended[name]):
                odd = sum(math.log10(math.sqrt(x[0] * x[1]) / COMMON[n]) ** 2 for n, x in mended.items())
                found.append((abs(math.log10(factor)), odd, name, factor))
    return [(name, factor) for _size, _odd, name, factor in sorted(found)][:3]


def _g(x) -> str:
    """Four digits, and no exponent for a number that reads well without: 159600, 7850, 2e+11."""
    return f"{float(format(x, '.4g')):.0f}" if 1e4 <= x < 1e6 else format(x, ".4g")


def _span(x) -> str:
    return _g(x[0]) if _g(x[0]) == _g(x[1]) else f"{_g(x[0])} to {_g(x[1])}"


def _band(low, high, unit) -> str:
    unit = f" {unit}" if unit else ""
    return (f"at least {_g(low)}{unit}" if high == INF else f"at most {_g(high)}{unit}" if low == 0
            else f"{_g(low)} to {_g(high)}{unit}")


def _message(r, wrong, mend) -> str:
    what, unit, names, x, low, high = wrong[0]
    written = " and ".join(f"{n} {_span(r[n])} {units.quantity(n).unit}" for n in names)
    text = f"with {written}, {what} is {_span(x)}{f' {unit}' if unit else ''}; ordinary uniform materials have {_band(low, high, unit)}."
    if len(wrong) > 1:
        text += f" {len(wrong) - 1} more combination{'s' if len(wrong) > 2 else ''} of this material's values " \
                f"{'are' if len(wrong) > 2 else 'is'} as unlikely."
    if mend:
        text += " Is " + " or ".join(f"{n} {_span((r[n][0] * f, r[n][1] * f))} {units.quantity(n).unit}" for n, f in mend) + " meant?"
    else:
        text += " Check the units of these values."
    return text + (' They can be right for a homogenized winding, a filled polymer, a foam, a plasma and the like: then acknowledge it on one of them with a reason: {"value": ..., "accept": '
                   f'{{"{CODE}": "<reason>"}}}}.')


def _entries(tree, path):
    if isinstance(tree, dict):
        yield path, tree
        for key, value in tree.items():
            yield from _entries(value, [*path, key])
    elif isinstance(tree, list) and any(isinstance(v, dict) for v in tree):
        for i, value in enumerate(tree):
            yield from _entries(value, [*path, i])


def check(result) -> list[tuple[Diagnostic, str | None]]:
    """(``W-MATERIAL-PAIR``, the reason it is accepted with or None) for each material or physics entry with a combination
    outside its band."""
    si = result.si if isinstance(result.si, dict) else {}
    magnitude = [d.path for d in result.diagnostics if d.code == "W-MAGNITUDE"]
    thermal = not any(c.value < CRYOGENIC for c in result.conversions.values()
                      if hasattr(c, "quantity") and isinstance(c.value, float)
                      and units.quantity(c.quantity).unit == "K" and units.quantity(c.quantity).kind == "absolute")
    out = []
    for part in ("materials", "physics"):
        for path, entry in _entries(si.get(part), [part]):
            r = _record(entry)
            if len(r) < 2 and SPEED not in r:
                continue
            at = {n: display_path([*path, n if n in entry else "elasticity_tensor"]) for n in r}

            def about(name, found):
                return any(p == at[name] or p.startswith((f"{at[name]}.", f"{at[name]}[")) for p in found)
            wrong = broken(r, thermal, [n for n in r if about(n, magnitude)])
            authored = [n for n in r if about(n, result.conversions)]
            wrong = [p for p in wrong if set(p[2]) & set(authored)]          # a library material is not a slip of the author
            if not wrong:
                continue
            mend = repairs(r, wrong, authored, thermal)
            name = mend[0][0] if mend else next(n for n in wrong[0][2] if n in authored)
            offers = tuple(Suggestion(f"{r[n][0] * f:.12g} {units.quantity(n).unit}", r[n][0], r[n][0] * f, units.quantity(n).unit)
                           for n, f in mend if n == name and r[n][0] == r[n][1])
            d = Diagnostic(CODE, at[name], _message(r, wrong, mend), suggestions=offers)
            reasons = [(result.accepts.get(at[n]) or {}).get(CODE) for p in wrong for n in p[2]]
            out.append((d, next((reason for reason in reasons if reason), None)))
    return out
