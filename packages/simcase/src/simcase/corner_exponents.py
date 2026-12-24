# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The exponent L of the field r^L at a corner, from the angles, the materials and the conditions of its two faces.

Near a corner the displacement or the temperature goes as r^L and the stress or the flux as r^(L - 1), without limit where L
is below 1. ``exponent`` takes the sectors around the point, counter-clockwise from the first face, and the two faces, or
none for a point that material surrounds. It finds the roots of the determinant of the boundary and interface conditions in
0 < Re L < 1: the state (displacement and traction on a ray, or temperature and flux) is carried across each sector, and the
conditions of the two faces, or the return to the first ray, close the system. Rigid motions (L = 0 and 1) lie outside the
range. One material between faces that hold one component each, and a crack, have closed forms (``_closed_form``).
``NOTHING_CERTAIN`` where two roots are closer than ``ROOTS_APART`` or the search and the root count differ.
Used by ``listed_points``; docs/packages/simcase/mesh_check.md.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np

#: the range searched for a root: Re L from LOWEST to HIGHEST, |Im L| to WIDEST
LOWEST, HIGHEST, WIDEST = 0.02, 0.995, 1.5
#: two roots closer than this are not told apart
ROOTS_APART = 0.01
#: the faces of an elastic corner -> the entries of (u_r, u_theta, s_theta, tau) that vanish on it
FACES = {"clamped": (0, 1), "free": (2, 3), "normal held": (1, 3), "tangential held": (0, 2)}
#: the faces of a heat corner -> the entry of (T, q_theta) that vanishes on it
HEAT_FACES = {"fixed": 0, "free": 1}


@dataclass(frozen=True)
class Exponent:
    """The smallest root. ``value`` is its real part, None without a root in the range; ``imaginary`` its imaginary part;
    ``certain`` False where the roots are not told apart, and then ``value`` is not to be used."""
    value: float | None
    imaginary: float = 0.0
    certain: bool = True


NOTHING_CERTAIN = Exponent(None, 0.0, False)


def _elastic_basis(x, theta, kappa, mu):
    """(..., 4, 4): the state (u_r, u_theta, s_theta, tau) on the ray ``theta`` of the four terms of Williams's field with
    exponent ``x``, without the powers of r."""
    a, b = (x + 1) * theta, (x - 1) * theta
    ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    m = 1 / (2 * mu)
    rows = [[-m * (x + 1) * ca, -m * (x + 1) * sa, m * (kappa - x) * cb, m * (kappa - x) * sb],
            [m * (x + 1) * sa, -m * (x + 1) * ca, m * (kappa + x) * sb, -m * (kappa + x) * cb],
            [x * (x + 1) * ca, x * (x + 1) * sa, x * (x + 1) * cb, x * (x + 1) * sb],
            [x * (x + 1) * sa, -x * (x + 1) * ca, x * (x - 1) * sb, -x * (x - 1) * cb]]
    return np.moveaxis(np.array(rows), (0, 1), (-2, -1))


def _heat_basis(x, theta, k):
    c, s = np.cos(x * theta), np.sin(x * theta)
    return np.moveaxis(np.array([[c, s], [-k * x * s, k * x * c]]), (0, 1), (-2, -1))


def _determinant(x, sectors, faces, elastic):
    """The determinant of the closing conditions at the complex exponents ``x``."""
    x = np.asarray(x, dtype=complex)
    basis = (lambda t, m: _elastic_basis(x, t, *m)) if elastic else (lambda t, m: _heat_basis(x, t, m))
    size = 4 if elastic else 2
    across = np.broadcast_to(np.eye(size, dtype=complex), (*x.shape, size, size))
    for angle, material in sectors:
        across = basis(angle, material) @ np.linalg.inv(basis(0.0, material)) @ across
    if faces is None:
        return np.linalg.det(across - np.eye(size))
    zero = FACES if elastic else {k: (v,) for k, v in HEAT_FACES.items()}
    first, last = zero[faces[0]], zero[faces[1]]
    kept = [i for i in range(size) if i not in first]
    return np.linalg.det(across[..., last, :][..., kept])


def _count(f, low, high, wide) -> float:
    """The number of roots of the analytic ``f`` in the rectangle [low, high] x [-wide, wide], by the argument principle; NaN
    where a root is too close to its border."""
    corners = [low - 1j * wide, high - 1j * wide, high + 1j * wide, low + 1j * wide, low - 1j * wide]
    turns = 0.0
    for a, b in zip(corners, corners[1:]):
        for n in (400, 1600, 6400):
            v = f(a + (b - a) * np.linspace(0, 1, n + 1))
            with np.errstate(all="ignore"):
                step = np.angle(v[1:] / v[:-1])
            if np.all(np.isfinite(step)) and np.abs(step).max() < 1.0:
                break
        else:
            return math.nan
        turns += step.sum()
    return turns / (2 * math.pi)


def _polish(f, x):
    """Newton's method from ``x`` with a central difference; the root, or None."""
    for _ in range(60):
        h = 1e-6
        d = (f(x + h) - f(x - h)) / (2 * h)
        if d == 0 or not np.isfinite(d):
            return None
        step = f(x) / d
        x = x - step
        if not np.isfinite(x) or abs(x) > 10:
            return None
        if abs(step) < 1e-13:
            return x
    return None


@lru_cache(maxsize=512)
def _search(sectors, faces, elastic) -> Exponent:
    f = lambda x: _determinant(x, sectors, faces, elastic)                                # noqa: E731
    one = lambda x: complex(f(np.array([x]))[0])                                          # noqa: E731
    if faces is not None or elastic:
        scale = float(np.abs(f(np.linspace(0.1, 0.9, 9))).max())
        if not math.isfinite(scale) or scale == 0.0:
            return NOTHING_CERTAIN
    real, imaginary = np.linspace(LOWEST, HIGHEST, 196), np.linspace(0, WIDEST, 61)
    size = np.abs(f(real[:, None] + 1j * imaginary[None, :]))
    padded = np.pad(size, 1, constant_values=np.inf)
    padded[:, 0] = padded[:, 2]                                                           # conjugate roots
    around = np.min([padded[1 + i:padded.shape[0] - 1 + i, 1 + j:padded.shape[1] - 1 + j]
                     for i in (-1, 0, 1) for j in (-1, 0, 1) if (i, j) != (0, 0)], axis=0)
    roots = []
    for i, j in np.argwhere(size <= around):
        x = _polish(one, complex(real[i], imaginary[j]))
        if x is None or not LOWEST < x.real < HIGHEST or abs(x.imag) > WIDEST:
            continue
        x = complex(x.real, 0.0 if abs(x.imag) < 1e-9 else abs(x.imag))
        if all(abs(x - y) > 1e-7 for y in roots):
            roots.append(x)
    roots.sort(key=lambda x: (x.real, x.imag))
    if not roots:
        return Exponent(None) if abs(_count(f, LOWEST, HIGHEST, WIDEST)) < 0.5 else NOTHING_CERTAIN
    x = roots[0]
    # no root is missed to the left, and none hides beside the one found
    border = x.real - ROOTS_APART / 2
    if border > LOWEST and not abs(_count(f, LOWEST, border, WIDEST)) < 0.5:
        return NOTHING_CERTAIN
    wide = ROOTS_APART if x.imag == 0 else x.imag + ROOTS_APART
    right = min(x.real + ROOTS_APART, (HIGHEST + 1) / 2)
    if round_or_none(_count(f, max(x.real - ROOTS_APART, LOWEST / 2), right, wide)) != (1 if x.imag == 0 else 2):
        return NOTHING_CERTAIN
    if 0 < x.imag < ROOTS_APART / 2:
        return NOTHING_CERTAIN
    return Exponent(x.real, x.imag)


def round_or_none(v):
    return None if not math.isfinite(v) else round(v)


def _merged(sectors):
    out = []
    for angle, material in sectors:
        if out and out[-1][1] == material:
            out[-1] = (out[-1][0] + angle, material)
        else:
            out.append((angle, material))
    return out


def _closed_form(angle, first, last) -> float | None:
    """The smallest exponent above 0 of one material between two faces that each hold one component, |k pi / w - 1| or, for one
    normal and one tangential, |(k - 1/2) pi / w - 1|, and of a crack between two faces alike, k / 2; None for other faces.
    Several fields can share such an exponent, which a search cannot tell from two exponents that nearly agree."""
    held = {"normal held", "tangential held"}
    if first in held and last in held:
        shift = 0.0 if first == last else 0.5
        found = [abs((k - shift) * math.pi / angle + s) for k in range(0, 8) for s in (-1, 1)]
        return min(v for v in found if v > 1e-9)
    if first == last and abs(angle - 2 * math.pi) < 1e-9:
        return 0.5
    return None


def elastic_exponent(sectors, faces, plane: str) -> Exponent:
    """The exponent of an elastic corner. ``sectors``: [(angle in rad, (Young's modulus, Poisson's ratio))] counter-clockwise
    from the first face; ``faces``: two names of ``FACES``, or None where material surrounds the point."""
    stiffest = max(e / (2 * (1 + nu)) for _a, (e, nu) in sectors)
    own = []
    for angle, (e, nu) in sectors:
        kappa = 3 - 4 * nu if plane == "strain" else (3 - nu) / (1 + nu)
        own.append((round(float(angle), 12), (float(kappa), float(e / (2 * (1 + nu)) / stiffest))))
    own = _merged(own)
    if faces is None and len({m for _a, m in own}) == 1:
        return Exponent(None)                                                             # one material all round
    if faces is not None and len(own) == 1:
        known = _closed_form(own[0][0], *faces)
        if known is not None:
            return Exponent(known if known < HIGHEST else None)
    return _search(tuple(own), None if faces is None else tuple(faces), True)


def heat_exponent(sectors, faces) -> Exponent:
    """The exponent of a heat corner. ``sectors``: [(angle in rad, conductivity)]; ``faces``: two of "fixed" and "free"
    (insulated, a given flux or convection), or None where material surrounds the point."""
    most = max(k for _a, k in sectors)
    own = _merged([(round(float(a), 12), float(k / most)) for a, k in sectors])
    if faces is None and len({k for _a, k in own}) == 1:
        return Exponent(None)
    return _search(tuple(own), None if faces is None else tuple(faces), False)
