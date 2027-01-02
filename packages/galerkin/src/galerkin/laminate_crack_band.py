# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Damage of laminated shells with a fracture energy for each failure mode (crack band, saw-tooth softening).

Import this submodule explicitly. Ply discount (galerkin.laminate_failure) removes a failed ply's stiffness at
once, so what a crack costs falls with the element size, and so does the ultimate load. Here every triangle and ply
softens over a strain that depends on its size, so that a crack dissipates the given energy per area on any mesh
fine enough.

The softening of a ply's fibre and matrix family is a sequence of ``tooth_count`` brittle steps. Each lowers the
family's stiffness and strength; between them the shell is linear, so every point of the path comes from a linear
solve and no iteration is needed. The load factor falls where the structure weakens.

SI units, keyword-only registry names. JAX or PyTorch values raise TypeError.
docs/packages/galerkin/laminate_crack_band.md holds the contract.
"""
from __future__ import annotations

import warnings
from collections.abc import Sequence
from dataclasses import dataclass, fields
from types import MappingProxyType

import numpy as np

from .core.checks import contains_live
from . import _laminate_common
from ._public import ResultSurface, refuse_text
from .laminate_failure import PlyStrength
from ._plate_common import MID_RULE
from .laminated_plate import IsotropicPly, OrthotropicPly
from .shell import DamagedFacets

__all__ = ["PlyFractureEnergy", "CrackBandFailure", "CrackBandExperimentalWarning", "largest_facet_extent",
           "solve_crack_band_shell"]

MODES = ("fiber_tension", "fiber_compression", "matrix_tension", "matrix_compression", "shear")
#: stiffness left to a family after its last tooth
RESIDUAL = 1e-6
#: a shell is broken, only its residual stiffness being left, when its stiffness is below the first fraction of the
#: intact one, or below the second while further damage needs more than the third times the largest load factor so far
BROKEN = 1e-4, 1e-3, 1e2
#: a single tooth can let the load snap back and recover; it has dropped for good when it stays low for this many steps
#: times the number of teeth
PATIENCE = 10
#: largest error of the energy balance, over the largest energy so far, that a step may have
BALANCE = 1e-6
#: relative width within which load factors count as equal, so that symmetric facets lose their teeth together
TIE_TOLERANCE = 1e-9
#: from this count on the largest force of a coupon with a hole stayed within 5 % of that with 80 teeth
RELIABLE_TOOTH_COUNT = 28
_EXPERIMENTAL = ("experimental: against tests of coupons with 6 and 10 mm holes the calculated strength was 16 to 29 % too "
                 "high with 10 teeth and rises with more (2 mm hole: about 20 % too high when converged), and a shear crack that crosses the mesh lines cost up to 12 times its energy. Do not use the "
                 "ultimate load for allowables (docs/packages/galerkin/laminate_crack_band.md, Validation)")
_STRENGTHS = ("longitudinal_tensile_strength", "longitudinal_compressive_strength", "transverse_tensile_strength",
              "transverse_compressive_strength", "in_plane_shear_strength")


class CrackBandExperimentalWarning(UserWarning):
    """Every result with damage: the method missed registered criteria, on the unsafe side for larger open holes."""


def _plain(name, value):
    refuse_text(name, value)
    if contains_live(value) or (isinstance(value, (list, tuple)) and any(contains_live(v) for v in value)):
        raise TypeError(f"{name}: laminate damage takes NumPy or Python numbers (no JAX or PyTorch values)")


def _number(name, value, low, high, *, closed=False):
    _plain(name, value)
    v = np.asarray(value, dtype=float)
    if v.shape != () or not (low <= v if closed else low < v) or not v < high:
        raise ValueError(f"{name} must lie in {'[' if closed else '('}{low:g}, {high:g})")
    return float(v)


@dataclass(frozen=True, kw_only=True)
class PlyFractureEnergy:
    """The energy that a crack through a ply dissipates per crack area (J/m^2), for each failure mode.

    Fibre modes: a crack across the fibres. Matrix modes and shear: a crack along them, opened or crushed by the
    transverse stress or sheared by the in-plane shear stress. All five are required."""
    fiber_tension_fracture_energy: float
    fiber_compression_fracture_energy: float
    matrix_tension_fracture_energy: float
    matrix_compression_fracture_energy: float
    shear_fracture_energy: float

    def __post_init__(self):
        for f in fields(self):
            _number(f.name, getattr(self, f.name), 0.0, np.inf)


@dataclass(frozen=True)
class CrackBandFailure(ResultSurface):
    """The path of a shell from its first damage, one entry per step (S steps).

    ``load_factor`` (S,) multiplies the loads or prescribed values and may fall; temperatures are held.
    ``load_carried`` (S,) is the load factor; with prescribed values it is the force that does their work, over that of
    the undamaged shell at load factor 1. ``maximum_displacement`` (m), ``external_work`` and ``strain_energy`` (J, the
    change of the elastic energy) belong to the step just before its damage.

    ``intact_load`` (J) is the work of the undamaged shell's force on the prescribed values, per load factor; None if
    loads drive the shell. The force itself, along a displacement d that one edge is given at load factor 1, is
    ``load_carried * intact_load / d``. Held temperatures add to that force, so it need not be zero at load factor 0 and
    cannot be taken from the work of the first step.

    ``dissipated_energy`` and ``released_energy`` (J) are totals that include the step's own damage. The cracks
    dissipate the first. The shell gives up the second at the drops, which is more, because a weakened facet stretches
    while its neighbours unload; the difference shrinks with more teeth. The work done up to a step is its
    ``strain_energy`` plus the ``released_energy`` of the step before. ``event_step``, ``event_facet``,
    ``event_ply`` and ``event_mode`` list every lost tooth. ``fiber_damage`` and ``matrix_damage`` (triangles,
    plies) are the lost fractions of stiffness at the end, 0 to 1.

    ``ultimate_load_factor`` is that of the largest load carried, None unless the path passed it. ``end`` is
    "load_drop", "collapse" (only the residual stiffness is left), "energy_balance" (the next step's balance was worse
    than 1e-6, so it was dropped), "step_limit" or "no_failure" (no further damage at any load factor); ``end_reason``
    says so in words, with the numbers. Every step given has passed the balance. ``lowered_facets`` counts the
    facets whose strength was lowered because they are too large (``oversized_facets="lower_strength"``), and
    ``size_ratio`` (plies, 5) is the largest facet's extent across a crack over the allowed one (2 E G / X^2, or less
    with "maximum_stress") with the strengths given, for fibre tension and compression, matrix tension and compression,
    and shear; above 1 a facet is too large. ``strength_factor`` (plies, 5) is the lowest strength that a facet had at the
    start over the one given: 1 unless strengths were lowered."""
    UNITS = MappingProxyType({"load_factor": "1", "load_carried": "1", "maximum_displacement": "m",
                              "external_work": "J", "strain_energy": "J", "dissipated_energy": "J",
                              "released_energy": "J", "fiber_damage": "1", "matrix_damage": "1", "size_ratio": "1", "strength_factor": "1",
                              "first_ply_load_factor": "1", "ultimate_load_factor": "1", "intact_load": "J"})
    BASIS = "3d"

    load_factor: np.ndarray
    load_carried: np.ndarray
    maximum_displacement: np.ndarray
    external_work: np.ndarray
    strain_energy: np.ndarray
    dissipated_energy: np.ndarray
    released_energy: np.ndarray
    event_step: np.ndarray
    event_facet: np.ndarray
    event_ply: np.ndarray
    event_mode: np.ndarray
    fiber_damage: np.ndarray
    matrix_damage: np.ndarray
    first_ply_load_factor: float
    ultimate_load_factor: float | None
    end: str
    end_reason: str
    lowered_facets: int
    size_ratio: np.ndarray
    intact_load: float | None
    strength_factor: np.ndarray


def _per_ply(name, value, kind, count):
    if isinstance(value, kind):
        return (value,) * count
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence) or len(value) != count \
            or not all(isinstance(v, kind) for v in value):
        raise ValueError(f"{name} must be one {kind.__name__} or a sequence of one per ply ({count})")
    return tuple(value)


def tooth_strains(ratio, tooth_count):
    """The last strain ratio e_f >= 1 of a softening line whose teeth dissipate ``ratio`` times the energy density
    at its first tooth; not in ``__all__``."""
    ratio = np.maximum(np.asarray(ratio, dtype=float), 1.0)
    low, high = np.ones_like(ratio), 1.0 + 8.0 * ratio
    for _ in range(80):
        middle = 0.5 * (low + high)
        under = tooth_energy(middle, tooth_count) < ratio
        low, high = np.where(under, middle, low), np.where(under, high, middle)
    return 0.5 * (low + high)


def _tooth(k, last, tooth_count):
    """(strength, strain, stiffness) of tooth k relative to the first; after the last, the residual stiffness."""
    x, e = 1.0 - k / tooth_count, 1.0 + k / tooth_count * (last - 1.0)
    return x, e, np.where(k >= tooth_count, RESIDUAL, np.maximum(x / e, RESIDUAL))


def tooth_energy(last, tooth_count):
    """Energy density that the teeth dissipate, over that stored at the first tooth; not in ``__all__``."""
    total = 0.0
    for k in range(tooth_count):
        _, e, d = _tooth(k, last, tooth_count)
        total = total + (d - _tooth(k + 1, last, tooth_count)[2]) * e * e
    return total


class _Plies:
    """The stack's constants, and its sections with a stiffness factor for each facet, ply and family."""

    def __init__(self, layers, shear_correction_factor):
        constants = np.array([_laminate_common.constants(p) for p in layers]).T
        self.e1, self.e2, self.nu, self.g12, self.g13, self.g23, a1, a2, self.theta = constants
        t = np.array([float(p.thickness) for p in layers])
        self.thickness = t
        self.z = -0.5 * t.sum() + np.concatenate([[0.0], np.cumsum(t)])
        z0, z1 = self.z[:-1], self.z[1:]
        self.moments = np.stack([z1 - z0, 0.5 * (z1 ** 2 - z0 ** 2), (z1 ** 3 - z0 ** 3) / 3.0])
        self.alpha = np.stack([a1, a2, 0.0 * a1], axis=1)                       # ply axes
        c, s = np.cos(self.theta), np.sin(self.theta)
        self.turn = np.stack([np.stack([c * c, s * s, c * s], 1), np.stack([s * s, c * c, -c * s], 1),
                              np.stack([-2 * c * s, 2 * c * s, c * c - s * s], 1)], axis=1)
        self.turn_shear = np.stack([np.stack([c, s], 1), np.stack([-s, c], 1)], axis=1)
        self.k, self.shear = shear_correction_factor, None
        if self.k is None:                                       # that of the intact plies' equilibrium, lowered by what each loses of it
            self.k = 5.0 / 6.0
            if not _laminate_common.uniform(layers):
                self.shear = _laminate_common.damaged_shear(layers)

    def stiffness(self, fiber, matrix):
        """(..., plies, 3, 3) in ply axes: E1 and nu12 times ``fiber``, E2 and G12 times ``matrix``."""
        q = np.zeros((*fiber.shape, 3, 3))
        den = 1.0 - fiber * matrix * self.nu ** 2 * self.e2 / self.e1
        q[..., 0, 0] = fiber * self.e1 / den
        q[..., 1, 1] = matrix * self.e2 / den
        q[..., 0, 1] = q[..., 1, 0] = fiber * matrix * self.nu * self.e2 / den
        q[..., 2, 2] = matrix * self.g12
        return q

    def section(self, fiber, matrix):
        """A, B, D, A_s (n, ...), thermal resultants and thermal energy constants, in the laminate's axes."""
        q = self.stiffness(fiber, matrix)
        bar = np.einsum("pia,npij,pjb->npab", self.turn, q, self.turn)
        a, b, d = (np.einsum("p,npab->nab", m, bar) for m in self.moments)
        g = np.zeros((*fiber.shape, 2, 2))
        g[..., 0, 0], g[..., 1, 1] = matrix * self.g13, matrix * self.g23
        if self.shear is None:
            shear = self.k * np.einsum("p,pia,npij,pjb->nab", self.thickness, self.turn_shear, g, self.turn_shear)
        else:
            shear = self.shear(np.einsum("pia,npij,pjb->npab", self.turn_shear, g, self.turn_shear))
        pull = np.einsum("npij,pj->npi", q, self.alpha)
        force = np.einsum("pia,npi->npa", self.turn, pull)
        n0, m0, mg = (np.einsum("p,npa->na", m, force) for m in self.moments)
        constant = np.einsum("mp,npi,pi->nm", self.moments, pull, self.alpha)
        return a, b, d, shear, (n0, m0, m0, mg), constant

    def strain(self, reference, curvature, dt, dg):
        """(facets, plies, 2, points, 3) elastic strain at the bottom and top of each ply, in ply axes."""
        z = np.stack([self.z[:-1], self.z[1:]], axis=1)
        flat = np.einsum("pia,tqa->tpqi", self.turn, reference)[:, :, None]
        bent = np.einsum("pia,tqa->tpqi", self.turn, curvature)[:, :, None]
        heat = (dt[:, None, None] + dg[:, None, None] * z)[..., None] * self.alpha[:, None]
        return flat - z[..., None, None] * bent - heat[:, :, :, None]


def _reserve(fixed, scaled, fiber_strength, matrix_strength, criterion):
    """Smallest load factor >= 0 at which fixed + R scaled (..., points, 3) reaches the criterion, and the mode number,
    of the fibre and of the matrix family. ``fiber_strength`` (..., 2), ``matrix_strength`` (..., 3).

    Stresses enter by their mean squares over the points of a triangle, and the sign of their mean chooses between
    tension and compression. Beside a crack a triangle can be strained at its corners and not at its centre; its
    centre would then let it store more than the fracture energy."""
    def mean(a, b, i):
        return (a[..., i] * b[..., i]).mean(axis=-1)

    def root(terms, sided, strengths):
        """Load factor and index of ``strengths`` (plus, minus) for the sum of (component, strength or None) terms.

        A sign holds from ``low`` to ``high``, between 0, the factor at which the mean stress changes sign, and infinity.
        The sum of squares is convex in the factor, so it reaches 1 at ``low`` or at its larger root. A residual stress above
        the strength of the other sign puts the smaller root before the change of sign, where it means nothing."""
        f, s = fixed[..., sided].mean(axis=-1), scaled[..., sided].mean(axis=-1)
        turn = np.where(s != 0, -f / s, np.inf)
        best, side = np.full(f.shape, np.inf), np.zeros(f.shape, dtype=int)
        for number, (sign, strength) in enumerate(zip((1.0, -1.0), strengths)):
            a2 = a1 = a0 = 0.0
            for i, other in terms:
                w = (strength if other is None else other) ** -2
                a2, a1, a0 = a2 + w * mean(scaled, scaled, i), a1 + w * mean(fixed, scaled, i), \
                    a0 + w * mean(fixed, fixed, i)
            a0 = a0 - 1.0
            enters = sign * s > 0                                     # the load drives the stress towards this sign
            low = np.where(enters, np.maximum(turn, 0.0), 0.0)
            high = np.where(enters, np.inf, np.where(s == 0, np.where(sign * f >= 0, np.inf, -np.inf), turn))
            q = np.sqrt(np.maximum(a1 * a1 - a2 * a0, 0.0))
            r = np.where((a1 > 0) & (a0 < 0), -a0 / (a1 + q), (q - a1) / a2)
            r = np.where((a2 * low + 2.0 * a1) * low + a0 >= 0, low, np.where(np.isfinite(r), np.maximum(r, low), np.inf))
            take = (r <= high * (1.0 + 1e-9)) & (r < best)
            best, side = np.where(take, r, best), np.where(take, number, side)
        return best, side

    with np.errstate(all="ignore"):
        fiber = root(((0, None),), 0, (fiber_strength[..., 0], fiber_strength[..., 1]))
        yt, yc, sl = (matrix_strength[..., i] for i in range(3))
        if criterion == "maximum_stress":
            r, side = root(((1, None),), 1, (yt, yc))
            t, _ = root(((2, None),), 2, (sl, sl))
            return fiber, (np.minimum(r, t), np.where(t < r, 4, 2 + side))
        r, side = root(((1, None), (2, sl)), 1, (yt, yc))
        at = fixed + np.where(np.isfinite(r), r, 0.0)[..., None, None] * scaled
        shear = mean(at, at, 2) / sl ** 2 > mean(at, at, 1) / np.where(side == 0, yt, yc) ** 2     # the larger term
        return fiber, (r, np.where(shear, 4, 2 + side))


def _mean_product(a, b):
    """Mean over a ply's thickness of the product of two quantities linear in z, given at (..., bottom/top)."""
    return (2.0 * (a * b).sum(-1) + a[..., 0] * b[..., 1] + a[..., 1] * b[..., 0]) / 6.0


def _band_lengths(shell, theta):
    """(facets, plies, 2) extent (m) of each facet along the fibres (fibre cracks) and across them."""
    c, s = shell.axis
    x = shell.geo.x
    out = np.empty((len(x), len(theta), 2))
    for i, angle in enumerate(theta):
        cc, ss = c * np.cos(angle) - s * np.sin(angle), s * np.cos(angle) + c * np.sin(angle)
        out[:, i, 0] = np.ptp(x[..., 0] * cc[:, None] + x[..., 1] * ss[:, None], axis=1)
        out[:, i, 1] = np.ptp(-x[..., 0] * ss[:, None] + x[..., 1] * cc[:, None], axis=1)
    return out


def _joint_extent(stored, energy):
    """Largest extent (..., 5) of a triangle whose transverse and shear stress reach their strengths together, from the
    energy density ``stored`` (..., 5) of each mode at its strength.

    With "maximum_stress" the two energies add, and the crack may only cost their mix. Between this state and one
    stress alone the limit is never below the smaller of the two ends, so the ends cover every state."""
    out = np.full(np.broadcast_shapes(stored.shape, energy.shape), np.inf)
    for side in (2, 3):
        both = stored[..., side] + stored[..., 4]
        out[..., side] = (energy[..., side] * stored[..., side] + energy[..., 4] * stored[..., 4]) / both ** 2
    out[..., 4] = np.minimum(out[..., 2], out[..., 3])
    return out


def _allowed(strength, energy, plies, criterion):
    """(modulus, 2 E G / X^2, the largest extent that ``criterion`` allows), each (plies, 5)."""
    modulus = np.stack([plies.e1, plies.e1, plies.e2, plies.e2, plies.g12], axis=1)
    single = 2.0 * modulus * energy / strength ** 2
    if criterion == "maximum_stress":
        return modulus, single, np.minimum(single, _joint_extent(strength ** 2 / (2.0 * modulus), energy))
    return modulus, single, single


def _sized(strength, energy, plies, length, oversized_facets, criterion):
    """Strengths (facets, plies, 5) that no facet is too large for, the number of facets lowered to that end, the largest
    extent over the allowed one and the lowest strength used over the one given (both (plies, 5))."""
    modulus, single, allowed = _allowed(strength, energy, plies, criterion)
    band = length[..., [0, 0, 1, 1, 1]]
    over = band > allowed * (1.0 + 1e-12)
    if not over.any():
        return np.broadcast_to(strength, band.shape).copy(), 0, (band / allowed).max(axis=0), np.ones(allowed.shape)
    t, i, j = np.unravel_index(np.argmax(band / allowed), band.shape)
    count = int(over.any(axis=(1, 2)).sum())
    text = (f"{count} of {len(band)} triangles are too large to soften: their stored energy at failure exceeds the "
            f"fracture energy. The worst is triangle {t}, ply {i}, {MODES[j]}: its extent across the crack is "
            f"{band[t, i, j]:.3g} m, and "
            + ("2 E G / X^2" if allowed[i, j] == single[i, j] else "that stress together with "
               + ("the transverse stress" if j == 4 else "the shear stress")) + f" allows {allowed[i, j]:.3g} m")
    if oversized_facets == "refuse":
        raise ValueError(text + '. Refine the mesh where damage is expected, or accept lower strengths elsewhere with '
                         'oversized_facets="lower_strength"')
    warnings.warn(text + ". Their strengths were lowered to fit, so damage may start too early there", UserWarning,
                  stacklevel=4)
    lowered = np.where(band > single * (1.0 + 1e-12), np.sqrt(2.0 * modulus * energy / band), strength)
    if criterion == "maximum_stress":                                 # the stored energy goes with the strength squared
        excess = np.maximum(band / _joint_extent(lowered ** 2 / (2.0 * modulus), energy), 1.0)
        lowered = lowered / np.sqrt(excess)
    return lowered, count, (band / allowed).max(axis=0), (lowered / strength).min(axis=0)


def _material(layers, strengths, fracture_energies, criterion):
    """The checked strengths and energies, one per ply."""
    if isinstance(layers, (str, bytes)) or not isinstance(layers, Sequence) or len(layers) == 0 \
            or not all(isinstance(p, (IsotropicPly, OrthotropicPly)) for p in layers):
        raise ValueError("layers must be a non-empty sequence of IsotropicPly or OrthotropicPly")
    strengths = _per_ply("strengths", strengths, PlyStrength, len(layers))
    energies = _per_ply("fracture_energies", fracture_energies, PlyFractureEnergy, len(layers))
    if criterion not in ("hashin_rotem", "maximum_stress"):
        raise ValueError('criterion must be "hashin_rotem" or "maximum_stress": the fracture energy needs a failure mode '
                         "that one stress drives")
    return strengths, energies


def _table(records, names):
    return np.array([[getattr(r, name) for name in names] for r in records], dtype=float)


def largest_facet_extent(*, layers, strengths, fracture_energies, criterion="hashin_rotem"):
    """The largest extent (plies, 5) in m that a triangle may have across a crack in solve_crack_band_shell, for fibre
    tension and compression, matrix tension and compression, and shear; a larger one is refused or its strengths are
    lowered. Fibre modes: its extent along the ply's fibres; the others: across them. Arguments
    as there."""
    strengths, energies = _material(layers, strengths, fracture_energies, criterion)
    return _allowed(_table(strengths, _STRENGTHS), _table(energies, [f.name for f in fields(PlyFractureEnergy)]),
                    _Plies(layers, 5.0 / 6.0), criterion)[2].copy()


def _first_at_vertices(shell, plies, mechanical, thermal, strength, criterion):
    """(load factor, vertex) at which the undamaged shell first reaches the ``strength`` (plies, 5) at a vertex, None at no load factor.

    The strains are linear on a triangle. Averaged by area over the triangles around a vertex they come out a little low beside an edge, and
    those of the single triangles a little high, so the load factor is the geometric mean of the two; the vertex is that of the averages."""
    triangles, count = shell.geo.tri, len(shell.geo.nodes3)
    spread, weight = np.linalg.inv(MID_RULE[0]), np.bincount(triangles.ravel(), np.repeat(shell.geo.area, 3), count)
    alone = np.einsum("vq,ktqc->ktvc", spread, np.stack([*mechanical, *thermal])).reshape(4, -1, 3)
    heat = np.repeat(np.stack(shell.centroid), 3, axis=1)                     # (2, 3 T): uniform on a triangle

    def averaged(values):
        out = np.zeros((count, *values.shape[1:]))
        np.add.at(out, triangles.ravel(), (values.T * np.repeat(shell.geo.area, 3)).T)
        return (out.T / np.where(weight > 0, weight, 1.0)).T

    q = plies.stiffness(np.ones(len(plies.z) - 1), np.ones(len(plies.z) - 1))

    def first(e, k, hot_e, hot_k, dt, dg):
        """The lowest load factor of each point (n,), from strains and curvatures (n, 3)."""
        none = np.zeros(len(e))
        scaled, fixed = (np.einsum("pij,npzqj->npzqi", q, plies.strain(*a)) for a in (
            (e[:, None], k[:, None], none, none), (hot_e[:, None], hot_k[:, None], dt, dg)))
        return np.minimum(*(f for f, _ in _reserve(fixed, scaled, strength[:, None, :2], strength[:, None, 2:], criterion))).reshape(
            len(e), -1).min(axis=1)

    smooth = np.where(weight > 0, first(*map(averaged, alone), *map(averaged, heat)), np.inf)
    at = int(smooth.argmin())
    return (float(np.sqrt(smooth[at] * first(*alone, *heat).min())), at) if np.isfinite(smooth[at]) else None


def solve_crack_band_shell(mesh, *, layers, strengths, fracture_energies, tooth_count, material_axis,
                           criterion="hashin_rotem", oversized_facets="refuse", load_factor_window=0.0,
                           end_load_ratio=0.5, step_limit=10000, shear_correction_factor=None, gauge_pressure=None,
                           traction=None, force=None, temperature_change=None, temperature_gradient=None, held=None,
                           prescribed=None, held_vertices=None) -> CrackBandFailure:
    """Damage of a laminated shell up to and beyond its ultimate load, its loads growing in proportion.

    Experimental, and a result with damage says so with ``CrackBandExperimentalWarning``: for coupons with 6 and 10 mm
    holes the strength came out 16 to 29 % above the tests, so do not use it for allowables. A shear crack that crosses
    the mesh lines cost up to 12 times its energy: let the mesh lines follow the fibres where a ply may split.

    Loads, supports and temperatures as in galerkin.shell.solve_laminated_shell; either loads or nonzero prescribed
    values are scaled. ``strengths`` (PlyStrength) and ``fracture_energies`` (PlyFractureEnergy): one for all plies
    or one per ply. ``criterion``: "hashin_rotem" (fibre |s11| = X; matrix (s22/Y)^2 + (s12/S)^2 = 1) or
    "maximum_stress". ``tooth_count`` >= 2, and at least 28 unless a single cell is
    studied: more teeth follow linear softening more closely and cost more solves;
    check that the result does not change with it.

    A triangle must be smaller across a crack than 2 E G / X^2, or it is refused; with "maximum_stress" it must also
    be small enough for a transverse and a shear stress that reach their strengths together. ``oversized_facets=
    "lower_strength"`` lowers its strength instead, with a warning. The path ends when the load carried has stayed
    below ``end_load_ratio`` of its maximum for 10 ``tooth_count`` steps. ``load_factor_window`` w lets all plies within
    a fraction w above the step's load factor lose a tooth together; where the stress is nearly uniform many rows of
    triangles then break at once and dissipate more than one crack.

    Cracks run along or across the fibres of each ply, the plies of a triangle crack independently, and a crack that
    closes again stays soft. Delamination and large displacements are left out."""
    return crack_band_path(
        mesh, layers=layers, strengths=strengths, fracture_energies=fracture_energies, tooth_count=tooth_count,
        material_axis=material_axis, criterion=criterion, oversized_facets=oversized_facets,
        load_factor_window=load_factor_window, end_load_ratio=end_load_ratio, step_limit=step_limit,
        shear_correction_factor=shear_correction_factor, gauge_pressure=gauge_pressure, traction=traction,
        force=force, temperature_change=temperature_change, temperature_gradient=temperature_gradient, held=held,
        prescribed=prescribed, held_vertices=held_vertices)[0]


def crack_band_path(mesh, *, layers, strengths, fracture_energies, tooth_count, material_axis,
                    criterion="hashin_rotem", oversized_facets="refuse", load_factor_window=0.0,
                    end_load_ratio=0.5, step_limit=10000, shear_correction_factor=None, gauge_pressure=None,
                    traction=None, force=None, temperature_change=None, temperature_gradient=None, held=None,
                    prescribed=None, held_vertices=None) -> tuple:
    """``(CrackBandFailure, (load factor, vertex) or None)``: ``solve_crack_band_shell``, which says what it takes, and where the
    undamaged shell reaches a ply's strength first when its stresses are read at the vertices, averaged over the triangles around each. The
    path reads them over whole triangles, and beside a hole or a grip that is late. Not in ``__all__``."""
    strengths, energies = _material(layers, strengths, fracture_energies, criterion)
    if oversized_facets not in ("refuse", "lower_strength"):
        raise ValueError('oversized_facets must be "refuse" or "lower_strength"')
    for name, value, low in (("tooth_count", tooth_count, 2), ("step_limit", step_limit, 1)):
        _plain(name, value)
        if isinstance(value, bool) or not isinstance(value, (int, np.integer)) or value < low:
            raise ValueError(f"{name} must be an integer of at least {low}")
    window = _number("load_factor_window", load_factor_window, 0.0, 1.0, closed=True)
    ratio = _number("end_load_ratio", end_load_ratio, 0.0, 1.0, closed=True)
    correction = shear_correction_factor
    if correction is not None:
        correction = _number("shear_correction_factor", correction, 0.0, np.inf)
    shell = DamagedFacets(mesh, material_axis=material_axis, shear_correction_factor=correction,
                          gauge_pressure=gauge_pressure, traction=traction, force=force,
                          temperature_change=temperature_change, temperature_gradient=temperature_gradient, held=held,
                          prescribed=prescribed, held_vertices=held_vertices, caller="solve_crack_band_shell")
    _laminate_common.require_expansion(layers, temperature_change, temperature_gradient)
    plies = _Plies(layers, correction)
    energy = _table(energies, [f.name for f in fields(PlyFractureEnergy)])
    length = _band_lengths(shell, plies.theta)
    strength, lowered, size, factor_used = _sized(_table(strengths, _STRENGTHS), energy, plies, length, oversized_facets, criterion)
    count = (len(length), len(layers), 2)                             # the last axis: fibre, matrix
    tooth, last = np.zeros(count, dtype=int), np.ones(count)
    relative, stiffness = np.ones(count), np.ones(count)
    shell.start(*plies.section(stiffness[..., 0], stiffness[..., 1]))
    loaded, driven = bool(np.any(shell.load)), bool(np.any(shell.x_held))
    if not loaded and not driven:
        raise ValueError("solve_crack_band_shell needs a load or a nonzero prescribed value to scale")
    if loaded and driven:
        raise ValueError("solve_crack_band_shell scales either loads or nonzero prescribed values, not both")
    dt, dg = shell.centroid
    none = np.zeros_like(dt)
    vertices = 6 * np.arange(len(shell.geo.nodes3))[:, None] + np.arange(3)

    def state(level):
        """The response, its free energy and the load it carries at a load factor."""
        x = shell.x @ [level, 1.0]
        kx, h = shell.times(x), shell.heat()
        r = kx - h - level * shell.load
        carried = level if loaded else float(shell.x_held @ r)
        return x, 0.5 * float(x @ kx) - float(x @ h) + 0.5 * float(shell.ce.sum()), carried

    def secant():
        """Load carried per load factor (prescribed values), or load factor per generalised displacement (loads)."""
        one = shell.x[:, 0]
        return float(shell.x_held @ shell.times(one)) if driven else 1.0 / float(shell.load @ one)

    x, free, _ = state(0.0)
    intact, furthest = secant(), 0.0
    level, work, dissipated, released, start = 0.0, 0.0, 0.0, 0.0, free
    end, reason, largest = "no_failure", "no ply reaches its strength at any load factor", 0.0
    rows, events, peak, at_peak, first = [], [], -np.inf, None, np.inf
    patience = PATIENCE * int(tooth_count)
    force_before, at_vertices = state(0.0)[2], None
    while True:
        mechanical, thermal = shell.strains()
        if not rows:
            at_vertices = _first_at_vertices(shell, plies, mechanical, thermal, _table(strengths, _STRENGTHS), criterion)
        q = plies.stiffness(stiffness[..., 0], stiffness[..., 1])
        scaled = np.einsum("tpij,tphqj->tphqi", q, plies.strain(*mechanical, none, none))
        fixed = np.einsum("tpij,tphqj->tphqi", q, plies.strain(*thermal, dt, dg))
        (rf, mf), (rm, mm) = _reserve(fixed, scaled, (strength[..., :2] * relative[..., :1])[:, :, None],
                                      (strength[..., 2:] * relative[..., 1:])[:, :, None], criterion)
        factor, mode = np.empty(count), np.empty(count, dtype=int)
        for family, (r, m) in enumerate(((rf, mf), (rm, mm))):
            j = r.argmin(axis=2)[..., None]
            factor[..., family] = np.take_along_axis(r, j, 2)[..., 0]
            mode[..., family] = np.take_along_axis(m, j, 2)[..., 0]
        factor[tooth >= tooth_count] = np.inf
        lowest = float(factor.min())
        if not np.isfinite(lowest):
            end = "no_failure"
            break
        left = secant() / intact if rows else 1.0
        if left < BROKEN[0] or left < BROKEN[1] and lowest > BROKEN[2] * furthest:
            end = "collapse"                                          # what is left is the residual stiffness
            reason = f"the stiffness fell to {left:.2g} of the intact one: only the residual stiffness is left"
            break
        moved, energy_now, carried = state(lowest)
        # the loads move the shell from the last step's end to this load factor
        if loaded:
            work += 0.5 * (level + lowest) * float(shell.load @ (moved - x))
        else:
            work += 0.5 * (force_before + carried) * (lowest - level)
        largest = max(largest, abs(work), abs(energy_now - start), released)
        error = abs(work - (energy_now - start) - released)
        if error > BALANCE * largest:
            end = "energy_balance"
            reason = (f"at load factor {lowest:.6g} the work, the strain energy and the released energy disagree by "
                      f"{error / largest:.1e} of the largest of them (limit {BALANCE:g}); that step was dropped")
            break
        furthest = max(furthest, lowest)
        level, x = lowest, moved
        if carried > peak:
            peak, at_peak = carried, level
        first = min(first, level) if not rows else first
        rows.append([level, carried, float(np.linalg.norm(x[vertices], axis=1).max()), work, energy_now - start,
                     dissipated, released])
        if len(rows) > patience and peak > 0 and max(row[1] for row in rows[-patience:]) < ratio * peak:
            end = "load_drop"
            reason = f"the load stayed below {ratio:g} of its maximum for {patience} steps"
            break
        if len(rows) == step_limit:
            end = "step_limit"
            reason = f"step_limit = {step_limit} was reached"
            break
        facet, ply, family = np.nonzero(factor <= max(level * (1.0 + max(window, TIE_TOLERANCE)), 0.0))
        kind = mode[facet, ply, family]
        events.append((np.full(len(facet), len(rows) - 1), facet, ply, kind))
        fresh = tooth[facet, ply, family] == 0
        if fresh.any():
            t, i, f = facet[fresh], ply[fresh], family[fresh]
            s = np.moveaxis(fixed[t, i] + level * scaled[t, i], 1, 2)  # (n, points, bottom/top, 3)
            modulus = np.stack([plies.e1, plies.e2, plies.g12], axis=1)[i]
            density = np.stack([_mean_product(s[..., c], s[..., c]).mean(axis=1) for c in range(3)], axis=1) \
                / (2.0 * modulus)
            # with a window a ply may start just below its strength: refer the density to the strength itself
            density *= (np.maximum(factor[t, i, f], 1e-300) / max(level, 1e-300))[:, None] ** 2 if level > 0 else 1.0
            number = kind[fresh]
            tension = np.where(number == 4, s[..., 1].sum(axis=(1, 2)) >= 0, number % 2 == 0)
            g = energy[i]
            across = np.where(tension, g[:, 2], g[:, 3])
            stored = np.where(f == 0, density[:, 0], density[:, 1] + density[:, 2])
            cost = np.where(f == 0, np.where(number == 0, g[:, 0], g[:, 1]),
                            (across * density[:, 1] + g[:, 4] * density[:, 2])
                            / np.maximum(density[:, 1] + density[:, 2], 1e-300))
            last[t, i, f] = tooth_strains(cost / (length[t, i, f] * stored), int(tooth_count))
        tooth[facet, ply, family] += 1
        k = tooth[facet, ply, family]
        relative[facet, ply, family], _, stiffness[facet, ply, family] = _tooth(k, last[facet, ply, family],
                                                                                int(tooth_count))
        at = np.unique(facet)
        by_shell, by_facets = shell.update(at, *plies.section(stiffness[at, :, 0], stiffness[at, :, 1]))
        released, dissipated = released + by_shell(level), dissipated + by_facets(level)
        rows[-1][5:] = dissipated, released
        after = shell.x @ [level, 1.0]
        if loaded:
            work += level * float(shell.load @ (after - x))
        x = after
        force_before = level if loaded else state(level)[2]
    if rows:
        warnings.warn(_EXPERIMENTAL, CrackBandExperimentalWarning, stacklevel=3)
        if tooth_count < RELIABLE_TOOTH_COUNT:
            warnings.warn(f"tooth_count = {tooth_count}: with fewer than {RELIABLE_TOOTH_COUNT} teeth the largest load of a "
                          "coupon with a hole came out too low, against 80 teeth by 42 % (2 teeth), 15 % (5), 10 % (10) and 5.5 % "
                          "(20)", UserWarning, stacklevel=3)
    path = np.array(rows, dtype=float).reshape(-1, 7)
    step, facet, ply, kind = (np.concatenate(v) if events else np.empty(0, dtype=int)
                              for v in (zip(*events) if events else ((),) * 4))
    passed = len(rows) > 0 and rows[-1][1] < peak and end not in ("step_limit", "energy_balance")
    return CrackBandFailure(
        path[:, 0], path[:, 1] / (intact if driven else 1.0), *path[:, 2:].T, step, facet, ply,
        np.array(MODES)[kind.astype(int)], 1.0 - stiffness[..., 0], 1.0 - stiffness[..., 1], first,
        at_peak if passed else None, end, reason, lowered, size,
        intact if driven else None, factor_used), at_vertices
