# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Failure of composite laminates: ply stresses, failure criteria, reserve factors and ply discount.

Import this submodule explicitly. The plies are galerkin.laminated_plate's IsotropicPly and OrthotropicPly,
listed from the bottom (z = -h/2) to the top. The section's resultants fix its reference strain and curvature,

    [A, -B; B, -D] (eps0, kappa) = (N + N_T, M + M_T),

and the stress at height z in a ply is Qbar (eps0 - z kappa - alpha dT(z)), turned into the ply's own axes:
[s11, s22, s12] with 1 along the fibres. dT(z) = temperature_change + temperature_gradient z is measured from
the stress-free (cure) temperature, so temperature_change is negative after cooling. Stresses are given at
the bottom, the middle and the top of every ply; within a ply they are linear in z.

``laminate_ply_stresses`` takes the resultants of one or many sections; ``recover_ply_stresses`` takes them
from a LaminatedPlateResult or ShellResult (one section per triangle, at its centroid). The transverse shear
stresses are not recovered.

``ply_failure`` gives the failure index, the mode and the reserve factor by one of five criteria, and
``progressive_failure`` follows one section from first-ply to last-ply failure by discounting failed plies.
The strengths are always the caller's input. docs/packages/galerkin/laminate_failure.md holds the contract.

SI units, keyword-only registry names. JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

import warnings
from collections.abc import Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from .core.checks import contains_live
from . import _laminate_common
from ._public import ResultSurface, refuse_text
from .laminated_plate import IsotropicPly, LaminatedPlateResult, OrthotropicPly
from .shell import FacetLaminates, ShellResult
from ._wording import told_apart

__all__ = ["CRITERIA", "PlyStrength", "PlyStresses", "laminate_ply_stresses", "recover_ply_stresses", "PlyFailure",
           "ply_failure", "DiscountStep", "ProgressiveFailure", "progressive_failure", "ShellDiscountStep",
           "ProgressiveShellFailure", "solve_progressive_shell"]

_STRENGTHS = ("longitudinal_tensile_strength", "longitudinal_compressive_strength", "transverse_tensile_strength",
              "transverse_compressive_strength", "in_plane_shear_strength")


def _plain(name, value):
    refuse_text(name, value)
    if contains_live(value) or (isinstance(value, (list, tuple)) and any(contains_live(v) for v in value)):
        raise TypeError(f"{name}: laminate failure takes NumPy or Python numbers (no JAX or PyTorch values)")


def _positive_scalar(name, value):
    v = np.asarray(value, dtype=float)
    if v.shape != () or not np.isfinite(v) or v <= 0:
        raise ValueError(f"{name} must be a finite number above zero")
    return float(v)


@dataclass(frozen=True, kw_only=True)
class PlyStrength:
    """The strengths of a unidirectional ply (Pa), all given as positive magnitudes.

    ``transverse_shear_strength`` is needed by Hashin's criterion only. ``tsai_wu_interaction`` is the
    dimensionless F12 / sqrt(F11 F22), between -1 and 1. ``shear_inclination_tension`` and
    ``shear_inclination_compression`` are Puck's slopes of the (s22, s12) fracture curve at s22 = 0 on the
    tensile and the compressive side. A criterion that needs a value left out refuses; none is assumed.
    """
    longitudinal_tensile_strength: float
    longitudinal_compressive_strength: float
    transverse_tensile_strength: float
    transverse_compressive_strength: float
    in_plane_shear_strength: float
    transverse_shear_strength: float | None = None
    tsai_wu_interaction: float = -0.5
    shear_inclination_tension: float | None = None
    shear_inclination_compression: float | None = None

    def __post_init__(self):
        optional = ("transverse_shear_strength", "shear_inclination_tension", "shear_inclination_compression")
        for name in (*_STRENGTHS, "tsai_wu_interaction", *optional):
            _plain(name, getattr(self, name))
        for name in _STRENGTHS:
            _positive_scalar(name, getattr(self, name))
        for name in optional:
            if getattr(self, name) is not None:
                _positive_scalar(name, getattr(self, name))
        if (self.shear_inclination_tension is None) != (self.shear_inclination_compression is None):
            raise ValueError("give both shear_inclination_tension and shear_inclination_compression, or neither")
        f = np.asarray(self.tsai_wu_interaction, dtype=float)
        if f.shape != () or not np.abs(f) < 1.0:
            raise ValueError("tsai_wu_interaction must lie in (-1, 1): the failure surface is open otherwise")
        p = self.shear_inclination_tension
        if p is not None and not p * self.transverse_tensile_strength < self.in_plane_shear_strength:
            raise ValueError("shear_inclination_tension * transverse_tensile_strength must stay below "
                             "in_plane_shear_strength")


@dataclass(frozen=True)
class PlyStresses(ResultSurface):
    """Ply stresses (Pa) in ply axes, [s11, s22, s12].

    ``mechanical_stress`` is the part caused by the resultants and ``thermal_stress`` the part caused by the
    temperature change at zero resultants, both (..., plies, 3, 3): the last axis is the component and the one
    before it the height in the ply (bottom, middle, top). ``stress`` is their sum. ``position`` (plies, 3) is
    z (m) from the middle surface; ``layers`` are the plies.
    """
    UNITS = MappingProxyType({"stress": "Pa", "mechanical_stress": "Pa", "thermal_stress": "Pa", "position": "m"})
    BASIS = "3d"

    stress: np.ndarray
    mechanical_stress: np.ndarray
    thermal_stress: np.ndarray
    position: np.ndarray
    layers: tuple = ()


def _layers(layers):
    if isinstance(layers, (str, bytes)) or not isinstance(layers, Sequence) or len(layers) == 0:
        raise ValueError("layers must be a non-empty sequence of IsotropicPly or OrthotropicPly")
    for ply in layers:
        if not isinstance(ply, (IsotropicPly, OrthotropicPly)):
            raise ValueError("layers must hold galerkin.laminated_plate.IsotropicPly or OrthotropicPly")
    return tuple(layers)


def _resultant(name, value):
    if value is None:
        return np.zeros(3)
    _plain(name, value)
    v = np.asarray(value, dtype=float)
    if v.ndim < 1 or v.shape[-1] != 3 or not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be finite with a last axis of length 3 [xx, yy, xy]")
    return v


def _temperature(name, value):
    if value is None:
        return np.zeros(())
    _plain(name, value)
    if callable(value):
        raise ValueError(f"{name}: give a number or one value per section (a callable has no points here); "
                         "for a solver result, evaluate it at the triangle centroids")
    v = np.asarray(value, dtype=float)
    if not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be finite")
    return v


def _ply_axes(ply):
    """(3, 3) map of plate-axis stress [xx, yy, xy] to ply axes [11, 22, 12]."""
    theta = _laminate_common.constants(ply)[-1]
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c * c, s * s, 2 * c * s], [s * s, c * c, -2 * c * s], [-c * s, c * s, c * c - s * s]])


def _reference(layers, n, m, dt, dg):
    """Strain (engineering shear) and curvature of the reference surface under N, M and the temperatures."""
    a, b, d, _, h, (n0, m0, ng, mg) = _laminate_common.section(layers, 1.0)
    dt, dg = dt[..., None], dg[..., None]
    # unknowns eps0 and h kappa, rows N and M / h: every block of the matrix is then of the size of A
    inverse = np.linalg.inv(np.block([[a, -b / h], [b / h, -d / h ** 2]]))
    x = np.concatenate([n + dt * n0 + dg * ng, (m + dt * m0 + dg * mg) / h], axis=-1) @ inverse.T
    return x[..., :3], x[..., 3:] / h


def _stresses(layers, n, m, dt, dg):
    try:
        shape = np.broadcast_shapes(n.shape[:-1], m.shape[:-1], dt.shape, dg.shape)
    except ValueError:
        raise ValueError("the resultants and temperatures must have matching section shapes") from None
    n, m = np.broadcast_to(n, (*shape, 3)), np.broadcast_to(m, (*shape, 3))
    dt, dg = np.broadcast_to(dt, shape), np.broadcast_to(dg, shape)
    return _points(layers, _reference(layers, n, m, np.zeros(()), np.zeros(())),
                   _reference(layers, np.zeros(3), np.zeros(3), dt, dg), dt, dg)


def _points(layers, mech, ther, dt, dg):
    """Ply stresses from the (strain, curvature) of the mechanical and the thermal part and the temperatures."""
    shape, dt, dg = dt.shape, dt[..., None], dg[..., None]
    h = float(sum(float(p.thickness) for p in layers))
    edges = -0.5 * h + np.concatenate([[0.0], np.cumsum([float(p.thickness) for p in layers])])
    position = np.stack([edges[:-1], 0.5 * (edges[:-1] + edges[1:]), edges[1:]], axis=1)
    mechanical, thermal = (np.empty((*shape, len(layers), 3, 3)) for _ in range(2))
    for i, ply in enumerate(layers):
        qb, _, alpha = _laminate_common.ply_matrices(ply)
        to_ply = (_ply_axes(ply) @ qb).T
        for j, z in enumerate(position[i]):
            mechanical[..., i, j, :] = (mech[0] - z * mech[1]) @ to_ply
            thermal[..., i, j, :] = (ther[0] - z * ther[1] - (dt + dg * z) * alpha) @ to_ply
    return PlyStresses(mechanical + thermal, mechanical, thermal, position, tuple(layers))


def laminate_ply_stresses(layers, *, membrane_force_per_width=None, moment_per_width=None, temperature_change=None,
                          temperature_gradient=None) -> PlyStresses:
    """Ply stresses of a section under membrane_force_per_width [N_xx, N_yy, N_xy] (N/m), moment_per_width
    [M_xx, M_yy, M_xy] (N m/m, the integral of z sigma), temperature_change (K) and temperature_gradient (K/m).

    Leading axes of the resultants, and the shapes of the temperatures, are sections and broadcast together."""
    layers = _layers(layers)
    _warn_expansion(layers, (temperature_change, temperature_gradient), 3)
    return _stresses(layers, _resultant("membrane_force_per_width", membrane_force_per_width),
                     _resultant("moment_per_width", moment_per_width),
                     _temperature("temperature_change", temperature_change),
                     _temperature("temperature_gradient", temperature_gradient))


def recover_ply_stresses(result, layers, *, material_axis=None, temperature_change=None,
                         temperature_gradient=None) -> PlyStresses:
    """Ply stresses at the centroid of every triangle of a LaminatedPlateResult or ShellResult.

    ``layers``, the temperatures and, for a shell, ``material_axis`` must be the ones given to the solver. They
    are checked: with them the result's strain and curvature must reproduce its resultants, or ValueError. A
    temperature is a number or one value per triangle; evaluate a callable at the centroids first."""
    layers = _layers(layers)
    if contains_live(material_axis):
        raise TypeError("material_axis: laminate failure takes NumPy or Python numbers (no JAX or PyTorch values)")
    dt = _temperature("temperature_change", temperature_change)
    dg = _temperature("temperature_gradient", temperature_gradient)
    if not isinstance(result, (LaminatedPlateResult, ShellResult)):
        raise ValueError("result must be a galerkin LaminatedPlateResult or ShellResult")
    n, m, e, k = (result.membrane_force_per_width, result.moment_per_width, result.strain, result.curvature)
    if e is None or k is None:
        raise ValueError("the result holds no strain and curvature: solve it again with this version")
    e, k = e * [1.0, 1.0, 2.0], k * [1.0, 1.0, 2.0]                       # engineering shear
    for name, v in (("temperature_change", dt), ("temperature_gradient", dg)):
        if v.shape not in ((), (len(n),)):
            raise ValueError(f"{name} must be a number or one value per triangle ({len(n)})")
    if isinstance(result, ShellResult):
        if material_axis is None:
            raise ValueError("a ShellResult needs the material_axis given to solve_laminated_shell")
        c, s = _laminate_common.material_rotation(result.frame, material_axis)
        cc, ss, cs = c * c, s * s, c * s
        turn = np.stack([np.stack([cc, ss, 2 * cs], 1), np.stack([ss, cc, -2 * cs], 1),
                         np.stack([-cs, cs, cc - ss], 1)], axis=1)
        turn_strain = turn * np.array([[1.0, 1.0, 0.5], [1.0, 1.0, 0.5], [2.0, 2.0, 1.0]])
        n, m = np.einsum("tab,tb->ta", turn, n), np.einsum("tab,tb->ta", turn, m)
        e, k = np.einsum("tab,tb->ta", turn_strain, e), np.einsum("tab,tb->ta", turn_strain, k)
    elif material_axis is not None:
        raise ValueError("material_axis belongs to shells; a plate's ply rotations are measured from x")
    _same_section(layers, n, m, e, k, dt, dg)
    _warn_expansion(layers, (dt, dg), 3)
    return _stresses(layers, n, m, dt, dg)


def _same_section(layers, n, m, e, k, dt, dg):
    """ValueError unless N = A e - B k - N_T and M = B e - D k - M_T hold with the given plies and temperatures."""
    a, b, d, _, h, (n0, m0, ng, mg) = _laminate_common.section(layers, 1.0)
    dt, dg = np.broadcast_to(dt, len(n))[:, None], np.broadcast_to(dg, len(n))[:, None]
    parts_n = (e @ a.T, -k @ b.T, -dt * n0, -dg * ng, -n)
    parts_m = (e @ b.T, -k @ d.T, -dt * m0, -dg * mg, -m)
    # one scale for the whole result: a force per width of the size of any part (moments over h)
    scale = max(max(np.max(np.abs(p)) for p in parts_n), max(np.max(np.abs(p)) for p in parts_m) / h)
    miss = max(np.max(np.abs(sum(parts_n))), np.max(np.abs(sum(parts_m))) / h)
    if miss > 1e-8 * scale:
        raise ValueError("layers, temperatures or material_axis are not the ones the result was solved with: they do "
                         f"not reproduce its resultants from its strain and curvature (relative {miss / scale:.1e})")


#: the failure criteria of ``ply_failure`` and ``progressive_failure``
CRITERIA = ("maximum_stress", "tsai_hill", "tsai_wu", "hashin", "puck")
#: relative width within which reserve factors count as equal, so that symmetric plies fail together
TIE_TOLERANCE = 1e-9
_PUCK_NOTE = ("the weakening of the inter-fibre strength by high fibre stress is left out: unconservative where "
              "|s11| approaches the longitudinal strength")
_HASHIN_NOTE = ("fibre tension holds the full shear term as soon as s11 is tensile, so |s12| is capped at the in-plane "
                "shear strength there and the index jumps at s11 = 0")
_LABEL_NOTE = "the mode is a label, the largest of |s11|/X, |s22|/Y and |s12|/S; the criterion itself names none"
_FIBER = ("fiber_tension", "fiber_compression")
_MODES = {
    "maximum_stress": (*_FIBER, "matrix_tension", "matrix_compression", "shear"),
    "tsai_hill": (*_FIBER, "matrix_tension", "matrix_compression", "shear"),
    "tsai_wu": (*_FIBER, "matrix_tension", "matrix_compression", "shear"),
    "hashin": (*_FIBER, "matrix_tension", "matrix_compression"),
    "puck": (*_FIBER, "matrix_a", "matrix_b", "matrix_c"),
}


def _bilinear(q, s, r):
    """s.Q r for a symmetric Q given as (q11, q22, q66, q12)."""
    return (q[0] * s[..., 0] * r[..., 0] + q[1] * s[..., 1] * r[..., 1] + q[2] * s[..., 2] * r[..., 2]
            + q[3] * (s[..., 0] * r[..., 1] + s[..., 1] * r[..., 0]))


def _linear(p, s):
    return p[0] * s[..., 0] + p[1] * s[..., 1]


def _puck_constants(k):
    s, yc, p = float(k.in_plane_shear_strength), float(k.transverse_compressive_strength), \
        float(k.shear_inclination_compression)
    rn = s / (2.0 * p) * np.expm1(0.5 * np.log1p(2.0 * p * yc / s))      # sqrt(1 + x) - 1 without cancellation
    pn = p * rn / s
    return rn, pn, s * np.sqrt(1.0 + 2.0 * pn)


def _checked(criterion, strength):
    if criterion not in CRITERIA:
        raise ValueError(f"criterion must be one of {CRITERIA}")
    if criterion == "hashin" and strength.transverse_shear_strength is None:
        raise ValueError("Hashin's criterion needs transverse_shear_strength")
    if criterion == "puck" and strength.shear_inclination_tension is None:
        raise ValueError("Puck's criterion needs shear_inclination_tension and shear_inclination_compression")


def _surfaces(criterion, k):
    """The mode surfaces of a criterion: (mode index or None, index(s), [(Q, p, c), ...]).

    index(s) is -inf where the mode does not apply. The mode reaches its limit only where one of the forms
    s.Q s + p.s = c holds; a root of a form is accepted by index(root) = 1, which restores the mode's region
    and the signs lost by squaring."""
    xt, xc = float(k.longitudinal_tensile_strength), float(k.longitudinal_compressive_strength)
    yt, yc = float(k.transverse_tensile_strength), float(k.transverse_compressive_strength)
    sl = float(k.in_plane_shear_strength)
    off = -np.inf

    def ratio(i, x, sign):
        p = (sign / x, 0.0) if i == 0 else (0.0, sign / x)
        return (lambda s: np.where(sign * s[..., i] > 0, sign * s[..., i] / x, 0.0)), [((0, 0, 0, 0), p, 1.0)]

    fiber = [(0, *ratio(0, xt, 1.0)), (1, *ratio(0, xc, -1.0))]
    if criterion == "maximum_stress":
        return fiber + [(2, *ratio(1, yt, 1.0)), (3, *ratio(1, yc, -1.0)),
                        (4, lambda s: np.abs(s[..., 2]) / sl, [((0, 0, sl ** -2, 0), (0, 0), 1.0)])]
    if criterion == "tsai_hill":
        def hill(s):
            x, y = np.where(s[..., 0] >= 0, xt, xc), np.where(s[..., 1] >= 0, yt, yc)
            return (s[..., 0] / x) ** 2 - s[..., 0] / x * (s[..., 1] / x) + (s[..., 1] / y) ** 2 + (s[..., 2] / sl) ** 2
        return [(None, hill, [((x ** -2, y ** -2, sl ** -2, -0.5 * x ** -2), (0, 0), 1.0)
                              for x in (xt, xc) for y in (yt, yc)])]
    if criterion == "tsai_wu":
        f11, f22 = 1.0 / (xt * xc), 1.0 / (yt * yc)
        q = (f11, f22, sl ** -2, float(k.tsai_wu_interaction) * np.sqrt(f11 * f22))
        p = (1.0 / xt - 1.0 / xc, 1.0 / yt - 1.0 / yc)
        return [(None, lambda s: _bilinear(q, s, s) + _linear(p, s), [(q, p, 1.0)])]
    if criterion == "hashin":
        st = float(k.transverse_shear_strength)
        ft, fc = (xt ** -2, 0, sl ** -2, 0), (xc ** -2, 0, 0, 0)
        mt, mc = (0, yt ** -2, sl ** -2, 0), (0, 0.25 * st ** -2, sl ** -2, 0)
        pc = (0.0, ((0.5 * yc / st) ** 2 - 1.0) / yc)
        return [(0, lambda s: np.where(s[..., 0] >= 0, _bilinear(ft, s, s), off), [(ft, (0, 0), 1.0)]),
                (1, lambda s: np.where(s[..., 0] < 0, _bilinear(fc, s, s), off), [(fc, (0, 0), 1.0)]),
                (2, lambda s: np.where(s[..., 1] >= 0, _bilinear(mt, s, s), off), [(mt, (0, 0), 1.0)]),
                (3, lambda s: np.where(s[..., 1] < 0, _bilinear(mc, s, s) + _linear(pc, s), off), [(mc, pc, 1.0)])]
    pt, pc = float(k.shear_inclination_tension), float(k.shear_inclination_compression)
    rn, pn, tc = _puck_constants(k)
    g = (1.0 - pt * yt / sl) / yt

    def in_c(s):
        return (s[..., 1] < 0) & (np.abs(s[..., 1]) * tc > rn * np.abs(s[..., 2]))

    def mode_a(s):
        return np.where(s[..., 1] >= 0, np.hypot(s[..., 2] / sl, g * s[..., 1]) + pt * s[..., 1] / sl, off)

    def mode_b(s):
        # sqrt(t^2 + (p s2)^2) + p s2 for s2 < 0, written without cancellation
        t, n = s[..., 2], pc * s[..., 1]
        den = np.hypot(t, n) - n
        value = np.divide(t * t, den, out=np.zeros_like(den), where=den > 0) / sl
        return np.where((s[..., 1] < 0) & ~in_c(s), value, off)

    def mode_c(s):
        n = np.where(s[..., 1] < 0, -s[..., 1], 1.0)
        value = ((s[..., 2] / (2.0 * (1.0 + pn) * sl)) ** 2 + (n / yc) ** 2) * yc / n
        return np.where(in_c(s), value, off)

    return fiber + [
        (2, mode_a, [((0, g * g - (pt / sl) ** 2, sl ** -2, 0), (0, 2.0 * pt / sl), 1.0)]),
        (3, mode_b, [((0, 0, sl ** -2, 0), (0, 2.0 * pc / sl), 1.0)]),
        (4, mode_c, [((0, yc ** -2, (2.0 * (1.0 + pn) * sl) ** -2, 0), (0, 1.0 / yc), 0.0)])]


def _smallest_root(index, forms, fixed, scaled, jump=False):
    """The smallest R > 0 with index(fixed + R scaled) = 1, inf without one, 0 where the fixed part has failed.

    ``jump``: the index starts at a finite value where s11 turns tensile (Hashin's fibre tension holds the full
    shear term from s11 = 0 on), so it can pass 1 there without taking the value 1."""
    best = np.full(fixed.shape[:-1], np.inf)
    with np.errstate(all="ignore"):
        for q, p, c in forms:
            a2 = _bilinear(q, scaled, scaled)
            a1 = 2.0 * _bilinear(q, fixed, scaled) + _linear(p, scaled)
            a0 = _bilinear(q, fixed, fixed) + _linear(p, fixed) - c
            t = -0.5 * (a1 + np.where(a1 >= 0, 1.0, -1.0) * np.sqrt(np.maximum(a1 * a1 - 4.0 * a2 * a0, 0.0)))
            for root in (t / a2, a0 / t):
                ok = np.isfinite(root) & (root > 0)
                r = np.where(ok, root, 1.0)
                value = index(fixed + r[..., None] * scaled)
                best = np.where(ok & (np.abs(value - 1.0) < 1e-7) & (r < best), r, best)
        if jump:
            root = -fixed[..., 0] / scaled[..., 0]
            ok = (fixed[..., 0] < 0) & (scaled[..., 0] > 0) & np.isfinite(root)
            at = fixed + np.where(ok, root, 1.0)[..., None] * scaled
            at[..., 0] = 0.0
            best = np.where(ok & (index(at) >= 1.0) & (root < best), root, best)
        return np.where(index(fixed) >= 1.0, 0.0, best)


def _label(k, s):
    """Mode index of the largest stress-to-strength ratio (modes 0-4 of maximum stress)."""
    one, two = s[..., 0], s[..., 1]
    ratios = np.stack([one / k.longitudinal_tensile_strength, -one / k.longitudinal_compressive_strength,
                       two / k.transverse_tensile_strength, -two / k.transverse_compressive_strength,
                       np.abs(s[..., 2]) / k.in_plane_shear_strength], axis=-1)
    return np.argmax(ratios, axis=-1)


def _evaluate(criterion, k, fixed, scaled, families=(True, True)):
    """(index at R = 1, R, mode index) of stresses (..., 3); ``families`` = (matrix, fibre) still to check.

    The mode is the one reached at R, or the most exposed one at R = 1 where R is inf."""
    surfaces = _surfaces(criterion, k)
    if surfaces[0][0] is None and not families[0]:
        surfaces = _surfaces("maximum_stress", k)                 # a labelled matrix failure leaves the fibre check
    surfaces = [v for v in surfaces if v[0] is None or families[1 if v[0] < 2 else 0]]
    total = fixed + scaled
    indices = np.stack([f(total) for _, f, _ in surfaces])
    roots = np.stack([_smallest_root(f, forms, fixed, scaled, criterion == "hashin" and number == 0)
                      for number, f, forms in surfaces])
    r = roots.min(axis=0)
    index = indices.max(axis=0)
    if surfaces[0][0] is None:
        at = fixed + np.where(np.isfinite(r), r, 1.0)[..., None] * scaled
        return index, r, _label(k, at)
    number = np.array([v[0] for v in surfaces])
    mode = np.where(np.isfinite(r), number[roots.argmin(axis=0)], number[indices.argmax(axis=0)])
    if criterion == "hashin" and families[0]:
        at = fixed + np.where(np.isfinite(r), r, 1.0)[..., None] * scaled
        mode = np.where((mode >= 2) | (mode == 0) & _sheared(k, at), _matrix_mode(at), mode)
    return index, r, mode


def _sheared(k, s):
    """Whether the shear term of Hashin's fibre tension is the larger one: then the matrix fails, not the fibres."""
    return np.abs(s[..., 0]) / float(k.longitudinal_tensile_strength) < np.abs(s[..., 2]) / float(
        k.in_plane_shear_strength)


def _matrix_mode(s):
    """2 (tension) or 3 (compression) by the sign of s22; a rounding error beside the shear stress counts as zero."""
    return np.where(s[..., 1] >= -1e-9 * np.abs(s[..., 2]), 2, 3)


@dataclass(frozen=True)
class PlyFailure(ResultSurface):
    """Failure of plies at the points of a PlyStresses, arrays (..., plies, 3) (bottom, middle, top).

    ``failure_index`` is the criterion's value at the given loads, 1 at failure. Its degree in the stress differs
    between criteria (1 for maximum stress and Puck, 2 for Tsai-Hill and most of Hashin, mixed for Tsai-Wu), so it
    is not a margin; Hashin's matrix compression value can be slightly negative.
    ``mechanical_reserve_factor`` R is the margin: the resultants times R, **with the thermal stress held
    fixed**, reach the criterion first. In a structure whose supports restrain thermal expansion the resultants
    contain the reactions to the temperature, and R multiplies those too, which can be unsafe: solve the loads and
    the temperature apart and combine their stresses (see the documentation), or use ``solve_progressive_shell``. It is inf where no multiple does, and 0 where the thermal stress alone
    has failed. ``mode`` is the mode reached at R (the most exposed one where R is inf) and ``fracture_angle``
    (rad) Puck's mode C angle at R, zero in the other Puck modes and NaN for the other criteria. ``notes`` says
    what the chosen criterion leaves out.
    """
    UNITS = MappingProxyType({"failure_index": "1", "mechanical_reserve_factor": "1", "fracture_angle": "rad"})
    BASIS = "3d"

    failure_index: np.ndarray
    mechanical_reserve_factor: np.ndarray
    mode: np.ndarray
    fracture_angle: np.ndarray
    criterion: str

    @property
    def scaled_load(self) -> str:
        """What ``mechanical_reserve_factor`` multiplies."""
        return "the section resultants (mechanical); thermal stresses are held fixed"

    @property
    def notes(self) -> tuple:
        return {"puck": (_PUCK_NOTE,), "tsai_hill": (_LABEL_NOTE,), "tsai_wu": (_LABEL_NOTE,),
                "hashin": (_HASHIN_NOTE,)}.get(self.criterion, ())


def _strengths(strengths, count):
    if isinstance(strengths, PlyStrength):
        return (strengths,) * count
    if isinstance(strengths, (str, bytes)) or not isinstance(strengths, Sequence) or len(strengths) != count \
            or not all(isinstance(k, PlyStrength) for k in strengths):
        raise ValueError(f"strengths must be one PlyStrength or a sequence of one per ply ({count})")
    return tuple(strengths)


#: a strength below this fraction of its modulus is taken for a unit mistake (real plies: 1e-3 to 1e-1)
_LOW_STRENGTH = 1e-4


def _warn_units(layers, strengths, stacklevel):
    """UserWarning (at the caller) when a strength is implausibly small or large beside the ply's modulus, as when it was
    typed in MPa, or in GPa for MPa."""
    for i, (ply, k) in enumerate(zip(layers, strengths)):
        e1, e2, _, g12, *_ = _laminate_common.constants(ply)
        for name, modulus in zip(_STRENGTHS, (e1, e1, e2, e2, g12)):
            value = float(getattr(k, name))
            if value < _LOW_STRENGTH * modulus:
                warnings.warn(f"{name} = {value:g} Pa of ply {i} is below 1e-4 of its modulus ({modulus:g} Pa); "
                              "strengths are in Pa, so check that it was not given in MPa", UserWarning, stacklevel=stacklevel)
                return
            if value > modulus:
                told = told_apart(value, modulus)
                warnings.warn(f"{name} = {told[0]} Pa of ply {i} is above its modulus ({told[1]} Pa), a strain of more "
                              "than 100 % at failure; check its unit", UserWarning, stacklevel=stacklevel)
                return


def _warn_expansion(layers, temperatures, stacklevel):
    """Warn when a temperature is given and a ply has no expansion coefficient, so that it would count as zero."""
    if not any(callable(v) or np.any(np.asarray(v, dtype=float)) for v in temperatures if v is not None):
        return
    bare = [i for i, ply in enumerate(layers) if ply.linear_expansion_coefficient is None]
    if bare:
        warnings.warn(f"ply {', '.join(map(str, bare))} has no linear_expansion_coefficient, so the temperature strains "
                      "it as if the coefficient were zero", UserWarning, stacklevel=stacklevel)


def ply_failure(stresses, strengths, *, criterion) -> PlyFailure:
    """Failure index, mechanical reserve factor and mode of every point of ``stresses`` (a PlyStresses).

    ``strengths``: one PlyStrength for all plies or one per ply, bottom to top. ``criterion``: see CRITERIA."""
    if not isinstance(stresses, PlyStresses):
        raise ValueError("stresses must be a PlyStresses (laminate_ply_stresses or recover_ply_stresses)")
    count = len(stresses.position)
    strengths = _strengths(strengths, count)
    _warn_units(stresses.layers, strengths, 3)
    shape = stresses.stress.shape[:-1]
    index, factor, angle = np.empty(shape), np.empty(shape), np.full(shape, np.nan)
    mode = np.empty(shape, dtype="<U18")
    for i, k in enumerate(strengths):
        _checked(criterion, k)
        fixed, scaled = stresses.thermal_stress[..., i, :, :], stresses.mechanical_stress[..., i, :, :]
        index[..., i, :], factor[..., i, :], number = _evaluate(criterion, k, fixed, scaled)
        mode[..., i, :] = np.array(_MODES[criterion])[number]
        if criterion == "puck":
            r = factor[..., i, :]
            two = (fixed + np.where(np.isfinite(r), r, 0.0)[..., None] * scaled)[..., 1]
            with np.errstate(all="ignore"):
                cos2 = _puck_constants(k)[0] / -two
            angle[..., i, :] = np.where(np.isfinite(r) & (number == 4), np.arccos(np.sqrt(np.clip(cos2, 0, 1))), 0.0)
    return PlyFailure(index, factor, mode, angle, criterion)


#: stiffness left to failed families in the collapse test, and the compliance ratio that counts as collapse
_COLLAPSE_STIFFNESS, _COLLAPSE_RATIO = 1e-6, 1e3


@dataclass(frozen=True)
class DiscountStep(ResultSurface):
    """One step of the discount path: at ``load_factor`` (the resultants times it) the ``failures``, tuples
    (ply number from the bottom, mode), occur together. ``mechanical_reserve_factor`` is the load factor at which
    the section, as it then was, reaches them: below ``load_factor`` it is a further failure at the same load.
    ``strain`` [xx, yy, xy] (tensor) and ``curvature`` (1/m) of the reference surface belong to
    ``load_factor`` just before the step's discount."""
    UNITS = MappingProxyType({"load_factor": "1", "mechanical_reserve_factor": "1", "strain": "1", "curvature": "1/m"})
    BASIS = "3d"

    load_factor: float
    mechanical_reserve_factor: float
    failures: tuple
    strain: np.ndarray
    curvature: np.ndarray


@dataclass(frozen=True)
class ProgressiveFailure(ResultSurface):
    """The discount path of one section: ``steps`` (DiscountStep), ``first_ply_load_factor``,
    ``ultimate_load_factor`` (both multiply the resultants; the thermal part is held; 0 when the temperature alone
    fails a ply) and ``end``: "all_plies"
    (every ply has ended), "collapse" (the unfailed stiffness can no longer carry the load) or "no_failure" (no
    remaining mode can fail)."""
    UNITS = MappingProxyType({"first_ply_load_factor": "1", "ultimate_load_factor": "1"})
    BASIS = "3d"

    steps: tuple
    first_ply_load_factor: float
    ultimate_load_factor: float
    end: str


def _discounted(ply, matrix, fiber):
    """The ply with E2, nu12 and the shear moduli times ``matrix`` and then every modulus times ``fiber``."""
    e1, e2, nu, g12, g13, g23, a1, a2, theta = _laminate_common.constants(ply)
    mf = matrix * fiber
    return OrthotropicPly(thickness=ply.thickness, youngs_modulus=(e1 * fiber, e2 * mf), poisson_ratio=nu * matrix,
                          shear_modulus=(g12 * mf, g13 * mf, g23 * mf), linear_expansion_coefficient=(a1, a2),
                          rotation=theta)


def _retention(name, value):
    if value is None:
        raise ValueError(f"{name} is required, because no value fits every material. Common choices: close to 0 "
                         "(full discount: A. K. Kaw, Mechanics of Composite Materials, ch. 5); matrix 0.30 with "
                         "fibre 1.0 or 0.90 (M. E. Tuttle, University of Washington ME 450 notes, ch. 7)")
    _plain(name, value)
    v = np.asarray(value, dtype=float)
    if v.shape != () or not 0.0 < v <= 1.0:
        raise ValueError(f"{name} must lie in (0, 1]")
    return float(v)


def _compliance(layers, load):
    """load . compliance . load of a section, load = (N, M)."""
    a, b, d, _, h, _ = _laminate_common.section(layers, 1.0)
    v = np.concatenate([load[:3], load[3:] / h])
    x = np.linalg.solve(np.block([[a, -b / h], [b / h, -d / h ** 2]]), v)
    return float(v[:3] @ x[:3] - v[3:] @ x[3:])


def _rules(layers, strengths, criterion, matrix_stiffness_retention, fiber_stiffness_retention, discount):
    """The checked plies, strengths and (matrix, fibre) retentions of a discount path."""
    layers = _layers(layers)
    strengths = _strengths(strengths, len(layers))
    for k in strengths:
        _checked(criterion, k)
    _warn_units(layers, strengths, 4)
    if discount not in ("mode", "ply"):
        raise ValueError('discount must be "mode" or "ply"')
    fiber = _retention("fiber_stiffness_retention", fiber_stiffness_retention)
    if discount == "ply" and matrix_stiffness_retention is not None:
        raise ValueError('matrix_stiffness_retention has no effect with discount="ply"; leave it out')
    matrix = 1.0 if discount == "ply" else _retention("matrix_stiffness_retention", matrix_stiffness_retention)
    return layers, strengths, matrix, fiber


def _reduced(layers, matrix_failed, ended, matrix, fiber):
    return tuple(_discounted(p, matrix if a else 1.0, fiber if b else 1.0) if a or b else p
                 for p, a, b in zip(layers, matrix_failed, ended))


def _hashin_families(k, fixed, scaled, family, matrix_failed, r, mode):
    """Hashin's reserve factor and mode of a ply's matrix (0) or fibre (1) family for the discount decision.

    Fibre tension holds the full (s12/S)^2 from s11 = 0 on, so a ply in shear would lose its fibres, or not, by the
    sign of a rounding error in s11. Where shear is the larger term it is the matrix that fails there; the fibres
    then break at |s11| = X. The shear strength is the matrix's, so once that has failed it no longer counts."""
    fibers = _evaluate("maximum_stress", k, fixed, scaled, (False, True))[1:]
    if matrix_failed:
        return fibers
    tension = _surfaces("hashin", k)[0]
    root = _smallest_root(tension[1], tension[2], fixed, scaled, True)
    at = fixed + np.where(np.isfinite(root), root, 0.0)[..., None] * scaled
    sheared = np.isfinite(root) & _sheared(k, at)
    if family == 1:
        return np.where(sheared, fibers[0], r), np.where(sheared, fibers[1], mode)
    sooner = sheared & (root < r)
    return np.where(sooner, root, r), np.where(sooner, _matrix_mode(at), mode)


def _open_families(criterion, strengths, s, matrix_failed, ended):
    """Reserve factor and mode index (..., plies, 2) of each ply's matrix and fibre family, inf where it has failed.

    ``matrix_failed`` and ``ended`` (plies,) hold for all the sections of ``s``."""
    shape = (*s.stress.shape[:-3], len(strengths), 2)
    factor, number = np.full(shape, np.inf), np.zeros(shape, dtype=int)
    for i, k in enumerate(strengths):
        named = _surfaces(criterion, k)[0][0] is not None
        for family in range(2):
            if ended[i] or (family == 0 and matrix_failed[i]):
                continue
            if not named and family == 1 and not matrix_failed[i]:
                continue                                           # one surface: family 0 stands for both
            check = (family == 0, family == 1) if named or matrix_failed[i] else (True, True)
            fixed, scaled = s.thermal_stress[..., i, :, :], s.mechanical_stress[..., i, :, :]
            _, r, mode = _evaluate(criterion, k, fixed, scaled, check)
            if criterion == "hashin":
                r, mode = _hashin_families(k, fixed, scaled, family, bool(matrix_failed[i]), r, mode)
            j = np.argmin(r, axis=-1)[..., None]
            factor[..., i, family] = np.take_along_axis(r, j, -1)[..., 0]
            number[..., i, family] = np.take_along_axis(mode, j, -1)[..., 0]
    return factor, number


def progressive_failure(layers, strengths, *, criterion, matrix_stiffness_retention=None,
                        fiber_stiffness_retention=None, discount="mode", membrane_force_per_width=None,
                        moment_per_width=None, temperature_change=None, temperature_gradient=None
                        ) -> ProgressiveFailure:
    """First-ply to last-ply failure of one section by ply discount, the resultants growing in proportion.

    A failed matrix multiplies E2, nu12 and the shear moduli of its ply by matrix_stiffness_retention; failed
    fibres multiply all moduli by fiber_stiffness_retention and end the ply. ``discount="ply"`` treats any
    failure as a fibre failure. Both retentions are required. One failed point fails its whole ply. The test for
    collapse does not use them: it gives every failed part 1e-6 of its stiffness and looks for a compliance 1000
    times the intact one.

    The method does not predict the higher transverse strength of thin constrained plies, gradual stiffness
    loss, delamination, non-linear shear or the path after the ultimate load; see the documentation."""
    layers, strengths, matrix, fiber = _rules(layers, strengths, criterion, matrix_stiffness_retention,
                                              fiber_stiffness_retention, discount)
    n, m = _resultant("membrane_force_per_width", membrane_force_per_width), \
        _resultant("moment_per_width", moment_per_width)
    dt, dg = _temperature("temperature_change", temperature_change), \
        _temperature("temperature_gradient", temperature_gradient)
    _warn_expansion(layers, (dt, dg), 3)
    if n.shape != (3,) or m.shape != (3,) or dt.shape or dg.shape:
        raise ValueError("progressive_failure takes one section: resultants of shape (3,) and scalar temperatures")
    load = np.concatenate([n, m])
    if not np.any(load):
        raise ValueError("progressive_failure needs a nonzero membrane_force_per_width or moment_per_width to scale")
    matrix_failed, ended = np.zeros(len(layers), dtype=bool), np.zeros(len(layers), dtype=bool)
    intact = _compliance(layers, load)

    steps, level, end = [], 0.0, "all_plies"
    while not np.all(ended):
        present = _reduced(layers, matrix_failed, ended, matrix, fiber)
        s = _stresses(present, n, m, dt, dg)
        factor, number = _open_families(criterion, strengths, s, matrix_failed, ended)
        lowest = float(factor.min())
        if not np.isfinite(lowest):
            end = "no_failure"
            break
        level = max(level, lowest)
        failures = []
        for i, family in zip(*np.nonzero(factor <= lowest * (1.0 + TIE_TOLERANCE))):
            j = number[i, family]
            failures.append((int(i), _MODES[criterion][j]))
            if j < 2 or discount == "ply":
                ended[i] = True
            else:
                matrix_failed[i] = True
        e, c = _reference(present, level * n, level * m, dt, dg)
        half = np.array([1.0, 1.0, 0.5])
        steps.append(DiscountStep(level, lowest, tuple(failures), e * half, c * half))
        bare = _reduced(layers, matrix_failed, ended, _COLLAPSE_STIFFNESS, _COLLAPSE_STIFFNESS)
        if not np.all(ended) and not _compliance(bare, load) <= _COLLAPSE_RATIO * intact:
            end = "collapse"
            break
    if not steps:
        return ProgressiveFailure((), np.inf, np.inf, end)
    return ProgressiveFailure(tuple(steps), steps[0].load_factor, level, end)


@dataclass(frozen=True)
class ShellDiscountStep(ResultSurface):
    """One step of a shell's discount path: at ``load_factor`` the plies ``failed_ply`` of the triangles
    ``failed_facet`` fail in the modes ``mode`` (equal lengths). ``mechanical_reserve_factor`` is the lowest load
    factor at which the shell, as it then was, reaches a failure. ``maximum_displacement`` (m), ``applied_force``
    and ``reaction_force`` (3,) (N, totals) belong to ``load_factor`` before the step's discount."""
    UNITS = MappingProxyType({"load_factor": "1", "mechanical_reserve_factor": "1", "maximum_displacement": "m",
                              "applied_force": "N", "reaction_force": "N"})
    BASIS = "3d"

    load_factor: float
    mechanical_reserve_factor: float
    failed_facet: np.ndarray
    failed_ply: np.ndarray
    mode: np.ndarray
    maximum_displacement: float
    applied_force: np.ndarray
    reaction_force: np.ndarray


@dataclass(frozen=True)
class ProgressiveShellFailure(ResultSurface):
    """The discount path of a shell: ``steps`` (ShellDiscountStep), the first-ply and ultimate load factors (on the
    loads and prescribed values; temperatures are held), ``end`` ("collapse", "all_plies", "no_failure" or
    "step_limit"; with the last, the ultimate load was not reached) and the flags ``matrix_failed`` and
    ``fiber_failed`` (triangles, plies) at the end."""
    UNITS = MappingProxyType({"first_ply_load_factor": "1", "ultimate_load_factor": "1"})
    BASIS = "3d"

    steps: tuple
    first_ply_load_factor: float
    ultimate_load_factor: float
    end: str
    matrix_failed: np.ndarray
    fiber_failed: np.ndarray


def solve_progressive_shell(mesh, *, layers, strengths, criterion, material_axis, matrix_stiffness_retention=None,
                            fiber_stiffness_retention=None, discount="mode", load_factor_window=0.0, step_limit=1000,
                            shear_correction_factor=5.0 / 6.0, gauge_pressure=None, traction=None, force=None,
                            temperature_change=None, temperature_gradient=None, held=None, prescribed=None,
                            held_vertices=None) -> ProgressiveShellFailure:
    """Failure of a laminated shell by ply discount in each triangle, its loads growing in proportion.

    Loads, supports and temperatures as in galerkin.shell.solve_laminated_shell; the discount as in
    ``progressive_failure``, per triangle and ply, with the stresses at the centroid. Every step solves the shell
    again. ``load_factor_window`` w lets all plies within a fraction w above the step's load factor fail together:
    fewer solves, failures up to w early. Either loads or nonzero prescribed values, not both.

    Ply discount has no length scale: where failure localises, the path depends on the mesh and need not converge.
    See the documentation for what else the method cannot predict."""
    layers, strengths, matrix, fiber = _rules(layers, strengths, criterion, matrix_stiffness_retention,
                                              fiber_stiffness_retention, discount)
    _plain("load_factor_window", load_factor_window)
    window = float(load_factor_window)
    if not 0.0 <= window < 1.0:
        raise ValueError("load_factor_window must lie in [0, 1)")
    if isinstance(step_limit, bool) or not isinstance(step_limit, (int, np.integer)) or step_limit < 1:
        raise ValueError("step_limit must be a positive integer")
    shell = FacetLaminates(mesh, material_axis=material_axis, shear_correction_factor=shear_correction_factor,
                           gauge_pressure=gauge_pressure, traction=traction, force=force,
                           temperature_change=temperature_change, temperature_gradient=temperature_gradient,
                           held=held, prescribed=prescribed, held_vertices=held_vertices,
                           caller="solve_progressive_shell")
    _warn_expansion(layers, (temperature_change, temperature_gradient), 3)
    dt, dg = shell.centroid
    count = (len(dt), len(layers))
    matrix_failed, ended = np.zeros(count, dtype=bool), np.zeros(count, dtype=bool)

    def solve(mr, fr, slot="present"):
        flags, state = np.unique(np.concatenate([matrix_failed, ended], axis=1), axis=0, return_inverse=True)
        flags, state = flags.reshape(len(flags), 2, -1), state.reshape(-1)
        stacks = [_reduced(layers, f[0], f[1], mr, fr) for f in flags]
        return flags, state, stacks, shell.solve(stacks, state, slot)

    flags, state, stacks, now = solve(matrix, fiber)
    if not np.any(now["applied"]) and not now["prescribed"]:
        raise ValueError("solve_progressive_shell needs a load or a nonzero prescribed value to scale")
    if np.any(now["applied"]) and now["driven"]:
        raise ValueError("solve_progressive_shell scales either loads or nonzero prescribed values, not both")
    intact, steps, level, end = now["energy"], [], 0.0, "all_plies"
    while not np.all(ended):
        factor, number = np.empty((*count, 2)), np.empty((*count, 2), dtype=int)
        for i, stack in enumerate(stacks):
            at = np.flatnonzero(state == i)
            s = _points(stack, [v[at] for v in now["mechanical"]], [v[at] for v in now["thermal"]], dt[at], dg[at])
            factor[at], number[at] = _open_families(criterion, strengths, s, *flags[i])
        lowest = float(factor.min())
        if not np.isfinite(lowest):
            end = "no_failure"
            break
        if len(steps) == step_limit:
            end = "step_limit"
            break
        level = max(level, lowest)
        reach = lowest * (1.0 + TIE_TOLERANCE) if window == 0.0 else level * (1.0 + window)
        facet, ply, family = np.nonzero(factor <= reach)
        kind = number[facet, ply, family]
        whole = (kind < 2) | (discount == "ply")
        ended[facet[whole], ply[whole]] = True
        matrix_failed[facet[~whole], ply[~whole]] = True
        moved = level * now["displacement"][0] + now["displacement"][1]
        steps.append(ShellDiscountStep(
            level, lowest, facet, ply, np.array(_MODES[criterion])[kind], float(np.linalg.norm(moved, axis=1).max()),
            level * now["applied"].sum(0), level * now["reaction"][0] + now["reaction"][1]))
        if np.all(ended):
            break
        bare = solve(_COLLAPSE_STIFFNESS, _COLLAPSE_STIFFNESS, "bare")[-1]["energy"]
        if not (intact <= _COLLAPSE_RATIO * bare if now["prescribed"] else bare <= _COLLAPSE_RATIO * intact):
            end = "collapse"
            break
        flags, state, stacks, now = solve(matrix, fiber)
    first = steps[0].load_factor if steps else np.inf
    return ProgressiveShellFailure(tuple(steps), first, level if steps else np.inf, end, matrix_failed, ended)
