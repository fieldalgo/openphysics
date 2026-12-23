# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Ply stresses of laminated plates and shells through the thickness, and the strengths of a ply.

Import this submodule explicitly. The plies are galerkin.laminated_plate's IsotropicPly and OrthotropicPly,
listed from the bottom (z = -h/2) to the top. The section's resultants fix its reference strain and curvature,

    [A, -B; B, -D] (eps0, kappa) = (N + N_T, M + M_T),

and the stress at height z in a ply is Qbar (eps0 - z kappa - alpha dT(z)), turned into the ply's own axes:
[s11, s22, s12] with 1 along the fibres. dT(z) = temperature_change + temperature_gradient z is measured from
the stress-free state. Stresses are given at the bottom, the middle and the top of every ply; within a ply
they are linear in z.

``laminate_ply_stresses`` takes the resultants of one or many sections; ``recover_ply_stresses`` takes them
from a LaminatedPlateResult or ShellResult (one section per triangle, at its centroid). The transverse shear
stresses are not recovered.

SI units, keyword-only registry names. JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from .core.checks import contains_live
from . import _laminate_common
from ._public import ResultSurface, refuse_text
from .laminated_plate import IsotropicPly, LaminatedPlateResult, OrthotropicPly
from .shell import ShellResult, _material_rotation

__all__ = ["PlyStrength", "PlyStresses", "laminate_ply_stresses", "recover_ply_stresses"]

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
    z (m) from the middle surface.
    """
    UNITS = MappingProxyType({"stress": "Pa", "mechanical_stress": "Pa", "thermal_stress": "Pa", "position": "m"})
    BASIS = "3d"

    stress: np.ndarray
    mechanical_stress: np.ndarray
    thermal_stress: np.ndarray
    position: np.ndarray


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


def _stresses(layers, n, m, dt, dg):
    a, b, d, _, h, (n0, m0, ng, mg) = _laminate_common.section(layers, 1.0)
    try:
        shape = np.broadcast_shapes(n.shape[:-1], m.shape[:-1], dt.shape, dg.shape)
    except ValueError:
        raise ValueError("the resultants and temperatures must have matching section shapes") from None
    n, m = np.broadcast_to(n, (*shape, 3)), np.broadcast_to(m, (*shape, 3))
    dt, dg = np.broadcast_to(dt, shape)[..., None], np.broadcast_to(dg, shape)[..., None]
    # unknowns eps0 and h kappa, rows N and M / h: every block of the matrix is then of the size of A
    inverse = np.linalg.inv(np.block([[a, -b / h], [b / h, -d / h ** 2]]))

    def reference(nv, mv):
        x = np.concatenate([nv, mv / h], axis=-1) @ inverse.T
        return x[..., :3], x[..., 3:] / h

    mech = reference(n, m)
    ther = reference(dt * n0 + dg * ng, dt * m0 + dg * mg)
    edges = -0.5 * h + np.concatenate([[0.0], np.cumsum([float(p.thickness) for p in layers])])
    position = np.stack([edges[:-1], 0.5 * (edges[:-1] + edges[1:]), edges[1:]], axis=1)
    mechanical, thermal = (np.empty((*shape, len(layers), 3, 3)) for _ in range(2))
    for i, ply in enumerate(layers):
        qb, _, alpha = _laminate_common.ply_matrices(ply)
        to_ply = (_ply_axes(ply) @ qb).T
        for j, z in enumerate(position[i]):
            mechanical[..., i, j, :] = (mech[0] - z * mech[1]) @ to_ply
            thermal[..., i, j, :] = (ther[0] - z * ther[1] - (dt + dg * z) * alpha) @ to_ply
    return PlyStresses(mechanical + thermal, mechanical, thermal, position)


def laminate_ply_stresses(layers, *, membrane_force_per_width=None, moment_per_width=None, temperature_change=None,
                          temperature_gradient=None) -> PlyStresses:
    """Ply stresses of a section under membrane_force_per_width [N_xx, N_yy, N_xy] (N/m), moment_per_width
    [M_xx, M_yy, M_xy] (N m/m, the integral of z sigma), temperature_change (K) and temperature_gradient (K/m).

    Leading axes of the resultants, and the shapes of the temperatures, are sections and broadcast together."""
    return _stresses(_layers(layers), _resultant("membrane_force_per_width", membrane_force_per_width),
                     _resultant("moment_per_width", moment_per_width),
                     _temperature("temperature_change", temperature_change),
                     _temperature("temperature_gradient", temperature_gradient))


def recover_ply_stresses(result, layers, *, material_axis=None, temperature_change=None,
                         temperature_gradient=None) -> PlyStresses:
    """Ply stresses at the centroid of every triangle of a LaminatedPlateResult or ShellResult.

    ``layers``, the temperatures and, for a shell, ``material_axis`` must be the ones given to the solver: the
    result does not hold them, so a different value is not detected. A temperature is a number or one value per
    triangle; evaluate a callable at the centroids first."""
    layers = _layers(layers)
    if contains_live(material_axis):
        raise TypeError("material_axis: laminate failure takes NumPy or Python numbers (no JAX or PyTorch values)")
    dt = _temperature("temperature_change", temperature_change)
    dg = _temperature("temperature_gradient", temperature_gradient)
    if not isinstance(result, (LaminatedPlateResult, ShellResult)):
        raise ValueError("result must be a galerkin LaminatedPlateResult or ShellResult")
    n, m = result.membrane_force_per_width, result.moment_per_width
    for name, v in (("temperature_change", dt), ("temperature_gradient", dg)):
        if v.shape not in ((), (len(n),)):
            raise ValueError(f"{name} must be a number or one value per triangle ({len(n)})")
    if isinstance(result, ShellResult):
        if material_axis is None:
            raise ValueError("a ShellResult needs the material_axis given to solve_laminated_shell")
        c, s = _material_rotation(result, material_axis)        # reads .frame only
        turn = np.stack([np.stack([c * c, s * s, 2 * c * s], 1), np.stack([s * s, c * c, -2 * c * s], 1),
                         np.stack([-c * s, c * s, c * c - s * s], 1)], axis=1)
        n, m = np.einsum("tab,tb->ta", turn, n), np.einsum("tab,tb->ta", turn, m)
    elif material_axis is not None:
        raise ValueError("material_axis belongs to shells; a plate's ply rotations are measured from x")
    return _stresses(layers, n, m, dt, dg)

