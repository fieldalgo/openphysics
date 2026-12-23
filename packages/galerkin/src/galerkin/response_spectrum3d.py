# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Response spectrum analysis of a supported 3D solid: peak modal responses combined by SRSS or CQC.

The supports move together with one rigid base translation along a fixed direction, as in
``random_vibration3d``. Each of the lowest mass-normalized elastic modes of the P1 tetrahedral model
(consistent mass) responds with the peak coordinate q_i = Gamma_i Sa(f_i) / omega_i^2 read from a
design spectrum. The modal peaks of displacement, stress, support reaction and base shear are
combined by the square root of the sum of squares (SRSS) or by the complete quadratic combination
(CQC) with the correlation coefficients of Wilson, Der Kiureghian and Bayo (Earthquake Engng Struct.
Dyn. 9, 1981, eqs. 12-14). An optional missing-mass correction adds the static response of the mass
the included modes leave out, at the zero-period acceleration. Contract and validation:
docs/packages/galerkin/response_spectrum3d.md.
"""
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.sparse.linalg import splu

from . import _elasticity3d, _structural_eigen
from ._public import ResultSurface, refuse_text
from ._dynamic_stiffness import SYMMETRIC_ORDERING
from ._solid_operators3d import SolidOperators, accepts
from .core.checks import finite_scalar, positive_integer, real_array
from .slender_solid3d import warn_slender_solids

__all__ = ["CombinationChecks", "DesignSpectrum", "ResponseSpectrum3DResult", "combination_checks", "cqc_correlation",
           "combine_modal_responses", "next_natural_frequency", "rigid_response_coefficient", "solve_response_spectrum_3d"]

COMBINATIONS = ("srss", "cqc")
RIGID_RESPONSES = ("lindley_yow",)
#: a peak of a spectrum begins at the first breakpoint with this share of its largest Sa, and ends where Sa has fallen by this share
_PEAK_SHARE, _PEAK_DROP = 0.95, 0.1


def _damping_ratio(value, name="modal_damping_ratio"):
    refuse_text(name, value)
    ratio = finite_scalar(value, name)
    if not 0 < ratio < 1:
        raise ValueError(f"{name} must lie in (0, 1)")
    return ratio


def _breakpoints(value, name):
    refuse_text(name, value)
    a = real_array(value, name)
    if a.ndim != 1 or a.size < 2:
        raise ValueError(f"{name} must be a 1D array of at least two breakpoints")
    if np.any(a <= 0) or np.any(np.diff(a) <= 0):
        raise ValueError(f"{name} must be positive and strictly increasing")
    return a


class DesignSpectrum:
    """A design response spectrum for one damping ratio, interpolated linearly on log-log axes.

    Give exactly one abscissa, ``frequency`` (Hz) or ``period`` (s), as strictly increasing
    breakpoints, and exactly one ordinate of the same length: the pseudo-acceleration
    ``spectral_acceleration`` Sa (m/s^2) or the displacement ``spectral_displacement`` Sd (m), all
    positive. ``modal_damping_ratio`` (0 < zeta < 1) is the damping the spectrum was made for; every
    mode is taken at that damping. Sa = (2 pi f)^2 Sd. Values outside the breakpoints are refused.
    """

    def __init__(self, *, modal_damping_ratio, frequency=None, period=None, spectral_acceleration=None,
                 spectral_displacement=None):
        for name, value in (("modal_damping_ratio", modal_damping_ratio), ("frequency", frequency),
                            ("period", period), ("spectral_acceleration", spectral_acceleration),
                            ("spectral_displacement", spectral_displacement)):
            refuse_text(name, value)
        self.modal_damping_ratio = _damping_ratio(modal_damping_ratio)
        if (frequency is None) == (period is None):
            raise ValueError("give exactly one of frequency (Hz) and period (s)")
        if (spectral_acceleration is None) == (spectral_displacement is None):
            raise ValueError("give exactly one of spectral_acceleration (m/s^2) and spectral_displacement (m)")
        if frequency is not None:
            knots = _breakpoints(frequency, "frequency")
            order = slice(None)
        else:
            knots = 1.0 / _breakpoints(period, "period")
            order = slice(None, None, -1)
        name = "spectral_acceleration" if spectral_acceleration is not None else "spectral_displacement"
        raw = spectral_acceleration if spectral_acceleration is not None else spectral_displacement
        refuse_text(name, raw)
        values = real_array(raw, name)
        if values.shape != knots.shape:
            raise ValueError(f"{name} must have one value per breakpoint")
        if np.any(values <= 0):
            raise ValueError(f"{name} must be positive at every breakpoint")
        self._knots = knots[order].copy()
        self._values = values[order].copy()
        self._displacement = spectral_displacement is not None
        for array in (self._knots, self._values):
            array.flags.writeable = False

    @property
    def frequency(self):
        """The breakpoints in Hz, increasing (read-only)."""
        return self._knots

    def _ordinate(self, f):
        position = np.searchsorted(self._knots, f)
        hit = (position < self._knots.size) & (self._knots[np.minimum(position, self._knots.size - 1)] == f)
        result = np.exp(np.interp(np.log(f), np.log(self._knots), np.log(self._values)))
        result[hit] = self._values[position[hit]]
        return result

    def spectral_acceleration_at(self, *, frequency):
        """Sa (m/s^2) at the given frequencies (Hz); frequencies outside the breakpoints are refused."""
        refuse_text("frequency", frequency)
        f = np.atleast_1d(real_array(frequency, "frequency")).astype(float)
        outside = (f < self._knots[0]) | (f > self._knots[-1])
        if np.any(outside):
            index = int(np.flatnonzero(outside)[0])
            raise ValueError(f"frequency {float(f[index])!r} Hz (entry {index}) lies outside the spectrum breakpoints "
                             f"[{float(self._knots[0])!r}, {float(self._knots[-1])!r}] Hz")
        ordinate = self._ordinate(f)
        return ordinate * (2 * np.pi * f) ** 2 if self._displacement else ordinate


def _frequencies(value):
    refuse_text("frequency", value)
    f = real_array(value, "frequency")
    if f.ndim != 1 or f.size == 0 or np.any(f <= 0):
        raise ValueError("frequency must be a nonempty 1D array of positive natural frequencies (Hz)")
    return f


def cqc_correlation(*, frequency, modal_damping_ratio):
    """CQC correlation matrix rho_ij of modes with natural ``frequency`` (Hz) and damping ratios.

    ``modal_damping_ratio`` is a scalar or one value per mode in (0, 1). With r = omega_j / omega_i,
    rho_ij = 8 sqrt(z_i z_j) (z_i + r z_j) r^(3/2) /
             ((1 - r^2)^2 + 4 z_i z_j r (1 + r^2) + 4 (z_i^2 + z_j^2) r^2)
    (Wilson, Der Kiureghian and Bayo 1981, eq. 13); for equal damping it is eq. 14.
    """
    f = _frequencies(frequency)
    refuse_text("modal_damping_ratio", modal_damping_ratio)
    z = real_array(modal_damping_ratio, "modal_damping_ratio")
    if z.ndim == 0:
        z = np.full(f.size, float(z))
    if z.shape != f.shape:
        raise ValueError("modal_damping_ratio must be a scalar or one value per mode")
    if np.any((z <= 0) | (z >= 1)):
        raise ValueError("modal_damping_ratio must lie in (0, 1)")
    r = f[None, :] / f[:, None]
    zi, zj = z[:, None], z[None, :]
    numerator = 8 * np.sqrt(zi * zj) * (zi + r * zj) * r ** 1.5
    denominator = (1 - r ** 2) ** 2 + 4 * zi * zj * r * (1 + r ** 2) + 4 * (zi ** 2 + zj ** 2) * r ** 2
    rho = numerator / denominator
    np.fill_diagonal(rho, 1.0)
    return rho


def _combination(value):
    if not isinstance(value, str) or value not in COMBINATIONS:
        raise ValueError(f"combination must be one of {COMBINATIONS}")
    return value


def _combine(values, rho):
    """sqrt(sum_ij rho_ij R_i R_j) over the leading axis; rho None means SRSS."""
    if rho is None:
        square = np.sum(values * values, axis=0)
    else:
        square = np.einsum("i...,i...->...", np.tensordot(rho, values, axes=(1, 0)), values)
    return np.sqrt(np.maximum(square, 0.0))


def _separated(values, rho, coefficient, residual):
    """The modes' rigid parts and the ``residual`` added with their signs, their periodic parts by ``_combine``, and the two by
    SRSS (NRC Regulatory Guide 1.92, revision 3, C.1.3 to C.1.5)."""
    a = coefficient.reshape((-1,) + (1,) * (values.ndim - 1))
    rigid = np.sum(a * values, axis=0) + (0.0 if residual is None else residual)
    return np.sqrt(_combine(np.sqrt(1 - a * a) * values, rho) ** 2 + rigid ** 2)


def _lowest_peak(spectrum, a0):
    """Hz, where the lowest-frequency peak of a DesignSpectrum begins: a maximum above a0 after which Sa falls by a tenth before it
    rises above it, or else the largest Sa."""
    values = spectrum.spectral_acceleration_at(frequency=spectrum.frequency)
    top = np.maximum.accumulate(values)
    after = np.flatnonzero((top > a0) & (values < (1 - _PEAK_DROP) * top))
    peak = top[after[0]] if after.size else values.max()
    return float(spectrum.frequency[int(np.argmax(values >= _PEAK_SHARE * peak))])


def rigid_response_coefficient(*, frequency, spectrum, zero_period_acceleration):
    """The Lindley-Yow rigid response coefficient alpha of modes at ``frequency`` (Hz): the zero-period acceleration
    (m/s^2) over Sa, at most 1, and 0 below the lowest-frequency peak of the ``spectrum`` (DesignSpectrum).

    Its share alpha R of a mode's peak R moves with the base; the rest, sqrt(1 - alpha^2) R, is periodic (NRC Regulatory
    Guide 1.92, revision 3, equations 6 and 9). Below the peak Sa falls again although such modes do not follow the base.
    That peak is the first maximum above the zero-period acceleration after which Sa falls by 10 % before it rises above it; it begins at
    the first breakpoint with 95 % of its Sa.
    """
    f = _frequencies(frequency)
    if not isinstance(spectrum, DesignSpectrum):
        raise ValueError("spectrum must be a DesignSpectrum")
    refuse_text("zero_period_acceleration", zero_period_acceleration)
    a0 = finite_scalar(zero_period_acceleration, "zero_period_acceleration")
    if a0 <= 0:
        raise ValueError("zero_period_acceleration must be positive: the rigid part of a mode is measured against it")
    return np.where(f >= _lowest_peak(spectrum, a0), np.minimum(1.0, a0 / spectrum.spectral_acceleration_at(frequency=f)), 0.0)


@dataclass(frozen=True)
class CombinationChecks:
    """What the choices of a response spectrum analysis may cost: the relative change of its largest combined values under
    another choice, or None where the check does not apply (``combination_checks``)."""

    #: the missing mass at the largest Sa above the highest mode instead of the zero-period acceleration
    missing_mass_change: float | None
    #: CQC instead of SRSS
    close_modes_change: float | None
    #: the rigid parts of the modes, and the missing mass, added with their signs (Lindley-Yow)
    rigid_range_change: float | None
    #: how many modes lie in the rigid range
    rigid_modes: int


#: a mode is rigid when the spectrum stays within this factor of the zero-period acceleration from its frequency on
_RIGID_FACTOR = 1.05
#: a direction of displacement or base shear below this share of the largest is not compared
_DIRECTION_SHARE = 0.2


def _largest_change(new, old):
    """The largest relative change of (displacement by direction, base shear by direction, the largest stress)."""
    pairs = [(np.abs(a).reshape(-1, 3).max(axis=0), np.abs(b).reshape(-1, 3).max(axis=0)) for a, b in zip(new[:2], old[:2])]
    pairs.append((np.array([np.abs(new[2]).max()]), np.array([np.abs(old[2]).max()])))
    change = 0.0
    for a, b in pairs:
        larger = np.maximum(a, b)
        kept = larger > _DIRECTION_SHARE * larger.max()
        with np.errstate(divide="ignore"):
            change = max(change, float(np.abs(a[kept] / b[kept] - 1).max(initial=0.0)))
    return change


def next_natural_frequency(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement, mode_count):
    """The natural frequency (Hz) of the mode after the lowest ``mode_count``, of the solid and supports of
    ``solve_response_spectrum_3d``; None when there is no further mode."""
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("mode_count", mode_count)):
        refuse_text(name, value)
    count = positive_integer(mode_count, "mode_count")
    accepts(mesh, "the response spectrum analysis")
    solid = SolidOperators(mesh, youngs_modulus, poisson_ratio, mass_density)
    _fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    if count >= free.size:
        return None
    values, _vectors = _structural_eigen.lowest_modes(solid.stiffness.tocsr()[free][:, free], solid.mass.tocsr()[free][:, free],
                                                      count + 1)
    return float(np.sqrt(values[-1]) / (2 * np.pi))


def combination_checks(response, *, spectrum, frequency=None):
    """``CombinationChecks`` of a ``ResponseSpectrum3DResult`` and the ``DesignSpectrum`` it was solved with.

    - Missing mass: the modes left out all lie above the highest mode found, or from ``frequency`` (Hz) on, that of the next
      mode, when it is given (``next_natural_frequency``). Where the spectrum is higher there than the zero-period acceleration a0, their
      response can be larger than the correction by that factor (upper bound). Within 5 % of a0 they move with the base,
      which is what the correction assumes. Only with a0 > 0.
    - Close modes: SRSS against CQC of the same modes. Only for an SRSS result.
    - Rigid response: a mode above the peak of the spectrum moves partly with the base, and that part comes together with
      those of the others and with the missing mass. With a0 > 0 the change to the combination that adds them with their
      signs (``rigid_response_coefficient``); None for a result that has it. Without a0, when the spectrum ends flat, only the
      modes from which on it stays within 5 % of its last breakpoint are taken, whole.

    The result is not changed. The forces of the modes are compared as base shear, displacement and stress.
    """
    if not isinstance(response, ResponseSpectrum3DResult):
        raise ValueError("response must be a ResponseSpectrum3DResult")
    if not isinstance(spectrum, DesignSpectrum):
        raise ValueError("spectrum must be the DesignSpectrum of the response")
    modal = (response.modal_displacement, response.modal_base_shear, response.modal_stress)
    combined = (response.displacement, response.base_shear, response.stress)
    a0 = response.zero_period_acceleration
    rest = None if a0 is None else (response.residual_displacement, response.residual_base_shear, response.residual_stress)
    knots = spectrum.frequency
    values = spectrum.spectral_acceleration_at(frequency=knots)

    def highest_from(f):
        return max(float(spectrum.spectral_acceleration_at(frequency=f)[0]), float(values[knots >= f].max()))

    missing = None
    if a0:
        first = float(response.natural_frequency[-1])
        if frequency is not None:
            refuse_text("frequency", frequency)
            first = max(first, finite_scalar(frequency, "frequency"))
        factor = highest_from(min(first, float(knots[-1]))) / a0
        if factor > _RIGID_FACTOR:
            missing = _largest_change([np.sqrt(c ** 2 + (factor ** 2 - 1) * r ** 2) for c, r in zip(combined, rest)], combined)
        else:
            missing = 0.0

    rho = cqc_correlation(frequency=response.natural_frequency, modal_damping_ratio=spectrum.modal_damping_ratio)
    used = response.rigid_response_coefficient
    rests = rest or (None, None, None)
    close = None
    if response.combination == "srss":
        zero = np.zeros(len(response.natural_frequency)) if used is None else used
        close = _largest_change([_separated(m, rho, zero, r) for m, r in zip(modal, rests)], combined)

    level = a0 or (float(values[-1]) if abs(values[-2] / values[-1] - 1) <= _RIGID_FACTOR - 1 else None)
    rigid, change = np.zeros(len(response.natural_frequency), dtype=bool), None
    if level:
        rigid = np.array([highest_from(float(f)) <= _RIGID_FACTOR * level for f in response.natural_frequency])
    if used is None:
        if a0:
            share = rigid_response_coefficient(frequency=response.natural_frequency, spectrum=spectrum, zero_period_acceleration=a0)
        else:
            share = rigid.astype(float) if rigid.sum() >= 2 else np.zeros(len(rigid))
        if share.any():
            own = None if response.combination == "srss" else rho
            change = _largest_change([_separated(m, own, share, r) for m, r in zip(modal, rests)], combined)
    return CombinationChecks(missing, close, change, int(rigid.sum()))


def combine_modal_responses(values, *, frequency, modal_damping_ratio, combination, rigid_response_coefficient=None,
                            missing_mass_response=None):
    """Combine signed modal peaks ``values`` (modes, ...) by "srss" or "cqc", elementwise.

    ``frequency`` (Hz) and ``modal_damping_ratio`` (scalar or per mode) give the CQC correlation; SRSS
    checks them the same way and ignores the cross terms. With ``rigid_response_coefficient``, one alpha in [0, 1]
    per mode, the parts alpha R and the ``missing_mass_response`` (...) are added with their signs, the parts
    sqrt(1 - alpha^2) R by the rule, and the two sums by SRSS. ``missing_mass_response`` needs the coefficient.
    """
    refuse_text("values", values)
    r = real_array(values, "values")
    f = _frequencies(frequency)
    if r.ndim == 0 or r.shape[0] != f.size:
        raise ValueError("values must have one row per mode along the first axis")
    rho = cqc_correlation(frequency=f, modal_damping_ratio=modal_damping_ratio)
    rho = None if _combination(combination) == "srss" else rho
    if rigid_response_coefficient is None:
        if missing_mass_response is not None:
            raise ValueError("missing_mass_response is a rigid response; give rigid_response_coefficient too")
        return _combine(r, rho)
    refuse_text("rigid_response_coefficient", rigid_response_coefficient)
    share = real_array(rigid_response_coefficient, "rigid_response_coefficient")
    if share.shape != f.shape or np.any((share < 0) | (share > 1)):
        raise ValueError("rigid_response_coefficient must have one value in [0, 1] per mode")
    rest = None
    if missing_mass_response is not None:
        refuse_text("missing_mass_response", missing_mass_response)
        rest = real_array(missing_mass_response, "missing_mass_response")
        if rest.shape != r.shape[1:]:
            raise ValueError("missing_mass_response must have the shape of one mode's values")
    return _separated(r, rho, share, rest)


@dataclass(frozen=True, eq=False)
class ResponseSpectrum3DResult(ResultSurface):
    """Modal data, peak modal responses and their combination.

    Modal arrays have the mode as leading axis: displacement (n, N, 3) relative to the base, element
    stress (n, T, 3, 3), support reaction (n, N, 3) (the force the supports exert on the body, zero at
    free components) and base shear (n, 3). The combined fields have the same trailing shapes. With a
    zero-period acceleration the residual (missing-mass) fields are given and enter the combination by
    SRSS; otherwise they are None. With a ``rigid_response`` they add with their signs to the rigid parts of the modes,
    whose shares are ``rigid_response_coefficient`` (n,).
    """

    combination: str
    modal_damping_ratio: float
    natural_frequency: np.ndarray
    participation_factor: np.ndarray
    effective_mass: np.ndarray
    effective_mass_ratio: np.ndarray
    cumulative_effective_mass_ratio: np.ndarray
    total_mass: float
    all_mode_effective_mass: float
    missing_mass: float
    spectral_acceleration: np.ndarray
    modal_coordinate: np.ndarray
    modal_displacement: np.ndarray
    modal_stress: np.ndarray
    modal_reaction_force: np.ndarray
    modal_base_shear: np.ndarray
    zero_period_acceleration: float | None
    residual_displacement: np.ndarray | None
    residual_stress: np.ndarray | None
    residual_reaction_force: np.ndarray | None
    residual_base_shear: np.ndarray | None
    displacement: np.ndarray
    stress: np.ndarray
    reaction_force: np.ndarray
    base_shear: np.ndarray
    rigid_response: str | None = None
    rigid_response_coefficient: np.ndarray | None = None

    BASIS = "3d"
    UNITS = MappingProxyType({
        "modal_damping_ratio": "1", "natural_frequency": "Hz", "participation_factor": "kg^(1/2)",
        "effective_mass": "kg", "effective_mass_ratio": "1", "cumulative_effective_mass_ratio": "1",
        "total_mass": "kg", "all_mode_effective_mass": "kg", "missing_mass": "kg",
        "spectral_acceleration": "m/s^2", "modal_coordinate": "kg^(1/2) m", "modal_displacement": "m",
        "modal_stress": "Pa", "modal_reaction_force": "N", "modal_base_shear": "N",
        "zero_period_acceleration": "m/s^2", "residual_displacement": "m", "residual_stress": "Pa",
        "residual_reaction_force": "N", "residual_base_shear": "N", "displacement": "m", "stress": "Pa",
        "reaction_force": "N", "base_shear": "N", "rigid_response_coefficient": "1"})


def solve_response_spectrum_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement,
                               excitation_direction, spectrum, mode_count, combination="cqc",
                               zero_period_acceleration=None, rigid_response=None):
    """Peak response of a supported solid to a design spectrum along one base direction.

    ``mesh`` is a Mesh3D (linear tetrahedra, which lock in bending) or a straight-sided QuadraticMesh3D,
    whose stresses are the volume means in each element, in metres.
    Every prescribed (zero) displacement component moves with the base, a rigid translation along
    ``excitation_direction`` (normalized here). ``spectrum`` is a DesignSpectrum; every natural
    frequency of the lowest ``mode_count`` modes must lie within its breakpoints. Modal peaks are
    combined by ``combination`` "cqc" (default) or "srss" at the spectrum's damping ratio. With
    ``zero_period_acceleration`` a0 (m/s^2) the missing-mass response
    (K^-1 M r - sum_i phi_i Gamma_i / omega_i^2) a0 is added by SRSS. ``rigid_response`` "lindley_yow"
    needs a0 > 0 and adds the parts of the modes that move with the base (``rigid_response_coefficient``) and the
    missing-mass response with their signs; the rest follows ``combination`` and joins them by SRSS.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("excitation_direction", excitation_direction), ("mode_count", mode_count),
                        ("zero_period_acceleration", zero_period_acceleration)):
        refuse_text(name, value)
    if not isinstance(spectrum, DesignSpectrum):
        raise ValueError("spectrum must be a DesignSpectrum")
    combination = _combination(combination)
    count = positive_integer(mode_count, "mode_count")
    a0 = None
    if zero_period_acceleration is not None:
        a0 = finite_scalar(zero_period_acceleration, "zero_period_acceleration")
        if a0 < 0:
            raise ValueError("zero_period_acceleration must be nonnegative")
    if rigid_response is not None:
        if not isinstance(rigid_response, str) or rigid_response not in RIGID_RESPONSES:
            raise ValueError(f"rigid_response must be None or one of {RIGID_RESPONSES}")
        if not a0:
            raise ValueError("rigid_response needs a zero_period_acceleration above 0: the rigid part of a mode is that share of Sa")
    direction = real_array(excitation_direction, "excitation_direction")
    if direction.shape != (3,) or not np.linalg.norm(direction):
        raise ValueError("excitation_direction must be a finite nonzero Cartesian 3-vector")
    direction = direction / np.linalg.norm(direction)

    accepts(mesh, "the response spectrum analysis")
    solid = SolidOperators(mesh, youngs_modulus, poisson_ratio, mass_density)
    fixed, free = _elasticity3d.supported_dofs(mesh, prescribed_displacement)
    _elasticity3d.refuse_free_parts(mesh, fixed)
    if count > free.size:
        raise ValueError(f"mode_count must not exceed the number of free displacement components ({free.size})")
    warn_slender_solids(mesh, prescribed_displacement)
    mass_full, stiffness_full = solid.mass.tocsr(), solid.stiffness.tocsr()
    stiffness = stiffness_full[free][:, free]
    mass = mass_full[free][:, free]

    influence = np.tile(direction, mesh.num_nodes)
    inertia = mass_full @ influence
    total_mass = float(influence @ inertia)
    load = inertia[free]
    ordering = SYMMETRIC_ORDERING if solid.quadratic else {}
    mass_lu = splu(mass.tocsc(), **ordering)
    all_mode_mass = float(load @ mass_lu.solve(load))
    del mass_lu                                       # not held while the stiffness is factored

    eigenvalues, vectors = _structural_eigen.lowest_modes(stiffness, mass, count, nodes=mesh.nodes, free=free)
    if not np.all(np.isfinite(eigenvalues) & (eigenvalues > 0)):
        raise ValueError("expected finite positive eigenvalues for a supported solid")
    elastic = stiffness @ vectors
    inertial = (mass @ vectors) * eigenvalues
    residual = np.linalg.norm(elastic - inertial, axis=0) / (
        np.linalg.norm(elastic, axis=0) + np.linalg.norm(inertial, axis=0))
    if not np.all(np.isfinite(residual) & (residual <= 1e-6)):
        raise ValueError(_structural_eigen.RESIDUAL_REFUSAL)
    omega = np.sqrt(eigenvalues)
    natural = omega / (2 * np.pi)
    outside = (natural < spectrum.frequency[0]) | (natural > spectrum.frequency[-1])
    if np.any(outside):
        index = int(np.flatnonzero(outside)[0])
        raise ValueError(f"mode {index + 1} at {float(natural[index])!r} Hz lies outside the spectrum breakpoints "
                         f"[{float(spectrum.frequency[0])!r}, {float(spectrum.frequency[-1])!r}] Hz; extend the spectrum "
                         "or lower mode_count")
    sa = spectrum.spectral_acceleration_at(frequency=natural)
    participation = vectors.T @ load
    effective = participation ** 2
    coordinate = participation * sa / eigenvalues

    full = np.zeros((count, 3 * mesh.num_nodes))
    full[:, free] = vectors.T
    shapes = full.reshape(count, mesh.num_nodes, 3)
    _structural_eigen.warn_locking(mesh, shapes, youngs_modulus, poisson_ratio)
    modal_displacement = shapes * coordinate[:, None, None]
    modal_stress = np.empty((count, mesh.num_tets, 3, 3))
    for i in range(count):
        modal_stress[i] = solid.stress(modal_displacement[i])
    supported = np.zeros(3 * mesh.num_nodes, dtype=bool)
    supported[fixed] = True

    def reactions(field):
        force = stiffness_full @ field
        force[~supported] = 0.0
        return force.reshape(mesh.num_nodes, 3)

    modal_reaction = np.stack([reactions(full[i] * coordinate[i]) for i in range(count)])
    modal_base_shear = np.stack([
        (mass_full @ full[i]).reshape(mesh.num_nodes, 3).sum(axis=0) * participation[i] * sa[i]
        for i in range(count)])

    rho = None if combination == "srss" else cqc_correlation(
        frequency=natural, modal_damping_ratio=spectrum.modal_damping_ratio)
    fields = [_combine(modal_displacement, rho), _combine(modal_stress, rho), _combine(modal_reaction, rho),
              _combine(modal_base_shear, rho)]

    residual_fields = (None, None, None, None)
    if a0 is not None:
        static = splu(stiffness.tocsc(), **ordering).solve(load)
        rest = static - vectors @ (participation / eigenvalues)
        rest_full = np.zeros(3 * mesh.num_nodes)
        rest_full[free] = rest * a0
        rest_displacement = rest_full.reshape(mesh.num_nodes, 3)
        rest_stress = solid.stress(rest_displacement)
        rest_reaction = reactions(rest_full)
        free_force = np.zeros(3 * mesh.num_nodes)
        free_force[free] = stiffness @ rest_full[free]
        rest_base_shear = free_force.reshape(mesh.num_nodes, 3).sum(axis=0)
        residual_fields = (rest_displacement, rest_stress, rest_reaction, rest_base_shear)
        fields = [np.sqrt(c * c + r * r) for c, r in zip(fields, residual_fields)]
    share = None
    if rigid_response is not None:
        share = rigid_response_coefficient(frequency=natural, spectrum=spectrum, zero_period_acceleration=a0)
        fields = [_separated(m, rho, share, r) for m, r in
                  zip((modal_displacement, modal_stress, modal_reaction, modal_base_shear), residual_fields)]
        share.flags.writeable = False

    if not all(np.all(np.isfinite(a)) for a in fields):
        raise ValueError("response spectrum analysis produced nonfinite values")
    ratio = effective / total_mass
    cumulative = np.cumsum(effective) / total_mass
    for a in (natural, participation, effective, ratio, cumulative, sa, coordinate, modal_displacement,
              modal_stress, modal_reaction, modal_base_shear, *fields, *(r for r in residual_fields if r is not None)):
        a.flags.writeable = False
    return ResponseSpectrum3DResult(
        combination, spectrum.modal_damping_ratio, natural, participation, effective, ratio, cumulative,
        total_mass, all_mode_mass, all_mode_mass - float(effective.sum()), sa, coordinate, modal_displacement,
        modal_stress, modal_reaction, modal_base_shear, a0, *residual_fields, *fields, rigid_response, share)
