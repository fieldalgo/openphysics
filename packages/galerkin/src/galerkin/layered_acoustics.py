# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Sound on a stack of flat layers at an angle, in a diffuse field, and on a sample of finite size: closed forms, no mesh.

Time dependence exp(-i omega t). Every layer is a fluid, gas or one of ``porous_acoustics``' materials, in which the wave
keeps the tangential wavenumber k sin(theta) of the sound outside; between the layers lie thin plates and cloths
across which the pressure jumps by Z v_n.

- ``AcousticStack``: absorption on a hard wall and transmission loss, at one angle or averaged over a diffuse field.
- ``AcousticStack.finite_sample_absorption``: a sample whose rim is rigid, flush in a rigid baffle. Its cosine modes across
  the face are coupled by the radiation of the opening; nothing is assumed but their number.
- Beside it the estimate named after Thomasson, in the form later papers quote it: one velocity, the trace of the wave.

See docs/packages/galerkin/layered_acoustics.md.
"""
from collections.abc import Callable
from dataclasses import dataclass
from types import MappingProxyType
import warnings

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import hankel1

from ._public import ResultSurface, refuse_text
from .core.checks import positive_real, real_scalar
from .perforated_plates import PerforatedPlate, absorber_contact, layer_impedance
from .porous_acoustics import DelanyBazleyMiki, JohnsonChampouxAllard

__all__ = ["AcousticLayer", "AcousticSheet", "AcousticStack", "FiniteSampleAbsorption", "SampleResolutionWarning"]

#: relative change with half as many modes and angles again up to which a finite-sample value is returned without a warning
SAMPLE_TOLERANCE = 3e-3
#: the most modes across the face of a sample
MODE_LIMIT = 6400
#: relative error to which an average over the angles is computed, or refused
AVERAGE_TOLERANCE = 1e-6


class SampleResolutionWarning(UserWarning):
    """The finite-sample value still moves with the number of modes or angles."""


def _positive(name, value):
    refuse_text(name, value)
    return positive_real(value, name)


def _angle(name, value, *, below=np.pi / 2):
    refuse_text(name, value)
    angle = real_scalar(value, name)
    if not 0 <= angle < below:
        raise ValueError(f"{name} is in radians, from 0 (along the normal) to below pi/2, not {angle:g}")
    return angle


def _angle_limit(value):
    refuse_text("incidence_angle_limit", value)
    limit = real_scalar(value, "incidence_angle_limit")
    if not 0 < limit <= np.pi / 2 * (1 + 1e-12):
        raise ValueError(f"incidence_angle_limit is in radians, above 0 and at most pi/2 (every direction), not {limit:g}")
    return min(limit, np.pi / 2)


@dataclass(frozen=True, init=False)
class AcousticLayer:
    """A layer of ``thickness`` (m): the gas around the stack, or a porous ``material`` of ``galerkin.porous_acoustics``."""
    thickness: float
    material: object = None

    def __init__(self, *, thickness, material=None):
        object.__setattr__(self, "thickness", _positive("thickness", thickness))
        if material is not None and not isinstance(material, (DelanyBazleyMiki, JohnsonChampouxAllard)):
            raise ValueError("material must be a DelanyBazleyMiki or JohnsonChampouxAllard, or None for the gas; a MovingFrame is not "
                             f"covered here, not {type(material).__name__}")
        object.__setattr__(self, "material", material)


@dataclass(frozen=True, init=False)
class AcousticSheet:
    """A thin limp sheet: a cloth, a film or a plate. ``specific_acoustic_impedance`` (Pa s/m, real or complex) is its flow
    resistance, None for an airtight one, and ``surface_mass_density`` (kg/m^2) its mass, None for one held still. With both, the
    air passes through the cloth while the sound moves it. A plate that bends has a ``coincidence_frequency`` (Hz), the lowest at which
    its bending wave is as fast as the sound, and a ``mechanical_loss_factor``."""
    specific_acoustic_impedance: complex | None = None
    surface_mass_density: float | None = None
    coincidence_frequency: float | None = None
    mechanical_loss_factor: float | None = None

    def __init__(self, *, specific_acoustic_impedance=None, surface_mass_density=None, coincidence_frequency=None,
                 mechanical_loss_factor=None):
        z, mass, bend, loss = specific_acoustic_impedance, surface_mass_density, coincidence_frequency, mechanical_loss_factor
        if z is not None:
            refuse_text("specific_acoustic_impedance", z)
            z = complex(z)
            if not np.isfinite(z) or z == 0 or z.real < 0:
                raise ValueError("specific_acoustic_impedance must be finite and nonzero with a nonnegative real part")
        mass = None if mass is None else _positive("surface_mass_density", mass)
        if z is None and mass is None:
            raise ValueError("AcousticSheet needs specific_acoustic_impedance, surface_mass_density or both")
        if (bend is None) != (loss is None):
            raise ValueError("coincidence_frequency and mechanical_loss_factor come together")
        if bend is not None:
            bend = _positive("coincidence_frequency", bend)
            refuse_text("mechanical_loss_factor", loss)
            loss = real_scalar(loss, "mechanical_loss_factor")
            if mass is None or not 0 <= loss < 1:
                raise ValueError("a plate with a coincidence_frequency needs its surface_mass_density, and a mechanical_loss_factor from 0 to below 1")
        for name, value in (("specific_acoustic_impedance", z), ("surface_mass_density", mass), ("coincidence_frequency", bend),
                            ("mechanical_loss_factor", loss)):
            object.__setattr__(self, name, value)


@dataclass(frozen=True)
class FiniteSampleAbsorption(ResultSurface):
    """Absorption of a finite sample, over the power of the incident wave on its area, so that it may exceed 1.

    sound_absorption_coefficient is the modal value; thomasson_sound_absorption_coefficient the known estimate with one trial velocity.
    mode_count is the number of modes across the face; relative_error_estimate what the modal value moved by when the modes (and the angles of a
    diffuse field) were raised by half to get there."""
    sound_absorption_coefficient: float
    thomasson_sound_absorption_coefficient: float
    mode_count: int
    relative_error_estimate: float

    BASIS = "3d"
    UNITS = MappingProxyType({"sound_absorption_coefficient": "1", "thomasson_sound_absorption_coefficient": "1", "relative_error_estimate": "1"})


def _sheet_impedance(sheet, omega, wavenumber, tangential):
    """Z (Pa s/m) of an AcousticSheet at the tangential wavenumbers."""
    resists, mass = sheet.specific_acoustic_impedance, sheet.surface_mass_density
    if mass is None:
        return np.full(np.shape(tangential), resists)
    moves = -1j * omega * mass * np.ones(np.shape(tangential))
    if sheet.coincidence_frequency is not None:
        ratio = omega / (2 * np.pi * sheet.coincidence_frequency)
        moves = moves * (1 - ratio ** 2 * (tangential / wavenumber) ** 4 * (1 - 1j * sheet.mechanical_loss_factor))
    return moves if resists is None else resists * moves / (resists + moves)


def _in_phase(p, v):
    """Twice the mean power per area that enters with the pressure p and the velocity v."""
    return p.real * v.real + p.imag * v.imag


def _overlaps(modes, length, shift):
    """K_mn(u) of cosine modes m, n of one parity: the integral over x of phi_m(x + u) phi_n(x) + phi_m(x) phi_n(x + u) while both
    points are on the sample. For modes of different parity it is 0."""
    m = modes * np.pi / length
    turns = m * np.sin(np.outer(shift, m))
    gaps = m[:, None] ** 2 - m ** 2
    np.fill_diagonal(gaps, 1.0)
    out = 2 * (turns[:, None, :] - turns[:, :, None]) / gaps
    for i, one in enumerate(m):
        out[:, i, i] = 2 * (length - shift) if one == 0 else (length - shift) * np.cos(one * shift) - np.sin(one * shift) / one
    return out


def _traces(modes, length, tangential):
    """(modes, angles): the integral of phi_m exp(i k_x x) over the sample."""
    out = 0
    for sign in (1, -1):
        g = (tangential[None, :] + sign * modes[:, None] * np.pi / length) * length / 2
        out = out + 0.5 * length * np.exp(1j * g) * np.sinc(g / np.pi)
    return out


def _panels(count, parts):
    x, w = np.polynomial.legendre.leggauss(count)
    at = np.arange(parts)[:, None]
    return ((at + (x + 1) / 2) / parts).ravel(), np.tile(w / 2 / parts, parts)


class _Opening:
    """The radiation of a baffled opening: a strip of ``width``, or a rectangle of ``width`` by ``length``, for up to ``counts`` modes
    along each. ``wave`` is k."""

    def __init__(self, wave, width, length, counts):
        self.width, self.length, self.counts, self.pairs = width, length, counts, {}
        parts = int(2 + (wave * max(width, length or 0) + np.pi * max(n for n in counts if n)) / 25)
        s, weight = _panels(20, parts)
        if length is None:                                                 # the logarithm at u = 0 is flattened by u = b s^3
            self.u, self.v = width * s ** 3, None
            self.green = 3 * width * s ** 2 * weight * 0.5j * hankel1(0, wave * self.u)
            return
        a, b = np.meshgrid(s, s, indexing="ij")                            # Duffy's coordinates on both triangles take 1/R away
        dual = np.outer(weight, weight)
        u = [width * a, width * a * b]
        v = [length * a * b, length * a]
        self.u, self.v = np.concatenate([x.ravel() for x in u]), np.concatenate([x.ravel() for x in v])
        area = np.tile((dual * width * length * a).ravel(), 2)
        far = np.hypot(self.u, self.v)
        self.green = area * np.exp(1j * wave * far) / (2 * np.pi * far)

    def _along(self, side, odd):
        """(points, m m') the overlaps of the modes of one parity along the width (0) or the length (1), kept for the other blocks."""
        if (side, odd) not in self.pairs:
            shift, extent = ((self.u, self.width), (self.v, self.length))[side]
            self.pairs[side, odd] = _overlaps(np.arange(odd, self.counts[side], 2), extent, shift).reshape(len(shift), -1)
        return self.pairs[side, odd]

    def coupling(self, odd_x, odd_y, sizes):
        """The double integral of G phi phi over the opening for the first ``sizes`` modes of a parity along the width and the length."""
        key = "coupling", odd_x, odd_y
        if key not in self.pairs:
            first = self._along(0, odd_x)
            self.pairs[key] = (self.green @ first)[:, None] if self.length is None else (first * self.green[:, None]).T @ self._along(1, odd_y)
        full = [len(range(odd_x, self.counts[0], 2)), 1 if self.length is None else len(range(odd_y, self.counts[1], 2))]
        block = self.pairs[key].reshape(full[0], full[0], full[1], full[1])[:sizes[0], :sizes[0], :sizes[1], :sizes[1]]
        return block.transpose(0, 2, 1, 3).reshape(sizes[0] * sizes[1], -1)

    def forced(self, kx, ky):
        """The mean of G exp(-i k_t (r - r')) over the opening, for each angle."""
        out = np.empty(len(kx), dtype=complex)
        for j, (x, y) in enumerate(zip(kx, ky)):
            value = 2 * (self.width - self.u) * np.cos(x * self.u)
            if self.length is not None:
                value = value * 2 * (self.length - self.v) * np.cos(y * self.v)
            out[j] = self.green @ value
        return out / (self.width * (self.length or 1.0))


@dataclass(frozen=True, init=False)
class AcousticStack:
    """Flat layers in a gas of ``mass_density`` (kg/m^3) and ``speed_of_sound`` (m/s), from the side of the sound inwards.

    ``layers`` holds AcousticLayer, AcousticSheet and PerforatedPlate. A PerforatedPlate that lies on a porous layer needs its
    ``porous_contact``. For the absorption the last one is an AcousticLayer, on a hard wall; for the transmission the same gas follows it."""
    layers: tuple
    mass_density: float
    speed_of_sound: float

    def __init__(self, *, layers, mass_density, speed_of_sound):
        layers = tuple(layers) if isinstance(layers, (list, tuple)) else None
        if not layers or not all(isinstance(one, (AcousticLayer, AcousticSheet, PerforatedPlate)) for one in layers):
            raise ValueError("layers must be a list of AcousticLayer, AcousticSheet and PerforatedPlate, from the side of the sound inwards")
        object.__setattr__(self, "layers", layers)
        object.__setattr__(self, "mass_density", _positive("mass_density", mass_density))
        object.__setattr__(self, "speed_of_sound", _positive("speed_of_sound", speed_of_sound))

    def _at(self, frequency) -> Callable:
        """What gives the transfer matrices (4 arrays, scaled) and the logarithm of the scale at tangential wavenumbers."""
        omega = 2 * np.pi * _positive("frequency", frequency)
        gas = dict(mass_density=self.mass_density, speed_of_sound=self.speed_of_sound)
        wave, parts = omega / self.speed_of_sound, []
        fluids = [None if not isinstance(one, AcousticLayer) else
                  (self.mass_density, self.mass_density * self.speed_of_sound ** 2) if one.material is None else
                  one.material.effective_fluid(frequency=omega / (2 * np.pi), **gas) for one in self.layers]
        for i, one in enumerate(self.layers):
            if isinstance(one, AcousticSheet):
                parts.append(one)
            elif isinstance(one, PerforatedPlate):
                where = f"layers[{i}]"
                z = layer_impedance(where, one, omega, *gas.values(), stacklevel=4)
                excess = np.zeros((2, 1), dtype=complex)
                for side, j in enumerate((i - 1, i + 1)):
                    if 0 <= j < len(fluids) and fluids[j] is not None and self.layers[j].material is not None:
                        excess[side] = fluids[j][0] - self.mass_density
                parts.append(z + absorber_contact(where, one, omega, self.mass_density, excess))
            else:
                parts.append((*fluids[i], one.thickness))

        def matrices(tangential):
            t = np.atleast_1d(np.asarray(tangential, dtype=float))
            a, b, c, d, scale = np.ones_like(t, complex), np.zeros_like(t, complex), np.zeros_like(t, complex), np.ones_like(t, complex), np.zeros_like(t)
            for part in parts:
                if isinstance(part, tuple):
                    rho, bulk, thick = part
                    q = np.sqrt(omega ** 2 * rho / bulk - t ** 2 + 0j)
                    q = np.where(q.imag < 0, -q, q)
                    decay = q.imag * thick
                    shrink = np.exp(-decay)                                # cos and sin times it stay finite in a thick layer
                    ahead, behind = np.exp(1j * q.real * thick) * shrink ** 2, np.exp(-1j * q.real * thick)
                    cos = (ahead + behind) / 2
                    near = np.abs(q * thick) < 1e-4
                    over = np.where(near, thick * shrink * (1 - (q * thick) ** 2 / 6), (ahead - behind) / (2j * np.where(near, 1, q)))
                    e, f, g, h = cos, -1j * omega * rho * over, -1j * q ** 2 / (omega * rho) * over, cos
                    scale = scale + decay
                else:
                    z = _sheet_impedance(part, omega, wave, t) if isinstance(part, AcousticSheet) else part
                    e, f, g, h = 1.0, z, 0.0, 1.0
                a, b, c, d = a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h
            return a, b, c, d, scale
        matrices.wave, matrices.omega = wave, omega
        return matrices

    def _wall(self, frequency):
        """What gives (p, v) at the front of the stack on a hard wall, up to a common factor, at tangential wavenumbers. Their ratio is not
        formed: gas on the wall has v = 0 where the wave runs along it, and p = 0 at a quarter wave of a layer without losses."""
        if not isinstance(self.layers[-1], AcousticLayer):
            raise ValueError("the last of layers must be an AcousticLayer: a sheet that lies on the hard wall does nothing")
        at = self._at(frequency)

        def front(tangential):
            a, _b, c, _d, _scale = at(tangential)
            size = np.hypot(np.abs(a), np.abs(c) * self.mass_density * self.speed_of_sound)
            return a / size, c / size
        front.wave, front.omega = at.wave, at.omega
        return front

    def surface_impedance(self, *, frequency, incidence_angle):
        """p / v_n (Pa s/m, complex) at the front of the stack on a hard wall, for sound of ``frequency`` (Hz) at ``incidence_angle`` (rad
        from the normal)."""
        front = self._wall(frequency)
        p, v = front(front.wave * np.sin(_angle("incidence_angle", incidence_angle)))
        if v[0] == 0:
            raise ValueError("the stack does not move at all at this frequency and angle: its surface impedance is infinite")
        return complex(p[0] / v[0])

    def sound_absorption_coefficient(self, *, frequency, incidence_angle):
        """The absorbed share of a plane wave at ``incidence_angle`` (rad) on an endless stack on a hard wall."""
        return float(self._absorbed(self._wall(frequency), np.array([_angle("incidence_angle", incidence_angle)]))[0])

    def _absorbed(self, front, angles):
        cos, zc = np.cos(angles), self.mass_density * self.speed_of_sound
        p, v = front(front.wave * np.sin(angles))
        return 4 * zc * _in_phase(p, v) * cos / np.abs(p * cos + zc * v) ** 2

    def diffuse_absorption_coefficient(self, *, frequency, incidence_angle_limit):
        """The absorbed share of a diffuse field on an endless stack on a hard wall, over the directions up to ``incidence_angle_limit``
        (rad; pi/2 is every one)."""
        front = self._wall(frequency)
        return _average(lambda angles: self._absorbed(front, angles), _angle_limit(incidence_angle_limit))

    def _transmitted(self, frequency):
        """What gives the transmitted share of the power at angles, and with ``loss`` the loss in dB, finite where the share underflows."""
        at, zc = self._at(frequency), self.mass_density * self.speed_of_sound

        def share(angles, loss=False):
            a, b, c, d, scale = at(at.wave * np.sin(angles))
            cos = np.cos(angles)
            amplitude = np.abs(2 * cos / ((a + d) * cos + b * cos ** 2 / zc + c * zc))
            return -20 * (np.log10(amplitude) - scale / np.log(10)) if loss else (amplitude * np.exp(-scale)) ** 2
        return share

    def transmission_loss(self, *, frequency, incidence_angle):
        """Incident over transmitted power (dB) of a plane wave at ``incidence_angle`` (rad) through the endless stack into the same gas."""
        return float(self._transmitted(frequency)(np.array([_angle("incidence_angle", incidence_angle)]), loss=True)[0])

    def diffuse_transmission_loss(self, *, frequency, incidence_angle_limit):
        """The same for a diffuse field over the directions up to ``incidence_angle_limit`` (rad). Tables often stop at 78 degrees; there is
        no default, since a light or an empty double wall depends on it."""
        return float(-10 * np.log10(_average(self._transmitted(frequency), _angle_limit(incidence_angle_limit))))

    def finite_sample_absorption(self, *, frequency, width, length=None, incidence_angle, azimuth_angle=None):
        """Absorption of a sample of ``width`` by ``length`` (m; None: an endless strip), its rim rigid, flush in a rigid baffle, under a plane
        wave at ``incidence_angle`` from the normal and ``azimuth_angle`` from the direction of the width (rad; None on a strip, across which the
        wave travels). Returns a FiniteSampleAbsorption; SampleResolutionWarning when it has not settled."""
        angle = _angle("incidence_angle", incidence_angle)
        if (length is None) != (azimuth_angle is None):
            raise ValueError("give azimuth_angle (rad, from the direction of the width) with a length, and neither for an endless strip, across which the wave travels")
        if azimuth_angle is not None:
            refuse_text("azimuth_angle", azimuth_angle)
        azimuth = 0.0 if azimuth_angle is None else real_scalar(azimuth_angle, "azimuth_angle")
        return self._finite(frequency, width, length, lambda _more: (np.array([angle]), np.array([azimuth]), np.ones(1)))

    def diffuse_finite_sample_absorption(self, *, frequency, width, length):
        """The same in a diffuse field, over every direction: what the edges make of the sample in an ideally diffuse room. Not a prediction
        of a measured value, since rooms are not ideally diffuse."""
        def directions(more):
            wave = 2 * np.pi * frequency / self.speed_of_sound
            size = wave * max(width, length)
            theta, w = _panels(int((10 + size / 3) * more), 1)
            phi, v = _panels(int((6 + size / 4) * more), 1)
            theta, phi = np.meshgrid(theta * np.pi / 2, phi * np.pi / 2, indexing="ij")
            weight = np.outer(w, v) * np.sin(theta) * np.cos(theta)
            return theta.ravel(), phi.ravel(), (weight / weight.sum()).ravel()
        frequency, width, length = _positive("frequency", frequency), _positive("width", width), _positive("length", length)
        return self._finite(frequency, width, length, directions)

    def _finite(self, frequency, width, length, directions):
        front = self._wall(frequency)
        width = _positive("width", width)
        length = None if length is None else _positive("length", length)
        # the quarter keeps the count from stepping where half waves fit a side exactly
        counts = [None if side is None else int(np.ceil(12.25 + 1.5 * front.wave * side / np.pi)) for side in (width, length)]
        finer = [None if n is None else int(np.ceil(1.5 * n)) for n in counts]
        total = finer[0] * (finer[1] or 1)
        if total > MODE_LIMIT:
            raise ValueError(f"the sample is {width:g} by {length or 0:g} m, {front.wave * max(width, length or 0) / (2 * np.pi):.3g} wavelengths: it needs {total:,} modes, above "
                             f"{MODE_LIMIT:,}. The edges matter little on a sample that large; use diffuse_absorption_coefficient")
        opening = _Opening(front.wave, width, length, finer)
        first = self._sample(front, opening, counts, directions(1.0))
        value, estimate = self._sample(front, opening, finer, directions(1.5))
        change = abs(value - first[0]) / abs(value) if value else 0.0
        if not change <= SAMPLE_TOLERANCE:
            warnings.warn(f"the finite-sample absorption moved by {change:.1e} of itself, over {SAMPLE_TOLERANCE:.0e}, when the modes and angles were raised "
                          f"by half to {total:,} modes: it has not settled", SampleResolutionWarning, stacklevel=3)
        return FiniteSampleAbsorption(value, estimate, total, change)

    def _sample(self, front, opening, counts, directions):
        """(modal, Thomasson's) value, averaged over the (angle, azimuth, weight) of ``directions``."""
        theta, phi, weight = directions
        zc, wave = self.mass_density * self.speed_of_sound, front.wave
        kx, ky = wave * np.sin(theta) * np.cos(phi), wave * np.sin(theta) * np.sin(phi)
        radiates, area = -1j * front.omega * self.mass_density, opening.width * (opening.length or 1.0)
        absorbed = np.zeros(len(theta))
        for odd_x in (0, 1):                                               # modes of different parity are not coupled
            m = np.arange(odd_x, counts[0], 2)
            for odd_y in ((0, 1) if counts[1] else (0,)):
                n = np.arange(odd_y, counts[1], 2) if counts[1] else np.zeros(1, dtype=int)
                sizes = np.where(m == 0, 1.0, 0.5) * opening.width
                along, load = np.zeros(1), 2 * _traces(m, opening.width, kx)[:, None]
                if counts[1]:
                    sizes = np.outer(sizes, np.where(n == 0, 1.0, 0.5) * opening.length)
                    along, load = n * np.pi / opening.length, load * _traces(n, opening.length, ky)[None]
                sizes, load = sizes.ravel(), load.reshape(-1, len(theta))
                pressure, velocity = front(np.hypot((m * np.pi / opening.width)[:, None], along[None]).ravel())
                coupling = radiates * opening.coupling(odd_x, odd_y, (len(m), len(n)))
                # p N + R v = load with p and v of each mode in the ratio of the layers
                size = np.linalg.solve(np.diag(sizes * pressure) + coupling * velocity[None, :], load)
                absorbed += 0.5 * (_in_phase(pressure, velocity) * sizes) @ np.abs(size) ** 2
        modal = absorbed / (area * np.cos(theta) / (2 * zc))
        p, v = front(wave * np.sin(theta))
        trial = 4 * _in_phase(p, v) * zc / np.abs(p + v * radiates * opening.forced(kx, ky)) ** 2 / np.cos(theta)
        return float(weight @ modal), float(weight @ trial)


def _average(share, limit):
    """The mean of share(angles) over a diffuse field up to ``limit``. The sharp peaks of an empty cavity are looked for first, so that
    the quadrature does not step over them; a value that has not converged is refused."""
    def of(s):                                                             # s = sin^2: the weight 2 sin cos d theta is ds
        return float(share(np.arcsin(np.sqrt(np.atleast_1d(s))))[0])
    top = np.sin(limit) ** 2
    grid = np.linspace(0, top, 4001)[1:-1]
    values = share(np.arcsin(np.sqrt(grid)))
    cuts = {0.0, top}
    for j in np.flatnonzero((values[1:-1] >= values[:-2]) & (values[1:-1] > values[2:])) + 1:
        found = minimize_scalar(lambda s: -of(s), bounds=(grid[j - 1], grid[j + 1]), method="bounded", options=dict(xatol=1e-13))
        cuts.update((grid[j - 1], float(found.x), grid[j + 1]))
    cuts, total, error = sorted(cuts), 0.0, 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                                    # the error below decides
        for low, high in zip(cuts[:-1], cuts[1:]):
            value, off = quad(of, low, high, limit=400, epsabs=0.0, epsrel=1e-8)
            total, error = total + value, error + off
    if not np.isfinite(total) or error > AVERAGE_TOLERANCE * abs(total):
        raise ValueError(f"the average over the angles did not converge (relative error {error / max(abs(total), 1e-300):.1e}, at most {AVERAGE_TOLERANCE:.0e}): the stack has "
                         "resonances too sharp to add up; give its layers their losses")
    return total / top
