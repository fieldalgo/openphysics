# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Wall wetting (stage B) and Marangoni flow with a prescribed temperature (stage C) for ``flow.two_phase2d``.

The document side only: reading, checking and converting the keys, the rule for where the interface may meet a
boundary, the affine temperature field, the surface tension range and bound, and the contact-line summary. The
stages are closed (``OPEN_STAGES``) until galerkin's wetting and Marangoni options are in the engine the kind pins,
together with ``capillary_time_step``, and their gates are judged; while closed, ``two_phase2d`` refuses the keys by
name. Nothing here calls the engine.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .diagnostics import DocumentError

#: the stages a document may use; opened by an amendment once the engine has the options and their gates are judged
OPEN_STAGES = frozenset()
#: the engine options any wetting or Marangoni key needs, written in the document
NEEDED_OPTIONS = {"surface_tension_force": "balanced", "redistancing": "p2_closest"}
WETTING_KEYS = ("contact_angle", "slip_length", "wall_velocity")
TEMPERATURE_FORMS = ("uniform_gradient",)
REFUSED_TEMPERATURE_FORMS = {
    "table": "a temperature that changes in time is not taken; the field is fixed",
    "time_table": "a temperature that changes in time is not taken; the field is fixed",
    "result": "a temperature read from another result needs an interpolation rule that is not registered",
    "file": "a temperature read from another result needs an interpolation rule that is not registered",
    "two_layer_cosine": "the two-layer cosine field is not a document form",
    "coupled": "the temperature is prescribed; a coupled heat equation is not solved",
}
#: I-CONTACT-ANGLE-START above this difference between the initial angle and theta_e (rad)
START_ANGLE = math.radians(5.0)
#: W-SURFACE-TENSION-RANGE below this fraction of sigma0
SURFACE_TENSION_FLOOR = 0.5


def _refuse(message, path=None, code="E-CONTRACT"):
    raise DocumentError(message, path=path, code=code)


def _number(value, at, what):
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)):
        _refuse(f"{at}: {what} must be a finite number", at, "E-VALUE-FORM")
    return float(value)


# ----------------------------------------------------------------------------- engine options

def check_options(p, path, why):
    """Refuse a wetting or Marangoni document whose engine options are not written as the engine needs them."""
    for key, want in NEEDED_OPTIONS.items():
        if p.get(key) != want:
            given = "not given" if p.get(key) is None else f"{p.get(key)!r}"
            _refuse(f"{path}.{key}: {why} needs {key} \"{want}\" written in the document ({given}); the kind does "
                    "not change the engine's defaults", f"{path}.{key}")


# ----------------------------------------------------------------------------- stage B: wall wetting

@dataclass(frozen=True)
class Wetting:
    """The engine's arguments of ``wall_wetting``, in SI: the walls passed as slip_walls tags, and the per-tag
    ``navier_slip`` (m), ``wall_velocity`` (m/s) and ``contact_angle`` (rad)."""
    walls: tuple
    navier_slip: dict
    wall_velocity: dict
    contact_angle: dict

    def engine_arguments(self):
        return {"navier_slip": dict(self.navier_slip) or None, "wall_velocity": dict(self.wall_velocity) or None,
                "contact_angle": dict(self.contact_angle) or None}


def wall_wetting(p, path, owners):
    """The ``Wetting`` of ``p["wall_wetting"]`` (values already in SI). ``owners`` maps each boundary name already
    given a condition (prescribed_velocity, slip, symmetry, traction_free) to its key."""
    table = p.get("wall_wetting") or {}
    if not isinstance(table, dict) or not table:
        _refuse(f"{path}.wall_wetting: map wall names to {{contact_angle, slip_length, wall_velocity}}",
                f"{path}.wall_wetting")
    walls, slip, speed, angle = [], {}, {}, {}
    for name, entry in table.items():
        at = f"{path}.wall_wetting.{name}"
        if name in owners:
            _refuse(f"{at}: {name!r} is also in {owners[name]}; a wetting wall is its own condition (zero normal "
                    "velocity)", at)
        if not isinstance(entry, dict) or not any(k in entry for k in WETTING_KEYS):
            _refuse(f"{at}: give at least one of {', '.join(WETTING_KEYS)}", at)
        if "contact_angle" in entry:
            theta = _number(entry["contact_angle"], f"{at}.contact_angle", "contact_angle")
            if not 0.0 < theta < math.pi:
                hint = " (a bare number above pi looks like degrees: write the unit, e.g. \"60 deg\")" \
                    if theta >= math.pi else ""
                _refuse(f"{at}.contact_angle: {theta:g} rad is outside (0, 180 deg){hint}", f"{at}.contact_angle",
                        "E-DOMAIN")
            angle[name] = theta
        if "slip_length" in entry:
            ls = _number(entry["slip_length"], f"{at}.slip_length", "slip_length")
            if not ls > 0:
                _refuse(f"{at}.slip_length: a length > 0 (m)", f"{at}.slip_length", "E-DOMAIN")
            slip[name] = ls
        if "wall_velocity" in entry:
            if "slip_length" not in entry:
                _refuse(f"{at}.wall_velocity: a wall velocity needs a slip_length on the same wall (the engine moves "
                        "the wall through its Navier slip term)", f"{at}.wall_velocity")
            speed[name] = _number(entry["wall_velocity"], f"{at}.wall_velocity", "wall_velocity")
        walls.append(name)
    return Wetting(tuple(walls), slip, speed, angle)


def contour_meets(dofs, edges, phi):
    """True when the zero contour of ``phi`` meets the boundary made of the vertex pairs ``edges``: one of its
    boundary edges has a P2 dof with phi <= 0 (inside) and another with phi > 0. A boundary wholly in one phase does
    not meet it."""
    edges = np.asarray(edges, dtype=np.int64).reshape(-1, 2)
    if not len(edges):
        return False
    index = {tuple(e): k for k, e in enumerate(np.asarray(dofs.edges).tolist())}
    n = len(dofs.coords) - len(dofs.edges)
    mid = np.array([n + index[tuple(sorted(e))] for e in edges.tolist()], dtype=np.int64)
    values = np.stack([phi[edges[:, 0]], phi[mid], phi[edges[:, 1]]], axis=1)
    return bool(np.any(np.any(values <= 0, axis=1) & np.any(values > 0, axis=1)))


#: where the zero contour may meet a boundary: the condition's key -> None (allowed) or the refusal's hint
MEETING_RULES = {
    "contact_angle": None,
    "symmetry": None,
    "prescribed_velocity": None,
    "traction_free": None,
    "slip": "a slip wall without a contact angle is a 90 deg wall: list it in symmetry if it is a symmetry line, or "
            "make it a wall_wetting wall with a contact_angle",
    "wall_wetting": "give the wall a contact_angle (a wetting wall without one has no contact-line rule)",
    "no_slip": "a contact line on a no-slip wall is pinned with an unbounded stress; make the wall a wall_wetting wall "
               "with a contact_angle and a slip_length",
}


def check_meetings(meets, conditions, at):
    """Refuse the first boundary the contour meets whose condition does not allow a contact line. ``meets``: {name:
    bool}; ``conditions``: {name: a key of MEETING_RULES}."""
    for name in sorted(meets):
        if not meets[name]:
            continue
        hint = MEETING_RULES[conditions[name]]
        if hint is not None:
            _refuse(f"{at}: the initial interface meets boundary {name!r} ({conditions[name].replace('_', '-')}); "
                    f"{hint}", at)


def tangent_axis(nodes, edges):
    """0 when the straight wall made of ``edges`` runs along x, 1 along y."""
    ends = np.asarray(nodes, dtype=float)[np.asarray(edges, dtype=np.int64).reshape(-1, 2)]
    d = np.abs(ends[:, 1] - ends[:, 0]).sum(axis=0)
    return int(d[1] > d[0])


@dataclass(frozen=True)
class ContactHistory:
    """Per wall, per kept instant: the contact points ordered along the wall's tangent, their count, the angles
    theta_h (rad, through the inside phase), theta_h - theta_e and the spread (half the distance between the
    outermost two points; None with fewer than two)."""
    points: dict
    counts: dict
    angles: dict
    errors: dict
    spread: dict

    def largest_final_error(self):
        """{wall: (largest |theta_h - theta_e| at the last instant or None, its signed value)}."""
        out = {}
        for wall, errors in self.errors.items():
            last = errors[-1]
            if not last:
                out[wall] = (None, None)
            else:
                k = int(np.argmax(np.abs(last)))
                out[wall] = (abs(last[k]), last[k])
        return out


def contact_history(contact_lines, kept, angles, axes):
    """The ``ContactHistory`` of the engine's ``contact_lines`` (per time {tag: (((x, y), theta_h), ...)}) at the
    kept instants, for the walls with a contact angle ``angles`` {tag: theta_e} whose tangent axes are ``axes``."""
    points, counts, theta, errors, spread = ({w: [] for w in angles} for _ in range(5))
    for k in kept:
        at = contact_lines[k] if k < len(contact_lines) else {}
        for wall, theta_e in angles.items():
            found = sorted(at.get(wall, ()), key=lambda item: float(item[0][axes[wall]]))
            xy = [(float(pt[0]), float(pt[1])) for pt, _a in found]
            th = [float(a) for _pt, a in found]
            points[wall].append(xy)
            counts[wall].append(len(xy))
            theta[wall].append(th)
            errors[wall].append([a - theta_e for a in th])
            spread[wall].append(None if len(xy) < 2 else 0.5 * (xy[-1][axes[wall]] - xy[0][axes[wall]]))
    return ContactHistory(points, counts, theta, errors, spread)


def contact_changes(counts, time):
    """``[(step, t, before, after)]`` for each kept instant whose contact-point count differs from the previous."""
    return [(k, float(time[k]), int(counts[k - 1]), int(counts[k])) for k in range(1, len(counts))
            if counts[k] != counts[k - 1]]


def start_angle_note(theta0, theta_e):
    """True when the initial angle differs from theta_e by more than START_ANGLE (I-CONTACT-ANGLE-START)."""
    return abs(theta0 - theta_e) > START_ANGLE


# ----------------------------------------------------------------------------- stage C: Marangoni flow

@dataclass(frozen=True)
class Marangoni:
    """sigma(T) = sigma0 + derivative (T - reference_temperature), with the affine T(x, y) = value + (gradient[0]
    (x - point[0]) + gradient[1] (y - point[1])), in SI."""
    sigma0: float
    derivative: float
    reference_temperature: float
    point: tuple
    value: float
    gradient: tuple

    def temperature(self):
        """The engine's callback (x, y, t) -> K: exactly ``T0 + (gx*(x - x0) + gy*(y - y0))``."""
        x0, y0 = self.point
        gx, gy = self.gradient
        t0 = self.value

        def field(x, y, t):
            return t0 + (gx * (x - x0) + gy * (y - y0))
        return field

    def sigma_at(self, nodes):
        nodes = np.asarray(nodes, dtype=float)
        return self.sigma0 + self.derivative * (self.temperature()(nodes[:, 0], nodes[:, 1], 0.0)
                                                - self.reference_temperature)

    def engine_arguments(self):
        return {"surface_tension": self.sigma0, "surface_tension_temperature_derivative": self.derivative,
                "reference_temperature": self.reference_temperature, "temperature": self.temperature()}


def marangoni(p, path):
    """The ``Marangoni`` of ``p`` (values in SI), or None for a constant surface tension (a number)."""
    st = p.get("surface_tension")
    at = f"{path}.surface_tension"
    if not isinstance(st, dict):
        if p.get("temperature") is not None:
            _refuse(f"{path}.temperature: a temperature field needs surface_tension as {{value, "
                    "temperature_derivative, reference_temperature}}", f"{at}.temperature_derivative",
                    "E-KEY-MISSING")
        return None
    for key in ("value", "temperature_derivative", "reference_temperature"):
        if st.get(key) is None:
            _refuse(f"{at}.{key}: a temperature-dependent surface tension takes value, temperature_derivative and "
                    "reference_temperature together", f"{at}.{key}", "E-KEY-MISSING")
    sigma0 = _number(st["value"], f"{at}.value", "surface_tension")
    if not sigma0 >= 0:
        _refuse(f"{at}.value: a finite number >= 0 (N/m)", f"{at}.value", "E-DOMAIN")
    derivative = _number(st["temperature_derivative"], f"{at}.temperature_derivative", "temperature_derivative")
    t_ref = _number(st["reference_temperature"], f"{at}.reference_temperature", "reference_temperature")
    if not t_ref > 0:
        _refuse(f"{at}.reference_temperature: an absolute temperature > 0 K", f"{at}.reference_temperature",
                "E-TEMPERATURE-NONPOSITIVE")
    field = p.get("temperature")
    if field is None:
        _refuse(f"{path}.temperature: a temperature-dependent surface tension needs the temperature field",
                f"{path}.temperature", "E-KEY-MISSING")
    if not isinstance(field, dict) or len(field) != 1:
        _refuse(f"{path}.temperature: give exactly one form, {{\"uniform_gradient\": {{point, value, gradient}}}}",
                f"{path}.temperature")
    (form, spec), = field.items()
    if form in REFUSED_TEMPERATURE_FORMS:
        _refuse(f"{path}.temperature.{form}: {REFUSED_TEMPERATURE_FORMS[form]}", f"{path}.temperature.{form}")
    if form not in TEMPERATURE_FORMS:
        _refuse(f"{path}.temperature.{form}: the form is uniform_gradient", f"{path}.temperature.{form}")
    fat = f"{path}.temperature.{form}"
    for key in ("point", "value", "gradient"):
        if not isinstance(spec, dict) or spec.get(key) is None:
            _refuse(f"{fat}.{key}: uniform_gradient takes point, value and gradient", f"{fat}.{key}", "E-KEY-MISSING")
    point = tuple(_number(c, f"{fat}.point", "point") for c in spec["point"])
    gradient = tuple(_number(c, f"{fat}.gradient", "gradient") for c in spec["gradient"])
    if len(point) != 2 or len(gradient) != 2:
        _refuse(f"{fat}: point and gradient are 2-vectors", fat, "E-VALUE-FORM")
    value = _number(spec["value"], f"{fat}.value", "value")
    if not value > 0:
        _refuse(f"{fat}.value: an absolute temperature > 0 K", f"{fat}.value", "E-TEMPERATURE-NONPOSITIVE")
    return Marangoni(sigma0, derivative, t_ref, point, value, gradient)


@dataclass(frozen=True)
class SurfaceTensionRange:
    """sigma(T) over the mesh vertices: its smallest and largest, and where."""
    smallest: float
    largest: float
    at_smallest: tuple
    at_largest: tuple


def surface_tension_range(m, nodes, path):
    """The ``SurfaceTensionRange`` of ``m`` on the mesh vertices ``nodes``. T is affine, so on the mesh polygon the
    extremes of sigma(T) are at vertices; refuses sigma <= 0 at any vertex (E-DOMAIN), stricter than the engine,
    which refuses a step only where sigma <= 0 in the band."""
    nodes = np.asarray(nodes, dtype=float)
    sigma = m.sigma_at(nodes)
    lo, hi = int(np.argmin(sigma)), int(np.argmax(sigma))
    if not sigma[lo] > 0:
        t_lo = float(m.temperature()(nodes[lo, 0], nodes[lo, 1], 0.0))
        at = f"{path}.surface_tension"
        _refuse(f"{at}: sigma(T) = {sigma[lo]:.6g} N/m <= 0 at the mesh vertex ({nodes[lo, 0]:.6g}, "
                f"{nodes[lo, 1]:.6g}) m, where T = {t_lo:.6g} K; the surface tension must stay positive on the whole "
                "domain (checked at every vertex before the solve)", at, "E-DOMAIN")
    return SurfaceTensionRange(float(sigma[lo]), float(sigma[hi]), tuple(map(float, nodes[lo])),
                               tuple(map(float, nodes[hi])))


def surface_tension_low(m, found):
    """True for W-SURFACE-TENSION-RANGE: the smallest vertex sigma below SURFACE_TENSION_FLOOR sigma0."""
    return found.smallest < SURFACE_TENSION_FLOOR * m.sigma0


def marangoni_bound(rho_inside, rho_outside, h, found):
    """The explicit capillary bound with the largest vertex sigma(T): sqrt(rho_mean h^3 / (2 pi sigma_max))."""
    from .two_phase2d import capillary_bound
    return capillary_bound(rho_inside, rho_outside, h, found.largest)
