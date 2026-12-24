# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-TIME-STEP`` and ``W-TRANSIENT-OVERSHOOT`` of the transient porous-media documents (``simcase.porous2d``).

Both read the solved history alone. **Long steps**: ``time_step_error`` estimates the time error of the fluid volume and of
the pressure from neighbouring steps. A load on a Biot skeleton raises the pressure at once, which is no rate; the fluid
content ``zeta = alpha div u + S p`` does not jump, so there its error over ``S + alpha^2 / M`` stands for the pressure's (M the
drained uniaxial modulus). **A step too short for the elements**: beside a drained face the pressure then leaves the values
it can take. In Darcy flow without a source these lie between the initial and the prescribed ones. In a Biot skeleton the pressure may rise
(Mandel-Cryer), so the step is measured against the elements on the drained face: a sudden difference of pressure there leaves
``0.35 / (1 + 5 r)`` of itself as the error beside the face, r the step over ``h^2 / (2 c)`` (fitted to finer meshes of columns, two
layers and strip footings).
"""
from __future__ import annotations

import math

import numpy as np

from .time_step_error import time_error

#: the estimated time error, over the quantity's range, above which W-TIME-STEP is given
STEP_ERROR = 0.04
#: a prescribed value, load or flux that changes by more than this part of its range in one step changes suddenly
SUDDEN = 0.5
#: what the named step aims at
STEP_AIM = 0.01
#: the part of the pressure's range beyond what it can take above which W-TRANSIENT-OVERSHOOT is given
OVERSHOOT = 0.02
#: the same in a Biot run, by the fitted error: a step below about 0.7 of h^2 / (2 c)
OVERSHOOT_BIOT = 0.08
#: a first step of this many h^2/c does not overshoot; h the height of an element on a drained face, c its diffusivity
STEP_PER_CELL = 0.5


#: the two quantities judged for long steps
VOLUME, PRESSURE = "fluid volume that has moved", "pore pressure (root mean square)"


def _table(mesh, value, convert=float):
    """(M,) a property per triangle; ``value`` is one number or ``{region: value}``."""
    if isinstance(value, dict):
        return np.array([convert(value[n]) for n in mesh.region_names])[np.asarray(mesh.regions)]
    return np.full(len(mesh.triangles), convert(value))


def _smallest(k):
    return float(np.linalg.eigvalsh(k)[0]) if np.ndim(k) else float(k)


class _Run:
    """The arrays that the two checks share."""

    def __init__(self, result):
        a, mesh = result.solver_arguments, result.mesh
        self.time, self.solved, self.given = np.asarray(result.time, dtype=float), result.solved, a
        self.nodes, self.triangles, self.mesh = np.asarray(mesh.nodes), np.asarray(mesh.triangles), mesh
        corners = self.nodes[self.triangles]
        one, two = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
        self.area = np.abs(one[:, 0] * two[:, 1] - one[:, 1] * two[:, 0]) / 2
        self.biot = "biot_coefficient" in a
        self.capacity = _table(mesh, a["storage_coefficient"])
        if self.biot:
            e, nu = _table(mesh, a["youngs_modulus"]), _table(mesh, a["poisson_ratio"])
            modulus = e * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
            self.capacity = self.capacity + _table(mesh, a["biot_coefficient"]) ** 2 / modulus
        self.conductance = _table(mesh, a["permeability"], _smallest) / _table(mesh, a["dynamic_viscosity"])
        self.pressure = np.asarray(result.pore_pressure)
        self.mean = self.pressure[:, self.triangles].mean(axis=2)
        self.content = np.asarray(self.solved.fluid_content) if self.biot else self.capacity * self.mean
        later = self.pressure[1:]
        self.span = max(later.max(), self.pressure[0].max()) - min(later.min(), self.pressure[0].min(), 0.0)

    def held(self):
        """{tag: the prescribed pressures (S,)}; index 0 as at the first time."""
        return {tag: np.array([v(t) for t in self.time]) if callable(v) else np.full(len(self.time), float(v))
                for tag, v in self.given["prescribed_pore_pressure"].items()}

    def faces(self):
        """``(triangles with an edge on a drained face, their heights over it)``."""
        edges = [np.sort(np.asarray(self.mesh.boundary_edges[tag]), axis=1) for tag in self.given["prescribed_pore_pressure"]]
        if not edges:
            return np.zeros(0, dtype=int), np.zeros(0)
        n = len(self.nodes)
        wanted = {int(a) * n + int(b) for a, b in np.concatenate(edges)}
        sides = np.sort(np.stack([self.triangles[:, [0, 1]], self.triangles[:, [1, 2]], self.triangles[:, [2, 0]]], axis=1), axis=2)
        on = np.isin(sides[..., 0] * n + sides[..., 1], list(wanted))
        mine, which = np.nonzero(on)
        ends = self.nodes[sides[mine, which]]
        return mine, 2 * self.area[mine] / np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1)


def _shortest(run, faces, heights) -> float:
    """The shortest first step, s, that every element on a drained face takes without an overshoot."""
    return STEP_PER_CELL * float(np.max(heights ** 2 * run.capacity[faces] / run.conductance[faces]))


def step_errors(run):
    """``{quantity: (S,) the estimated size of its time error over its range}``."""
    scheme, out = run.given["time_integration"], {}
    memory = None
    if run.given["prescribed_pore_pressure"] and run.conductance.min() > 0:
        # no slower than the whole body as its most reluctant material, drained at one end
        memory = 4 * float(np.sum(np.ptp(run.nodes, axis=0) ** 2)) * float(run.capacity.max() / run.conductance.min()) / math.pi ** 2
    volume = np.asarray(run.solved.fluid_volume_per_depth, dtype=float)
    moved = np.abs(volume - volume[0]).max()
    if moved > 1e-9 * run.span * float(run.capacity @ run.area):
        out[VOLUME] = np.abs(time_error(run.time, volume, scheme=scheme, memory=memory)) / moved
    if run.span > 0:
        error = time_error(run.time, run.content / run.capacity, scheme=scheme, memory=memory)
        out[PRESSURE] = np.sqrt(error ** 2 @ run.area / run.area.sum()) / run.span
    return out


def _driven(run) -> str:
    """A sentence for a run whose boundary values, loads or fluxes change on the way."""
    given = [v for key in ("prescribed_pore_pressure", "inward_volumetric_flux", "traction", "prescribed_displacement")
             for v in (run.given.get(key) or {}).values()]
    return "The estimate is usually too large where what drives the run changes. " if any(callable(v) for v in given) else ""


def sudden_steps(run):
    """(S,) whether the step that ends at each time brings a sudden change: the first, at which constant values act, and those
    in which a table changes by more than ``SUDDEN`` of its range."""
    out = np.zeros(len(run.time), dtype=bool)
    out[1] = True
    for key in ("prescribed_pore_pressure", "inward_volumetric_flux", "traction", "prescribed_displacement"):
        for value in (run.given.get(key) or {}).values():
            if callable(value):
                v = np.array([np.asarray(value(t), dtype=float).ravel() for t in run.time])
                span = np.ptp(v, axis=0)
                out[1:] |= np.any(np.abs(np.diff(v, axis=0)) > np.where(span > 0, SUDDEN * span, np.inf), axis=1)
    return out


def _first_instant_note(run, errors, k):
    """``I-SUDDEN-CHANGE`` where the amount is right and the pressure is off at the first instants after sudden changes alone."""
    from physmat.units import Diagnostic
    pressure = errors[PRESSURE]
    rest = float(max(np.where(sudden_steps(run), 0.0, pressure).max(), errors.get(VOLUME, pressure * 0).max()))
    return Diagnostic("I-SUDDEN-CHANGE", "study.time", (
        f"at t = {run.time[k]:.4g} s, the first instant after a sudden change, the {PRESSURE} is off by an estimated {pressure[k]:.2g} of its "
        f"range. A shorter step only moves this instant nearer to the change. Everywhere else, and for the {VOLUME}, the estimate "
        f"is at most {rest:.1%}"))


def time_step_note(run):
    """The ``W-TIME-STEP`` diagnostic, its place taken by ``I-SUDDEN-CHANGE`` where shorter steps would not help, or None."""
    from physmat.units import Diagnostic
    errors = step_errors(run)
    if not errors:
        return None
    over = {n: e > STEP_ERROR for n, e in errors.items()}
    if any(o.any() for o in over.values()) and not np.any(over.get(VOLUME, False)) and not np.any(over[PRESSURE] & ~sudden_steps(run)):
        return _first_instant_note(run, errors, int(np.argmax(errors[PRESSURE])))
    name = max(errors, key=lambda k: errors[k].max())
    k, worst = int(np.argmax(errors[name])), float(errors[name].max())
    if not worst > STEP_ERROR:
        return None
    end, step = max(float(e[-1]) for e in errors.values()), float(run.time[k] - run.time[k - 1])
    if end <= STEP_ERROR:
        last = max((int(np.flatnonzero(e > STEP_ERROR)[-1]) for e in errors.values() if np.any(e > STEP_ERROR)))
        when = (f"Only the times up to t = {run.time[last]:.4g} s are off: later the estimate stays below {STEP_ERROR:.1%}, and it is "
                f"{end:.1%} at the last time")
    else:
        when = f"At the last time the estimate is still {end:.1%}"
    faces, heights = run.faces()
    shortest = _shortest(run, faces, heights) if len(faces) else 0.0
    advised = step * STEP_AIM / worst                                # after a sudden change BDF2 is of first order too
    return Diagnostic("W-TIME-STEP", "study.time", (
        f"at t = {run.time[k]:.4g} s the {name} is off by an estimated {worst:.2g} of its range, because the steps are long (this one "
        f"{step:.3g} s), judged from the change of the rate between neighbouring steps. {_driven(run)}{when}. Take steps of about {advised:.2g} s"
        + ("" if end > STEP_ERROR else " there" if run.given["time_integration"] == "backward_euler" else
           " (with 'backward_euler' only the early ones need to be that short)") + ", or compare with a run at half the steps" + (
            f". Elements on the drained faces are too large for steps below {shortest:.2g} s: make them smaller too" if advised < shortest else "")))


def _beyond_darcy(run):
    """(S,) how far the pressure, less the weight of the fluid, leaves the initial and the prescribed values so far."""
    given, gravity = run.given, run.given.get("gravitational_acceleration")
    sources = [given.get("fluid_source_density", 0.0)]
    sources = [float(v) for s in sources for v in (s.values() if isinstance(s, dict) else [s])]
    for v in (given.get("inward_volumetric_flux") or {}).values():
        sources += [float(v(t)) for t in run.time] if callable(v) else [float(v)]
    nodes = run.nodes
    if len(edges := getattr(run.solved, "edges", None) if run.pressure.shape[1] > len(nodes) else ()):
        nodes = np.concatenate([nodes, nodes[np.asarray(edges)].mean(axis=1)])
    weight = np.zeros(len(nodes))
    if gravity is not None:
        density = given["fluid_mass_density"]
        density = set(density.values()) if isinstance(density, dict) else {density}
        if len(density) > 1:
            return np.zeros(len(run.time))
        weight = density.pop() * (nodes @ np.asarray(gravity, dtype=float))
    head = run.pressure - weight
    low, high = [np.full(len(run.time), head[0].min())], [np.full(len(run.time), head[0].max())]
    for tag, values in run.held().items():
        w = weight[np.unique(np.asarray(run.mesh.boundary_edges[tag]))]
        low.append(np.concatenate([[np.inf], values[1:]]) - w.max())
        high.append(np.concatenate([[-np.inf], values[1:]]) - w.min())
    low, high = np.minimum.accumulate(np.min(low, axis=0)), np.maximum.accumulate(np.max(high, axis=0))
    above = head.max(axis=1) - high if max(sources) <= 0 else np.zeros(len(run.time))
    below = low - head.min(axis=1) if min(sources) >= 0 else np.zeros(len(run.time))
    return np.maximum(np.maximum(above, below), 0.0)


def _beyond_biot(run, faces, heights):
    """(S,) at each step: the fitted error beside the drained faces, from the difference of pressure over the elements on them
    that the step brings and the step's length against each element."""
    held = np.isin(run.triangles[faces], np.unique(np.concatenate(
        [np.asarray(run.mesh.boundary_edges[tag]).ravel() for tag in run.given["prescribed_pore_pressure"]])))
    one = held.sum(axis=1) == 2                                     # a triangle in a corner has no node off the faces
    if not one.any():
        return np.zeros(len(run.time))
    mine, held = run.triangles[faces[one]], held[one]
    values = run.pressure[:, mine]
    over = (values * ~held).sum(axis=2) - (values * held).sum(axis=2) / 2
    over[0] = 0.0                                                   # the prescribed values act from the first step on
    needed = STEP_PER_CELL * heights[one] ** 2 * run.capacity[faces[one]] / run.conductance[faces[one]]
    error = np.abs(np.diff(over, axis=0)) * 0.35 / (1 + 5 * np.diff(run.time)[:, None] / needed)
    return np.concatenate([[0.0], error.max(axis=1)])


def overshoot_note(run):
    """The ``W-TRANSIENT-OVERSHOOT`` diagnostic, or None."""
    from physmat.units import Diagnostic
    faces, heights = run.faces()
    if not len(faces) or not run.span > 0:
        return None
    diffusivity = run.conductance[faces] / run.capacity[faces]
    enough, steps = _shortest(run, faces, heights), np.diff(run.time)
    beyond = _beyond_biot(run, faces, heights) if run.biot else _beyond_darcy(run)
    k = int(np.argmax(beyond))
    if not beyond[k] > (OVERSHOOT_BIOT if run.biot else OVERSHOOT) * run.span:
        return None
    step = float(steps[k - 1])
    edge = math.sqrt(step * float(np.min(diffusivity)) / STEP_PER_CELL)
    return Diagnostic("W-TRANSIENT-OVERSHOOT", "study.time", (
        f"at t = {run.time[k]:.4g} s the pore pressure beside a drained face is off by about {beyond[k]:.3g} Pa "
        f"({beyond[k] / run.span:.2g} of its range): the step of {step:.3g} s is too short for the pressure to cross an element there, and it "
        f"passes the values it can take. Take a first step of at least {enough:.2g} s"
        + (" (all steps, with 'bdf2')" if run.given["time_integration"] == "bdf2" else "")
        + f" (h^2 / (2 c), h the height of the elements on the face and c = k / (mu S), S with the skeleton's give), or elements "
        f"at most {edge:.2g} m high there"))


def add_step_notes(doc, result):
    """Append the notes to ``doc`` unless it holds them."""
    run = _Run(result)
    for note in (overshoot_note(run), time_step_note(run)):
        if note is not None and note not in list(doc.diagnostics):
            doc.diagnostics.append(note)
