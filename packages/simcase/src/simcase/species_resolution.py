# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONCENTRATION-LAYER`` and ``W-CONCENTRATION-RANGE`` of ``species.transport2d``: a solve that converges and closes its
balance with a mesh, or a step, that cannot hold the concentration.

**Layer** (steady). A fast reaction confines the change of a concentration to a layer of thickness sqrt(D/k), and a flow against
a held value to one of D/u. An element is straight, so where it is as thick as the layer the concentration and the total rate are
wrong. In an element of a steady solve ``D lap(c) = u.grad(c) - R`` says how much c should bend and the element does not:
|u.grad(c) - R| h^2/(8 D), with h/(2 |u|) in place of h^2/(8 D) where the flow is the faster. For c alone and no flow it is
(h sqrt(k/D))^2/8 of c.

**Range.** Diffusion, flow and consumption give no concentration above the highest of the prescribed, bulk and initial ones, and
diffusion, flow and production none below the lowest. Linear elements with a flow, or with a short step, can."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

LAYER, RANGE = "W-CONCENTRATION-LAYER", "W-CONCENTRATION-RANGE"
#: the missing bend over the largest concentration above which it is reported
BEND_LIMIT = 0.065
#: the bend the advised element size aims at
ADVISED = 0.02
#: how far outside the given concentrations, over the span of them and the solution, is reported (the heat documents' choice)
RANGE_LIMIT = 0.01
#: and over the largest concentration: a uniform concentration leaves its value by rounding only
ROUNDING = 1e-6


def bends(mesh, concentration, diffusivity, production, velocity=None):
    """(M,) the bend, mol/m^3, that each linear element of a steady ``concentration`` (N,) leaves out, and (M,) the element's
    size along the gradient, m. ``diffusivity``: (M,) m^2/s; ``production``: (M, k) the net volume rate at k points of each
    element, the largest of which counts; ``velocity``: (M, 2) or None."""
    x, t = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=int)
    c, corners = np.asarray(concentration, dtype=float)[t], x[t]
    sides = corners[:, 1:] - corners[:, :1]
    gradient = np.linalg.solve(sides, (c[:, 1:] - c[:, :1])[..., None])[..., 0]
    steep, across = np.linalg.norm(gradient, axis=1), np.ptp(c, axis=1)
    size = np.sqrt(np.abs(np.linalg.det(sides)))                       # of an element without a gradient
    np.divide(across, steep, out=size, where=across > 1e-9 * np.abs(concentration).max(initial=0.0))
    held = size ** 2 / (8.0 * diffusivity)
    carried = np.zeros(len(t))
    if velocity is not None:
        carried = np.einsum("ei,ei->e", velocity, gradient)
        speed = np.linalg.norm(velocity, axis=1)
        held = np.minimum(held, np.divide(size, 2.0 * speed, out=np.full(len(t), np.inf), where=speed > 0))
    return np.abs(carried[:, None] - production).max(axis=1) * held, size


def _production(reactions, rates, name):
    """The net volume rate of the species ``name`` in ``rates`` (reactions, ...)."""
    out = np.zeros(np.shape(rates)[1:])
    for reaction, rate in zip(reactions, rates, strict=True):
        out = out + reaction.stoichiometry.get(name, 0) * rate
    return out


def _by_element(value, mesh):
    if isinstance(value, Mapping):
        return np.array([float(value[r]) for r in mesh.region_names])[np.asarray(mesh.regions, dtype=int)]
    return np.full(len(mesh.triangles), float(value))


def layer_note(result, path):
    """``W-CONCENTRATION-LAYER`` of a steady run's worst element, or None. The species share one scale, the largest concentration
    of all: one that is small beside it can be off by more."""
    from physmat.units import Diagnostic
    if result.transient:
        return None
    mesh, given, solved = result.mesh, result.solver_arguments, result.final
    t = np.asarray(mesh.triangles, dtype=int)
    velocity = given["advection_velocity"]
    if velocity is not None and result.flow is None:
        velocity = np.broadcast_to(np.asarray(velocity, dtype=float), (len(t), 2))
    elif velocity is not None:
        velocity = np.asarray(result.flow.solved.velocity, dtype=float)[t].mean(axis=1)       # P2: the corners come first
    scale = max(float(np.abs(c).max()) for c in result.concentration.values())
    worst = (BEND_LIMIT * scale, None)
    for species in given["species"]:
        name = species.name
        diffusivity = _by_element(species.diffusion_coefficient, mesh)
        rates = _production(given["reactions"], np.asarray(solved.reaction_rate)[:, t], name) if given["reactions"] else np.zeros(t.shape)
        bend, size = bends(mesh, result.concentration[name], diffusivity, rates, velocity)
        at = int(np.argmax(bend))
        if bend[at] > worst[0]:
            speed = 0.0 if velocity is None else float(np.linalg.norm(velocity[at]))
            worst = (float(bend[at]), (name, at, float(size[at]), float(diffusivity[at]), speed))
    if worst[1] is None:
        return None
    bend, (name, at, size, diffusivity, speed) = worst
    x, y = np.asarray(mesh.nodes, dtype=float)[t[at]].mean(axis=0)
    share = bend / scale
    advised = size * (ADVISED / share) ** 0.5
    if speed * size > 4.0 * diffusivity:                  # the flow's own layer, D/u, is far thinner than the element
        advised = min(advised, (8.0 * ADVISED) ** 0.5 * diffusivity / speed)
    return Diagnostic(LAYER, f"{path}.species.{name}", (
        f"the concentration of {name!r} changes within a layer that the mesh does not hold: near ({x:.4g}, {y:.4g}) m reaction or flow bends it by "
        f"{100 * share:.2g} % of the largest concentration within one element ({size:.3g} m long there), and a linear element is straight. "
        "Concentrations and total rates can be off by about as much or more, although the balance closes. Use elements of about "
        f"{advised:.2g} m there"))


def _given(result, name):
    """The prescribed, bulk and initial concentrations of a species."""
    given = result.solver_arguments
    found = [per[name] for per in (given["prescribed_concentration"] or {}).values() if name in per]
    found += [per[name].bulk_concentration for per in (given["mass_transfer"] or {}).values()
              if name in per and per[name].mass_transfer_coefficient > 0]
    if result.transient:
        found.append(given["initial_concentration"][name])
    return [float(v) for v in found]


def range_notes(result, path):
    """``W-CONCENTRATION-RANGE`` of each species that leaves the range of its given concentrations on a side where nothing makes or
    uses it. Where W-NEGATIVE-CONCENTRATION tells of the species, the low side is left to it."""
    from galerkin.species_transport import NEGATIVE_CONCENTRATION_TOLERANCE
    from physmat.units import Diagnostic
    given, notes = result.solver_arguments, []
    states = result.solved.states if result.transient else (result.solved,)
    reactions = [*given["reactions"], *(r for rs in (given["surface_reactions"] or {}).values() for r in rs)]
    rounding = 64 * np.finfo(float).eps * max(float(np.abs(c).max(initial=0.0)) for s in states for c in s.concentration.values())
    for species in given["species"]:
        name, limits = species.name, _given(result, species.name)
        if not limits:
            continue
        signs = [r.stoichiometry.get(name, 0) * way for r in reactions for way in ((1, -1) if r.reverse_rate_constant is not None else (1,))]
        signs += [per[name] for per in (given["inward_species_flux"] or {}).values() if name in per]
        c = np.array([np.asarray(s.concentration[name], dtype=float) for s in states])
        lowest, highest = min(limits), max(limits)
        span = max(float(c.max()), highest) - min(float(c.min()), lowest)
        sides = []
        if max(signs, default=0) <= 0:
            sides.append((float(c.max()) - highest, "above", "highest", highest, int(np.argmax(c.max(axis=1))), float(c.max()), "source"))
        negative = c.min() < -max(NEGATIVE_CONCENTRATION_TOLERANCE * float(np.abs(c).max()), rounding)      # the engine's own rule
        if min(signs, default=0) >= 0 and not negative:
            sides.append((lowest - float(c.min()), "below", "lowest", lowest, int(np.argmin(c.min(axis=1))), float(c.min()), "sink"))
        off, side, end, limit, state, reached, cause = max(sides, default=(0.0, *[None] * 6), key=lambda s: s[0])
        if not off > max(RANGE_LIMIT * span, ROUNDING * float(np.abs(c).max())):
            continue
        when = f" at t = {float(result.solved.time[state]):.6g} s" if result.transient else ""
        cure = "smaller elements where it changes" + (", or longer steps if it has only begun to spread" if result.transient else "")
        notes.append(Diagnostic(RANGE, f"{path}.species.{name}", (
            f"the concentration of {name!r} reaches {reached:.6g} mol/m^3{when}, {off:.3g} {side} the {end} prescribed, bulk or initial one "
            f"({limit:.6g}), which diffusion and flow cannot give without a {cause}: the mesh does not hold its change, and values near it are off "
            f"by about as much. Use {cure}")))
    return notes
