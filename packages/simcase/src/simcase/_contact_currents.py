# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-CONTACT-WITHOUT-AREA`` for the kinds whose current is not that of a plain conduction: what each of them hands to the one
judgement of ``contact_without_area``, the conductivity of every cell and the current density in it.

- **Electroquasistatic.** At one frequency a cell conducts |sigma - i omega eps| and its current is a phasor. In time the current of a
  step is conduction and displacement together and the cell conducts sigma + eps/step; at the first instant it is the charge and eps.
- **The section of a duct with a liquid metal.** The current density holds u x B. It can go round without a terminal.
- **Electrochemistry.** The electrolyte, whose current holds the diffusion of its ions, and the solid of the porous electrodes apart.

A solve that failed to converge, or refused, never gets here. The answers are only read."""
from __future__ import annotations

import numpy as np

from . import contact_without_area as contact

#: the instants of a history that are looked at are the first ones, those with a number that is a power of two, and the last
#: one; of these, the ones that move less than this part of the most that one of them moves are left out. Beside them, for every
#: terminal, the one in which it moves its largest charge: a voltage may be on between the others only
IDLE_STEP = 0.01


class _Largest:
    """The instant in which each terminal moves its largest charge, with what it is judged by."""

    def __init__(self, contacts, terminals):
        self.most, self.held, self.touching = dict.fromkeys(terminals, 0.0), {}, {}
        # the net current of a terminal is a sum over the cells that hold its nodes: size times the gradients of those corners, times J
        cofactors, factor = contacts._gradients()
        for name, nodes in terminals.items():
            of = np.zeros(contacts.n, dtype=bool)
            of[np.ravel(nodes)] = True
            on = of[contacts.cells]
            cells = np.flatnonzero(on.any(axis=1))
            on, after = on[cells].astype(float), cofactors[cells]
            self.touching[name] = cells, np.einsum("ta,tad->td", on[:, 1:] - on[:, :1], after) * factor[cells]

    def see(self, k, step, conductivity, density) -> float:
        """C, or C/m: the largest charge that a terminal moves in the instant ``k`` of the length ``step``."""
        moved = {name: abs(float(np.vdot(weights, density[cells]))) * step for name, (cells, weights) in self.touching.items()}
        for name, charge in moved.items():
            if charge > self.most[name]:
                self.most[name], self.held[name] = charge, (k, conductivity, density)
        return max(moved.values(), default=0.0)

    def instants(self) -> dict:
        """``{k: (conductivity, current density)}``, without the terminals that carry next to nothing at any time."""
        floor = contact.IDLE * max(self.most.values(), default=0.0)
        return {k: case for name, (k, *case) in self.held.items() if self.most[name] > floor}


def _worst(doc, contacts, cases, terminals, when, **more):
    """Tell the contact of the largest share among ``cases``, ``(label, conductivity, current density)``; ``when(label)`` names the one."""
    found, label = None, None
    for name, conductivity, density in cases:
        if contacts.none(conductivity, terminals, more.get("skip")):
            continue
        share = contacts.weight(conductivity, density(), terminals, **more)
        if share is not None and (found is None or share[0] > found[0]):
            found, label = share, name
    if found is not None:
        contact._tell(doc, found, when(label))


def _swept(mesh, axisymmetric):
    """(M, 1) what a cell's current density is multiplied by: the way around the axis at its middle, or 1."""
    if not axisymmetric:
        return 1.0
    return 2.0 * np.pi * np.asarray(mesh.nodes, dtype=float)[np.asarray(mesh.triangles), 0].mean(axis=1)[:, None]


def _cells(mesh, table):
    """(M,) the value of each cell's region."""
    return np.array([table[name] for name in mesh.region_names])[np.asarray(mesh.regions)]


def _terminals(arguments):
    return {name: np.asarray(nodes) for name, (nodes, _volts) in arguments["conductors"].items()}


def flag_harmonic(doc, result) -> None:
    """Of an electroquasistatic ``result`` at one or more frequencies."""
    from scipy.constants import epsilon_0
    a, mesh = result.solver_arguments, result.mesh
    sigma, eps = _cells(mesh, a["electrical_conductivity"]), _cells(mesh, a["relative_permittivity"]) * epsilon_0
    around = _swept(mesh, result.axisymmetric)
    cases = [(f, np.abs(sigma - 2j * np.pi * f * eps), lambda s=s: np.asarray(s.current_density) * around)
             for f, s in zip(np.asarray(result.frequency, dtype=float).tolist(), result.solved)]
    many = len(cases) > 1
    _worst(doc, contact.Contacts(mesh), cases, _terminals(a), lambda f: f". Of the frequencies it is worst at {f:.4g} Hz" if many else "")


class Steps:
    """What passes in the steps of a transient electroquasistatic solve: ``watch`` takes them from the solver (its ``on_step``) as they come."""

    def __init__(self, mesh, arguments):
        from scipy.constants import epsilon_0
        self.mesh, self.terminals = mesh, _terminals(arguments)
        self.sigma = _cells(mesh, arguments["electrical_conductivity"]).astype(float)
        self.eps = _cells(mesh, arguments["relative_permittivity"]).real * epsilon_0
        self.around = _swept(mesh, arguments.get("coordinate_system") == "axisymmetric")
        self.last, self.contacts, self.largest, self.found = len(arguments["time"]) - 1, None, None, {}

    def watch(self, k, step, density):
        if self.contacts is None:
            self.contacts = contact.Contacts(self.mesh)
        conductivity = self.eps if step is None else self.sigma + self.eps / step
        if self.contacts.none(conductivity, self.terminals):
            return
        if self.largest is None:
            self.largest = _Largest(self.contacts, self.terminals)
        density = density * self.around
        moved = self.largest.see(k, 1.0 if step is None else step, conductivity, density)
        if not k & (k - 1) or k == self.last:
            self.found[k] = moved, self.contacts.weight(conductivity, density, self.terminals)

    def flag(self, doc, time) -> None:
        most = max((moved for moved, _share in self.found.values()), default=0.0)
        told = {k: share for k, (moved, share) in self.found.items() if moved > IDLE_STEP * most}
        for k, case in (self.largest.instants() if self.largest else {}).items():
            if k not in told:
                told[k] = self.found[k][1] if k in self.found else self.contacts.weight(*case, self.terminals)
        told = [(share, k) for k, share in sorted(told.items()) if share is not None]
        if told:
            share, k = max(told, key=lambda one: one[0][0])
            at = f"when the potentials act at {time[0]:.4g} s" if k == 0 else f"from {time[k - 1]:.4g} to {time[k]:.4g} s"
            contact._tell(doc, share, f". Of the instants looked at it is worst {at}")


def flag_duct(doc, mesh, arguments, solved) -> None:
    """Of the section of a duct: terminals are the electrodes, and nothing is asked at a thin wall, which carries current along itself."""
    edges = mesh.boundary_edges
    terminals = {tag: np.unique(edges[tag]) for tag in arguments.get("prescribed_electric_potential") or {}}
    terminals.update({"+".join(group): np.unique(np.concatenate([np.ravel(edges[tag]) for tag in group]))
                      for group in arguments.get("floating_electrodes") or ()})
    walls = [np.ravel(edges[tag]) for tag, s in (arguments.get("wall_sheet_conductance") or {}).items() if s > 0]
    _worst(doc, contact.Contacts(mesh), [(None, _cells(mesh, arguments["electrical_conductivity"]), lambda: np.asarray(solved.current_density))], terminals,
           lambda _label: "", skip=np.unique(np.concatenate(walls)) if walls else None, rounds=True)


def flag_electrochemistry(doc, result) -> None:
    """Of a steady state, or of some instants of a history: the electrolyte, then the solid of the porous electrodes."""
    from scipy.constants import physical_constants
    faraday, gas = (physical_constants[k][0] for k in ("Faraday constant", "molar gas constant"))
    a, mesh, solved = result.solver_arguments, result.mesh, result.solved
    states = getattr(solved, "states", (solved,))
    chosen = [k for k in range(len(states)) if len(states) == 1 or k and (not k & (k - 1) or k == len(states) - 1)]
    triangles = np.asarray(mesh.triangles)
    p = np.asarray(mesh.nodes, dtype=float)[triangles]
    s, t = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    twice = s[:, 0] * t[:, 1] - s[:, 1] * t[:, 0]
    slopes = np.stack([np.stack([t[:, 1], -t[:, 0]], axis=1), np.stack([-s[:, 1], s[:, 0]], axis=1)], axis=1) / twice[:, None, None]

    def gradient(nodal):
        v = np.asarray(nodal, dtype=float)[triangles]
        return np.einsum("tad,ta->td", slopes, v[:, 1:] - v[:, :1])
    porous = a.get("porous_regions") or {}
    factor = _cells(mesh, {r: getattr(porous.get(r), "effective_transport_factor", 1.0) for r in mesh.region_names})
    species = a.get("species") or ()

    def electrolyte(state):
        """``(conductivity, current density)`` of each cell."""
        slope = gradient(state.electric_potential)
        if "electrical_conductivity" in a:                     # an effective value in a porous region already
            kappa = _cells(mesh, a["electrical_conductivity"])
            return kappa, -kappa[:, None] * slope
        kappa, density = np.zeros(len(triangles)), np.zeros((len(triangles), 2))
        for one in species:
            c, d = np.asarray(state.concentration[one.name], dtype=float), factor * one.diffusion_coefficient
            kappa += faraday ** 2 * one.charge_number ** 2 * d * np.maximum(c[triangles].mean(axis=1), 0.0) / (gas * a["temperature"])
            density -= (faraday * one.charge_number * d)[:, None] * gradient(c)
        return kappa, density - kappa[:, None] * slope
    edges = mesh.boundary_edges
    terminals = {tag: np.unique(edges[tag]) for key in ("electrodes", "prescribed_electric_potential", "inward_current_density", "bulk")
                 for tag in a.get(key) or {}}
    time = getattr(solved, "time", None)

    def when(k):
        return "" if time is None else f". Of the instants looked at it is worst at {float(time[k]):.4g} s"
    contacts = contact.Contacts(mesh)

    def judge(answer, ends):
        """``answer(state)`` gives the conductivity and the current density of each cell, or None."""
        cases, largest = {}, None
        for k in chosen if time is None else range(1, len(states)):
            if (case := answer(states[k])) is not None and not contacts.none(case[0], ends):
                if k in chosen:
                    cases[k] = case
                if time is not None:
                    largest = largest or _Largest(contacts, ends)
                    largest.see(k, float(time[k] - time[k - 1]), *case)
        if largest:
            cases.update(largest.instants())
        _worst(doc, contacts, [(k, kappa, lambda density=density: density) for k, (kappa, density) in sorted(cases.items())], ends, when)

    def liquid(state):
        kappa, density = electrolyte(state)
        return (kappa, density) if kappa.min() > 0 else None
    judge(liquid, terminals)
    solid = {r: getattr(porous.get(r), "electrical_conductivity", 0.0) for r in mesh.region_names}
    if any(solid.values()):
        # elsewhere there is no solid: a value so small that it joins nothing and carries nothing
        sigma = _cells(mesh, solid)
        sigma = np.maximum(sigma, sigma.max() * 1e-30)
        inside = sigma > sigma.max() * 1e-29
        judge(lambda state: (sigma, np.where(inside[:, None], -sigma[:, None] * gradient(np.nan_to_num(state.electrode_potential)), 0.0)),
              {tag: np.unique(edges[tag]) for tag in a.get("prescribed_electrode_potential") or {}})
