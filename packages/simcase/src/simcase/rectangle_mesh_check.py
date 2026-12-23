# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.mesh_check`` of the rectangle documents ``thermal.steady2d``, ``mechanics.elasticity2d`` and
``mechanics.thermoelastic2d``: the document solved on a second grid.

The second grid has twice the cells each way, or half of them where twice is above ``TRIANGLE_LIMIT``. Both grids share the
vertices of the coarser one, so nothing is interpolated. The number reported is the CHANGE of the temperature or the
displacement between the two, never an error: with twice the cells it is mostly the error of the document's own grid.
Stresses and heat fluxes are not judged: at the corner of a rectangle where a held side ends they can grow without limit.
``mechanics_mesh_check`` holds the comparison of two displacement fields and the limits;
docs/packages/simcase/mesh_check.md holds the contract. Region documents are refused by name.
"""

from __future__ import annotations

from dataclasses import dataclass
import time

import numpy as np

from . import mechanics_mesh_check as shared
from .diagnostics import DocumentError

KEY = shared.KEY
CODE = shared.CODE
CHANGE_LIMIT, UNSURE_LIMIT, ROUNDING = shared.CHANGE_LIMIT, shared.UNSURE_LIMIT, shared.ROUNDING
TRIANGLE_LIMIT = 200_000
HEAT, ELASTIC, THERMOELASTIC = "thermal.steady2d", "mechanics.elasticity2d", "mechanics.thermoelastic2d"


def _refuse(message, code="E-CONTRACT"):
    raise DocumentError(f"{KEY}: {message}" if code == "E-CONTRACT" else message, path=KEY, code=code)


def asked(doc) -> bool:
    return bool(doc.si is not None and doc.si["results"].get("mesh_check"))


def refuse_regions(doc) -> None:
    """A region document takes no mesh check yet: refused by name, not ignored."""
    if asked(doc):
        _refuse("a region document (mesh.element_size) takes no mesh check yet, only a rectangle with "
                "mesh.subdivision_count does; remove it")


def second_grid(doc) -> shared.SecondGrid:
    """The second grid of a rectangle document that asks for the check, or its refusal at ``results.mesh_check``."""
    nx, ny = (int(n) for n in doc.si["mesh"]["subdivision_count"])
    if 8 * nx * ny <= TRIANGLE_LIMIT:
        return shared.SecondGrid((2 * nx, 2 * ny), False, "")
    why = f"twice {nx} x {ny} cells is above {TRIANGLE_LIMIT} triangles"
    half = (nx // 2, ny // 2)
    if nx % 2 or ny % 2:
        no = f"{nx} x {ny} cells cannot be halved (an odd count)"
    elif min(half) < shared.FEWEST_CELLS:
        no = f"half of {nx} x {ny} cells is too few"
    else:
        try:
            shared.second_document(doc, half)
        except DocumentError as exc:                    # an edge crack that does not lie on the half grid
            no = f"the document does not take {half[0]} x {half[1]} cells ({exc})"
        else:
            return shared.SecondGrid(half, True, why)
    _refuse(f"there is no second grid: {why}, and {no}. Change mesh.subdivision_count, or remove mesh_check", "E-DOMAIN")


def validate(doc) -> None:
    if asked(doc):
        second_grid(doc)


# ----------------------------------------------------------------------------- the comparison

def shared_nodes(cells, crack_steps: int = 0):
    """For each node of the rectangle mesh of ``cells`` cells the same node of the mesh with twice the cells. The nodes run along
    x first; an edge crack of ``crack_steps`` cells appends the copies of its other face, from the mouth to the tip."""
    nx, ny = cells
    i, j = np.meshgrid(np.arange(nx + 1), np.arange(ny + 1))
    same = (2 * j * (2 * nx + 1) + 2 * i).ravel()
    return np.concatenate([same, (2 * nx + 1) * (2 * ny + 1) + 2 * np.arange(crack_steps)])


def temperature_range(fine, prescribed, ambient) -> float:
    """The temperature range (K) of the problem: of the finer solution, the prescribed and the acting ambient temperatures."""
    every = np.concatenate([np.ravel(fine), list(prescribed), list(ambient)])
    return float(every.max() - every.min())


def acting_ambients(p) -> list:
    """The ambient temperatures (K) that exchange heat with a side."""
    from .thermal_nonlinear import natural_coefficient
    out = [float(c["ambient_temperature"]) for c in p.get("convection", {}).values() if c["heat_transfer_coefficient"] > 0]
    out += [float(c["ambient_temperature"]) for c in (p.get("radiation") or {}).values() if c["emissivity"] > 0]
    out += [float(natural_coefficient(c)[1]) for c in (p.get("natural_convection") or {}).values()
            if natural_coefficient(c)[0] > 0]
    return out


def _reaction_change(mesh, reaction, sides, coarse_mesh, coarse) -> float | None:
    """The largest change of a held side's summed reaction over the largest of them; None where all are rounding. A corner
    counts for both its sides."""
    total = lambda m, r, s: np.atleast_1d(np.asarray(r)[np.asarray(m.boundary[s])].sum(axis=0))      # noqa: E731
    fine = {s: total(mesh, reaction, s) for s in sides}
    largest = max((float(np.linalg.norm(v)) for v in fine.values()), default=0.0)
    if largest <= ROUNDING * float(np.abs(reaction).sum()) or largest == 0.0:
        return None
    return max(float(np.linalg.norm(total(coarse_mesh, coarse, s) - fine[s])) for s in sides) / largest


@dataclass(frozen=True)
class Solved:
    """What the check reads of one run: the mesh and the fields, None where the kind has none."""
    mesh: object
    temperature: np.ndarray | None = None
    heat_reaction: np.ndarray | None = None
    displacement: np.ndarray | None = None
    force_reaction: np.ndarray | None = None
    crack_tip: dict | None = None


@dataclass(frozen=True)
class RectangleCheck:
    cells: tuple
    second: shared.SecondGrid
    seconds: float
    temperature_change: float | None = None         # over the range; None: the kind has none
    range: float = 0.0                              # K
    range_floor: float = 0.0
    change: shared.Change | None = None             # of the displacement; None: the kind has none
    floor: float = 0.0                              # m
    heat_rate_change: float | None = None
    force_change: float | None = None
    fixed_by_loads: tuple = ()                      # the reactions that a single held side fixes
    crack: dict | None = None
    kind_limit: int | None = None                   # the kind's own triangle limit

    @property
    def changes(self) -> dict:
        """The judged changes by field, without a field that is rounding."""
        out = {}
        if self.temperature_change is not None and self.range > self.range_floor:
            out["temperature"] = self.temperature_change
        if self.change is not None and self.change.largest > max(self.floor, ROUNDING * self.change.largest_total):
            out["displacement"] = max(self.change.deformation, self.change.total)
        return out

    @property
    def verdict(self) -> str:
        """``speaks_for_<fields>``, ``not_shown``, ``too_coarse`` or ``rounding`` (nothing to compare)."""
        if not self.changes:
            return "rounding"
        worst = max(self.changes.values())
        if worst <= CHANGE_LIMIT:
            return "speaks_for_" + "_and_".join(self.changes)
        return "not_shown" if worst <= UNSURE_LIMIT else "too_coarse"

    @property
    def not_judged(self) -> str:
        names = (["heat fluxes"] if self.temperature_change is not None else []) + (["stresses"] if self.change is not None else [])
        return f"{' and '.join(names)} are not judged"

    @property
    def large(self) -> bool:
        return self.verdict in ("not_shown", "too_coarse")

    def next_grid(self) -> dict:
        """The grid to try next: with twice the cells the one just solved, with its ``seconds``."""
        nx, ny = (2 * n for n in self.cells)
        if self.kind_limit is not None and 2 * nx * ny > self.kind_limit:
            return {"cells": [nx, ny], "triangle_limit": self.kind_limit}
        return {"cells": [nx, ny], **({} if self.second.half else {"seconds": round(self.seconds, 6)})}

    def next_step(self) -> str:
        step = self.next_grid()
        nx, ny = step["cells"]
        if "triangle_limit" in step:
            return (f"the next grid, {nx} x {ny} cells, is above the limit of {step['triangle_limit']} triangles: solve a part of "
                    "the structure, or use galerkin directly")
        return (f"next, try mesh.subdivision_count [{nx}, {ny}]"
                + (f" (its solve took {shared._seconds(step['seconds'])} here)" if "seconds" in step else ""))

    def statement(self) -> str:
        """The sentence of the summary, the log and the warning."""
        grid = lambda c: f"{c[0]} x {c[1]}"            # noqa: E731
        coarse, fine = (grid(c) for c in sorted((self.cells, self.second.cells)))
        own, percent = grid(self.cells), shared._percent
        found, parts = self.changes, []
        if self.temperature_change is not None:
            parts.append(f"the temperature changed by {percent(self.temperature_change)} of the temperature range "
                         f"({self.range:.3g} K)" if "temperature" in found else
                         f"no temperature difference to compare (the range, {self.range:.2g} K, is rounding)")
        if self.change is not None:
            parts.append(f"the displacement changed by {percent(self.change.deformation)} of its largest value after the closest "
                         f"rigid motion is taken out, and by {percent(self.change.total)} with it left in" if "displacement" in
                         found else f"no displacement to compare (the largest, {self.change.largest:.2g} m, is rounding)")
        text = f"between {coarse} and {fine} cells " + "; ".join(parts)
        if self.verdict == "rounding":
            return f"{text}; {self.not_judged}"
        if len(parts) > 1 or self.change is not None:
            text += f" (the {percent(CHANGE_LIMIT)} limit is for the largest change)"
        if not self.large:
            return (f"{text}: that speaks for the {' and the '.join(found)} on the {own} grid"
                    + ("" if self.second.half else ", whose own error is most of this change") + f"; {self.not_judged}")
        text += f": the {own} grid is not shown to be right"
        if self.verdict == "too_coarse":
            return f"{text}, the grids are too coarse to judge; {self.not_judged}; refine and check again: {self.next_step()}"
        if self.second.half:
            return (f"{text}. The change is mostly the error of the {coarse} grid, so {own} may still be good enough; "
                    f"{self.not_judged}; {self.next_step()}")
        return f"{text}, and the change is mostly its own error; {self.not_judged}; {self.next_step()}"

    def summary(self) -> dict:
        out = {"checked": True, "cells": list(self.cells), "second_cells": list(self.second.cells),
               "second_grid": "half" if self.second.half else "twice"}
        if self.second.reason:
            out["reason"] = self.second.reason
        out["verdict"] = self.verdict
        if self.temperature_change is not None:
            out["temperature_range"] = {"value": self.range, "unit": "K"}
        if "temperature" in self.changes:
            out["temperature_change"] = self.temperature_change
        if self.change is not None and "displacement" in self.changes:
            out["displacement_change"] = self.change.deformation
            out["displacement_change_with_rigid_motion"] = self.change.total
        elif self.change is not None:
            out["largest_displacement"] = {"value": self.change.largest, "unit": "m"}
        out.update(change_limit=CHANGE_LIMIT, too_coarse_limit=UNSURE_LIMIT)
        not_judged = {"heat_rate_change": self.heat_rate_change, "reaction_force_change": self.force_change,
                      **({} if self.crack is None else {"crack_tip_change": self.crack})}
        not_judged = {k: v for k, v in not_judged.items() if v is not None}
        if self.fixed_by_loads:
            not_judged["note"] = (" and ".join(self.fixed_by_loads) + ": one held side, so fixed by the loads; says nothing "
                                  "about the mesh")
        if not_judged:
            out["not_judged"] = not_judged
        out["statement"] = self.statement()
        if self.large:
            out["next_step"] = self.next_grid()
        out["solve_seconds"] = round(self.seconds, 6)
        return out


def _crack_change(coarse, fine) -> dict:
    """The change of J and of the stress intensity factors on each integration annulus: J over the finer J, K_I and K_II over
    the finer sqrt(K_I^2 + K_II^2)."""
    get = lambda block, key: np.asarray(block[key]["values"], dtype=float)                # noqa: E731
    keys = ("opening_stress_intensity_factor", "sliding_stress_intensity_factor")
    k = np.hypot(*(get(fine, key) for key in keys))
    scale = {"j_integral": np.abs(get(fine, "j_integral")), **dict.fromkeys(keys, k)}
    return {key: [float(d / s) if s > 0 else 0.0 for d, s in zip(np.abs(get(coarse, key) - get(fine, key)), scale[key])]
            for key in scale}


def _displacement_floor(p, mesh, inputs) -> float:
    """The displacement (m) below which a rectangle's field is rounding: ``ROUNDING`` times what its loads would give."""
    size = np.ptp(np.asarray(mesh.nodes), axis=0)
    length, e = float(np.hypot(*size)), float(inputs["youngs_modulus"])
    load = float(np.linalg.norm(inputs["body_force_density"])) * length
    load += sum(float(np.linalg.norm(t)) for t in (inputs["traction"] or {}).values())
    held = max((abs(v) for v in inputs["prescribed_displacement"].values()), default=0.0)
    heat = 0.0
    if "linear_expansion_coefficient" in inputs:
        reference = float(inputs["stress_free_temperature"])
        warm = [float(v) for v in p.get("prescribed_temperature", {}).values()] + acting_ambients(p)
        heat = abs(float(inputs["linear_expansion_coefficient"])) * max((abs(t - reference) for t in warm), default=0.0)
    return ROUNDING * (load / e * length + heat * length + held)


def run(doc, own: Solved, solve, *, inputs=None, crack_steps: int = 0, kind_limit=None) -> RectangleCheck:
    """The check of a solved rectangle document. ``solve(document) -> Solved`` is the kind's own run; ``inputs`` are the
    mechanical solver inputs; ``crack_steps`` the cells an edge crack is long. A large change adds the warning."""
    p = next(iter(doc.si["physics"].values()))
    grid = second_grid(doc)
    start = time.perf_counter()
    try:
        other = solve(shared.second_document(doc, grid.cells))
    except DocumentError:
        raise
    except ValueError as exc:
        raise DocumentError(f"{KEY}: the second solve failed: {exc}", path=KEY, code="E-CONTRACT") from exc
    seconds = time.perf_counter() - start
    cells = tuple(int(n) for n in doc.si["mesh"]["subdivision_count"])
    coarse, fine = (other, own) if grid.half else (own, other)
    same = shared_nodes(grid.cells if grid.half else cells, crack_steps // 2 if grid.half else crack_steps)
    found, fixed = {}, []
    exchange = any(p.get(k) for k in ("convection", "radiation", "natural_convection"))
    if own.temperature is not None:
        held = p.get("prescribed_temperature", {})
        span = temperature_range(fine.temperature, [float(v) for v in held.values()], acting_ambients(p))
        change = float(np.abs(coarse.temperature - fine.temperature[same]).max())
        found.update(temperature_change=change / span if span else 0.0, range=span,
                     range_floor=ROUNDING * float(np.abs(fine.temperature).max()))
        if held:
            found["heat_rate_change"] = _reaction_change(fine.mesh, fine.heat_reaction, held, coarse.mesh, coarse.heat_reaction)
            if len(held) == 1 and not exchange:
                fixed.append("heat_rate_change")
    if own.displacement is not None:
        sides = p["prescribed_displacement"]
        flat = lambda u: np.column_stack([u, np.zeros(len(u))])                             # noqa: E731
        found.update(change=shared.compare(coarse.mesh.nodes, flat(coarse.displacement), fine.mesh.nodes, flat(fine.displacement),
                                           fine.mesh.triangles, same=same),
                     floor=_displacement_floor(p, own.mesh, inputs),
                     force_change=_reaction_change(fine.mesh, fine.force_reaction, sides, coarse.mesh, coarse.force_reaction))
        if len(sides) == 1:
            fixed.append("reaction_force_change")
    if own.crack_tip is not None:
        found["crack"] = _crack_change(coarse.crack_tip, fine.crack_tip)
    fixed = tuple(k for k in fixed if found.get({"reaction_force_change": "force_change"}.get(k, k)) is not None)
    check = RectangleCheck(cells, grid, seconds, fixed_by_loads=fixed, kind_limit=kind_limit, **found)
    if check.large:
        from physmat.units import Diagnostic
        doc.diagnostics.append(Diagnostic(CODE, "mesh.subdivision_count", check.statement()))
    return check
