# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.mesh_check`` of the 2D documents ``thermal.steady2d``, ``mechanics.elasticity2d`` and
``mechanics.thermoelastic2d``: the document solved on a second mesh.

A rectangle's second grid has twice the cells each way, or half of them where twice is above ``TRIANGLE_LIMIT``; a region
document's second mesh is its own with every triangle split in four (``mesh_split``). Both meshes share the vertices of the
coarser one, so nothing is interpolated. The number reported is the CHANGE of the temperature or the displacement between the
two, never an error: with the finer mesh it is mostly the error of the document's own mesh. The largest stress and heat flux
are judged by their place first (``listed_points``, ``mesh_check_peaks``). ``mechanics_mesh_check`` holds the comparison of two
displacement fields and the limits; docs/packages/simcase/mesh_check.md holds the contract.
"""

from __future__ import annotations

import copy
from dataclasses import dataclass
import time

import numpy as np

from . import mechanics_mesh_check as shared, mesh_check_peaks as peaks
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


def validate_regions(doc, axisymmetric: bool) -> None:
    """What a region document's check does not take, refused by name."""
    if not asked(doc):
        return
    p = next(iter(doc.si["physics"].values()))
    if axisymmetric:
        _refuse("an axisymmetric component takes no mesh check yet; remove it")
    if p.get("enclosure_radiation"):
        _refuse("a document with enclosure_radiation takes no mesh check yet; remove it")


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
    flux: np.ndarray | None = None                  # (M, 2)
    stress: np.ndarray | None = None                # (M, 3)
    stress_zz: np.ndarray | None = None             # (M,)


@dataclass(frozen=True)
class Meshes:
    """The two meshes in the words of the document: ``own``, ``coarse`` and ``fine`` name them, ``kind`` is "grid" or "mesh".
    ``own_is_coarse``: the second mesh is the finer one. ``summary`` heads the summary, ``path`` is the key that sets the mesh.
    ``next_grid(seconds)`` is the mesh to try next, ``next_text(step)`` its words; ``next_at(edge)`` the same for a peak whose
    triangle has the longest edge ``edge``, (what to add to the step, the words), None where the next mesh halves it."""
    kind: str
    own: str
    coarse: str
    fine: str
    own_is_coarse: bool
    unit: str                                       # of the positions
    path: str
    summary: dict
    next_grid: object
    next_text: object
    next_at: object = lambda edge: None
    listed_as: str = "listed_points"
    #: whether the changes of the fields are judged; else they are numbers only (3D, where gate G3 was not met)
    judged: bool = True

    def place(self, position) -> str:
        scale = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9}.get(self.unit)
        unit, scale = (self.unit, scale) if scale else ("m", 1.0)
        return "(" + ", ".join(f"{0.0 if abs(c) < 1e-9 * scale else c / scale:.4g} {unit}" for c in position) + ")"


@dataclass(frozen=True)
class FieldCheck:
    meshes: Meshes
    seconds: float
    peaks: tuple = ()                               # mesh_check_peaks.Peak
    listed: tuple = ()                              # listed_points.ListedPoint
    temperature_change: float | None = None         # over the range; None: the kind has none
    range: float = 0.0                              # K
    range_floor: float = 0.0
    change: shared.Change | None = None             # of the displacement; None: the kind has none
    floor: float = 0.0                              # m
    heat_rate_change: float | None = None
    force_change: float | None = None
    fixed_by_loads: tuple = ()                      # the reactions that a single held side fixes
    crack: dict | None = None
    means: object = None                            # the Peak of the cell means, told but not judged (hexahedra)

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
        """``speaks_for_<fields>``, ``not_shown``, ``too_coarse``, ``not_judged`` (numbers only) or ``rounding`` (nothing to
        compare)."""
        if not self.changes:
            return "rounding"
        if not self.meshes.judged:
            return "not_judged"
        worst = max(self.changes.values())
        if worst <= CHANGE_LIMIT:
            return "speaks_for_" + "_and_".join(self.changes)
        return "not_shown" if worst <= UNSURE_LIMIT else "too_coarse"

    @property
    def large(self) -> bool:
        return self.verdict in ("not_shown", "too_coarse")

    @property
    def unsettled(self) -> list:
        """The peaks that a finer mesh helps: away from every listed point and changed by more than the limit."""
        return [q for q in self.peaks if q.rule == "elsewhere" and not q.change <= CHANGE_LIMIT]

    @property
    def _own(self) -> int:
        return 0 if self.meshes.own_is_coarse else 1

    def next_step(self) -> dict:
        at = self._at_the_peak()
        return {**self.meshes.next_grid(self.seconds), **({} if at is None else at[0])}

    def _at_the_peak(self):
        return self.meshes.next_at(min(q.edge for q in self.unsettled)) if self.unsettled else None

    def _peak_text(self) -> str:
        at = self._at_the_peak()
        return self.meshes.next_text(self.next_step()) if at is None else at[1]

    def field_statement(self) -> str:
        """The sentence on the temperature and the displacement."""
        m, percent = self.meshes, shared._percent
        found, parts = self.changes, []
        if self.temperature_change is not None:
            parts.append(f"the temperature changed by {percent(self.temperature_change)} of the temperature range "
                         f"({self.range:.3g} K)" if "temperature" in found else
                         f"no temperature difference to compare (the range, {self.range:.2g} K, is rounding)")
        if self.change is not None:
            parts.append(f"the displacement changed by {percent(self.change.deformation)} of its largest value after the closest "
                         f"rigid motion is taken out, and by {percent(self.change.total)} with it left in" if "displacement" in
                         found else f"no displacement to compare (the largest, {self.change.largest:.2g} m, is rounding)")
        text = f"between {m.coarse} and {m.fine} " + "; ".join(parts)
        if self.verdict == "rounding":
            return text
        if self.meshes.judged and (len(parts) > 1 or self.change is not None):
            text += f" (the {percent(CHANGE_LIMIT)} limit is for the largest change)"
        near = [q for q in self.listed if q.strength == "strong" and q.exponent is not None and q.exponent < 0.5]
        near = "; near " + " and ".join(q.where(m.place) for q in near[:3]) + " the error can be more than twice this change" \
            if near else ""
        if not m.judged:
            return (f"{text}. In 3D this change is not judged: where the solution is smooth it is most of the error of the {m.own}, "
                    f"near an edge with a small exponent it can be less than half of it{near}")
        if not self.large:
            return (f"{text}: that speaks for the {' and the '.join(found)} on the {m.own}"
                    + (", whose own error is most of this change" if m.own_is_coarse else "") + near)
        text += f": the {m.own} is not shown to be right"
        if self.verdict == "too_coarse":
            return f"{text}, the two are too coarse to judge{near}; refine and check again"
        if not m.own_is_coarse:
            return f"{text}. The change is mostly the error of the coarser {m.kind}, so it may still be good enough{near}"
        return f"{text}, and the change is mostly its own error{near}"

    def peak_statements(self) -> list:
        return [q.statement(self._own, CHANGE_LIMIT, shared._percent, self.meshes.place) for q in self.peaks]

    def statement(self) -> str:
        """The sentences of the summary and the log: the next mesh stands beside what it is for, never after a peak that no mesh
        settles."""
        following, own = self.meshes.next_text(self.next_step()), self.peak_statements()
        settle = [text for q, text in zip(self.peaks, own) if q in self.unsettled]
        rest = [text for q, text in zip(self.peaks, own) if q not in self.unsettled]
        if settle and not (self.large and self._peak_text() == following):
            settle.append(self._peak_text())
        return "; ".join([self.field_statement(), *([following] if self.large else []), *rest, *settle,
                          *([] if self.means is None else [self.means.told(self._own, shared._percent)])])

    def warnings(self) -> list:
        """[(code, path, message)]: a field or a peak that changed much, a peak without limit."""
        m, following = self.meshes, self.meshes.next_text(self.next_step())
        out = [(CODE, m.path, f"{self.field_statement()}; {following}")] if self.large else []
        for q, text in zip(self.peaks, self.peak_statements()):
            if q.rule == "unbounded":
                out.append((peaks.UNBOUNDED_CODE, m.path, text))
            elif q in self.unsettled:
                out.append((CODE, m.path, f"{text}; {self._peak_text()}"))
        return out

    def summary(self) -> dict:
        out = {"checked": True, **self.meshes.summary, "verdict": self.verdict}
        if self.temperature_change is not None:
            out["temperature_range"] = {"value": self.range, "unit": "K"}
        if "temperature" in self.changes:
            out["temperature_change"] = self.temperature_change
        if self.change is not None and "displacement" in self.changes:
            out["displacement_change"] = self.change.deformation
            out["displacement_change_with_rigid_motion"] = self.change.total
        elif self.change is not None:
            out["largest_displacement"] = {"value": self.change.largest, "unit": "m"}
        out.update({"change_limit": CHANGE_LIMIT, **({"too_coarse_limit": UNSURE_LIMIT} if self.meshes.judged else {})})
        names = {peaks.STRESS: "von_mises_stress_peak", peaks.FLUX: "heat_flux_peak", peaks.MEAN_STRESS: "von_mises_stress_peak",
                 peaks.CORNER_STRESS: "corner_von_mises_stress_peak"}
        for q in (*self.peaks, *([] if self.means is None else [self.means])):
            out[names[q.quantity]] = q.summary(self._own, CHANGE_LIMIT)
        out[self.meshes.listed_as] = [q.summary() for q in self.listed]
        not_judged = {"heat_rate_change": self.heat_rate_change, "reaction_force_change": self.force_change,
                      **({} if self.crack is None else {"crack_tip_change": self.crack})}
        not_judged = {k: v for k, v in not_judged.items() if v is not None}
        if self.fixed_by_loads:
            not_judged["note"] = (" and ".join(self.fixed_by_loads) + ": one held side, so fixed by the loads; says nothing "
                                  "about the mesh")
        if not_judged:
            out["not_judged"] = not_judged
        out["statement"] = self.statement()
        if self.large or self.unsettled:
            out["next_step"] = self.next_step()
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


def _region_displacement_floor(p, mesh, inputs) -> float:
    """``_displacement_floor`` with the softest modulus and the largest expansion of the regions, and the gauge pressures."""
    pressure = [abs(float(v)) for v in (p.get("gauge_pressure") or {}).values()]
    traction = {i: v for i, v in enumerate((p.get("traction") or {}).values())} | {f"p{i}": [v, 0.0] for i, v in enumerate(pressure)}
    own = {**inputs, "youngs_modulus": min(inputs["youngs_modulus"].values()), "traction": traction}
    if "linear_expansion_coefficient" in inputs:
        own["linear_expansion_coefficient"] = max(abs(v) for v in inputs["linear_expansion_coefficient"].values())
    return _displacement_floor(p, mesh, own)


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


def _peaks(doc, coarse, fine, floor, length) -> tuple:
    """(the ``Peak``s of the document, its listed points)."""
    from .listed_points import listed_points, region_complex
    p, rc = next(iter(doc.si["physics"].values())), region_complex(doc)
    out, listed = [], []
    wanted = []
    if coarse.flux is not None:
        size = [np.linalg.norm(s.flux, axis=1) for s in (coarse, fine)]
        materials = doc.si.get("materials") or {}
        k = [m.get("thermal_conductivity") for m in (*materials.values(), p) if isinstance(m, dict)]
        k = max((float(v) for v in k if v is not None and not isinstance(v, dict)), default=0.0)
        rounding = ROUNDING * k * float(np.abs(fine.temperature).max()) / length
        wanted.append((peaks.FLUX, "heat flux", size, rounding))
    if coarse.stress is not None:
        stress = [peaks.von_mises(s.stress, s.stress_zz) for s in (coarse, fine)]
        wanted.append((peaks.STRESS, "stress", stress, floor))
    for quantity, field, values, rounding in wanted:
        points = listed_points(doc, field, rc)
        listed += points
        out.append(peaks.judge(quantity, points, *((np.asarray(s.mesh.nodes), s.mesh.triangles, v)
                                                   for s, v in zip((coarse, fine), values)), floor=rounding))
    return tuple(out), tuple(listed)


def compare(doc, own: Solved, other: Solved, meshes: Meshes, same, seconds: float, *, stiffness=None, floor=0.0) -> FieldCheck:
    """The ``FieldCheck`` of two solved meshes, with its warnings on the document. ``same``: the finer mesh's node of each coarser
    one; ``stiffness``: the largest Young's modulus; ``floor``: the displacement (m) below which a field is rounding."""
    p = next(iter(doc.si["physics"].values()))
    coarse, fine = (own, other) if meshes.own_is_coarse else (other, own)
    length = float(np.hypot(*np.ptp(np.asarray(own.mesh.nodes), axis=0)))
    found, fixed = {}, []
    exchange = any(p.get(k) for k in ("convection", "radiation", "natural_convection"))
    if own.temperature is not None:
        held = p.get("prescribed_temperature", {})
        span = temperature_range(fine.temperature, [float(v) for v in held.values()], acting_ambients(p))
        change = float(np.abs(coarse.temperature - fine.temperature[same]).max())
        found.update(temperature_change=change / span if span else 0.0, range=span,
                     range_floor=ROUNDING * float(np.abs(fine.temperature).max()))
        if held and own.heat_reaction is not None:
            found["heat_rate_change"] = _reaction_change(fine.mesh, fine.heat_reaction, held, coarse.mesh, coarse.heat_reaction)
            if len(held) == 1 and not exchange:
                fixed.append("heat_rate_change")
    if own.displacement is not None:
        sides = p["prescribed_displacement"]
        flat = lambda u: np.column_stack([u, np.zeros(len(u))])                             # noqa: E731
        found.update(change=shared.compare(coarse.mesh.nodes, flat(coarse.displacement), fine.mesh.nodes, flat(fine.displacement),
                                           fine.mesh.triangles, same=same), floor=floor,
                     force_change=_reaction_change(fine.mesh, fine.force_reaction, sides, coarse.mesh, coarse.force_reaction))
        if len(sides) == 1:
            fixed.append("reaction_force_change")
    if own.crack_tip is not None:
        found["crack"] = _crack_change(coarse.crack_tip, fine.crack_tip)
    fixed = tuple(k for k in fixed if found.get({"reaction_force_change": "force_change"}.get(k, k)) is not None)
    judged, listed = _peaks(doc, coarse, fine, (stiffness or 0.0) * floor / length, length)
    check = FieldCheck(meshes, seconds, judged, listed, fixed_by_loads=fixed, **found)
    from physmat.units import Diagnostic
    doc.diagnostics.extend(Diagnostic(*w) for w in check.warnings())
    return check


def _second(solve, *args):
    """``(result, seconds)`` of the second solve; what it fails with is refused at the key."""
    start = time.perf_counter()
    try:
        return solve(*args), time.perf_counter() - start
    except shared.FAULTS:
        raise
    except shared.FAILURES as exc:
        if isinstance(exc, DocumentError) and exc.path == KEY:
            raise
        raise DocumentError(f"{KEY}: the second solve failed: {shared.failure(exc)}", path=KEY,
                            code=exc.code if isinstance(exc, DocumentError) else "E-CONTRACT") from exc


@dataclass(frozen=True)
class NotCompared:
    """The entry of a document whose second solve was not made or failed: the finished result stays, and the warning says why it was
    not compared."""
    why: str

    def statement(self) -> str:
        return f"the mesh was not checked: {self.why}"

    def summary(self) -> dict:
        return {"checked": False, "verdict": "not_compared", "statement": self.statement()}


def or_not_compared(doc, check, where="mesh.element_size"):
    """``check()``, or the ``NotCompared`` of why it could not be made, with ``W-MESH-CHANGE`` at ``where``: what it refuses at
    ``results.mesh_check``, a second solve that failed among it (``_second``). The document's own solve is finished and stays."""
    from physmat.units import Diagnostic
    try:
        return check()
    except DocumentError as exc:
        if exc.path != KEY:
            raise
        kept = NotCompared(str(exc).removeprefix(f"{KEY}: "))
    doc.diagnostics.append(Diagnostic("W-MESH-CHANGE", where, kept.statement()))
    return kept


def run(doc, own: Solved, solve, *, inputs=None, crack_steps: int = 0, kind_limit=None) -> FieldCheck | NotCompared:
    """``_run``, or the ``NotCompared`` of a second solve that failed. A document without a second grid is refused."""
    grid = second_grid(doc)
    return or_not_compared(doc, lambda: _run(doc, own, solve, grid, inputs, crack_steps, kind_limit), "mesh.subdivision_count")


def _run(doc, own: Solved, solve, grid, inputs, crack_steps, kind_limit) -> FieldCheck:
    """The check of a solved rectangle document. ``solve(document) -> Solved`` is the kind's own run; ``inputs`` are the
    mechanical solver inputs; ``crack_steps`` the cells an edge crack is long."""
    p = next(iter(doc.si["physics"].values()))
    other, seconds = _second(solve, shared.second_document(doc, grid.cells))
    cells = tuple(int(n) for n in doc.si["mesh"]["subdivision_count"])
    name = lambda c: f"{c[0]} x {c[1]}"                                                   # noqa: E731
    low, high = sorted((cells, grid.cells))
    head = {"cells": list(cells), "second_cells": list(grid.cells), "second_grid": "half" if grid.half else "twice",
            **({"reason": grid.reason} if grid.reason else {})}

    def next_grid(seconds):
        nx, ny = (2 * n for n in cells)
        if kind_limit is not None and 2 * nx * ny > kind_limit:
            return {"cells": [nx, ny], "triangle_limit": kind_limit}
        return {"cells": [nx, ny], **({} if grid.half else {"seconds": round(seconds, 6)})}

    def next_text(step):
        if "triangle_limit" in step:
            return (f"the next grid, {name(step['cells'])} cells, is above the limit of {step['triangle_limit']} triangles: solve a "
                    "part of the structure, or use galerkin directly")
        return (f"next, try mesh.subdivision_count [{step['cells'][0]}, {step['cells'][1]}]"
                + (f" (its solve took {shared._seconds(step['seconds'])} here)" if "seconds" in step else ""))
    meshes = Meshes("grid", f"{name(cells)} grid", name(low), f"{name(high)} cells", not grid.half,
                    doc.data["geometry"].get("length_unit") or "m", "mesh.subdivision_count", head, next_grid, next_text)
    same = shared_nodes(low, crack_steps // 2 if grid.half else crack_steps)
    floor = 0.0 if inputs is None else _displacement_floor(p, own.mesh, inputs)
    return compare(doc, own, other, meshes, same, seconds, floor=floor,
                   stiffness=None if inputs is None else float(inputs["youngs_modulus"]))


def run_regions(doc, own: Solved, solve, *, inputs=None, limits=None) -> FieldCheck | NotCompared:
    """The check of a solved region document: ``solve(document, mesh) -> Solved`` on its mesh split in four, or why there is none."""
    from .listed_points import region_complex
    from .mesh_split import document_circles, split_mesh
    n = len(own.mesh.triangles)
    most = int(doc.si["mesh"].get("element_count_limit") or 600000)
    if limits is not None and limits.max_triangles is not None:
        most = min(most, limits.max_triangles)
    tree = copy.deepcopy(doc.data)
    tree["results"].pop("mesh_check")
    again = type(doc).from_dict(tree)
    again.validate()

    def check():
        if 4 * n > most:
            _refuse(f"its second mesh, the {n} triangles split in four, is above the limit of {most} triangles. Use a larger "
                    "mesh.element_size or mesh.element_count_limit", "E-MESH-COUNT")
        fine = split_mesh(own.mesh, document_circles(region_complex(doc)))
        if limits is not None and limits.max_nodes is not None and len(fine.nodes) > limits.max_nodes:
            _refuse(f"its second mesh has {len(fine.nodes)} nodes, above the limit of {limits.max_nodes}", "E-MESH-COUNT")
        other, seconds = _second(solve, again, fine)
        size, unit = float(doc.si["mesh"]["element_size"]) / 2, region_unit(doc)
        scale = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9}[unit]
        controls = bool(doc.si["mesh"].get("controls"))

        def next_text(step):
            return (f'next, try mesh.element_size "{size / scale:.4g} {unit}"' + (", with the sizes of mesh.controls halved as well" if
                                                                                  controls else "")
                    + f" (the solve on {4 * n} triangles took {shared._seconds(step['seconds'])} here)")

        def next_at(edge):
            """A mesh size that is not what sets the triangles at the peak, as at a small circle or a short side, is no advice."""
            if edge / 2 > 0.75 * size:
                return None
            return {"element_size_at_peak": {"value": edge / 2, "unit": "m"}}, (
                f'next, halve the triangles at the peak: "{edge / 2 / scale:.2g} {unit}" as the element_size of the feature there '
                "(mesh.controls, or the shape's own), or as mesh.element_size")
        meshes = Meshes("mesh", f"mesh of {n} triangles", str(n), f"{4 * n} triangles", True, unit, "mesh.element_size",
                        {"triangles": n, "second_triangles": 4 * n, "second_mesh": "every triangle split in four"},
                        lambda seconds: {"element_size": {"value": size, "unit": "m"}, "seconds": round(seconds, 6)}, next_text, next_at)
        floor, stiffness = 0.0, None
        if inputs is not None:
            stiffness = max(inputs["youngs_modulus"].values())
            floor = _region_displacement_floor(next(iter(doc.si["physics"].values())), own.mesh, inputs)
        return compare(doc, own, other, meshes, np.arange(len(own.mesh.nodes)), seconds, floor=floor, stiffness=stiffness)
    return or_not_compared(doc, check)


def region_unit(doc) -> str:
    g = doc.data["geometry"]
    if "components" in g:
        g = next(iter(g["components"].values()))
    return g.get("length_unit") if g.get("length_unit") in ("m", "cm", "mm", "um", "nm") else "m"
