# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.mesh_check`` of ``thermal.steady3d`` and ``mechanics.elasticity3d``: the document solved on its own mesh with every
tetrahedron split in eight (``mesh3d_split``).

The size of the finer mesh is counted, and the memory of its solve estimated, before a node of it is made: above
``MEMORY_LIMIT``, above ``FREE_SHARE`` of the memory the system has left, or above the kind's own bound, the check is refused.
The second solve iterates; where the iteration is not accepted a factorisation follows only if its own estimate is within the
same limits. An elastic body that reaches far from its supports, which the iteration solves slowly or not at all, is factorised at
once where that fits. The comparison and its words are ``rectangle_mesh_check``'s, with the lines of ``listed_lines`` in place of points;
docs/packages/simcase/mesh_check.md holds the contract.
"""

from __future__ import annotations

from dataclasses import dataclass
import sys
import time

import numpy as np

from . import mechanics_mesh_check as shared, mesh_check_peaks as peaks, rectangle_mesh_check as base
from .diagnostics import DocumentError

HEAT, ELASTIC = "thermal.steady3d", "mechanics.elasticity3d"
#: MiB that the process of the second solve may reach, by which the kinds' own size bounds were set
MEMORY_LIMIT = 4096
#: the share of the memory the system reports as available that the check may take
FREE_SHARE = 0.8
#: up to this many free unknowns galerkin factorises (``_spd_solve.ITERATIVE_ABOVE``)
SMALL = 10_000
#: how far an elastic body reaches from its supports, over its thickness (galerkin's ``support_reach``): above the first the solve
#: is factorised where that fits, as galerkin does; above the second it is not iterated at all, since the iteration reaches its cap
#: on cantilevers of 7:1 (docs/packages/galerkin/elasticity3d.md)
FAR, TOO_FAR = 3.5, 7.0
#: MiB that the process reaches in the second solve, a + b n ** c, n the nodes (heat) or displacement unknowns (elasticity) of
#: the finer mesh. Upper bounds of the 16 calibration points of tests/simcase/solid_mesh_check_memory.py (2026-12-23), a cube the
#: costliest; ``_slenderness`` lowers a factorisation's part for plates and bars
MEMORY = {("heat", "iteration"): (220.0, 2.3e-3, 1.0), ("heat", "factorisation"): (150.0, 7.2e-4, 4 / 3),
          ("elasticity", "iteration"): (800.0, 2.35e-3, 1.0), ("elasticity", "factorisation"): (150.0, 7.0e-4, 4 / 3)}
#: seconds of the second solve, a n ** b, one thread on one Linux machine: for the log line, never for a refusal
SECONDS = {("heat", "iteration"): (3e-6, 1.3), ("heat", "factorisation"): (2.2e-8, 2.1),
           ("elasticity", "iteration"): (1.5e-5, 1.25), ("elasticity", "factorisation"): (1.5e-8, 2.0)}
_SCALES = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9}


def _refuse(message, code="E-CONTRACT"):
    base._refuse(message, code)


def asked(doc) -> bool:
    return base.asked(doc)


def validate(doc) -> None:
    """What the check does not take, refused by name."""
    if asked(doc) and getattr(doc.component, "from_file", False):
        _refuse("the check needs a finer mesh, which a mesh file has none of; remove it")
    if asked(doc) and next(iter(doc.si["physics"].values())).get("enclosure_radiation"):
        _refuse("a document with enclosure_radiation takes no mesh check yet; remove it")


# ----------------------------------------------------------------------------- the size, before the finer mesh

def _status(path, key):
    try:
        with open(path, encoding="ascii") as f:
            return next(int(line.split()[1]) / 1024 for line in f if line.startswith(key))
    except (OSError, StopIteration, ValueError):
        return None


def available_megabytes() -> float | None:
    """MiB this process may reach: what it holds and what the system has left. None where the system does not say."""
    if sys.platform.startswith("linux"):
        left, held = _status("/proc/meminfo", "MemAvailable:"), _status("/proc/self/status", "VmRSS:")
    else:
        from .available_memory import available_bytes, resident_bytes
        left, held = (None if v is None else v / 2 ** 20 for v in (available_bytes(), resident_bytes()[0]))
    return None if left is None or held is None else left + held


def _slenderness(mesh) -> float:
    """At most 1, and 1 for a cube: the square root of the nodes in the body's smallest cross-section over those in a cube of as
    many nodes. The largest separators of a factorisation are cross-sections, so its fill grows as n times the square root of
    their nodes. The density of nodes is that of the finer quarter of the tetrahedra, so that a refined part counts as one."""
    size, volumes = np.sort(np.ptp(np.asarray(mesh.nodes), axis=0)), np.abs(np.asarray(mesh.volumes()))
    nodes = int(mesh.num_nodes)
    density = nodes / len(volumes) / float(np.percentile(volumes, 25))
    return float(min(1.0, (density ** (2 / 3) * size[0] * size[1] / nodes ** (2 / 3)) ** 0.5))


def megabytes(kind: str, way: str, n: int, slender: float = 1.0) -> float:
    a, b, c = MEMORY[kind, way]
    return a + b * n ** c * (slender if way == "factorisation" else 1.0)


def _most(kind, way, limit, slender) -> int:
    a, b, c = MEMORY[kind, way]
    return int((max(limit - a, 0.0) / b / (slender if way == "factorisation" else 1.0)) ** (1 / c))


@dataclass(frozen=True)
class Plan:
    """The second solve before it exists. ``n``: nodes (heat) or displacement unknowns (elasticity); ``way``: "iteration" or
    "factorisation"; ``limit``: MiB; ``free_checked`` whether the system said how much memory it has left."""
    kind: str
    nodes: int
    tetrahedra: int
    n: int
    way: str
    megabytes: float
    seconds: float
    limit: float
    free_checked: bool
    slender: float

    def need(self, way) -> float:
        return megabytes(self.kind, way, self.n, self.slender)


def _nonlinear(doc) -> bool:
    """Whether the heat solve is Newton's method, which factorises at every step."""
    from .thermal_conductivity_table import is_table
    p = next(iter(doc.si["physics"].values()))
    return bool(p.get("radiation") or p.get("natural_convection")
                or any(is_table(m.get("thermal_conductivity")) for m in doc.si["materials"].values() if isinstance(m, dict)))


def _reach(own) -> float:
    """galerkin's ``support_reach`` of an elastic result: the largest distance from a node to the nearest one held in the same
    component, over the smallest extent of the body. The finer mesh has the same body and supports."""
    from scipy.spatial import cKDTree
    p, held = np.asarray(own.mesh.nodes, dtype=float), [pair for pairs in own.supports.values() for pair in pairs]
    away = []
    for c in range(3):
        nodes = sorted({node for node, component in held if component == c})
        if not nodes:
            return float("inf")
        away.append(float(cKDTree(p[nodes]).query(p)[0].max()))
    return max(away) / float(np.ptp(p, axis=0).min())


def plan(doc, mesh, reach: float = 0.0) -> Plan:
    """The ``Plan`` of the document's second solve, or its refusal at ``results.mesh_check``. ``reach``: ``_reach``."""
    from .mesh3d_split import fine_counts
    elastic = doc.sole_physics()[1]["type"] == ELASTIC
    kind = "elasticity" if elastic else "heat"
    nodes, tets = fine_counts(mesh)
    n = 3 * nodes if elastic else nodes
    way = "factorisation" if n <= SMALL or (not elastic and _nonlinear(doc)) else "iteration"
    slender, free = _slenderness(mesh), available_megabytes()
    size = f"{nodes:,} nodes and {tets:,} tetrahedra"
    limits = [(MEMORY_LIMIT, f"the limit of {MEMORY_LIMIT:,} MB")]
    if free is not None:
        limits.append((FREE_SHARE * free, f"{100 * FREE_SHARE:.0f} % of the {free:,.0f} MB available here"))
    limit, words = min(limits)
    if reach > TOO_FAR or reach > FAR and megabytes(kind, "factorisation", n, slender) <= limit:
        way = "factorisation"
    need = megabytes(kind, way, n, slender)
    most, why = _most(kind, way, limit, slender), None
    if elastic:
        from .mechanics3d import MAXIMUM_UNKNOWNS
        most = min(most, MAXIMUM_UNKNOWNS)
        if n > MAXIMUM_UNKNOWNS:
            why = f"has {n:,} displacement unknowns ({size}), above the limit of {MAXIMUM_UNKNOWNS:,}"
    if why is None and need > limit:
        why = f"({size}) would need about {need:,.0f} MB by {way}, above {words}"
        if reach > TOO_FAR and way == "factorisation":
            why += f"; the iteration, which needs less, does not solve a body that reaches {reach:.0f} thicknesses from its supports"
    if why is not None:
        own = int(mesh.num_nodes * most / n)
        _refuse(f"its second mesh, every tetrahedron split in eight, {why}. "
                + (f"A mesh of up to about {own:,} nodes can be checked (this one has {mesh.num_nodes:,}): use a larger mesh.element_size, or "
                   "remove mesh_check" if own > 4 else "No mesh can be checked in so little memory: free some, or remove mesh_check"), "E-MESH-COUNT")
    a, b = SECONDS[kind, way]
    return Plan(kind, nodes, tets, n, way, need, a * n ** b, limit, free is not None, slender)


# ----------------------------------------------------------------------------- the second solve and the comparison

def _nodal_volumes(mesh):
    return np.bincount(np.asarray(mesh.tets).ravel(), np.repeat(np.abs(np.asarray(mesh.volumes())) / 4, 4), mesh.num_nodes)


def _not_accepted(exc) -> bool:
    while exc is not None:
        if "direct_fallback is off" in str(exc):
            return True
        exc = exc.__cause__
    return False


def _solve_again(solve, document, mesh, built, size: Plan):
    """The second solve: by iteration where ``size`` says so, and by factorisation only if that fits as well."""
    if size.way == "factorisation":
        return solve(document, mesh, built, True)
    try:
        return solve(document, mesh, built, False)
    except (DocumentError, ValueError) as exc:
        if not _not_accepted(exc):
            raise
        need = size.need("factorisation")
        if need > size.limit:
            raise DocumentError(
                f"{base.KEY}: the second solve did not converge by iteration, and a factorisation would need about {need:,.0f} MB, "
                f"above {size.limit:,.0f} MB; nothing was factorised. Use a larger mesh.element_size, or remove mesh_check",
                path=base.KEY, code="E-MESH-COUNT") from exc
    return solve(document, mesh, built, True)


def _force_floor(p, mesh, stiffness) -> float:
    """The displacement (m) below which the field is rounding: ``ROUNDING`` times what the loads would give."""
    length = float(np.linalg.norm(np.ptp(np.asarray(mesh.nodes), axis=0)))
    load = sum(float(np.linalg.norm([float(c) for c in v])) for v in (p.get("traction") or {}).values())
    load += sum(abs(float(v)) for v in (p.get("gauge_pressure") or {}).values())
    if p.get("body_force_density") is not None:
        load += float(np.linalg.norm([float(c) for c in p["body_force_density"]])) * length
    return shared.ROUNDING * load / stiffness * length


def _by_boundary(own, other) -> float | None:
    """The largest change of a held boundary's force or heat rate over the largest of them."""
    size = {k: float(np.linalg.norm(v)) for k, v in other.items()}
    largest = max(size.values(), default=0.0)
    return max(float(np.linalg.norm(np.asarray(own[k]) - other[k])) for k in other) / largest if largest else None


def log_line(size: Plan) -> str:
    return (f"mesh check: solving {size.tetrahedra:,} tetrahedra, about {size.megabytes:,.0f} MB, about "
            f"{shared._seconds(size.seconds)}")


def run(doc, own, solve, *, say) -> base.FieldCheck | base.NotCompared:
    """``_run``, or why the finer mesh was not solved: the document's own result is finished by then and is kept."""
    return base.or_not_compared(doc, lambda: _run(doc, own, solve, say=say))


def _run(doc, own, solve, *, say) -> base.FieldCheck:
    """The check of a solved document. ``own`` is its run result; ``solve(document, mesh, built, direct)`` the kind's own run on a
    given mesh; ``say`` takes the line that announces the second solve."""
    import copy
    from .listed_lines import listed_lines
    from .mesh3d_split import document_surfaces, split_built
    mesh, built = own.mesh, own.built
    elastic = doc.sole_physics()[1]["type"] == ELASTIC
    size = plan(doc, mesh, _reach(own) if elastic else 0.0)
    say(log_line(size))
    name, p = doc.sole_physics()
    p = doc.si["physics"][name]
    lines = listed_lines(doc, mesh, built, "stress" if elastic else "heat flux")
    fine, fine_built, split = split_built(mesh, built, document_surfaces(doc.component, built))
    straight = split.straight
    del split
    tree = copy.deepcopy(doc.data)
    tree["results"].pop("mesh_check")
    again = type(doc).from_dict(tree)
    again.validate()
    start = time.perf_counter()
    other = base._second(lambda: _solve_again(solve, again, fine, fine_built, size))[0]
    seconds = time.perf_counter() - start
    n, same = mesh.num_nodes, np.arange(mesh.num_nodes)
    found, fixed, floor = {}, [], 0.0
    if elastic:
        from .thermal3d import _region_materials
        stiffness = max(float(doc.si["materials"][m]["youngs_modulus"]) for m in _region_materials(doc, mesh).values())
        floor = _force_floor(p, mesh, stiffness)
        found.update(change=shared.compare(mesh.nodes, np.asarray(own.displacement), fine.nodes, np.asarray(other.displacement), None,
                                           same=same, weights=_nodal_volumes(fine)), floor=floor,
                     force_change=_by_boundary(own.reaction_force_by_support(), other.reaction_force_by_support()))
        if len(p["supports"]) == 1:
            fixed.append("reaction_force_change")
        values = [np.asarray(r.von_mises_stress) for r in (own, other)]
        quantity, rounding = peaks.STRESS, stiffness * floor / float(np.linalg.norm(np.ptp(np.asarray(mesh.nodes), axis=0)))
    else:
        held = p.get("prescribed_temperature") or {}
        a, b = np.asarray(own.temperature), np.asarray(other.temperature)
        span = base.temperature_range(b, [float(v) for v in held.values()], base.acting_ambients(p))
        change = float(np.abs(a - b[:n]).max())
        found.update(temperature_change=change / span if span else 0.0, range=span,
                     range_floor=shared.ROUNDING * float(np.abs(b).max()))
        if held:
            found["heat_rate_change"] = _by_boundary(own.heat_rates_by_boundary(), other.heat_rates_by_boundary())
            if len(held) == 1 and not any(p.get(k) for k in ("convection", "radiation", "natural_convection")):
                fixed.append("heat_rate_change")
        values = [np.linalg.norm(np.asarray(r.heat_flux), axis=1) for r in (own, other)]
        length = float(np.linalg.norm(np.ptp(np.asarray(mesh.nodes), axis=0)))
        k = float(np.max(np.asarray(other.solution.thermal_conductivity)))
        quantity, rounding = peaks.FLUX, shared.ROUNDING * k * float(np.abs(b).max()) / length
    fixed = tuple(k for k in fixed if found.get({"reaction_force_change": "force_change"}.get(k, k)) is not None)
    peak = peaks.judge(quantity, lines, *((np.asarray(m.nodes), np.asarray(m.tets), v) for m, v in zip((mesh, fine), values)),
                       floor=rounding)
    check = base.FieldCheck(_words(doc, mesh, size, straight), seconds, (peak,), tuple(lines), fixed_by_loads=fixed, **found)
    from physmat.units import Diagnostic
    doc.diagnostics.extend(Diagnostic(*w) for w in check.warnings())
    return check


def _words(doc, mesh, size: Plan, straight) -> base.Meshes:
    t = int(mesh.num_tets)
    unit = doc.data["geometry"]["components"][doc.component.name].get("length_unit")
    unit = unit if unit in _SCALES else "m"
    scale = _SCALES[unit]
    h = float(doc.si["mesh"]["element_size"]) / 2
    most = int(doc.si["mesh"].get("element_count_limit") or 600_000)
    head = {"tetrahedra": t, "second_tetrahedra": size.tetrahedra, "second_nodes": size.nodes,
            "second_mesh": "every tetrahedron split in eight; mesh.element_count_limit is not applied to it",
            "second_memory_estimate": {"value": round(size.megabytes), "unit": "MiB", "limit": round(size.limit),
                                       "available_memory_checked": size.free_checked},
            **({"nodes_kept_off_curved_faces": straight} if straight else {})}

    def next_text(step):
        return (f'next, try mesh.element_size "{h / scale:.4g} {unit}"'
                + (f", with mesh.element_count_limit above {size.tetrahedra:,}" if size.tetrahedra > most else "")
                + f" (the solve on {size.tetrahedra:,} tetrahedra took {shared._seconds(step['seconds'])} here)")

    def next_at(edge):
        if edge / 2 > 0.75 * h * 1.5:                      # a tetrahedron's longest edge is about 1.5 sizes
            return None
        return {"element_size_at_peak": {"value": edge / 2, "unit": "m"}}, (
            f'next, halve the tetrahedra at the peak: "{edge / 2 / scale:.2g} {unit}" as the element_size of the feature there, or as '
            "mesh.element_size")
    return base.Meshes("mesh", f"mesh of {t:,} tetrahedra", f"{t:,}", f"{size.tetrahedra:,} tetrahedra", True, unit,
                       "mesh.element_size", head,
                       lambda seconds: {"element_size": {"value": h, "unit": "m"}, "seconds": round(seconds, 6)}, next_text, next_at,
                       "listed_lines", judged=False)
