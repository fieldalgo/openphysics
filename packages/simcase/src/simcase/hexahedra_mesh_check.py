# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``results.mesh_check`` of ``mechanics.elasticity3d`` on hexahedra (``mesh.element_type: "hexahedron"``): the document solved
on its own grid with every cell halved each way.

As ``solid_mesh_check`` does it on tetrahedra: the size is counted and the memory estimated before the finer grid is made, a
factorisation is taken only where its estimate fits, and the comparison and its words are ``rectangle_mesh_check``'s. A cell
gives its stress as its mean and at its corners. The largest corner value is judged. That of the means is told beside it without a
warning: a mean leaves out how the stress varies inside a cell, so it still rises where the corner value has long settled.
docs/packages/simcase/mesh_check.md holds the contract.
"""
from __future__ import annotations

from dataclasses import dataclass
import time

import numpy as np

from . import mechanics_mesh_check as shared, mesh3d_hexahedra as grid3, mesh_check_peaks as peaks
from . import rectangle_mesh_check as base, solid_mesh_check as solid

#: MiB that the process reaches in the second solve, a + b n ** c, n the displacement unknowns of the finer grid, by
#: (element_order, way). Upper bounds of the calibration points of tests/simcase/hexahedra_mesh_check_memory.py (2026-12-24). A
#: factorisation is wide of its bound on many grids, because its fill depends on more than the size; a slender body lowers it by the
#: square root of ``solid_mesh_check._slenderness`` only. Where it does not fit the limit the fill is counted (``counted``)
MEMORY = {(1, "iteration"): (450.0, 4.9e-3, 1.0), (1, "factorisation"): (380.0, 7.0e-4, 4 / 3),
          (2, "iteration"): (350.0, 1.13e-2, 1.0), (2, "factorisation"): (270.0, 8.5e-4, 4 / 3)}
#: MiB of a factorisation whose entries were counted, a + b n + ``ENTRY`` bytes each, by element_order
COUNTED, ENTRY = {1: (330.0, 2.5e-3), 2: (320.0, 5.0e-3)}, 12.8
#: seconds of the second solve, a n ** b, a factorisation's times ``_slenderness``, one thread on one Linux machine: for the log line, never for a refusal
SECONDS = {(1, "iteration"): (1.1e-5, 1.25), (1, "factorisation"): (1.3e-8, 2.0),
           (2, "iteration"): (2.5e-5, 1.25), (2, "factorisation"): (1.1e-8, 2.0)}


def _refuse(message, code="E-CONTRACT"):
    base._refuse(message, code)


@dataclass(frozen=True)
class Plan:
    """The second solve before its grid exists. ``n``: displacement unknowns; ``way``: "iteration" or "factorisation";
    ``direct``: whether a factorisation may be made, at once or after an iteration that is not accepted; ``megabytes`` of the
    costliest way it may take; ``limit``: MiB; ``free_checked``: whether the system said how much memory it has left."""
    order: int
    nodes: int
    cells: int
    n: int
    way: str
    direct: bool
    megabytes: float
    seconds: float
    limit: float
    free_checked: bool


def megabytes(order: int, way: str, n: int, slender: float = 1.0) -> float:
    """``slender``: ``solid_mesh_check._slenderness``, the factor of a factorisation's part is its square root."""
    a, b, c = MEMORY[order, way]
    return a + b * n ** c * (slender ** 0.5 if way == "factorisation" else 1.0)


def counted(order: int, n: int, entries: int) -> float:
    """MiB of a factorisation whose factors hold ``entries`` numbers."""
    a, b = COUNTED[order]
    return a + b * n + ENTRY * entries / 2 ** 20


def factor_entries(cells, nodes: int) -> int:
    """The entries of the factors of the stiffness on the grid ``cells`` (H, 8 or 27), from those of one unknown per node: the
    three of a node couple to the same nodes, so the elimination order keeps them together and every entry stands for nine. The
    factorisation of the one takes about a ninth of the memory and a tenth of the time or less."""
    from galerkin.kernels import spd_splu
    from scipy import sparse
    cells = np.asarray(cells)
    of = sparse.csr_array((np.ones(cells.size), (np.repeat(np.arange(len(cells)), cells.shape[1]), cells.ravel())), shape=(len(cells), nodes))
    graph = (of.T @ of).tocsr()
    graph.data[:] = -1.0
    return 9 * int(spd_splu(sparse.csc_matrix(graph + sparse.diags_array(np.full(nodes, 2.0 * cells.shape[1] ** 2)))).nnz)


def plan(blocks, order: int, own_nodes: int, slender: float = 1.0, reach: float = 0.0, entries=None) -> Plan:
    """The ``Plan`` of the finer grid ``blocks`` (``mesh3d_hexahedra.Blocks``), or its refusal at ``results.mesh_check``.
    ``reach``: how far the body reaches from its supports, over its thickness (``solid_mesh_check._reach``). ``entries()``: counts
    the entries of the factors on that grid (``factor_entries``), asked only for a body that should be factorised, where the
    estimate by size does not fit but the count itself does."""
    from .mechanics_hexahedra3d import MAXIMUM_UNKNOWNS
    nodes, cells = blocks.node_count(order), blocks.count()
    n, bound = 3 * nodes, MAXIMUM_UNKNOWNS[order]
    free = solid.available_megabytes()
    limits = [(solid.MEMORY_LIMIT, f"the limit of {solid.MEMORY_LIMIT:,} MB")]
    if free is not None:
        limits.append((solid.FREE_SHARE * free, f"{100 * solid.FREE_SHARE:.0f} % of the {free:,.0f} MB available here"))
    limit, words = min(limits)
    factorised, scale = megabytes(order, "factorisation", n, slender), 1.0
    if entries is not None and factorised > limit and n <= bound and reach > solid.FAR and factorised / 6 <= limit:
        by_size, factorised = factorised, counted(order, n, entries())
        base = MEMORY[order, "factorisation"][0]
        scale = max(factorised - base, 1.0) / (by_size - base)
    direct = factorised <= limit
    way = "factorisation" if n <= solid.SMALL or reach > solid.TOO_FAR or reach > solid.FAR and direct else "iteration"
    need = factorised if way == "factorisation" else megabytes(order, way, n, slender)
    a, b, c = MEMORY[order, way]
    most = min(bound, int((max(limit - a, 0.0) / b / (scale * slender ** 0.5 if way == "factorisation" else 1.0)) ** (1 / c)))
    size, why = f"{nodes:,} nodes and {cells:,} cells", None
    if n > bound:
        why = f"has {n:,} displacement unknowns ({size}), above the limit of {bound:,} at element_order {order}"
    elif need > limit:
        why = f"({size}) would need about {need:,.0f} MB by {way}, above {words}"
        if reach > solid.TOO_FAR:
            why += f"; the iteration, which needs less, does not solve a body that reaches {reach:.0f} thicknesses from its supports"
    if why is not None:
        fits = int(own_nodes * most / n)
        _refuse(f"its second grid, every cell halved each way, {why}. "
                + (f"A grid of up to about {fits:,} nodes can be checked (this one has {own_nodes:,}): use a larger mesh.element_size, or remove "
                   "mesh_check" if fits > 8 else "No grid can be checked in so little memory: free some, or remove mesh_check"), "E-MESH-COUNT")
    a, b = SECONDS[order, way]
    return Plan(order, nodes, cells, n, way, direct, max(need, factorised) if direct else need,
                a * n ** b * (slender if way == "factorisation" else 1.0), limit, free is not None)


def _weights(mesh):
    """The volume of the cells around each node, given to their corners."""
    return np.bincount(np.asarray(mesh.hexes)[:, :8].ravel(), np.repeat(np.asarray(mesh.volumes()) / 8, 8), mesh.num_nodes)


def _lines(doc, blocks) -> list:
    """The listed lines, read on the coarsest grid of the same faces: one cell between two grid lines."""
    from .listed_lines import listed_lines
    grid = grid3.Grid(doc, blocks.recut([np.ones_like(c) for c in blocks.cuts]))
    cut = grid3.Tetrahedra(grid.linear)
    along = cut.along_the_cut(grid.linear)
    return listed_lines(doc, cut, None, "stress", select=lambda key: along(grid.faces[grid.select(key)]))


def run(doc, own, blocks, solve, *, say) -> base.FieldCheck | base.NotCompared:
    """``_run``, or why the finer mesh was not solved: the document's own result is finished by then and is kept."""
    return base.or_not_compared(doc, lambda: _run(doc, own, blocks, solve, say=say))


def _run(doc, own, blocks, solve, *, say) -> base.FieldCheck:
    """The check of a solved document. ``own`` is its run result on ``blocks``; ``solve(document, blocks, direct)`` the kind's
    own run on a given grid; ``say`` takes the line that announces the second solve."""
    import copy

    from physmat.units import Diagnostic

    from .thermal3d import _region_materials
    p = next(iter(doc.si["physics"].values()))
    finer = blocks.recut([2 * c for c in blocks.cuts])
    def entries():
        grid = grid3.Grid(doc, finer).mesh(own.mesh.order)
        return factor_entries(grid.hexes, grid.num_nodes)
    size = plan(finer, own.mesh.order, own.mesh.num_nodes, solid._slenderness(own.mesh), solid._reach(own), entries)
    say(f"mesh check: solving {size.cells:,} cells, about {size.megabytes:,.0f} MB, about {shared._seconds(size.seconds)}")
    lines = _lines(doc, blocks)
    tree = copy.deepcopy(doc.data)
    tree["results"].pop("mesh_check")
    again = type(doc).from_dict(tree)
    again.validate()
    start = time.perf_counter()
    other = _second(solve, again, finer, size)
    seconds = time.perf_counter() - start
    runs = (own, other)
    stiffness = max(float(doc.si["materials"][m]["youngs_modulus"]) for m in _region_materials(doc, own.mesh).values())
    floor = solid._force_floor(p, own.mesh, stiffness)
    change = shared.compare(own.mesh.nodes, np.asarray(own.displacement), other.mesh.nodes, np.asarray(other.displacement), None,
                            weights=_weights(other.mesh))
    force = solid._by_boundary(own.reaction_force_by_support(), other.reaction_force_by_support())
    rounding = stiffness * floor / float(np.linalg.norm(np.ptp(np.asarray(own.mesh.nodes), axis=0)))
    corners = [(np.asarray(r.mesh.nodes), np.asarray(r.mesh.hexes)[:, :8]) for r in runs]
    peak = peaks.judge_corners(peaks.CORNER_STRESS, lines, *((*g, r.corner_von_mises_stress) for g, r in zip(corners, runs)),
                               floor=rounding)
    means = peaks.judge(peaks.MEAN_STRESS, lines, *((*g, np.asarray(r.von_mises_stress)) for g, r in zip(corners, runs)),
                        floor=rounding)
    fixed = ("reaction_force_change",) if len(p["supports"]) == 1 and force is not None else ()
    check = base.FieldCheck(_words(doc, own, size), seconds, (peak,), tuple(lines), change=change, floor=floor, force_change=force,
                            fixed_by_loads=fixed, means=means)
    doc.diagnostics.extend(Diagnostic(*w) for w in check.warnings())
    return check


def _second(solve, again, finer, size):
    from .diagnostics import DocumentError
    try:
        return base._second(solve, again, finer, size.direct)[0]
    except DocumentError as exc:
        if exc.code != "E-MESH-COUNT":
            raise
        raise DocumentError(f"{base.KEY}: the second solve, {size.n:,} displacement unknowns, did not converge by iteration, and a "
                            f"factorisation would not fit in {size.limit:,.0f} MB; nothing was factorised. Use a larger mesh.element_size, or remove mesh_check", path=base.KEY,
                            code="E-MESH-COUNT") from exc


def _words(doc, own, size: Plan) -> base.Meshes:
    cells, order = int(own.mesh.num_cells), size.order
    unit = doc.component.length_unit
    unit = unit if unit in solid._SCALES else "m"
    scale, most = solid._SCALES[unit], int(doc.si["mesh"].get("element_count_limit") or 600_000)
    h = float(doc.si["mesh"]["element_size"]) / 2
    head = {"hexahedra": cells, "second_hexahedra": size.cells, "second_nodes": size.nodes,
            "second_mesh": "every cell halved each way; mesh.element_count_limit is not applied to it",
            "second_memory_estimate": {"value": round(size.megabytes), "unit": "MiB", "limit": round(size.limit),
                                       "available_memory_checked": size.free_checked}}

    def next_text(step):
        return (f'next, try mesh.element_size "{h / scale:.4g} {unit}"'
                + (f", with mesh.element_count_limit above {size.cells:,}" if size.cells > most else "")
                + f" (the solve on {size.cells:,} cells took {shared._seconds(step['seconds'])} here)")
    return base.Meshes("grid", f"grid of {cells:,} cells", f"{cells:,}", f"{size.cells:,} cells of element_order {order}", True, unit,
                       "mesh.element_size", head,
                       lambda seconds: {"element_size": {"value": h, "unit": "m"}, "seconds": round(seconds, 6)}, next_text,
                       listed_as="listed_lines", judged=False)
