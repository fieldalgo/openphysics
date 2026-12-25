# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-SHELL-MESH``: a curved shell whose cells are too long, above all around its curve, for its displacement, frequencies or
buckling loads (package-private; ``mechanics_shell`` and ``mechanics_shell_modes`` call ``after_solve``).

Flat facets stand for the curve. They are fine enough where the angle of a cell is below about sqrt(h/R), and cells along a
straight axis where they are not much longer than sqrt(R h). Above that the document is solved once more on a finer grid and
the two answers are compared, which gives the size of the error and its direction; half the cells would say little of a coarse
grid. The reported answer does not change. ``"results": {"mesh_check": false}`` leaves the second solve out, and ``true`` on a
static shell asks for the comparison of ``mechanics_mesh_check`` instead."""
from __future__ import annotations

import copy
import math

import numpy as np
from physmat.units import Diagnostic

from .diagnostics import report_late
from .mechanics_mesh_check import NOT_CHECKED, rounding_floor

CODE = "W-SHELL-MESH"
#: relative difference of the two answers that is reported
LIMIT = 0.05
#: length of a cell over sqrt(R h) up to which nothing is done: around the curve, and along a straight axis
AROUND, ALONG = 1.0, 2.0
#: how much longer than those the finer grid's cells may be, and for a buckling load, which a coarse grid misses by more; and the length
#: around the curve from which a document whose finer grid is too large to be solved is told all the same
FINER, FINER_BUCKLING, UNSEEN = 1.2, 2.0, 1.5
#: the most triangles the second solve takes
MOST = 12_000
#: the error that the advised counts aim at, which falls about as the square of the cells
AIM = 0.03
#: and the length of a cell along a straight axis, over sqrt(R h), from which twice the count is advised there
FINE_ALONG = 0.5


def _thickness(inputs):
    """The thickness, and of layers that of the one material which bends as easily beside its stretching in the direction where they
    bend most easily: the bent edge layers and waves of a shell are about sqrt(R h) long with this one."""
    if "layers" not in inputs:
        return float(inputs["thickness"])
    from galerkin.laminated_plate import laminate_stiffness
    s, angle = laminate_stiffness(inputs["layers"]), np.pi * np.arange(12) / 12
    stretching = np.asarray(s.extensional_stiffness)
    coupling = np.asarray(s.coupling_stiffness)
    bending = np.asarray(s.bending_stiffness) - coupling @ np.linalg.solve(stretching, coupling)
    along = np.array([np.cos(angle)**2, np.sin(angle)**2, 2.0 * np.sin(angle) * np.cos(angle)])
    least, most = (np.einsum("ia,ij,ja->a", along, m, along) for m in (bending, stretching))
    return math.sqrt(12.0 * float(least.min() / most.max()))


def _ratios(p, sides, counts, thickness):
    """Length of a cell over sqrt(R h) along x and y, and the ratio that each may have."""
    unit = math.sqrt(float(p["surface"]["radius"]) * thickness)
    limits = (AROUND if p["surface"]["type"] == "sphere" else ALONG), AROUND
    return [side / n / unit for side, n in zip(sides, counts)], limits


def _again(doc, counts):
    from .schema import Document
    tree = copy.deepcopy(doc.data)
    tree["mesh"]["subdivision_count"] = [int(n) for n in counts]
    (tree.get("results") or {}).pop("mesh_check", None)
    out = Document.from_dict(tree)
    out.validate()
    return out


def _values(mesh, solved):
    """``(name, values)`` of what is compared."""
    if hasattr(solved, "frequency"):
        return "frequency", np.asarray(solved.frequency)
    if hasattr(solved, "load_factor"):
        return "load factor", np.asarray(solved.load_factor[:1])
    return "largest displacement", np.array([np.linalg.norm(np.asarray(solved.displacement)[:len(mesh.nodes)], axis=1).max()])


def _finer(ratios, limits, counts, most, finer):
    """Factors on the counts, at most ``most`` triangles in all, or None."""
    def fits(times):
        return 2 * counts[0] * times[0] * counts[1] * times[1] <= most

    times = [max(2, math.ceil(r / (finer * most_))) for r, most_ in zip(ratios, limits)]
    while not fits(times) and max(times) > 2:
        k = int(np.argmax(times))
        times[k] -= 1
    return times if fits(times) else None


def _advice(ratios, limits, counts, off, limit):
    """Counts with which the error is about ``AIM``, as words."""
    more = max(2, math.ceil(math.sqrt(abs(off) / AIM)))
    wanted = []
    for r, most, n in zip(ratios, limits, counts):
        enough = max(1, math.ceil(r / most))
        wanted.append(n * (min(max(more, enough), 2 * enough) if most == AROUND else max(1 + (r > FINE_ALONG), enough)))
    if 2 * wanted[0] * wanted[1] > limit:
        return f"a grid that is fine enough needs more than the {limit} triangles this type takes"
    return f"use mesh.subdivision_count [{wanted[0]}, {wanted[1]}]"


def _percent(part):
    size = 100.0 * abs(part)
    return f"{size:.0f}" if size >= 9.95 else f"{size:.2g}"


def after_solve(doc, mesh, solved, inputs, p, solve, limit) -> dict | None:
    """Add the warning to ``doc``; the note of the summary's ``mesh_check``, None for a plane surface. ``solve(document)`` gives
    ``(mesh, result)``; ``limit``: the most triangles its type takes."""
    if p["surface"]["type"] == "plane":
        return None
    asked = (doc.data.get("results") or {}).get("mesh_check")
    if asked is False:
        return {"checked": False, "note": "the mesh of this curved shell was not checked: results.mesh_check is false"}
    domain, counts = doc.si["geometry"]["domain"], [int(n) for n in doc.si["mesh"]["subdivision_count"]]
    sides = float(domain["xmax"]) - float(domain["xmin"]), float(domain["ymax"]) - float(domain["ymin"])
    ratios, limits = _ratios(p, sides, counts, _thickness(inputs))
    if not asked and all(r <= most for r, most in zip(ratios, limits)):
        return dict(NOT_CHECKED)
    what, own = _values(mesh, solved)
    if what == "largest displacement" and own[0] <= rounding_floor(mesh, inputs):
        return dict(NOT_CHECKED)
    times = _finer(ratios, limits, counts, min(MOST, limit), FINER_BUCKLING if what == "load factor" else FINER)
    finer = None if times is None else [n * k for n, k in zip(counts, times)]
    around = max(r for r, most in zip(ratios, limits) if most == AROUND)
    found, why = None, "a finer grid is too large to be solved here"
    if finer is not None:
        try:
            found = _values(*solve(_again(doc, finer)))[1]
        except (ValueError, MemoryError, RuntimeError, ArithmeticError) as exc:      # the answer that is there is kept
            why = f"the finer grid of [{finer[0]}, {finer[1]}] cells gave no answer ({type(exc).__name__})"
    if found is None or not len(found):
        if around > UNSEEN:
            high = ", and a buckling load above the true one, which is the unsafe side" if what == "load factor" else ""
            report_late(doc, Diagnostic(CODE, "mesh.subdivision_count", (
                f"the cells are too long around the curve, {around:.2g} times sqrt(R h): the {what} can be off by tens of percent{high}. "
                f"There is nothing to compare it with: {why}; {_advice(ratios, limits, counts, AIM * around**2, limit)}")))
        return {"checked": False, "note": f"the mesh of this curved shell was not checked: {why}"}
    n = min(len(own), len(found))
    off = own[:n] / found[:n] - 1.0
    k = int(np.argmax(np.abs(off)))
    if abs(off[k]) > LIMIT:
        side = "above" if off[k] > 0.0 else "below"
        size = f"{own[k] / found[k]:.3g} times what it is" if off[k] > 1.0 else f"{_percent(off[k])} % {side} the one"
        which = f"{what} of mode {k + 1}" if what != "largest displacement" and k else what
        unsafe = ", on the unsafe side" if what == "load factor" and off[k] > 0.0 else ""
        report_late(doc, Diagnostic(CODE, "mesh.subdivision_count",
                    f"the cells are too long for this curved shell: the {which} is {size} on a grid of [{finer[0]}, {finer[1]}] "
                    f"cells{unsafe}; {_advice(ratios, limits, counts, off[k], limit)}"))
    differs = f"is {own[k] / found[k]:.3g} times as large here" if off[k] > 1.0 else f"differs by {_percent(off[k])} %"
    return {"checked": False, "note": f"solved again on [{finer[0]}, {finer[1]}] cells: the {what} {differs}"}
