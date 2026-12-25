# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-PLATE-MESH``: a finished plate document whose mesh is too coarse, or whose cells are too long, for its answer
(package-private; ``mechanics_shell`` calls ``after_solve`` for a plate).

The estimate comes from the solution itself (``galerkin.kernels.plate_mesh_error``) and costs no other solve. Only a
document that is warned about is solved again, on finer meshes, to find a ``subdivision_count`` that is enough. The
reported answer does not change."""
from __future__ import annotations

import math

import numpy as np
from physmat.units import Diagnostic

from .diagnostics import SOLVE_FAILED, acknowledge, not_checked
from .mechanics_mesh_check import rounding_floor

CODE = "W-PLATE-MESH"
#: estimated relative error that is reported
STATIC = 0.03
#: the share of that limit that ends the search for a count, and the most triangles the search solves with
ENOUGH, MOST = 1.0 / 3.0, 20_000


def _errors(mesh, solved, inputs):
    """``(share, words)``: the largest estimated error as a share of what is reported, above one a warning, and what it
    says."""
    from galerkin.kernels import plate_mesh_error, plate_output_error
    parts = plate_mesh_error(mesh, solved, inputs)
    # the third part is what the deflection leaves out between the vertices, which the values at them do not lose
    deflection = float(parts[0, [0, 1, 3]].sum())
    peak, moments = plate_output_error(mesh, solved, inputs)
    # the moments follow the root of the load's work, whose error is the sum of all parts
    moments += float(parts[0].sum()) / 2.0
    found = [(abs(deflection) / STATIC, _about("the deflection", deflection)),
             (abs(deflection - peak) / STATIC, _about("the largest deflection", deflection - peak)),
             (abs(moments) / STATIC, _about("the moments", moments))]
    return max(found, key=lambda item: item[0])


def _about(what, error):
    verb = "are" if what.endswith("s") else "is"
    return f"{what} {verb} about {100.0 * abs(error):.2g} % too {'high' if error > 0 else 'low'}"


def after_solve(doc, mesh, solved, inputs, solve, limit):
    """Add the warning to ``doc``. ``solve(doc)`` gives ``(mesh, result, inputs)`` of a document like it; ``limit``: the
    most triangles its type takes."""
    if hasattr(solved, "strain_energy") and np.abs(solved.deflection).max(initial=0.0) <= rounding_floor(mesh, inputs):
        return                                   # held in its plane and heated evenly it does not bend: rounding has no mesh error
    try:
        share, words = _errors(mesh, solved, inputs)
    except SOLVE_FAILED as exc:
        not_checked(doc, "mesh.subdivision_count", "the error that the mesh leaves in the deflection and the moments", exc)
        return
    if not share > 1.0:                          # or no number: a solution lost to rounding has its own warnings
        return
    counts = [int(n) for n in doc.si["mesh"]["subdivision_count"]]
    domain = doc.si["geometry"]["domain"]
    sides = (float(domain["xmax"]) - float(domain["xmin"])) / counts[0], \
        (float(domain["ymax"]) - float(domain["ymin"])) / counts[1]
    found = Diagnostic(CODE, "mesh.subdivision_count",
                       f"the mesh is too coarse: {words}; {_shape(sides)}{_advice(doc, counts, share, solve, limit)}")
    (entry,) = doc.data["physics"].values()
    reason = (entry.get("accept") or {}).get(CODE)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def _shape(sides):
    ratio = max(sides) / min(sides)
    return f"its cells are {ratio:.2g} times as long as wide; " if ratio > 3.0 else ""


def _advice(doc, counts, share, solve, limit):
    """Double the split of the side that helps more until the estimate is small. Multiples keep every vertex."""
    times = [1, 1]

    def triangles(t):
        return 2 * counts[0] * t[0] * counts[1] * t[1]

    def at(t):
        other = doc.copy()
        other.si["mesh"]["subdivision_count"] = [n * k for n, k in zip(counts, t)]
        try:
            mesh, solved, inputs = solve(other)
        except SOLVE_FAILED:                     # the finer mesh is refused, as a buckling load that is not found
            return math.inf
        return _errors(mesh, solved, inputs)[0]

    while share > ENOUGH:
        found = [(at(t), t) for t in ([2 * times[0], times[1]], [times[0], 2 * times[1]]) if triangles(t) <= MOST]
        if len(found) < 2 or not all(math.isfinite(value) for value, _ in found):
            # beyond what is tried, or not solved: the error falls with the squared cell size
            more = math.ceil(math.sqrt(share / ENOUGH))
            times = [more * times[0], more * times[1]]
            break
        first, second = sorted(found)
        if first[0] > 0.7 * share:                # neither side alone helps much
            times = [2 * times[0], 2 * times[1]]
            if triangles(times) > MOST:
                continue
            share = min(at(times), share)
        else:
            share, times = first
    if triangles(times) > limit:
        return f"a mesh that is fine enough needs more than the {limit} triangles this type takes"
    return f"use mesh.subdivision_count [{counts[0] * times[0]}, {counts[1] * times[1]}]"
