# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-PLATE-MESH``: a finished plate document whose mesh is too coarse, or whose cells are too long, for its answer
(package-private; ``mechanics_shell`` calls ``after_solve`` for a plate, and for a shell on a plane through ``as_plate``).

The estimate comes from the solution itself (``galerkin.kernels.plate_mesh_error``) and costs no other solve. Only a
document that is warned about is solved again, on finer meshes, to find a ``subdivision_count`` that is enough. The
reported answer does not change."""
from __future__ import annotations

import dataclasses
import math
from types import SimpleNamespace

import numpy as np
from physmat.units import Diagnostic

from .diagnostics import SOLVE_FAILED, acknowledge, not_checked
from .mechanics_mesh_check import rounding_floor

CODE = "W-PLATE-MESH"
#: estimated relative error that is reported
STATIC = 0.03
#: the share of that limit that ends the search for a count, and the most triangles the search solves with
ENOUGH, MOST = 1.0 / 3.0, 20_000
#: the same of a shell on a plane, whose solves take several times as long
MOST_SHELL = 5_000
#: a shell on a plane whose largest deflection is below this part of its largest displacement is pulled, not bent
BENT = 0.1


def as_plate(mesh, solved, inputs):
    """``(mesh, result, inputs)`` of a shell on a plane, written as those of a plate: the deflection along z, the slopes and the
    displacement in the plane, the plies turned to x, the loads across it. The energy is the work of those loads, where there
    are any: what stretches the shell says nothing of its bending. Under a point force only the deflection as a whole is judged: the moments
    grow without end there, and the peak is no parabola."""
    shell, turn = np.asarray(solved.displacement), np.asarray(solved.rotation)
    flat = SimpleNamespace(nodes=np.asarray(mesh.nodes)[:, :2], triangles=mesh.triangles, boundary_edges=mesh.boundary_edges)
    traction = np.asarray(inputs.get("traction", (0.0, 0.0, 0.0)), dtype=float)
    across = {"gauge_pressure": float(inputs.get("gauge_pressure", 0.0)) - float(traction[2]),
              "force": {v: float(f[2]) for v, f in (inputs.get("force") or {}).items()}}
    out = {k: v for k, v in inputs.items() if k not in ("traction", "held", "material_axis", *across)} | across
    if "layers" in inputs:
        x, y = np.asarray(inputs["material_axis"], dtype=float)[:2]
        out["layers"] = [dataclasses.replace(ply, rotation=float(ply.rotation) + math.atan2(y, x)) if hasattr(ply, "rotation")
                         else ply for ply in inputs["layers"]]
    about = {"left": "rx", "right": "rx", "bottom": "ry", "top": "ry"}
    out["supports"] = {side: "clamped" for side, held in (inputs.get("held") or {}).items()
                       if {"clamped", about.get(side)} & set([held] if isinstance(held, str) else held)}
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)]
    area = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1) / 2.0
    w = shell[:len(mesh.nodes), 2]
    work = -across["gauge_pressure"] * float(area @ w[np.asarray(mesh.triangles)].mean(1)) + sum(
        f * float(w[v]) for v, f in across["force"].items())
    energy = float(solved.strain_energy)
    result = SimpleNamespace(deflection=w, rotation=np.stack([-turn[:, 1], turn[:, 0]], axis=1), displacement=shell[:, :2],
                             strain_energy=min(energy, work / 2.0) if work > 0.0 else energy,
                             spread_loads=not across["force"])
    return flat, result, out


def is_bent(mesh, solved):
    """Whether a shell on a plane moves across it enough for its deflection to matter."""
    u = np.abs(np.asarray(solved.displacement)[:len(mesh.nodes)]).max(axis=0)
    return bool(u[2] > BENT * u[:2].max())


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
    if not getattr(solved, "spread_loads", True):
        found = found[:1]
    return max(found, key=lambda item: item[0])


def _about(what, error):
    verb = "are" if what.endswith("s") else "is"
    return f"{what} {verb} about {100.0 * abs(error):.2g} % too {'high' if error > 0 else 'low'}"


def after_solve(doc, mesh, solved, inputs, solve, limit, most=MOST):
    """Add the warning to ``doc``. ``solve(doc)`` gives ``(mesh, result, inputs)`` of a document like it; ``limit``: the
    most triangles its type takes, ``most``: those the search for a count solves with."""
    if hasattr(solved, "strain_energy") and np.abs(solved.deflection).max(initial=0.0) <= rounding_floor(mesh, inputs):
        return                                   # held in its plane and heated evenly it does not bend: rounding has no mesh error
    try:
        share, words = _errors(mesh, solved, inputs)
    except SOLVE_FAILED as exc:
        not_checked(doc, "mesh.subdivision_count", "the error that the mesh leaves in the deflection and the moments", exc)
        return
    pushed = not getattr(solved, "spread_loads", True)      # by a point force, where the estimate falls slowly
    if not share > 1.0:                          # or no number: a solution lost to rounding has its own warnings
        return
    counts = [int(n) for n in doc.si["mesh"]["subdivision_count"]]
    domain = doc.si["geometry"]["domain"]
    sides = (float(domain["xmax"]) - float(domain["xmin"])) / counts[0], \
        (float(domain["ymax"]) - float(domain["ymin"])) / counts[1]
    found = Diagnostic(CODE, "mesh.subdivision_count",
                       f"the mesh is too coarse: {words}; {_shape(sides)}"
                       + _advice(doc, counts, share, solve, limit, most, 1.0 if pushed else ENOUGH))
    (entry,) = doc.data["physics"].values()
    reason = (entry.get("accept") or {}).get(CODE)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def _shape(sides):
    ratio = max(sides) / min(sides)
    return f"its cells are {ratio:.2g} times as long as wide; " if ratio > 3.0 else ""


def _advice(doc, counts, share, solve, limit, most, enough):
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

    while share > enough:
        found = [(at(t), t) for t in ([2 * times[0], times[1]], [times[0], 2 * times[1]]) if triangles(t) <= most]
        if len(found) < 2 or not all(math.isfinite(value) for value, _ in found):
            # beyond what is tried, or not solved: the error falls with the squared cell size
            more = math.ceil(math.sqrt(share / enough))
            times = [more * times[0], more * times[1]]
            break
        first, second = sorted(found)
        if first[0] > 0.7 * share:                # neither side alone helps much
            times = [2 * times[0], 2 * times[1]]
            if triangles(times) > most:
                continue
            share = min(at(times), share)
        else:
            share, times = first
    if triangles(times) > limit:
        return f"a mesh that is fine enough needs more than the {limit} triangles this type takes"
    return f"use mesh.subdivision_count [{counts[0] * times[0]}, {counts[1] * times[1]}]"
