# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-PLATE-MESH``: a finished plate document whose mesh is too coarse, or whose cells are too long, for its answer
(package-private; ``mechanics_shell`` and ``mechanics_shell_modes`` call ``after_solve`` for the plate types).

The estimate comes from the solution itself (``galerkin.kernels.plate_mesh_error``) and costs no other solve, but for a
plate with point forces that may be off: a solve on twice the cells decides about it. Only a document that is warned about is solved again, on finer meshes, to find a ``subdivision_count`` that is enough. The
reported answer does not change."""
from __future__ import annotations

import math
import time

import numpy as np
from physmat.units import Diagnostic

from .diagnostics import acknowledge
from .mechanics_mesh_check import rounding_floor

CODE = "W-PLATE-MESH"
#: estimated relative error of a static value that is reported, and of a frequency or load factor
STATIC, EIGEN = 0.03, 0.025
#: the same for the sizes of the parts of an eigenvalue's estimate together, which may cancel
EIGEN_PARTS = 0.10
#: the share of those limits that ends the search for a count, and the most triangles the search solves with
ENOUGH, MOST = 1.0 / 3.0, 20_000
#: seconds the search may take: it runs in every document that is warned about, asked for or not. A step that would not end within
#: them, by the time of the last solve and its triangles to the power ``GROWTH``, is not made
BUDGET, GROWTH = 10.0, 1.5


def _errors(mesh, solved, inputs, forces=True):
    """``(share, words)``: the largest estimated error as a share of what is reported, above one a warning, and what it
    says. ``forces``: with the most that may be lost beside a point force."""
    from galerkin.kernels import plate_mesh_error, plate_output_error, plate_point_force_error
    parts = plate_mesh_error(mesh, solved, inputs)
    if hasattr(solved, "strain_energy"):
        # the third part is what the deflection leaves out between the vertices, which the values at them do not lose
        deflection = float(parts[0, [0, 1, 3]].sum())
        peak, moments = plate_output_error(mesh, solved, inputs)
        # the moments follow the root of the load's work, whose error is the sum of all parts
        moments += float(parts[0].sum()) / 2.0
        found = [(abs(deflection) / STATIC, _about("the deflection", deflection)),
                 (abs(deflection - peak) / STATIC, _about("the largest deflection", deflection - peak)),
                 (abs(moments) / STATIC, _about("the moments", moments))]
        # beside a point force the mesh may lose more than that: at most this
        largest = float(np.abs(solved.deflection).max())
        most = max((abs(short) / largest for _, short, _ in plate_point_force_error(mesh, solved, inputs)), default=0.0)
        if forces and most > 0.0:
            most += abs(deflection - peak)
            found.append((most / STATIC, _about("the largest deflection", most)))
    else:
        modes = hasattr(solved, "frequency")
        parts = parts * (0.5 if modes else 1.0)            # a frequency's error is half that of its square
        name = "frequency" if modes else "load factor"
        found = [(abs(e) / EIGEN, _about(f"{name} {i + 1}", e)) for i, e in enumerate(parts.sum(axis=1))]
        found += [(size / EIGEN_PARTS, f"{name} {i + 1} may be off by up to about {100.0 * size:.2g} %")
                  for i, size in enumerate(np.abs(parts).sum(axis=1))]
    return max(found, key=lambda item: item[0])


def _measured(doc, mesh, solved, solve):
    """``_errors`` from a second solve on twice the cells, for a plate with point forces: the error falls with the squared
    cell size, so 4/3 of the change is it."""
    finer = doc.copy()
    finer.si["mesh"]["subdivision_count"] = [2 * int(n) for n in doc.si["mesh"]["subdivision_count"]]
    try:
        again = solve(finer)[:2]
    except ValueError:
        return None
    (w, m), (fine_w, fine_m) = _sizes(mesh, solved), _sizes(*again)
    if not (fine_w > 0.0 and fine_m > 0.0):
        return None
    lost = [4.0 / 3.0 * (1.0 - fine / own) for own, fine in ((w, fine_w), (m, fine_m))]          # of the own value
    off = [part / max(1.0 - part, 0.1) for part in lost]                                          # of the settled one
    return max(((abs(e) / STATIC, _about(what, e)) for what, e in zip(("the largest deflection", "the moments"), off)),
               key=lambda item: item[0])


def _sizes(mesh, solved):
    """The largest deflection and the root of the plate's integral of the squared moments."""
    corners = np.asarray(mesh.nodes)[np.asarray(mesh.triangles)][..., :2]
    one, two = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    area = np.abs(one[:, 0] * two[:, 1] - one[:, 1] * two[:, 0]) / 2.0
    return float(np.abs(solved.deflection).max()), \
        math.sqrt(float(area @ (np.asarray(solved.moment_per_width) ** 2 @ np.array([1.0, 1.0, 2.0]))))


def _about(what, error):
    verb = "are" if what.endswith("s") else "is"
    return f"{what} {verb} about {100.0 * abs(error):.2g} % too {'high' if error > 0 else 'low'}"


def after_solve(doc, mesh, solved, inputs, solve, limit):
    """Add the warning to ``doc``. ``solve(doc)`` gives ``(mesh, result, inputs)`` of a document like it; ``limit``: the
    most triangles its type takes."""
    if hasattr(solved, "strain_energy") and np.abs(solved.deflection).max(initial=0.0) <= rounding_floor(mesh, inputs):
        return                                   # held in its plane and heated evenly it does not bend: rounding has no mesh error
    share, words = _errors(mesh, solved, inputs)
    if share > 1.0 and hasattr(solved, "strain_energy") and inputs.get("force") and 4 * len(mesh.triangles) <= MOST:
        # the second solve may add a warning or correct its number, but not take one back: near and far errors may cancel in it
        measured, plain = _measured(doc, mesh, solved, solve), _errors(mesh, solved, inputs, forces=False)
        if measured is not None:
            share, words = measured if measured[0] > 1.0 else plain
    endless = _endless(mesh, solved, inputs)
    if not share > 1.0 and not endless:          # or no number: a solution lost to rounding has its own warnings
        return
    counts = [int(n) for n in doc.si["mesh"]["subdivision_count"]]
    domain = doc.si["geometry"]["domain"]
    sides = (float(domain["xmax"]) - float(domain["xmin"])) / counts[0], \
        (float(domain["ymax"]) - float(domain["ymin"])) / counts[1]
    coarse = f"the mesh is too coarse: {words}; {_shape(sides)}{_advice(doc, counts, share, solve, limit)}" if share > 1.0 else ""
    found = Diagnostic(CODE, "mesh.subdivision_count", "; ".join(filter(None, (coarse, endless))))
    (entry,) = doc.data["physics"].values()
    reason = (entry.get("accept") or {}).get(CODE)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


def _endless(mesh, solved, inputs):
    """What to say of a point force on a plate so thick that the deflection under it depends on the mesh, or ""."""
    if not hasattr(solved, "strain_energy") or not inputs.get("force"):
        return ""
    from galerkin.kernels import plate_point_force_error
    largest = float(np.abs(solved.deflection).max(initial=0.0))
    vertex, _, growth = max(plate_point_force_error(mesh, solved, inputs), key=lambda item: abs(item[2]))
    if not abs(growth) > STATIC * largest:
        return ""
    x, y = mesh.nodes[vertex][:2]
    return (f"the deflection under the point force at ({x:.4g}, {y:.4g}) m has no limit on a plate this thick: once the cells are as small "
            f"as the thickness, halving them adds about {100.0 * abs(growth) / largest:.2g} % each time; read the deflection away from the force")


def _shape(sides):
    ratio = max(sides) / min(sides)
    return f"its cells are {ratio:.2g} times as long as wide; " if ratio > 3.0 else ""


def _advice(doc, counts, share, solve, limit):
    """Double the split of the side that helps more until the estimate is small. Multiples keep every vertex."""
    times, tried, start, last = [1, 1], True, time.perf_counter(), None      # last: (triangles, seconds) of the slowest solve

    def triangles(t):
        return 2 * counts[0] * t[0] * counts[1] * t[1]

    def in_time(*grids):
        if last is None:
            return True
        ahead = sum(last[1] * (triangles(t) / last[0]) ** GROWTH for t in grids)
        return time.perf_counter() - start + ahead <= BUDGET

    def at(t):
        nonlocal last
        other, began = doc.copy(), time.perf_counter()
        other.si["mesh"]["subdivision_count"] = [n * k for n, k in zip(counts, t)]
        try:
            mesh, solved, inputs = solve(other)
        except ValueError:                       # the finer mesh is refused, as a buckling load that is not found
            return math.inf
        finally:
            seconds = time.perf_counter() - began
            last = (triangles(t), seconds) if last is None or seconds > last[1] else last
        return _errors(mesh, solved, inputs)[0]

    def further():
        # not solved: the error falls with the squared cell size; out of time, on the side that helped alone in the last step
        more = math.ceil(math.sqrt(share / ENOUGH))
        return [n * (more if helped in (None, side) else 1) for side, n in enumerate(times)]

    helped = None
    while share > ENOUGH:
        next_two = [t for t in ([2 * times[0], times[1]], [times[0], 2 * times[1]]) if triangles(t) <= MOST]
        if len(next_two) == 2 and not in_time(*next_two):
            times, tried = further(), False
            break
        found, helped = [(at(t), t) for t in next_two], None
        if len(found) < 2 or not all(math.isfinite(value) for value, _ in found):          # beyond what is tried, or refused
            times, tried = further(), False
            break
        first, second = sorted(found)
        if first[0] > 0.7 * share:                # neither side alone helps much
            both = [2 * times[0], 2 * times[1]]
            if triangles(both) > MOST or not in_time(both):
                times, tried = further(), False
                break
            share, times = min(at(both), share), both
        else:
            helped = 0 if first[1][0] > times[0] else 1
            share, times = first
    if triangles(times) > limit:
        return f"a mesh that is fine enough needs more than the {limit} triangles this type takes"
    return f"use mesh.subdivision_count [{counts[0] * times[0]}, {counts[1] * times[1]}]" + (
        "" if tried else ", which was not solved here; look whether it warns again")
