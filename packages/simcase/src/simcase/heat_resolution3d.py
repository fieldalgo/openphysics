# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-HEAT-RESOLUTION`` for ``thermal.steady3d``: a 3D steady heat solve that quadratic elements move.

After a linear ``thermal.steady3d`` solve on at most ``MOST`` tetrahedra, the same problem is solved again on the same
mesh with quadratic (ten-node) elements, which are taken as the nearer answer. The highest and the lowest temperature of
the two solves give the error of the run at either end:

    e = (T_end - T_end,quadratic) / span,   span = max(T_max,quadratic - T_low, T_high - T_min,quadratic)

with ``T_low`` and ``T_high`` the lowest and highest temperature the document gives (held temperatures and ambients), or
the solve's own (as the 2D check, ``heat_resolution``). The end that moves more is judged; beyond ``LIMIT`` the document
warns, with the region where the quadratic solve moves most and an element size for it. A chip on a plate one or two
elements thick was 5 to 22 % off at its peak with no warning before; the quadratic solve's peak was within 1 % of a
converged reference in half of such runs and within 5.3 % in nine in ten.

``LIMIT`` is 3.5 % here and 2.5 % in 2D: in 3D, 2.5 % also warned in a third of the runs whose error could not be told
apart from 5 %, where 3.5 % warned in one in eight and missed none of the runs more than 5 % off.

The heat entry of a multiphysics document is checked alike, with the heat per element that a coupling brought; in a loop
once, on the last solve (``thermal3d._coupling_settled``).

The check reads the solve and writes no number of it. Where ``W-SOURCE-RESOLUTION`` or ``W-CONVECTION-CORNER`` has
already warned it says nothing more. It is not made, and ``SKIPPED`` says why, for a solve that is not linear in the
temperature or that quadratic elements do not take (a conductivity model or table, a conductivity that depends on the
direction, radiation, natural convection, radiation exchange, contact conductance, motion), for a held face whose
temperature is not one value, and where the document sets ``check_resolution`` to false. On a mesh of more than
``MOST`` tetrahedra it is not made either, and ``W-CHECK-FAILED`` says so: the quadratic solve takes 5.2 to 5.6 MB of
memory per thousand tetrahedra, some 1.1 GB at 200,000. A quadratic solve that fails leaves ``W-CHECK-FAILED`` too, and
the result as it was."""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .heat_contact import CODE as CONTACT
from .diagnostics import guarded_check
from .heat_resolution import ANSWERED, CODE, SKIPPED
from .heat_resolution import _skipped as _not_linear

LIMIT = 0.035          # of the span: beyond it the run's end is said to move
AIM = 0.025            # the error the advised element size is for, with the size law of linear elements
MOST = 90_000          # at most this many tetrahedra: beyond it the check is not made (its memory, about 500 MB)


def _skipped(arguments, held) -> str | None:
    """Why the check is not made for these arguments and held temperatures, or None."""
    why = _not_linear(arguments)
    if why is not None:
        return why
    if arguments.get("thermal_contact_conductance"):
        return "it has contact conductance"
    if any(not isinstance(v, (int, float)) for v in held.values()):
        return "a held temperature is not one value"
    return None


def _given(arguments, held, temperature) -> tuple[float, float]:
    """The lowest and the highest temperature the document gives (held temperatures and ambients), or the solve's own."""
    given = [float(v) for v in held.values()]
    given += [float(ambient) for _, ambient in (arguments.get("convection") or {}).values()]
    return (min(given), max(given)) if given else (float(np.min(temperature)), float(np.max(temperature)))


def _region_at(mesh, node) -> str | None:
    """The name of the region most of the tetrahedra around ``node`` are in, or None without regions."""
    names, regions = getattr(mesh, "region_names", None), getattr(mesh, "regions", None)
    if not names or regions is None:
        return None
    around = np.any(np.asarray(mesh.tets) == node, axis=1)
    counts = np.bincount(np.asarray(regions, dtype=int)[around], minlength=len(names))
    return str(names[int(np.argmax(counts))])


def error_of(temperature, fine, given) -> tuple[float, int, float] | None:
    """``(error, end, span)`` of the run's ``temperature`` against the quadratic ``fine`` at all its nodes, ``given`` the
    lowest and highest temperature the document gives: the end (0 the highest, 1 the lowest) that moves more, and its move
    over the span; None for one temperature all through."""
    low, high = given
    top, bottom = float(np.max(fine)), float(np.min(fine))
    span = max(top - low, high - bottom)
    if not np.isfinite(span) or not span > 1e-9 * max(1.0, abs(high)):
        return None
    ends_moved = ((float(np.max(temperature)) - top) / span, (float(np.min(temperature)) - bottom) / span)
    which = int(abs(ends_moved[1]) > abs(ends_moved[0]))
    return ends_moved[which], which, span


@guarded_check("The element size")
def flag(doc, mesh, arguments, temperature, held_faces, held, enabled=True, last_time=None) -> None:
    """Add ``W-HEAT-RESOLUTION`` (or ``I-HEAT-RESOLUTION-SKIPPED``, ``W-CHECK-FAILED``) to ``doc``, a ``thermal.steady3d``
    document: ``mesh`` and the galerkin ``arguments`` of its linear solve, its nodal ``temperature``, ``held_faces``
    ``{key: (F, 3) faces}`` (or a callable that gives them) and ``held`` ``{key: K}`` of its ``prescribed_temperature``; ``enabled`` False
    (``check_resolution: false``) says in one line that the check is off. ``last_time``: ``(t, initial temperature, s)`` of
    a ``thermal.transient3d`` run, whose last step is checked: ``arguments`` hold the source of that step, and s (T, 4)
    W/m^3 the heat stored over it at the vertices of each tetrahedron (``galerkin.kernels.last_step_heat_3d``); the
    sentence says that only the last time is checked, and the initial temperature counts among the given ones."""
    from physmat.units import Diagnostic

    from .diagnostics import SOLVE_FAILED, not_checked, report_late
    if callable(held_faces):                               # computed here, inside the guard
        held_faces = held_faces()
    if any(d.code in (*ANSWERED, CONTACT) for d in doc.diagnostics):   # smaller elements do not mend a contact without an area
        return                                                          # one finding, one warning
    name = next(iter(doc.si["physics"]))
    why = "check_resolution is false" if not enabled else _skipped(arguments, held)
    if why is not None:
        report_late(doc, Diagnostic(SKIPPED, f"physics.{name}", (
            f"the mesh was not checked against quadratic elements: {why}. Compare a run on a mesh refined once more, "
            "with half the element size")))
        return
    tetrahedra = len(mesh.tets)
    if tetrahedra > MOST:
        report_late(doc, Diagnostic("W-CHECK-FAILED", f"physics.{name}", (
            f"The element size was not checked: the mesh has {tetrahedra} tetrahedra, more than the {MOST} this check "
            "solves again with quadratic elements (some 500 MB more memory at that size). The result stands, but "
            "nothing is known of this error; compare a run on a mesh with half the element size, or set "
            "check_resolution to false to leave one line instead")))
        return
    from galerkin.thermal3d import solve_steady_heat_3d

    from .thermal3d_natural import tagged
    tags = {f"held {key}": faces for key, faces in held_faces.items()}
    quadratic_mesh = tagged(mesh, tags) if tags else mesh
    keep = ("thermal_conductivity", "heat_source_density", "inward_heat_flux", "convection")
    given = {key: arguments[key] for key in keep if arguments.get(key) is not None}
    if isinstance(given.get("thermal_conductivity"), Mapping):
        given["thermal_conductivity"] = dict(given["thermal_conductivity"])
    fixed = {f"held {k}": float(v) for k, v in held.items()}
    try:
        if last_time is None:
            quadratic = solve_steady_heat_3d(quadratic_mesh, element_order=2, prescribed_temperature=fixed, **given)
        else:                                  # the heat stored over the last step, linear inside each tetrahedron
            from galerkin.kernels import last_step_heat_3d
            quadratic = last_step_heat_3d(quadratic_mesh, prescribed_temperature=fixed,
                                          linear_heat_source_density=last_time[2], **given)
    except SOLVE_FAILED as exc:
        not_checked(doc, f"physics.{name}", "The element size", exc)
        return
    # every node of the quadratic solve, the mesh nodes then the mid-edge nodes: a peak between two vertices is seen
    fine = np.asarray(getattr(quadratic, "full_temperature", quadratic.temperature), dtype=float)
    if not np.all(np.isfinite(fine)):
        not_checked(doc, f"physics.{name}", "The element size",
                    ArithmeticError("the quadratic solve gave a temperature that is not finite"))
        return
    temperature = np.asarray(temperature, dtype=float)
    low_high = _given(arguments, held, temperature)
    if last_time is not None:
        low_high = (min(low_high[0], float(last_time[1])), max(low_high[1], float(last_time[1])))
    found = error_of(temperature, fine, low_high)
    if found is None:
        return                                                          # one temperature all through
    error, which, span = found
    nodes, cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=int)
    full_cells = np.asarray(getattr(getattr(quadratic, "quadratic_mesh", None), "tets", cells), dtype=int)
    beyond = regions_beyond(temperature, fine, cells, full_cells, mesh, low_high, span)
    if not abs(error) > LIMIT and not beyond:
        return
    edges = np.asarray(quadratic.quadratic_mesh.edges, dtype=int).reshape(-1, 2) if len(fine) > len(nodes) else np.zeros((0, 2), int)
    linear = np.concatenate([temperature, 0.5 * (temperature[edges[:, 0]] + temperature[edges[:, 1]])])
    moved = np.abs(fine - linear)                                       # the run is linear along each edge
    whole = abs(error) > LIMIT
    if whole:
        top = int(np.argmax(moved))
    else:                                                               # the worst region: where it moves most inside it
        inside = np.unique(full_cells[np.asarray(mesh.regions) == beyond[0][4]])
        top = int(inside[np.argmax(moved[inside])])
    point = nodes[top] if top < len(nodes) else 0.5 * (nodes[edges[top - len(nodes), 0]] + nodes[edges[top - len(nodes), 1]])
    node = top if top < len(nodes) else int(edges[top - len(nodes), 0])
    around = cells[np.any(cells == node, axis=1)]
    longest = max(float(np.linalg.norm(nodes[i] - nodes[j])) for cell in around for i in cell for j in cell)
    size = longest * AIM / (abs(error) if whole else beyond[0][0])
    where = ", ".join(f"{x:.4g}" for x in point)
    region = _region_at(mesh, node)
    from .thermal3d import is_extrude_route
    if is_extrude_route(doc.component):                                  # a lone layers feature takes no control
        give = ": give mesh.element_size, and the layers feature's element_size where it sets one, that size"
    elif region:
        give = (f": add {{\"select\": \"{region}\", \"element_size\": \"{size:.2g} m\"}} to mesh.controls, "
                "or give mesh.element_size that size")
    else:
        give = ": give mesh.element_size that size"
    give += ", then run again"
    place = f"({where}) m"
    said = lambda b: f"in {b[1]} the {b[2]} temperature is {100 * b[0]:.3g} % of its rise too {'high' if b[3] > 0 else 'low'}"
    if whole:
        what = (f"the {('highest', 'lowest')[which]} temperature is {100 * abs(error):.3g} % of the span "
                f"too {'high' if error > 0 else 'low'} on this mesh")
        end = float(temperature.max() if which == 0 else temperature.min())
        others = [b for b in beyond if not (b[2] == ("highest", "lowest")[which] and b[5] == end)]   # that end already said
    else:
        what = f"{said(beyond[0])} on this mesh, while both ends of the whole model are within {100 * LIMIT:.3g} %"
        if region and region != beyond[0][1]:
            place += f", where {beyond[0][1]} meets {region}"                  # the place lies on their boundary
        others = beyond[1:]
    rest = others[MORE:]
    counted = (f"; {len(rest)} more value{'s' if len(rest) > 1 else ''} in {len({b[1] for b in rest})} "
               f"region{'s' if len({b[1] for b in rest}) > 1 else ''} beyond {100 * LIMIT:.3g} % too") if rest else ""
    more = f" (and {'; '.join(said(b) for b in others[:MORE])}{counted})" if others else ""
    report_late(doc, Diagnostic(CODE, f"physics.{name}", (
        ("" if last_time is None else f"at the last time only (t = {float(last_time[0]):.4g} s; earlier times are not checked), ")
        + f"quadratic elements on this mesh move the temperature by {100 * float(moved.max()) / span:.3g} % of the span "
        f"at {place}, and {what}{more}: the elements there are too large for the heat that passes. "
        f"Use elements of about {size:.2g} m there{give} and see whether this check still warns. The size is an "
        "estimate for that place alone: on about 3 of 10 chips judged, the run at it stayed more than 5 % off, and "
        "this check warned again; then make it smaller once more")))


#: the most other regions a warning names after its first
MORE = 3


def regions_beyond(temperature, fine, cells, full_cells, mesh, given, span) -> list:
    """The regions whose highest or lowest temperature on the run is beyond LIMIT of its rise against the quadratic
    solve at the region's nodes (vertices and mid-edge nodes of its tetrahedra; a node two regions share counts in
    both), worst first: ``[(|error|, region, 'highest' or 'lowest', error, index, the run's value)]``. A value's rise is its height
    above the lowest given temperature, or its depth below the highest, whichever is larger, and at least a tenth
    of the ``span``, so that a region at nearly a given temperature does not divide by almost nothing. One region
    is the whole model, which the ends already answer for."""
    names = list(getattr(mesh, "region_names", []) or [])
    if len(names) < 2:
        return []
    regions = np.asarray(mesh.regions)
    low, high = given
    out = []
    for index, region in enumerate(names):
        chosen = regions == index
        if not chosen.any():
            continue
        vertices, every = np.unique(cells[chosen]), np.unique(full_cells[chosen])
        for word, run, quad in (("highest", temperature[vertices].max(), fine[every].max()),
                                ("lowest", temperature[vertices].min(), fine[every].min())):
            rise = max(float(quad) - low, high - float(quad), 0.1 * span)
            err = (float(run) - float(quad)) / rise
            if abs(err) > LIMIT:
                out.append((abs(err), str(region), word, err, index, float(run)))
    return sorted(out, key=lambda b: -b[0])
