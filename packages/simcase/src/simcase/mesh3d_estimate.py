# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The ``I-MESH-ESTIMATE`` of a ``3d`` component without meshing it (``estimate_mesh3d``).

``build_mesh3d`` checks the estimate T = 6.3 integral(dV / s^3), s = min(h_r, 1.2 lfs) (the element size,
smaller in thin layers and gaps), against ``mesh.element_count_limit``
and then meshes in the same call. A caller that must know the estimate before it decides to mesh
(Studio refuses before it starts a meshing process) calls this instead. It is one call to
``geometry_engine3d._prepare``, which is everything ``build_mesh3d`` does before meshloom, so every
refusal that blocks meshing blocks the estimate too, in the same words, with no second list to keep
in step. Only the hand-off's ``estimate`` and ``max_points`` and the diagnostic are read: the
complex may be absent on other hand-off routes. A lone slab ``layers`` component, which ``build_mesh3d``
leaves to the ``meshine.extrude`` route, is counted on that route instead (``_extrude_estimate``).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from . import geometry_engine3d as _engine

__all__ = ["Mesh3DEstimate", "estimate_mesh3d", "START_SECONDS", "SECONDS_PER_TETRAHEDRON", "mesh_seconds",
           "mesh_seconds_text", "mesh_time_text"]

#: The estimated meshing time of the meshloom and builder routes (an estimate, not a bound): START_SECONDS (the
#: mesh job's start and its result read) plus SECONDS_PER_TETRAHEDRON per estimated tetrahedron.
#: Measured on one machine class, not guaranteed (docs/packages/simcase/geometry_engine3d.md,
#: "Meshing time"; studies/mesh3d_time_bound_study.py).
START_SECONDS = 2.0
SECONDS_PER_TETRAHEDRON = 2.6e-4
#: the extrude route's time per tetrahedron (s), not measured; kept from before the estimate above
EXTRUDE_SECONDS_PER_TETRAHEDRON = 6e-4


def mesh_seconds(tetrahedra: float) -> float:
    """The estimated time (s) of a meshloom or builder mesh of ``tetrahedra`` estimated tetrahedra."""
    return START_SECONDS + SECONDS_PER_TETRAHEDRON * tetrahedra


def _time_words(seconds) -> str | None:
    """An estimated time without "about": "45 s", "2 min"; None for a value that is not a finite,
    non-negative number of seconds."""
    if isinstance(seconds, bool) or not isinstance(seconds, (int, float)) or not math.isfinite(seconds) or seconds < 0:
        return None
    return f"{max(1, math.ceil(seconds))} s" if seconds < 60 else f"{max(1, math.ceil(seconds / 60))} min"


def mesh_time_text(seconds) -> str:
    """An estimated mesh time in words, as Studio and the geometry lab page write it (``meshTimeText``
    in workspace-mesh-time.mjs; both follow tests/simcase/mesh_time_text_cases.json): rounded up,
    whole seconds under 60 s, whole minutes from 60 s ("about 45 s" for 44.4 s, "about 2 min" for
    60.1 s), and "time not estimated" for a value that is not a finite, non-negative number."""
    words = _time_words(seconds)
    return "time not estimated" if words is None else f"about {words}"


def extrude_seconds_text(seconds: float) -> str:
    """The extrude route's rough range, from two thirds of ``seconds`` to ``seconds``, in the same
    rounding: "roughly 12 s to 18 s", or "roughly 2 min" when both ends read alike."""
    low, high = _time_words(seconds * 2 / 3), _time_words(seconds)
    return f"roughly {high}" if low == high else f"roughly {low} to {high}"


def mesh_seconds_text(tetrahedra: float) -> str:
    """The end of the engine's and the builder route's ``I-MESH-ESTIMATE`` (one definition for both
    routes): the estimate in ``mesh_time_text``'s words, and what it rests on. It names no constant and no path, so
    the words stay true when the constants move; the constants, the measured documents and where
    the estimate does not hold are in docs/packages/simcase/geometry_engine3d.md, "Meshing time"."""
    return (f"{mesh_time_text(mesh_seconds(tetrahedra))} (estimated from the element count; a document whose "
            "count is under-estimated, or a slower machine, can take longer)")


@dataclass(frozen=True)
class Mesh3DEstimate:
    """``estimate_mesh3d``'s result: the component, the estimated tetrahedra T (rounded to an
    integer), the limit in effect (``mesh.element_count_limit``), the estimated meshing time in seconds
    (``mesh_seconds``; the extrude route's rough 0.6 ms per tetrahedron), and ``diagnostics``: the ``I-MESH-ESTIMATE`` diagnostic ``build_mesh3d`` adds, and its
    ``I-MESH-GRADING-CAPPED`` for each distance grading that is meshed with a longer distance.
    ``route`` is ``"meshloom"``, ``"builder"`` or ``"extrude"``; ``count`` says what ``tetrahedra``
    is: ``"estimate"`` (T = 6.3 integral(dV/s^3) on the meshloom route, 6.3 sum(V/h^3) on the builder
    route), ``"exact"`` or ``"lower bound"`` (the extrude route)."""

    component: str
    tetrahedra: int
    limit: int
    seconds: float
    diagnostics: tuple
    route: str = "meshloom"
    count: str = "estimate"


def route_of(comp) -> str:
    """The route that meshes a parsed ``3d`` component: "extrude" for a lone ``layers`` feature (meshine's
    extruder), "builder" for cylinders and spheres in a meshloom builder shape, "meshloom" otherwise (boxes,
    layers and extrudes through ``geometry_engine3d``, general cylinders and spheres through
    ``geometry_curved3d``). The one rule ``mesh3d_route``, ``estimate_mesh3d`` and the 3D kinds use."""
    from . import geometry_builders3d as builders
    from . import thermal3d
    if thermal3d.is_extrude_route(comp):
        return "extrude"
    if builders.has_curved(comp) and builders.builder_shape(comp) is not None:
        return "builder"
    return "meshloom"


def mesh3d_route(document, component: str | None = None) -> str:
    """``"meshloom"``, ``"builder"`` or ``"extrude"``: which route meshes the document's ``3d`` component
    (``component`` as ``build_mesh3d`` picks it), from the parsed geometry alone, with no estimate and no
    meshing, so it answers when the estimate is refused. A document the parser refuses raises its
    ``GeometryError`` unchanged; a component that is not ``3d`` is refused as ``build_mesh3d`` refuses it."""
    from .geometry_document import GeometryError, _pick, parse
    comp = _pick(parse(getattr(document, "data", document)), component)
    if comp.dimension != "3d":
        raise GeometryError(f"component {comp.name!r}: the 3D engine takes 3d components; 2d and axisymmetric "
                            "ones go through simcase.geometry_engine")
    return route_of(comp)


def estimate_mesh3d(document, component: str | None = None) -> Mesh3DEstimate:
    """The estimate of ``build_mesh3d(document, component)`` without meshing (experimental).

    Raises the ``GeometryError`` ``build_mesh3d`` raises before meshing: ``E-MESH-ESTIMATE`` above
    the limit, ``E-CONTRACT``, ``E-3D-COMBINATION`` and the others, in the same words.

    A component holding only one slab ``layers`` feature, which ``build_mesh3d`` refuses for the
    ``meshine.extrude`` route (``build_thermal3d_mesh``), gets the extrude route's own count, 3 x
    footprint triangles x solid sub-layers (``thermal3d.extrude_count``): exact (the 2D footprint
    meshed, about 30-40 ms) when the footprint's lower bound A / (0.468 h^2) is at most 10,000
    triangles, otherwise that lower bound, worded as one. The limit refuses either; when only the
    lower bound is known and it is under the limit, ``build_thermal3d_mesh`` checks the exact count
    after the footprint mesh and before extruding. The seconds are rough there (no extrude speed)."""
    from .geometry_document import _pick, parse
    from . import thermal3d
    data = getattr(document, "data", document)
    model = parse(data)
    comp = _pick(model, component)
    if comp.dimension == "3d" and thermal3d.is_extrude_route(comp):
        return _extrude_estimate(data, model, comp)
    _, comp, handoff, info = _engine._prepare(document, component)
    estimate = float(handoff.estimate)
    return Mesh3DEstimate(comp.name, round(estimate), int(handoff.max_points),
                          mesh_seconds(estimate), (info, *getattr(handoff, "notes", ())),
                          route_of(comp), "estimate")


def _extrude_estimate(data, model, comp) -> Mesh3DEstimate:
    from physmat.units import Diagnostic
    from . import thermal3d
    thermal3d.refuse_extrude_controls(data)
    limit = _engine._mesh_options(data, comp)["element_count_limit"]
    found = thermal3d.extrude_count(model, comp, thermal3d._element_size(data, model, comp))
    n, exact = found["tetrahedra"], found["exact"]
    if n > limit:
        raise thermal3d.extrude_limit_error(comp, n, limit, exact=exact)
    seconds = n * EXTRUDE_SECONDS_PER_TETRAHEDRON
    what = (f"{n} tetrahedra on the extrude route (3 x {found['footprint_triangles']} footprint triangles x "
            f"{found['sub_layers']} sub-layers)" if exact else
            f"at least {n} tetrahedra (extrude route; the exact count is known after the footprint mesh)")
    info = Diagnostic("I-MESH-ESTIMATE", f"geometry.components.{comp.name}",
                      f"{what}; meshing takes {extrude_seconds_text(seconds)} (rough: the extrude route "
                      "was not measured)")
    return Mesh3DEstimate(comp.name, n, int(limit), seconds, (info,), "extrude",
                          "exact" if exact else "lower bound")
