# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's bounds on the geometry a request may ask it to evaluate.

A ``2d`` or ``axisymmetric`` version 1 component costs about the square of its feature count to evaluate
for disjoint features, and more when every feature overlaps the others (256 overlapping circles took 524 s
to validate, 128 took 123 s, 64 took 28 s). Studio's document body reader (``bodies.read_envelope``) refuses
such a component with more than ``MAX_FEATURES_PER_COMPONENT`` features, counted as the raw list's length,
before a document is read or any geometry evaluated (``feature_count_refusal``). The heat and Joule routes
read their bodies themselves and keep their own region bound of 64 shapes, which comes first there.

A flat geometry block (no ``version``) lists ``geometry.shapes``; resolving them subtracts every later
shape from each one, so its cost grows with the square of their count (1024 small disjoint squares took
35 s to mesh). The same body reader refuses a flat block of more than ``MAX_SHAPES`` shapes
(``shape_count_refusal``), counted as the raw list's length.

A ``3d`` component is evaluated as prisms: each box, each slab layer of a ``layers`` feature, and
the triangles of each extrude's profile (an n-point polygon is cut into n - 2 triangles; a rect or
trapezoid is kept whole). Checking, drawing and cutting it pairs those prisms up, so the time grows
with their number. Studio's 3D routes refuse a component with more than ``MAX_PIECES_PER_COMPONENT``
pieces, counted from the raw document tree before it is read or any geometry is evaluated
(``piece_count_refusal``), whenever the reader would take the block as version 1 (a ``version``
equal to 1, so also 1.0 and true). Cylinders and spheres, meshed in meshloom's builder shapes, are not
counted. Python and the command line are not bounded. A body of any other shape is left to the
readers, which refuse it as before.

The bound does not bound every slow document: below it, a component of many slab layers with many
boxes can still take minutes to check (the engine's mesh estimate grows with the layers times the
footprint, which pieces do not count), and so can boxes or extrudes that cross one another (each
piece crossing many others); crossing extrudes also take minutes to cut a section.
"""
from __future__ import annotations

import json
import re

from simcase import reader

#: pieces per ``3d`` component that Studio's 3D routes evaluate
MAX_PIECES_PER_COMPONENT = 256
#: features per ``2d`` or ``axisymmetric`` component that Studio evaluates: the rule fixed before measuring
#: (any synchronous check over 60 s at 256, then 128, then 64) gave 64
MAX_FEATURES_PER_COMPONENT = 64
#: the component dimensions whose feature count is bounded
BOUNDED_DIMENSIONS = frozenset({"2d", "axisymmetric"})
#: shapes in a flat geometry block that Studio resolves: the rule fixed before measuring (the largest power
#: of two from 64 at which /api/validate and /api/mesh each answered in 10 s or less) gave 256
MAX_SHAPES = 256


_PLAIN = re.compile(r"[A-Za-z0-9_-]+")


def quoted_name(name: str) -> str:
    """A name from a request, quoted for Studio's words: in single quotes when it is plain (ASCII
    letters, digits, "_" and "-", as the engine's own refusals print a name), else as a JSON string,
    which escapes quotes, backslashes, control and non-ASCII characters."""
    return f"'{name}'" if _PLAIN.fullmatch(name) else json.dumps(name)


def _list_length(value) -> int:
    return len(value) if isinstance(value, list) else 0


def component_pieces(comp) -> int:
    """The pieces of a raw ``3d`` component tree: a box 1, each layer of a ``layers`` feature 1, an
    extrude of an n-point polygon n - 2 and of a rect or trapezoid 2; anything else 0 (the readers
    and the engine refuse what they do not take)."""
    features = comp.get("features") if isinstance(comp, dict) else None
    count = 0
    for f in features if isinstance(features, list) else ():
        if not isinstance(f, dict):
            continue
        kind = f.get("type")
        if kind == "box":
            count += 1
        elif kind == "layers":
            count += _list_length(f.get("layers"))
        elif kind == "extrude":
            profile = f.get("profile")
            shape = profile.get("type") if isinstance(profile, dict) else None
            if shape in ("rect", "trapezoid"):
                count += 2
            elif shape == "polygon":
                count += max(_list_length(profile.get("points")) - 2, 0)
    return count


def piece_count_refusal(doc) -> tuple[str, str] | None:
    """``(path, message)`` for the first ``3d`` component of a raw document tree with more pieces
    than ``MAX_PIECES_PER_COMPONENT``, or None (also for a tree of any other shape)."""
    geometry = doc.get("geometry") if isinstance(doc, dict) else None
    # the reader's own test (geometry_document._Reader: version != 1 refuses), so 1.0 and true count as 1
    if not isinstance(geometry, dict) or geometry.get("version") != 1:
        return None
    components = geometry.get("components")
    if not isinstance(components, dict):
        return None
    for name, comp in components.items():
        if not isinstance(comp, dict) or comp.get("dimension") != "3d":
            continue
        count = component_pieces(comp)
        if count > MAX_PIECES_PER_COMPONENT:
            # the form of the engine's own component refusals ("component 'c': ..."), the name quoted
            return (reader.display_path(["geometry", "components", name, "features"]),
                    f"component {quoted_name(name)}: {count} pieces (boxes, slab layers, and extrude profile "
                    f"points minus 2 each); Studio's 3D view takes at most {MAX_PIECES_PER_COMPONENT} per "
                    "component.")
    return None


def feature_count_refusal(doc) -> tuple[str, str] | None:
    """``(path, message)`` for the first ``2d`` or ``axisymmetric`` component of a raw document tree with more
    features than ``MAX_FEATURES_PER_COMPONENT``, or None (also for a tree of any other shape)."""
    geometry = doc.get("geometry") if isinstance(doc, dict) else None
    # the reader's own test (geometry_document._Reader: version != 1 refuses), so 1.0 and true count as 1
    if not isinstance(geometry, dict) or geometry.get("version") != 1:
        return None
    components = geometry.get("components")
    if not isinstance(components, dict):
        return None
    for name, comp in components.items():
        if not isinstance(comp, dict) or not isinstance(comp.get("dimension"), str):
            continue
        features = comp.get("features")
        if comp["dimension"] in BOUNDED_DIMENSIONS and isinstance(features, list) \
                and len(features) > MAX_FEATURES_PER_COMPONENT:
            # the form of the engine's own component refusals ("component 'xs': ..."), the name quoted
            return (reader.display_path(["geometry", "components", name, "features"]),
                    f"component {quoted_name(name)}: {len(features)} features; Studio takes at most "
                    f"{MAX_FEATURES_PER_COMPONENT} per component.")
    return None


def shape_count_refusal(doc) -> tuple[str, str] | None:
    """``(path, message)`` for a flat geometry block (no ``version``) of a raw document tree with more shapes
    than ``MAX_SHAPES``, or None (also for a tree of any other shape)."""
    geometry = doc.get("geometry") if isinstance(doc, dict) else None
    if not isinstance(geometry, dict) or "version" in geometry:
        return None
    shapes = geometry.get("shapes")
    if not isinstance(shapes, list) or len(shapes) <= MAX_SHAPES:
        return None
    return ("geometry.shapes", f"{len(shapes)} shapes in a flat geometry block; Studio takes at most {MAX_SHAPES}.")
