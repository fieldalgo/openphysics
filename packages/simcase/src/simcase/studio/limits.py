# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Studio's bounds on the geometry a request may ask it to evaluate.

Evaluating a version 1 component costs about the square of its feature count for disjoint features,
and more when every feature overlaps the others. Studio's body readers (``bodies.read_envelope`` and
``thermal_api.read_request``) refuse a component with more than ``MAX_FEATURES_PER_COMPONENT``
features in one of the ``BOUNDED_DIMENSIONS``, counted as the raw list's length, before a document
is read or any geometry evaluated. Python and the command line are not bounded. A body of any other
shape is left to the readers, which refuse it as before.
"""
from __future__ import annotations

import json
import re

from simcase import reader

#: features per component that Studio evaluates
MAX_FEATURES_PER_COMPONENT = 256
#: the component dimensions whose feature count is bounded
BOUNDED_DIMENSIONS = frozenset({"2d", "axisymmetric"})


_PLAIN = re.compile(r"[A-Za-z0-9_-]+")


def quoted_name(name: str) -> str:
    """A name from a request, quoted for Studio's words: in single quotes when it is plain (ASCII
    letters, digits, "_" and "-", as the engine's own refusals print a name), else as a JSON string,
    which escapes quotes, backslashes, control and non-ASCII characters."""
    return f"'{name}'" if _PLAIN.fullmatch(name) else json.dumps(name)


def feature_count_refusal(doc) -> tuple[str, str] | None:
    """``(path, message)`` for the first bounded component of a raw document tree with more features
    than ``MAX_FEATURES_PER_COMPONENT``, or None (also for a tree of any other shape)."""
    geometry = doc.get("geometry") if isinstance(doc, dict) else None
    if not isinstance(geometry, dict) or type(geometry.get("version")) is not int or geometry["version"] != 1:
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
