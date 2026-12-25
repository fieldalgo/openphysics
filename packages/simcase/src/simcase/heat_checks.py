# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-HEAT-BOUNDS``: galerkin's ``TemperatureBoundWarning`` in a document's log, one warning per finding.

galerkin's heat solves warn after the solve (kind "bounds": a temperature outside the range of the prescribed, ambient
and start temperatures, or a solve with no such bound that may overshoot; kind "heat": the surface temperature bends
within the face elements of a convective tag, so the heat through it is probably not mesh-converged). Two of
simcase's own checks answer for parts of that:

- ``W-CONVECTION-CORNER`` (simcase.convection_corner) estimates the heat rate that coarse elements get wrong where a
  convective tag meets a fixed temperature;
- ``W-TRANSIENT-OVERSHOOT`` (simcase.heat_range) checks the range of a transient heat document's temperatures.

Each records here what it judged. galerkin's warning is left out of the log only where that check ran on that
document and, for kind "heat", that tag: elsewhere (a document type it does not serve, a tag without a fixed
temperature beside it, a check that gave up) it is recorded as ``W-HEAT-BOUNDS``, its text verbatim.
"""
from __future__ import annotations

import re

CODE = "W-HEAT-BOUNDS"
CORNER = "W-CONVECTION-CORNER"
RANGE = "W-TRANSIENT-OVERSHOOT"
#: the tag a kind "heat" warning names (galerkin._temperature_bounds)
_TAG = re.compile(r"surface temperature on '([^']+)' bends")


def judged(doc, check, where) -> None:
    """Record that ``check`` judged ``doc`` at ``where`` (tags; ``"*"`` for the whole document)."""
    checks = getattr(doc, "heat_checks", None)
    if isinstance(checks, dict):
        checks.setdefault(check, set()).update(where)


def tag_of(message) -> str | None:
    found = _TAG.search(str(message))
    return None if found is None else found.group(1)


def answered_by(doc, message) -> str | None:
    """The code of simcase's own check that answers for this ``TemperatureBoundWarning`` on ``doc``, or None."""
    checks = getattr(doc, "heat_checks", None) or {}
    if getattr(message, "kind", "bounds") == "heat":
        tag = tag_of(message)
        return CORNER if tag is not None and tag in checks.get(CORNER, ()) else None
    return RANGE if "*" in checks.get(RANGE, ()) else None
