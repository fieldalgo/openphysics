# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-HEAT-BOUNDS``: galerkin's ``TemperatureBoundWarning`` in a document's log, one warning per finding.

galerkin's heat solves warn after the solve (kind "bounds": a temperature outside the range of the prescribed, ambient
and start temperatures, or a solve with no such bound that may overshoot; kind "heat": the surface temperature bends
within the face elements of a convective tag, so the heat through it is probably not mesh-converged). Two of
simcase's own checks speak about parts of that:

- ``W-CONVECTION-CORNER`` (simcase.convection_corner): the heat rate that coarse elements get wrong where a convective
  tag meets a fixed temperature, at ``physics.<entry>.convection.<tag>.heat_transfer_coefficient``;
- ``W-TRANSIENT-OVERSHOOT`` (simcase.heat_range): a temperature of a transient heat document outside its range.

galerkin's warning is left out of a document's log only where that check warned on the same document and, for kind
"heat", on the same tag: then the finding has its warning. Where the other check is silent, or did not run, it is
recorded as ``W-HEAT-BOUNDS``, its text verbatim. A check that ran and stayed silent does not answer: on the stored
cases where the two heat-rate estimates disagree the corner check missed errors above 5 % that galerkin's caught
(4 of the 20 judged held-out cases), so a silent corner check would drop a right warning.
"""
from __future__ import annotations

import re

CODE = "W-HEAT-BOUNDS"
CORNER = "W-CONVECTION-CORNER"
RANGE = "W-TRANSIENT-OVERSHOOT"
#: the tag a kind "heat" warning names (galerkin._temperature_bounds)
_TAG = re.compile(r"surface temperature on '([^']+)' bends")
#: the tag a W-CONVECTION-CORNER warning is at
_CORNER_PATH = re.compile(r"^physics\.[^.]+\.convection\.(.+)\.heat_transfer_coefficient$")


def tag_of(message) -> str | None:
    found = _TAG.search(str(message))
    return None if found is None else found.group(1)


def answered_by(doc, message) -> str | None:
    """The code of simcase's own warning that already speaks for this ``TemperatureBoundWarning`` on ``doc``, or
    None (then it is W-HEAT-BOUNDS)."""
    diagnostics = list(getattr(doc, "diagnostics", None) or ())
    if getattr(message, "kind", "bounds") == "heat":
        tag = tag_of(message)
        for d in diagnostics:
            found = _CORNER_PATH.match(d.path or "") if d.code == CORNER else None
            if found is not None and tag is not None and found.group(1) == tag:
                return CORNER
        return None
    return RANGE if any(d.code == RANGE for d in diagnostics) else None
