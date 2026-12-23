# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The Python warnings of a run as coded diagnostics of its document.

A kind turns the warnings it knows into diagnostics at the document's own paths. ``collecting`` stands around every
kind's run and takes the rest, so that no warning of an engine, or of a library under it, is left without a code:
``CODES`` names the engine classes with a code of their own, any other class becomes ``W-ENGINE``. Every warning is
also given again as the Python warning it was, under the caller's own filters.
"""

from __future__ import annotations

import warnings
from contextlib import contextmanager

__all__ = ["collecting"]

#: an engine's warning class -> the diagnostic code
CODES = {
    "CellPecletWarning": "W-CELL-PECLET-UNSTABILIZED",
    "CircuitRotorStepWarning": "W-ROTOR-STEP",
    "ContactResolutionWarning": "W-CONTACT-RESOLUTION",
    "ContactStepWarning": "W-CONTACT-STEP",
    "InflowWithoutInletValueWarning": "W-INFLOW-NO-INLET",
    "PhaseFieldLengthScaleWarning": "W-LENGTH-SCALE",
    "PhaseFieldResolutionWarning": "W-RESOLUTION",
    "RotorStepWarning": "W-ROTOR-STEP",
    "StaticFamilyNearCutoffWarning": "W-STATIC-MODES",
    "ThermoviscousResolutionWarning": "W-BOUNDARY-LAYER-MESH",
    "ThinFilmWarning": "W-THIN-FILM",
}
ENGINE = "W-ENGINE"
#: notices to programmers, not about a result
_NOTICES = (DeprecationWarning, PendingDeprecationWarning, FutureWarning, ImportWarning, ResourceWarning)


@contextmanager
def collecting(doc, name=None):
    """Record the warnings raised inside on ``doc`` at ``physics.<name>`` (its only entry by default), and on every
    document appended to the list this yields (a result's own copy). A text a diagnostic already carries is not added
    again. It records when the run raises too."""
    kept, docs = {}, [doc]

    def keep(message, category, filename, lineno, file=None, line=None):
        kept.setdefault((category, str(message), filename, lineno), message)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("always")
            warnings.showwarning = keep
            yield docs
    finally:
        where = name or next(iter(doc.data.get("physics") or {}), None)
        for (category, text, filename, _line) in kept:
            if not issubclass(category, _NOTICES) and "matplotlib" not in filename:
                _record(docs, category, text, "" if where is None else f"physics.{where}")
        for (category, _text, filename, line), message in kept.items():
            warnings.warn_explicit(message, category, filename, line)


def _record(docs, category, text, path):
    from physmat.units import Diagnostic
    code = CODES.get(category.__name__, ENGINE)
    found = Diagnostic(code, path, text if code != ENGINE else f"{category.__name__}: {text}")
    for doc in docs:
        diagnostics = getattr(doc, "diagnostics", None)
        if diagnostics is not None and not any(text and text in d.message for d in diagnostics):
            diagnostics.append(found)
