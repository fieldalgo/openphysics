# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The Python warnings of a run as coded diagnostics of its document.

A kind turns the warnings it knows into diagnostics at the document's own paths. ``collecting`` stands around every
kind's run and takes the rest, so that no warning of an engine, or of a library under it, is left without a code:
``CODES`` names the engine classes with a code of their own, any other class becomes ``W-ENGINE``. Every warning is
also given again as the Python warning it was, under the caller's own filters.
"""

from __future__ import annotations

import json
import sys
import warnings
from contextlib import contextmanager
from decimal import Decimal
from pathlib import Path

from . import heat_checks
from .diagnostics import note_unused_accepts

__all__ = ["collecting", "save"]

#: an engine's warning class -> the diagnostic code
CODES = {
    "AbsorbingFaceWarning": "W-ABSORBING-GUIDE",
    "AcousticCellsWarning": "W-WAVELENGTH-MESH",
    "AxisymmetricFluxWarning": "W-AXISYMMETRIC-FLUX",
    "CellPecletWarning": "W-CELL-PECLET-UNSTABILIZED",
    "CircuitRotorStepWarning": "W-ROTOR-STEP",
    "CoincidentBoundaryFacesWarning": "W-MOVING-COINCIDENT-FACES",
    "ContactResolutionWarning": "W-CONTACT-RESOLUTION",
    "ContactStepWarning": "W-CONTACT-STEP",
    "CoriolisWarning": "W-CORIOLIS-LEFT-OUT",
    "FrequencyRoundingWarning": "W-FREQUENCY-ROUNDING",
    "InflowWithoutInletValueWarning": "W-INFLOW-NO-INLET",
    "LockingWarning": "W-P1-LOCKING",
    "NearBucklingWarning": "W-NEAR-BUCKLING",
    "NegativeConcentrationStepWarning": "W-NEGATIVE-CONCENTRATION",
    "NegativeConcentrationWarning": "W-NEGATIVE-CONCENTRATION",
    "OpenCutWarning": "W-OPEN-CUT",
    "PhaseFieldLengthScaleWarning": "W-LENGTH-SCALE",
    "PhaseFieldResolutionWarning": "W-RESOLUTION",
    "PlasticLockingWarning": "W-P1-LOCKING",
    "RotorStepWarning": "W-ROTOR-STEP",
    "SkinDepthWarning": "W-SKIN-DEPTH",
    "StaticFamilyNearCutoffWarning": "W-STATIC-MODES",
    "StepErrorEstimateWarning": "W-STEP-ERROR-ESTIMATE",
    "StepHalvesWarning": "W-STEP-HALVES-DISAGREE",
    "TemperatureBoundWarning": "W-HEAT-BOUNDS",
    "ThermoviscousResolutionWarning": "W-BOUNDARY-LAYER-MESH",
    "ThinFilmWarning": "W-THIN-FILM",
}
#: the kind itself sums up all of a run's warnings of these classes in its own diagnostic with the code, in other words
_SUMMED_UP = {"NegativeConcentrationStepWarning", "StepErrorEstimateWarning", "StepHalvesWarning"}
ENGINE = "W-ENGINE"
#: notices to programmers, not about a result
_NOTICES = (DeprecationWarning, PendingDeprecationWarning, FutureWarning, ImportWarning, ResourceWarning)


@contextmanager
def collecting(doc, name=None):
    """Record the warnings raised inside on ``doc`` at ``physics.<name>`` (its only entry by default), and on every
    document appended to the list this yields (a result's own copy). A warning the run has already recorded word for
    word is not added again; matplotlib's own, about a picture and not a result, are left out. It records when the
    run raises too."""
    kept, docs = {}, [doc]
    before = len(getattr(doc, "diagnostics", None) or ())

    def keep(message, category, filename, lineno, file=None, line=None):
        kept.setdefault((category, str(message), filename, lineno), (message, _drawing(sys._getframe(1))))
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("always")
            warnings.showwarning = keep
            yield docs
    finally:
        where = name or next(iter(doc.data.get("physics") or {}), None)
        for (category, text, _file, _line), (_message, drawing) in kept.items():
            if not drawing and not issubclass(category, _NOTICES):
                _record(docs, before, category, text, "" if where is None else f"physics.{where}", _message)
        for one in docs:
            if getattr(one, "si", None) is not None:
                note_unused_accepts(one)
        for (category, _text, filename, line), (message, _drawing_) in kept.items():
            warnings.warn_explicit(message, category, filename, line)


def _drawing(frame) -> bool:
    """Whether matplotlib is at work in the calls that lead to ``frame``: it names its caller's file in a warning."""
    while frame is not None:
        if frame.f_globals.get("__name__", "").partition(".")[0] == "matplotlib":
            return True
        frame = frame.f_back
    return False


def _record(docs, before, category, text, path, message=None):
    """``before``: how many diagnostics the document had when the run began; an older one says nothing of this run.
    A galerkin ``TemperatureBoundWarning`` is left out where simcase's own check warned about the same finding on a
    document of the run (a kind warns on its own copy; simcase.heat_checks), and is ``W-HEAT-BOUNDS`` elsewhere."""
    from physmat.units import Diagnostic
    code = CODES.get(category.__name__, ENGINE)
    if category.__name__ == "TemperatureBoundWarning" and any(heat_checks.answered_by(d, message) for d in docs):
        return
    found = Diagnostic(code, path, text if code != ENGINE else f"{category.__name__}: {text}")
    for doc in docs:
        diagnostics = getattr(doc, "diagnostics", None)
        if diagnostics is None:
            continue
        said = any(d.severity == "warning" and (d.acknowledged is None or d.code == code)
                   and (d.message == text or d.message.endswith(f": {text}")
                        or d.code == code and category.__name__ in _SUMMED_UP) for d in diagnostics[before:])
        if not said:
            diagnostics.append(found)


def save(result, doc, out):
    """``result.save(out)``, with the warnings it raises recorded on ``doc`` and in the ``summary.json`` it wrote."""
    before = len(doc.diagnostics) if doc.si is not None else 0
    with collecting(doc):
        saved = result.save(out)
    added = list(doc.diagnostics[before:]) if doc.si is not None else []
    path = Path(out) / "summary.json"
    if added and path.is_file():
        from .results_common import dumps_summary
        summary = json.loads(path.read_text(encoding="utf-8"), parse_float=Decimal)      # its numbers as written
        summary["diagnostics"] = [*summary.get("diagnostics", ()), *(d.as_dict() for d in added)]
        path.write_text(dumps_summary(summary), encoding="utf-8")
    return saved
