# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Diagnostics made from the warnings that galerkin raises during a document's solve."""
from __future__ import annotations

import warnings
from contextlib import contextmanager

from .diagnostics import acknowledge

WAVES, SKIN, GUIDE = "W-WAVE-CELLS", "W-SKIN-DEPTH", "W-ABSORBING-GUIDE"


def add(doc, code, where, said) -> None:
    """Append a warning at ``where``, acknowledged when the physics entry's ``accept`` gives a reason for ``code``."""
    from physmat.units import Diagnostic
    name = next(iter(doc.si["physics"]))
    reason = ((doc.data.get("physics") or {}).get(name, {}).get("accept") or {}).get(code)
    found = Diagnostic(code, where, said)
    doc.diagnostics.append(found if reason is None else acknowledge(found, reason))


@contextmanager
def noted(doc, category, code, where="mesh.element_size", names=None):
    """Within it, warnings of ``category`` are held back; the one with the largest ``error`` becomes the diagnostic ``code`` at
    ``where``. Every other warning is raised again. names: {the document's name of a boundary: the solver's tag}."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield
    mine = [w.message for w in caught if issubclass(w.category, category)]
    for w in caught:
        if not issubclass(w.category, category):
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    if mine:
        worst = max(mine, key=lambda m: getattr(m, "error", 0.0))
        said = str(worst)
        for name, tag in (names or {}).items():
            said = said.replace(repr(tag), repr(name))
        count = len({str(m) for m in mine})
        add(doc, code, where, said + ("" if count == 1 else f". {count} of the frequencies are above the limit; this is the worst"))


def note_skin_of_sines(doc, inputs) -> None:
    """``W-SKIN-DEPTH`` of a transient whose drives are all sines, at the highest frequency; not of a region with a ``bh_model``, whose
    permeability changes."""
    import numpy as np
    from galerkin.eddy_current3d import SkinDepthWarning, note_skin
    p = next(iter(doc.si["physics"].values()))
    drives = [port.get("current", port.get("voltage")) for kind in ("conductors", "coils") for port in (p.get(kind) or {}).values()]
    if not drives or not all(isinstance(d, dict) and d["waveform"] == "sine" for d in drives):
        return
    omega = 2*np.pi*max(float(d["frequency"]) for d in drives)
    count = inputs.mesh.num_tets
    iron = {inputs.mesh.region_names[k] for k in np.unique(np.asarray(inputs.mesh.regions)[inputs.iron])}
    with noted(doc, SkinDepthWarning, SKIN):
        note_skin(inputs.mesh, np.broadcast_to(inputs.electrical_conductivity, count), np.broadcast_to(inputs.relative_permeability, count),
                  omega, 1, left_out=iron)
