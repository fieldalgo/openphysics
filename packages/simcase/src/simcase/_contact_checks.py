# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What galerkin's contact solvers say about a contact patch, at the pair of the document that it concerns."""
from __future__ import annotations

import re
import warnings

from .diagnostics import DocumentError


def solve_contact(solve, path, pairs):
    """``(solve(), [(code, path, message), ...])``. pairs: the names of the contact pairs in the engine's order. A missed
    contact is refused with ``E-DOMAIN`` at its pair; a turned body of a large-sliding solve (which names a body, not a
    pair) is noted at ``<path>.contact``; other warnings pass through. A path that does not settle raises galerkin's
    ContactConvergenceError with the notes of its converged part as ``notes``."""
    from galerkin.contact3d import (CoarseContactWarning, ContactConvergenceError, ContactRotationWarning,
                                    MissedContactError, MissedContactWarning)
    codes = {MissedContactWarning: "W-CONTACT-MISSED", CoarseContactWarning: "W-CONTACT-COARSE"}

    def at_pair(message):
        found = re.match(r"contact pair (\d+)", message)
        return f"{path}.contact.{pairs[int(found.group(1))]}", message[found.end():].lstrip(":, ")

    notes = []
    stopped = None
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            solved = solve()
        except MissedContactError as exc:
            where, text = at_pair(str(exc))
            raise DocumentError(f"{where}: {text}", path=where, code="E-DOMAIN") from exc
        except ContactConvergenceError as exc:
            stopped = exc                     # its converged part's warnings are among those caught; it is raised below
    for w in caught:
        if w.category in codes:
            notes.append((codes[w.category], *at_pair(str(w.message))))
        elif w.category is ContactRotationWarning:
            notes.append(("W-CONTACT-ROTATION", f"{path}.contact", str(w.message)))
        else:
            warnings.warn_explicit(w.message, w.category, w.filename, w.lineno)
    if stopped is not None:
        stopped.notes = notes
        raise stopped
    return solved, notes
