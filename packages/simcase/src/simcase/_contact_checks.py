# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What galerkin's contact solvers say about a contact patch, at the pair of the document that it concerns."""
from __future__ import annotations

import re
import warnings

import numpy as np

from .diagnostics import DocumentError


#: the codes of these notes
CODES = ("W-CONTACT-MISSED", "W-CONTACT-COARSE", "W-CONTACT-PRESSURE")


def elements_to_edge(body, tag, contact):
    """The elements from the middle to the edge of the patch with the largest pressure, for a summary: None without contact and
    for a patch that covers its whole slave surface."""
    from galerkin.kernels import patch_elements
    mesh, nodes = body.mesh, np.asarray(contact.nodes, dtype=int)
    active = (np.asarray(contact.state) > 0 if hasattr(contact, "state")
              else np.isin(nodes, np.asarray(contact.active)))
    facets = mesh.tagged_faces[tag] if np.shape(mesh.nodes)[1] == 3 else mesh.boundary_edges[tag]
    pressure = np.asarray(contact.contact_pressure, dtype=float)
    found = patch_elements(mesh.nodes, facets, nodes, active, pressure, pressure)
    return None if found is None or not np.isfinite(found[1]) else float(found[1])


def solve_contact(solve, path, pairs):
    """``(solve(), [(code, path, message), ...])``. pairs: the names of the contact pairs in the engine's order. A missed
    contact is refused with ``E-DOMAIN`` at its pair; a turned body of a large-sliding solve (which names a body, not a
    pair) is noted at ``<path>.contact``; other warnings pass through. A path that does not settle raises galerkin's
    ContactConvergenceError with the notes of its converged part as ``notes``."""
    from galerkin.contact3d import (CoarseContactWarning, ContactConvergenceError, ContactRotationWarning,
                                    ContactPressureWarning, MissedContactError, MissedContactWarning)
    codes = {MissedContactWarning: "W-CONTACT-MISSED", CoarseContactWarning: "W-CONTACT-COARSE",
             ContactPressureWarning: "W-CONTACT-PRESSURE"}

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
