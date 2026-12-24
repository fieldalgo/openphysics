# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Names that simcase writes into CSV cells as the document gives them: point, port, contact and coil names. A name
that starts with "=", "@", a tab or a carriage return is refused when the document is checked, since a spreadsheet
reads such a cell as a formula; nothing is prefixed, so every cell is the name as written. Names that start with
"+" or "-" ("+x", "-x face") are accepted: the docs say to import a name column as text."""
from __future__ import annotations

from .diagnostics import DocumentError

#: what a refused name may start with
FORMULA_STARTS = ("=", "@", "\t", "\r")
CODE = "E-NAME-FORMULA"

#: every CSV writer of simcase that writes a name a document gives, with the names it writes (checked by a test)
WRITERS = {
    "_response_points.py": "response point names (response_points.csv, harmonic and transient)",
    "em_driven3d.py": "port names (scattering.csv)",
    "studio/driven3d_runs.py": "port names (Studio's scattering CSV)",
    "em_tm0_axisymmetric.py": "port names (scattering.csv)",
    "em_eddy_axisymmetric.py": "coil names (impedance.csv)",
    "semiconductor2d.py": "contact names (the header of iv.csv)",
    "studio/heat3d_runs.py": "face provenance names (surface.csv): the CAD feature and part names they are built from",
    "mechanics_nonlinear3d.py": "support and prescribed-displacement names (the headers of force_displacement.csv)",
}


def check(name: str, where: str) -> None:
    """Refuse ``name`` at ``where`` when a spreadsheet would read its cell as a formula."""
    if isinstance(name, str) and name.startswith(FORMULA_STARTS):
        first = {"\t": "a tab", "\r": "a carriage return"}.get(name[0], repr(name[0]))
        raise DocumentError(f"the name {name!r} starts with {first}, which a spreadsheet reads as a formula; start it "
                            "with another character", path=where, code=CODE)
