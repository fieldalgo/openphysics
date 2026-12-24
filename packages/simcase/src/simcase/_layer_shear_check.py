# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-LAYER-SHEAR``: a plate or shell of layers with a core so soft that plate theory does not hold (package-private;
``mechanics_shell`` and ``mechanics_shell_modes`` call ``after_solve``).

The shear stiffness itself comes from the equilibrium of the layers unless the document gives a ``shear_correction_factor``."""
from __future__ import annotations

from physmat.units import Diagnostic

from .diagnostics import report_late

CODE = "W-LAYER-SHEAR"
KEY = "shear_correction_factor"
#: part of the flexibility that the theory leaves out
LIMIT = 0.05


def after_solve(doc, solved, mesh, inputs, path) -> None:
    if "layers" not in inputs:
        return
    from galerkin.kernels import layer_shear_effect
    beyond = max((e.beyond for e in layer_shear_effect(mesh, solved, inputs)), default=0.0)
    if beyond > LIMIT:
        size = f"about {100 * beyond:.2g} %" if beyond < 0.3 else "tens of percent or more"
        report_late(doc, Diagnostic(CODE, f"{path}.{KEY}" if KEY in inputs else path, (
            f"whatever the {KEY}, plate theory is off by {size}, too flexible, because a layer is so soft that the stiff ones bend on "
            "their own. Solve it as a body, with mechanics.elasticity3d")))
