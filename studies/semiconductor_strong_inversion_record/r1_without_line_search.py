# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Post hoc diagnosis (record): gate R1 with the amendment-2 line search disabled."""
import galerkin._drift_diffusion as DD
DD.LINE_SEARCH = False
exec(open(__file__.replace("r1_without_line_search.py", "r1.py")).read())
