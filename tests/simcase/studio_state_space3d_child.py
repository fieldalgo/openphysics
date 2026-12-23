# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The solve child of Studio's reduced models with one addition for the Cancel test: while it factors a large matrix, a
file ``factoring`` lies in its folder's parent, named by ``MARK``. The child is Studio's own otherwise."""
import os
from pathlib import Path

MARK = "OPENPHYSICS_TEST_FACTORING"
LARGE = 20_000


def child(doc, component, workdir, conn):
    from galerkin import _state_space3d
    from simcase.studio import state_space3d_runs
    real, mark = _state_space3d.factor, Path(os.environ[MARK])

    def factor(matrix):
        if matrix.shape[0] < LARGE:
            return real(matrix)
        mark.write_text(str(os.getpid()), encoding="utf-8")
        try:
            return real(matrix)
        finally:
            mark.unlink()

    _state_space3d.factor = factor
    state_space3d_runs.child(doc, component, workdir, conn)
