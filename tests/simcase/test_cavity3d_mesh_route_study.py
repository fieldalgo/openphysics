# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""QE5 (study, recorded only, no gate): the wall-loss Q of em.cavity3d on the mesh route.

Pre-registered 2026-12-04: the empty unit cube with copper (58 MS/m) on z0 and every other wall PEC, the first
group of three modes (k^2 = 2 pi^2 for PEC walls), meshed by ``mesh.element_size`` at 0.24, 0.12 and 0.06 m,
against ``refsol.wall_loss.wall_loss_modes`` (the conductor-loss Q of each mode of the box, the degenerate
group resolved by the loss). The sorted Q of the three modes and their relative differences are printed.
No gate: the engine's lossy-wall checks are the box solver's (``tests/galerkin/test_cavity_wall_loss.py``)
and its extruded-mesh comparison (``tests/galerkin/test_cavity_mesh.py``, M3); the time and memory of the
mesh route are in ``studies/cavity3d_mesh_route_size.py`` (QE9).
"""

import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from refsol.wall_loss import wall_loss_modes  # noqa: E402
from simcase import Document, run  # noqa: E402

import test_cavity3d_mesh_route as route  # noqa: E402

COPPER = 5.8e7


def test_qe5_the_wall_loss_q_of_the_first_group_is_recorded():
    reference = wall_loss_modes(box_size=(1.0, 1.0, 1.0), frequency_limit=route.frequency(2.5 * math.pi ** 2),
                                electrical_conductivity={"z0": COPPER})
    q_ref = np.sort([m.quality_factor for m in reference][:3])
    for h in (0.24, 0.12, 0.06):
        data = route.cavity(boundary={"electrical_conductivity": {"z0": "58 MS/m"}}, count=3, h=h)
        result = run(Document.from_dict(data), verbose=False)
        q = np.sort(np.asarray(result.quality_factor, dtype=float))
        print(f"QE5 h {h} m: Q {q.round(1).tolist()}, reference {q_ref.round(1).tolist()}, relative "
              f"{(q / q_ref - 1).round(5).tolist()} (recorded, not gated)")
