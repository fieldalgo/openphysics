# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The sign of the wall shear stress does not depend on whether a side or a selection names the wall."""
import numpy as np
import pytest

from simcase import Document, run
from test_shared_boundary_edges import named, with_selection


@pytest.mark.parametrize("name, side", [("flow_channel_post", "bottom"), ("flow_lid_cavity", "left")])
def test_a_wall_named_by_a_selection_has_the_shear_of_its_side(name, side):
    """The selection listed the edges the other way round, and the shear along them changed its sign."""
    shears = []
    for named_by in (side, "again"):
        d = named(name)
        d, entry = with_selection(d, side, next(iter(d["physics"].values()))["type"])
        held = entry["prescribed_velocity"]
        entry["prescribed_velocity"] = {named_by if k == side else k: v for k, v in held.items()}
        result = run(Document.from_dict(d), verbose=False)
        shears.append(np.asarray(result.solved.wall_shear_stress[named_by]))
    np.testing.assert_array_equal(*(np.sort(s, axis=-1) for s in shears))
