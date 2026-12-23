# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A solenoid's ends and the geometry's picometre grid: a height that is no whole number of picometres is put on that
grid in the geometry and not in the coil, and in a part under 0.5 mm the difference was taken for a coil end inside the
mesh."""
import copy
import json
from pathlib import Path

import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "magnetostatics_iron_rod_in_solenoid.json"


def small(height, coil_height=None):
    """The example a hundred times smaller, in um, ``height`` um high."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    part = data["geometry"]["components"]["coax"]
    part["length_unit"] = "um"
    part["domain"] = {key: 10.0 * value for key, value in part["domain"].items()}
    part["domain"]["zmax"] = height
    for feature in part["features"]:
        feature.update(r=10.0 * feature["r"], zmax=height)
    data["materials"]["iron"] = {"relative_permeability": 100}
    data["physics"]["field"]["coils"]["solenoid"].update(
        inner_radius="15 um", outer_radius="20 um", zmin="0 um", zmax=f"{coil_height or height!r} um")
    data["mesh"]["element_size"] = "5 um"
    return Document.from_dict(copy.deepcopy(data))


def test_a_height_between_two_picometres_solves_as_the_rounded_one():
    # 5.0000006 um lies 0.4 pm under the grid's 5.000001 um; the part is 80 um wide, 1e-9 of it 0.08 pm
    off, on = run(small(5.0000006), verbose=False), run(small(5.000001), verbose=False)
    assert off.inductance[0, 0] == pytest.approx(on.inductance[0, 0], rel=1e-6, abs=0)


def test_a_coil_end_inside_the_mesh_is_still_refused():
    with pytest.raises(DocumentError, match="cross z") as caught:
        run(small(5.0, coil_height=4.9), verbose=False)
    assert caught.value.path == "physics.field.coils.solenoid.zmax"
