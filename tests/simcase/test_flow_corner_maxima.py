# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``I-CORNER-MAXIMA``: the flow documents say when the mesh sets their largest pressure and wall shear, at a corner where two
prescribed velocities differ (an inlet or a moving lid beside a wall)."""
import copy
import json
from pathlib import Path

import pytest

from simcase import Document, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def solved(name, size=None, change=None):
    document = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    if size:
        document["mesh"]["element_size"] = size
    if change:
        change(document)
    result = run(Document.from_dict(document), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "I-CORNER-MAXIMA"]


@pytest.mark.parametrize("name, path, corner", [
    ("flow_lid_cavity", "physics.flow.prescribed_velocity", "'top' and 'left'"),
    ("flow_channel_post", "physics.flow.prescribed_velocity", "'left' and 'bottom'"),
    ("flow_pipe_axisymmetric", "physics.flow.prescribed_velocity", "'bottom' and 'right'"),
    ("mhd_channel_brake2d", "physics.flow.prescribed_velocity", "'bottom' and 'left'"),
    ("species_channel_stokes_reactor", "physics.reactor.flow.prescribed_velocity", "'left' and 'bottom'"),
    ("flow_duct_stokes3d", "physics.flow.prescribed_velocity", "'bottom' and 'z0'")])
def test_a_jump_of_the_velocity_is_named_at_its_corners(name, path, corner):
    size = {"flow_lid_cavity": "0.125 mm", "flow_duct_stokes3d": "0.5 mm"}.get(name)
    result, found = solved(name, size)
    (note,) = found
    assert note.severity == "info" and note.path == path
    assert corner in note.message or " and ".join(reversed(corner.split(" and "))) in note.message
    if name == "flow_lid_cavity":
        run(result.doc, verbose=False)                              # the same document again: said once
        assert sum(d.code == "I-CORNER-MAXIMA" for d in result.doc.diagnostics) == 1


def test_where_no_prescribed_velocity_jumps_nothing_is_said():
    assert solved("mhd_pump2d", "4 mm")[1] == []                     # walls at rest and open ends
    assert solved("mhd_duct_thick_walls")[1] == []                   # a cross-section

    def all_at_rest(document):
        velocity = document["physics"]["flow"]["prescribed_velocity"]
        velocity["top"] = copy.deepcopy(velocity["left"])
        document["physics"]["flow"]["body_force_density"] = ["1 N/m^3", "0 N/m^3"]
    assert solved("flow_lid_cavity", "0.25 mm", all_at_rest)[1] == []


def test_a_developed_flow_is_zero_at_the_walls_and_does_not_jump():
    def developed(document):
        velocity = document["physics"]["flow"]["prescribed_velocity"]
        velocity["left"] = {"profile": "fully_developed", "mean_velocity": velocity["left"]}
    assert solved("flow_channel_post", change=developed)[1] == []

    def inlet(document):
        velocity = document["physics"]["reactor"]["flow"]["prescribed_velocity"]
        velocity["left"] = {"profile": "fully_developed", "mean_velocity": velocity["left"]}
    assert solved("species_channel_stokes_reactor", change=inlet)[1] == []

    def table(document):                                            # 1 mm/s down to the corner: it jumps there
        velocity = document["physics"]["flow"]["prescribed_velocity"]
        domain = next(iter(document["geometry"]["components"].values()))["domain"]
        velocity["left"] = {"profile": "table", "position": [[f"{domain['xmin']} mm", f"{domain['ymin']} mm"],
                                                             [f"{domain['xmin']} mm", f"{domain['ymax']} mm"]],
                            "values": [["1 mm/s", "0 mm/s"], ["0 mm/s", "0 mm/s"]]}
    (note,) = solved("flow_channel_post", change=table)[1]
    assert "'left' and 'bottom'" in note.message or "'bottom' and 'left'" in note.message
    assert "'top'" not in note.message


def test_the_largest_pressure_grows_with_every_refinement():
    """What the note says. One over the distance to the corner: the largest value about doubles with half the size."""
    largest = [solved("flow_channel_post", size)[0].summary()["maximum_pressure"]["value"] for size in ("0.5 mm", "0.25 mm", "0.125 mm")]
    assert largest[1] > 1.15 * largest[0] and largest[2] > 1.5 * largest[1]
