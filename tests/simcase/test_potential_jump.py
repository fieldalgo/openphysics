# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-POTENTIAL-JUMP``: two boundaries at different potentials that meet without a gap. The charge (the current) near
their corner grows by the same amount at every halving of the element, 2 V / pi times the permittivity (the
conductivity) at a right angle; the warning says so, and is absent at equal potentials and across a gap."""
import copy
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from simcase import Document, em_axisymmetric, em_electrostatics2d, em_electrostatics3d, run

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
KINDS = ("em.electrostatics2d", "em.electrostatics3d", "electrochemistry.secondary2d", "electrochemistry.tertiary2d")
EPS0 = 8.8541878128e-12


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))


def solve(doc):
    result = run(Document.from_dict(doc), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-POTENTIAL-JUMP"]


def plates(potentials, size="0.25 mm"):
    doc = example("em_electrostatics_two_layer_capacitor")
    doc["physics"]["field"]["prescribed_electric_potential"] = potentials
    doc["mesh"]["element_size"] = size
    return doc


def cell(potentials, size="0.1 mm"):
    doc = example("electrochemistry_secondary_cell")
    del doc["geometry"]["components"]["cell"]["features"]
    del doc["physics"]["cell"]["electrodes"]
    doc["physics"]["cell"]["prescribed_electric_potential"] = potentials
    doc["mesh"]["element_size"] = size
    return doc


def box(potentials, matrix=None, size="0.5 mm"):
    doc = example("conjugate_block_duct3d")
    doc["geometry"]["components"]["duct"].update(
        domain={"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1}, features=[],
        background={"material": "air"}, selections={
            n: {"boundary": f"domain.{face}"} for n, face in (("west", "x0"), ("east", "x1"), ("south", "y0"))})
    doc["materials"] = {"air": {"relative_permittivity": 1}}
    entry = {"type": "em.electrostatics3d", "prescribed_electric_potential": potentials}
    if matrix is not None:
        entry["capacitance_matrix"] = {"ground": matrix}
    doc["physics"] = {"field": entry}
    doc["mesh"] = {"element_size": size}
    return doc


def stub():
    """What the check reads of a validated document: two names 1 V apart, on an axisymmetric component."""
    entry = {"prescribed_electric_potential": {"a": 0.0, "b": 1.0}}
    return SimpleNamespace(sole_physics=lambda: ("f", entry), si={"physics": {"f": entry}},
                           component=SimpleNamespace(dimension="axisymmetric"), diagnostics=[])


@pytest.mark.parametrize("order", [("bottom", "left"), ("left", "bottom")])
def test_touching_plates_warn_and_their_charge_grows_with_every_halving(order):
    volts = {"bottom": "0 V", "left": "5 V"}
    charge = []
    for size in ("0.125 mm", "0.0625 mm", "0.03125 mm"):
        result, warnings = solve(plates({t: volts[t] for t in order}, size))
        charge.append(result.charge["left"])
        assert [d.path for d in warnings] == [f"physics.field.prescribed_electric_potential.{order[1]}"]
        for word in ("grows without bound", "values of this mesh", "Leave a gap", "'left' (5 V)", "'bottom' (0 V)"):
            assert word in warnings[0].message
    # sigma = eps V / (angle r) on each plate, integrated from the element to a fixed distance (substrate, 4.4)
    step = 4.4 * EPS0 * 5 / (math.pi / 2) * math.log(2)
    assert np.diff(charge) == pytest.approx([step, step], rel=0.02)


@pytest.mark.parametrize("potentials", [
    {"bottom": "1 V", "left": "1000 mV"},                                     # one potential
    {"bottom": "0 V", "top": "5 V"}])                                          # the whole height between them
def test_plates_that_agree_or_do_not_touch_give_no_warning(potentials):
    assert solve(plates(potentials))[1] == []


def test_a_small_difference_is_written():
    _result, warnings = solve(plates({"bottom": "5 V", "left": "5.0000001 V"}))
    assert "(5 V)" in warnings[0].message and "'left' (5.0000001 V), 1e-07 V apart" in warnings[0].message


def test_a_gap_beside_the_corner_takes_the_warning_away():
    doc = plates({"plate": "0 V", "left": "5 V"})
    component = doc["geometry"]["components"]["capacitor"]
    component["features"] = [{"name": "electrode", "type": "rect", "x": 0.5, "y": 0, "w": 2, "h": 0.5, "material": None}]
    component["selections"] = {"plate": {"boundary": {"any": ["electrode"]}}}
    doc["materials"].pop("substrate")
    assert solve(doc)[1] == []
    component["features"][0]["x"] = 0
    assert [d.path for d in solve(doc)[1]] == ["physics.field.prescribed_electric_potential.left"]


def test_a_common_point_on_the_symmetry_axis_does_not_count():
    """The surface charge goes as 1/r and the area as r dr: finite. Off the axis the same mesh warns."""
    for r, expected in ((0.0, 0), (1.0, 1)):
        doc = stub()
        mesh = SimpleNamespace(nodes=np.array([[r, 0.0], [r + 1, 0.0], [r + 1, 1.0]]),
                               boundary_edges={"a": [[0, 1]], "b": [[0, 2]]})
        em_electrostatics2d._flag_potential_jump(doc, mesh)
        assert len(doc.diagnostics) == expected


def test_faces_warn_at_a_common_edge_and_not_at_a_common_vertex():
    _result, warnings = solve(box({"west": "0 V", "south": "1 V"}))
    assert [d.path for d in warnings] == ["physics.field.prescribed_electric_potential.south"]
    assert solve(box({"west": "0 V", "east": "1 V"}))[1] == []
    assert solve(box({"west": "1 V", "south": "1 V"}))[1] == []
    for faces, expected in (([[0, 3, 4]], 0), ([[0, 1, 4]], 1)):
        doc = stub()
        em_electrostatics3d._flag_potential_jump(doc, {"a": np.array([[0, 1, 2]]), "b": np.array(faces)})
        assert len(doc.diagnostics) == expected


def test_the_capacitance_matrix_warns_whatever_potentials_are_written():
    path = "physics.field.capacitance_matrix"
    _result, warnings = solve(box({"west": "0 V", "south": "0 V", "east": "0 V"}, matrix=["west"]))
    assert [d.path for d in warnings] == [path]
    assert "'west' and 'south'" in warnings[0].message and "'south' and 'east'" in warnings[0].message
    # touching names within the ground are one conductor
    _result, warnings = solve(box({"west": "0 V", "south": "0 V"}, matrix=["west"]))
    assert "'west' and 'south'" in warnings[0].message
    assert solve(box({"west": "0 V", "east": "1 V"}, matrix=["west"]))[1] == []


def test_touching_electrodes_of_a_cell_warn_and_their_current_grows():
    current = []
    for size in ("0.05 mm", "0.025 mm", "0.0125 mm"):
        result, warnings = solve(cell({"bottom": "0 V", "left": "0.1 V"}, size))
        current.append(result.inward_current_per_depth()["left"])
        assert [d.path for d in warnings] == ["physics.cell.prescribed_electric_potential.left"]
        assert "the current grows without bound" in warnings[0].message
    step = 1.0 * 0.1 / (math.pi / 2) * math.log(2)
    assert np.diff(current) == pytest.approx([step, step], rel=0.02)
    assert solve(cell({"left": "0.1 V", "right": "0 V"}))[1] == []
    assert solve(cell({"left": "0.1 V", "bottom": "0.1 V"}))[1] == []


def test_a_bulk_potential_that_meets_another_potential_warns():
    doc = example("electrochemistry_binary_layer")
    entry = doc["physics"]["layer"]
    del entry["electrodes"]
    entry["prescribed_electric_potential"] = {"top": "1 mV"}
    assert [d.path for d in solve(doc)[1]] == ["physics.layer.prescribed_electric_potential.top"]
    entry["prescribed_electric_potential"] = {"top": "0 V"}
    assert solve(doc)[1] == []


def beam(potentials, size="2.5 mm"):
    doc = example("tracing_electron_gap")
    doc["physics"]["beam"]["prescribed_electric_potential"] = potentials
    doc["mesh"]["element_size"] = size
    doc["study"]["time"]["values"] = [0.0, 1.0]
    return doc


def test_charged_particles_warn_and_the_largest_field_goes_as_one_over_the_element_size():
    field = []
    for size in ("2.5 mm", "1.25 mm", "0.625 mm"):
        result, warnings = solve(beam({"z0": "0 V", "left": "100 V"}, size))
        assert [d.path for d in warnings] == ["physics.beam.prescribed_electric_potential.left"]
        for word in ("the electric field grows without bound", "the path of a particle", "away from the corner"):
            assert word in warnings[0].message
        field.append(result.summary()["solved_field"]["maximum_electric_field"]["value"])
    ratio = np.divide(field[1:], field[:-1])
    assert np.all((ratio > 1.6) & (ratio < 2.4))
    assert solve(beam({"z0": "0 V", "z1": "100 V"}))[1] == []
    assert solve(beam({"z0": "100 V", "left": "100 V", "z1": "100 V"}))[1] == []


@pytest.mark.parametrize("name", ["tracing_electron_gap", "tracing_proton_cyclotron"])
def test_no_shipped_tracing_example_warns(name):
    assert solve(example(name))[1] == []


def shipped():
    names = []
    for path in sorted(EXAMPLES.glob("*.json")):
        physics = json.loads(path.read_text(encoding="utf-8")).get("physics") or {}
        if any(isinstance(p, dict) and p.get("type") in KINDS for p in physics.values()):
            names.append(path.stem)
    return names


@pytest.mark.parametrize("name", shipped())
def test_no_shipped_example_warns(name):
    assert solve(copy.deepcopy(example(name)))[1] == []


def test_every_pair_is_named_once_in_the_order_written():
    held = {"a": ([1, 2], 0.0), "b": ([2, 3], 1.0), "c": ([3, 1], 1.0), "d": ([9], 5.0)}
    assert em_axisymmetric.meeting_potentials(held) == [("a", "b"), ("a", "c")]
