# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a user of ``flow.mhd2d`` could not see: a field that does nothing, the length of the Hartmann number, the
pressure drop, and which boundaries are open."""
import copy
from dataclasses import replace

import numpy as np
import pytest

import simcase
from simcase import Document, examples, mhd2d

MU, SIGMA = 4.5e-4, 3e6
FLOW = "physics.flow."
FIELD = FLOW+"magnetic_flux_density"
IDLE, ALONG = "I-MHD-FIELD-IDLE", "I-MHD-FIELD-ALONG-FLOW"
WALL = ["0 m/s", "0 m/s"]


def changed(tree, changes):
    out = copy.deepcopy(tree)
    for path, value in changes.items():
        *parents, last = path.split(".")
        node = out
        for key in parents:
            node = node.setdefault(key, {})
        if value is None:
            node.pop(last, None)
        else:
            node[last] = value
    return out


#: creeping flow through a channel 80 mm long and 20 mm wide, the liquid entering at 9 mm/s
CHANNEL = changed(examples.EXAMPLES["mhd_channel_brake2d"], {
    FLOW+"inertia": False, "materials.lithium.mass_density": None, "mesh": {"element_size": "2 mm"},
    FIELD: ["0 T", "0 T", "24.495 mT"]})


def run(tree):
    return simcase.run(Document.from_dict(copy.deepcopy(tree)), verbose=False)


def codes(doc):
    return [d.code for d in doc.diagnostics]


@pytest.fixture(scope="module")
def without():
    return run(changed(CHANNEL, {FIELD: ["0 T", "0 T", "0 T"]}))


@pytest.mark.parametrize("electric", [
    {}, {"wall_sheet_conductance": {"top": "100 S", "bottom": "100 S"}}, {"floating_electrodes": [["top"]]},
    {"prescribed_electric_potential": {"top": "0 V"}}, {"floating_electrodes": [["top"], ["bottom"]]},
    {"prescribed_electric_potential": {"top": "1 V"}, "floating_electrodes": [["bottom"]]}])
def test_a_field_normal_to_the_plane_without_a_circuit_says_that_it_does_nothing(electric, without):
    result = run(changed(CHANNEL, {FLOW+k: v for k, v in electric.items()}))
    assert codes(result.doc).count(IDLE) == 1                                      # 1e-3 is the mesh error at 2 mm
    assert "\n".join(result.log).count(IDLE) == 1
    assert result.hartmann_number() == pytest.approx(20, rel=1e-3)
    assert result.pressure_drop() == pytest.approx(without.pressure_drop(), rel=1e-3)
    assert np.abs(result.solved.velocity-without.solved.velocity).max() <= 5e-3*np.abs(without.solved.velocity).max()


@pytest.mark.parametrize("electric, factor", [
    ({"floating_electrodes": [["top", "bottom"]]}, 50),
    ({"prescribed_electric_potential": {"top": "0 V", "bottom": "0 V"}}, 50),
    ({"wall_sheet_conductance": {"top": "1e4 S", "bottom": "1e4 S", "right": "1e4 S"}}, 1.1)])
def test_a_closed_circuit_brakes_and_the_note_is_absent(electric, factor, without):
    result = run(changed(CHANNEL, {FLOW+k: v for k, v in electric.items()}))
    assert IDLE not in codes(result.doc)
    assert result.pressure_drop() > factor*without.pressure_drop()


@pytest.mark.parametrize("changes, idle", [
    ({}, True), ({FIELD: ["0 T", "0 T", "0 T"]}, False), ({FIELD: ["0 T", "1 T", "0 T"]}, False),
    ({FLOW+"wall_sheet_conductance": {"left": "0 S"}}, True),
    ({FLOW+"wall_sheet_conductance": {"left": "1 S"}}, False),
    ({FLOW+"wall_sheet_conductance": {"right": "1 S"}}, False),
    ({FLOW+"prescribed_electric_potential": {"top": "0 V", "bottom": "0 V"}}, False)])
def test_the_note_before_the_solve(changes, idle):
    doc = Document.from_dict(changed(CHANNEL, changes))
    doc.validate()
    assert codes(doc).count(IDLE) == idle


def test_the_length_of_the_hartmann_number_and_a_field_along_the_flow():
    along = run(changed(CHANNEL, {FIELD: ["24.495 mT", "0 T", "0 T"]}))
    summary = along.summary()
    assert summary["hartmann_length"]["value"] == pytest.approx(0.04) and summary["hartmann_length"]["unit"] == "m"
    assert along.hartmann_number() == pytest.approx(80, rel=1e-3)
    assert "on a length of 0.04 m (half the extent along the field)" in "\n".join(along.log)
    assert 0 < along.velocity_share_across_field() < mhd2d.ALONG_LIMIT and codes(along.doc).count(ALONG) == 1
    message, = [d.message for d in along.doc.diagnostics if d.code == ALONG]
    assert "0.04 m" in message and "along the flow" in message
    across = run(changed(CHANNEL, {FIELD: ["0 T", "24.495 mT", "0 T"]}))
    assert across.summary()["hartmann_length"]["value"] == pytest.approx(0.01)
    assert across.velocity_share_across_field() > 0.99 and ALONG not in codes(across.doc)


def test_without_a_field_there_is_no_length(without):
    summary = without.summary()
    assert summary["hartmann_number"]["value"] == 0 and summary["hartmann_length"] is None
    assert summary["velocity_share_across_field"] is None and not {IDLE, ALONG} & set(codes(without.doc))
    assert "on a length" not in "\n".join(without.log)


def test_a_duct_names_the_length_too():
    result = run(changed(examples.EXAMPLES["mhd_duct_thick_walls"], {"mesh": {"element_size": "10 mm"}}))
    summary = result.summary()
    assert summary["hartmann_length"]["value"] == pytest.approx(0.05)
    assert "pressure_drop" not in summary and result.velocity_share_across_field() is None


@pytest.fixture(scope="module")
def between_tractions():
    """Pressures of 9.72 mPa and 0 applied at the open ends. The walls at rest make the mean of the viscous normal
    traction zero over an end, so its mean pressure is the applied one."""
    tree = changed(CHANNEL, {FIELD: ["0 T", "0 T", "0 T"], FLOW+"prescribed_velocity": {"bottom": WALL, "top": WALL},
                             FLOW+"traction": {"left": ["9.72e-3 Pa", "0 Pa"], "right": ["0 Pa", "0 Pa"]}})
    return [run(changed(tree, {"mesh": {"element_size": size}})) for size in ("4 mm", "1 mm")]


def test_the_pressure_drop_between_two_applied_pressures(between_tractions):
    errors = [abs(r.pressure_drop()/9.72e-3-1) for r in between_tractions]
    assert errors[1] < errors[0]/2 and errors[1] < 0.03                    # slow: the ends of the walls are singular
    result = between_tractions[1]
    summary = result.summary()
    mean = {tag: v["value"] for tag, v in summary["mean_pressure"].items()}
    assert set(mean) == {"left", "right"}                                                # not the walls
    assert summary["pressure_drop"]["value"] == pytest.approx(mean["left"]-mean["right"])
    assert summary["mesh_dependent_mean_pressure"] == []
    assert any(line.startswith("mean pressure: ") and "pressure drop" in line for line in result.log)
    assert "does not converge" not in "\n".join(result.log)


def test_the_mean_pressure_of_a_linear_pressure_is_exact(between_tractions):
    result = between_tractions[0]
    x, y = np.asarray(result.mesh.nodes).T
    linear = replace(result, solved=replace(result.solved, pressure=3+50*x+7*y))
    assert linear.mean_pressure() == pytest.approx({"left": 3, "right": 7}, rel=1e-12)
    assert linear.pressure_drop() == pytest.approx(-4, rel=1e-12)


def test_an_inlet_beside_a_wall_says_that_its_mean_pressure_does_not_converge(without):
    assert without.summary()["mesh_dependent_mean_pressure"] == ["left"]
    assert any("mean pressure at left" in line and "does not converge" in line for line in without.log)
    finer = [run(changed(CHANNEL, {FIELD: ["0 T", "0 T", "0 T"], "mesh": {"element_size": size}})).pressure_drop()
             for size in ("4 mm", "1 mm")]
    first, second = without.pressure_drop()-finer[0], finer[1]-without.pressure_drop()
    assert second == pytest.approx(first, rel=0.2) and second > 0.04*finer[1]        # the same step for each halving


def test_several_outlets_are_weighted_by_their_flow():
    tree = changed(CHANNEL, {FLOW+"traction": {"right": ["0 Pa", "0 Pa"], "top": ["0 Pa", "0 Pa"]},
                             FLOW+"prescribed_velocity": {"left": ["9 mm/s", "0 m/s"], "bottom": WALL}})
    result = run(tree)
    flow, p = result.solved.volumetric_flow_rate_per_depth, result.mean_pressure()
    assert set(p) == {"left", "right", "top"} and min(flow["right"], flow["top"]) > 0
    out = (flow["right"]*p["right"]+flow["top"]*p["top"])/(flow["right"]+flow["top"])
    assert result.pressure_drop() == pytest.approx(p["left"]-out)


def test_a_closed_box_has_no_pressure_drop():
    result = run(changed(CHANNEL, {FLOW+"traction": None, FLOW+"prescribed_velocity": {
        **{side: WALL for side in ("left", "right", "bottom")}, "top": ["1 mm/s", "0 m/s"]}}))
    summary = result.summary()
    assert summary["mean_pressure"] == {} and summary["pressure_drop"] is None


def test_the_summary_says_which_boundaries_are_open():
    open_top = changed(CHANNEL, {FLOW+"prescribed_velocity.top": None})
    text = mhd2d.summary_text(Document.from_dict(open_top))
    assert "open, not walls (no velocity or traction given, so stress-free): top" in text
    assert "open, not walls" not in mhd2d.summary_text(Document.from_dict(copy.deepcopy(CHANNEL)))
    duct = mhd2d.summary_text(Document.from_dict(copy.deepcopy(examples.EXAMPLES["mhd_duct_lithium_hunt"])))
    assert "every other boundary is an insulating wall without slip" in duct


def test_an_unnamed_boundary_is_open_in_the_solved_flow_and_a_wall_in_a_duct():
    result = run(changed(CHANNEL, {FLOW+"prescribed_velocity.top": None}))
    assert result.solved.volumetric_flow_rate_per_depth["top"] > 1e-6
    duct = run(changed(examples.EXAMPLES["mhd_duct_thick_walls"], {"mesh": {"element_size": "10 mm"}}))
    nodes = np.asarray(duct.mesh.nodes)
    rim = np.abs(nodes[:, 0]) >= np.abs(nodes[:, 0]).max()*(1-1e-9)
    assert rim.any() and not np.any(np.asarray(duct.solved.axial_velocity)[:len(nodes)][rim])
