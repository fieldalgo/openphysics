# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""What a first user met with a circuit board trace, a microchannel and a muffler: the numbers of the pages, and what is said."""
import copy
import math

import numpy as np
import pytest

from simcase import Document, DocumentError, examples, flow2d, run
from simcase.thermal import require_fresh_output


def codes(result):
    return [d.code for d in result.doc.diagnostics]


@pytest.mark.parametrize("width, ohms, formula", [(2, 62.3, 63.6), (3, 49.8, 50.8), (4, 41.7, 42.5)])
def test_two_runs_give_the_impedance_of_a_trace(width, ohms, formula):
    def charge(permittivity):
        board = examples.document("em_electrostatics_board_trace")
        board["geometry"]["components"]["board"]["features"][1].update(x=-width / 2, w=width)
        board["materials"]["fr4"]["relative_permittivity"] = permittivity
        return run(Document.from_dict(board), verbose=False).charge["signal"]
    filled, empty = charge(4.4), charge(1)
    impedance = 1 / (299_792_458 * math.sqrt(filled * empty))
    u = width / 1.6
    effective = 2.7 + 1.7 / math.sqrt(1 + 12 / u)                           # Hammerstad, a trace without thickness
    by_hand = 120 * math.pi / math.sqrt(effective) / (u + 1.393 + 0.667 * math.log(u + 1.444))
    assert impedance == pytest.approx(ohms, abs=0.1) and by_hand == pytest.approx(formula, abs=0.05)
    assert impedance == pytest.approx(by_hand, rel=0.025)


def two_traces():
    board = examples.document("em_electrostatics_board_trace")
    component = board["geometry"]["components"]["board"]
    component["features"][1]["x"] = -4
    component["features"].append({**component["features"][1], "name": "return", "x": 1})
    board["mesh"] = {"element_size": "0.8 mm"}
    return board, component, board["physics"]["field"]["prescribed_electric_potential"]


def test_two_traces_under_one_name_are_said_to_be_two():
    board, component, volts = two_traces()
    del component["selections"], volts["signal"]
    volts["outer"] = "1 V"
    assert any("outer is 2 separate borders at one potential" in line for line in run(Document.from_dict(board), verbose=False).log)
    component["selections"] = {"a": {"boundary": "trace"}, "b": {"boundary": "return"}}
    del volts["outer"]
    volts.update(a="1 V", b="-1 V")
    result = run(Document.from_dict(board), verbose=False)
    assert not any("separate borders" in line for line in result.log)
    assert result.charge["a"] == pytest.approx(-result.charge["b"], rel=1e-2)


def test_the_name_of_a_shape_is_answered_with_the_selection_to_write():
    board, _component, volts = two_traces()
    volts["return"] = "0 V"
    with pytest.raises(DocumentError, match=r'"selections": \{"return_border": \{"boundary": "return"\}\}'):
        run(Document.from_dict(board), verbose=False)
    del volts["return"]
    volts["laminate"] = "0 V"
    with pytest.raises(DocumentError, match='draw it with "material": null'):
        run(Document.from_dict(board), verbose=False)
    channel = examples.document("flow_channel_post")
    channel["physics"]["flow"]["prescribed_velocity"]["post"] = ["0 m/s", "0 m/s"]
    with pytest.raises(DocumentError, match="'post' is a shape"):
        run(Document.from_dict(channel), verbose=False)


def microchannel(depth, width=200):
    channel = examples.document("flow_channel_post")
    component = channel["geometry"]["components"]["channel"]
    component.update(length_unit="um", depth=depth, domain={"xmin": 0, "xmax": 5000, "ymin": 0, "ymax": width}, features=[])
    channel["materials"]["glycerol"] = {"dynamic_viscosity": "1e-3 Pa s"}
    velocity = channel["physics"]["flow"]["prescribed_velocity"]
    del velocity["outer"]
    velocity["left"] = ["16.667 mm/s", "0 m/s"]
    channel["mesh"]["element_size"] = "50 um"
    return run(Document.from_dict(channel), verbose=False)


def test_a_channel_drawn_from_above_says_that_the_floor_is_missing():
    result = microchannel("50 um")
    (found,) = [d for d in result.doc.diagnostics if d.code == "W-SHALLOW-DEPTH"]
    assert found.path == "geometry.components.channel.depth" and "about 19 times" in found.message
    for depth in ("1500 um", "1 m", None):
        assert "W-SHALLOW-DEPTH" not in codes(microchannel(depth))
    assert "W-SHALLOW-DEPTH" not in codes(run(Document.from_dict(examples.document("flow_channel_post")), verbose=False))


@pytest.mark.parametrize("depth", [0.05, 0.25, 1.0, 3.0, 30.0])
def test_the_factor_is_that_of_a_rectangular_duct(depth):
    """Against the double Fourier series of the flow rate in a duct of 1 x ``depth``."""
    m, n = np.meshgrid(np.arange(1, 1600, 2), np.arange(1, 1600, 2))
    rate = 64 * depth / np.pi**6 * float(np.sum(1 / (m**2 * n**2 * (m**2 + (n / depth) ** 2))))
    assert flow2d.side_wall_factor(1.0, depth) == pytest.approx(depth / 12 / rate, rel=2e-3)


GROOVES = [{"name": f"g{i}", "type": "rect", "material": None, "x": x, "y": 1, "w": 0.7, "h": 2}
           for i, x in enumerate((0, 1.06, 2.12, 3.18, 4.24, 5.3))]
NECK = [{"name": n, "type": "rect", "material": None, "x": 2.5, "y": y, "w": 1, "h": 1.4} for n, y in (("lower", 0), ("upper", 1.6))]


@pytest.mark.parametrize("size, voids, depth, factor", [
    ((6, 3), GROOVES, 0.25, 16.5), ((6, 3), GROOVES, 1, 2.12), ((6, 3), NECK, 0.25, 2.30), ((0.5, 1), [], 1, 1.37)])
def test_the_factor_is_that_of_the_3d_flow(size, voids, depth, factor):
    """``factor``: the viscous dissipation of flow.stokes3d over that of the 2D flow times its depth. Dead-end grooves add
    walls without a loss, a neck holds nearly all of it, and the last channel is shorter than it is wide."""
    channel = examples.document("flow_channel_post")
    channel["geometry"]["components"]["channel"].update(
        depth=f"{depth} mm", domain={"xmin": 0, "xmax": size[0], "ymin": 0, "ymax": size[1]}, features=voids)
    if not voids:
        del channel["physics"]["flow"]["prescribed_velocity"]["outer"]
    channel["mesh"] = {"element_size": "0.05 mm"}
    result = run(Document.from_dict(channel), verbose=False)
    assert "W-SHALLOW-DEPTH" in codes(result)
    told = flow2d.floor_factor(result.solved, result.mesh, result.solver_arguments["dynamic_viscosity"], depth * 1e-3)
    assert told == pytest.approx(factor, rel=0.13)


def test_a_flow_over_one_plate_is_quiet():
    channel = examples.document("flow_channel_post")
    channel["geometry"]["components"]["channel"].update(depth="0.2 mm", features=[])
    velocity = channel["physics"]["flow"]["prescribed_velocity"]
    del velocity["outer"], velocity["top"]
    assert "W-SHALLOW-DEPTH" not in codes(run(Document.from_dict(channel), verbose=False))


def test_a_flow_around_a_body_in_the_open_is_quiet():
    open_flow = examples.document("flow_channel_post")
    component = open_flow["geometry"]["components"]["channel"]
    component.update(depth="1 mm", domain={"xmin": -10, "xmax": 30, "ymin": -10, "ymax": 10})
    component["features"][0].update(cx=0, cy=0)
    velocity = open_flow["physics"]["flow"]["prescribed_velocity"]
    velocity.update(top=["1 mm/s", "0 m/s"], bottom=["1 mm/s", "0 m/s"])
    assert "W-SHALLOW-DEPTH" not in codes(run(Document.from_dict(open_flow), verbose=False))


def test_a_round_muffler_and_the_same_outline_drawn_flat():
    def loss(document):
        result = run(Document.from_dict(document), verbose=False)
        return [float(line.split("transmission loss ")[1].split()[0]) for line in result.log if "transmission loss" in line]
    muffler = examples.document("thermoviscous_muffler")
    hertz = np.array(muffler["physics"]["sound"]["frequency"]["values"])
    flat = copy.deepcopy(muffler)
    component = flat["geometry"]["components"]["muffler"]
    component.update(dimension="2d", depth=None)
    flat["physics"]["sound"]["slip_walls"] = ["left"]                         # half of the outline: the axis is a mirror
    for document, ratio, page in ((muffler, 9, [11.1, 13.3, 11.7, 0.3, 13.0]), (flat, 3, [3.1, 4.5, 3.7, 0.1, 4.2])):
        got = loss(document)
        formula = 10 * np.log10(1 + ((ratio - 1 / ratio) / 2) ** 2 * np.sin(2 * np.pi * hertz * 0.24 / 343.2) ** 2)
        assert got == pytest.approx(page, abs=0.06) and got == pytest.approx(formula, abs=0.35)


def test_an_output_folder_that_exists(tmp_path):
    with pytest.raises(FileExistsError, match="^output already exists: .* -o <folder>"):
        require_fresh_output(tmp_path)


def test_shapes_that_touch_by_a_corner_are_answered_with_the_place():
    """Two voids that meet at one point leave the fluid joined only there."""
    channel = examples.document("flow_channel_post")
    component = channel["geometry"]["components"]["channel"]
    rect = {"type": "rect", "material": None, "w": 6, "h": 2}
    component["features"] = [{"name": "a", "x": 4, "y": 0, **rect}, {"name": "b", "x": 10, "y": 2, **rect}]
    with pytest.raises(DocumentError, match=r"at \(0.01, 0.002\) m\. Parts of the body touch there by a corner only: let them"):
        run(Document.from_dict(channel), verbose=False)
