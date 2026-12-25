# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The circuit board of its tutorial: heat balance, an independent tetrahedral solve, and the way named without meshloom."""
import copy
import warnings

import numpy as np
import pytest

from simcase import Document, DocumentError, examples, geometry_engine3d, run


def test_the_parts_get_as_hot_as_on_tetrahedra_and_the_heat_leaves():
    result = run(Document.from_dict(examples.document("circuit_board_cooling")), verbose=False)
    summary = result.summary()
    highest = {k: v["value"] for k, v in summary["maximum_temperature_by_region"].items()}
    assert summary["generated_heat_rate"]["value"] == pytest.approx(3.0, rel=1e-3)
    assert summary["outward_convective_heat_rate"]["value"] == pytest.approx(3.0, rel=1e-3)
    assert max(highest.values()) == pytest.approx(summary["maximum_temperature"]["value"], rel=1e-12)
    area = 2 * 0.08 * 0.06 + 4 * 0.001 * (0.015 + 0.006)
    assert summary["minimum_temperature"]["value"] < 298.15 + 3 / (10 * area) < min(highest.values())
    (line,) = [x for x in result.log if x.startswith("highest temperature by region: ")]
    assert line.split(": ")[1].startswith("regulator") and "degC)" in line

    from galerkin import from_mesher
    from galerkin.thermal3d import solve_steady_heat_3d
    from meshine import Domain, box_sides, extrude, generate, rectangle
    mm = 1e-3
    plan = Domain(size=4 * mm)                                   # the first region added keeps the ground
    plan.add_region("processor", rectangle(32 * mm, 22 * mm, 47 * mm, 37 * mm), size=1.5 * mm)
    plan.add_region("regulator", rectangle(8 * mm, 8 * mm, 14 * mm, 14 * mm), size=1 * mm)
    plan.add_region("board", rectangle(0, 0, 80 * mm, 60 * mm))
    base = ["fr4", "copper"]
    mesh = from_mesher(extrude(generate(plan, box_sides(0, 80 * mm, 0, 60 * mm)), [0, 1.6 * mm, 1.635 * mm, 2.635 * mm],
                               {"board": [*base, None], "processor": [*base, "processor"], "regulator": [*base, "regulator"]},
                               divisions=[3, 1, 1]))
    k = {"fr4": 0.3, "copper": 390.0, "processor": 100.0, "regulator": 100.0}
    q = {"fr4": 0.0, "copper": 0.0, "processor": 8.889e6, "regulator": 2.778e7}
    solved = solve_steady_heat_3d(mesh, thermal_conductivity=k, heat_source_density=q, prescribed_temperature={},
                                  convection={face: (10.0, 298.15) for face in ("z0", "z1", "void")})
    for name in ("processor", "regulator"):
        nodes = np.unique(mesh.tets[mesh.regions == mesh.region_names.index(name)])
        assert highest[name] == pytest.approx(solved.temperature[nodes].max(), abs=0.6)


def test_a_body_of_boxes_is_told_how_to_run_without_the_mesher():
    board = examples.document("circuit_board_cooling")
    component = lambda tree: geometry_engine3d.parse(tree).components["board"]
    heat = copy.deepcopy(board)
    entry = heat["physics"]["cooling"]
    heat["physics"]["cooling"] = {"type": "thermal.steady3d", **{k: entry[k] for k in ("heat_source_density", "convection")}}
    heat["mesh"] = {"element_size": "4 mm"}
    assert "circuit_board_cooling is one" in geometry_engine3d._missing_words(component(heat), heat)
    tets = copy.deepcopy(board)
    del tets["mesh"]["element_type"]
    said = geometry_engine3d._missing_words(component(tets), tets)
    assert '"element_type": "hexahedron"' in said and "example" not in said
    round_ = copy.deepcopy(heat)
    round_["geometry"]["components"]["board"]["features"].append(
        {"name": "pin", "type": "cylinder", "cx": 70, "cy": 50, "r": 1, "zmin": 0, "zmax": 1.6, "material": "copper"})
    assert geometry_engine3d.grid_hint(component(round_), round_) == ""


def test_a_region_that_an_earlier_one_covers_is_named():
    from meshine import Domain, box_sides, generate, rectangle
    big, small = ("board", rectangle(0, 0, 8, 6)), ("chip", rectangle(3, 2, 5, 4))
    def mesh(*regions):
        domain = Domain(size=1.0)
        for name, loop in regions:
            domain.add_region(name, loop)
        return generate(domain, box_sides(0, 8, 0, 6))
    with pytest.warns(UserWarning, match="region 'chip' has no triangle: another region that was added before covers it"):
        mesh(big, small)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert set(np.unique(mesh(small, big).regions)) == {0, 1}


def test_a_thin_grid_may_be_factored_where_a_cube_may_not():
    """Above the bound of the cube the iteration alone gave up on the board at 2 mm; its factors are small."""
    from simcase import mechanics_hexahedra3d as hexahedra, mesh3d_hexahedra
    board = examples.document("circuit_board_cooling")
    board["mesh"]["element_size"] = "2 mm"
    blocks = mesh3d_hexahedra.Blocks(Document.from_dict(board))
    nodes = blocks.node_count(2)
    assert 3 * nodes == 80_463 > hexahedra.MAXIMUM_FACTORED_UNKNOWNS[2]
    assert hexahedra._size(nodes, 2, False, blocks.cuts)
    def may(*cells):
        return hexahedra._size(int(np.prod([2 * n + 1 for n in cells])), 2, False, [[n] for n in cells])
    assert may(52, 35, 2) and may(150, 7, 4) and may(17, 16, 12)
    assert not may(22, 22, 9) and not may(20, 20, 20) and not may(54, 42, 4)      # the first took 4.54 GiB
    with pytest.raises(DocumentError, match="the limit is 73,000"):
        hexahedra._size(nodes, 2, True, blocks.cuts)                             # frequencies keep the bound


def board(**boxes):
    document = examples.document("circuit_board_cooling")
    for feature in document["geometry"]["components"]["board"]["features"]:
        feature.update(boxes.get(feature["name"], {}))
    return document


def test_boxes_beyond_the_domain_are_cut_and_named():
    """In x this was a KeyError, in z nothing said that the part lost its heat."""
    larger = Document.from_dict(board(pcb={"xmax": 100}, copper_plane={"xmax": 100}, processor={"zmax": 5}))
    found = [d for d in larger.diagnostics if d.code == "I-SHAPE-CLIPPED"]
    assert len(found) == 3 and "x = 0 to 100 mm, the domain x = 0 to 80 mm" in found[0].message
    plain = Document.from_dict(board())
    assert not [d for d in plain.diagnostics if d.code == "I-SHAPE-CLIPPED"]
    hot = [run(d, verbose=False).summary()["maximum_temperature"]["value"] for d in (larger, plain)]
    assert hot[0] == hot[1]


def test_the_report_gives_the_watts_of_each_part():
    """The same W/m^3 in a part of four times the area is four times the power."""
    def heat(document):
        (line,) = [x for x in run(Document.from_dict(document), verbose=False).log if x.startswith("heat made in the body: ")]
        return line.split(": ")[1]
    assert heat(board()) == "processor 2 W, regulator 1 W; together 3 W"
    assert heat(board(regulator={"xmax": 20, "ymax": 20})) == "regulator 4 W, processor 2 W; together 6 W"


def test_too_many_tetrahedra_are_refused_with_the_grid_named():
    document = board()
    entry = document["physics"]["cooling"]
    document["physics"]["cooling"] = {"type": "thermal.steady3d", **{k: entry[k] for k in ("heat_source_density", "convection")}}
    document["mesh"] = {"element_size": "4 mm"}
    with pytest.raises(DocumentError, match=r"the limit is 600000.*hexahedron.*circuit_board_cooling is one"):
        run(Document.from_dict(document), verbose=False)


@pytest.mark.parametrize("xmin, xmax", [(70, 95), (80, 90), (101, 109)])
def test_a_box_at_or_beyond_a_side_is_cut(xmin, xmax):
    """Partly outside, touching the side from outside, and away from it: each stopped the grid with a KeyError."""
    from simcase import mesh3d_hexahedra
    block = {"name": "block", "type": "box", "xmin": 0, "ymin": 0, "zmin": 0, "xmax": 80, "ymax": 60, "zmax": 20, "material": "fr4"}
    extra = {**block, "name": "extra", "xmin": xmin, "xmax": xmax, "ymin": 20, "ymax": 40, "zmin": 10, "material": "copper"}
    def document(*boxes, **mesh):
        made = board()
        component = made["geometry"]["components"]["board"]
        component["features"], component["domain"]["zmax"] = list(boxes), 20
        made["materials"] = {k: made["materials"][k] for k in ("fr4", "copper")}
        made["physics"]["cooling"]["heat_source_density"] = {"block": "1e5 W/m^3"}
        del made["physics"]["cooling"]["convection"]["void"]
        made["mesh"] = {"element_size": "10 mm", **mesh}
        return Document.from_dict(made)
    grid = mesh3d_hexahedra.Grid(document(block, extra, element_type="hexahedron")).linear
    corners = grid.nodes[grid.hexes]
    volume = np.prod(corners.max(axis=1) - corners.min(axis=1), axis=1)
    copper = volume[grid.regions == grid.region_names.index("extra")].sum() if "extra" in grid.region_names else 0.0
    assert volume.sum() == pytest.approx(80 * 60 * 20e-9, rel=1e-9)
    assert copper == pytest.approx(max(0, 80 - xmin) * 20 * 10e-9, rel=1e-9)
    alone = run(document(block, element_type="hexahedron"), verbose=False).summary()["maximum_temperature"]["value"]
    both = run(document(block, extra, element_type="hexahedron"), verbose=False).summary()["maximum_temperature"]["value"]
    assert (both == alone) == (xmin >= 80)


def test_a_box_left_out_says_where_a_condition_on_its_face_goes():
    """The face of a box that touches the domain from outside is a part of the side of the body there."""
    def noted(**box):
        made = board()
        component = made["geometry"]["components"]["board"]
        component["features"].append({"name": "clip", "type": "box", "xmin": 80, "xmax": 90, "ymin": 20, "ymax": 40,
                                      "zmin": 0, "zmax": 1.6, "material": "fr4", **box})
        return made, next(d.message for d in Document.from_dict(made).diagnostics if d.code == "I-SHAPE-CLIPPED")
    made, message = noted()
    assert "leaves it out" in message and "A condition on 'clip.x0' holds the body behind it" in message
    for box in ({"xmin": 81}, {"xmin": 75}, {"ymin": 70, "ymax": 75}, {"ymin": 60, "ymax": 75}):
        assert "holds the body behind" not in noted(**box)[1]
    made["physics"]["cooling"]["inward_heat_flux"] = {"clip.x0": "1e4 W/m^2"}
    result = run(Document.from_dict(made), verbose=False)
    assert result.summary()["outward_convective_heat_rate"]["value"] == pytest.approx(3 + 1e4 * 0.02 * 0.0016, rel=1e-3)
