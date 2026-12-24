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
    assert not may(22, 22, 9) and not may(20, 20, 20) and not may(80, 60, 4)      # the first took 4.54 GiB
    with pytest.raises(DocumentError, match="the limit is 73,000"):
        hexahedra._size(nodes, 2, True, blocks.cuts)                             # frequencies keep the bound
