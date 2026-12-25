# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_two_phase_flow warns when the inside phase lost or gained more than 1 % of its area by the end of the run, not counting
what crossed the boundary (criteria registered 2026-12-25, before the code)."""
import warnings

import numpy as np
import pytest

import level_set_cases as c
from galerkin import level_set as ls


def bubble(**options):
    """The rising bubble (test case 1) on a coarse mesh, 0.15 s: ``(the area's change, the warnings)``."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = ls.solve_two_phase_flow(
            c.crossed_mesh(16, 32, 1.0, 2.0), time=np.linspace(0, 0.15, 31), initial_level_set=c.circle(0.5, 0.5, 0.25),
            mass_density=(100.0, 1000.0), dynamic_viscosity=(1.0, 10.0), surface_tension=24.5, gravitational_acceleration=(0.0, -0.98),
            prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, slip_walls=["left", "right"], **options)
    return result.area[-1]/result.area[0] - 1, [w for w in caught if w.category is ls.AreaChangeWarning]


def test_the_default_loses_area_and_says_so():
    change, found = bubble()
    assert change < -0.01 and len(found) == 1
    text = str(found[0].message)
    assert f"lost {-100*change:.2g} %" in text and "area_correction=True" in text and 'redistancing="interface_preserving"' in text
    assert found[0].filename == __file__


@pytest.mark.parametrize("options", [{"area_correction": True}, {"redistancing": "interface_preserving"}], ids=lambda o: next(iter(o)))
def test_neither_way_out_warns(options):
    change, found = bubble(**options)
    assert abs(change) < 0.01 and not found


def test_a_drop_that_leaves_through_an_open_side_is_no_loss(monkeypatch):
    seen = []
    monkeypatch.setattr(ls, "_warn_area", lambda area, crossed: seen.append((area, crossed)))
    ls.solve_two_phase_flow(c.crossed_mesh(20, 20), time=np.linspace(0, 0.2, 21), initial_level_set=c.circle(0.8, 0.5, 0.15),
                            mass_density=(1.0, 1.0), dynamic_viscosity=(1.0, 1.0), surface_tension=0.0, redistancing="interface_preserving",
                            initial_velocity=lambda x, y: np.stack([1 + 0*x, 0*y], axis=-1),
                            prescribed_velocity={side: (1.0, 0.0) for side in ("left", "bottom", "top")})
    (area, crossed), = seen
    assert area[-1] < 0.75*area[0]
    print("left", 1 - area[-1]/area[0], "counted", crossed/area[0])
    assert abs(area[-1] + crossed - area[0]) < 0.01*area[0]


@pytest.mark.parametrize("last, crossed, words", [
    (0.9901, 0.0, None), (0.9899, 0.0, "lost 1 %"), (1.0099, 0.0, None), (1.0101, 0.0, "gained 1 %"), (0.5, 0.5, None),
    (0.5, 0.45, "lost 5 %"), (0.5, 0.6, "gained 10 %")])
def test_the_limit_is_one_percent_either_way(last, crossed, words):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls._warn_area(np.array([1.0, last]), crossed)
    assert (words in str(caught[0].message)) if words else not caught


@pytest.mark.parametrize("levels, expected", [((-1, -1, -1), 0.5), ((1, 1, 1), 0.0), ((1, -1, 0), 0.25), ((-1, 1, 0), 0.25), ((1, 1, -1), 0.25)])
def test_the_flux_counts_the_inside_part_of_an_edge(levels, expected):
    """One edge of length 0.5 with u . n = 1; the level set is linear on each half (two ends, then the midpoint)."""
    class Flow:
        n2 = 3
    edges = np.array([[0, 1, 2]]), np.array([0.5]), np.array([[1.0, 0.0]])
    assert ls._outflow(Flow, edges, np.array(levels, dtype=float), np.array([1.0, 1, 1, 0, 0, 0])) == pytest.approx(expected)
