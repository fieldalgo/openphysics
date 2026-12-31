# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""solve_two_phase_flow warns when the inside phase lost or gained more than 1 % of its area by the end of the run, not counting
what crossed the boundary (criteria registered 2026-12-25, before the code)."""
import warnings

import numpy as np
import pytest

import level_set_cases as c
from galerkin import level_set as ls
from galerkin.mesh import Mesh


def bubble(**options):
    """The rising bubble (test case 1) on a coarse mesh, 0.1 s: ``(the area's change, the warnings)``."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = ls.solve_two_phase_flow(
            c.crossed_mesh(16, 32, 1.0, 2.0), time=np.linspace(0, 0.1, 21), initial_level_set=c.circle(0.5, 0.5, 0.25),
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


def leaving(centre=0.8, **options):
    """A drop that a uniform flow carries out through the open right side (from 0.8), or towards it (from 0.4)."""
    return ls.solve_two_phase_flow(
        c.crossed_mesh(20, 20), time=np.linspace(0, 0.2, 21), initial_level_set=c.circle(centre, 0.5, 0.15), mass_density=(1.0, 1.0),
        dynamic_viscosity=(1.0, 1.0), surface_tension=0.0, initial_velocity=lambda x, y: np.stack([1 + 0*x, 0*y], axis=-1),
        prescribed_velocity={side: (1.0, 0.0) for side in ("left", "bottom", "top")}, **options)


def test_a_drop_that_leaves_through_an_open_side_is_no_loss(monkeypatch):
    seen = []
    monkeypatch.setattr(ls, "_warn_area", lambda area, crossed, whole, **how: seen.append((area, crossed, how)))
    leaving(redistancing="interface_preserving")
    (area, crossed, how), = seen
    assert how == {"corrected": False, "closed": False, "preserving": True}
    assert area[-1] < 0.75*area[0]
    assert abs(area[-1] + crossed - area[0]) < 0.01*area[0]


def told(run, **options):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        run(**options)
    return [str(w.message) for w in caught if w.category is ls.AreaChangeWarning]


def test_the_correction_is_told_where_the_phase_leaves_and_only_there():
    (text,) = told(leaving, area_correction=True)
    assert "of the inside phase left through the boundary, and area_correction=True undid it" in text and "the result is wrong" in text
    assert not told(leaving, centre=0.4, area_correction=True)


def test_an_open_flow_is_not_advised_to_correct_the_area():
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls._warn_area(np.array([1.0, 0.9]), 0.0, 4.0, closed=False)
        ls._warn_area(np.array([1.0, 0.9]), 0.0, 4.0, closed=True)
    open_, closed = (str(w.message) for w in caught)
    assert "area_correction" not in open_ and "interface_preserving" in open_ and "area_correction=True" in closed


@pytest.mark.parametrize("how", [dict(closed=False), dict(closed=True), dict(corrected=True)])
def test_the_advice_names_the_weakness_of_what_it_advises(how):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls._warn_area(np.array([1.0, 0.9]), 0.2, 4.0, **how)
    text = str(caught[0].message)
    assert text.index('redistancing="interface_preserving"') < text.index("a drop near rest under strong surface tension gets a false flow")
    assert text.endswith("larger on a finer mesh and without a warning")


@pytest.mark.parametrize("how, advice", [
    (dict(closed=False), "Refine the mesh"),
    (dict(closed=True), "Give area_correction=True, which restores the initial area after each redistancing, or refine the mesh"),
    (dict(corrected=True), "Leave area_correction out")])
def test_a_run_that_preserves_the_interface_is_not_advised_to(how, advice):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls._warn_area(np.array([1.0, 0.9]), 0.2, 4.0, preserving=True, **how)
    text = str(caught[0].message)
    assert text.endswith(f". {advice}") and "interface_preserving" not in text


@pytest.mark.parametrize("options, seen", [
    ({}, {"closed": True, "preserving": False}), ({"redistancing": "interface_preserving"}, {"closed": True, "preserving": True}),
    ({"reinitialization_interval": 0}, {"closed": False, "preserving": True})])
def test_the_run_tells_the_warning_what_it_already_does(monkeypatch, options, seen):
    """A run that never redistances is advised neither the other redistancing nor the correction, which follows a redistancing."""
    told = []
    monkeypatch.setattr(ls, "_warn_area", lambda *given, **how: told.append(how))
    ls.solve_two_phase_flow(
        c.crossed_mesh(16, 16), time=[0, 1e-3, 2e-3], initial_level_set=c.circle(0.5, 0.5, 0.25), mass_density=(1.0, 1.0), dynamic_viscosity=(1.0, 1.0),
        surface_tension=0.0, prescribed_velocity={side: (0.0, 0.0) for side in ("left", "right", "bottom", "top")}, **options)
    assert told == [{"corrected": False, **seen}]


def test_the_unit_does_not_decide_where_the_contour_passes_through_nodes():
    """A square and a circle through mesh nodes: the values there are rounding, whose sign the unit turned (h/10 off before)."""
    mesh = c.crossed_mesh(20, 20)
    for shape in (lambda x, y, unit: np.hypot(x - 0.5*unit, y - 0.5*unit) - 0.25*unit,
                  lambda x, y, unit: np.maximum(abs(x - 0.5*unit), abs(y - 0.5*unit)) - 0.25*unit):
        found = []
        for unit in (1.0, 1e-3, 1e-6, 1e3, 0.3):
            scaled = Mesh(mesh.nodes*unit, mesh.triangles, mesh.boundary, mesh.boundary_edges)
            space = ls._Space(scaled)
            given = shape(*space.coords.T, unit)
            new = np.asarray(ls.redistance_level_set(scaled, level_set=given, redistancing="interface_preserving"))
            assert abs(space.measures(new)[0]/space.measures(given)[0] - 1) <= 1e-12
            found.append(new/unit)
        assert max(np.max(np.abs(f - found[0])) for f in found) <= 1e-10*ls._Space(mesh).h


@pytest.mark.parametrize("last, crossed, words", [
    (0.9901, 0.0, None), (0.9899, 0.0, "lost 1 %"), (1.0099, 0.0, None), (1.0101, 0.0, "gained 1 %"), (0.5, 0.5, None),
    (0.5, 0.45, "lost 5 %"), (0.5, 0.6, "gained 10 %")])
def test_the_limit_is_one_percent_either_way(last, crossed, words):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ls._warn_area(np.array([1.0, last]), crossed, 4.0)
    assert (words in str(caught[0].message)) if words else not caught


@pytest.mark.parametrize("levels, expected", [((-1, -1, -1), 0.5), ((1, 1, 1), 0.0), ((1, -1, 0), 0.25), ((-1, 1, 0), 0.25), ((1, 1, -1), 0.25)])
def test_the_flux_counts_the_inside_part_of_an_edge(levels, expected):
    """One edge of length 0.5 with u . n = 1; the level set is linear on each half (two ends, then the midpoint)."""
    class Flow:
        n2 = 3
    edges = np.array([[0, 1, 2]]), np.array([0.5]), np.array([[1.0, 0.0]])
    assert ls._outflow(Flow, edges, np.array(levels, dtype=float), np.array([1.0, 1, 1, 0, 0, 0])) == pytest.approx(expected)


@pytest.mark.parametrize("steps", [3, 4, 6])
def test_what_leaves_is_counted_however_long_the_step(monkeypatch, steps):
    """A drop carried out in steps of 0.7 to 1.3 elements: what is left and what crossed make up the drop, as they do not where the
    boundary is read at the ends of the steps only."""
    seen = []
    monkeypatch.setattr(ls, "_warn_area", lambda area, crossed, whole, **how: seen.append((area, crossed)))
    time = np.linspace(0, 0.2, steps + 1)
    result = ls.solve_two_phase_flow(
        c.crossed_mesh(20, 20), time=time, initial_level_set=c.circle(0.72, 0.5, 0.15), mass_density=(1.0, 1.0),
        dynamic_viscosity=(1.0, 1.0), surface_tension=0.0, initial_velocity=lambda x, y: np.stack([1 + 0*x, 0*y], axis=-1),
        prescribed_velocity={side: (1.0, 0.0) for side in ("left", "bottom", "top")}, redistancing="interface_preserving")
    (area, crossed), = seen
    assert np.all(result.area == area)
    leaves = 1 - result.area[-1]/result.area[0]
    assert leaves > 0.1 and abs(crossed/area[0] - leaves) < 0.01


def test_a_level_set_is_read_where_the_flow_comes_from():
    """A quadratic is exact at points up to three elements from the boundary; a point outside is read at the boundary."""
    space = ls._Space(c.crossed_mesh(8, 8))
    x, y = space.coords.T
    side = np.array([edge for edge, (a, b) in enumerate(space.space.edges) if x[a] == x[b] == 1.0])
    a, b = space.space.edges[side].T
    edges = np.stack([a, b, space.n1 + side], axis=1), np.full(len(side), 1/8), np.tile([1.0, 0.0], (len(side), 1))
    upstream = ls._Upstream(space, edges)

    def level(p):
        return 0.3 + p[..., 0]*(1 - 2*p[..., 1]) + p[..., 0]**2
    start = space.coords[upstream.dofs]
    for back in (0.0, 0.05, 0.37):
        points = start - [back, 0.0]
        assert np.max(np.abs(upstream.value(level(space.coords), points) - level(points))) < 1e-13
    assert np.max(np.abs(upstream.value(level(space.coords), start + [0.01, 0.0]) - level(start))) < 0.05


def test_the_smaller_phase_is_judged_whichever_side_it_is():
    """The bubble of ``bubble`` as the outside phase: the same loss is a gain of 0.1 % of the large inside phase."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = ls.solve_two_phase_flow(
            c.crossed_mesh(16, 32, 1.0, 2.0), time=np.linspace(0, 0.1, 21), initial_level_set=lambda x, y: -c.circle(0.5, 0.5, 0.25)(x, y),
            mass_density=(1000.0, 100.0), dynamic_viscosity=(10.0, 1.0), surface_tension=24.5, gravitational_acceleration=(0.0, -0.98),
            prescribed_velocity={"bottom": (0.0, 0.0), "top": (0.0, 0.0)}, slip_walls=["left", "right"])
    (text,) = [str(w.message) for w in caught if w.category is ls.AreaChangeWarning]
    outside = 2.0 - result.area
    assert outside[-1]/outside[0] < 0.99 and result.area[-1]/result.area[0] < 1.005
    assert f"the outside phase has lost {100*(1 - outside[-1]/outside[0]):.2g} %" in text
