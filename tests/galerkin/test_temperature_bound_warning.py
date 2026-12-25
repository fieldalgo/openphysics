# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The heat solves' TemperatureBoundWarning: the bound check (W1), the "may overshoot" note (W2), the bending of the
surface temperature (W3), the causes and the cell numbers. The case: a square (cube) of side 0.1 m, k = 1, x0 held
at 400 K, convection at 300 K on the top (y1) with h = c k / dx, n = 4 cells a side, no source; the maximum
principle puts every temperature in [300, 400]."""
import warnings

import numpy as np
import pytest

import galerkin
from galerkin import _temperature_bounds as tb
from galerkin.hexahedra import QuadraticHexMesh3D, box_hex_mesh, solve_steady_heat_hex_3d
from galerkin.mesh import Mesh, rectangle_mesh
from galerkin.mesh3d import box_mesh
from galerkin.thermal import solve_steady_heat
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat import solve_transient_heat
from galerkin.transient_heat3d import solve_transient_heat_3d

L, N, TD, TA = 0.1, 4, 400.0, 300.0
SIGMA = 5.670374419e-8


def _start(n_nodes, held, base=350.0):
    t = np.full(n_nodes, base)
    t[list(held)] = list(held.values())
    return t


def _times():
    return np.linspace(0.0, 2 * L * L / 1e-6, 41)


def square(c, order=1, source=None, axisymmetric=False):
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TD for i in np.flatnonzero(np.isclose(m.nodes[:, 1 if axisymmetric else 0], 0.0))}
    kw = dict(thermal_conductivity=1.0, prescribed_temperature=held,
              convection={"right" if axisymmetric else "top": (c * N / L, TA)}, element_order=order)
    if axisymmetric:
        kw["coordinate_system"] = "axisymmetric"
    if source is not None:
        kw["heat_source_density"] = source
    return solve_steady_heat(m, **kw)


def square_transient(c):
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TD for i in np.flatnonzero(np.isclose(m.nodes[:, 0], 0.0))}
    return solve_transient_heat(m, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=_times(),
                                initial_temperature=_start(m.num_nodes, held), prescribed_temperature=held,
                                convection={"top": (c * N / L, TA)})


def cube(c, order=1):
    m = box_mesh(L, L, L, N, N, N)
    held = {"x0": TD} if order == 2 else {int(i): TD for i in np.flatnonzero(np.isclose(m.nodes[:, 0], 0.0))}
    return solve_steady_heat_3d(m, thermal_conductivity=1.0, prescribed_temperature=held,
                                convection={"y1": (c * N / L, TA)}, element_order=order)


def cube_transient(c):
    m = box_mesh(L, L, L, N, N, N)
    held = {int(i): TD for i in np.flatnonzero(np.isclose(m.nodes[:, 0], 0.0))}
    return solve_transient_heat_3d(m, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=_times(),
                                   initial_temperature=_start(m.num_nodes, held), prescribed_temperature=held,
                                   convection={"y1": (c * N / L, TA)})


def hexes(c, quadratic=False):
    g = np.linspace(0, L, N + 1)
    m = box_hex_mesh(g, g, g)
    if quadratic:
        m = QuadraticHexMesh3D(m)
    return solve_steady_heat_hex_3d(m, thermal_conductivity=1.0,
                                    prescribed_temperature={int(i): TD for i in m.boundary["x0"]},
                                    convection={"y1": (c * N / L, TA)})


ENGINES = {"2D P1": square, "2D P2": lambda c: square(c, 2), "axisymmetric P1": lambda c: square(c, axisymmetric=True),
           "axisymmetric P2": lambda c: square(c, 2, axisymmetric=True), "2D P1 transient": square_transient,
           "3D P1": cube, "3D P2": lambda c: cube(c, 2), "3D P1 transient": cube_transient, "hex 8": hexes,
           "hex 27": lambda c: hexes(c, True)}
#: the engines whose probe case overshoots at c = 50 (M0); P2 tetrahedra and triangles do not
OVERSHOOT = {"2D P1", "axisymmetric P1", "2D P1 transient", "3D P1", "3D P1 transient", "hex 8", "hex 27"}


def run(solve, *args):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = solve(*args)
    return result, [w.message for w in caught if isinstance(w.message, galerkin.TemperatureBoundWarning)]


def kinds(found):
    return [w.kind for w in found]


@pytest.mark.parametrize("name", sorted(ENGINES))
def test_b1_the_probe_case_at_c_50_warns_once_where_it_overshoots(name):
    result, found = run(ENGINES[name], 50.0)
    record = result.temperature_bounds
    T = np.atleast_2d(np.asarray(result.temperature, dtype=float))
    assert record["applied"] and record["lower"] == TA and record["upper"] == TD
    if name in OVERSHOOT:
        assert kinds(found).count("bounds") == 1
        excess = -(T.min() - record["lower"])
        assert abs(record["excess"] - excess) <= 1e-12 * excess
        node, time_index = record["excess_node"], record["excess_time_index"]
        assert T[time_index, node] == T.min()
        assert "convection" in record["causes"]
        text = str(found[kinds(found).index("bounds")])
        # what happened here first, the measured finding last (amendment 7)
        assert text.startswith("Temperature outside its bound: lower side") and text.endswith(tb.HEAT_FINDING)
    else:
        # no temperature leaves the bounds on these elements at c = 50 (M0): the check stays silent
        assert "bounds" not in kinds(found) and T.min() >= record["lower"] - record["tolerance"]
    assert record["cell_numbers"]
    (entry,) = record["cell_numbers"].values()
    # dx is the face's longest edge: the diagonal of a box_mesh face triangle, sqrt(2) cells
    expected = 50.0 * (np.sqrt(2.0) if name.startswith("3D") else 1.0)
    assert entry["value"] == pytest.approx(expected, rel=1e-12)


@pytest.mark.parametrize("name", ["2D P1", "2D P1 transient", "3D P1", "3D P1 transient"])
def test_b2_no_bound_warning_where_the_overshoot_has_ended(name):
    for c in (1.0, 3.0 if name.startswith("3D") else 5.0):
        result, found = run(ENGINES[name], c)
        assert "bounds" not in kinds(found), (name, c)
        assert result.temperature_bounds["excess"] == 0.0


def test_b2_everything_at_300_k_gives_no_warning():
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TA for i in np.flatnonzero(np.isclose(m.nodes[:, 0], 0.0))}
    _, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=held,
                                             convection={"top": (2000.0, TA)}))
    assert "bounds" not in kinds(found)
    _, found = run(lambda: solve_transient_heat(m, thermal_conductivity=1.0, volumetric_heat_capacity=1e6,
                                                time=_times(), initial_temperature=np.full(m.num_nodes, TA),
                                                prescribed_temperature=held, convection={"top": (2000.0, TA)}))
    assert "bounds" not in kinds(found)
    b = box_mesh(L, L, L, N, N, N)
    held3 = {int(i): TA for i in np.flatnonzero(np.isclose(b.nodes[:, 0], 0.0))}
    _, found = run(lambda: solve_transient_heat_3d(b, thermal_conductivity=1.0, volumetric_heat_capacity=1e6,
                                                   time=_times(), initial_temperature=np.full(b.num_nodes, TA),
                                                   prescribed_temperature=held3, convection={"y1": (2000.0, TA)}))
    assert "bounds" not in kinds(found)


def _obtuse_square():
    m = rectangle_mesh(L, L, 6, 6)
    nodes = m.nodes.copy()
    rng = np.random.default_rng(20261224)
    x, y = nodes[:, 0], nodes[:, 1]
    inner = np.flatnonzero((x > 1e-12) & (x < L - 1e-12) & (y > 1e-12) & (y < L - 1e-12))
    nodes[inner] += rng.uniform(-0.3, 0.3, (len(inner), 2)) * (L / 6)
    return Mesh(nodes, m.triangles, m.boundary, m.boundary_edges)


def test_b2_an_obtuse_mesh_without_convection_names_obtuse_only_if_it_overshoots():
    m = _obtuse_square()
    held = {**{int(i): TD for i in m.boundary["left"]}, **{int(i): TA for i in m.boundary["right"]}}
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=held))
    record = result.temperature_bounds
    assert "convection" not in record["causes"]
    assert ("bounds" in kinds(found)) == (record["excess"] > 0.0)
    if "bounds" in kinds(found):
        assert "obtuse" in record["causes"] and "obtuse:" in str(found[0]) and "convection:" not in str(found[0])
    # the obtuse count itself (made when a bound warning is due), on this mesh
    assert tb.positive_off_diagonals(tb._Geometry("2d", m, 1).linear_stiffness()) > 0


def test_b2_a_small_first_step_names_the_consistent_mass():
    m = rectangle_mesh(L, L, 8, 8)
    held = {int(i): TD for i in m.boundary["left"]}
    times = np.array([0.0, 1e-4 * L * L / 1e-6, 0.5 * L * L / 1e-6])
    result, found = run(lambda: solve_transient_heat(m, thermal_conductivity=1.0, volumetric_heat_capacity=1e6,
                                                     time=times, initial_temperature=_start(m.num_nodes, held, TA),
                                                     prescribed_temperature=held))
    record = result.temperature_bounds
    assert "consistent mass" in record["causes"]
    assert ("bounds" in kinds(found)) == (record["excess"] > 0.0)
    if record["excess"] > 0.0:
        assert "consistent mass:" in str(found[0])


def _hot_radiation(c, dim):
    hot, amb = 2400.0, 2300.0
    k = 4 * SIGMA * 2350.0 ** 3 * (L / N) / c
    if dim == 2:
        m = rectangle_mesh(L, L, N, N)
        held = {int(i): hot for i in m.boundary["left"]}
        return solve_steady_heat(m, thermal_conductivity=k, prescribed_temperature=held, radiation={"top": (1.0, amb)})
    m = box_mesh(L, L, L, N, N, N)
    held = {int(i): hot for i in np.flatnonzero(np.isclose(m.nodes[:, 0], 0.0))}
    return solve_steady_heat_3d(m, thermal_conductivity=k, prescribed_temperature=held, radiation={"y1": (1.0, amb)})


@pytest.mark.parametrize("dim", [2, 3])
def test_b2_hot_radiation_names_radiation_and_not_convection(dim):
    result, found = run(_hot_radiation, 50.0, dim)
    assert "bounds" in kinds(found)
    causes = result.temperature_bounds["causes"]
    assert "radiation" in causes and "convection" not in causes
    result, found = run(_hot_radiation, 1.0, dim)
    assert "bounds" not in kinds(found)


def test_b2_p2_on_right_triangles_without_convection_names_no_obtuse_angle():
    m = rectangle_mesh(L, L, N, N)
    held = {**{int(i): TD for i in m.boundary["left"]}, **{int(i): TA for i in m.boundary["right"]}}
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=held,
                                                  element_order=2))
    assert "obtuse" not in result.temperature_bounds["causes"]
    assert ("bounds" in kinds(found)) == (result.temperature_bounds["excess"] > 0.0)


def _independent_positive_count(mesh, h, tag, k=1.0):
    """K + H of the 2D P1 solve from the cotangent formula and the edge mass, assembled here, and its positive
    off-diagonal pairs whose two nodes lie on the convective edges."""
    p = mesh.nodes
    entries = {}
    for tri in mesh.triangles:
        for a in range(3):
            i, j, o = tri[a], tri[(a + 1) % 3], tri[(a + 2) % 3]
            u, v = p[i] - p[o], p[j] - p[o]
            cot = float(np.dot(u, v) / abs(u[0] * v[1] - u[1] * v[0]))
            key = (min(i, j), max(i, j))
            entries[key] = entries.get(key, 0.0) - 0.5 * k * cot
    for i, j in mesh.boundary_edges[tag]:
        key = (min(i, j), max(i, j))
        entries[key] = entries.get(key, 0.0) + h * np.linalg.norm(p[i] - p[j]) / 6
    face = set(int(x) for x in np.unique(mesh.boundary_edges[tag]))
    largest = max(abs(v) for v in entries.values())
    return sum(1 for (i, j), v in entries.items() if i in face and j in face and v > tb.OBTUSE_FRACTION * largest)


def test_b4_with_a_heat_source_the_lower_bound_is_judged_on_the_solved_field():
    # amendment 7: a source nowhere negative keeps the lower bound (no temperature below the coldest given one); it
    # is judged after the solve, as W1 is, and the warning speaks only where it is broken. At c = 50 the probe falls
    # 22 K below its ambient; at c = 1 nothing is broken and nothing is said.
    result, found = run(square, 50.0, 1, 1.0)
    record = result.temperature_bounds
    assert record["lower_checked"] and not record["upper_checked"] and record["lower"] == TA
    assert kinds(found).count("bounds") == 1 and "heat is only added" in str(found[kinds(found).index("bounds")])
    result, found = run(square, 1.0, 1, 1.0)
    assert "bounds" not in kinds(found) and result.temperature_bounds["lower_checked"]


def test_b4_heat_added_and_removed_puts_the_overshoot_note_in_the_record_only():
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TD for i in m.boundary["left"]}
    # heat added (a source) and removed (an outward flux): no bound holds
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=held,
                                                  heat_source_density=1.0, inward_heat_flux={"bottom": -5.0},
                                                  convection={"top": (50.0 * N / L, TA)}))
    record = result.temperature_bounds
    assert "bounds" not in kinds(found) and not record["lower_checked"] and not record["upper_checked"]
    assert "may overshoot" in record["may_overshoot"]


def test_w3_the_bending_indicator_warns_on_the_coarse_probe_case_and_not_on_a_fine_one():
    _, found = run(square, 1.0)
    assert "heat" in kinds(found)
    text = str(found[kinds(found).index("heat")])
    assert "Refine along this face" in text and "surface temperature along this face" in text
    m = rectangle_mesh(L, L, 64, 64)
    held = {int(i): TD for i in m.boundary["left"]}
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=held,
                                                  convection={"top": (40.0, TA)}))
    assert "heat" not in kinds(found) and result.temperature_bounds["bending"]["top"]["E"] < tb.BENDING_THRESHOLD


def test_the_cell_sentence_of_quadratic_elements_says_the_heat_can_be_wrong_by_a_factor_of_two():
    result, _ = run(square, 5.0, 2)
    (entry,) = result.temperature_bounds["cell_numbers"].values()
    assert "factor of two" in entry["sentence"]
    result, _ = run(square, 5.0, 1)
    (entry,) = result.temperature_bounds["cell_numbers"].values()
    assert "factor of two" not in entry["sentence"]


@pytest.mark.parametrize("order", [1, 2])
def test_the_cell_sentence_at_most_1_does_not_read_as_a_warning(order):
    # wording amendment (2026-12-25): at h dx/k <= 1 the sentence says so instead of "not mesh-converged"
    result, _ = run(square, 0.5, order)
    (entry,) = result.temperature_bounds["cell_numbers"].values()
    assert "about 1 or less" in entry["sentence"] and "not mesh-converged" not in entry["sentence"]
    assert "factor of two" not in entry["sentence"]


def test_the_warning_reads_the_solution_only():
    # B3/H3: the decorated solve gives the bits of the undecorated one
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TD for i in m.boundary["left"]}
    from galerkin import thermal
    kw = dict(conductivity=1.0, dirichlet=held, convection={"top": (2000.0, TA)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", galerkin.TemperatureBoundWarning)
        a = thermal.solve_steady_heat_outward(m, **kw)
    b = thermal.solve_steady_heat_outward.__wrapped__(m, **kw)
    assert np.array_equal(a.temperature, b.temperature) and b.temperature_bounds is None


# The detail sentences shared with the 3D phase-change solve's bound warning (its text, for the causes both have).
PHASE_CHANGE_OBTUSE = ("obtuse: {positive} positive off-diagonal stiffness entries (dihedral angles above 90 "
                       "degrees); refine or regularise the mesh")
PHASE_CHANGE_CONVECTION = ("convection: h dx/k = {worst:.3g} > 1 on {where!r} (the consistent face mass); refine at "
                           "that face")


def test_the_shared_cause_sentences_equal_the_phase_change_solves():
    assert tb.OBTUSE_DETAIL_3D.format(count=7) == PHASE_CHANGE_OBTUSE.format(positive=7)
    assert tb.CONVECTION_DETAIL.format(value=25.7, tag="y1") == PHASE_CHANGE_CONVECTION.format(worst=25.7, where="y1")


# Injections: each planted fault must be caught by the gate named.

def test_injection_1_finds_no_rounding_to_catch_the_all_300_k_solves_are_exact(monkeypatch):
    # Injection 1 (no tolerance) was registered as caught by B2's all-300-K cases. They return 300 K exactly, so a
    # zero tolerance does not fire there: the injection is not caught by B2 (recorded in the results).
    monkeypatch.setattr(tb, "RANGE_TOLERANCE", 0.0)
    monkeypatch.setattr(tb, "MAGNITUDE_TOLERANCE", 0.0)
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TA for i in m.boundary["left"]}
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=held,
                                                  convection={"top": (2000.0, TA)}))
    assert np.all(np.asarray(result.temperature) == TA) and "bounds" not in kinds(found)


def test_injection_2_bounds_without_the_ambient_are_caught_by_b1(monkeypatch):
    monkeypatch.setattr(tb, "_given", lambda held, conv, rad, start: list(held))
    result, found = run(square, 50.0)
    assert result.temperature_bounds["lower"] == TD          # B1's lower == TA fails


def test_injection_3_a_flipped_excess_is_caught_by_b1(monkeypatch):
    monkeypatch.setattr(tb, "_excess",
                        lambda side, value, bound: float(value - bound) if side == "lower" else float(bound - value))
    result, _ = run(square, 50.0)
    T = np.asarray(result.temperature)
    assert result.temperature_bounds["excess"] != -(T.min() - TA)


def test_injection_4_the_wrong_side_under_a_heat_source_is_caught_by_b4(monkeypatch):
    # amendment 7 replaces injection 4 (W2 at every cell number; W2 is now a note in the record): the sign of the
    # heat read the other way judges the upper side, and B4's lower excursion at c = 50 is missed
    monkeypatch.setattr(tb, "_sign", lambda value: 0 if value is None else -1)
    _, found = run(square, 50.0, 1, 1.0)
    assert "bounds" not in kinds(found)                       # B4 requires one


def test_injection_5_the_last_time_only_is_caught_where_the_excess_peaks_mid_run(monkeypatch):
    m = rectangle_mesh(L, L, 8, 8)
    held = {int(i): TD for i in m.boundary["left"]}
    times = np.array([0.0, 1e-4 * L * L / 1e-6, 0.5 * L * L / 1e-6])
    def solve():
        return solve_transient_heat(m, thermal_conductivity=1.0, volumetric_heat_capacity=1e6, time=times,
                                    initial_temperature=_start(m.num_nodes, held, TA), prescribed_temperature=held)
    result, found = run(solve)
    T = np.asarray(result.temperature)
    if result.temperature_bounds["excess"] == 0.0:
        pytest.fail("the small-first-step case does not overshoot: injection 5 cannot be judged")
    assert T[-1].min() >= TA - result.temperature_bounds["tolerance"]     # the excess is gone at the end
    monkeypatch.setattr(tb, "_history", lambda T2: T2[-1:])
    _, found_last = run(solve)
    assert "bounds" in kinds(found) and "bounds" not in kinds(found_last)


def test_injection_6_a_changed_field_is_caught_by_b3(monkeypatch):
    original = tb.attach

    def clipping(result, record, issued, stacklevel=3):
        object.__setattr__(result, "temperature", np.clip(result.temperature, TA, TD))
        return original(result, record, issued, stacklevel)
    monkeypatch.setattr(tb, "attach", clipping)
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TD for i in m.boundary["left"]}
    from galerkin import thermal
    kw = dict(conductivity=1.0, dirichlet=held, convection={"top": (2000.0, TA)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", galerkin.TemperatureBoundWarning)
        a = thermal.solve_steady_heat_outward(m, **kw)
    b = thermal.solve_steady_heat_outward.__wrapped__(m, **kw)
    assert not np.array_equal(a.temperature, b.temperature)


def _copper_cube(n, end):
    # A copper-like cube cooled on every side until it has reached its ambient: no heat flows at the last time.
    m = box_mesh(L, L, L, n, n, n)
    convection = {t: (12.3, 293.15) for t in ("x0", "x1", "y0", "y1", "z0", "z1")}
    return run(lambda: solve_transient_heat_3d(m, thermal_conductivity=70.0, volumetric_heat_capacity=2.1e6,
                                               time=np.linspace(0.0, end, 31),
                                               initial_temperature=np.full(m.num_nodes, 343.15),
                                               convection=convection))


@pytest.mark.parametrize("n, end", [(5, 3e5), (5, 5e5), (6, 5e5)])
def test_w3_is_not_judged_on_a_face_at_its_ambient(n, end):
    # Review finding (added after the run): these faces end within 1e-12 K of the ambient and W3 fired on rounding.
    result, found = _copper_cube(n, end)
    record = result.temperature_bounds
    assert "heat" not in kinds(found)
    assert all(v["E"] is None and "ambient" in v["reason"] for v in record["bending"].values())


@pytest.mark.parametrize("n, end", [(4, 5e5), (6, 2e5)])
def test_injection_1_no_tolerance_is_caught_where_rounding_falls_below_the_ambient(monkeypatch, n, end):
    # Injection 1 with a case of real rounding (added after the run): the cooled cube ends some 1e-12 K below its
    # ambient. Registered as caught by a warning (B2); since amendment 7 the warning speaks only above 1e-4 of the
    # range, so with a zero tolerance no warning fires: registered, not met. Post hoc, and only that: the record
    # holds no excursion with the shipped tolerance and one with a zero tolerance.
    result, found = _copper_cube(n, end)
    assert float(np.min(np.asarray(result.temperature))) < 293.15 and result.temperature_bounds["excess"] == 0.0
    monkeypatch.setattr(tb, "RANGE_TOLERANCE", 0.0)
    monkeypatch.setattr(tb, "MAGNITUDE_TOLERANCE", 0.0)
    result, found = _copper_cube(n, end)
    assert result.temperature_bounds["excess"] > 0.0 and "bounds" not in kinds(found)


def test_solves_in_parallel_threads_each_carry_their_record():
    # Review finding: the nesting depth was one number for the process, so a solve ending while another ran was
    # taken for an inner call and lost its record.
    from concurrent.futures import ThreadPoolExecutor
    n = 30
    m = rectangle_mesh(L, L, n, n)
    held = {int(i): TD for i in m.boundary["left"]}

    def solve(_):
        return solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature=held,
                                 convection={"top": (7.0 * n / L, TA)})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", galerkin.TemperatureBoundWarning)
        with ThreadPoolExecutor(12) as pool:
            results = list(pool.map(solve, range(12)))
    assert all(r.temperature_bounds is not None and r.temperature_bounds["applied"] for r in results)
    assert len({r.temperature_bounds["warnings"] for r in results}) == 1


def test_inputs_at_the_ends_of_a_double_are_not_judged():
    # A conductivity of 1e-300 W/(m K) with a source gives temperatures near 1e301 K and h dx/k near 1e300: the check
    # says nothing there (applied False, with the reason), as simcase's corner check does.
    m = rectangle_mesh(L, L, N, N)
    held = {int(i): TD for i in m.boundary["left"]}
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1e-300, prescribed_temperature=held,
                                                  heat_source_density=1.0, convection={"top": (10.0, TA)}))
    assert not found and not result.temperature_bounds["applied"]
    assert "ends of a double" in result.temperature_bounds["reason"]


def test_an_excursion_below_1e_4_of_the_range_is_recorded_but_not_warned():
    # amendment 7, the review's case: no held side, convection 1 W/(m^2 K) to 400 K on the left and h 2000 to 300 K
    # on the top and bottom. The minimum falls 5.7e-4 K below 300 K, 5.7e-6 of the range: recorded, not warned.
    m = rectangle_mesh(L, L, N, N)
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=1.0, prescribed_temperature={},
                                                  convection={"left": (1.0, TD), "top": (2000.0, TA),
                                                              "bottom": (2000.0, TA)}))
    record = result.temperature_bounds
    assert 1e-4 < record["excess"] < 1e-3 and "bounds" not in kinds(found)
    assert record["excess"] < tb.WARNING_SHARE * (record["upper"] - record["lower"])


def test_with_a_single_given_temperature_the_share_is_of_the_solved_range():
    # review (amendment 7): one ambient and no held side give no range of their own. A strip heated from its left end
    # dips 4e-3 K below the ambient, 1.5e-5 of its 270 K rise: recorded, not warned.
    m = rectangle_mesh(0.12, 0.005, 48, 2)
    result, found = run(lambda: solve_steady_heat(m, thermal_conductivity=0.6535, prescribed_temperature={},
                                                  inward_heat_flux={"left": 1e5},
                                                  convection={"top": (2000.0, TA), "bottom": (2000.0, TA)}))
    record = result.temperature_bounds
    assert record["lower"] == record["upper"] or record["upper"] is None
    assert 0.0 < record["excess"] < tb.WARNING_SHARE * float(np.ptp(np.asarray(result.temperature)))
    assert "bounds" not in kinds(found)
