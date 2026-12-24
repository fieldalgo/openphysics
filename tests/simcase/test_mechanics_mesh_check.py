# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.mesh_check`` of the plate and shell documents (docs/packages/simcase/mechanics_shell.md).

Registered on 2026-12-23 before the code (gates G1 to G9; the engine-level pairs of G1 to G3 are too long for the tests, their
table is on the page). Here: G4 rigid motion, G5 rotation, shift and mm, G6 the check changes no result, G7 the reported
change is that of two separate runs, G8 the choice of the second grid and its refusals, and the blind side. After an
independent review: what each verdict means on cases whose finer solution is known, and displacements that are rounding.
Since 2026-12-24 twice the cells decide after a large change; ``undecided`` tests what is said where the size does not allow it."""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from galerkin.mesh import ShellMesh, parametric_shell_mesh, rectangle_mesh
from galerkin.shell import solve_shell
from scipy.spatial.transform import Rotation
from simcase import Document, DocumentError, run
from simcase import mechanics_mesh_check
from simcase.mechanics_mesh_check import (CHANGE_LIMIT, FINER_LIMIT, UNSURE_LIMIT, compare, decide, displacement_change, estimate,
                                          second_grid)
from simcase.mechanics_shell import vertex_displacement

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def example(name, cells=None, check=None):
    d = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    if cells is not None:
        d["mesh"]["subdivision_count"] = list(cells)
    if check is not None:
        d.setdefault("results", {})["mesh_check"] = check
    return d


def solved(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


@pytest.fixture
def undecided(monkeypatch):
    monkeypatch.setattr(mechanics_mesh_check, "decide", lambda *args: None)


def bits(result):
    return {k: v.tobytes() for k, v in result.arrays().items()}


def field(mesh, seed=0):
    x = mesh.nodes / np.abs(mesh.nodes).max()
    return np.stack([np.sin(2 * x[:, 0]) * x[:, 1], x[:, 2] ** 2, np.cos(x[:, 0] + x[:, 1])], 1)


def cylinder(n):
    return parametric_shell_mesh(lambda q: np.stack([q[:, 0], np.sin(q[:, 1]), np.cos(q[:, 1])], 1),
                                 u_range=(0, 1.5), v_range=(0, 1.5), nx=n, ny=n)


def test_g4_g5_the_change_ignores_rigid_motions_and_units():
    a, b = cylinder(4), cylinder(8)
    ua, ub = field(a) * 1.03, field(b)
    want = displacement_change(a.nodes, ua, b.nodes, ub, b.triangles)
    turn = np.array([3.0, -1.0, 2.0]) * 1000
    rigid = lambda m: 500 + np.cross(turn, m.nodes)                          # noqa: E731
    got = displacement_change(a.nodes, ua + rigid(a), b.nodes, ub + rigid(b), b.triangles)
    assert abs(got / want - 1) <= 1e-6
    r = Rotation.random(random_state=3).as_matrix().T
    got = displacement_change((a.nodes @ r + 5) * 1e3, ua @ r * 1e3, (b.nodes @ r + 5) * 1e3, ub @ r * 1e3, b.triangles)
    assert abs(got / want - 1) <= 1e-6
    # a plate's deflection: its three rigid motions
    a, b = rectangle_mesh(1.0, 1.0, 4, 4), rectangle_mesh(1.0, 1.0, 8, 8)
    w = lambda m, s=0.0: m.nodes[:, 0] ** 2 * m.nodes[:, 1] + s * (7 + m.nodes[:, 0] - 2 * m.nodes[:, 1])   # noqa: E731
    want = displacement_change(a.nodes, 1.1 * w(a), b.nodes, w(b), b.triangles)
    assert abs(displacement_change(a.nodes, 1.1 * w(a) + w(a, 1e3) - w(a), b.nodes, w(b, 1e3), b.triangles) / want - 1) <= 1e-6


def plain_change(coarse, fine):
    """The largest difference at the shared vertices over the finer's largest displacement, rigid motions left in; the vertices
    found by their coordinates, without the module's code."""
    place = {tuple(np.round(x, 9)): i for i, x in enumerate(fine.mesh.nodes)}
    same = [place[tuple(np.round(x, 9))] for x in coarse.mesh.nodes]
    a, b = (vertex_displacement(r.mesh, r.solved).reshape(len(r.mesh.nodes), -1) for r in (coarse, fine))
    return np.linalg.norm(a - b[same], axis=1).max() / np.linalg.norm(b, axis=1).max()


def test_equal_fields_no_load_and_foreign_vertices():
    a, b = cylinder(4), cylinder(8)
    assert displacement_change(a.nodes, field(a), b.nodes, field(b), b.triangles) <= 1e-14
    assert displacement_change(a.nodes, 0 * a.nodes, b.nodes, 0 * b.nodes, b.triangles) == 0.0
    c = cylinder(3)
    with pytest.raises(ValueError, match="no vertex of the finer one"):
        displacement_change(c.nodes, field(c), b.nodes, field(b), b.triangles)


@pytest.mark.parametrize("name, n", [("shell_scordelis_lo_roof", 8), ("shell_cross_ply_panel", 4),
                                     ("plate_mindlin_square", 8), ("plate_angle_ply_clamped", 8)])
def test_g6_g7_the_results_stay_and_the_change_is_that_of_two_runs(name, n, monkeypatch):
    monkeypatch.setattr(mechanics_mesh_check, "MOST_TRIANGLES", 1_000)              # shorter; the search is tested below
    own, checked = solved(example(name, (n, n))), solved(example(name, (n, n), True))
    half, off = solved(example(name, (n // 2, n // 2))), solved(example(name, (n, n), False))
    assert bits(own) == bits(checked) == bits(off)
    entry = checked.summary()["mesh_check"]
    a, b = vertex_displacement(half.mesh, half.solved), vertex_displacement(own.mesh, own.solved)
    want = compare(half.mesh.nodes, a, own.mesh.nodes, b, own.mesh.triangles)
    assert entry["displacement_change"] == pytest.approx(want.deformation, rel=1e-12, abs=0)
    assert entry["displacement_change_with_rigid_motion"] == pytest.approx(plain_change(half, own), rel=1e-12, abs=0)
    assert entry["second_grid"] == "half" and entry["second_cells"] == [n // 2, n // 2] and entry["cells"] == [n, n]
    assert ("von_mises_stress_change" in entry) == ("layers" not in own.inputs)      # no von Mises stress of a laminate
    warned = [d for d in checked.doc.diagnostics if d.code == "W-MESH-CHANGE"]
    judged = max(entry["displacement_change"], entry["displacement_change_with_rigid_motion"])
    finer = entry.get("finer_grid")
    assert (finer is not None) == (judged > CHANGE_LIMIT or entry["stress_size_change"] > entry["stress_size_change_limit"])
    coarse = finer is not None and max(finer["largest_displacement_change"], finer["stress_size_change"]) > FINER_LIMIT
    assert len(warned) == coarse == (entry["verdict"] != "speaks_for_displacement")
    curved = name.startswith("shell")
    for result in (own, off):
        summary = result.summary()
        assert ("mesh_check" in summary) == curved                                    # one note on curved shells, no code
        assert not [d for d in result.doc.diagnostics if d.code == "W-MESH-CHANGE"]
        if curved:
            assert summary["mesh_check"]["checked"] is False and '"mesh_check": true' in summary["mesh_check"]["note"]
            assert "mesh check: the mesh of this curved shell was not checked" in "\n".join(result.log)


def warnings(result):
    return [d for d in result.doc.diagnostics if d.code == "W-MESH-CHANGE"]


def section(name, cells, **changes):
    """An example on ``cells`` cells with the check, keys of its physics entry replaced (None removes one)."""
    d = example(name, cells, True)
    entry = next(iter(d["physics"].values()))
    for key, value in changes.items():
        entry.pop(key, None)
        if value is not None:
            entry[key] = value
    return d


def test_a_small_and_a_large_change_and_twice_the_cells(undecided):
    small = solved(example("shell_scordelis_lo_roof", (16, 16), True)).summary()["mesh_check"]
    assert small["verdict"] == "speaks_for_displacement" and "next_step" not in small
    assert "speaks for the displacement on the 16 x 16 grid; the largest von Mises stress changed by" in small["statement"]
    result = solved(example("shell_scordelis_lo_roof", (8, 8), True))
    large = result.summary()["mesh_check"]
    assert large["verdict"] == "not_shown" and CHANGE_LIMIT < large["displacement_change"] <= UNSURE_LIMIT
    assert "8 x 8 grid is not shown to be right. The change is mostly the error of the 4 x 4 grid" in large["statement"]
    assert "8 x 8 may still be good enough" in large["statement"]
    assert large["next_step"]["cells"] == [16, 16] and "mesh.subdivision_count [16, 16] (estimated" in large["statement"]
    (warning,) = warnings(result)
    assert warning.message == large["statement"] and warning.path == "mesh.subdivision_count"
    twice = solved(example("shell_scordelis_lo_roof", (5, 5), True)).summary()["mesh_check"]
    assert twice["second_grid"] == "twice" and twice["second_cells"] == [10, 10] and "odd count" in twice["reason"]
    assert "own error" in twice["statement"]


def test_a_displacement_that_is_rounding_is_not_compared():
    """Clamped in its plane and heated evenly, a flat laminate is stressed and does not move: 1e-19 m against 1e-4 m of free
    expansion. A pressure that moves it, however little beside the heating, is compared."""
    heat = {"gauge_pressure": None, "temperature_change": "100 K"}
    plate = section("plate_angle_ply_clamped", (8, 8), **heat)
    shell = section("shell_cross_ply_panel", (8, 8), surface={"type": "plane"}, **heat)
    shell["materials"]["cfrp"]["orthotropic"]["linear_expansion_coefficient"] = ["1e-6 1/K", "3e-5 1/K"]
    for d in (plate, shell):
        result = solved(d)
        entry = result.summary()["mesh_check"]
        assert result.peak() < 1e-15 and entry["verdict"] == "rounding" and not warnings(result)
        assert "no displacement to compare" in entry["statement"] and "displacement_change" not in entry
    next(iter(plate["physics"].values()))["gauge_pressure"] = "0.01 Pa"
    pressed = solved(plate)
    alone = solved(section("plate_angle_ply_clamped", (8, 8), gauge_pressure="0.01 Pa"))
    assert pressed.peak() < 1e-5
    got, want = (r.summary()["mesh_check"]["displacement_change"] for r in (pressed, alone))
    assert got == pytest.approx(want, rel=1e-6)


def test_the_two_changes_of_a_cantilever_plate(undecided):
    """Most of its displacement is a rotation. The change without the rigid motion is large, the plain one and the true
    error small: both are given, and the verdict is only that the grid is not shown to be right."""
    d = section("plate_mindlin_square", (16, 16), supports={"left": "clamped"})
    entry = (own := solved(d)).summary()["mesh_check"]
    fine = solved({**d, "mesh": {"subdivision_count": [64, 64]}, "results": {}})
    error = plain_change(own, fine)
    assert error < 0.01 and entry["displacement_change_with_rigid_motion"] < 0.02 < 0.1 < entry["displacement_change"]
    assert entry["verdict"] == "not_shown" and entry["displacement_change"] <= UNSURE_LIMIT
    for key in ("displacement_change", "displacement_change_with_rigid_motion"):
        assert f"{100 * entry[key]:.3g} %" in entry["statement"]


def panel(cells):
    return section("shell_scordelis_lo_roof", cells, surface={"type": "cylinder", "radius": "5 m"}, thickness="1 mm",
                   youngs_modulus="200 GPa", poisson_ratio=0.3, traction=None, gauge_pressure="1 Pa",
                   held={side: ["clamped"] for side in ("left", "right", "bottom", "top")})


def test_a_grid_too_coarse_to_judge_gets_no_comfort(undecided):
    """A clamped cylindrical panel of R/h = 5000: 8 x 8 cells are more than 30 % away from 32 x 32."""
    d = panel((8, 8))
    d["geometry"]["domain"] = {"xmin": 0, "xmax": 1, "ymin": -0.5, "ymax": 0.5}
    entry = (own := solved(d)).summary()["mesh_check"]
    error = plain_change(own, solved({**d, "mesh": {"subdivision_count": [32, 32]}, "results": {}}))
    print(f"changes {entry['displacement_change']:.3g}, {entry['displacement_change_with_rigid_motion']:.3g}; error {error:.3g}")
    assert error > 0.3 and entry["verdict"] == "too_coarse" and entry["displacement_change"] > UNSURE_LIMIT
    assert "too coarse to judge" in entry["statement"] and "good enough" not in entry["statement"]
    assert "refine and check again: next, try mesh.subdivision_count [16, 16]" in entry["statement"]


def test_twice_the_cells_decide_after_a_large_change():
    """A cantilever plate that is right within 1 % is no longer doubted; the panel of R/h = 5000 is still too coarse, and the
    advised grid is enough."""
    right = solved(section("plate_mindlin_square", (16, 16), supports={"left": "clamped"}))
    entry = right.summary()["mesh_check"]
    assert entry["displacement_change"] > CHANGE_LIMIT and entry["verdict"] == "speaks_for_displacement" and not warnings(right)
    assert entry["finer_grid"]["cells"] == [32, 32] and "which decides" in entry["statement"] and "next_step" not in entry
    d = panel((6, 6))
    d["geometry"]["domain"] = {"xmin": 0, "xmax": 1, "ymin": -0.5, "ymax": 0.5}
    coarse = solved(d)
    entry, (warning,) = coarse.summary()["mesh_check"], warnings(coarse)
    assert entry["verdict"] == "too_coarse" and "the 6 x 6 grid is too coarse" in warning.message
    enough = entry["next_step"]["cells"]
    assert f"mesh.subdivision_count [{enough[0]}, {enough[1]}]" in warning.message
    settled = 1.60534e-7                                                    # m, on 64 x 64 cells
    advised = solved({**d, "mesh": {"subdivision_count": enough}, "results": {}}).peak()
    assert coarse.peak() / settled > 1.25 and advised / settled == pytest.approx(1.0, abs=0.02)


def test_how_a_grid_is_decided_on():
    """Values that approach 1 with the square of the cell size, 0.1 off on 4 x 4 cells."""
    asked = []

    def at(cells):
        asked.append(cells)
        return np.array([1 + 0.8 * (1 / cells[0]**2 + 1 / cells[1]**2), 1.0])
    found = decide((4, 4), at((4, 4)), at)
    assert found.too_coarse and found.stress == 0.0 and found.displacement == pytest.approx(1.1 / 1.025 - 1)
    assert found.enough == (16, 16) and asked[1:] == [(8, 8), (16, 16), (32, 32)] and found.solves == 3
    assert not decide((16, 16), at((16, 16)), at).too_coarse
    del asked[:]
    large = decide((60, 60), np.array([1.05, 1.0]), at)                    # one side after the other: 2 x 60 x 120 triangles
    assert asked == [(120, 60), (60, 120)] and large.too_coarse and min(large.enough) >= 120
    assert decide((80, 80), np.array([1.05, 1.0]), at) is None
    assert decide((4, 4), at((4, 4)), lambda cells: None) is None and decide((60, 60), at((60, 60)), lambda cells: None) is None
    short = decide((4, 4), at((4, 4)), lambda cells: at(cells) if cells[0] <= 8 else None)      # the search stops early
    assert short.too_coarse and short.solves == 1 and short.enough == (12, 12)
    assert decide((80, 80), np.array([1.05, 1.0]), at, np.array([1.0, 1.0])).enough == (240, 240)


def test_a_settled_displacement_says_nothing_of_the_stress():
    """A clamped plate with a force at its centre, where the stress has no limit: the displacement settles, the largest
    stress does not, and the same sentence says so. A laminate's stresses are not compared."""
    force = [{"position": ["0.5 m", "0.5 m"], "force": "100 N"}]
    entry = solved(section("plate_mindlin_square", (32, 32), gauge_pressure=None, point_forces=force)).summary()["mesh_check"]
    assert entry["verdict"] == "speaks_for_displacement" and entry["von_mises_stress_change"] > 0.15
    assert ("speaks for the displacement on the 32 x 32 grid; the largest von Mises stress changed by "
            f"{100 * entry['von_mises_stress_change']:.3g} % and is not judged") in entry["statement"]
    laminate = solved(example("plate_angle_ply_clamped", (16, 16), True)).summary()["mesh_check"]["statement"]
    assert "stresses and reserve factors were not compared" in laminate


def test_g8_the_second_grid():
    yes, no = (lambda cells: True), (lambda cells: False)
    choose = lambda counts, around=False, on=yes, limit=200_000: second_grid(    # noqa: E731
        counts, around=around, on_vertices=on, triangle_limit=limit)
    assert choose((8, 6)).cells == (4, 3) and choose((8, 6)).half
    assert choose((7, 6)).cells == (14, 12) and "odd" in choose((7, 6)).reason
    assert choose((2, 8)).cells == (4, 16) and "too few" in choose((2, 8)).reason
    assert choose((8, 6), around=True).cells == (16, 12) and choose((8, 8), around=True).cells == (4, 4)
    assert choose((8, 8), on=no).cells == (16, 16) and "point force" in choose((8, 8), on=no).reason
    assert choose((301, 301)) .startswith("301 x 301 cells cannot be halved") and "200000 triangles" in choose((301, 301))
    assert choose((300, 300)).half                                                # a large even grid is halved


def test_g8_in_documents():
    d = example("plate_mindlin_square", (8, 8), True)
    x0, x1, y0, y1 = (d["geometry"]["domain"][k] for k in ("xmin", "xmax", "ymin", "ymax"))
    unit = d["geometry"]["length_unit"]
    load = lambda i, j: [{"position": [f"{x0 + (x1 - x0) * i / 8} {unit}", f"{y0 + (y1 - y0) * j / 8} {unit}"],    # noqa: E731
                          "force": "1 N"}]
    entry = next(iter(d["physics"].values()))
    for place, grid in (((4, 2), "half"), ((3, 2), "twice")):
        entry["point_forces"] = load(*place)
        got = solved(d).summary()["mesh_check"]
        assert got["second_grid"] == grid and ("reason" in got) == (grid == "twice")
    d = example("shell_scordelis_lo_roof", (201, 201), True)
    with pytest.raises(DocumentError, match="no second grid.*odd count.*200000 triangles") as err:
        Document.from_dict(d).validate()
    assert err.value.path == "results.mesh_check" and err.value.code == "E-DOMAIN"
    for name in ("joule_rectangle", "transient_thermal_uniform", "hadley_rib"):     # thermal_slab and elastic_plate take it now
        d = example(name, check=True)
        with pytest.raises(DocumentError, match="read by mechanics.plate2d and mechanics.shell3d, and by the documents of"):
            Document.from_dict(d).validate()


def test_failure_is_not_repeated():
    got = solved(example("plate_laminate_reserve", (8, 8), True)).summary()
    assert "failure" in got and got["mesh_check"]["scope"].startswith("the linear solve only")


def test_the_estimate_is_studio_s_and_grows_with_the_grid():
    seconds, megabytes = estimate("shell", 8192)
    assert (seconds, megabytes) == pytest.approx((5.12, 2440.0))
    for kind in ("isotropic_plate", "laminated_plate", "shell"):
        assert all(b > 3 * a for a, b in zip(estimate(kind, 2048), estimate(kind, 8192)))


def test_long_solves_are_announced_or_left_out(monkeypatch, capsys):
    """The time is judged by the document's own solve; above the limit nothing is solved, and the warning says so."""
    clock = mechanics_mesh_check.Clock("shell", 2048, 10 * estimate("shell", 2048)[0], lambda text: None)
    assert clock.expected((64, 64)) == pytest.approx(10 * estimate("shell", 8192)[0])
    clock.learn(512, 1.0)                                                  # a smaller solve says less
    assert clock.expected((32, 32)) == pytest.approx(10 * estimate("shell", 2048)[0])
    assert clock.most((32, 32)) == pytest.approx(clock.expected((64, 64))) and clock.most((80, 80)) == 0.0
    monkeypatch.setattr(mechanics_mesh_check, "ANNOUNCED", 0.0)
    odd = example("shell_scordelis_lo_roof", (5, 5), True)
    run(Document.from_dict(odd))
    printed = capsys.readouterr().out
    assert "mesh check: solving again on 10 x 10 cells, " in printed
    monkeypatch.setattr(mechanics_mesh_check, "LONGEST", 0.0)
    result = solved(odd)
    entry, (warning,) = result.summary()["mesh_check"], warnings(result)
    assert entry["checked"] is False and entry["verdict"] == "not_compared" and entry["estimated_seconds"] >= 0
    assert warning.message == entry["statement"] and "the mesh was not checked: solving on 10 x 10 cells" in warning.message
    assert "even mesh.subdivision_count" in warning.message and warning.message in "\n".join(result.log)
    # the half grid is solved, twice the cells is not
    monkeypatch.setattr(mechanics_mesh_check, "LONGEST", 600.0)
    monkeypatch.setattr(mechanics_mesh_check.Clock, "expected", lambda self, cells: 1.0 if cells[0] <= 8 else 1500.0)
    entry = solved(example("shell_scordelis_lo_roof", (8, 8), True)).summary()["mesh_check"]
    assert entry["verdict"] == "not_shown" and "finer_grid" not in entry
    assert "twice the cells would decide, but take about 25 min, more than the 10 min" in entry["statement"]



def test_the_search_for_a_grid_stops_in_time(monkeypatch):
    """The verdict is solved for whatever it takes; the grids after it only while the check stays within its time, and what was not
    solved is said to be an extrapolation."""
    d = panel((6, 6))
    d["geometry"]["domain"] = {"xmin": 0, "xmax": 1, "ymin": -0.5, "ymax": 0.5}
    monkeypatch.setattr(mechanics_mesh_check, "SEARCH_SECONDS", 1e9)
    full = solved(d).summary()["mesh_check"]
    monkeypatch.setattr(mechanics_mesh_check, "SEARCH_SECONDS", 0.0)
    monkeypatch.setattr(mechanics_mesh_check, "SEARCH_SHARE", 0.0)
    result = solved(d)
    entry, (warning,) = result.summary()["mesh_check"], warnings(result)
    assert entry["finer_grid"] == full["finer_grid"] and entry["verdict"] == full["verdict"] == "too_coarse"
    assert full["next_step"]["tried"] is True and "an extrapolation" not in full["statement"]
    assert entry["next_step"]["tried"] is False and entry["next_step"]["cells"][0] > 12
    assert "an extrapolation: the search stopped before it solved a grid that is enough" in warning.message
    clock = mechanics_mesh_check.Clock("shell", 128, 0.1, lambda text: None)
    clock.allowed, clock.spent = 5.0, 4.0
    monkeypatch.setattr(mechanics_mesh_check.Clock, "expected", lambda self, cells: 0.9 if cells[0] <= 8 else 1.1)
    assert clock.search((8, 8), lambda cells: "solved") == "solved" and clock.search((16, 16), lambda cells: "solved") is None

def test_the_blind_side_a_small_change_can_go_with_a_large_error():
    """A sphere part under pressure with every diagonal in one direction (the documents never build it): from 8 to 16 cells
    the displacement changes by much less than the error of the 8 x 8 grid, which is above 100 %."""
    h, nu = 1 / 800, 0.3
    w = (1 - nu) / (2 * h)
    fields = []
    for n in (8, 16):
        flat = rectangle_mesh(1.0, 1.0, n, n)
        u, v = np.pi / 4 * (1 + flat.nodes[:, 0]), np.pi / 2 * flat.nodes[:, 1]
        mesh = ShellMesh(np.stack([np.sin(u) * np.cos(v), np.sin(u) * np.sin(v), np.cos(u)], 1), flat.triangles,
                         flat.boundary_edges)
        r = solve_shell(mesh, youngs_modulus=1.0, poisson_ratio=nu, thickness=h, traction=lambda x: x,
                        held={"right": ("uz", "rx", "ry"), "bottom": ("uy", "rx", "rz"), "top": ("ux", "ry", "rz")},
                        prescribed={"left": (lambda x: w * x, lambda x: 0 * x)})
        fields.append((mesh, r.displacement[:len(mesh.nodes)]))
    (a, ua), (b, ub) = fields
    change = displacement_change(a.nodes, ua, b.nodes, ub, b.triangles)
    error = float(np.abs((ua * a.nodes).sum(1) / w - 1).max())
    print(f"change {change:.3g}, error {error:.3g}")
    assert error > 1.0 and change < 0.5 * error


FAILED = [(MemoryError(), "not enough memory"), (RuntimeError("Factor is exactly singular"), "Factor is exactly singular"),
          (ValueError("the solve is too ill-conditioned"), "the solve is too ill-conditioned"),
          (DocumentError("physics.s: the solve failed", path="physics.s", code="E-CONTRACT"), "physics.s: the solve failed")]


@pytest.mark.parametrize("failed, words", FAILED, ids=["memory", "singular", "value", "document"])
def test_a_second_solve_that_fails_keeps_the_result(monkeypatch, failed, words):
    """The first comparison, the solve that decides and the search each fail in turn; the document's own solve is done by then."""
    from simcase import mechanics_shell
    coarse = example("shell_scordelis_lo_roof", (4, 4), True)
    plain, engine = solved(example("shell_scordelis_lo_roof", (4, 4), False)), mechanics_shell._solve

    def with_failure_from(cells):
        def solve(doc):
            if doc.si["mesh"]["subdivision_count"][0] >= cells:
                raise failed
            return engine(doc)
        monkeypatch.setattr(mechanics_shell, "_solve", solve)
        result = solved(coarse)
        assert bits(result) == bits(plain)
        entry, (warning,) = result.summary()["mesh_check"], warnings(result)
        assert warning.message == entry["statement"]
        return entry
    entry = with_failure_from(0)
    assert entry["checked"] is False and entry["verdict"] == "not_compared" and "estimated_seconds" not in entry
    assert entry["statement"].startswith(f"the mesh was not checked: the solve on 2 x 2 cells failed: {words}")
    entry = with_failure_from(8)
    assert "finer_grid" not in entry and f"twice the cells would decide, but their solve failed: {words}" in entry["statement"]
    entry = with_failure_from(16)                                     # only the search fails: the grid it names is extrapolated
    assert entry["verdict"] == "too_coarse" and entry["next_step"]["tried"] is False


def test_a_grid_that_no_machine_solves_is_not_advised():
    grid = second_grid((126, 168), around=False, on_vertices=lambda cells: True, triangle_limit=200_000)
    check = mechanics_mesh_check.MeshCheck((126, 168), grid, mechanics_mesh_check.Change(0.2, 0.2, 1.0, 1.0), 0.0, None, False, "shell",
                                           200_000, 1.0)
    assert estimate("shell", 2*252*336)[1] > mechanics_mesh_check.MOST_MEGABYTES
    assert "next, try" not in check.next_step() and "252 x 336 cells, would take about" in check.next_step()
