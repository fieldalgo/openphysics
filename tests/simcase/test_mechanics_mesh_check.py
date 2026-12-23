# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.mesh_check`` of the plate and shell documents (docs/packages/simcase/mechanics_shell.md).

Registered on 2026-12-23 before the code (gates G1 to G9; the engine-level pairs of G1 to G3 are too long for the tests, their
table is on the page). Here: G4 rigid motion, G5 rotation, shift and mm, G6 the check changes no result, G7 the reported
change is that of two separate runs, G8 the choice of the second grid and its refusals, the words, and the blind side."""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from galerkin.mesh import ShellMesh, parametric_shell_mesh, rectangle_mesh
from galerkin.shell import solve_shell
from scipy.spatial.transform import Rotation
from simcase import Document, DocumentError, run
from simcase.mechanics_mesh_check import CHANGE_LIMIT, displacement_change, estimate, second_grid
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


def test_equal_fields_no_load_and_foreign_vertices():
    a, b = cylinder(4), cylinder(8)
    assert displacement_change(a.nodes, field(a), b.nodes, field(b), b.triangles) <= 1e-14
    assert displacement_change(a.nodes, 0 * a.nodes, b.nodes, 0 * b.nodes, b.triangles) == 0.0
    c = cylinder(3)
    with pytest.raises(ValueError, match="no vertex of the finer one"):
        displacement_change(c.nodes, field(c), b.nodes, field(b), b.triangles)


@pytest.mark.parametrize("name", ["shell_scordelis_lo_roof", "shell_cross_ply_panel", "plate_mindlin_square",
                                  "plate_angle_ply_clamped"])
def test_g6_g7_the_results_stay_and_the_change_is_that_of_two_runs(name):
    own, checked = solved(example(name, (8, 8))), solved(example(name, (8, 8), True))
    half, off = solved(example(name, (4, 4))), solved(example(name, (8, 8), False))
    assert bits(own) == bits(checked) == bits(off)
    entry = checked.summary()["mesh_check"]
    want = displacement_change(half.mesh.nodes, vertex_displacement(half.mesh, half.solved), own.mesh.nodes,
                               vertex_displacement(own.mesh, own.solved), own.mesh.triangles)
    assert entry["displacement_change"] == pytest.approx(want, rel=1e-12, abs=0)
    assert entry["second_grid"] == "half" and entry["second_cells"] == [4, 4] and entry["cells"] == [8, 8]
    assert ("von_mises_stress_change" in entry) == ("layers" not in own.inputs)      # no von Mises stress of a laminate
    warned = [d for d in checked.doc.diagnostics if d.code == "W-MESH-CHANGE"]
    assert len(warned) == (entry["displacement_change"] > CHANGE_LIMIT)
    curved = name.startswith("shell")
    for result in (own, off):
        summary = result.summary()
        assert ("mesh_check" in summary) == curved                                    # one note on curved shells, no code
        assert not [d for d in result.doc.diagnostics if d.code == "W-MESH-CHANGE"]
        if curved:
            assert summary["mesh_check"]["checked"] is False and '"mesh_check": true' in summary["mesh_check"]["note"]
            assert "mesh check: the mesh of this curved shell was not checked" in "\n".join(result.log)


def test_the_words_of_a_small_and_a_large_change():
    small = solved(example("shell_scordelis_lo_roof", (16, 16), True)).summary()["mesh_check"]["statement"]
    assert "between 8 x 8 and 16 x 16 cells; that speaks for the 16 x 16 grid" in small
    result = solved(example("shell_scordelis_lo_roof", (4, 4), True))
    large = result.summary()["mesh_check"]["statement"]
    assert "the 4 x 4 grid is not shown to be right" in large and "mostly the error of the 2 x 2 grid" in large
    assert "mesh.subdivision_count [8, 8] (estimated" in large and "GB" in large
    (warning,) = [d for d in result.doc.diagnostics if d.code == "W-MESH-CHANGE"]
    assert warning.message == large and warning.path == "mesh.subdivision_count"
    twice = solved(example("shell_scordelis_lo_roof", (5, 5), True)).summary()["mesh_check"]
    assert twice["second_grid"] == "twice" and twice["second_cells"] == [10, 10] and "odd count" in twice["reason"]
    assert "its own error" in twice["statement"] or "own error is most" in twice["statement"]
    for text in (small, large, twice["statement"]):
        assert "wrong" not in text and "the error is" not in text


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
    for name in ("thermal_slab", "elastic_plate", "hadley_rib"):
        d = example(name, check=True)
        with pytest.raises(DocumentError, match="read by mechanics.plate2d and mechanics.shell3d only"):
            Document.from_dict(d).validate()


def test_failure_is_not_repeated():
    got = solved(example("plate_laminate_reserve", (8, 8), True)).summary()
    assert "failure" in got and got["mesh_check"]["scope"].startswith("the linear solve only")


def test_the_estimate_is_studio_s_and_grows_with_the_grid():
    seconds, megabytes = estimate("shell", 8192)
    assert (seconds, megabytes) == (65.0, 2440.0)
    for kind in ("isotropic_plate", "laminated_plate", "shell"):
        assert all(b > 3 * a for a, b in zip(estimate(kind, 2048), estimate(kind, 8192)))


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
