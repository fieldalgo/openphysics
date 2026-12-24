# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A submodel names the loads and supports of the global model that it lacks (docs/packages/galerkin/submodel3d.md)."""
import time
import warnings

import cyclic_cases as C
import numpy as np
import pytest

from galerkin import submodel3d
from galerkin.coupling.transfer3d import SourceIndex
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.submodel3d import SubmodelLoadWarning, solve_submodel_elasticity_3d, solve_submodel_steady_heat_3d
from galerkin.thermal3d import solve_steady_heat_3d

STEEL = dict(youngs_modulus=200e9, poisson_ratio=0.3)
GRAVITY = (7850 * 981.0, 0.0, 0.0)      # 100 times the weight, along the bar


def said(solve, **data):
    """The text of the load warning, or "" without one."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        solve(**data)
    texts = [str(w.message) for w in caught if issubclass(w.category, SubmodelLoadWarning) and "NOT CHECKED" not in str(w.message)]
    assert len(texts) <= 1
    return texts[0] if texts else ""


def block(lengths, cells, start=0.0):
    mesh = box_mesh(*lengths, *cells)
    return Mesh3D(mesh.nodes + [start, 0, 0], mesh.tets, tagged_faces=mesh.tagged_faces)


def held(mesh, **faces):
    """{(node, component): 0} of box faces: held(mesh, x0="xyz", y0="y")."""
    return {(int(n), "xyz".index(c)): 0.0 for face, components in faces.items() for n in mesh.boundary[face] for c in components}


@pytest.fixture(scope="module", params=[False, True], ids=["linear", "quadratic"])
def bar(request):
    mesh = block((0.4, 0.05, 0.02), (16, 2, 1))
    mesh = QuadraticMesh3D(mesh) if request.param else mesh
    return mesh, solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, x0="xyz"), body_force_density=GRAVITY, **STEEL)


@pytest.mark.parametrize("cells", [(4, 3), (1, 1)], ids=["finer", "coarser"])
@pytest.mark.parametrize("length", [0.05, 0.2])
def test_l1_a_forgotten_body_force(bar, length, cells):
    piece = QuadraticMesh3D(block((length, 0.05, 0.02), (round(length * (80 if cells[0] > 1 else 20)), *cells), 0.1))
    data = dict(mesh=piece, cut_faces=("x0", "x1"), global_mesh=bar[0], global_result=bar[1], **STEEL)
    text = said(solve_submodel_elasticity_3d, **data)
    assert "the piece lacks a load of" in text and "along x" in text and "support of" not in text
    assert not said(solve_submodel_elasticity_3d, body_force_density=GRAVITY, **data)
    assert "has reversed a load of" in said(solve_submodel_elasticity_3d, body_force_density=tuple(-g for g in GRAVITY), **data)


# ---- L2: a plate with a hole in plane strain --------------------------------------------------------------------------

def quarter(outer, radial, angular):
    return QuadraticMesh3D(C.Wheel(4, np.geomspace(1.0, outer, radial + 1), angular, [0.0, 0.2]).sector)


def symmetric(mesh, planes="xyz"):
    x = mesh.nodes
    where = {"x": np.abs(x[:, 0]) < 1e-9, "y": np.abs(x[:, 1]) < 1e-9, "z": np.ones(len(x), dtype=bool)}
    return {(int(n), "xyz".index(c)): 0.0 for c in planes for n in np.flatnonzero(where[c])}


@pytest.fixture(scope="module")
def plate():
    mesh = quarter(12.0, 14, 6)
    rim = np.unique(mesh.tagged_faces["rim"])
    angle = np.arctan2(mesh.nodes[rim, 1], mesh.nodes[rim, 0])
    motion = symmetric(mesh)      # the rim moves as under a tension along x
    for n, a in zip(rim, angle):
        motion.setdefault((int(n), 0), 12.0 * np.cos(a) * 0.91)
        motion.setdefault((int(n), 1), -12.0 * np.sin(a) * 0.39)
    return mesh, solve_elasticity_3d(mesh, youngs_modulus=1.0, poisson_ratio=0.3, prescribed_displacement=motion)


@pytest.mark.parametrize("cut", [3.0, 8.0])
def test_l2_forgotten_supports(plate, cut):
    mesh = quarter(cut, 7, 6)
    data = dict(mesh=mesh, cut_faces="rim", global_mesh=plate[0], global_result=plate[1], outside_distance_limit=0.3,
                youngs_modulus=1.0, poisson_ratio=0.3)
    assert not said(solve_submodel_elasticity_3d, prescribed_displacement=symmetric(mesh), **data)
    corner = int(np.argmin(np.linalg.norm(mesh.nodes - [1.0, 0.0, 0.0], axis=1)))
    text = said(solve_submodel_elasticity_3d, prescribed_displacement={**symmetric(mesh, "xy"), (corner, 2): 0.0}, **data)
    assert "lacks a support of" in text and "along z" in text and "along x" not in text
    assert "N along x" in said(solve_submodel_elasticity_3d, prescribed_displacement=symmetric(mesh, "yz"), **data)


@pytest.mark.parametrize("order", [1, 2])
def test_l3_a_forgotten_heat_source(order):
    mesh = block((0.4, 0.05, 0.02), (16, 4, 2))
    result = solve_steady_heat_3d(mesh, thermal_conductivity=20.0, prescribed_temperature={"x0": 300.0} if order == 2 else dict.fromkeys(
        mesh.boundary["x0"].tolist(), 300.0), heat_source_density=1e6, convection={"y1": (50.0, 290.0)}, element_order=order)
    piece = block((0.1, 0.05, 0.02), (10, 6, 4), 0.1)
    data = dict(mesh=QuadraticMesh3D(piece) if order == 2 else piece, cut_faces=("x0", "x1"), global_mesh=mesh, global_result=result,
                thermal_conductivity=20.0)
    assert not said(solve_submodel_steady_heat_3d, heat_source_density=1e6, convection={"y1": (50.0, 290.0)}, **data)
    text = said(solve_submodel_steady_heat_3d, convection={"y1": (50.0, 290.0)}, **data)
    assert "inside the body" in text and "lacks a load of" in text and " W" in text and "global face" not in text
    assert "'y1'" in said(solve_submodel_steady_heat_3d, heat_source_density=1e6, **data)


# ---- L6: unusual pieces that lack nothing -----------------------------------------------------------------------------

@pytest.fixture(scope="module")
def beam():
    mesh = QuadraticMesh3D(block((1.0, 0.4, 0.4), (8, 3, 3)))
    result = solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, x0="xyz", y0="y"), **STEEL,
                                 traction={"x1": (1e6, 0.0, 2e5), "z1": (0.0, 0.0, -3e5), "y0": (0.0, -7e5, 0.0)})
    return dict(global_mesh=mesh, global_result=result, **STEEL)


def test_l6_unusual_pieces_that_lack_nothing(beam):
    top, side = {"z1": (0.0, 0.0, -3e5)}, {"y0": (0.0, -7e5, 0.0)}
    piece = QuadraticMesh3D(block((0.4, 0.4, 0.4), (6, 5, 5), 0.3))
    middle = dict(mesh=piece, cut_faces=("x0", "x1"), **beam)
    support = held(piece, y0="y")
    assert not said(solve_submodel_elasticity_3d, prescribed_displacement=support, traction={**top, **side}, **middle)
    assert not said(solve_submodel_elasticity_3d, prescribed_displacement=support, traction=top, **middle)      # a load on a held face
    assert "'z1'" in said(solve_submodel_elasticity_3d, prescribed_displacement=support, traction=side, **middle)

    solved, index = beam["global_result"].stress_field, SourceIndex(beam["global_mesh"].linear_mesh)

    def carried(points, normals):
        place = index.locate(points, eps=1e-6)
        return np.einsum("nij,nj->ni", solved.stress_at(place.tet, place.bary), normals)
    assert not said(solve_submodel_elasticity_3d, traction={**top, "y0": carried}, **middle)      # the support as its traction

    end = QuadraticMesh3D(block((0.4, 0.4, 0.4), (6, 5, 5), 0.6))
    data = dict(mesh=end, prescribed_displacement=held(end, y0="y"), traction={**top, **side}, **beam)
    assert not said(solve_submodel_elasticity_3d, cut_faces=("x0", "x1"), **data)      # the loaded end as a cut
    assert "'x1'" in said(solve_submodel_elasticity_3d, cut_faces="x0", **data)


def test_l6_a_new_hole_through_a_loaded_face(beam):
    whole = block((0.4, 0.4, 0.4), (12, 12, 4), 0.3)
    middle = whole.nodes[whole.tets].mean(axis=1)
    used, tets = np.unique(whole.tets[np.hypot(middle[:, 0] - 0.5, middle[:, 1] - 0.2) > 0.07], return_inverse=True)
    linear = Mesh3D(whole.nodes[used], tets.reshape(-1, 4))
    faces = linear.outward_boundary_faces()
    x = linear.nodes[faces]
    tags = {name: faces[np.all(np.abs(x[:, :, axis] - value) < 1e-9, axis=1)] for name, axis, value in (
        ("x0", 0, 0.3), ("x1", 0, 0.7), ("y0", 1, 0.0), ("z1", 2, 0.4))}
    tags["hole"] = faces[np.all(np.hypot(x[:, :, 0] - 0.5, x[:, :, 1] - 0.2) < 0.15, axis=1) & (np.ptp(x[:, :, 2], axis=1) > 1e-9)]
    listed = {tuple(face) for some in tags.values() for face in some.tolist()}
    tags["rest"] = np.array([face for face in faces.tolist() if tuple(face) not in listed])
    piece = QuadraticMesh3D(Mesh3D(linear.nodes, linear.tets, tagged_faces=tags))
    support = {(int(n), 1): 0.0 for n in np.unique(piece.tagged_faces["y0"])}
    data = dict(mesh=piece, cut_faces=("x0", "x1"), detail_faces="hole", prescribed_displacement=support, **beam)
    assert not said(solve_submodel_elasticity_3d, traction={"z1": (0.0, 0.0, -3e5)}, **data)
    assert "'z1'" in said(solve_submodel_elasticity_3d, **data)


def test_l4_a_piece_at_a_clamp_lacks_nothing():
    """Its transverse reactions change sign over the thickness: their signed sum is a third of that of the coarse model (review of 2026-12-24)."""
    mesh = QuadraticMesh3D(block((0.4, 0.05, 0.02), (16, 2, 2)))
    load = {"x1": (1e7, 2e5, -1e6)}
    result = solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, x0="xyz"), traction=load, **STEEL)
    for length, cells in ((0.05, (8, 6, 4)), (0.1, (10, 8, 4))):
        piece = QuadraticMesh3D(block((length, 0.05, 0.02), cells))
        data = dict(mesh=piece, cut_faces="x1", global_mesh=mesh, global_result=result, **STEEL)
        assert not said(solve_submodel_elasticity_3d, prescribed_displacement=held(piece, x0="xyz"), **data)
        text = said(solve_submodel_elasticity_3d, **data)
        assert "there: on the global face 'x0'" in text and text.count("lacks a support of") == 3


def test_a_load_given_twice_and_a_cut_just_short_of_global_vertices(bar):
    piece = QuadraticMesh3D(block((0.1, 0.05, 0.02), (10, 6, 4), 0.1))
    data = dict(cut_faces=("x0", "x1"), global_mesh=bar[0], **STEEL)
    pressed = solve_elasticity_3d(bar[0], prescribed_displacement=held(bar[0], x0="xyz"), traction={"z1": (0.0, 0.0, -1e5)}, **STEEL)
    assert "has 2 times a load of" in said(solve_submodel_elasticity_3d, mesh=piece, global_result=pressed, traction={"z1": (0.0, 0.0, -2e5)}, **data)
    # The last layer of global vertices lies 4 % of a cell behind the cut, whose large reaction must not count as a load.
    result = solve_elasticity_3d(bar[0], prescribed_displacement=held(bar[0], x0="xyz"), body_force_density=GRAVITY, traction={"x1": (-4e7, 0.0, 0.0)}, **STEEL)
    short = QuadraticMesh3D(block((0.099, 0.05, 0.02), (10, 6, 4), 0.1))
    assert not said(solve_submodel_elasticity_3d, mesh=short, global_result=result, body_force_density=GRAVITY, **data)


def test_a_curved_loaded_face(plate):
    """The nodes of the finer rim lie outside the global mesh."""
    solid = dict(youngs_modulus=1.0, poisson_ratio=0.3)
    coarse = quarter(4.0, 5, 3)
    result = solve_elasticity_3d(coarse, prescribed_displacement=symmetric(coarse), traction={"rim": lambda x, n: 0.1 * n}, **solid)
    full = C.Wheel(4, np.linspace(2.0, 4.0, 7), 9, [0.0, 0.2]).sector
    inner = [face for face in full.tagged_faces["rest"].tolist() if np.all(np.hypot(*full.nodes[face, :2].T) < 2.01)]
    rest = [face for face in full.tagged_faces["rest"].tolist() if face not in inner]
    piece = QuadraticMesh3D(Mesh3D(full.nodes, full.tets, tagged_faces={**full.tagged_faces, "rest": np.array(rest), "cut": np.array(inner)}))
    data = dict(mesh=piece, cut_faces="cut", global_mesh=coarse, global_result=result, outside_distance_limit=0.2,
                prescribed_displacement=symmetric(piece), **solid)
    assert not said(solve_submodel_elasticity_3d, traction={"rim": lambda x, n: 0.1 * n}, **data)
    assert "'rim'" in said(solve_submodel_elasticity_3d, **data)


def test_the_summary_begins_with_what_was_checked(bar):
    def solve(length, start, load=GRAVITY):
        piece = QuadraticMesh3D(block((length, 0.05, 0.02), (5, 4, 2), start))
        return solve_submodel_elasticity_3d(piece, cut_faces=("x0", "x1"), global_mesh=bar[0], global_result=bar[1], body_force_density=load, **STEEL)
    with pytest.warns(SubmodelLoadWarning, match="NOT CHECKED, because it holds no vertex"):
        short = solve(0.03, 0.11)      # a little more than one global cell
    assert short.compared_vertices == 0 and short.summary().startswith("Loads and supports: NOT CHECKED")
    end, middle = solve(0.1, 0.3), solve(0.1, 0.1)
    assert end.compared_vertices > 0 and set(end.faces_not_compared) == {"x1", "y0", "y1"}
    assert end.summary().startswith("Loads and supports: checked against the global model at") and "'x1'" in end.summary()
    assert middle.faces_not_compared == ("y0", "y1") and not middle.load_differences      # one cell thick: all their vertices lie on z0 or z1
    with pytest.warns(SubmodelLoadWarning):
        wrong = solve(0.1, 0.1, None)
    assert wrong.load_differences and wrong.summary().startswith("Loads and supports: they DIFFER") and wrong.load_differences[0] in wrong.summary()


# ---- cases of the review of 2026-12-24 --------------------------------------------------------------------------------

def per_cell(mesh, field):
    linear = getattr(mesh, "linear_mesh", mesh)
    return field(linear.nodes[linear.tets].mean(axis=1))


@pytest.mark.parametrize("field", [lambda x: np.outer(7850 * 300.0 ** 2 * x[:, 0], [1, 0, 0]),
                                   lambda x: np.outer(np.where(x[:, 1] > 0.1, 77e3, 26e3), [0, 0, -100])], ids=["centrifugal", "two weights"])
@pytest.mark.parametrize("quadratic", [False, True])
def test_l6_a_body_force_that_varies(field, quadratic):
    mesh = block((1.0, 0.2, 0.2), (10, 4, 3))
    mesh = QuadraticMesh3D(mesh) if quadratic else mesh
    result = solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, x0="xyz"), body_force_density=per_cell(mesh, field), **STEEL)
    for start, length, cells in ((0.2, 0.3, (4, 5, 4)), (0.5, 0.5, (6, 5, 4))):
        piece = QuadraticMesh3D(block((length, 0.2, 0.2), cells, start))
        data = dict(mesh=piece, cut_faces=("x0", "x1") if start < 0.5 else "x0", global_mesh=mesh, global_result=result, **STEEL)
        assert not said(solve_submodel_elasticity_3d, body_force_density=per_cell(piece, field), **data)
        assert "lacks a load of" in said(solve_submodel_elasticity_3d, **data)


def test_l6_a_support_that_is_there_is_not_missing_whatever_its_force():
    """The reactions of a poor linear model across a clamp are far too large."""
    mesh = block((1.0, 0.2, 0.2), (6, 2, 2))
    result = solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, x0="xyz"), traction={"x1": (1e7, 2e5, -1e6)}, **STEEL)
    for cells in ((3, 3, 3), (6, 6, 6)):
        for length in (0.2, 0.4):
            piece = QuadraticMesh3D(block((length, 0.2, 0.2), cells))
            data = dict(mesh=piece, cut_faces="x1", global_mesh=mesh, global_result=result, **STEEL)
            assert not said(solve_submodel_elasticity_3d, prescribed_displacement=held(piece, x0="xyz"), **data)
            assert "lacks a support of" in said(solve_submodel_elasticity_3d, **data)


def test_a_support_that_only_an_edge_shows_is_named_as_not_compared():
    """Both used vertices of y0 belong to the loaded end too, whose force along y hides that the support is missing."""
    mesh = QuadraticMesh3D(block((1.0, 0.4, 0.4), (8, 2, 2)))
    result = solve_elasticity_3d(mesh, prescribed_displacement=held(mesh, x0="xyz", y0="y"), traction={"x1": (0.0, 1e6, 0.0)}, **STEEL)
    piece = QuadraticMesh3D(block((0.18, 0.4, 0.4), (3, 5, 5), 0.82))
    data = dict(mesh=piece, cut_faces="x0", global_mesh=mesh, global_result=result, traction={"x1": (0.0, 1e6, 0.0)}, **STEEL)
    assert not said(solve_submodel_elasticity_3d, **data)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        found = solve_submodel_elasticity_3d(**data)
    assert "y0" in found.faces_not_compared and "'y0'" in found.summary()


def test_l7_the_check_is_cheap(beam, monkeypatch):
    piece = QuadraticMesh3D(block((0.4, 0.4, 0.4), (8, 8, 8), 0.3))
    spent, check = [], submodel3d._Cut.warn_missing

    def timed(*args):
        begin = time.process_time()
        out = check(*args)
        spent.append(time.process_time() - begin)
        return out
    monkeypatch.setattr(submodel3d._Cut, "warn_missing", timed)
    begin = time.process_time()
    said(solve_submodel_elasticity_3d, mesh=piece, cut_faces=("x0", "x1"), **beam)
    total = time.process_time() - begin
    print(f"L7 {spent[0]:.3f} s of {total:.2f} s")
    assert spent[0] <= max(0.2, 0.1 * (total - spent[0]))


# ---- L4, L5: boxes, pieces, supports and loads at random -------------------------------------------------------------

def random_box(rng, bent):
    """(cells and sides of the global box, {name: load or support}, ends of the piece, its cells per global cell, whether each is quadratic)."""
    sides, cells = np.array([1.0, *rng.uniform(0.2, 1, 2)]), np.array([rng.integers(6, 13), *rng.integers(2, 6, 2)])
    quadratic, items = bool(rng.integers(2)), {}

    def direction():
        vector = rng.normal(size=3)
        return vector / np.linalg.norm(vector)
    if bent:
        across = np.array([0, *rng.normal(size=2)])
        items["end"] = ("traction", "x1", 1e6 * across / np.linalg.norm(across))
    pool = ["body", "y1", "z1", "roller"] + ([] if bent else ["end"])
    for name in rng.choice(pool, int(rng.integers(0, 3) if bent else rng.integers(1, 4)), replace=False):
        if name == "body":
            items[name] = ("body", None, 1e6 * rng.uniform(0.3, 3) * direction())
        elif name == "end":
            items[name] = ("traction", "x1", 1e6 * direction())
        elif name == "roller":
            items[name] = ("held", str(rng.choice(["y0", "y1", "z0", "z1"] if bent else ["y1", "z1"])), None)
        else:
            items[name] = ("traction", str(name), -1e6 * rng.uniform(0.3, 1) * np.eye(3)["xyz".index(name[0])])
    items.update({"clamp": ("clamped", "x0", None)} if bent else {f"held {face}": ("held", face, None) for face in ("x0", "y0", "z0")})
    rollers = [face for kind, face, _ in items.values() if kind == "held"]
    items = {name: item for name, item in items.items() if item[0] != "traction" or item[1] not in rollers}
    length = rng.uniform(1 / cells[0], 0.7)
    start = [rng.uniform(0, 1 - length), 0.0, 1 - length][int(rng.integers(3))]
    low, high = [start], [start + length]
    for side in sides[1:]:
        part = 1.0 if rng.random() < 0.5 else rng.uniform(0.5, 1)
        first = [0.0, 1 - part, rng.uniform(0, 1 - part)][int(rng.integers(3))]
        low.append(first * side)
        high.append((first + part) * side)
    return cells, sides, items, np.array(low), np.array(high), np.exp(rng.uniform(np.log(0.2), 0)), quadratic, bool(rng.integers(2))


def box_of(low, high, cells, quadratic):
    mesh = box_mesh(*(high - low), *(int(n) for n in cells))
    mesh = Mesh3D(mesh.nodes + low, mesh.tets, tagged_faces=mesh.tagged_faces)
    return QuadraticMesh3D(mesh) if quadratic else mesh


def conditions(mesh, items, faces):
    motion, traction, body = {}, {}, None
    for kind, face, value in items:
        if kind == "body":
            body = tuple(value)
        elif face in faces:
            if kind == "traction":
                traction[face] = tuple(value)
            else:
                motion.update(held(mesh, **{face: "xyz" if kind == "clamped" else face[0]}))
    return dict(prescribed_displacement=motion, traction=traction, body_force_density=body)


@pytest.mark.slow
def test_l4_l5_random_pieces():
    """Seeds and rule were fixed first. This draw is a third one, of smaller pieces; the page reports the registered draws."""
    rng, harmful, named, stated = np.random.default_rng(20261226), 0, 0, 0
    for i in range(24):
        cells, sides, items, low, high, ratio, quadratic, fine = random_box(rng, i % 2 == 0)
        mesh = box_of(np.zeros(3), sides, cells, quadratic)
        result = solve_elasticity_3d(mesh, **conditions(mesh, items.values(), mesh.tagged_faces), **STEEL)
        count = np.ceil((high - low) / (max(ratio, 0.4) * sides / cells) - 1e-9)
        piece = box_of(low, high, count, fine)
        outer = [f"{axis}{end}" for k, axis in enumerate("xyz") for end, there in ((0, low[k] < 1e-12), (1, high[k] > sides[k] - 1e-12)) if there]
        data = dict(cut_faces=tuple(face for face in piece.tagged_faces if face not in outer), global_mesh=mesh, global_result=result, **STEEL)

        def solve(left_out=None):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                found = solve_submodel_elasticity_3d(piece, **conditions(piece, [v for k, v in items.items() if k != left_out], outer), **data)
            return found, any(issubclass(w.category, SubmodelLoadWarning) and "NOT CHECKED" not in str(w.message) for w in caught)
        complete, warned = solve()
        assert not warned, i
        for name, (_, face, _) in items.items():
            if face is not None and face not in outer:
                continue
            found, warned = solve(name)
            error = np.linalg.norm(found.local.stress - complete.local.stress) / np.linalg.norm(complete.local.stress)
            if error >= 0.05:
                harmful += 1
                named += warned
                stated += not warned and (found.compared_vertices == 0 or face in found.faces_not_compared)
                if not warned and not found.compared_vertices:
                    assert "NOT CHECKED" in found.summary()
    print(f"left out with an error of 5 % or more: {harmful}, named {named}, else listed as not compared {stated}")
    assert harmful > 30 and named + stated == harmful and named > harmful / 2
