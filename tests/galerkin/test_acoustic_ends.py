# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""AcousticEndWarning of galerkin.acoustics3d.solve_acoustic_pressure_3d: an end of impedance rho c above the cut-on of its duct, or in a near field,
against the closed form of one mode and against both waves fitted to the field. The thresholds were fixed before the code (W1 to W5)."""
import warnings

import numpy as np
import pytest

from galerkin import _duct_sections
from galerkin.acoustics3d import AcousticEndWarning, solve_acoustic_pressure_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.porous_acoustics import DelanyBazleyMiki
from galerkin.quadratic_mesh3d import QuadraticMesh3D

RHO, C = 1.2, 343.0
WIDE, HIGH, LONG = 0.10, 0.07, 0.30
CUT_ON = C / 2 / WIDE


def tagged(nodes, tets, **where):
    """The mesh with its outer faces wound outwards; ``where``: {tag: a function of the faces' centres}, the rest is "wall"."""
    faces = tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3)
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    faces, opposite = faces[first[count == 1]], tets.ravel()[first[count == 1]]
    a, b, c = np.moveaxis(nodes[faces], 1, 0)
    inward = np.sum(np.cross(b - a, c - a) * (a - nodes[opposite]), axis=1) < 0
    faces[inward] = faces[inward][:, ::-1]
    centre, left, tags = nodes[faces].mean(axis=1), np.ones(len(faces), dtype=bool), {}
    for tag, inside in where.items():
        mine = inside(centre)
        tags[tag], left = faces[mine], left & ~mine
    return Mesh3D(nodes, tets, tagged_faces={**tags, "wall": faces[left]})


def duct(order=2, cell=0.0125, length=LONG):
    """The inlet in two halves, "low" and "high", so that they can move against each other."""
    n = [int(round(s / cell)) for s in (length, WIDE)] + [6]
    box = box_mesh(length, WIDE, HIGH, *n)
    mesh = tagged(box.nodes, box.tets, low=lambda c: (c[:, 0] < 1e-9) & (c[:, 1] < WIDE / 2), high=lambda c: (c[:, 0] < 1e-9) & (c[:, 1] > WIDE / 2),
                  end=lambda c: c[:, 0] > length - 1e-9)
    return QuadraticMesh3D(mesh) if order == 2 else mesh


def solve(mesh, f, low, high, end=RHO * C, **more):
    """(the result, its AcousticEndWarnings)"""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        r = solve_acoustic_pressure_3d(mesh, frequency=f, mass_density=RHO, speed_of_sound=C, outward_normal_velocity={"low": low, "high": high},
                                       specific_acoustic_impedance={"end": end}, **more)
    return r, [w for w in caught if issubclass(w.category, AcousticEndWarning)]


def both_waves(mesh, p, f, across):
    """|returning| / |travelling| of cos(across pi y / WIDE) between a third of the duct and its end, by least squares on the nodes."""
    x, y, _z = np.asarray(mesh.nodes).T
    along = np.sqrt((2 * np.pi * f / C) ** 2 - (across * np.pi / WIDE) ** 2)
    here = x > LONG / 3
    shapes = np.stack([np.cos(n * np.pi * y[here] / WIDE) * np.exp(sign * 1j * np.sqrt(complex((2 * np.pi * f / C) ** 2 - (n * np.pi / WIDE) ** 2)) * x[here])
                       for n in (0, 1) for sign in (1, -1)], axis=1)
    found = np.abs(np.linalg.lstsq(shapes, p[here], rcond=None)[0])
    assert along > 0
    return found[2 * across + 1] / found[2 * across]


@pytest.mark.parametrize("ratio, known", [(1.05, 0.5327), (1.2, 0.2880), (1.5, 0.1459)])
def test_w1_w2_the_first_cross_mode(ratio, known):
    mesh, f = duct(), ratio * CUT_ON
    r, [note] = solve(mesh, f, -0.01, 0.01)
    assert note.message.error == pytest.approx(known, rel=5e-2)
    assert note.message.error == pytest.approx(both_waves(mesh, r.acoustic_pressure, f, 1), rel=5e-2)
    assert "the end 'end', with the impedance rho c, sends back about" in str(note.message) and f"from {CUT_ON:.4g} Hz on" in str(note.message)
    assert note.filename == __file__


def test_w3_a_plane_wave_is_silent():
    mesh = duct()
    for ratio in (0.3, 1.05, 1.2, 1.5):
        assert not solve(mesh, ratio * CUT_ON, -0.01, -0.01)[1]


def test_w4_one_percent_of_a_mode_near_its_cut_on():
    """A share of 1 % of the squared pressure on the end, 1.02 times above the cut-on, is 20 % of returning wave."""
    mesh, f = duct(), 1.02 * CUT_ON
    plane, cross = (solve(mesh, f, *v)[0].acoustic_pressure for v in ((-0.01, -0.01), (-0.01, 0.01)))
    faces = np.asarray(mesh.tagged_faces["end"])
    used, local = np.unique(faces, return_inverse=True)
    mass = _duct_sections.section_matrices(np.asarray(mesh.nodes)[used], local.reshape(faces.shape))[1]
    size = [float((p[used].conj() @ (mass @ p[used])).real) for p in (plane, cross)]
    part = np.sqrt(0.01 / 0.99 * size[0] / size[1])
    _, [note] = solve(mesh, f, -0.01 * (1 + part), -0.01 * (1 - part))
    assert note.message.error == pytest.approx(0.1958, rel=5e-2)


def test_too_many_shapes_give_a_lower_bound(monkeypatch):
    mesh, f = duct(), 1.05 * CUT_ON
    for low, exact in ((0.01, True), (0.0, False)):
        monkeypatch.setattr(_duct_sections, "MOST_MODES", 150)
        value = solve(mesh, f, low, -0.01)[1][0].message.error
        monkeypatch.setattr(_duct_sections, "MOST_MODES", 1)
        [note] = solve(mesh, f, low, -0.01)[1]
        assert "sends back at least" in str(note.message) and "That is a lower bound, not the error" in str(note.message)
        assert note.message.error == pytest.approx(value, rel=1e-3) if exact else note.message.error < value


def test_the_modes_of_a_large_section_by_the_sparse_solver(monkeypatch):
    mesh = duct(cell=0.02, length=0.02)
    faces = np.asarray(mesh.tagged_faces["end"])
    used, local = np.unique(faces, return_inverse=True)
    matrices = _duct_sections.section_matrices(np.asarray(mesh.nodes)[used], local.reshape(faces.shape))
    dense = _duct_sections.travelling_modes(*matrices, 100.0, 9)[0]
    monkeypatch.setattr(_duct_sections, "_DENSE", 10)
    for expected in (1, 9):
        found = _duct_sections.travelling_modes(*matrices, 100.0, expected)[0]
        np.testing.assert_allclose(found, dense, atol=1e-7 * dense.max())
    exact = np.sort([(m / WIDE) ** 2 + (n / HIGH) ** 2 for m in range(4) for n in range(4)]) * np.pi ** 2
    np.testing.assert_allclose(dense, exact[exact < 1e4], rtol=2e-2, atol=1e-6 * exact[-1])


def test_which_ends_are_judged():
    """Another impedance, a bent face and an end in an absorber are not; linear elements are."""
    f = 1.05 * CUT_ON
    mesh = duct()
    assert solve(mesh, f, -0.01, 0.01, end=RHO * C * 1.04)[1] and not solve(mesh, f, -0.01, 0.01, end=RHO * C * 1.06)[1]
    assert not solve(mesh, f, -0.01, 0.01, end=RHO * C * (1 + 0.06j))[1]
    assert solve(duct(order=1), f, -0.01, 0.01)[1][0].message.error == pytest.approx(0.53, rel=0.1)
    linear = mesh.linear_mesh
    bent = linear.nodes + np.outer(np.sin(np.pi * linear.nodes[:, 1] / WIDE) * (linear.nodes[:, 0] / LONG) ** 8, (0.005, 0, 0))
    bowed = linear.nodes + (bent - linear.nodes) * 0.08                       # by 0.4 mm of 100: flat for the sound
    assert solve(QuadraticMesh3D(Mesh3D(bowed, linear.tets.copy(), tagged_faces=dict(linear.tagged_faces))), f, -0.01, 0.01)[1][0].message.error == pytest.approx(0.53, rel=0.05)
    assert not solve(QuadraticMesh3D(Mesh3D(bent, linear.tets.copy(), tagged_faces=dict(linear.tagged_faces))), f, -0.01, 0.01)[1]
    foam = Mesh3D(linear.nodes, linear.tets.copy(), tagged_faces=dict(linear.tagged_faces), region_names=["gas", "foam"],
                  regions=(linear.nodes[linear.tets].mean(axis=1)[:, 0] > 0.25).astype(int))
    assert not solve(QuadraticMesh3D(foam), f, -0.01, 0.01, porous_regions={"foam": DelanyBazleyMiki(airflow_resistivity=5000.0)})[1]


def test_an_open_box_named_in_one_piece_or_side_by_side():
    """The reviewer's box: five sides of impedance rho c and a floor that moves. One name for all five says the same as five names."""
    box = box_mesh(0.4, 0.4, 0.2, 8, 8, 4)
    sides = {"x0": (0, 0.0), "x1": (0, 0.4), "y0": (1, 0.0), "y1": (1, 0.4), "z1": (2, 0.2)}
    on = {tag: (lambda c, axis=axis, at=at: np.abs(c[:, axis] - at) < 1e-9) for tag, (axis, at) in sides.items()}
    floor = {"low": lambda c: c[:, 2] < 1e-9}
    apart = QuadraticMesh3D(tagged(box.nodes, box.tets.copy(), **floor, **on))
    whole = QuadraticMesh3D(tagged(box.nodes, box.tets.copy(), **floor, open=lambda c: np.any([f(c) for f in on.values()], axis=0)))
    notes = []
    for mesh, names in ((apart, list(on)), (whole, ["open"])):
        with pytest.warns(AcousticEndWarning) as caught:
            solve_acoustic_pressure_3d(mesh, frequency=800.0, mass_density=RHO, speed_of_sound=C, outward_normal_velocity={"low": 1e-3},
                                       specific_acoustic_impedance=dict.fromkeys(names, RHO * C))
        [note] = [w.message for w in caught if issubclass(w.category, AcousticEndWarning)]
        notes.append(note)
    assert notes[0].error == pytest.approx(notes[1].error, rel=1e-6) and notes[0].error > 0.05 and "PMLBox" in str(notes[0])
    assert "The same holds for" in str(notes[0]) and "The same holds for" not in str(notes[1])


@pytest.mark.parametrize("behind, warned", [(0.005, True), (0.2, False)])
def test_w5_an_end_close_behind_a_step(behind, warned):
    """A quarter of a square pipe of 40 mm that widens to 120 mm, below the first shape that travels there (2858 Hz)."""
    x = np.concatenate([np.linspace(0, 0.06, 7), 0.06 + np.linspace(0, behind, 2 if warned else 21)[1:]])
    box = box_mesh(1.0, 0.06, 0.06, len(x) - 1, 6, 6)
    at = box.nodes.copy()
    at[:, 0] = x[np.rint(at[:, 0] * (len(x) - 1)).astype(int)]
    middle = at[box.tets].mean(axis=1)
    keep = (middle[:, 0] > 0.06) | (middle[:, 1:].max(axis=1) < 0.02)
    used, tets = np.unique(box.tets[keep], return_inverse=True)
    mesh = QuadraticMesh3D(tagged(at[used], tets.reshape(-1, 4), low=lambda c: (c[:, 0] < 1e-9) & (c[:, 1] < 0.01), high=lambda c: (c[:, 0] < 1e-9) & (c[:, 1] > 0.01),
                                  end=lambda c: c[:, 0] > x[-1] - 1e-9))
    notes = solve(mesh, 1000.0, -0.01, -0.01)[1]
    assert len(notes) == warned and all("a near field reaches it" in str(n.message) for n in notes)
