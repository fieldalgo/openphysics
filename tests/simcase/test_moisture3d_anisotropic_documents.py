# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Moisture documents whose diffusion coefficient is given along three material axes.

Registered before the implementation (2026-12-23): F7, a document equals galerkin called directly on its mesh, bit for
bit, in both types, with turned regions, regions on the global axes and scalar ones; F8, the refusals before any solve."""
import copy

import numpy as np
import pytest

import galerkin.moisture3d
from galerkin.anisotropic_material import principal_tensor
from simcase import Document, DocumentError, moisture3d, run
from test_moisture3d_documents import AXES_30, DIFFUSION, STRESS, package, refusal, solve

LAMINATE = ["8e-12 m^2/s", "4e-12 m^2/s", "0.5e-12 m^2/s"]
VALUES = (8e-12, 4e-12, 0.5e-12)
TURN = np.array([[np.cos(np.pi / 6), -np.sin(np.pi / 6), 0], [np.sin(np.pi / 6), np.cos(np.pi / 6), 0], [0, 0, 1]])


def laminate(kind=STRESS, axes=True, mould=False):
    """The package on a board of directional diffusion; the board turned by 30 degrees, or on the global axes."""
    data = copy.deepcopy(package(kind))
    data["materials"]["board"]["diffusion_coefficient"] = list(LAMINATE)
    if mould:
        data["materials"]["emc"]["diffusion_coefficient"] = ["1e-12 m^2/s", "2e-12 m^2/s", "3e-12 m^2/s"]
    data["physics"]["s"].pop("material_axes", None)
    if axes:
        data["physics"]["s"]["material_axes"] = {"board": AXES_30}
    return data


@pytest.mark.parametrize("kind", [DIFFUSION, STRESS])
@pytest.mark.parametrize("axes", [True, False])
def test_f7_documents_equal_the_direct_solves(kind, axes):
    result = solve(laminate(kind, axes, mould=True))
    mesh = result.mesh
    turn = moisture3d.anisotropic3d.axes_matrix(AXES_30, "") if axes else np.eye(3)
    np.testing.assert_allclose(turn, TURN if axes else np.eye(3), rtol=0, atol=1e-12)
    top, die = np.unique(mesh.tagged_faces["z1"]).tolist(), "die"
    history = galerkin.moisture3d.solve_transient_moisture_3d(
        mesh, diffusion_coefficient={"board": principal_tensor(principal_values=VALUES, orientation=turn),
                                     "mould": principal_tensor(principal_values=(1e-12, 2e-12, 3e-12), orientation=np.eye(3))},
        saturated_moisture_concentration={"board": 10.0, "mould": 4.0}, impermeable_regions=[die],
        time=np.linspace(0, 5e4, 11), initial_relative_humidity=0.1, prescribed_relative_humidity=dict.fromkeys(top, 0.85))
    np.testing.assert_array_equal(result.relative_humidity, history.relative_humidity[[0, 4, 10]])
    np.testing.assert_array_equal(result.moisture_mass, history.moisture_mass[[0, 4, 10]])
    scalar = solve(package(kind))
    assert np.abs(result.relative_humidity - scalar.relative_humidity).max() > 1e-3        # the directions are read


def test_the_summary_names_the_axes_and_the_reader_the_defaults():
    data = laminate(DIFFUSION, mould=True)
    doc = Document.from_dict(copy.deepcopy(data))
    notes = [d for d in doc.diagnostics if d.code == "I-DEFAULT-AXES"]
    assert len(notes) == 1 and "mould" in notes[0].message and "board" not in notes[0].message
    assert "along the material axes" in doc.summary() and "axis_1" in doc.summary()
    summary = run(doc, verbose=False).summary()
    assert set(summary["material_axes"]) == {"board", "mould"} and "von_mises_note" not in summary
    np.testing.assert_allclose(summary["material_axes"]["board"]["axis_1"]["values"], TURN[:, 0], atol=1e-12)
    assert summary["materials"]["board"]["diffusion_coefficient"] == {"unit": "m^2/s", "values": list(VALUES)}
    assert "material_axes" not in solve(package(DIFFUSION)).summary()
    summary = solve(laminate(mould=True)).summary()              # the orthotropic board, and the mould of three values
    assert set(summary["material_axes"]) == {"board", "mould"} and "orthotropic" in summary["von_mises_note"]


def test_a_study_without_maximum_step_is_advised_by_the_fastest_direction():
    def advised(value):
        data = laminate(DIFFUSION, axes=False)
        data["materials"]["board"]["diffusion_coefficient"] = value
        del data["study"]["time"]["maximum_step"]
        return next(d.message for d in Document.from_dict(data).diagnostics if d.code == "W-STEP-UNBOUNDED")
    assert advised(list(LAMINATE)) == advised("8e-12 m^2/s")


def edited(kind=STRESS, axes=None, board=None, emc=None):
    data = laminate(kind)
    if axes is not None:
        data["physics"]["s"]["material_axes"] = axes
    for name, value in (("board", board), ("emc", emc)):
        if value is not None:
            data["materials"][name]["diffusion_coefficient"] = value
    return data


@pytest.fixture
def no_solve(monkeypatch):
    def fail(*_args, **_kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.moisture3d, "solve_transient_moisture_3d", fail)


BOARD = "materials.board.diffusion_coefficient"
REFUSED = {
    "two values": (edited(board=LAMINATE[:2]), "E-CONTRACT", BOARD, "three along the material axes"),
    "one value in a list": (edited(board=LAMINATE[:1]), "E-CONTRACT", BOARD, "three along the material axes"),
    "four values": (edited(board=[*LAMINATE, "1e-12 m^2/s"]), "E-VALUE-FORM", BOARD, ""),
    "a zero": (edited(board=[*LAMINATE[:2], "0 m^2/s"]), "E-DOMAIN", f"{BOARD}[2]", ""),
    "a negative value": (edited(board=["-1e-12 m^2/s", *LAMINATE[1:]]), "E-DOMAIN", f"{BOARD}[0]", ""),
    "a value without a unit": (edited(board=[8e-12, *LAMINATE[1:]]), "E-UNIT-MISSING", f"{BOARD}[0]", ""),
    "axes of a scalar region": (edited(DIFFUSION, axes={"mould": AXES_30}), "E-CONTRACT", "physics.s.material_axes.mould",
                                "a diffusion_coefficient of three values"),
    "axes of a scalar region, stress": (edited(axes={"mould": AXES_30}), "E-CONTRACT", "physics.s.material_axes.mould",
                                        "and orthotropic materials"),
    "axes of no region": (edited(DIFFUSION, axes={"lid": AXES_30}), "E-SELECTION-UNKNOWN", "physics.s.material_axes.lid", ""),
    "oblique axes": (edited(DIFFUSION, axes={"board": {"axis_1": [1, 0, 0], "axis_2": [1, 1, 0]}}), "E-CONTRACT",
                     "physics.s.material_axes.board.axis_2", "perpendicular"),
}


@pytest.mark.parametrize("name", REFUSED)
def test_f8_refusals(name, no_solve):
    data, code, path, words = REFUSED[name]
    got = refusal(data)
    assert got[:2] == (code, path), got
    assert words in got[2], got


def test_an_orthotropic_record_is_still_not_read_by_the_diffusion_type():
    data = laminate(DIFFUSION)
    data["materials"]["emc"]["orthotropic"] = package()["materials"]["board"]["orthotropic"]
    with pytest.raises(DocumentError, match="orthotropic"):
        Document.from_dict(data)
