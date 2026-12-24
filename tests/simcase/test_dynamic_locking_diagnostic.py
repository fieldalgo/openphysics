# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-P1-LOCKING`` of the shipped dynamic documents: at element_order 1, not as shipped."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

from simcase import Document, run

from test_mechanics3d_slender_kinds import document as bar

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def solved(document):
    result = run(Document.from_dict(document), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]


@pytest.mark.parametrize("name", ["harmonic_plate", "vibroacoustic_plate_cavity", "transient_plate"])
def test_a_plate_with_too_few_linear_tetrahedra(name):
    document = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    linear = copy.deepcopy(document)
    [entry] = linear["physics"].values()
    assert entry["element_order"] == 2
    entry["element_order"] = 1
    stiff, [found] = solved(linear)
    # one warning: what the thickness of the plate shows joins what the solution shows, except for the vibro-acoustic kind
    assert found.path == (f"physics.{next(iter(linear['physics']))}.element_order" if name == "vibroacoustic_plate_cavity" else
                          "mesh.element_size")
    assert "too stiff" in found.message
    if name == "vibroacoustic_plate_cavity":                # 8 s at element_order 2
        return
    right, none = solved(document)
    assert not none
    first = slice(1) if name == "harmonic_plate" else slice(None)                   # 100 Hz, below the resonance
    size = lambda result: np.abs(result.arrays()["displacement"][first]).max()      # noqa: E731
    assert size(right) > 1.1*size(stiff)


def test_accept_acknowledges_it():
    document = json.loads((EXAMPLES / "harmonic_plate.json").read_text(encoding="utf-8"))
    [entry] = document["physics"].values()
    entry.update(element_order=1, accept={"W-P1-LOCKING": "a sketch"})
    _, found = solved(document)
    assert [(d.path.split(".")[-1], d.acknowledged) for d in found] == [("element_size", "a sketch")]


#: the kinds that look at the shape of the body before the solve and at the stress jumps of the solution after it
TWO_CHECKS = ["buckling3d", "harmonic3d", "transient3d", "response_spectrum3d", "random_vibration3d"]
MEASURED = "stress jumps between elements"


@pytest.mark.parametrize("kind", TWO_CHECKS)
def test_a_coarse_bar_is_told_once_with_what_both_checks_found(kind):
    for _ in range(2):                                            # a second document is told as the first
        _, [found] = solved(bar(kind))
        assert found.path == "mesh.element_size" and "1 mm thick along" in found.message and MEASURED in found.message
        assert found.message.count("Use a mesh.element_size of at most 0.1111 mm, or use element_order 2") == 1
        assert found.message.count("element_order") == 1 and "Mesh3D" not in found.message
        assert "A body that does not bend" not in found.message


@pytest.mark.parametrize("kind", TWO_CHECKS)
def test_either_check_alone_is_kept(kind, monkeypatch):
    import galerkin.slender_solid3d as shape
    from galerkin import _structural_eigen as eigen
    with monkeypatch.context() as only_solution:
        only_solution.setattr(shape, "slender_solids", lambda *args, **more: [])
        _, [found] = solved(bar(kind))
        assert found.path == "physics.s.element_order" and MEASURED in found.message and "Set element_order to 2" in found.message
    for name in ("warn_locking", "warn_response_locking", "warn_buckling_locking"):
        monkeypatch.setattr(eigen, name, lambda *args, **more: None)
    if kind == "buckling3d":
        monkeypatch.setattr("galerkin.buckling3d.warn_buckling_locking", lambda *args, **more: None, raising=False)
    _, [found] = solved(bar(kind))
    assert found.path == "mesh.element_size" and MEASURED not in found.message and "A body that does not bend" in found.message


def _document():
    return Document.from_dict(bar("harmonic3d"))


def _coarse():
    """A bar of 10 x 2 x 2 cubes, six tetrahedra each, held at its left end."""
    from galerkin import Mesh3D
    x = np.stack(np.meshgrid(np.arange(11), np.arange(3), np.arange(3), indexing="ij"), -1).reshape(-1, 3)*0.5e-3
    number = np.arange(99).reshape(11, 3, 3)
    tets = []
    for i, j, k in np.ndindex(10, 2, 2):
        for way in ((0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1), (2, 1, 0), (1, 0, 2)):
            corner, path = np.array([i, j, k]), []
            for axis in way:
                path.append(number[tuple(corner)])
                corner[axis] += 1
            path.append(number[tuple(corner)])
            tets.append(path if np.linalg.det(x[path[1:]] - x[path[0]]) > 0 else [path[1], path[0], *path[2:]])
    mesh = Mesh3D(x, np.array(tets))
    return mesh, {(int(n), c): 0.0 for n in np.flatnonzero(x[:, 0] == 0) for c in range(3)}


def test_a_failed_solve_keeps_the_warning_of_the_shape_and_other_warnings_pass():
    from simcase import mesh3d_locking
    from galerkin.structural_modes3d import LockingWarning
    import warnings
    mesh, fixed = _coarse()
    doc = _document()
    with pytest.raises(ValueError, match="singular"):
        with mesh3d_locking.with_solution(doc, mesh, fixed, "physics.s.element_order", "use element_order 2"):
            raise ValueError("singular")
    [found] = [d for d in doc.diagnostics if d.code == "W-P1-LOCKING"]
    assert found.path == "mesh.element_size"

    doc = _document()
    with pytest.warns(UserWarning) as given:
        with mesh3d_locking.with_solution(doc, mesh, fixed, "physics.s.element_order", "use element_order 2"):
            warnings.warn("another matter", UserWarning)
            warnings.warn("linear tetrahedra are too stiff for this nearly incompressible body: by an amount that cannot be told here, "
                          "and more cells help little. Use a QuadraticMesh3D (solve_prestressed_modes_3d without a load takes one)",
                          LockingWarning)
    assert [str(w.message)[:14] for w in given] == ["another matter", "linear tetrahe"]
    [found] = [d for d in doc.diagnostics if d.code == "W-P1-LOCKING"]
    # a finer mesh does not help there, so it is not advised
    assert "nearly incompressible" in found.message and "element_size of at most" not in found.message
    assert found.message.endswith("Use element_order 2")
