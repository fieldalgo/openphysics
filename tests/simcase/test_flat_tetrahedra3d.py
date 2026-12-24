# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tetrahedra that meshloom leaves with all four nodes in one plane do not reach a solver of a document."""
import numpy as np
import pytest

from simcase import Document, geometry_engine3d, run, thermal3d

pytest.importorskip("meshloom")


def block(size, *cylinders):
    """A box of 100 um with cylinders (centre on the diagonal, radius) along z, between 300 and 301 K."""
    return {"openphysics": "0.3", "name": "block", "geometry": {"version": 1, "components": {"block": {
        "dimension": "3d", "length_unit": "um", "domain": {f"{a}{e}": v for a in "xyz" for e, v in (("min", 0), ("max", 100))},
        "background": {"material": "matrix"},
        "features": [{"name": f"rod{k}", "type": "cylinder", "cx": x, "cy": x, "zmin": 0, "zmax": 100, "r": r, "material": "rod"}
                     for k, (x, r) in enumerate(cylinders)]}}},
        "materials": {"matrix": {"thermal_conductivity": "1 W/(m K)"}, "rod": {"thermal_conductivity": "1 W/(m K)"}},
        "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"x0": "300 K", "x1": "301 K"}}},
        "mesh": {"element_size": f"{size} um"}}


CLOSE = block(14.98, (29.590698, 27.477272), (69.387623, 27.477272))


def shape(nodes, cells):
    x = np.asarray(nodes)[np.asarray(cells)]
    volume = np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))/6
    longest = np.max([np.linalg.norm(x[:, i] - x[:, j], axis=1) for i in range(4) for j in range(i)], axis=0)
    return volume, volume/longest**3


def test_two_close_cylinders(monkeypatch):
    answers, own = [], geometry_engine3d.without_flat
    monkeypatch.setattr(geometry_engine3d, "without_flat", lambda comp, raw, h: answers.append((raw, own(comp, raw, h))) or answers[-1][1])
    mesh, _route, _built = thermal3d.build(Document.from_dict(CLOSE))
    [(raw, cleaned)] = answers
    if shape(raw["nodes"], raw["tetrahedra"])[1].min() > 1e-12:
        pytest.skip("this kernel's mesh has no flat tetrahedron here")
    volume, ratio = shape(mesh.nodes, mesh.tets)
    assert ratio.min() > 1e-6 and volume.sum() == pytest.approx(1e-12, rel=1e-12)
    assert np.array_equal(cleaned["nodes"][:len(raw["nodes"])], raw["nodes"]) and cleaned["facet_faces"] is raw["facet_faces"]
    # a field that linear elements hold exactly
    result = run(Document.from_dict(CLOSE), verbose=False)
    assert result.temperature == pytest.approx(300 + np.asarray(result.mesh.nodes)[:, 0]/1e-4, abs=1e-9)


def test_a_mesh_without_them_is_the_same_object():
    doc, seen, own = Document.from_dict(block(30, (50, 20))), [], geometry_engine3d.without_flat
    try:
        geometry_engine3d.without_flat = lambda comp, raw, h: seen.append((raw, own(comp, raw, h))) or seen[-1][1]
        thermal3d.build(doc)
    finally:
        geometry_engine3d.without_flat = own
    assert all(a is b for a, b in seen) and seen


def test_one_that_cannot_go_is_refused_by_name(monkeypatch):
    from simcase.studio import cad_flat
    monkeypatch.setattr(cad_flat, "remove", lambda *args: None)
    flat = {"nodes": np.array([[0., 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]]), "tetrahedra": np.array([[0, 1, 2, 3]]), "regions": [0], "facet_faces": []}
    with pytest.raises(geometry_engine3d.Mesh3DError, match="tetrahedra without volume.*Another mesh.element_size, such as 0.08 m"):
        geometry_engine3d.without_flat(type("C", (), {"name": "c"}), flat, {"a": .1, "b": .2})
