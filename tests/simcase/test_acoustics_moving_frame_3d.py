# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``"frame": "moving"``, ``frame_mounting`` and ``bonded_sheets`` in ``acoustics.pressure3d`` documents: gate B8, registered before the
code was written. Reference: Biot's displacement form of a layer (tests/_support/moving_frame_reference.py)."""
import copy
import json
import time
from pathlib import Path

import numpy as np
import pytest

from galerkin import QuadraticMesh3D, acoustics3d as engine
from galerkin.porous_acoustics import JohnsonChampouxAllard, MovingFrame
from moving_frame_reference import STIFF, layer
from simcase import Document, run
from simcase import _moving_frames, acoustics3d as kind, thermal3d
from simcase.diagnostics import DocumentError
from test_acoustics_perforated_plates import AIR, edited

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"
SOUND, MM = "physics.sound", 1e-3
FOAM, LINING, MOUNT, SHEET = "materials.foam", f"{SOUND}.porous_regions.foam", f"{SOUND}.frame_mounting", f"{SOUND}.bonded_sheets"
WALLS = {"z1": "bonded", "left": "sliding", "right": "sliding", "bottom": "sliding", "top": "sliding"}
FILM = {"film": {"between": ["gas", "foam"], "surface_mass_density": "0.5 kg/m^2"}}
MOVING = MovingFrame(absorber=JohnsonChampouxAllard(**STIFF.foam.with_(frame=None).arguments(AIR)), frame_mass_density=46.0, frame_youngs_modulus=214e3,
                     poisson_ratio=0.3, mechanical_loss_factor=0.115)


def tube(changes=None):
    """50 mm of the stiff foam behind 50 mm of air, 10 mm wide."""
    f = STIFF.foam
    tree = json.loads((EXAMPLES / "porous_impedance_tube.json").read_text(encoding="utf-8"))
    tree = edited(tree, {
        "geometry.components.tube.domain.zmax": 100, "geometry.components.tube.features.0.layers.0.thickness": 50,
        "geometry.components.tube.features.0.layers.1.name": "foam",
        "geometry.components.tube.features.0.layers.1.thickness": 50, "mesh.element_size": "5 mm",
        "materials.gas": tree["materials"]["air"], "materials.air": None, "geometry.components.tube.features.0.layers.0.material": "gas",
        FOAM: {"porosity": f.phi, "airflow_resistivity": f"{f.sigma!r} Pa s/m^2", "tortuosity": f.turn, "viscous_characteristic_length": f"{f.viscous!r} m",
               "thermal_characteristic_length": f"{f.thermal!r} m", "frame_mass_density": "46 kg/m^3", "frame_youngs_modulus": "214 kPa", "poisson_ratio": 0.3,
               "mechanical_loss_factor": 0.115},
        f"{LINING}.frame": "moving", f"{LINING}.gas": "gas", MOUNT: dict(WALLS), f"{SOUND}.frequency.values": [367.0]})
    return edited(tree, copy.deepcopy(changes or {}))


def solve(tree):
    return run(Document.from_dict(tree), verbose=False)


def coefficient(frequency, film=None):
    z, _u = layer(STIFF, 50 * MM, AIR.at(frequency=frequency), film=film)
    zc = AIR.rho * AIR.c
    return 1 - abs((z - zc) / (z + zc)) ** 2


@pytest.fixture(scope="module")
def bare():
    return solve(tube())


@pytest.fixture(scope="module")
def filmed():
    return solve(tube({SHEET: FILM}))


def test_the_absorption_of_a_layer_with_and_without_a_film(bare, filmed):
    for r, film in ((bare, None), (filmed, 0.5)):
        row = r.summary()["frequencies"][0]
        assert abs(row["sound_absorption_coefficient"]["value"] - coefficient(367.0, film)) <= 5e-3
        assert 0 < row["frame_dissipation"]["value"] < row["porous_dissipation"]["value"]
        assert r.doc.diagnostics.of_severity("warning") == []
        assert not [d for d in r.doc.diagnostics if d.code == "I-UNUSED-PROPERTY"]                  # the frame reads all of the foam
    assert abs(coefficient(367.0) - coefficient(367.0, 0.5)) > 0.1


def test_the_document_is_the_engine(bare):
    """The same numbers from the engine on the document's own mesh, taken at the vertices."""
    mesh = bare.mesh
    inside = np.asarray(mesh.regions) == list(mesh.region_names).index("foam")
    owned = {tuple(sorted(np.delete(t, k))) for t in np.asarray(mesh.tets)[inside].tolist() for k in range(4)}
    tags = {}
    for tag, faces in mesh.tagged_faces.items():
        on = np.array([tuple(sorted(f)) in owned for f in faces.tolist()])
        tags.update({name: faces[part] for name, part in ((tag, ~on), (f"{tag}:foam", on)) if part.any()})
    from galerkin import Mesh3D
    quad = QuadraticMesh3D(Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=tags))
    r = engine.solve_acoustic_pressure_3d(quad, frequency=367.0, mass_density=AIR.rho, speed_of_sound=AIR.c, porous_regions={"foam": MOVING},
                                          outward_normal_velocity={"z0": -1e-3}, bonded_walls=("z1:foam",),
                                          sliding_walls=tuple(f"{t}:foam" for t in ("left", "right", "bottom", "top")))
    n = mesh.num_nodes
    assert np.linalg.norm(bare.acoustic_pressure[0] - r.acoustic_pressure[:n]) <= 1e-12 * np.linalg.norm(r.acoustic_pressure[:n])
    a, b = bare.arrays()["frame_displacement"][0], r.frame_displacement[:n]
    assert np.array_equal(np.isnan(a), np.isnan(b)) and np.nanmax(np.abs(a - b)) <= 1e-12 * np.nanmax(np.abs(b))
    row = bare.summary()["frequencies"][0]
    for key in ("frame_dissipation", "porous_dissipation"):
        assert abs(row[key]["value"] / getattr(r, key) - 1) <= 1e-12
    assert row["porous_dissipation"]["unit"] == row["frame_dissipation"]["unit"] == "W"


def test_both_sides_of_a_film_are_saved(filmed):
    a, mesh = filmed.arrays(), filmed.mesh
    p, u = a["acoustic_pressure"][0], a["frame_displacement"][0]
    face = np.abs(a["node_coordinates"][:, 2] - 50 * MM) < 1e-9
    frame = face & ~np.isnan(u[:, 2].real)
    assert len(p) == mesh.num_nodes and frame.sum() == (face & ~frame).sum() > 0
    _z, (_ux, uz) = layer(STIFF, 50 * MM, AIR.at(frequency=367.0), film=0.5)
    assert abs(u[frame, 2].mean() / p[face & ~frame].mean() / uz - 1) <= 1e-2
    assert abs(p[frame].mean() - p[face & ~frame].mean()) > 0.1 * abs(p[face & ~frame].mean())


def test_what_the_result_says(bare, filmed, tmp_path):
    s = filmed.summary()
    assert s["frame_mounting"] == WALLS and s["bonded_sheets"]["film"] == {"between": ["gas", "foam"], "surface_mass_density": {"value": 0.5, "unit": "kg/m^2"}}
    assert "linear between" in s["saved_fields"] and s["porous_regions"]["foam"]["frame_youngs_modulus"]["value"] == 214e3
    assert s["field_components"]["frame_displacement"] == ["x", "y", "z"]
    assert "(frame " in "\n".join(filmed.log) and "moving frame in foam; walls z1 bonded" in "\n".join(filmed.log)
    out = filmed.save(tmp_path / "out")
    with np.load(Path(out) / "fields.npz") as saved:
        assert saved["frame_displacement"].shape == filmed.arrays()["frame_displacement"].shape
    plain = solve(tube({f"{LINING}.frame": "rigid", MOUNT: None}))
    assert "saved_fields" not in plain.summary() and "frame_displacement" not in plain.arrays() and "frame_dissipation" not in plain.summary()["frequencies"][0]


def test_a_wall_that_vibrates_with_the_foam_on_it():
    zc = AIR.rho * AIR.c
    r = solve(tube({f"{SOUND}.absorption": None, f"{SOUND}.outward_normal_velocity": {"z1": "1 mm/s"}, f"{SOUND}.specific_acoustic_impedance": {"z0": f"{zc!r} Pa s/m"}}))
    p = r.acoustic_pressure[0][np.abs(r.mesh.nodes[:, 2]) < 1e-9].mean()
    assert abs(abs(p / zc / 1e-3) ** 2 / layer(STIFF, 50 * MM, AIR.at(frequency=367.0), wall=True) - 1) <= 1e-2
    assert r.doc.diagnostics.of_severity("warning") == []


@pytest.mark.parametrize("changes,code,path,text", [
    ({MOUNT: None}, "E-KEY-MISSING", MOUNT, "'bottom', 'left', 'right', 'top', 'z1'"),
    ({f"{MOUNT}.left": None}, "E-KEY-MISSING", MOUNT, "'left'"),
    ({f"{MOUNT}.z0": "bonded"}, "E-CONTRACT", f"{MOUNT}.z0", "no moving frame touches"),
    ({f"{MOUNT}.nowhere": "bonded"}, "E-SELECTION-UNKNOWN", f"{MOUNT}.nowhere", "nowhere"),
    ({f"{MOUNT}.z1": "glued"}, "E-VALUE-FORM", f"{MOUNT}.z1", "glued"),
    ({f"{SOUND}.prescribed_acoustic_pressure": {"z1": "0 Pa"}}, "E-CONTRACT", f"{MOUNT}.z1", "where the frame is free"),
    ({f"{LINING}.frame": "rigid"}, "E-CONTRACT", MOUNT, "there is none"),
    ({f"{LINING}.frame": "rigid", MOUNT: None, SHEET: FILM}, "E-CONTRACT", SHEET, "there is none"),
    ({SHEET: {"film": {"surface_mass_density": "0.5 kg/m^2"}}}, "E-KEY-MISSING", f"{SHEET}.film.between", "between"),
    ({SHEET: {"film": {"between": ["gas", "gas"], "surface_mass_density": "0.5 kg/m^2"}}}, "E-CONTRACT", f"{SHEET}.film.between", "two different regions"),
    ({SHEET: {"film": {"between": ["gas", "room"], "surface_mass_density": "0.5 kg/m^2"}}}, "E-SELECTION-UNKNOWN", f"{SHEET}.film.between", "'room'"),
    ({SHEET: {"film": {"between": ["gas", "foam"], "surface_mass_density": "0 kg/m^2"}}}, "E-DOMAIN", f"{SHEET}.film.surface_mass_density", "must be > 0"),
    ({SHEET: FILM, f"{SOUND}.acoustic_screens": {"cloth": {"between": ["gas", "foam"], "specific_acoustic_impedance": "400 Pa s/m"}}}, "E-KEY-MISSING", None, "is glued to it and moves with it"),
    ({f"{SOUND}.acoustic_screens": {"cloth": {"between": ["gas", "foam"], "surface_mass_density": "0.1 kg/m^2"}}}, "E-CONTRACT",
     f"{SOUND}.acoustic_screens.cloth", "goes into bonded_sheets"),
    ({f"{FOAM}.poisson_ratio": 0.48}, "E-DOMAIN", f"{FOAM}.poisson_ratio", "0.45"),
    ({f"{FOAM}.frame_youngs_modulus": None}, "E-PROPERTY-MISSING", f"{FOAM}.frame_youngs_modulus", "needs frame_youngs_modulus"),
])
def test_documents_refused(changes, code, path, text):
    with pytest.raises(DocumentError, match=text) as caught:
        solve(tube(changes))
    assert caught.value.code == code and (path is None or caught.value.path == path)


def test_the_mean_pressure_of_a_face_is_that_of_the_quadratic(bare, monkeypatch):
    """p = x^2 + 2 x z on tetrahedra, whose vertices alone give another mean; and the absorption coefficient reads these means."""
    from types import SimpleNamespace
    mesh = bare.mesh
    quad = QuadraticMesh3D(mesh)
    x, _y, z = np.asarray(quad.nodes).T
    field = SimpleNamespace(acoustic_pressure=x ** 2 + 2 * x * z, frame_displacement=np.zeros((len(x), 3)))
    faces = np.asarray(mesh.tagged_faces["top"])
    means = _moving_frames.AtVertices(field, mesh, quad.tets).face_means(faces)
    # the seven-point rule is exact for it
    exact = (field.acoustic_pressure[quad.tagged_faces["top"]] @ np.repeat([0.0, 1 / 3], 3))
    points = np.einsum("qa,fad->fqd", engine._TRI5_POINTS, np.asarray(mesh.nodes)[faces])
    rule = (points[..., 0] ** 2 + 2 * points[..., 0] * points[..., 2]) @ engine._TRI5_WEIGHTS
    assert np.allclose(means, rule, rtol=1e-12) and np.allclose(means, exact, rtol=1e-12)
    assert np.abs(field.acoustic_pressure[faces].mean(axis=1) / rule - 1).max() > 1e-2
    real, taken = _moving_frames.AtVertices.face_means, lambda r: r.summary()["frequencies"][0]["sound_absorption_coefficient"]["value"]
    monkeypatch.setattr(_moving_frames.AtVertices, "face_means", lambda self, faces: 1.001 * real(self, faces))
    assert abs(taken(solve(tube())) - taken(bare)) > 1e-5


def test_modes_have_no_frame():
    tree = tube()
    tree["physics"] = {"sound": {"type": "acoustics.modes3d", "mode_count": 1, "frame_mounting": WALLS}}
    with pytest.raises(DocumentError, match="a moving frame belongs to acoustics.pressure3d"):
        Document.from_dict(tree).validate()


def test_the_limit_in_unknowns(monkeypatch):
    doc = Document.from_dict(tube())
    mesh = thermal3d.build_thermal3d_mesh(doc)
    mesh = mesh[0] if isinstance(mesh, tuple) else mesh
    quad = QuadraticMesh3D(mesh)
    count = quad.num_nodes + 3 * len(np.unique(quad.tets[np.asarray(mesh.regions) == list(mesh.region_names).index("foam")]))
    assert _moving_frames.unknowns3d(mesh, next(iter(doc.si["physics"].values()))) == count
    monkeypatch.setattr(engine, "MAX_MOVING_FRAME_UNKNOWNS", count)
    kind.check_acoustics3d(tube(), mesh)
    monkeypatch.setattr(engine, "MAX_MOVING_FRAME_UNKNOWNS", count - 1)
    with pytest.raises(DocumentError, match=f"{count:,} unknowns.*the limit is {count - 1:,}.*GB of memory.*a quarter") as caught:
        kind.check_acoustics3d(tube(), mesh)
    assert (caught.value.code, caught.value.path) == ("E-MESH-COUNT", "mesh.element_size")


def test_the_mesh_is_judged_by_the_frames_slowest_wave():
    r = solve(tube({f"{SOUND}.frequency.values": [1000.0]}))
    assert [(d.code, "slowest wave" in str(d.message)) for d in r.doc.diagnostics.of_severity("warning")] == [("W-POROUS-MESH", True)]


PLATE = {"plate": {"between": ["gas", "foam"], "hole_diameter": "0.5 mm", "plate_thickness": "0.5 mm", "open_area_ratio": 0.03, "hole_ends": "computed_sharp_edges",
                   "frame_contact": "gap"}}


@pytest.mark.parametrize("changes", [{}, {SHEET: FILM}, {f"{SOUND}.perforated_plates": PLATE}])
def test_the_studio_s_3d_page_runs_the_document_as_it_is(changes):
    """The page has no controls for the frame; its route solves the document and shows the pressure, and changes none of it."""
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient
    from simcase.studio import app, model3d_api
    tree, client = tube(changes), TestClient(app)
    whole = solve(tree)
    try:
        reply = client.post("/api/model3d/run", json={"doc": copy.deepcopy(tree)})
        assert reply.status_code == 200, reply.text
        at, start = f"/api/model3d/runs/{reply.json()['run']}", time.monotonic()
        while (status := client.get(at).json())["status"] == "running":
            assert time.monotonic() - start < 120, status
            time.sleep(0.05)
        assert status["status"] == "done", status["error"]
        result = model3d_api.runs.get(reply.json()["run"]).result
        for key, value in whole.arrays().items():
            got = result.arrays()[key]
            assert got.shape == value.shape and np.array_equal(np.isnan(got), np.isnan(value)), key
            assert np.nanmax(np.abs(got - value)) <= 1e-12 * np.nanmax(np.abs(value)), key
        assert result.doc.data == whole.doc.data
        surface, values = (client.get(f"{at}/{what}") for what in ("surface", "values"))
        assert surface.status_code == values.status_code == 200, surface.text + values.text
        largest = values.json()["frequencies"][0]["maximum_acoustic_pressure_amplitude"]["value"]
        assert abs(largest / whole.maximum_pressure_amplitude[0] - 1) <= 1e-12
        record = client.get(f"{at}/record", params={"maps": "kept"})
        assert record.status_code == 200 and record.json()["document"] == tree, record.text[:300]
        run_ = model3d_api.runs.get(reply.json()["run"])
        opened, kept = result.mesh, run_.kept
        assert np.array_equal(opened.nodes[opened.tets], kept.nodes[kept.tetrahedra])                 # the same tetrahedra in the same order
        assert (opened.num_nodes > len(kept.nodes)) == bool(changes)
    finally:
        model3d_api.runs.shutdown()
        model3d_api.jobs.shutdown()
        model3d_api.jobs.kept.clear()
        model3d_api.runs.runs.clear()
