# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.vibroacoustic_exterior3d``: a solid component that vibrates in an unbounded fluid, and its sound.

Registered before the code (2026-12-23). The engine's physics has its own checks; these are on the way from the document
to the engine and back:

- R1: a run against the engine called with arguments written here, for both element orders, also on the read-back mesh;
- R2: twice the load; the same body in m and in mm; R3: a fluid of density 1e-9 kg/m^3 against ``mechanics.harmonic3d``;
- R4: the power balance; R5: every warning of the engine is a diagnostic, in its words, also under ``--strict``;
- R6: a rubber block names its shear wavelength; R7: the example has no warning and a finer mesh confirms it;
- R8: refusals, before any solve; R9: observation points and the saved files.
"""
import copy
import csv
import json
from pathlib import Path
import warnings

import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin import vibroacoustics3d_exterior as engine
from galerkin.acoustics3d_boundary import PlaneWave
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_vibroacoustic_exterior3d, mesh3d_from_arrays,
                     mesh3d_to_arrays, run, solve_vibroacoustic_exterior3d)
from simcase import cli, vibroacoustic_exterior3d as module

KIND = "mechanics.vibroacoustic_exterior3d"
EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "vibrating_block_in_water.json"
ARRAYS = ("frequency", "displacement", "acoustic_pressure", "input_power", "dissipated_power", "radiated_power",
          "relative_residual", "iteration_count")


def example(**changes):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["physics"]["response"].update(changes)
    return data


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def codes(result):
    return [d.code for d in result.doc.diagnostics if d.severity == "warning"]


@pytest.fixture(scope="module")
def shipped():
    return solved(example())


@pytest.fixture
def no_estimate(monkeypatch):
    """Without the estimate of the mesh's error, which changes no result and takes longer than the solve."""
    monkeypatch.setattr(engine, "CHECKED_FREQUENCIES", 0)
    monkeypatch.setattr(engine, "_warn_mesh", lambda *_args: None)


@pytest.mark.usefixtures("no_estimate")
@pytest.mark.parametrize("order", [1, 2])
def test_run_is_the_direct_engine_call(order):
    """R1 with every key the document can carry; R9: the pressure at the points, and the saved file."""
    data = example(element_order=order, supports={"z1": "roller"}, prescribed_displacement={"left": {"x": "0 mm"}},
                   traction={"right": ["1 kPa", "0 Pa", "20 Pa"]}, body_force_density=["0 N/m^3", "3 N/m^3", "0 N/m^3"],
                   stiffness_proportional_damping_coefficient="1e-5 s", mass_proportional_damping_coefficient="2 1/s",
                   incident_plane_wave={"direction": [0, 0, -2], "acoustic_pressure": "5 Pa"})
    result = solved(data)
    mesh = result.mesh
    space = mesh if order == 1 else QuadraticMesh3D(mesh)
    faces = {tag: np.asarray(f) for tag, f in mesh.tagged_faces.items()}
    held = {tag: np.unique(f if order == 1 else space.lift_faces(f)) for tag, f in faces.items()}
    fixed = {**{(int(n), 2): 0.0 for n in held["z1"]}, **{(int(n), 0): 0.0 for n in held["left"]}}
    direct = engine.solve_vibroacoustic_exterior_3d(
        space, frequency=np.array([50.0, 100.0]), mass_density={"polymer": 1200.0}, youngs_modulus={"polymer": 3e9},
        poisson_ratio={"polymer": 0.35}, fluid_mass_density=1000.0, speed_of_sound=1500.0,
        prescribed_displacement=dict(sorted(fixed.items())), body_force_density=[0.0, 3.0, 0.0],
        traction={"right": [1000.0, 0.0, 20.0], "z0": [0.0, 0.0, 100.0]}, mass_proportional_damping_coefficient=2.0,
        stiffness_proportional_damping_coefficient=1e-5,
        incident=PlaneWave(direction=(0.0, 0.0, -2.0), acoustic_pressure=5.0))
    again = solve_vibroacoustic_exterior3d(Document.from_dict(data), mesh3d_from_arrays(mesh3d_to_arrays(mesh, Document.from_dict(data)), Document.from_dict(data)),
                                           verbose=False)
    point = np.array([part.acoustic_pressure_at([[0.5, 0.4, 3.0]]) for part in direct.exterior])
    for got in (result, again):
        arrays = got.arrays()
        for name in ARRAYS:
            expected = np.asarray(getattr(direct, name))
            assert arrays[name].dtype == expected.dtype and np.array_equal(arrays[name], expected), name
        assert np.array_equal(arrays["observation_point_pressure"], point)
        assert np.array_equal(arrays["node_coordinates"][arrays["wet_node_ids"]], direct.surface.nodes)


def test_saved_files_hold_the_arrays(shipped, tmp_path):
    out = Path(shipped.save(tmp_path / "out"))
    arrays = shipped.arrays()
    with np.load(out / "fields.npz") as saved:
        assert set(arrays) < set(saved.files)
        assert all(np.array_equal(saved[name], a) for name, a in arrays.items())
        assert str(saved["field_layout"]) == "vibroacoustic-exterior3d-p2-node-tet-regions-v1"
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    row = summary["frequencies"][1]
    assert row["radiated_power"] == {"value": shipped.radiated_power[1], "unit": "W"}
    assert row["sound_power_level"]["value"] == pytest.approx(10 * np.log10(shipped.radiated_power[1] / 1e-12), abs=1e-9)
    assert row["observation_points"]["above"]["re"] == shipped.observation_point_pressure[1, 0].real


CORNER = {"corner": ["0 m", "0 m", "0 m"], "top": ["1 m", "0.8 m", "0.3 m"]}


@pytest.mark.usefixtures("no_estimate")
def test_response_points_read_the_motion_of_the_solid(shipped, tmp_path):
    """The named corners, against the saved displacement; naming them changes no array and adds one file."""
    named = solved(example(response_points=CORNER))
    a, b = shipped.arrays(), named.arrays()
    assert set(a) == set(b) and all(np.array_equal(a[key], b[key]) for key in a)
    assert shipped.extra_files == () and "response_points" not in shipped.summary()
    assert named.extra_files == ("response_points.csv",) and "response points corner, top" in "\n".join(named.log)
    out = Path(named.save(tmp_path / "out"))
    with open(out / "response_points.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))["response_points"]
    assert [(r["point"], float(r["frequency_Hz"])) for r in rows] == [(p, f) for p in CORNER for f in (50.0, 100.0)]
    for k, (point, at) in enumerate(CORNER.items()):
        entry = summary[point]
        assert b["node_coordinates"][entry["node"]] == pytest.approx([float(v.split()[0]) for v in at], abs=1e-9)
        u = b["displacement"][:, entry["node"]]
        assert np.array_equal(np.array([np.array(v["re"]) + 1j * np.array(v["im"]) for v in entry["displacement"]]), u)
        for r, value, size in zip(rows[2 * k:2 * k + 2], u, entry["displacement_amplitude"]["values"]):
            assert float(r["displacement_amplitude_m"]) == size == np.sqrt((np.abs(value) ** 2).sum()) > 0
            assert float(r["displacement_z_amplitude_m"]) == abs(value[2])
            assert float(r["displacement_z_phase_deg"]) == pytest.approx(np.degrees(np.angle(value[2])), abs=1e-9)


def test_a_response_point_in_the_fluid_is_sent_to_the_observation_points():
    with pytest.raises(DocumentError, match="no mesh node is at this point.*in the fluid, use observation_points"):
        solved(example(response_points={"above": ["0.5 m", "0.4 m", "3 m"]}))


@pytest.mark.usefixtures("no_estimate")
def test_load_scale_and_length_unit(shipped):
    """R2: 1e-10 for twice the load, 1e-9 for the body in m."""
    double = solved(example(gauge_pressure={"z0": "200 Pa"}))
    assert np.abs(double.displacement - 2 * shipped.displacement).max() <= 1e-10 * np.abs(double.displacement).max()
    data = example()
    block = data["geometry"]["components"]["block"]
    block["length_unit"] = "m"
    block["domain"] = {key: value / 1000 for key, value in block["domain"].items()}
    block["features"][0]["layers"][0]["thickness"] = 0.3
    metres = solved(data)
    for name in ("displacement", "acoustic_pressure", "radiated_power"):
        a, b = getattr(metres, name), getattr(shipped, name)
        assert np.abs(a - b).max() <= 1e-9 * np.abs(b).max(), name


@pytest.mark.usefixtures("no_estimate")
def test_a_vanishing_fluid_gives_the_harmonic_document():
    """R3: 1e-6."""
    data = example(element_order=1, supports={"left": "fixed"}, stiffness_proportional_damping_coefficient="1e-5 s")
    data["materials"]["water"]["mass_density"] = "1e-9 kg/m^3"
    thin = solved(data)
    dry = copy.deepcopy(data)
    del dry["materials"]["water"]
    entry = dry["physics"]["response"]
    for key in ("surrounding_material", "observation_points", "element_order"):
        del entry[key]
    entry["type"] = "mechanics.harmonic3d"
    dry = solved(dry)
    assert np.abs(thin.displacement - dry.displacement).max() <= 1e-6 * np.abs(dry.displacement).max()


def test_the_example_is_quiet_balanced_and_fine_enough(shipped):
    """R4 1e-8; R7: no warning, and half the element size moves the largest displacement by at most 5 %, the radiated power
    by at most 2 %."""
    assert np.abs(shipped.power_balance).max() <= 1e-8
    assert codes(shipped) == []
    data = example()
    data["mesh"]["element_size"] = "125 mm"
    finer = solved(data)
    assert finer.maximum_displacement_amplitude == pytest.approx(shipped.maximum_displacement_amplitude, rel=0.05)
    assert finer.radiated_power == pytest.approx(shipped.radiated_power, rel=0.02, abs=0)


def rubber(**changes):
    data = example(frequency="300 Hz", stiffness_proportional_damping_coefficient="1.06e-4 s", **changes)
    data["materials"]["polymer"]["youngs_modulus"] = "1e7 Pa"
    return data


def test_a_rubber_block_names_its_shear_wavelength(tmp_path, capsys):
    """R6 and the command line of R5: the results are written, and --strict ends with 3 unless it is accepted."""
    result = solved(rubber())
    found = [d for d in result.summary()["diagnostics"] if d["code"] == "W-SOLID-WAVELENGTH-MESH"]
    assert len(found) == 1 and found[0]["path"] == "mesh.element_size"
    assert "shear wavelength" in found[0]["message"] and "0.185 m at 300 Hz" in found[0]["message"]
    accepted = rubber(accept={code: "a first look" for code in module.CODES})
    for name, data, status in (("plain", rubber(), 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        assert cli.main(["run", str(path), "-o", str(tmp_path / name), "--strict"]) == status
        assert (tmp_path / name / "summary.json").exists()
        assert ("W-SOLID-WAVELENGTH-MESH" in capsys.readouterr().err) == (status == 3)


def test_every_warning_of_the_engine_is_a_diagnostic(monkeypatch):
    """R5: real warnings of the engine, their code and place, and the engine's own words. Two bodies close to each other
    and an unknown warning are raised here in the engine's place."""
    def of(data):
        spoken = []
        plain = warnings.showwarning
        monkeypatch.setattr(warnings, "showwarning", lambda message, *rest, **more: spoken.append(str(message)))
        result = solved(data)
        monkeypatch.setattr(warnings, "showwarning", plain)
        assert not [text for text in spoken if "refine" in text]                         # nothing leaks past the document
        return {d.code: d for d in result.doc.diagnostics if d.severity == "warning"}

    high = of(example(frequency="2 kHz", observation_points={"close": ["0.5 m", "0.4 m", "0.31 m"]}))
    assert high["W-FLUID-WAVELENGTH-MESH"].path == "mesh.element_size"
    assert "of the wavelength" in high["W-FLUID-WAVELENGTH-MESH"].message
    assert high["W-POINT-NEAR-SURFACE"].path == "physics.response.observation_points"
    plate = example(observation_points={}, frequency="50 Hz", stiffness_proportional_damping_coefficient="1e-4 s")
    block = plate["geometry"]["components"]["block"]
    block["domain"]["zmax"] = block["features"][0]["layers"][0]["thickness"] = 20
    thin = of(plate)["W-NARROW-GAP-MESH"]
    assert thin.path == "mesh.element_size" and "facing surfaces of one body are 0.02 m apart" in thin.message
    monkeypatch.setattr(engine, "LARGE_CORRECTION", 1e-9)
    monkeypatch.setattr(engine, "MANY_ITERATIONS", 1)
    forced = of(example())
    assert forced["W-WET-SURFACE-MESH"].path == "mesh.element_size"
    assert forced["W-SLOW-COUPLING"].path == "physics.response.frequency"
    monkeypatch.undo()

    solve = engine.solve_vibroacoustic_exterior_3d
    texts = {"two bodies are 0.01 m apart, closer than the longest edge there": "W-NARROW-GAP-MESH",
             "a sentence that this module does not know": "W-EXTERIOR-ACOUSTICS"}
    for text, code in texts.items():
        def louder(*args, **kwargs):
            warnings.warn(text, stacklevel=2)
            return solve(*args, **kwargs)
        monkeypatch.setattr(engine, "solve_vibroacoustic_exterior_3d", louder)
        found = of(example(frequency="50 Hz"))
        assert found[code].message == text


def test_the_words_that_sort_warnings_are_the_engines():
    """R5: each text the module looks for is in the source of a warning of the engine."""
    root = Path(engine.__file__).parent
    source = " ".join((root / name).read_text(encoding="utf-8") for name in ("vibroacoustics3d_exterior.py",
                                                                             "acoustics3d_boundary.py"))
    joined = source.replace('"\n', "").replace("'\n", "")
    joined = " ".join(joined.split()).replace('" f"', "").replace(' f"', "").replace(' "', " ")
    for words, _code, _key in module.WARNINGS:
        assert words in joined, words


REFUSALS = [
    (lambda d, p: p.pop("surrounding_material"), "E-KEY-MISSING", "physics.response.surrounding_material"),
    (lambda d, p: p.update(surrounding_material="air"), "E-MATERIAL-UNKNOWN", "physics.response.surrounding_material"),
    (lambda d, p: p.update(surrounding_material="polymer"), "E-CONTRACT", "physics.response.surrounding_material"),
    (lambda d, p: d["materials"]["water"].pop("speed_of_sound"), "E-PROPERTY-MISSING", "materials.water.speed_of_sound"),
    (lambda d, p: d["materials"]["polymer"].pop("mass_density"), "E-PROPERTY-MISSING", "materials.polymer.mass_density"),
    (lambda d, p: p.pop("gauge_pressure"), "E-KEY-MISSING", "physics.response"),
    (lambda d, p: p.update(gauge_pressure={"z0": "0 Pa"}), "E-KEY-MISSING", "physics.response"),
    (lambda d, p: p.update(frequency="0 Hz"), "E-DOMAIN", "physics.response.frequency"),
    (lambda d, p: p.update(frequency={"unit": "Hz", "values": [50, 50]}), "E-DOMAIN", "physics.response.frequency"),
    (lambda d, p: p.update(incident_plane_wave={"direction": [0, 0, 0], "acoustic_pressure": "1 Pa"}), "E-DOMAIN",
     "physics.response.incident_plane_wave.direction"),
    (lambda d, p: p.update(incident_plane_wave={"direction": [0, 0, 1], "acoustic_pressure": "0 Pa"}), "E-DOMAIN",
     "physics.response.incident_plane_wave.acoustic_pressure"),
    (lambda d, p: p.update(observation_points={"in": ["0.5 m", "0.4 m", "0.1 m"]}), "E-DOMAIN",
     "physics.response.observation_points.in"),
    (lambda d, p: p.update(observation_points={"on": ["0.5 m", "0.4 m", "0.3 m"]}), "E-DOMAIN",
     "physics.response.observation_points.on"),
    (lambda d, p: p.update(specific_acoustic_impedance={"z0": "400 Pa s/m"}), "E-CONTRACT",
     "physics.response.specific_acoustic_impedance"),
    (lambda d, p: p.update(gravitational_acceleration=["0 m/s^2", "0 m/s^2", "9.8 m/s^2"]), "E-CONTRACT",
     "physics.response.gravitational_acceleration"),
    (lambda d, p: p.update(response_points={"off": ["0.51 m", "0.43 m", "0.3 m"]}), "E-DOMAIN",
     "physics.response.response_points.off"),
    (lambda d, p: p.update(response_points={"flat": ["0.5 m", "0.4 m"]}), "E-VALUE-FORM", "physics.response.response_points.flat"),
    (lambda d, p: p.update(response_nodes=[1]), "E-CONTRACT", "physics.response.response_nodes"),
    (lambda d, p: d["mesh"].update(element_size="20 mm"), "E-MESH-COUNT", "mesh.element_size"),
]


@pytest.mark.parametrize("change,code,path", REFUSALS)
def test_refusals_come_before_the_solve(change, code, path, monkeypatch):
    """R8."""
    def reached(*args, **kwargs):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine, "solve_vibroacoustic_exterior_3d", reached)
    data = example()
    change(data, data["physics"]["response"])
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(data), verbose=False)
    assert (caught.value.code, caught.value.path) == (code, path)
    assert str(caught.value).count(path + ":") <= 1                       # the path leads the message once


def test_engine_refusals_become_document_errors(monkeypatch):
    """R8: the memory of the fluid's matrices, refused by the engine before it allocates them, and no convergence."""
    solve = engine.solve_vibroacoustic_exterior_3d
    with monkeypatch.context() as patch:
        patch.setattr(engine, "solve_vibroacoustic_exterior_3d", lambda *a, **k: solve(*a, memory_limit=1.0, **k))
        with pytest.raises(DocumentError, match="wet nodes need about") as caught:
            solved(example())
        assert (caught.value.code, caught.value.path) == ("E-MESH-COUNT", "mesh.element_size")
        assert "memory_limit" not in str(caught.value) and "lower the highest frequency" in str(caught.value)
    monkeypatch.setattr(engine, "_CAP", 3)
    with pytest.raises(DocumentError, match="did not converge") as caught:
        solved(example())
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", "physics.response.frequency")


def test_a_refused_solve_keeps_what_the_engine_warned_of(monkeypatch):
    """An undamped rubber block does not converge; its mesh is also too coarse, and the refusal says both."""
    monkeypatch.setattr(engine, "_CAP", 20)
    data = rubber()
    del data["physics"]["response"]["stiffness_proportional_damping_coefficient"]
    with pytest.raises(DocumentError, match="did not converge.*also: the solid's longest edge.*shear wavelength"):
        solved(data)


def test_a_free_body_near_rest_is_not_called_a_resonance():
    with pytest.raises(DocumentError, match="nothing holds the body and at 0.05 Hz it moves almost rigidly") as caught:
        solved(example(frequency="0.05 Hz"))
    assert "resonance" not in str(caught.value) and caught.value.path == "physics.response.frequency"


def test_check_and_cavity_point(shipped):
    """The check on a mesh refuses the points as ``run`` does; a point in a closed cavity is not in the fluid."""
    data = example()
    mesh = build_thermal3d_mesh(Document.from_dict(data))
    check_vibroacoustic_exterior3d(Document.from_dict(data), mesh)
    data["physics"]["response"]["observation_points"]["in"] = ["0.5 m", "0.4 m", "0.1 m"]
    with pytest.raises(DocumentError, match="in the solid"):
        check_vibroacoustic_exterior3d(Document.from_dict(data), mesh)

    from galerkin.mesh3d import Mesh3D, box_mesh
    box = box_mesh(3.0, 3.0, 3.0, 3, 3, 3)
    centre = box.nodes[box.tets].mean(axis=1)
    hollow = Mesh3D(box.nodes, box.tets[~np.all((centre > 1.0) & (centre < 2.0), axis=1)])
    for point, inside in (((1.5, 1.4, 1.6), True), ((1.5, 1.4, 4.0), False)):
        doc = Document.from_dict(example(observation_points={"p": [f"{v} m" for v in point]}))
        if inside:
            with pytest.raises(DocumentError, match="closed cavity"):
                module.observation_points(doc, hollow)
        else:
            assert module.observation_points(doc, hollow)[0] == ["p"]


def test_one_way_and_wave_only():
    one = solved(example(fluid_loading=False, frequency="100 Hz"))
    assert "one way" in one.doc.summary() and one.iteration_count[0] == 0
    data = example(frequency="100 Hz", incident_plane_wave={"direction": [1, 0, 0], "acoustic_pressure": "1 Pa"})
    del data["physics"]["response"]["gauge_pressure"]
    wave = solved(data)
    assert np.abs(wave.input_power[0]) <= 1e-20
    assert wave.summary()["frequencies"][0]["sound_power_level"]["value"] is None or wave.radiated_power[0] > 0
