# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.vibroacoustic3d``: the coupled harmonic response of a solid and an acoustic fluid in one 3d component.

The type connects a document to ``galerkin.vibroacoustics3d.solve_vibroacoustic_3d``; the engine's physics is
checked by its own tests. Checks registered before implementation (2026-12-15):

- A1: the shipped example through ``simcase.run`` against the engine called directly on the same mesh with
  arguments this test builds itself: SHA-256 of the frequencies, displacements, pressures and residuals identical;
  also ``solve_vibroacoustic3d`` on the ``mesh3d_from_arrays`` read-back.
- A2: the body in metres and in millimetres gives the same displacement and pressure within 1e-10 (max norm,
  relative); the loads x 2 double both within 1e-12.
- A3: leaving the damping keys out equals giving them as 0, bit for bit.
- A4: refusals before any solve, with their code and path, the path written once.
- A5: the engine's refusal of a singular (resonant, undamped) system reaches ``run`` as E-DOMAIN at
  ``physics.<name>.frequency`` with the engine's sentence, through a stand-in engine (as mechanics.harmonic3d's H5).
- A6: the saved files (complex arrays, units, time convention); the helpers on the mesh read-back and their
  refusal of the other types.
"""
import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.vibroacoustics3d  # noqa: E402
from galerkin.vibroacoustics3d import solve_vibroacoustic_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_harmonic3d,  # noqa: E402
                     check_vibroacoustic3d, mesh3d_from_arrays, mesh3d_to_arrays, run, solve_vibroacoustic3d)
from simcase import mechanics3d  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "vibroacoustic_plate_cavity.json"
KIND = "mechanics.vibroacoustic3d"
PATH = "physics.response"
SIDES = ("left", "right", "bottom", "top")


def cavity(**physics):
    """The shipped document with the linear elements it had when these checks were registered; it is shipped at
    element_order 2."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    entry = data["physics"]["response"]
    del entry["element_order"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def in_metres(data):
    comp = data["geometry"]["components"]["cavity"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    for layer in comp["features"][0]["layers"]:
        layer["thickness"] = layer["thickness"] / 1000
    data["mesh"]["element_size"] = "0.01 m"
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a)).tobytes())
    return h.hexdigest()


def _result_sha(r):
    return _sha(r.frequency, r.displacement, r.acoustic_pressure, r.relative_residual)


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.vibroacoustics3d, "solve_vibroacoustic_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(cavity()), verbose=False)


def _solid_faces(mesh, faces):
    """The faces (F, 3) owned by an aluminium tetrahedron, built here from the mesh alone."""
    solid = np.asarray(mesh.regions) == list(mesh.region_names).index("aluminium")
    keep = set()
    for tet in np.asarray(mesh.tets)[solid]:
        for local in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            keep.add(tuple(sorted(tet[list(local)].tolist())))
    faces = np.asarray(faces)
    return faces[[tuple(sorted(f)) in keep for f in faces.tolist()]]


# ----------------------------------------------------------------------------- A1

def test_a1_the_example_equals_the_direct_solve_bit_for_bit_also_on_the_read_back(example):
    data = cavity()
    mesh = build_thermal3d_mesh(data)
    held = np.unique(np.concatenate([_solid_faces(mesh, mesh.tagged_faces[s]) for s in SIDES]))
    fixed = {(int(n), c): 0.0 for n in held for c in range(3)}
    assert set(mesh.region_names) == {"water", "aluminium"}
    direct = solve_vibroacoustic_3d(
        mesh, frequency=np.array([200.0, 800.0]), solid_region_names=["aluminium"],
        mass_density={"aluminium": 2700.0, "water": 1000.0}, youngs_modulus={"aluminium": 70e9},
        poisson_ratio={"aluminium": 0.33}, speed_of_sound={"water": 1500.0}, prescribed_displacement=fixed,
        traction={"z1": [0.0, 0.0, -1000.0]}, stiffness_proportional_damping_coefficient=1e-5)
    assert example.displacement.shape == (2, mesh.num_nodes, 3)
    assert example.acoustic_pressure.shape == (2, mesh.num_nodes)
    assert _result_sha(example) == _sha(direct.frequency, direct.displacement, direct.acoustic_pressure,
                                        direct.relative_residual)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert _result_sha(solve_vibroacoustic3d(Document.from_dict(cavity()), back, verbose=False)) == _result_sha(example)


# ----------------------------------------------------------------------------- A2, A3

def _close(a, b, tolerance):
    a, b = np.asarray(a), np.asarray(b)
    return np.max(np.abs(a - b)) <= tolerance * np.max(np.abs(b))


def test_a2_twice_the_load_doubles_the_response(example):
    doubled = run(Document.from_dict(cavity(gauge_pressure={"z1": "2 kPa"})), verbose=False)
    assert _close(doubled.displacement, 2 * np.asarray(example.displacement), 1e-12)
    assert _close(doubled.acoustic_pressure, 2 * np.asarray(example.acoustic_pressure), 1e-12)


def test_a2_the_same_body_in_metres_gives_the_same_response(example):
    metres = run(Document.from_dict(in_metres(cavity())), verbose=False)
    assert _close(metres.displacement, example.displacement, 1e-10)
    assert _close(metres.acoustic_pressure, example.acoustic_pressure, 1e-10)


def test_a3_leaving_out_the_damping_equals_giving_zero():
    absent = run(Document.from_dict(cavity(stiffness_proportional_damping_coefficient=None)), verbose=False)
    zero = run(Document.from_dict(cavity(stiffness_proportional_damping_coefficient="0 s",
                                         mass_proportional_damping_coefficient="0 1/s")), verbose=False)
    assert _result_sha(absent) == _result_sha(zero)


# ----------------------------------------------------------------------------- A4

REFUSED = [
    ("prescribed_displacement", {"left": ["0 m", "0 m", "0 m"]}, "E-CONTRACT", "supports"),
    ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.8 m/s^2"], "E-CONTRACT", "static load"),
    ("mode_count", 3, "E-CONTRACT", "no mode count"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "no heat"),
    ("speed_of_sound", "1500 m/s", "E-CONTRACT", "materials.<m>"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_a4_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(cavity(**{key: value})))
    path = f"{PATH}.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


def _validated(data):
    return Document.from_dict(data).validate()


def test_a4_a_material_that_is_both_or_neither_medium_is_refused(no_solve):
    both = cavity()
    both["materials"]["water"]["youngs_modulus"] = "1 GPa"
    err = _refusal(lambda: _validated(both))
    assert (err.code, err.path) == ("E-CONTRACT", "materials.water")
    assert "a solid" in str(err) and str(err).count("materials.water") == 1
    neither = cavity()
    del neither["materials"]["water"]["speed_of_sound"]
    err = _refusal(lambda: _validated(neither))
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.water")


def test_a4_a_solid_or_fluid_material_missing_a_property_is_refused(no_solve):
    data = cavity()
    del data["materials"]["aluminium"]["mass_density"]
    err = _refusal(lambda: _validated(data))
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.aluminium.mass_density")
    data = cavity()
    del data["materials"]["water"]["mass_density"]
    err = _refusal(lambda: _validated(data))
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.water.mass_density")


def test_a4_a_document_without_a_fluid_region_is_refused(no_solve):
    data = cavity()
    data["geometry"]["components"]["cavity"]["features"][0]["layers"][0]["material"] = "aluminium"
    err = _refusal(lambda: _validated(data))
    assert (err.code, err.path) == ("E-CONTRACT", "materials")
    assert "needs a fluid region" in str(err)


def test_a4_a_condition_on_a_boundary_without_faces_of_its_medium_is_refused(no_solve):
    err = _refusal(lambda: run(Document.from_dict(cavity(outward_normal_velocity={"z1": "1 mm/s"})), verbose=False))
    where = f"{PATH}.outward_normal_velocity.z1"
    assert (err.code, err.path) == ("E-CONTRACT", where)
    assert "no face on a fluid region" in str(err) and str(err).count(where) == 1
    err = _refusal(lambda: run(Document.from_dict(cavity(supports={"z0": "fixed"})), verbose=False))
    where = f"{PATH}.supports.z0"
    assert (err.code, err.path) == ("E-CONTRACT", where)
    assert "no face on a solid region" in str(err)


@pytest.mark.parametrize("frequency,ending", [
    ({"unit": "Hz", "values": [200, 0]}, "every frequency is finite and above 0 Hz (the fluid has no static response)"),
    ({"unit": "Hz", "values": [100, 100]}, "each frequency once (a value is repeated)"),
    ({"unit": "Hz", "values": list(range(1, 102))}, "give 1 to 100 frequencies (found 101)"),
])
def test_a4_frequencies_out_of_range_are_refused(frequency, ending, no_solve):
    err = _refusal(lambda: _validated(cavity(frequency=frequency)))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.frequency")
    assert str(err).endswith(f"{ending} (E-DOMAIN)") and str(err).count(f"{PATH}.frequency") == 1


def test_a4_a_document_without_a_drive_is_refused(no_solve):
    err = _refusal(lambda: _validated(cavity(gauge_pressure=None)))
    assert (err.code, err.path) == ("E-KEY-MISSING", PATH)
    assert "needs a drive" in str(err) and str(err).count(PATH) == 1


def test_a4_acoustic_values_out_of_range_are_refused(no_solve):
    where = f"{PATH}.specific_acoustic_impedance.z0"
    err = _refusal(lambda: _validated(cavity(specific_acoustic_impedance={"z0": "0 Pa s/m"})))
    assert (err.code, err.path) == ("E-DOMAIN", where) and str(err).count(where) == 1
    data = cavity(specific_acoustic_impedance={"z0": "1.5e6 Pa s/m"}, outward_normal_velocity={"z0": "1 mm/s"})
    err = _refusal(lambda: _validated(data))
    # the later key in the order prescribed pressure, velocity, impedance is the one refused
    assert err.path == f"{PATH}.specific_acoustic_impedance.z0" and "one acoustic condition" in str(err)


def test_a4_a_mesh_above_the_bound_is_refused_before_the_solve(monkeypatch, no_solve):
    monkeypatch.setattr(mechanics3d, "MAXIMUM_VIBRO_UNKNOWNS", 1000)
    err = _refusal(lambda: run(Document.from_dict(cavity()), verbose=False))
    assert (err.code, err.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert "coupled unknowns; the limit is 1,000" in str(err)


# ----------------------------------------------------------------------------- A5

def test_a5_a_singular_system_is_refused_at_the_frequency(monkeypatch):
    sentence = "singular vibro-acoustic system at 800 Hz: the frequency is a resonance"

    def singular(*args, **kwargs):
        raise ValueError(sentence)
    monkeypatch.setattr(galerkin.vibroacoustics3d, "solve_vibroacoustic_3d", singular)
    err = _refusal(lambda: run(Document.from_dict(cavity()), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.frequency")
    assert sentence in str(err) and str(err).count(f"{PATH}.frequency") == 1


# ----------------------------------------------------------------------------- A6

def test_a6_saves_the_complex_fields_and_the_summary(example, tmp_path):
    out = example.save(tmp_path / "out")
    n = example.mesh.num_nodes
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["frequency"].tolist() == [200.0, 800.0]
        assert f["displacement"].dtype == np.complex128 and f["displacement"].shape == (2, n, 3)
        assert f["acoustic_pressure"].dtype == np.complex128 and f["acoustic_pressure"].shape == (2, n)
        assert _sha(f["acoustic_pressure"]) == _sha(example.acoustic_pressure)
        assert str(f["result_format"]) == "mechanics.vibroacoustic3d-result-v1"
        assert str(f["field_layout"]) == "vibroacoustic3d-p1-node-tet-regions-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == KIND and summary["time_convention"] == "exp(-i omega t)"
    assert {r: v["medium"] for r, v in summary["regions"].items()} == {"water": "fluid", "aluminium": "solid"}
    first = summary["frequencies"][0]
    assert first["maximum_displacement_amplitude"]["unit"] == "m"
    assert first["maximum_acoustic_pressure_amplitude"] == {"value": float(example.maximum_pressure_amplitude[0]),
                                                            "unit": "Pa"}
    assert summary["stiffness_proportional_damping_coefficient"] == {"value": 1e-5, "unit": "s"}
    assert summary["maximum_relative_residual"] <= 1e-8


def test_a6_the_helper_on_the_mesh_read_back(no_solve):
    data = cavity()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert check_vibroacoustic3d(data, back) is None


def test_a6_each_helper_takes_only_its_type(no_solve):
    data = cavity()
    mesh = build_thermal3d_mesh(data)
    harmonic = copy.deepcopy(data)
    harmonic["physics"] = {"h": {"type": "mechanics.harmonic3d", "supports": {"left": "fixed"},
                                 "gauge_pressure": {"z1": "1 kPa"}, "frequency": "100 Hz"}}
    harmonic["materials"]["water"] = dict(harmonic["materials"]["aluminium"])
    for fn, doc, name in ((check_vibroacoustic3d, harmonic, "check_vibroacoustic3d"),
                          (check_harmonic3d, data, "check_harmonic3d")):
        err = _refusal(lambda: fn(doc, mesh))
        assert err.code == "E-CONTRACT" and name in str(err)
