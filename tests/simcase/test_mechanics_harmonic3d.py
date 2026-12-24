# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.harmonic3d``: the steady harmonic response of a supported 3d component.

The type connects a document to ``galerkin.structural_harmonic3d.solve_structural_harmonic_3d``; the engine's
physics is checked by its own tests. Checks registered before implementation (2026-12-15):

- H1: the shipped example through ``simcase.run`` against the engine called directly on the same mesh with
  arguments this test builds itself: SHA-256 of the frequencies, displacements, stresses, reactions and
  residuals identical; also ``solve_harmonic3d`` on the ``mesh3d_from_arrays`` read-back.
- H2: at 0 Hz without damping the displacement equals ``mechanics.elasticity3d``'s on the same mesh and
  loads within 1e-6 of max |u| (not bit for bit: the static type may solve iteratively), its imaginary part
  is exactly 0; leaving the damping keys out equals giving them as 0, bit for bit.
- H3: the loads x 2 double the displacement within 1e-12; the body in metres and in millimetres gives the
  same displacement within 1e-10.
- H4: refusals before any solve, with their code and path, the path written once.
- H5: the engine's refusal of a singular (resonant, undamped) system reaches ``run`` as E-DOMAIN at
  ``physics.<name>.frequency`` with the engine's sentence. The engine is replaced by a stand-in that raises
  that sentence: whether a real natural frequency makes the factorization numerically singular depends on
  the mesh and on rounding, so this test does not assert a real resonance.
- H6: the helpers on the mesh read-back, and each helper refuses the other types.
- H7: the saved files (complex arrays, units, time convention).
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

import galerkin.elasticity3d  # noqa: E402
import galerkin.structural_harmonic3d  # noqa: E402
from galerkin.structural_harmonic3d import solve_structural_harmonic_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_buckling3d, check_harmonic3d,  # noqa: E402
                     harmonic3d_supports, mesh3d_from_arrays, mesh3d_to_arrays, run, solve_harmonic3d)
from simcase import mechanics3d  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "harmonic_plate.json"
KIND = "mechanics.harmonic3d"
PATH = "physics.response"


def plate(**physics):
    """The shipped document on the linear 2.5 mm mesh it had when these checks were registered; it is shipped on
    5 mm at element_order 2."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = "2.5 mm"
    entry = data["physics"]["response"]
    del entry["element_order"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def in_metres(data):
    comp = data["geometry"]["components"]["plate"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    layer = comp["features"][0]["layers"][0]
    layer["thickness"] = layer["thickness"] / 1000
    data["mesh"]["element_size"] = "0.0025 m"
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a)).tobytes())
    return h.hexdigest()


def _result_sha(r):
    return _sha(r.frequency, r.displacement, r.stress, r.reaction_force, r.relative_residual)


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
    monkeypatch.setattr(galerkin.structural_harmonic3d, "solve_structural_harmonic_3d", boom)
    monkeypatch.setattr(galerkin.elasticity3d, "solve_elasticity_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(plate()), verbose=False)


# ----------------------------------------------------------------------------- H1

def test_h1_the_example_equals_the_direct_solve_bit_for_bit_also_on_the_read_back(example):
    data = plate()
    mesh = build_thermal3d_mesh(data)
    held = np.unique(np.asarray(mesh.tagged_faces["left"]))
    fixed = {(int(n), c): 0.0 for n in held for c in range(3)}
    regions = mesh.region_names
    direct = solve_structural_harmonic_3d(
        mesh, youngs_modulus={r: 70e9 for r in regions}, poisson_ratio={r: 0.33 for r in regions},
        mass_density={r: 2700.0 for r in regions}, prescribed_displacement=fixed,
        frequency=np.array([100.0, 500.0, 1000.0]), traction={"z1": [0.0, 0.0, -1000.0]},
        stiffness_proportional_damping_coefficient=1e-5)
    assert example.displacement.shape == (3, mesh.num_nodes, 3)
    assert _result_sha(example) == _sha(direct.frequency, direct.displacement, direct.stress, direct.reaction_force,
                                        direct.relative_residual)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert _result_sha(solve_harmonic3d(Document.from_dict(plate()), back, verbose=False)) == _result_sha(example)


# ----------------------------------------------------------------------------- H2

def test_h2_zero_hz_without_damping_is_the_static_solution():
    quiet = plate(frequency="0 Hz", stiffness_proportional_damping_coefficient=None)
    harmonic = run(Document.from_dict(quiet), verbose=False)
    static = copy.deepcopy(quiet)
    static["physics"]["response"] = {"type": "mechanics.elasticity3d", "supports": {"left": "fixed"},
                                     "gauge_pressure": {"z1": "1 kPa"}}
    del static["materials"]["aluminium"]["mass_density"]
    solid = run(Document.from_dict(static), verbose=False)
    u = np.asarray(harmonic.displacement)[0]
    assert np.all(u.imag == 0)
    reference = np.asarray(solid.displacement)
    assert np.max(np.abs(u.real - reference)) <= 1e-6 * np.max(np.abs(reference))


def test_h2_leaving_out_the_damping_equals_giving_zero():
    absent = run(Document.from_dict(plate(stiffness_proportional_damping_coefficient=None)), verbose=False)
    zero = run(Document.from_dict(plate(stiffness_proportional_damping_coefficient="0 s",
                                        mass_proportional_damping_coefficient="0 1/s")), verbose=False)
    assert _result_sha(absent) == _result_sha(zero)


# ----------------------------------------------------------------------------- H3

def test_h3_twice_the_load_doubles_the_response(example):
    doubled = run(Document.from_dict(plate(gauge_pressure={"z1": "2 kPa"})), verbose=False)
    u, v = np.asarray(example.displacement), np.asarray(doubled.displacement)
    assert np.max(np.abs(v - 2 * u)) <= 1e-12 * np.max(np.abs(2 * u))


def test_h3_the_same_body_in_metres_gives_the_same_response(example):
    metres = run(Document.from_dict(in_metres(plate())), verbose=False)
    u, v = np.asarray(example.displacement), np.asarray(metres.displacement)
    assert np.max(np.abs(v - u)) <= 1e-10 * np.max(np.abs(u))


# ----------------------------------------------------------------------------- H4

REFUSED = [
    ("prescribed_displacement", {"left": ["0 m", "0 m", "0 m"]}, "E-CONTRACT", "supports"),
    ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.8 m/s^2"], "E-CONTRACT", "static load"),
    ("force", ["0 N", "0 N", "1 N"], "E-CONTRACT", "point loads"),
    ("absolute_pressure", {"z1": "1 bar"}, "E-ABSOLUTE-AS-LOAD", "gauge_pressure"),
    ("mode_count", 3, "E-CONTRACT", "mechanics.modes3d"),
    ("plane", "strain", "E-CONTRACT", "2D key"),
    ("mass_density", "2700 kg/m^3", "E-CONTRACT", "materials.<m>"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "no heat"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_h4_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(plate(**{key: value})))
    path = f"{PATH}.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


def test_h4_a_negative_frequency_is_refused_by_the_reader_at_its_entry(no_solve):
    # the registry's frequency domain (>= 0 Hz) refuses it at its own entry before the type's check
    err = _refusal(lambda: Document.from_dict(plate(frequency={"unit": "Hz", "values": [100, -1]})))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.frequency.values[1]")
    assert "frequency must be >= 0 Hz" in str(err) and str(err).count(f"{PATH}.frequency") == 1


@pytest.mark.parametrize("frequency,ending", [
    ({"unit": "Hz", "values": [100, 100]}, "each frequency once (a value is repeated)"),
    ({"unit": "Hz", "values": list(range(101))}, "give 1 to 100 frequencies (found 101)"),
])
def test_h4_frequencies_out_of_range_are_refused(frequency, ending, no_solve):
    err = _refusal(lambda: Document.from_dict(plate(frequency=frequency)).validate())
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.frequency")
    assert str(err).endswith(f"{ending} (E-DOMAIN)") and str(err).count(f"{PATH}.frequency") == 1


def test_h4_a_document_without_a_frequency_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(plate(frequency=None)))
    assert (err.code, err.path) == ("E-KEY-MISSING", f"{PATH}.frequency")


def test_h4_a_document_without_a_load_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(plate(gauge_pressure=None)).validate())
    assert (err.code, err.path) == ("E-KEY-MISSING", PATH)
    assert "a harmonic response needs a load" in str(err) and str(err).count(PATH) == 1


def test_h4_a_material_without_mass_density_is_refused(no_solve):
    data = plate()
    del data["materials"]["aluminium"]["mass_density"]
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert err.code == "E-PROPERTY-MISSING" and "mass_density" in str(err)


def test_h4_a_negative_damping_coefficient_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(plate(stiffness_proportional_damping_coefficient="-1e-5 s")))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.stiffness_proportional_damping_coefficient")


def test_h4_arrays_above_the_bound_are_refused_before_the_solve(monkeypatch, no_solve):
    monkeypatch.setattr(mechanics3d, "MAXIMUM_HARMONIC_VALUES", 1000)
    err = _refusal(lambda: run(Document.from_dict(plate()), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.frequency")
    assert "above 1,000" in str(err) and str(err).count(f"{PATH}.frequency") == 1


def test_h4_a_support_that_leaves_a_rigid_motion_is_refused_before_the_solve(no_solve):
    err = _refusal(lambda: run(Document.from_dict(plate(supports={"z0": "roller"})), verbose=False))
    assert err.path.startswith(PATH)


def test_h4_a_load_on_a_held_component_is_refused_before_the_solve(no_solve):
    data = plate(traction={"left": ["0 Pa", "0 Pa", "-1 kPa"]})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert err.path == f"{PATH}.traction.left"


# ----------------------------------------------------------------------------- H5

def test_h5_a_singular_system_is_refused_at_the_frequency(monkeypatch):
    sentence = "numerically singular structural dynamic stiffness at 559.1 Hz"

    def singular(*args, **kwargs):
        raise ValueError(sentence)
    monkeypatch.setattr(galerkin.structural_harmonic3d, "solve_structural_harmonic_3d", singular)
    err = _refusal(lambda: run(Document.from_dict(plate()), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.frequency")
    assert sentence in str(err) and str(err).count(f"{PATH}.frequency") == 1


# ----------------------------------------------------------------------------- H6

def test_h6_the_helpers_on_the_mesh_read_back(no_solve):
    data = plate()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert harmonic3d_supports(data, back) == harmonic3d_supports(data, mesh) == {"left": ("x", "y", "z")}
    assert check_harmonic3d(data, back) is None


def test_h6_each_helper_takes_only_its_type(no_solve):
    data = plate()
    mesh = build_thermal3d_mesh(data)
    buckling = copy.deepcopy(data)
    buckling["physics"] = {"b": {"type": "mechanics.buckling3d", "supports": {"left": "fixed"},
                                 "gauge_pressure": {"right": "1 MPa"}, "mode_count": 1}}
    del buckling["materials"]["aluminium"]["mass_density"]
    for fn, doc, name in ((check_harmonic3d, buckling, "check_harmonic3d"), (check_buckling3d, data, "check_buckling3d")):
        err = _refusal(lambda: fn(doc, mesh))
        assert err.code == "E-CONTRACT" and name in str(err)


# ----------------------------------------------------------------------------- H7

def test_h7_saves_the_complex_fields_and_the_summary(example, tmp_path):
    out = example.save(tmp_path / "out")
    t = example.mesh.num_tets
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["frequency"].tolist() == [100.0, 500.0, 1000.0]
        assert f["displacement"].dtype == np.complex128 and f["displacement"].shape == (3, example.mesh.num_nodes, 3)
        assert f["stress"].dtype == np.complex128 and f["stress"].shape == (3, t, 9)
        assert f["reaction_force"].dtype == np.complex128
        assert _sha(f["displacement"]) == _sha(example.displacement)
        assert str(f["result_format"]) == "mechanics.harmonic3d-result-v1"
        assert str(f["field_layout"]) == "harmonic3d-p1-node-tet-regions-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == KIND and summary["time_convention"] == "exp(-i omega t)"
    assert [f["frequency"]["value"] for f in summary["frequencies"]] == [100.0, 500.0, 1000.0]
    first = summary["frequencies"][0]
    assert first["maximum_displacement_amplitude"]["unit"] == "m"
    assert first["maximum_displacement_amplitude"]["value"] == float(example.maximum_displacement_amplitude[0])
    assert first["reaction_force_by_support"]["left"]["unit"] == "N"
    assert summary["stiffness_proportional_damping_coefficient"] == {"value": 1e-5, "unit": "s"}
    assert summary["mass_proportional_damping_coefficient"] == {"value": 0.0, "unit": "1/s"}
