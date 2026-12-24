# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.transient3d``: the transient response of a supported 3d component from rest.

The type connects a document to ``galerkin.structural_transient3d.solve_structural_transient_3d``
(average-acceleration Newmark); the engine's physics is checked by its own tests. Checks registered before
implementation (2026-12-15):

- T1: the shipped example through ``simcase.run`` against the engine called directly on the same mesh with
  arguments this test builds itself: SHA-256 of the times, displacements, velocities, accelerations, stresses,
  reactions and the four energies identical; also ``solve_transient3d`` on the ``mesh3d_from_arrays`` read-back.
- T2: the loads x 2 double the displacement within 1e-12; the body in metres and in millimetres gives the same
  displacement within 1e-10; the study times written in ms and in us give the same displacement within 1e-12.
- T3: leaving the damping keys out equals giving them as 0, bit for bit.
- T4: refusals before any solve, with their code and path, the path written once.
- T5: the engine's floating-point-range refusal reaches ``run`` as E-DOMAIN at ``physics.<name>`` with the
  engine's sentence. The engine is replaced by a stand-in that raises that sentence: no input that really
  overflows is asserted.
- T6: the helpers on the mesh read-back, and each helper refuses the other types.
- T7: the saved files.
"""
import copy
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.elasticity3d  # noqa: E402
import galerkin.structural_transient3d  # noqa: E402
from galerkin.structural_transient3d import solve_structural_transient_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_harmonic3d, check_transient3d,  # noqa: E402
                     mesh3d_from_arrays, mesh3d_to_arrays, run, solve_transient3d, transient3d_supports)
from simcase import mechanics3d  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "transient_plate.json"
KIND = "mechanics.transient3d"
PATH = "physics.response"
ENERGIES = ("kinetic_energy", "strain_energy", "dissipated_energy", "external_work")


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
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


def _result_sha(r):
    return _sha(r.time, r.displacement, r.velocity, r.acceleration, r.stress, r.reaction_force,
                *(getattr(r, k) for k in ENERGIES))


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
    monkeypatch.setattr(galerkin.structural_transient3d, "solve_structural_transient_3d", boom)
    monkeypatch.setattr(galerkin.elasticity3d, "solve_elasticity_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(plate()), verbose=False)


# ----------------------------------------------------------------------------- T1

def test_t1_the_example_equals_the_direct_solve_bit_for_bit_also_on_the_read_back(example):
    data = plate()
    mesh = build_thermal3d_mesh(data)
    held = np.unique(np.asarray(mesh.tagged_faces["left"]))
    fixed = {(int(n), c): 0.0 for n in held for c in range(3)}
    regions = mesh.region_names
    times = np.array([float(Fraction(45 * i, 10 ** 6)) for i in range(81)])
    direct = solve_structural_transient_3d(
        mesh, youngs_modulus={r: 70e9 for r in regions}, poisson_ratio={r: 0.33 for r in regions},
        mass_density={r: 2700.0 for r in regions}, prescribed_displacement=fixed, time=times,
        traction={"z1": [0.0, 0.0, -1000.0]})
    assert example.displacement.shape == (81, mesh.num_nodes, 3)
    assert _result_sha(example) == _result_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert _result_sha(solve_transient3d(Document.from_dict(plate()), back, verbose=False)) == _result_sha(example)


# ----------------------------------------------------------------------------- T2, T3

def _close(u, v, bound):
    u, v = np.asarray(u, dtype=float), np.asarray(v, dtype=float)
    return np.max(np.abs(v - u)) <= bound * np.max(np.abs(u))


def test_t2_twice_the_load_doubles_the_response(example):
    doubled = run(Document.from_dict(plate(gauge_pressure={"z1": "2 kPa"})), verbose=False)
    assert _close(2 * np.asarray(example.displacement), doubled.displacement, 1e-12)


def test_t2_the_same_body_in_metres_gives_the_same_response(example):
    metres = run(Document.from_dict(in_metres(plate())), verbose=False)
    assert _close(example.displacement, metres.displacement, 1e-10)


def test_t2_the_study_times_in_ms_give_the_same_response(example):
    data = plate()
    data["study"]["time"] = {"unit": "ms", "values": [float(Fraction(45 * i, 1000)) for i in range(81)]}
    millis = run(Document.from_dict(data), verbose=False)
    assert _close(example.displacement, millis.displacement, 1e-12)


def test_t3_leaving_out_the_damping_equals_giving_zero(example):
    zero = run(Document.from_dict(plate(stiffness_proportional_damping_coefficient="0 s",
                                        mass_proportional_damping_coefficient="0 1/s")), verbose=False)
    assert _result_sha(zero) == _result_sha(example)


# ----------------------------------------------------------------------------- T4

REFUSED = [
    ("initial_displacement", ["0 m", "0 m", "0 m"], "E-CONTRACT", "starts at rest"),
    ("initial_velocity", ["0 m/s", "0 m/s", "0 m/s"], "E-CONTRACT", "starts at rest"),
    ("prescribed_displacement", {"left": ["0 m", "0 m", "0 m"]}, "E-CONTRACT", "supports"),
    ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.8 m/s^2"], "E-CONTRACT", "body_force_density"),
    ("force", ["0 N", "0 N", "1 N"], "E-CONTRACT", "point loads"),
    ("absolute_pressure", {"z1": "1 bar"}, "E-ABSOLUTE-AS-LOAD", "gauge_pressure"),
    ("mode_count", 3, "E-CONTRACT", "mechanics.modes3d"),
    ("frequency", "100 Hz", "E-CONTRACT", "mechanics.harmonic3d"),
    ("plane", "strain", "E-CONTRACT", "2D key"),
    ("mass_density", "2700 kg/m^3", "E-CONTRACT", "materials.<m>"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "no heat"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_t4_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(plate(**{key: value})))
    path = f"{PATH}.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


def test_t4_a_study_that_is_not_transient_is_refused(no_solve):
    data = plate()
    data["study"] = {"type": "single"}
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert err.path == "study.type" and '"type": "transient"' in str(err)


@pytest.mark.parametrize("values,path", [
    ([0], "study.time"),
    ([0, 1, 1], "study.time.values[2]"),
    ([0, 2, 1], "study.time.values[2]"),
])
def test_t4_study_times_that_are_too_few_or_not_increasing_are_refused(values, path, no_solve):
    data = plate()
    data["study"]["time"] = {"unit": "us", "values": values}
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert err.path == path and str(err).count("study.time") == 1


def test_t4_more_than_2001_study_times_are_refused(no_solve):
    data = plate()
    data["study"]["time"] = {"unit": "us", "values": list(range(2002))}
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-DOMAIN", "study.time") and "at most 2001" in str(err)


def test_t4_a_document_without_a_load_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(plate(gauge_pressure=None)).validate())
    assert (err.code, err.path) == ("E-KEY-MISSING", PATH)
    assert "a transient response needs a load" in str(err) and str(err).count(PATH) == 1


def test_t4_a_material_without_mass_density_is_refused(no_solve):
    data = plate()
    del data["materials"]["aluminium"]["mass_density"]
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert err.code == "E-PROPERTY-MISSING" and "mass_density" in str(err)


def test_t4_a_negative_damping_coefficient_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(plate(mass_proportional_damping_coefficient="-1 1/s")))
    assert (err.code, err.path) == ("E-DOMAIN", f"{PATH}.mass_proportional_damping_coefficient")


def test_t4_arrays_above_the_bound_are_refused_before_the_solve(monkeypatch, no_solve):
    monkeypatch.setattr(mechanics3d, "MAXIMUM_TRANSIENT_VALUES", 1000)
    err = _refusal(lambda: run(Document.from_dict(plate()), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "study.time")
    assert "above 1,000" in str(err) and str(err).count("study.time") == 1


def test_t4_a_support_that_leaves_a_rigid_motion_is_refused_before_the_solve(no_solve):
    err = _refusal(lambda: run(Document.from_dict(plate(supports={"z0": "roller"})), verbose=False))
    assert err.path.startswith(PATH)


def test_t4_a_load_on_a_held_component_is_refused_before_the_solve(no_solve):
    data = plate(traction={"left": ["0 Pa", "0 Pa", "-1 kPa"]})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert err.path == f"{PATH}.traction.left"


# ----------------------------------------------------------------------------- T5

def test_t5_an_engine_overflow_is_refused_at_the_physics_entry(monkeypatch):
    sentence = "transient structural solution exceeds floating-point range at 0.0009 s"

    def overflow(*args, **kwargs):
        raise ValueError(sentence)
    monkeypatch.setattr(galerkin.structural_transient3d, "solve_structural_transient_3d", overflow)
    err = _refusal(lambda: run(Document.from_dict(plate()), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", PATH)
    assert sentence in str(err) and str(err).count(PATH) == 1


# ----------------------------------------------------------------------------- T6

def test_t6_the_helpers_on_the_mesh_read_back(no_solve):
    data = plate()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert transient3d_supports(data, back) == transient3d_supports(data, mesh) == {"left": ("x", "y", "z")}
    assert check_transient3d(data, back) is None


def test_t6_each_helper_takes_only_its_type(no_solve):
    data = plate()
    mesh = build_thermal3d_mesh(data)
    harmonic = copy.deepcopy(data)
    harmonic["physics"] = {"h": {"type": "mechanics.harmonic3d", "supports": {"left": "fixed"},
                                 "gauge_pressure": {"z1": "1 kPa"}, "frequency": "100 Hz"}}
    harmonic["study"] = {"type": "single"}
    for fn, doc, name in ((check_transient3d, harmonic, "check_transient3d"),
                          (check_harmonic3d, data, "check_harmonic3d")):
        err = _refusal(lambda: fn(doc, mesh))
        assert err.code == "E-CONTRACT" and name in str(err)


# ----------------------------------------------------------------------------- T7

def test_t7_saves_the_fields_and_the_summary(example, tmp_path):
    out = example.save(tmp_path / "out")
    n, t = example.mesh.num_nodes, example.mesh.num_tets
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["time"].shape == (81,)
        for key in ("displacement", "velocity", "acceleration", "applied_force", "reaction_force"):
            assert f[key].shape == (81, n, 3)
        assert f["stress"].shape == (81, t, 9)
        for key in ENERGIES:
            assert f[key].shape == (81,)
        assert _sha(f["displacement"]) == _sha(example.displacement)
        assert str(f["result_format"]) == "mechanics.transient3d-result-v1"
        assert str(f["field_layout"]) == "transient3d-p1-node-tet-regions-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == KIND and summary["study"]["type"] == "transient"
    assert summary["study"]["time"]["unit"] == "s" and len(summary["study"]["time"]["values"]) == 81
    assert summary["maximum_displacement_magnitude"]["unit"] == "m"
    assert summary["maximum_displacement_magnitude"]["values"] == example.maximum_displacement_magnitude.tolist()
    assert summary["external_work"]["unit"] == "J"
    assert summary["reaction_force_by_support"]["left"]["unit"] == "N"
    assert summary["mass_proportional_damping_coefficient"] == {"value": 0.0, "unit": "1/s"}
