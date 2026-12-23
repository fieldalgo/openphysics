# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.buckling3d``: the lowest positive linear buckling load factors of a supported 3d component.

The type connects a document to ``galerkin.buckling3d.solve_linear_buckling_3d``; the engine's physics is
checked by its own tests. Checks registered before implementation (2026-12-15):

- B1: the shipped example through ``simcase.run`` against ``solve_linear_buckling_3d`` called directly on the
  same mesh with arguments this test builds itself (the z0 nodes held, a traction [0, 0, -p] on z1, the
  material by region): SHA-256 of the load factors, modes and residuals identical; also ``solve_buckling3d`` on
  the ``mesh3d_from_arrays`` read-back.
- B2: the gauge pressure x 2 halves every load factor (within 1e-12); the same body written in metres and in
  millimetres gives the same load factors within 1e-10.
- B3: a traction [0, 0, -p] and a gauge pressure p on z1 give bit-identical results.
- B4: refusals before any solve, with their code and path, the path written once.
- B5: a load with no positive load factor (tension) is E-DOMAIN at ``mode_count``.
- B6: the helpers on the mesh read-back, and each helper refuses the other types.
- B7: the saved files.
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

import galerkin.buckling3d  # noqa: E402
import galerkin.elasticity3d  # noqa: E402
from galerkin.buckling3d import solve_linear_buckling_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, buckling3d_supports, check_buckling3d,  # noqa: E402
                     check_modes3d, mesh3d_from_arrays, mesh3d_to_arrays, run, solve_buckling3d)

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "buckling_column.json"
KIND = "mechanics.buckling3d"
PRESSURE = 100e6


def column(**physics):
    """The shipped document on the linear 5 mm mesh it had when these checks were registered; it is shipped on
    10 mm at element_order 2."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = "5 mm"
    entry = data["physics"]["buckling"]
    del entry["element_order"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def in_metres(data):
    comp = data["geometry"]["components"]["column"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    feature = comp["features"][0]
    feature["layers"][0]["thickness"] = feature["layers"][0]["thickness"] / 1000
    data["mesh"]["element_size"] = "0.005 m"
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


def _result_sha(result):
    return _sha(result.load_factor, result.buckling_displacement, result.relative_residual)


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
    monkeypatch.setattr(galerkin.buckling3d, "solve_linear_buckling_3d", boom)
    monkeypatch.setattr(galerkin.elasticity3d, "solve_elasticity_3d", boom)


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(column()), verbose=False)


# ----------------------------------------------------------------------------- B1

def test_b1_the_example_equals_the_direct_solve_bit_for_bit_also_on_the_read_back(example):
    data = column()
    mesh = build_thermal3d_mesh(data)
    held = np.unique(np.asarray(mesh.tagged_faces["z0"]))
    fixed = {(int(n), c): 0.0 for n in held for c in range(3)}
    direct = solve_linear_buckling_3d(
        mesh, youngs_modulus={r: 200e9 for r in mesh.region_names}, poisson_ratio={r: 0.3 for r in mesh.region_names},
        prescribed_displacement=fixed, traction={"z1": [0.0, 0.0, -PRESSURE]}, mode_count=2)
    assert example.load_factor.shape == (2,)
    assert example.buckling_displacement.shape == (2, mesh.num_nodes, 3)
    assert _result_sha(example) == _sha(direct.load_factor, direct.buckling_displacement, direct.relative_residual)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_buckling3d(Document.from_dict(column()), back, verbose=False)
    assert _result_sha(again) == _result_sha(example)


# ----------------------------------------------------------------------------- B2, B3

def test_b2_twice_the_pressure_halves_every_load_factor(example):
    doubled = run(Document.from_dict(column(gauge_pressure={"z1": "200 MPa"})), verbose=False)
    assert np.max(np.abs(doubled.load_factor * 2 / example.load_factor - 1)) <= 1e-12


def test_b2_the_same_body_in_metres_gives_the_same_load_factors(example):
    metres = run(Document.from_dict(in_metres(column())), verbose=False)
    assert np.max(np.abs(metres.load_factor / example.load_factor - 1)) <= 1e-10


def test_b3_a_traction_and_the_same_gauge_pressure_are_bit_identical(example):
    traction = run(Document.from_dict(column(gauge_pressure=None, traction={"z1": ["0 Pa", "0 Pa", "-100 MPa"]})),
                   verbose=False)
    assert _result_sha(traction) == _result_sha(example)


# ----------------------------------------------------------------------------- B4

REFUSED = [
    ("prescribed_displacement", {"z0": ["0 m", "0 m", "0 m"]}, "E-CONTRACT", "supports"),
    ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.8 m/s^2"], "E-CONTRACT", "body_force_density"),
    ("force", ["0 N", "0 N", "1 N"], "E-CONTRACT", "point loads"),
    ("absolute_pressure", {"z1": "1 bar"}, "E-ABSOLUTE-AS-LOAD", "gauge_pressure"),
    ("plane", "strain", "E-CONTRACT", "2D key"),
    ("youngs_modulus", "200 GPa", "E-CONTRACT", "materials.<m>"),
    ("mass_density", "7850 kg/m^3", "E-CONTRACT", "materials.<m>"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "thermal prestress"),
    ("linear_expansion_coefficient", "1.2e-5 1/K", "E-CONTRACT", "thermal prestress"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_b4_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(column(**{key: value})))
    path = f"physics.buckling.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


def test_b4_a_document_without_a_load_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(column(gauge_pressure=None)).validate())
    assert (err.code, err.path) == ("E-KEY-MISSING", "physics.buckling")
    assert "a buckling study needs a load" in str(err) and str(err).count("physics.buckling") == 1


def test_b4_a_document_without_supports_is_refused(no_solve):
    err = _refusal(lambda: Document.from_dict(column(supports={})).validate())
    assert (err.code, err.path) == ("E-KEY-MISSING", "physics.buckling.supports")


@pytest.mark.parametrize("count,ending", [(0, "at least one mode"), (101, "at most 100 modes")])
def test_b4_a_mode_count_outside_1_to_100_is_refused(count, ending, no_solve):
    err = _refusal(lambda: Document.from_dict(column(mode_count=count)).validate())
    assert (err.code, err.path) == ("E-DOMAIN", "physics.buckling.mode_count")
    assert str(err).endswith(f"{ending} (E-DOMAIN)")


def test_b4_a_support_that_leaves_a_rigid_motion_is_refused_before_the_solve(no_solve):
    err = _refusal(lambda: run(Document.from_dict(column(supports={"z0": "roller"})), verbose=False))
    assert err.path.startswith("physics.buckling")


def test_b4_more_modes_than_the_mesh_has_is_refused_before_the_solve(no_solve):
    data = column(mode_count=100)
    data["mesh"]["element_size"] = "200 mm"
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.buckling.mode_count")
    assert "free displacement components" in str(err)


def test_b4_a_load_on_a_held_component_is_refused_before_the_solve(no_solve):
    data = column(traction={"z0": ["0 Pa", "0 Pa", "-1 MPa"]})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert err.path == "physics.buckling.traction.z0"
    assert "displacement support 'z0' holds" in str(err)


# ----------------------------------------------------------------------------- B5

def test_b5_a_load_with_no_positive_load_factor_is_refused_at_mode_count():
    data = column(gauge_pressure=None, traction={"z1": ["0 Pa", "0 Pa", "100 MPa"]})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.buckling.mode_count")
    assert "positive load factor" in str(err) and str(err).count("physics.buckling.mode_count") == 1


# ----------------------------------------------------------------------------- B6

def test_b6_the_helpers_on_the_mesh_read_back(no_solve):
    data = column()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert buckling3d_supports(data, back) == buckling3d_supports(data, mesh) == {"z0": ("x", "y", "z")}
    assert check_buckling3d(data, back) is None


def test_b6_each_helper_takes_only_its_type(no_solve):
    data = column()
    mesh = build_thermal3d_mesh(data)
    modes = copy.deepcopy(data)
    modes["physics"] = {"m": {"type": "mechanics.modes3d", "supports": {"z0": "fixed"}, "mode_count": 2}}
    modes["materials"]["steel"]["mass_density"] = "7850 kg/m^3"
    for fn, doc, name in ((check_buckling3d, modes, "check_buckling3d"), (check_modes3d, data, "check_modes3d")):
        err = _refusal(lambda: fn(doc, mesh))
        assert err.code == "E-CONTRACT" and name in str(err)


# ----------------------------------------------------------------------------- B7

def test_b7_saves_the_fields_and_the_summary(example, tmp_path):
    out = example.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["load_factor"].shape == (2,)
        assert f["buckling_displacement"].shape == (2, example.mesh.num_nodes, 3)
        assert _sha(f["load_factor"], f["buckling_displacement"], f["relative_residual"]) == _result_sha(example)
        assert str(f["result_format"]) == "mechanics.buckling3d-result-v1"
        assert str(f["field_layout"]) == "buckling3d-p1-node-regions-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["physics_type"] == KIND and summary["mode_count"] == 2
    assert [m["index"] for m in summary["modes"]] == [1, 2]
    assert summary["modes"][0]["load_factor"]["unit"] == "1"
    assert summary["modes"][0]["load_factor"]["value"] == float(example.load_factor[0])
    assert summary["gauge_pressure"] == {"z1": 100e6}
