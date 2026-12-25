# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.hyperelasticity3d``: static large deformation of a compressible Neo-Hookean 3d component.

The type connects a document to ``galerkin.hyperelasticity3d.solve_neo_hookean_3d``, whose physics its own tests
check. Checks registered before the implementation (2026-12-19):

- I1: the shipped example (ten-node) and its P1 variant through ``simcase.run`` against the engine called by this
  test with arguments it builds itself: SHA-256 of every array equal; also on the ``mesh3d_from_arrays`` read-back.
- I2: the same body in mm and in m within 1e-10.
- H-A1 to H-A3: homogeneous states against the Neo-Hookean law written here (uniaxial dead traction, stretch by a
  prescribed displacement with its reaction, equibiaxial stretch, hydrostatic compression), 1e-10 relative.
- L2: a two-material cantilever at load scales 1e-4, 1e-3, 1e-2 against the ``mechanics.elasticity3d`` document:
  d(1e-4) <= 1e-3; d(1e-2)/d(1e-3) and d(1e-3)/d(1e-4) in [8, 12.5].
- Refusals before the solve; the engine's refusals mapped (the engine replaced by one that raises its error: no real
  document was found that the engine refuses); saved files and helpers.

The ``model`` key (Mooney-Rivlin, Ogden) routes to ``solve_hyperelastic_3d``. Checks registered before its
implementation (2026-12-19, H in the registration of the friction and model keys):

- H-I1: Mooney-Rivlin (r = 0.3) and Ogden variants of the example, P1 and P2, against ``solve_hyperelastic_3d`` called
  by this test: SHA-256 of every array equal; also on the read-back. H-I0: ``neo_hookean`` given equals absent, bit for
  bit.
- H-A1, H-A2: the homogeneous states of H-A1 to H-A3 against the Mooney-Rivlin and Ogden principal-stretch laws
  written here, 1e-10 relative.
- H-L1: Mooney-Rivlin r = 0 against the document without ``model`` within 1e-12; one Ogden term (1, 2) within 1e-9.
- H-R: the model refusals by name, before meshing. H-X: explain, fix and the saved summary.
"""
import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.hyperelasticity3d  # noqa: E402
from galerkin import QuadraticMesh3D  # noqa: E402
from galerkin.hyperelasticity3d import (HyperelasticConvergenceError, MooneyRivlin, Ogden,  # noqa: E402
                                        solve_hyperelastic_3d, solve_neo_hookean_3d)
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_hyperelasticity3d,  # noqa: E402
                     hyperelasticity3d_supports, mesh3d_from_arrays, mesh3d_to_arrays, run, solve_hyperelasticity3d)

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "hyperelastic_block_stretch.json"
LX, LY, LZ = 0.020, 0.010, 0.010
ROLLERS = {"left": 0, "bottom": 1, "z0": 2}
E, NU = 1.0e6, 0.3
MU, LAM = E / (2 * (1 + NU)), E * NU / ((1 + NU) * (1 - 2 * NU))


def block(order=1, **physics):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    entry = data["physics"]["stretch"]
    entry["element_order"] = order
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def unit_material(data):
    data["materials"]["rubber"] = {"youngs_modulus": "1 MPa", "poisson_ratio": 0.3}
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a, dtype=float))
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _solid_sha(s):
    return _sha(s.displacement, s.deformation_gradient, s.jacobian, s.first_piola_kirchhoff_stress,
                s.second_piola_kirchhoff_stress, s.cauchy_stress, s.strain_energy_density, s.strain_energy,
                s.applied_force, s.reaction_force, s.residual_force, s.load_factor, s.displacement_history,
                s.strain_energy_history)


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return err.value


def _rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.hyperelasticity3d, "solve_neo_hookean_3d", boom)
    monkeypatch.setattr(galerkin.hyperelasticity3d, "solve_hyperelastic_3d", boom)


def _faces(mesh, tag, quadratic=None):
    faces = np.asarray(mesh.tagged_faces[tag])
    return np.unique(faces if quadratic is None else quadratic.lift_faces(faces))


def _held(mesh, values, quadratic=None):
    out = {}
    for tag, c in ROLLERS.items():
        for n in _faces(mesh, tag, quadratic):
            out[(int(n), c)] = 0.0
    for tag, comps in values.items():
        for c, v in comps.items():
            for n in _faces(mesh, tag, quadratic):
                out[(int(n), c)] = v
    return dict(sorted(out.items()))


@pytest.fixture(scope="module")
def example():
    return run(Document.from_dict(block(2)), verbose=False)


# ----------------------------------------------------------------------------- I1, I2

@pytest.mark.parametrize("order", [1, 2])
def test_i1_the_example_equals_the_direct_engine_call_bit_for_bit(order, example):
    data = block(order)
    result = example if order == 2 else run(Document.from_dict(data), verbose=False)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh) if order == 2 else None
    direct = solve_neo_hookean_3d(
        mesh if quadratic is None else quadratic, youngs_modulus={r: 3e6 for r in mesh.region_names},
        poisson_ratio={r: 0.45 for r in mesh.region_names},
        prescribed_displacement=_held(mesh, {"right": {0: 0.010}}, quadratic), body_force_density=None, traction=None,
        load_steps=10)
    assert _solid_sha(result.solid) == _solid_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_hyperelasticity3d(Document.from_dict(data), back, verbose=False)
    assert _solid_sha(again.solid) == _solid_sha(direct)


def test_a_document_with_a_tiny_displacement_equals_the_direct_engine_call_bit_for_bit():
    data = block(2)
    data["physics"]["stretch"]["prescribed_displacement"]["right"]["x"] = "1e-9 mm"
    document = Document.from_dict(data)
    result = run(document, verbose=False)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh)
    value = document.si["physics"]["stretch"]["prescribed_displacement"]["right"]["x"]
    direct = solve_neo_hookean_3d(
        quadratic, youngs_modulus={r: 3e6 for r in mesh.region_names}, poisson_ratio={r: 0.45 for r in mesh.region_names},
        prescribed_displacement=_held(mesh, {"right": {0: value}}, quadratic), body_force_density=None, traction=None,
        load_steps=10)
    assert value == pytest.approx(1e-12, rel=1e-15)
    assert _solid_sha(result.solid) == _solid_sha(direct)
    assert np.abs(result.solid.first_piola_kirchhoff_stress[:, 0, 0] / (3e6 * 1e-12 / 0.020) - 1).max() <= 1e-9


def in_metres(data):
    comp = data["geometry"]["components"]["block"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    comp["features"][0]["layers"][0]["thickness"] /= 1000
    data["mesh"]["element_size"] = "0.005 m"
    data["physics"]["stretch"]["prescribed_displacement"]["right"]["x"] = "0.01 m"
    return data


def test_i2_the_same_body_in_metres_gives_the_same_fields(example):
    metres = run(Document.from_dict(in_metres(block(2))), verbose=False)
    assert _rel(metres.displacement, example.displacement) <= 1e-10
    assert _rel(metres.stress, example.stress) <= 1e-10
    assert _rel(metres.solid.first_piola_kirchhoff_stress, example.solid.first_piola_kirchhoff_stress) <= 1e-10


# ----------------------------------------------------------------------------- H-A1 to H-A3

def piola(stretches):
    """The Neo-Hookean first Piola-Kirchhoff stress of F = diag(stretches), written here (diagonal entries)."""
    a = np.asarray(stretches, dtype=float)
    j = float(np.prod(a))
    return MU * (a - 1 / a) + LAM * math.log(j) / a


def energy_density(stretches):
    a = np.asarray(stretches, dtype=float)
    j = float(np.prod(a))
    return MU / 2 * (float(np.sum(a * a)) - 3) - MU * math.log(j) + LAM / 2 * math.log(j) ** 2


def lateral(given, free_count):
    """The free stretch b (repeated ``free_count`` times) with zero lateral stress, for fixed stretches ``given``."""
    def p_lateral(b):
        return piola(list(given) + [b] * free_count)[-1]
    return brentq(p_lateral, 0.05, 5.0, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)


def check_homogeneous(result, stretches, order):
    a = np.asarray(stretches, dtype=float)
    F = np.diag(a)
    P = np.diag(piola(a))
    S = np.linalg.solve(F, P)
    sigma = P @ F.T / np.prod(a)
    x = np.asarray(result.node_coordinates)
    u = np.asarray(result.displacement)
    assert np.max(np.abs(u - x * (a - 1))) <= 1e-10 * np.max(np.abs(x * (a - 1)))
    s = result.solid
    scale = np.max(np.abs(P))
    assert np.max(np.abs(np.asarray(s.deformation_gradient) - F)) <= 1e-10 * np.max(np.abs(F))
    assert np.max(np.abs(np.asarray(s.first_piola_kirchhoff_stress) - P)) <= 1e-10 * scale
    assert np.max(np.abs(np.asarray(s.second_piola_kirchhoff_stress) - S)) <= 1e-10 * np.max(np.abs(S))
    assert np.max(np.abs(np.asarray(s.cauchy_stress) - sigma)) <= 1e-10 * np.max(np.abs(sigma))
    assert np.max(np.abs(np.asarray(s.jacobian) - np.prod(a))) <= 1e-10
    w = energy_density(a) * LX * LY * LZ
    assert abs(float(s.strain_energy) - w) <= 1e-10 * abs(w)
    return P


@pytest.mark.parametrize("order", [1, 2])
def test_ha1_a_dead_uniaxial_traction_gives_the_stretches_of_the_law(order):
    t = 4.0e5
    data = unit_material(block(order, prescribed_displacement=None, load_steps=5,
                               traction={"right": [f"{t} Pa", "0 Pa", "0 Pa"]}))
    result = run(Document.from_dict(data), verbose=False)

    def p11(stretch):
        return piola([stretch] + [lateral([stretch], 2)] * 2)[0] - t
    a = brentq(p11, 1.0, 3.0, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
    b = lateral([a], 2)
    check_homogeneous(result, [a, b, b], order)


@pytest.mark.parametrize("order", [1, 2])
def test_ha2_a_stretch_to_1_5_by_displacement_and_its_reaction(order):
    data = unit_material(block(order))
    result = run(Document.from_dict(data), verbose=False)
    b = lateral([1.5], 2)
    P = check_homogeneous(result, [1.5, b, b], order)
    reaction = result.summary()["reaction_force_by_support"]["right"]["values"]
    assert abs(reaction[0] - P[0, 0] * LY * LZ) <= 1e-10 * P[0, 0] * LY * LZ


@pytest.mark.parametrize("order", [1, 2])
def test_ha3_equibiaxial_stretch_and_hydrostatic_compression(order):
    bi = unit_material(block(order, prescribed_displacement={"right": {"x": "6 mm"}, "top": {"y": "3 mm"}}))
    result = run(Document.from_dict(bi), verbose=False)
    c = lateral([1.3, 1.3], 1)
    check_homogeneous(result, [1.3, 1.3, c], order)
    hydro = unit_material(block(order, prescribed_displacement={"right": {"x": "-4 mm"}, "top": {"y": "-2 mm"},
                                                                 "z1": {"z": "-2 mm"}}))
    check_homogeneous(run(Document.from_dict(hydro), verbose=False), [0.8, 0.8, 0.8], order)


# ----------------------------------------------------------------------------- L2

def cantilever(kind, scale):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 8},
            "background": {"material": None},
            "features": [{"name": "beam", "type": "layers", "z0": 0, "layers": [
                {"name": "lower", "thickness": 4, "material": "soft"},
                {"name": "upper", "thickness": 4, "material": "stiff"}]}]}
    materials = {"soft": {"youngs_modulus": "1 MPa", "poisson_ratio": 0.3},
                 "stiff": {"youngs_modulus": "2 MPa", "poisson_ratio": 0.35}}
    t = 40.0 * scale / 1e-3                    # about 1e-3 bending strain at the root at scale 1e-3
    entry = {"type": kind, "supports": {"left": "fixed"},
             "traction": {"right": ["0 Pa", f"{t / 2} Pa", f"{-t} Pa"]},
             "body_force_density": ["0 N/m^3", "0 N/m^3", f"{-t * 20} N/m^3"]}
    return {"openphysics": "0.3", "name": "cantilever", "geometry": {"version": 1, "components": {"beam": comp}},
            "materials": materials, "physics": {"load": entry}, "mesh": {"element_size": "4 mm"}}


def test_l2_small_loads_approach_the_linear_document_at_first_order():
    d = {}
    for scale in (1e-4, 1e-3, 1e-2):
        hyper = run(Document.from_dict(cantilever("mechanics.hyperelasticity3d", scale)), verbose=False)
        linear = run(Document.from_dict(cantilever("mechanics.elasticity3d", scale)), verbose=False)
        u, v = np.asarray(hyper.displacement), np.asarray(linear.displacement)
        d[scale] = float(np.linalg.norm(u - v) / np.linalg.norm(v))
    assert d[1e-4] <= 1e-3, d
    assert 8 <= d[1e-2] / d[1e-3] <= 12.5 and 8 <= d[1e-3] / d[1e-4] <= 12.5, d


# ----------------------------------------------------------------------------- refusals

REFUSED = [
    ("gauge_pressure", {"right": "1 kPa"}, "E-CONTRACT", "nominal traction"),
    ("yield_stress", "1 MPa", "E-CONTRACT", "mechanics.plasticity3d"),
    ("youngs_modulus", "1 MPa", "E-CONTRACT", "materials.<m>"),
    ("force", ["0 N", "0 N", "1 N"], "E-CONTRACT", "point loads"),
    ("absolute_pressure", {"right": "1 bar"}, "E-ABSOLUTE-AS-LOAD", "gauge_pressure"),
    ("plane", "strain", "E-CONTRACT", "2D key"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "no heat"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(block(**{key: value})))
    path = f"physics.stretch.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


VALIDATION = [
    ({"load_steps": 0}, "E-DOMAIN", "physics.stretch.load_steps"),
    ({"load_steps": 201}, "E-DOMAIN", "physics.stretch.load_steps"),
    ({"load_steps": None, "load_factors": [0.5, 0.4, 1]}, "E-DOMAIN", "physics.stretch.load_factors"),
    ({"load_steps": None, "load_factors": [0.5, 0.9]}, "E-DOMAIN", "physics.stretch.load_factors"),
    ({"load_steps": None, "load_factors": [0, 1]}, "E-DOMAIN", "physics.stretch.load_factors"),
    ({"load_factors": [0.5, 1]}, "E-CONTRACT", "physics.stretch.load_factors"),     # with load_steps 10
    ({"supports": None, "prescribed_displacement": None}, "E-KEY-MISSING", "physics.stretch.supports"),
]


@pytest.mark.parametrize("physics,code,path", VALIDATION, ids=[str(i) for i in range(len(VALIDATION))])
def test_documents_out_of_contract_are_refused_before_the_solve(physics, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(block(**physics)).validate())
    assert (err.code, err.path) == (code, path)
    assert str(err).count(path) == 1


def test_a_poisson_ratio_of_one_half_is_refused(no_solve):
    data = block()
    data["materials"]["rubber"]["poisson_ratio"] = 0.5
    err = _refusal(lambda: Document.from_dict(data).validate())
    assert (err.code, err.path) == ("E-DOMAIN", "materials.rubber.poisson_ratio")


def test_absent_load_steps_take_ten_and_given_factors_are_used():
    default = run(Document.from_dict(block(1, load_steps=None)), verbose=False)
    assert len(default.solid.load_factor) == 10 and default.summary()["load_steps"] == 10
    given = run(Document.from_dict(block(1, load_steps=None, load_factors=[0.5, 1])), verbose=False)
    assert list(given.solid.load_factor[-2:]) == [0.5, 1.0] and given.summary()["load_factors"] == [0.5, 1.0]


def test_supports_leaving_a_rigid_motion_are_refused_before_the_solve(no_solve):
    err = _refusal(lambda: run(Document.from_dict(block(supports={"left": "roller"})), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.stretch.supports")


def test_a_history_over_its_bound_is_refused(monkeypatch, no_solve):
    import simcase.mechanics_nonlinear3d as nl
    monkeypatch.setattr(nl, "MAXIMUM_HISTORY_VALUES", 1000)
    err = _refusal(lambda: run(Document.from_dict(block(1)), verbose=False))
    assert (err.code, err.path) == ("E-MESH-COUNT", "physics.stretch.load_steps")


@pytest.mark.parametrize("key,given", [("load_steps", {}), ("load_factors", {"load_steps": None,
                                                                             "load_factors": [0.5, 1]})])
def test_the_engine_convergence_error_is_e_domain_at_the_step_key(key, given, monkeypatch):
    def fail(*args, **kwargs):
        raise HyperelasticConvergenceError("did not converge", load_factor=0.3, displacement=None,
                                           residual_history=())
    monkeypatch.setattr(galerkin.hyperelasticity3d, "solve_neo_hookean_3d", fail)
    err = _refusal(lambda: run(Document.from_dict(block(1, **given)), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", f"physics.stretch.{key}")
    assert "past load factor 0.3 " in str(err)


def test_another_engine_value_error_is_e_contract(monkeypatch):
    def fail(*args, **kwargs):
        raise ValueError("something the engine refuses")
    monkeypatch.setattr(galerkin.hyperelasticity3d, "solve_neo_hookean_3d", fail)
    err = _refusal(lambda: run(Document.from_dict(block(1)), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.stretch")
    assert "something the engine refuses" in str(err)


# ----------------------------------------------------------------------------- saved files, helpers

def test_the_saved_files(example, tmp_path):
    out = example.save(tmp_path / "out")
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "mechanics.hyperelasticity3d-result-v1"
    assert summary["field_layout"] == "hyperelasticity3d-p2-node-tet-regions-v1"
    assert summary["field_units"]["first_piola_kirchhoff_stress"] == "Pa"
    assert summary["field_units"]["volume_ratio"] == "1"
    assert summary["field_time_axes"] == {"displacement": "load_factor", "strain_energy": "load_factor"}
    assert summary["element_order"] == 2 and len(summary["steps"]) == 10
    with np.load(Path(out) / "fields.npz") as z:
        n, t = example.quadratic.num_nodes, example.mesh.num_tets
        assert z["displacement"].shape == (10, n, 3) and z["tetrahedra"].shape == (t, 10)
        assert z["deformation_gradient"].shape == (t, 3, 3)
        assert np.array_equal(z["displacement"][-1], example.displacement)


def _pressed_bar(**physics):
    """The example's block, 20 mm long and 5 mm thick, pressed to 0.6 of its length between two clamped ends."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    box = data["geometry"]["components"]["block"]
    box["domain"].update(ymax=5, zmax=5)
    box["features"][0]["layers"][0]["thickness"] = 5
    data["physics"]["stretch"].update(supports={"left": "fixed"}, load_steps=4,
                                      prescribed_displacement={"right": {"x": "-8 mm", "y": "0 mm", "z": "0 mm"}}, **physics)
    return Document.from_dict(data)


def test_a_bar_pressed_past_its_buckling_load_is_told_once(example, monkeypatch):
    code = "W-UNSTABLE-EQUILIBRIUM"
    with pytest.warns(galerkin.hyperelasticity3d.UnstableEquilibriumWarning):
        pressed = run(_pressed_bar(), verbose=False)
    told, = [d for d in pressed.doc.diagnostics if d.code == code]
    assert told.path == "physics.stretch" and "not stable" in told.message
    assert not [d for d in pressed.doc.diagnostics if d.code == "W-ENGINE"]
    assert pressed.summary()["equilibrium_stability"] == "unstable"
    assert example.summary()["equilibrium_stability"] == "stable"
    assert code not in {d.code for d in example.doc.diagnostics}
    monkeypatch.setattr(galerkin.hyperelasticity3d, "negative_eigenvalues", lambda matrix, order=None: (None, "no room"))
    unknown = run(_pressed_bar(), verbose=False)
    assert unknown.summary()["equilibrium_stability"] == "not checked"
    assert unknown.summary()["equilibrium_stability_unknown"] == "no room"
    assert "equilibrium_stability_unknown" not in pressed.summary()
    assert "stability not checked: no room" in str(unknown.log) and "stability" not in str(pressed.log)
    assert code not in {d.code for d in unknown.doc.diagnostics}
    np.testing.assert_array_equal(unknown.displacement, pressed.displacement)


def test_the_helpers_answer_as_run_and_refuse_other_types():
    data = block(1)
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert hyperelasticity3d_supports(data, back) == {"left": ("x",), "bottom": ("y",), "z0": ("z",),
                                                     "right": ("x",)}
    assert check_hyperelasticity3d(data, back) is None
    other = copy.deepcopy(data)
    other["physics"]["stretch"] = {"type": "mechanics.elasticity3d", "supports": {"left": "fixed"}}
    for fn in (hyperelasticity3d_supports, check_hyperelasticity3d):
        err = _refusal(lambda fn=fn: fn(other, back))
        assert err.code == "E-CONTRACT" and "mechanics.hyperelasticity3d document" in str(err)


# ----------------------------------------------------------------------------- the model key (H in the registration)

R_MR = 0.3
OGDEN_TERMS = ((1.0, 1.3), (0.0019, 5.0), (-0.0159, -2.0))
MODELS = {"mooney_rivlin": ({"type": "mooney_rivlin", "c01_fraction": R_MR}, MooneyRivlin(c01_fraction=R_MR)),
          "ogden": ({"type": "ogden", "terms": [{"weight": m, "exponent": a} for m, a in OGDEN_TERMS]},
                    Ogden(OGDEN_TERMS))}


def mooney_rivlin_law(mu, lam, r):
    """The compressible Mooney-Rivlin law in principal stretches, written here: (P_i, W) of F = diag(stretches)."""
    c10, c01 = (1 - r) * mu / 2, r * mu / 2
    lam_v = lam - 4 * c01

    def law(stretches):
        a = np.asarray(stretches, dtype=float)
        j = float(np.prod(a))
        i1 = float(np.sum(a * a))
        i2 = float(a[0] ** 2 * a[1] ** 2 + a[1] ** 2 * a[2] ** 2 + a[2] ** 2 * a[0] ** 2)
        p = (2 * c10 * a + 2 * c01 * a * (i1 - a * a) - 2 * (c10 + 2 * c01) / a + lam_v * math.log(j) / a)
        w = c10 * (i1 - 3) + c01 * (i2 - 3) - 2 * (c10 + 2 * c01) * math.log(j) + lam_v / 2 * math.log(j) ** 2
        return p, w
    return law


def ogden_law(mu, lam, terms):
    """The compressible Ogden law in principal stretches, written here: mu_p = 2 m_p mu / sum(m_q a_q)."""
    scale = 2 / sum(m * a for m, a in terms)
    moduli = [(scale * m * mu, a) for m, a in terms]
    total = sum(mp for mp, _ in moduli)

    def law(stretches):
        s_ = np.asarray(stretches, dtype=float)
        j = float(np.prod(s_))
        p = sum(mp * s_ ** (a - 1) for mp, a in moduli) - total / s_ + lam * math.log(j) / s_
        w = (sum(mp / a * (float(np.sum(s_ ** a)) - 3) for mp, a in moduli) - total * math.log(j)
             + lam / 2 * math.log(j) ** 2)
        return p, w
    return law


LAWS = {"mooney_rivlin": mooney_rivlin_law(MU, LAM, R_MR), "ogden": ogden_law(MU, LAM, OGDEN_TERMS)}


def lateral_of(law, given, free_count):
    def p_lateral(b):
        return law(list(given) + [b] * free_count)[0][-1]
    return brentq(p_lateral, 0.05, 5.0, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)


def check_homogeneous_law(result, law, stretches):
    a = np.asarray(stretches, dtype=float)
    F = np.diag(a)
    p, w = law(a)
    P = np.diag(p)
    S = np.linalg.solve(F, P)
    sigma = P @ F.T / np.prod(a)
    x = np.asarray(result.node_coordinates)
    u = np.asarray(result.displacement)
    assert np.max(np.abs(u - x * (a - 1))) <= 1e-10 * np.max(np.abs(x * (a - 1)))
    s = result.solid
    assert np.max(np.abs(np.asarray(s.deformation_gradient) - F)) <= 1e-10 * np.max(np.abs(F))
    assert np.max(np.abs(np.asarray(s.first_piola_kirchhoff_stress) - P)) <= 1e-10 * np.max(np.abs(P))
    assert np.max(np.abs(np.asarray(s.second_piola_kirchhoff_stress) - S)) <= 1e-10 * np.max(np.abs(S))
    assert np.max(np.abs(np.asarray(s.cauchy_stress) - sigma)) <= 1e-10 * np.max(np.abs(sigma))
    assert np.max(np.abs(np.asarray(s.jacobian) - np.prod(a))) <= 1e-10
    total = w * LX * LY * LZ
    assert abs(float(s.strain_energy) - total) <= 1e-10 * abs(total)
    return P


def with_model(data, kind):
    data["physics"]["stretch"]["model"] = copy.deepcopy(MODELS[kind][0])
    return data


@pytest.mark.parametrize("kind", list(MODELS))
@pytest.mark.parametrize("order", [1, 2])
def test_hi1_a_model_document_equals_the_direct_engine_call_bit_for_bit(kind, order):
    data = with_model(block(order), kind)
    result = run(Document.from_dict(data), verbose=False)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh) if order == 2 else None
    direct = solve_hyperelastic_3d(
        mesh if quadratic is None else quadratic, youngs_modulus={r: 3e6 for r in mesh.region_names},
        poisson_ratio={r: 0.45 for r in mesh.region_names},
        prescribed_displacement=_held(mesh, {"right": {0: 0.010}}, quadratic), model=MODELS[kind][1],
        body_force_density=None, traction=None, load_steps=10)
    assert _solid_sha(result.solid) == _solid_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_hyperelasticity3d(Document.from_dict(data), back, verbose=False)
    assert _solid_sha(again.solid) == _solid_sha(direct)


def test_hi0_neo_hookean_given_equals_the_key_absent(example):
    data = block(2)
    data["physics"]["stretch"]["model"] = {"type": "neo_hookean"}
    given = run(Document.from_dict(data), verbose=False)
    a, b = given.arrays(), example.arrays()
    assert a.keys() == b.keys() and all(_sha(a[k]) == _sha(b[k]) for k in a)
    assert given.summary()["model"] == {"type": "neo_hookean"} and "model" not in example.summary()


@pytest.mark.parametrize("kind", list(MODELS))
@pytest.mark.parametrize("order", [1, 2])
def test_ha_model_homogeneous_states_follow_the_principal_stretch_law(kind, order):
    law = LAWS[kind]
    t = 4.0e5
    data = with_model(unit_material(block(order, prescribed_displacement=None, load_steps=5,
                                          traction={"right": [f"{t} Pa", "0 Pa", "0 Pa"]})), kind)

    def p11(stretch):
        return law([stretch] + [lateral_of(law, [stretch], 2)] * 2)[0][0] - t
    a = brentq(p11, 1.0, 3.0, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
    b = lateral_of(law, [a], 2)
    check_homogeneous_law(run(Document.from_dict(data), verbose=False), law, [a, b, b])

    stretched = run(Document.from_dict(with_model(unit_material(block(order)), kind)), verbose=False)
    b = lateral_of(law, [1.5], 2)
    P = check_homogeneous_law(stretched, law, [1.5, b, b])
    reaction = stretched.summary()["reaction_force_by_support"]["right"]["values"]
    assert abs(reaction[0] - P[0, 0] * LY * LZ) <= 1e-10 * P[0, 0] * LY * LZ

    bi = with_model(unit_material(block(order, prescribed_displacement={"right": {"x": "6 mm"}, "top": {"y": "3 mm"}})),
                    kind)
    check_homogeneous_law(run(Document.from_dict(bi), verbose=False), law, [1.3, 1.3, lateral_of(law, [1.3, 1.3], 1)])
    hydro = with_model(unit_material(block(order, prescribed_displacement={
        "right": {"x": "-4 mm"}, "top": {"y": "-2 mm"}, "z1": {"z": "-2 mm"}})), kind)
    check_homogeneous_law(run(Document.from_dict(hydro), verbose=False), law, [0.8, 0.8, 0.8])


def test_hl1_the_neo_hookean_limits_of_the_models(example):
    data = block(2)
    data["physics"]["stretch"]["model"] = {"type": "mooney_rivlin", "c01_fraction": 0}
    zero = run(Document.from_dict(data), verbose=False)
    assert _rel(zero.displacement, example.displacement) <= 1e-12
    data["physics"]["stretch"]["model"] = {"type": "ogden", "terms": [{"weight": 1, "exponent": 2}]}
    one = run(Document.from_dict(data), verbose=False)
    assert _rel(one.displacement, example.displacement) <= 1e-9


MODEL_REFUSALS = [
    ({"type": "arruda_boyce"}, "E-VALUE-FORM", "physics.stretch.model.type", "is not one of"),
    ({"type": "mooney_rivlin"}, "E-KEY-MISSING", "physics.stretch.model.c01_fraction", "needs c01_fraction"),
    ({"type": "ogden"}, "E-KEY-MISSING", "physics.stretch.model.terms", "needs terms"),
    ({"type": "mooney_rivlin", "c01_fraction": 1.5}, "E-DOMAIN", "physics.stretch.model.c01_fraction", "<= 1"),
    ({"type": "mooney_rivlin", "c01_fraction": -0.1}, "E-DOMAIN", "physics.stretch.model.c01_fraction", ">= 0"),
    ({"type": "mooney_rivlin", "c01_fraction": 0.9}, "E-DOMAIN", "physics.stretch.model.c01_fraction",
     "rubber has 0.3"),
    ({"type": "ogden", "terms": []}, "E-DOMAIN", "physics.stretch.model.terms", "1 to 6 terms"),
    ({"type": "ogden", "terms": [{"weight": 1, "exponent": 2}] * 7}, "E-DOMAIN", "physics.stretch.model.terms",
     "1 to 6 terms"),
    ({"type": "ogden", "terms": [{"weight": 1, "exponent": 2}, {"weight": 1, "exponent": 0}]}, "E-DOMAIN",
     "physics.stretch.model.terms[1]", "nonzero exponent"),
    ({"type": "ogden", "terms": [{"weight": -1, "exponent": 2}]}, "E-DOMAIN", "physics.stretch.model.terms[0]",
     "weight × exponent > 0"),
    ({"type": "ogden", "terms": [{"weight": 1, "exponent": 2}], "c01_fraction": 0.3}, "E-CONTRACT",
     "physics.stretch.model.c01_fraction", "belongs to the mooney_rivlin model"),
    ({"type": "mooney_rivlin", "c01_fraction": 0.3, "terms": [{"weight": 1, "exponent": 2}]}, "E-CONTRACT",
     "physics.stretch.model.terms", "belongs to the ogden model"),
    ({"type": "neo_hookean", "c01_fraction": 0.3}, "E-CONTRACT", "physics.stretch.model.c01_fraction",
     "the neo_hookean model does not take it"),
]


@pytest.mark.parametrize("model,code,path,words", MODEL_REFUSALS, ids=[str(i) for i in range(len(MODEL_REFUSALS))])
def test_hr_model_refusals_by_name_before_meshing(model, code, path, words, no_solve, monkeypatch):
    import simcase.thermal3d as t3

    def no_mesh(*args, **kwargs):
        raise AssertionError("a mesh was built")
    monkeypatch.setattr(t3, "build", no_mesh)
    data = unit_material(block(1))
    data["physics"]["stretch"]["model"] = model
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


def test_hx_explain_fix_and_the_saved_summary(tmp_path, capsys):
    from simcase.cli import main
    data = with_model(block(1), "mooney_rivlin")
    data["physics"]["stretch"]["model"]["c01_fraction"] = "0.3"
    path = tmp_path / "model.json"
    path.write_text(json.dumps(data, indent=1), encoding="utf-8")
    assert main(["fix", "--in-place", str(path)]) == 0
    fixed = json.loads(path.read_text(encoding="utf-8"))
    assert fixed["physics"]["stretch"]["model"]["c01_fraction"] == 0.3
    capsys.readouterr()
    ogden = with_model(block(1), "ogden")
    opath = tmp_path / "ogden.json"
    opath.write_text(json.dumps(ogden), encoding="utf-8")
    assert main(["explain", "--json", str(opath)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    # explain lists the quantity inputs, then the enum inputs (since 2026-12-20, the registered fix of H-X: model.type
    # was not a row), then the defaults
    assert rows["physics.stretch.model.type"]["value"] == "ogden" and rows["physics.stretch.model.type"]["kind"] == "enum"
    for k, (m, a) in enumerate(OGDEN_TERMS):
        assert rows[f"physics.stretch.model.terms[{k}].weight"]["value"] == m
        assert rows[f"physics.stretch.model.terms[{k}].exponent"]["value"] == a
    assert main(["explain", "--json", str(path)]) == 0
    rows = {r["path"]: r for r in json.loads(capsys.readouterr().out)}
    assert rows["physics.stretch.model.c01_fraction"]["value"] == 0.3
    by_fix = run(Document.from_dict(fixed), verbose=False)
    written = run(Document.from_dict(with_model(block(1), "mooney_rivlin")), verbose=False)
    assert _solid_sha(by_fix.solid) == _solid_sha(written.solid)
    out = Path(written.save(tmp_path / "out"))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["model"] == {"type": "mooney_rivlin", "c01_fraction": 0.3}
    assert "Mooney-Rivlin (c01_fraction 0.3)" in written.doc.summary()
