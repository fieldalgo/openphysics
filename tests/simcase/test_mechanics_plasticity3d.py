# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.plasticity3d``: small-strain J2 plasticity of a 3d component along a path of load factors.

The type connects a document to ``galerkin.plasticity3d.solve_j2_plasticity_3d``, whose physics its own tests
check. Checks registered before the implementation (2026-12-19):

- I1: the shipped example through ``simcase.run`` against the engine called by this test on the same mesh with
  arguments it builds itself (P1 and ten-node): SHA-256 of every array equal; also ``solve_plasticity3d`` on the
  ``mesh3d_from_arrays`` read-back.
- I2: the same body in mm and in m: displacement and stress within 1e-10 relative.
- P-A1 to P-A4: homogeneous states against return mappings written here (uniaxial cycle with combined hardening,
  biaxial with perfect plasticity, hydrostatic, force control), 1e-10 relative.
- L1: below yield, the same cantilever as a ``mechanics.elasticity3d`` document (P1) and as the linear ten-node
  solve (P2), within 1e-8.
- Refusals before the solve (code and path), the engine's refusals mapped, saved files and helpers.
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

import galerkin.plasticity3d  # noqa: E402
from galerkin import QuadraticMesh3D  # noqa: E402
from galerkin.elasticity3d import solve_elasticity_3d  # noqa: E402
from galerkin.plasticity3d import solve_j2_plasticity_3d  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_plasticity3d, mesh3d_from_arrays,  # noqa: E402
                     mesh3d_to_arrays, plasticity3d_supports, run, solve_plasticity3d)

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "plasticity_bar_cycle.json"
E, NU, SY, HI, HK = 200e9, 0.3, 250e6, 10e9, 5e9
L = 0.040                                    # the bar's length along x, m
AREA = 0.010 * 0.010
EPS_Y = SY / E
FACTORS = [0.25, 0.5, 0.75, 1, 0.5, 0, -0.5, -1, 0]
ROLLERS = {"left": 0, "bottom": 1, "z0": 2}


def bar(**physics):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    entry = data["physics"]["cycle"]
    for key, value in physics.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def material(data, **values):
    spec = data["materials"]["steel"]
    for key, value in values.items():
        if value is None:
            spec.pop(key, None)
        else:
            spec[key] = value
    return data


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        a = np.ascontiguousarray(np.asarray(a, dtype=float))
        h.update(str(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _solid_sha(s):
    return _sha(s.displacement, s.strain, s.stress, s.plastic_strain, s.back_stress, s.equivalent_plastic_strain,
                s.applied_force, s.reaction_force, s.residual_force, s.load_factor, s.displacement_history,
                s.equivalent_plastic_strain_history, s.reaction_force_history)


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
    monkeypatch.setattr(galerkin.plasticity3d, "solve_j2_plasticity_3d", boom)


def _faces(mesh, tag, quadratic=None):
    faces = np.asarray(mesh.tagged_faces[tag])
    return np.unique(faces if quadratic is None else quadratic.lift_faces(faces))


def _held(mesh, values, quadratic=None):
    """{(node, c): value}: rollers of ``ROLLERS`` (0) and ``values`` ({tag: {c: m}}), sorted."""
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
    return run(Document.from_dict(bar()), verbose=False)


# ----------------------------------------------------------------------------- I1, I2

@pytest.mark.parametrize("order", [1, 2])
def test_i1_the_example_equals_the_direct_engine_call_bit_for_bit(order, example):
    data = bar(element_order=order) if order == 2 else bar()
    result = example if order == 1 else run(Document.from_dict(data), verbose=False)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh) if order == 2 else None
    direct = solve_j2_plasticity_3d(
        mesh if quadratic is None else quadratic,
        youngs_modulus={r: E for r in mesh.region_names}, poisson_ratio={r: NU for r in mesh.region_names},
        yield_stress={r: SY for r in mesh.region_names}, isotropic_hardening_modulus={r: HI for r in mesh.region_names},
        kinematic_hardening_modulus={r: HK for r in mesh.region_names},
        prescribed_displacement=_held(mesh, {"right": {0: 0.2e-3}}, quadratic), load_factors=[float(f) for f in FACTORS],
        body_force_density=None, traction=None)
    assert _solid_sha(result.solid) == _solid_sha(direct)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    again = solve_plasticity3d(Document.from_dict(data), back, verbose=False)
    assert _solid_sha(again.solid) == _solid_sha(direct)


def in_metres(data):
    comp = data["geometry"]["components"]["bar"]
    comp["length_unit"] = "m"
    comp["domain"] = {k: v / 1000 for k, v in comp["domain"].items()}
    comp["features"][0]["layers"][0]["thickness"] /= 1000
    data["mesh"]["element_size"] = "0.005 m"
    data["physics"]["cycle"]["prescribed_displacement"]["right"]["x"] = "0.0002 m"
    return data


def test_i2_the_same_body_in_metres_gives_the_same_fields(example):
    metres = run(Document.from_dict(in_metres(bar())), verbose=False)
    assert _rel(metres.displacement, example.displacement) <= 1e-10
    assert _rel(metres.stress, example.stress) <= 1e-10
    assert _rel(metres.plastic_strain, example.plastic_strain) <= 1e-10


# ----------------------------------------------------------------------------- P-A1 to P-A4

def uniaxial(strains, h_iso, h_kin):
    """The bilinear uniaxial law with linear isotropic and kinematic (Prager) hardening, strain driven, one backward
    Euler step per value: [(stress, plastic strain, back stress beta, equivalent plastic strain)]."""
    ep = beta = ebar = 0.0
    out = []
    for eps in strains:
        xi = E * (eps - ep) - beta
        f = abs(xi) - (SY + h_iso * ebar)
        if f > 0:
            d = f / (E + h_iso + h_kin) * math.copysign(1.0, xi)
            ep, beta, ebar = ep + d, beta + h_kin * d, ebar + abs(d)
        out.append((E * (eps - ep), ep, beta, ebar))
    return out


def _tensors(rows):
    """Per row of ``uniaxial``: the uniaxial stress, plastic strain and back stress tensors (back stress
    (2/3) H_kin eps_p: deviatoric, its xx entry 2/3 of beta)."""
    sig = np.zeros((len(rows), 3, 3))
    epl = np.zeros((len(rows), 3, 3))
    back = np.zeros((len(rows), 3, 3))
    for k, (s, ep, beta, _e) in enumerate(rows):
        sig[k, 0, 0] = s
        epl[k] = np.diag([ep, -ep / 2, -ep / 2])
        back[k] = np.diag([2 * beta / 3, -beta / 3, -beta / 3])
    return sig, epl, back


@pytest.mark.parametrize("order", [1, 2])
def test_pa1_the_uniaxial_cycle_follows_the_bilinear_law_with_combined_hardening(order):
    path = [4 * t for t in (0.25, 0.5, 0.75, 1)] + [4 - t for t in (1, 2, 3, 4)] + [-t for t in (1, 2, 3, 4)] \
        + [-4 + t for t in (1, 2, 3, 4)]                    # 0 -> 4 eps_y -> 0 -> -4 eps_y -> 0 in 16 factors
    data = bar(load_factors={"values": [t / 4 for t in path]}, prescribed_displacement={"right": {"x": "0.2 mm"}})
    if order == 2:
        data["physics"]["cycle"]["element_order"] = 2
    result = run(Document.from_dict(data), verbose=False)
    s = result.solid
    rows = uniaxial([t * EPS_Y for t in path], HI, HK)
    sig, epl, back = _tensors(rows)
    assert len(s.load_factor) == 16
    assert np.max(np.abs(np.asarray(s.stress) - sig[-1])) <= 1e-10 * SY
    assert np.max(np.abs(np.asarray(s.plastic_strain) - epl[-1])) <= 1e-10 * max(abs(rows[-1][1]), EPS_Y)
    assert np.max(np.abs(np.asarray(s.back_stress) - back[-1])) <= 1e-10 * SY
    ebar = np.array([r[3] for r in rows])
    assert np.max(np.abs(np.asarray(s.equivalent_plastic_strain_history) - ebar[:, None])) <= 1e-10 * ebar.max()
    forces = [result.summary()["steps"][k]["reaction_force_by_support"]["right"]["values"][0] for k in range(16)]
    stresses = np.array([r[0] for r in rows])
    assert np.max(np.abs(np.array(forces) - stresses * AREA)) <= 1e-10 * SY * AREA


def return_map_3d(strain, ep):
    """Perfect-plasticity radial return in 3D written here: (stress, new plastic strain)."""
    lam, mu = E * NU / ((1 + NU) * (1 - 2 * NU)), E / (2 * (1 + NU))
    ee = strain - ep
    trial = lam * np.trace(ee) * np.eye(3) + 2 * mu * ee
    s = trial - np.trace(trial) / 3 * np.eye(3)
    norm = np.linalg.norm(s)
    radius = math.sqrt(2 / 3) * SY
    if norm > radius:
        dgamma = (norm - radius) / (2 * mu)
        ep = ep + dgamma * s / norm
        ee = strain - ep
    return lam * np.trace(ee) * np.eye(3) + 2 * mu * ee, ep


def test_pa2_biaxial_loading_with_perfect_plasticity_matches_a_3d_radial_return():
    factors = [0.2, 0.4, 0.6, 0.8, 1.0, 0.5, 0.0]
    ex, ey = 3 * EPS_Y, -1.5 * EPS_Y
    data = material(bar(load_factors={"values": factors},
                        prescribed_displacement={"right": {"x": f"{ex * 40} mm"}, "top": {"y": f"{ey * 10} mm"}}),
                    isotropic_hardening_modulus=None, kinematic_hardening_modulus=None)
    result = run(Document.from_dict(data), verbose=False)
    ep = np.zeros((3, 3))
    for k, lf in enumerate(factors):
        def sigma_zz(ez, ep=ep, lf=lf):
            return return_map_3d(np.diag([ex * lf, ey * lf, ez]), ep)[0][2, 2]
        ez = brentq(sigma_zz, -1e-1, 1e-1, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
        sig, ep = return_map_3d(np.diag([ex * lf, ey * lf, ez]), ep)
    s = result.solid
    assert np.max(np.abs(np.asarray(s.stress) - sig)) <= 1e-10 * SY
    assert np.max(np.abs(np.asarray(s.plastic_strain) - ep)) <= 1e-10 * np.max(np.abs(ep))
    assert np.max(np.asarray(s.equivalent_plastic_strain)) > 0


def test_pa3_hydrostatic_strain_stays_elastic_with_stress_3k_eps():
    eps = 4 * EPS_Y
    data = bar(load_factors={"values": [0.5, 1.0]}, prescribed_displacement={
        "right": {"x": f"{eps * 40} mm"}, "top": {"y": f"{eps * 10} mm"}, "z1": {"z": f"{eps * 10} mm"}})
    result = run(Document.from_dict(data), verbose=False)
    s = result.solid
    assert np.max(np.abs(np.asarray(s.plastic_strain))) <= 1e-14 * eps
    bulk = E / (3 * (1 - 2 * NU))
    assert np.max(np.abs(np.asarray(s.stress) - 3 * bulk * eps * np.eye(3))) <= 1e-10 * 3 * bulk * eps


def test_pa4_force_control_follows_the_bilinear_law_and_leaves_the_permanent_set():
    factors = [0.5, 0.75, 1.0, 0.5, 0.0]
    peak = 1.5 * SY
    data = material(bar(load_factors={"values": factors}, prescribed_displacement=None,
                        traction={"right": [f"{peak / 1e6} MPa", "0 MPa", "0 MPa"]}), kinematic_hardening_modulus=None)
    result = run(Document.from_dict(data), verbose=False)
    ep = ebar = 0.0
    for lf in factors:                         # stress driven: sigma = lf * peak; isotropic hardening only
        sigma = lf * peak
        f = abs(sigma) - (SY + HI * ebar)
        if f > 0:
            d = f / HI * math.copysign(1.0, sigma)
            ep, ebar = ep + d, ebar + abs(d)
    strain = 0.0 / E + ep                      # the last factor is 0
    mesh = result.mesh
    right = _faces(mesh, "right")
    u = np.asarray(result.displacement)
    assert np.max(np.abs(u[right, 0] - strain * L)) <= 1e-10 * abs(strain * L)
    peak_u = np.asarray(result.solid.displacement_history)[2]
    assert np.max(np.abs(peak_u[right, 0] - (peak / E + ep) * L)) <= 1e-10 * (peak / E + ep) * L


# ----------------------------------------------------------------------------- L1

def cantilever(kind, element_order=None, **material_values):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 60, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 8},
            "background": {"material": None},
            "features": [{"name": "beam", "type": "layers", "z0": 0, "layers": [
                {"name": "lower", "thickness": 4, "material": "steel"},
                {"name": "upper", "thickness": 4, "material": "brass"}]}]}
    materials = {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3},
                 "brass": {"youngs_modulus": "100 GPa", "poisson_ratio": 0.34}}
    entry = {"type": kind, "supports": {"left": "fixed"}, "traction": {"right": ["0 MPa", "0.5 MPa", "-1 MPa"]},
             "body_force_density": ["0 N/m^3", "0 N/m^3", "-80000 N/m^3"]}
    if kind == "mechanics.plasticity3d":
        for m in materials.values():
            m.update(yield_stress="1e6 GPa", **material_values)
        entry["load_factors"] = [1]
        if element_order:
            entry["element_order"] = element_order
    return {"openphysics": "0.3", "name": "cantilever", "geometry": {"version": 1, "components": {"beam": comp}},
            "materials": materials, "physics": {"load": entry}, "mesh": {"element_size": "4 mm"}}


def test_l1_below_yield_the_p1_solve_is_the_linear_elastic_document():
    plastic = run(Document.from_dict(cantilever("mechanics.plasticity3d")), verbose=False)
    elastic = run(Document.from_dict(cantilever("mechanics.elasticity3d")), verbose=False)
    assert np.max(np.asarray(plastic.solid.equivalent_plastic_strain)) == 0
    assert _rel(plastic.displacement, elastic.displacement) <= 1e-8
    assert _rel(plastic.stress, elastic.stress) <= 1e-8


def test_l1_below_yield_the_ten_node_solve_is_the_linear_ten_node_solve():
    data = cantilever("mechanics.plasticity3d", element_order=2)
    plastic = run(Document.from_dict(data), verbose=False)
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh)
    held = {(int(n), c): 0.0 for n in _faces(mesh, "left", quadratic) for c in range(3)}
    assert sorted(mesh.region_names) == ["brass", "steel"]
    young, poisson = {"steel": 200e9, "brass": 100e9}, {"steel": 0.3, "brass": 0.34}
    linear = solve_elasticity_3d(quadratic, youngs_modulus=young, poisson_ratio=poisson, prescribed_displacement=held,
                                 traction={"right": [0.0, 0.5e6, -1e6]}, body_force_density=[0.0, 0.0, -80000.0])
    assert _rel(plastic.displacement, linear.displacement) <= 1e-8
    assert _rel(plastic.stress, linear.stress) <= 1e-8


# ----------------------------------------------------------------------------- refusals

REFUSED = [
    ("force", ["0 N", "0 N", "1 N"], "E-CONTRACT", "point loads"),
    ("gravitational_acceleration", ["0 m/s^2", "0 m/s^2", "-9.8 m/s^2"], "E-CONTRACT", "body_force_density"),
    ("absolute_pressure", {"right": "1 bar"}, "E-ABSOLUTE-AS-LOAD", "gauge_pressure"),
    ("plane", "strain", "E-CONTRACT", "2D key"),
    ("yield_stress", "250 MPa", "E-CONTRACT", "materials.<m>"),
    ("youngs_modulus", "200 GPa", "E-CONTRACT", "materials.<m>"),
    ("curved_faces", {"right": "x"}, "E-CONTRACT", "curved faces"),
    ("stress_free_temperature", "293.15 K", "E-CONTRACT", "no heat"),
    ("convection", {}, "E-CONTRACT", "no heat"),
]


@pytest.mark.parametrize("key,value,code,words", REFUSED, ids=[r[0] for r in REFUSED])
def test_keys_the_type_does_not_take_are_refused_by_name(key, value, code, words, no_solve):
    err = _refusal(lambda: Document.from_dict(bar(**{key: value})))
    path = f"physics.cycle.{key}"
    assert (err.code, err.path) == (code, path)
    assert words in str(err) and str(err).count(path) == 1


VALIDATION = [
    ({"load_factors": None}, "E-KEY-MISSING", "physics.cycle.load_factors"),
    ({"load_factors": {"values": [0.5] * 201}}, "E-DOMAIN", "physics.cycle.load_factors"),
    ({"supports": None, "prescribed_displacement": None}, "E-KEY-MISSING", "physics.cycle.supports"),
    ({"prescribed_displacement": {"right": {}}}, "E-KEY-MISSING", "physics.cycle.prescribed_displacement.right"),
    ({"prescribed_displacement": {"left": {"x": "1 mm"}}}, "E-CONTRACT", "physics.cycle.prescribed_displacement.left"),
    ({"prescribed_displacement": {"inside": {"x": "1 mm"}}}, "E-SELECTION-UNKNOWN",
     "physics.cycle.prescribed_displacement.inside"),
    ({"element_order": 3}, None, "physics.cycle.element_order"),
    ({"traction": {"right": ["1 MPa", "0 MPa"]}}, "E-VALUE-FORM", "physics.cycle.traction.right"),
]


@pytest.mark.parametrize("physics,code,path", VALIDATION, ids=[v[2].split(".")[-1] + str(i)
                                                                for i, v in enumerate(VALIDATION)])
def test_documents_out_of_contract_are_refused_before_the_solve(physics, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(bar(**physics)).validate())
    assert err.path == path and (code is None or err.code == code)
    assert str(err).count(path) == 1


@pytest.mark.parametrize("values,code,path", [
    ({"yield_stress": "0 MPa"}, "E-DOMAIN", "materials.steel.yield_stress"),
    ({"isotropic_hardening_modulus": "-1 GPa"}, "E-DOMAIN", "materials.steel.isotropic_hardening_modulus"),
    ({"yield_stress": None}, "E-PROPERTY-MISSING", "materials.steel.yield_stress"),
    ({"poisson_ratio": 0.5}, "E-DOMAIN", "materials.steel.poisson_ratio"),
])
def test_material_values_out_of_range_are_refused(values, code, path, no_solve):
    err = _refusal(lambda: Document.from_dict(material(bar(), **values)).validate())
    assert (err.code, err.path) == (code, path)


def test_an_absent_hardening_modulus_is_zero_and_reported_in_the_summary(example):
    result = run(Document.from_dict(material(bar(), kinematic_hardening_modulus=None)), verbose=False)
    assert result.summary()["hardening_taken_as_zero"] == {"steel": ["kinematic_hardening_modulus"]}
    assert example.summary()["hardening_taken_as_zero"] == {}


def test_two_names_setting_one_node_to_different_values_are_refused_before_the_solve(no_solve):
    data = bar(prescribed_displacement={"right": {"x": "0.2 mm"}, "top": {"x": "0.1 mm"}})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.cycle.prescribed_displacement.top")
    assert "'right'" in str(err)


def test_names_that_agree_where_they_meet_are_taken_once():
    data = bar(prescribed_displacement={"right": {"x": "0.2 mm"}, "top": {"y": "0 mm"}}, load_factors=[1])
    supports = plasticity3d_supports(data, build_thermal3d_mesh(data))
    assert supports == {"left": ("x",), "bottom": ("y",), "z0": ("z",), "right": ("x",), "top": ("y",)}


def test_supports_leaving_a_rigid_motion_are_refused_before_the_solve(no_solve):
    err = _refusal(lambda: run(Document.from_dict(bar(supports={"left": "roller"})), verbose=False))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.cycle.supports")


def test_a_load_on_a_prescribed_component_is_refused_before_the_solve(no_solve):
    data = bar(traction={"right": ["1 MPa", "0 MPa", "0 MPa"]})
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert err.path == "physics.cycle.traction.right" and "'right' holds" in str(err)


def test_a_mesh_over_the_size_bound_is_refused(monkeypatch, no_solve):
    import simcase.mechanics3d as m3
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS", 30)
    err = _refusal(lambda: run(Document.from_dict(bar()), verbose=False))
    assert (err.code, err.path) == ("E-MESH-COUNT", "mesh.element_size")


def test_a_history_over_its_bound_is_refused(monkeypatch, no_solve):
    import simcase.mechanics_nonlinear3d as nl
    monkeypatch.setattr(nl, "MAXIMUM_HISTORY_VALUES", 1000)
    err = _refusal(lambda: run(Document.from_dict(bar()), verbose=False))
    assert (err.code, err.path) == ("E-MESH-COUNT", "physics.cycle.load_factors")


def test_a_load_past_the_perfectly_plastic_limit_is_e_domain_at_load_factors():
    data = material(bar(prescribed_displacement=None, load_factors={"values": [0.5, 1.0]},
                        traction={"right": ["300 MPa", "0 MPa", "0 MPa"]}),
                    isotropic_hardening_modulus=None, kinematic_hardening_modulus=None)
    err = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.cycle.load_factors")
    # galerkin's Newton test no longer accepts a diverged state past the limit load factor 5/6: its halving ends
    # in PlasticityConvergenceError, and the factor named is the last one accepted on the way, 0.5 or a halved
    # increment above it (0.833 measured on Linux with the SkylakeX and Haswell kernels)
    import re
    named = float(re.search(r"past load factor (\S+) ", str(err)).group(1))
    assert 0.5 <= named < 1.0


# ----------------------------------------------------------------------------- saved files, helpers

def test_the_saved_files(example, tmp_path):
    out = example.save(tmp_path / "out")
    names = sorted(p.name for p in Path(out).iterdir())
    assert names == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((Path(out) / "summary.json").read_text(encoding="utf-8"))
    assert summary["result_format"] == "mechanics.plasticity3d-result-v1"
    assert summary["field_layout"] == "plasticity3d-p1-node-tet-regions-v1"
    assert summary["field_units"]["equivalent_plastic_strain"] == "1"
    assert summary["field_units"]["back_stress"] == "Pa"
    assert summary["field_time_axes"] == {"displacement": "load_factor", "reaction_force": "load_factor",
                                          "equivalent_plastic_strain": "load_factor"}
    assert len(summary["steps"]) == len(FACTORS)
    with np.load(Path(out) / "fields.npz") as z:
        n, t = example.mesh.num_nodes, example.mesh.num_tets
        assert z["displacement"].shape == (len(FACTORS), n, 3)
        assert z["equivalent_plastic_strain"].shape == (len(FACTORS), t)
        assert np.array_equal(z["displacement"][-1], example.displacement)
        assert z["plastic_strain"].shape == (t, 3, 3)


def test_the_helpers_answer_as_run_and_refuse_other_types(example):
    data = bar()
    mesh = build_thermal3d_mesh(data)
    back = mesh3d_from_arrays(mesh3d_to_arrays(mesh, data), data)
    assert plasticity3d_supports(data, back) == {"left": ("x",), "bottom": ("y",), "z0": ("z",), "right": ("x",)}
    assert check_plasticity3d(data, back) is None
    other = copy.deepcopy(data)
    other["physics"]["cycle"] = {"type": "mechanics.elasticity3d", "supports": {"left": "fixed"}}
    for materials in other["materials"].values():
        for key in ("yield_stress", "isotropic_hardening_modulus", "kinematic_hardening_modulus"):
            materials.pop(key)
    for fn in (plasticity3d_supports, check_plasticity3d):
        err = _refusal(lambda fn=fn: fn(other, back))
        assert err.code == "E-CONTRACT" and "mechanics.plasticity3d document" in str(err)
