# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.finite_strain_plasticity3d``: finite-strain J2 plasticity of a 3d component along load factors.

The type connects a document to ``galerkin.finite_strain_plasticity3d.solve_finite_strain_j2_plasticity_3d``, whose
physics its own tests check. Checks registered before the implementation (2026-12-22, with amendment 1):

- I1: the examples (the bar stretched to 1.5 and partly unloaded, P2 with and without the mean dilatation and P1;
  the block with a spherical cavity, curved P2; the stopping bar of X1) against the engine called here with its own
  arguments, also on the ``mesh3d_from_arrays`` read-back: SHA-256 of every saved array equal.
- I2: the bar in mm and in m, within 1e-10.
- V1: uniaxial stress (stretches 1 -> 1.5 -> elastic unloading, and 1 -> 0.7; H = 10 GPa; P1, P2 with and without
  the mean dilatation) against R2 in closed form; V2: plane-strain compression to 0.7 (P2) against R4 (the return
  mapping in principal log strains, the free lateral strain by ``brentq``); V3: a nominal end traction (P1, P2)
  against R2 solved for the stretch. Displacement, Cauchy stress, ep, Cp^-1 and reactions within 1e-10.
- T1 the table, S1 the summary, W1 the P1 warning, X1/X1b a stopped path, C1 curved cavities, R refusals before
  the solve, and the consumers of a stopped path (CLI, optimize, derive, export).

Perfect plasticity is left out of V1 on purpose: the engine recorded the Cauchy stress of a perfectly plastic
mean-dilatation state at 2.0e-10 on one BLAS kernel (the rounding of K ln J_bar). X1 uses perfect plasticity with
no stress tolerance.
"""
import contextlib
import copy
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import brentq

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.finite_strain_plasticity3d as engine  # noqa: E402
from galerkin import Mesh3D, QuadraticMesh3D  # noqa: E402
from galerkin.finite_strain_plasticity3d import (FiniteStrainPlasticityConvergenceError,  # noqa: E402
                                                 solve_finite_strain_j2_plasticity_3d)
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_finite_strain_plasticity3d,  # noqa: E402
                     finite_strain_plasticity3d_supports, mesh3d_from_arrays, mesh3d_to_arrays, run,
                     solve_finite_strain_plasticity3d)
from simcase import mechanics_nonlinear3d as kind  # noqa: E402
from simcase.cli import main  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
BAR = ROOT / "examples" / "simcase" / "finite_plasticity_bar_stretch.json"
CAVITY = ROOT / "examples" / "simcase" / "finite_plasticity_cavity_block.json"
E, NU, SY, H = 200e9, 0.3, 250e6, 10e9
K_BULK, G = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
EPS_Y = SY / E
TOL = 1e-10
ROLLERS = {"left": 0, "bottom": 1, "z0": 2}
EYE = np.eye(3)


# ----------------------------------------------------------------------------- documents and helpers

def example(path=BAR):
    return json.loads(path.read_text(encoding="utf-8"))


def physics(data):
    return next(iter(data["physics"].values()))


def bar(**keys):
    """The bar example with ``keys`` set in its physics entry (None removes one)."""
    data = example()
    entry = physics(data)
    for key, value in keys.items():
        if value is None:
            entry.pop(key, None)
        else:
            entry[key] = value
    return data


def cube(entry, length=10, size=5, hardening="10 GPa"):
    """A steel bar of ``length`` mm along x and 10 mm x 10 mm, meshed at ``size`` mm, with the physics ``entry``."""
    data = example()
    data["geometry"]["components"]["bar"]["domain"]["xmax"] = length
    data["mesh"]["element_size"] = f"{size} mm"
    steel = data["materials"]["steel"]
    if hardening is None:
        steel.pop("isotropic_hardening_modulus")
    else:
        steel["isotropic_hardening_modulus"] = hardening
    data["physics"] = {"stretch": {"type": kind.FINITE, **entry}}
    return data


def stopping():
    """X1: a perfectly plastic bar under a nominal end traction of 1.2 sigma_y in factors 0.5, 1 (limit 5/6), P1."""
    data = bar(prescribed_displacement=None, traction={"right": ["300 MPa", "0 Pa", "0 Pa"]},
               load_factors={"values": [0.5, 1]}, element_order=1)
    del data["materials"]["steel"]["isotropic_hardening_modulus"]
    return data


def stopped(data):
    with pytest.raises(DocumentError) as caught:
        run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return caught.value


def _sha(a):
    a = np.ascontiguousarray(np.asarray(a))
    return hashlib.sha256(str((a.dtype.str, a.shape)).encode() + a.tobytes()).hexdigest()


def _rel(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), np.finfo(float).tiny))


def _refusal(fn):
    with pytest.raises(DocumentError) as err:
        fn()
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1, [str(d) for d in errors]
    return errors[0]


def _faces(mesh, tag, quadratic=None):
    faces = np.asarray(mesh.tagged_faces[tag])
    return np.unique(faces if quadratic is None else quadratic.lift_faces(faces))


def _held(mesh, rollers, values, quadratic=None):
    """{(node, c): value}: ``rollers`` ({tag: c}, held at 0) and ``values`` ({tag: {c: m}}), sorted."""
    out = {}
    for tag, c in rollers.items():
        for n in _faces(mesh, tag, quadratic):
            out[(int(n), c)] = 0.0
    for tag, comps in values.items():
        for c, v in comps.items():
            for n in _faces(mesh, tag, quadratic):
                out[(int(n), c)] = v
    return dict(sorted(out.items()))


def _engine_arrays(s):
    """The saved arrays of the document layer, from the engine's result (as the docs name them)."""
    return {"node_coordinates": s.geometry_nodes, "load_factor": s.load_factor, "displacement": s.displacement_history,
            "reaction_force": s.reaction_force_history,
            "equivalent_plastic_strain": s.equivalent_plastic_strain_history,
            "deformation_gradient": s.deformation_gradient, "volume_ratio": s.jacobian, "stress": s.cauchy_stress,
            "first_piola_kirchhoff_stress": s.first_piola_kirchhoff_stress, "von_mises_stress": s.von_mises_stress,
            "inverse_plastic_right_cauchy_green": s.inverse_plastic_right_cauchy_green,
            "residual_force": s.residual_force, "applied_force": s.applied_force}


def _same(result, direct):
    saved = result.arrays()
    for name, value in _engine_arrays(direct).items():
        assert _sha(np.asarray(saved[name], dtype=float)) == _sha(np.asarray(value, dtype=float)), name


def _material(mesh, hardening=H):
    regions = list(mesh.region_names)
    out = {"youngs_modulus": {r: E for r in regions}, "poisson_ratio": {r: NU for r in regions},
           "yield_stress": {r: SY for r in regions}}
    out["isotropic_hardening_modulus"] = {r: hardening for r in regions}
    return out


def _linear(data):
    """The linear Mesh3D of a document (a curved build returns it with its complex)."""
    built = build_thermal3d_mesh(data)
    return getattr(built, "mesh", built)


def _direct_bar(data, order, mean_dilatation=True, hardening=H, traction=None, displacement=0.02):
    """The engine on the bar document's mesh with arguments built here."""
    mesh = build_thermal3d_mesh(data)
    quadratic = QuadraticMesh3D(mesh) if order == 2 else None
    values = {} if displacement is None else {"right": {0: displacement}}
    factors = [float(f) for f in physics(data)["load_factors"]["values"]]
    return solve_finite_strain_j2_plasticity_3d(
        mesh if quadratic is None else quadratic, **_material(mesh, hardening),
        prescribed_displacement=_held(mesh, ROLLERS, values, quadratic), load_factors=factors,
        traction=traction, mean_dilatation=mean_dilatation)


def _cavity_inputs(data):
    """(quadratic mesh with the cavity tag, prescribed displacement, curved faces), built here."""
    mesh = _linear(data)
    void = np.asarray(mesh.tagged_faces["void"])
    tags = {k: v for k, v in mesh.tagged_faces.items() if k != "void"}
    tags["hole"] = void
    tagged = Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=list(mesh.region_names),
                    tagged_faces=tags)
    quadratic = QuadraticMesh3D(tagged)
    held = _held(mesh, {"x0": 0, "y0": 1, "z0": 2}, {"x1": {0: 0.002}}, QuadraticMesh3D(mesh))
    return mesh, quadratic, held, {"hole": ((0.02, 0.02, 0.02), 0.008)}


def _cli(*args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = main([str(a) for a in args])
    return code, out.getvalue(), err.getvalue()


@pytest.fixture(scope="module")
def example_p2():
    return run(Document.from_dict(example()), verbose=False)


@pytest.fixture(scope="module")
def example_p1():
    return run(Document.from_dict(bar(element_order=1)), verbose=False)


@pytest.fixture(scope="module")
def cavity():
    return run(Document.from_dict(example(CAVITY)), verbose=False)


@pytest.fixture(scope="module")
def stop():
    return stopped(stopping())


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(engine, "solve_finite_strain_j2_plasticity_3d", boom)


def test_a_path_past_a_bifurcation_is_told_once(example_p1, monkeypatch):
    """The count is the engine's (tests/galerkin/test_plastic_bifurcation3d.py); here it is given."""
    code = "W-PLASTIC-BIFURCATION"
    assert example_p1.summary()["plastic_bifurcation"] == "not found"
    assert code not in {d.code for d in example_p1.doc.diagnostics}
    monkeypatch.setattr(engine, "negative_eigenvalues", lambda matrix: (2, ""))
    result = run(Document.from_dict(bar(element_order=1)), verbose=False)
    told, = [d for d in result.doc.diagnostics if d.code == code]
    assert told.path == "physics.stretch" and "can take another shape" in told.message
    assert result.summary()["plastic_bifurcation"] == "possible"
    np.testing.assert_array_equal(result.displacement, example_p1.displacement)
    accepted = run(Document.from_dict(bar(element_order=1, accept={code: "only the start of the path is read"})), verbose=False)
    assert [d.acknowledged for d in accepted.doc.diagnostics if d.code == code] == ["only the start of the path is read"]
    monkeypatch.setattr(engine, "negative_eigenvalues", lambda matrix: (None, "no room"))
    unknown = run(Document.from_dict(bar(element_order=1)), verbose=False)
    summary = unknown.summary()
    assert (summary["plastic_bifurcation"], summary["plastic_bifurcation_unknown"]) == ("not checked", "no room")
    assert "plastic bifurcation not checked: no room" in str(unknown.log)
    assert stopped(stopping()).partial.summary()["plastic_bifurcation_unknown"] == "no room"       # a stopped path is judged too


# ----------------------------------------------------------------------------- I1, I2

def test_i1_the_bar_example_equals_the_direct_engine_call(example_p2):
    _same(example_p2, _direct_bar(example(), 2))
    assert example_p2.summary()["complete"] is True and "stopped" not in example_p2.summary()


def test_i1_the_bar_without_the_mean_dilatation_and_at_order_1(example_p1):
    full = run(Document.from_dict(bar(mean_dilatation=False)), verbose=False)
    _same(full, _direct_bar(example(), 2, mean_dilatation=False))
    _same(example_p1, _direct_bar(example(), 1))


def test_i1_the_cavity_example_equals_the_direct_curved_call(cavity):
    data = example(CAVITY)
    _mesh, quadratic, held, spheres = _cavity_inputs(data)
    direct = solve_finite_strain_j2_plasticity_3d(quadratic, **_material(_mesh), prescribed_displacement=held,
                                                  load_factors=[0.25, 0.5, 0.75, 1.0], curved_faces=spheres)
    _same(cavity, direct)
    assert cavity.summary()["curved_cavities"] == ["hole"]


def test_i1_the_stopping_bar_equals_the_engine_error_result(stop):
    data = stopping()
    with pytest.raises(FiniteStrainPlasticityConvergenceError) as caught:
        _direct_bar(data, 1, hardening=0.0, traction={"right": (300e6, 0.0, 0.0)}, displacement=None)
    _same(stop.partial, caught.value.result)


@pytest.mark.parametrize("which", ["bar", "cavity", "stop"])
def test_i1_the_read_back_mesh_gives_the_same_arrays(which, example_p2, cavity, stop):
    data, first = {"bar": (example(), example_p2), "cavity": (example(CAVITY), cavity),
                   "stop": (stopping(), stop.partial)}[which]
    mesh = mesh3d_from_arrays(mesh3d_to_arrays(build_thermal3d_mesh(data), data), data)
    if which == "stop":
        with pytest.raises(DocumentError) as caught:
            solve_finite_strain_plasticity3d(Document.from_dict(data), mesh, verbose=False)
        assert caught.value.code == "E-PATH-STOPPED"
        again = caught.value.partial
    else:
        again = solve_finite_strain_plasticity3d(Document.from_dict(data), mesh, verbose=False)
    a, b = first.arrays(), again.arrays()
    assert sorted(a) == sorted(b)
    for name in a:
        assert _sha(a[name]) == _sha(b[name]), name


def test_i2_the_bar_in_mm_and_in_m(example_p2):
    data = example()
    component = data["geometry"]["components"]["bar"]
    component["length_unit"] = "m"
    component["domain"] = {k: v / 1000 for k, v in component["domain"].items()}
    component["features"][0]["layers"][0]["thickness"] = 0.01
    data["mesh"]["element_size"] = "0.005 m"
    metres = run(Document.from_dict(data), verbose=False)
    a, b = metres.arrays(), example_p2.arrays()
    for name in ("displacement", "stress", "equivalent_plastic_strain", "reaction_force",
                 "inverse_plastic_right_cauchy_green", "deformation_gradient"):
        assert _rel(a[name], b[name]) <= TOL, name


# ----------------------------------------------------------------------------- V1, V2, V3

def r2(stretches):
    """R2: homogeneous uniaxial stress along stretches (lateral faces free), Hencky elasticity, linear isotropic
    hardening, the return mapping in principal log strains (exact for this coaxial path). Per stretch:
    (lateral log strain, Kirchhoff tau_1, ep, axial plastic log strain)."""
    ep, plastic = 0.0, 0.0
    out = []
    for lam in stretches:
        e1 = math.log(lam)
        tau = E * (e1 - plastic)
        excess = abs(tau) - (SY + H * ep)
        if excess > 0:
            d, sign = excess / (E + H), math.copysign(1.0, tau)
            ep, plastic, tau = ep + d, plastic + sign * d, tau - E * sign * d
        e2 = -plastic / 2 - NU * tau / E
        out.append((e2, tau, ep, plastic))
    return out


def r4(stretches):
    """R4: homogeneous plane-strain compression (x stretched, y held, z free) along stretches: the return mapping in
    principal log strains at each factor, the free strain e3 found by ``brentq`` so that tau_3 = 0. Per stretch:
    (e3, tau (3,), ep, plastic log strains (3,))."""
    ep, plastic = 0.0, np.zeros(3)
    out = []
    for lam in stretches:
        e1 = math.log(lam)

        def update(e3):
            elastic = np.array([e1, 0.0, e3]) - plastic
            trace = elastic.sum()
            dev = 2 * G * (elastic - trace / 3)
            q = math.sqrt(1.5) * float(np.linalg.norm(dev))
            excess = q - (SY + H * ep)
            d, flow = 0.0, np.zeros(3)
            if excess > 0:
                d = excess / (3 * G + H)
                flow = 1.5 * dev / q
                dev = dev * (1 - 3 * G * d / q)
            return K_BULK * trace + dev, d, flow

        e3 = brentq(lambda x: update(x)[0][2], -1.0, 1.0, xtol=1e-16, rtol=4 * np.finfo(float).eps, maxiter=500)
        tau, d, flow = update(e3)
        ep, plastic = ep + d, plastic + d * flow
        out.append((e3, tau, ep, plastic.copy()))
    return out


def _homogeneous_check(result, stretch_of, lateral, tau_of, ep_of, plastic_of, rollers_y=False):
    """Compare a homogeneous run with a reference given per converged load factor."""
    saved = result.arrays()
    x = np.asarray(result.node_coordinates, dtype=float)
    factors = np.asarray(saved["load_factor"], dtype=float)
    want_u, want_ep, want_r = [], [], []
    area = 0.010 * 0.010
    for f in factors:
        lam, e_lat, tau1, ep = stretch_of(f), lateral(f), tau_of(f), ep_of(f)
        if np.ndim(e_lat) == 0:
            e_lat = (e_lat, e_lat)
        stretch = np.array([lam, math.exp(e_lat[0]), math.exp(e_lat[1])])
        want_u.append(x * (stretch - 1))
        want_ep.append(np.full(saved["equivalent_plastic_strain"].shape[1], ep))
        want_r.append(tau1[0] / lam * area if np.ndim(tau1) else tau1 / lam * area)
    assert _rel(saved["displacement"], np.array(want_u)) <= TOL
    assert _rel(saved["equivalent_plastic_strain"], np.array(want_ep)) <= TOL
    steps = result.summary()["steps"]
    right = np.array([s["reaction_force_by_support"].get("right", {"values": [np.nan]})["values"][0]
                      if "right" in s["reaction_force_by_support"] else -s["reaction_force_by_support"]["left"][
                          "values"][0] for s in steps])
    assert _rel(right, np.array(want_r)) <= TOL
    f = factors[-1]
    lam, e_lat, tau = stretch_of(f), lateral(f), tau_of(f)
    if np.ndim(e_lat) == 0:
        e_lat = (e_lat, e_lat)
    tau = np.array([tau, 0.0, 0.0]) if np.ndim(tau) == 0 else np.asarray(tau)
    jac = lam * math.exp(e_lat[0] + e_lat[1])
    cauchy = np.diag(tau / jac)
    assert _rel(saved["stress"], np.broadcast_to(cauchy, saved["stress"].shape)) <= TOL
    plastic = plastic_of(f)
    plastic = np.array([plastic, -plastic / 2, -plastic / 2]) if np.ndim(plastic) == 0 else np.asarray(plastic)
    cp_inv = np.diag(np.exp(-2 * plastic))
    got = saved["inverse_plastic_right_cauchy_green"]
    assert _rel(got, np.broadcast_to(cp_inv, got.shape)) <= TOL
    assert _rel(got - EYE, np.broadcast_to(cp_inv - EYE, got.shape)) <= TOL


V1_PATHS = {"stretch to 1.5 and unload": (0.5, [0.25, 0.5, 0.75, 1, 0.99]),
            "compress to 0.7": (-0.3, [0.25, 0.5, 0.75, 1])}
V1_ORDERS = {"P1": {"element_order": 1}, "P2 mean dilatation": {"element_order": 2},
             "P2 full": {"element_order": 2, "mean_dilatation": False}}


@pytest.mark.parametrize("order", list(V1_ORDERS))
@pytest.mark.parametrize("path", list(V1_PATHS))
def test_v1_uniaxial_stress_against_r2(path, order):
    strain, factors = V1_PATHS[path]
    entry = {"supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
             "prescribed_displacement": {"right": {"x": f"{strain * 10} mm"}},
             "load_factors": {"values": factors}, **V1_ORDERS[order]}
    result = run(Document.from_dict(cube(entry)), verbose=False)
    assert not _locking(result)                                         # a homogeneous state does not lock
    done = [float(f) for f in result.arrays()["load_factor"]]
    table = dict(zip(done, r2([1 + strain * f for f in done])))
    _homogeneous_check(result, lambda f: 1 + strain * f, lambda f: table[f][0], lambda f: table[f][1],
                       lambda f: table[f][2], lambda f: table[f][3])


def test_v2_plane_strain_compression_against_r4():
    entry = {"supports": {"left": "roller", "bottom": "roller", "top": "roller", "z0": "roller"},
             "prescribed_displacement": {"right": {"x": "-3 mm"}},
             "load_factors": {"values": [0.25, 0.5, 0.75, 1]}}
    result = run(Document.from_dict(cube(entry)), verbose=False)
    done = [float(f) for f in result.arrays()["load_factor"]]
    table = dict(zip(done, r4([1 - 0.3 * f for f in done])))
    assert table[1.0][2] > 50 * EPS_Y                                   # well into the plastic range
    _homogeneous_check(result, lambda f: 1 - 0.3 * f, lambda f: (0.0, table[f][0]), lambda f: table[f][1],
                       lambda f: table[f][2], lambda f: table[f][3])


def _stretch_at(nominal):
    """R2 solved for the stretch at a nominal (first Piola-Kirchhoff) stress P: tau_1(lambda) / lambda = P."""
    def tau(lam):
        return r2([lam])[0][1]
    return brentq(lambda lam: tau(lam) / lam - nominal, 1.0, 2.0, xtol=1e-16, rtol=4 * np.finfo(float).eps,
                  maxiter=500)


@pytest.mark.parametrize("order", [1, 2])
def test_v3_a_nominal_end_traction_against_r2(order):
    traction = 400e6
    factors = [0.5, 0.75, 1]
    assert traction < SY + H * (1 - SY / H)       # below the maximum of the nominal stress-stretch curve
    entry = {"supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
             "traction": {"right": ["400 MPa", "0 Pa", "0 Pa"]}, "load_factors": {"values": factors},
             "element_order": order}
    result = run(Document.from_dict(cube(entry)), verbose=False)
    done = [float(f) for f in result.arrays()["load_factor"]]
    stretch = {f: _stretch_at(traction * f) for f in done}
    table = {f: r2([stretch[f]])[0] for f in done}
    assert table[1.0][2] > 0 and table[0.5][2] == 0                     # yields between the factors
    _homogeneous_check(result, lambda f: stretch[f], lambda f: table[f][0], lambda f: table[f][1],
                       lambda f: table[f][2], lambda f: table[f][3])
    left = result.summary()["steps"][-1]["reaction_force_by_support"]["left"]["values"][0]
    assert abs(left + traction * 1e-4) <= TOL * traction * 1e-4


# ----------------------------------------------------------------------------- T1, S1

def test_t1_the_table(example_p2, tmp_path):
    rows = example_p2.table()
    names = list(example_p2.axes)
    assert names == ["left", "bottom", "z0", "right"]
    header = ["load_factor"]
    for key in names:
        header += [f"{key}.mean_node_displacement_{c} (m)" for c in "xyz"]
        header += [f"{key}.reaction_force_{c} (N)" for c in "xyz"]
    assert rows[0] == header
    saved = example_p2.arrays()
    factors = [float(f) for f in saved["load_factor"]]
    assert [r[0] for r in rows[1:]] == factors
    steps = example_p2.summary()["steps"]
    for row, step in zip(rows[1:], steps):
        for j, key in enumerate(names):
            assert row[1 + 6 * j + 3:1 + 6 * j + 6] == step["reaction_force_by_support"][key]["values"], key
    for row, f in zip(rows[1:], factors):
        x_right = row[1 + 6 * 3]
        assert abs(x_right - 0.02 * f) <= 1e-15 * 0.02 * abs(f)
    out = example_p2.save(tmp_path / "out")
    with open(Path(out) / "force_displacement.csv", newline="", encoding="utf-8") as handle:
        back = list(csv.reader(handle))
    assert back[0] == header
    assert [[float(v) for v in r] for r in back[1:]] == [list(r) for r in rows[1:]]


def test_s1_the_summary(cavity, example_p2):
    for result in (cavity, example_p2):
        s = result.summary()
        saved = result.arrays()
        ep = saved["equivalent_plastic_strain"][-1]
        jac = saved["volume_ratio"]
        assert s["complete"] is True
        assert s["maximum_equivalent_plastic_strain"]["value"] == float(ep.max())
        assert s["maximum_equivalent_plastic_strain_tetrahedron"] == int(np.argmax(ep))
        assert s["minimum_volume_ratio"]["value"] == float(jac.min())
        assert s["minimum_volume_ratio_tetrahedron"] == int(np.argmin(jac))
        assert s["maximum_volume_ratio"]["value"] == float(jac.max())
        assert s["yielded_tetrahedra"] == int(np.count_nonzero(ep > 0))
        assert s["steps"][-1]["minimum_volume_ratio"]["value"] == float(jac.min())
        assert len(s["steps"]) == len(saved["load_factor"])
    s = cavity.summary()
    assert len(set(np.argmax(cavity.arrays()["equivalent_plastic_strain"], axis=1))) >= 1
    assert s["minimum_volume_ratio"]["value"] < s["maximum_volume_ratio"]["value"]
    firsts = [st["minimum_volume_ratio"]["value"] for st in s["steps"]]
    assert firsts[0] != firsts[-1]
    assert s["element_order"] == 2 and s["mean_dilatation"] is True


# ----------------------------------------------------------------------------- W1

def _locking(result):
    return [d for d in result.doc.diagnostics if d.code == "W-P1-LOCKING"]


def _cavity_at_order_1(displacement, **entry):
    data = example(CAVITY)
    physics(data).update(element_order=1, prescribed_displacement={"x1": {"x": displacement}}, **entry)
    return data


def test_w1_a_uniform_state_does_not_lock(example_p1):
    """Every tetrahedron is above 10 yield strains; the force equals that of ten-node ones."""
    ep = example_p1.arrays()["equivalent_plastic_strain"][-1]
    assert np.all(ep > 10 * EPS_Y) and ep.max() > 100 * EPS_Y
    assert not _locking(example_p1) and "p1_locking" not in example_p1.summary()


@pytest.mark.parametrize("displacement, whole", [("0.5 mm", False), ("2 mm", True)])
def test_w1_the_count_around_a_cavity(displacement, whole):
    """The force is within 2 % of the ten-node one, which no estimate from the force sees; the largest mean stress is 2.17 against
    1.46 yield stresses at 0.5 mm and 4.55 against 2.80 at 2 mm."""
    result = run(Document.from_dict(_cavity_at_order_1(displacement)), verbose=False)
    ep = result.arrays()["equivalent_plastic_strain"][-1]
    count = int(np.count_nonzero(ep > 10 * EPS_Y))
    assert count == len(ep) if whole else 0 < count < len(ep)
    (found,) = _locking(result)
    assert f"{count} of {len(ep)} tetrahedra ({100 * count / len(ep):.0f} %)" in found.message
    assert f"tetrahedron {int(np.argmax(ep))}" in found.message
    assert found.severity == "warning" and found.path == "physics.pull.element_order"
    assert result.summary()["p1_locking"]["tetrahedra"] == count


def test_w1_a_small_cavity_in_a_long_block():
    """120 x 40 x 40 mm with a radius of 4 mm, pulled by 2 %: averaged over the volume the jumps of the mean stress are 0.035 yield
    stresses, below the limit; the largest is 0.52."""
    data = _cavity_at_order_1("2.4 mm")
    block = data["geometry"]["components"]["block"]
    block["domain"]["xmax"] = 120
    block["features"][0].update(cx=60, r=4)
    data["mesh"]["element_size"] = "6 mm"
    (found,) = _locking(run(Document.from_dict(data), verbose=False))
    assert "(100 %) exceed 10 yield strains" in found.message


def test_w1_it_does_not_fire_below_ten_yield_strains_nor_at_order_2(example_p2):
    small = run(Document.from_dict(bar(element_order=1, prescribed_displacement={"right": {"x": "0.1 mm"}})),
                verbose=False)
    assert 0 < small.arrays()["equivalent_plastic_strain"].max() < 10 * EPS_Y
    assert not _locking(small) and "p1_locking" not in small.summary()
    assert not _locking(example_p2)


def test_w1_accept_silences_it_and_strict_exits_3_without(tmp_path):
    plain = _cavity_at_order_1("0.5 mm")
    accepted = _cavity_at_order_1("0.5 mm", accept={"W-P1-LOCKING": "only the force is wanted"})
    accepted["geometry"]["components"]["block"]["accept"] = {"W-CURVED-VOLUME": "flat faces at order 1"}      # 12.7 % of the hole
    result = run(Document.from_dict(accepted), verbose=False)
    (found,) = _locking(result)
    assert found.acknowledged == "only the force is wanted"
    for name, data, code in (("plain", plain, 3), ("accepted", accepted, 0)):
        path = tmp_path / f"{name}.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        got, _out, _err = _cli("run", "--strict", path, "--out", tmp_path / f"{name}_out")
        assert got == code, name
        assert (tmp_path / f"{name}_out" / "force_displacement.csv").exists()


# ----------------------------------------------------------------------------- X1, X1b

def test_x1_a_stopped_path_raises_with_the_converged_part(stop):
    assert stop.code == "E-PATH-STOPPED"
    (error,) = [d for d in stop.diagnostics if d.severity == "error"]
    assert error.path == "physics.stretch.load_factors"
    s = stop.partial.summary()
    assert s["complete"] is False
    reached = s["stopped"]["at_load_factor"]["value"]
    assert 0.5 <= reached < 5 / 6 and s["stopped"]["target"]["value"] == 1.0
    assert reached == float(stop.partial.arrays()["load_factor"][-1])
    assert f"{reached:.12g}" in str(stop) and "no convergence" in s["stopped"]["reason"]


def test_x1_the_stop_survives_pickling_without_the_partial(stop):
    """A parallel point crosses a process boundary: the error keeps its message, code, path and diagnostics; the
    partial result (the document and the mesh) is dropped there."""
    import pickle
    back = pickle.loads(pickle.dumps(stop))
    assert isinstance(back, DocumentError) and type(back) is type(stop)
    assert (str(back), back.code, back.path, back.diagnostics) == (str(stop), stop.code, stop.path, stop.diagnostics)
    assert back.partial is None and stop.partial is not None


def test_x1_the_partial_saves_every_file(stop, tmp_path):
    out = Path(stop.partial.save(tmp_path / "partial"))
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "force_displacement.csv", "log.txt",
                                                     "model.json", "summary.json"]
    with np.load(out / "fields.npz") as saved:
        for name, value in stop.partial.arrays().items():
            assert _sha(saved[name]) == _sha(value), name
    assert json.loads((out / "summary.json").read_text(encoding="utf-8"))["complete"] is False


def test_x1_the_cli_saves_the_partial_and_exits_2(tmp_path):
    path = tmp_path / "stop.json"
    path.write_text(json.dumps(stopping()), encoding="utf-8")
    code, out, err = _cli("run", path, "--out", tmp_path / "out")
    assert code == 2
    assert "stopped at load factor 0.8" in err and "(target 1); the converged part is in" in err
    assert (tmp_path / "out" / "fields.npz").exists() and (tmp_path / "out" / "force_displacement.csv").exists()


def test_x1_the_stop_cannot_be_accepted():
    data = stopping()
    physics(data)["accept"] = {"E-PATH-STOPPED": "keep going"}
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(data).validate()
    assert "accept" in caught.value.diagnostics[0].path


def test_x1b_stopping_does_not_disturb_the_converged_prefix(stop):
    partial = stop.partial.arrays()
    data = stopping()
    physics(data)["load_factors"] = {"values": [0.5]}
    first = run(Document.from_dict(data), verbose=False).arrays()
    data["physics"]["stretch"]["load_factors"] = {"values": [float(f) for f in partial["load_factor"]]}
    whole = run(Document.from_dict(data), verbose=False).arrays()
    for name in ("displacement", "reaction_force", "equivalent_plastic_strain"):
        assert _sha(first[name][0]) == _sha(partial[name][0]), name
        assert _sha(whole[name]) == _sha(partial[name]), name


# ----------------------------------------------------------------------------- consumers of a stop

def test_a_stopped_run_is_run_failed_in_optimize():
    from simcase import optimize
    model = stopping()                        # the nominal stress stops the path at any bar length
    model["geometry"]["parameters"] = {"L": {"value": "40 mm"}}
    model["geometry"]["components"]["bar"]["domain"]["xmax"] = "L"
    spec = {"variables": [{"name": "L", "path": "geometry.parameters.L.value", "lower": "30 mm", "upper": "50 mm",
                           "start": "40 mm"}],
            "objective": {"variable": "L", "goal": "minimize"}, "max_evaluations": 3}
    result = optimize(spec, model=model)
    assert result.status == "run_failed"
    assert "stopped at load factor" in result.history[-1]["error"]


def test_derive_on_a_saved_partial_says_where_it_stopped(stop, tmp_path):
    out = Path(stop.partial.save(tmp_path / "partial"))
    requests = tmp_path / "requests.json"
    requests.write_text(json.dumps([{"name": "vm", "type": "maximum", "field": "von_mises_stress"}]),
                        encoding="utf-8")
    reached = stop.partial.summary()["stopped"]["at_load_factor"]["value"]
    code, text, _err = _cli("derive", out, requests)
    assert code == 0
    assert text.splitlines()[0] == f"stopped at load factor {reached:.12g} of 1"
    assert text.splitlines()[1].startswith("vm: maximum of von_mises_stress")
    from simcase.derived import load_result
    assert load_result(out).summary["complete"] is False and "stopped" in load_result(out).summary


def test_export_refuses_the_layout_by_name(stop, tmp_path):
    from simcase.export import export_fields
    out = Path(stop.partial.save(tmp_path / "partial"))
    with pytest.raises(ValueError, match="finite-strain-plasticity3d-p1-node-tet-regions-v1"):
        export_fields(out / "fields.npz", tmp_path / "fields.vtu")


# ----------------------------------------------------------------------------- C1

def test_c1_the_curved_nodes_lie_on_the_sphere(cavity):
    data = example(CAVITY)
    mesh = _linear(data)
    ids = _faces(mesh, "void", QuadraticMesh3D(mesh))
    x = np.asarray(cavity.node_coordinates, dtype=float)[ids]
    radius = np.linalg.norm(x - 0.02, axis=1)
    assert len(ids) > 100
    assert np.max(np.abs(radius - 0.008)) <= 1e-12 * 0.008


class _Seen(Exception):
    pass


def test_c1_two_cavities_give_two_tags(monkeypatch):
    seen = {}

    def spy(mesh, **kwargs):
        seen.update(tags=set(mesh.tagged_faces), curved=kwargs["curved_faces"])
        raise _Seen
    monkeypatch.setattr(engine, "solve_finite_strain_j2_plasticity_3d", spy)
    data = example(CAVITY)
    features = data["geometry"]["components"]["block"]["features"]
    features[0].update(cx=10, cy=20, cz=20, r=5)
    features.append({"name": "pore", "type": "sphere", "cx": 30, "cy": 20, "cz": 20, "r": 4, "material": None})
    with pytest.raises(_Seen):
        run(Document.from_dict(data), verbose=False)
    assert {"cavity.hole", "cavity.pore"} <= seen["tags"] and "void" not in seen["tags"]
    assert seen["curved"] == {"cavity.hole": ((0.01, 0.02, 0.02), 0.005), "cavity.pore": ((0.03, 0.02, 0.02), 0.004)}


def test_c1_curved_faces_false_or_order_1_keeps_straight_faces(monkeypatch):
    seen = []

    def spy(mesh, **kwargs):
        seen.append(kwargs["curved_faces"])
        raise _Seen
    monkeypatch.setattr(engine, "solve_finite_strain_j2_plasticity_3d", spy)
    for keys in ({"curved_faces": False}, {"element_order": 1}):
        data = example(CAVITY)
        physics(data).update(keys)
        with pytest.raises(_Seen):
            run(Document.from_dict(data), verbose=False)
    assert seen == [None, None]


# ----------------------------------------------------------------------------- R

def _with_material(**values):
    data = example()
    data["materials"]["steel"].update(values)
    return data


REFUSED = {
    "kinematic hardening": (lambda: _with_material(kinematic_hardening_modulus="5 GPa"),
                            "materials.steel.kinematic_hardening_modulus"),
    "gauge pressure": (lambda: bar(gauge_pressure={"right": "1 MPa"}), "physics.stretch.gauge_pressure"),
    "no load factors": (lambda: bar(load_factors=None), "physics.stretch.load_factors"),
    "empty load factors": (lambda: bar(load_factors={"values": []}), "physics.stretch.load_factors"),
    "too many load factors": (lambda: bar(load_factors={"values": [0.001 * k for k in range(1, 202)]}),
                              "physics.stretch.load_factors"),
    "element order 3": (lambda: bar(element_order=3), "physics.stretch.element_order"),
    "mean dilatation not a bool": (lambda: bar(mean_dilatation="yes"), "physics.stretch.mean_dilatation"),
    "curved at order 1": (lambda: _cavity_with(curved_faces=True, element_order=1), "physics.pull.curved_faces"),
    "curved without a cavity": (lambda: bar(curved_faces=True), "physics.stretch.curved_faces"),
    "a material key in physics": (lambda: bar(youngs_modulus="200 GPa"), "physics.stretch.youngs_modulus"),
    "zero yield stress": (lambda: _with_material(yield_stress="0 MPa"), "materials.steel.yield_stress"),
    "negative hardening": (lambda: _with_material(isotropic_hardening_modulus="-1 GPa"),
                           "materials.steel.isotropic_hardening_modulus"),
    "no yield stress": (lambda: _without("yield_stress"), "materials.steel.yield_stress"),
}


def _cavity_with(**keys):
    data = example(CAVITY)
    physics(data).update(keys)
    return data


def _without(key):
    data = example()
    del data["materials"]["steel"][key]
    return data


@pytest.mark.parametrize("case", list(REFUSED))
def test_r_refusals_before_the_solve(case, no_solve):
    build, path = REFUSED[case]
    error = _refusal(lambda: run(Document.from_dict(build()), verbose=False))
    assert error.path == path, (case, error.path, str(error))


def test_r_the_messages_name_the_rule(no_solve):
    kinematic = _refusal(lambda: run(Document.from_dict(_with_material(kinematic_hardening_modulus="5 GPa")),
                                     verbose=False))
    assert "has no kinematic hardening (its finite-strain form is not unique)" in kinematic.message
    pressure = _refusal(lambda: run(Document.from_dict(bar(gauge_pressure={"right": "1 MPa"})), verbose=False))
    assert "follows the deforming face" in pressure.message
    none = _refusal(lambda: run(Document.from_dict(bar(curved_faces=True)), verbose=False))
    assert "curves only spherical cavities" in none.message


# ----------------------------------------------------------------------------- helpers on a mesh

def test_the_mesh_helpers(no_solve):
    data = example()
    mesh = build_thermal3d_mesh(data)
    assert finite_strain_plasticity3d_supports(Document.from_dict(data), mesh) == {
        "left": ("x",), "bottom": ("y",), "z0": ("z",), "right": ("x",)}
    check_finite_strain_plasticity3d(Document.from_dict(data), mesh)


def test_the_history_bound_counts_det_f(no_solve, monkeypatch):
    """The history bound counts load factors x (6 x nodes + 2 x tetrahedra): u and the reactions per node, ep and
    det F per tetrahedron. The P1 bar (129 nodes, 384 tetrahedra, 5 factors) keeps 5 x 1,542 = 7,710 values; with
    the limit at 6,000 (above the 5,790 of the earlier count) it is refused before the solve."""
    data = bar(element_order=1)
    mesh = _linear(data)
    assert (len(mesh.nodes), len(mesh.tets)) == (129, 384)
    monkeypatch.setattr(kind, "MAXIMUM_HISTORY_VALUES", 6000)
    error = _refusal(lambda: run(Document.from_dict(data), verbose=False))
    assert (error.code, error.path) == ("E-MESH-COUNT", "physics.stretch.load_factors")
    assert "7,710 values" in error.message
