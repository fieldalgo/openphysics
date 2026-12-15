# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.buckling3d`` with a thermal prestress and ``element_order`` (stage 2, registered 2026-12-15).

The thermal column: a square steel bar b = 10 mm, L/b = 20 or 40, E 200 GPa, nu 0.3, alpha 12 ppm/K, k 50 W/(m K),
stress free at 300 K, 301 K fixed on z0 and z1 (other faces insulated, so T = 301 K), z0 fixed, z1 roller. The roller
holds u_z on the whole top face, so the top cannot rotate: the column buckles in the sway mode of a clamped-guided
bar, P_E = pi^2 E I / L^2, and the axial force at dT is E A alpha dT, hence dT_cr = pi^2 b^2 / (12 alpha L^2). With
Engesser's shear correction (Cowper kappa for a rectangle, ``refsol.buckling.shear_column`` with the formula of the
pinned-pinned column of length L) the reference load factors per kelvin are 170.276 (L/b = 20) and 42.7695 (40).

- BT1: the run against galerkin called directly (the steady heat, then ``solve_linear_buckling_3d(temperature=...)``)
  and ``solve_buckling3d`` on the read-back: identical bytes, element_order 1 and 2 (L/b = 20, 5 mm).
- BT2: element_order 2, |lambda_1 / lambda_ref - 1| <= 1 % at L/b = 40, 5 mm (here) and at L/b = 20, 2.5 mm
  (``studies/buckling3d_thermal.py``: 70,035 unknowns, about 90 s). element_order 1 recorded (locking).
- BT3: twice the rise halves lambda within 1e-12; 301 K over 300 K equals 351 K over 350 K within 1e-9.
- BT6: the refusals, before any solve.
BT0 (the mechanical documents unchanged) is ``test_mechanics_buckling3d.py``; BT4 (scikit-fem) is
``test_crosscheck_skfem_buckling3d_thermal.py``; BT5 (the example column at element_order 2) is
``test_mechanics_buckling3d_p2_column.py``.
"""
import copy
import hashlib
import io

import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.buckling3d import solve_linear_buckling_3d
from galerkin.thermal3d import solve_steady_heat_3d
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays, run,
                     solve_buckling3d)

E, NU, ALPHA, B = 200e9, 0.3, 12e-6, 0.01
REFERENCE = {20: 170.27594404820272, 40: 42.7695495161278}


def column(ratio=20, size_mm=5.0, order=None, rise=1.0, free=300.0, source=None, free_kelvin=None):
    length = 10 * ratio
    p = {"type": "mechanics.buckling3d", "supports": {"z0": "fixed", "z1": "roller"}, "mode_count": 2,
         "stress_free_temperature": f"{free!r} K",
         "prescribed_temperature": {"z0": f"{free + rise!r} K", "z1": f"{free + rise!r} K"}}
    if source is not None:
        p["heat_source_density"] = source
        p["prescribed_temperature"] = {"z0": "300 K", "z1": "300 K"}
        p["stress_free_temperature"] = f"{free_kelvin!r} K"
    if order is not None:
        p["element_order"] = order
    return {"openphysics": "0.3", "name": "thermal column",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": length},
                "background": {"material": None},
                "features": [{"name": "column", "type": "layers", "z0": 0,
                              "layers": [{"name": "column", "thickness": length, "material": "steel"}]}]}}},
            "materials": {"steel": {"thermal_conductivity": "50 W/(m K)", "youngs_modulus": "200 GPa",
                                    "poisson_ratio": 0.3, "linear_expansion_coefficient": "12 ppm/K"}},
            "physics": {"buckling": p}, "mesh": {"element_size": f"{size_mm!r} mm"}}


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


# ----------------------------------------------------------------------------- BT1

def _direct(mesh, order):
    z0, z1 = np.unique(mesh.tagged_faces["z0"]), np.unique(mesh.tagged_faces["z1"])
    if order == 1:
        heat = solve_steady_heat_3d(mesh, thermal_conductivity=50.0,
                                    prescribed_temperature={int(n): 301.0 for n in np.union1d(z0, z1)})
        temperature, space = heat.temperature, mesh
        bottom, top = z0, z1
    else:
        heat = solve_steady_heat_3d(mesh, thermal_conductivity=50.0, prescribed_temperature={"z0": 301.0, "z1": 301.0},
                                    element_order=2)
        temperature, space = heat.full_temperature, QuadraticMesh3D(mesh)
        bottom = np.unique(space.lift_faces(np.asarray(mesh.tagged_faces["z0"])))
        top = np.unique(space.lift_faces(np.asarray(mesh.tagged_faces["z1"])))
    fixed = {(int(n), c): 0.0 for n in bottom for c in range(3)}
    fixed.update({(int(n), 2): 0.0 for n in top})
    return solve_linear_buckling_3d(space, youngs_modulus={"steel": E}, poisson_ratio={"steel": NU},
                                    prescribed_displacement=dict(sorted(fixed.items())), temperature=temperature,
                                    stress_free_temperature=300.0, linear_expansion_coefficient={"steel": ALPHA},
                                    mode_count=2)


@pytest.mark.parametrize("order", [1, 2])
def test_bt1_the_run_is_galerkin_called_directly_and_the_read_back(order):
    data = column(order=order)
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    built = build_thermal3d_mesh(copy.deepcopy(data))
    mesh = getattr(built, "mesh", built)
    direct = _direct(mesh, order)
    want = _sha(direct.load_factor, direct.buckling_displacement, direct.relative_residual)
    assert _sha(result.load_factor, result.buckling_displacement, result.relative_residual) == want
    buf = io.BytesIO()
    np.savez(buf, **mesh3d_to_arrays(built, copy.deepcopy(data)))
    buf.seek(0)
    with np.load(buf) as f:
        back = mesh3d_from_arrays({k: f[k] for k in f.files}, copy.deepcopy(data))
    other = solve_buckling3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False)
    assert _sha(other.load_factor, other.buckling_displacement, other.relative_residual) == want
    summary = result.summary()
    assert summary["load_factor_scope"].startswith("a load factor multiplies every mechanical load and the temperature")
    assert summary["maximum_temperature"]["value"] == pytest.approx(301.0, abs=1e-9)
    assert summary.get("element_order") == order
    print("BT1", order, result.load_factor)


# ----------------------------------------------------------------------------- BT2

def test_bt2_the_clamped_guided_thermal_column_at_element_order_2():
    result = run(Document.from_dict(column(40, 5.0, 2)), verbose=False)
    error = result.load_factor[0] / REFERENCE[40] - 1
    split = result.load_factor[1] / result.load_factor[0] - 1
    linear = run(Document.from_dict(column(40, 5.0, 1)), verbose=False)
    print("BT2 L/b 40, 5 mm: P2", result.load_factor, f"error {error:.4%}, lambda2/lambda1 - 1 {split:.2e}; P1",
          linear.load_factor, f"{linear.load_factor[0] / REFERENCE[40] - 1:.2%} (recorded)")
    assert abs(error) <= 0.01


# ----------------------------------------------------------------------------- BT3

@pytest.mark.parametrize("order", [1, 2])
def test_bt3_only_the_rise_matters_and_the_factor_scales_with_it(order):
    one = run(Document.from_dict(column(order=order)), verbose=False).load_factor
    two = run(Document.from_dict(column(order=order, rise=2.0)), verbose=False).load_factor
    shifted = run(Document.from_dict(column(order=order, free=350.0)), verbose=False).load_factor
    print("BT3", order, one, two, shifted)
    assert np.max(np.abs(2 * two / one - 1)) <= 1e-12
    assert np.max(np.abs(shifted / one - 1)) <= 1e-9


# ----------------------------------------------------------------------------- BT6

@pytest.fixture
def no_solve(monkeypatch):
    import galerkin.buckling3d as gb
    import galerkin.thermal3d as gt
    monkeypatch.setattr(gb, "solve_linear_buckling_3d", lambda *a, **k: pytest.fail("solved"))
    monkeypatch.setattr(gt, "solve_steady_heat_3d", lambda *a, **k: pytest.fail("solved"))


def _refusal(data):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    return err.value


def test_bt6_a_stress_free_temperature_without_a_heat_key_and_the_reverse(no_solve):
    data = column()
    del data["physics"]["buckling"]["prescribed_temperature"]
    err = _refusal(data)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.buckling.stress_free_temperature")
    assert "thermal prestress" in str(err)
    data = column()
    del data["physics"]["buckling"]["stress_free_temperature"]
    err = _refusal(data)
    assert (err.code, err.path) == ("E-KEY-MISSING", "physics.buckling.prescribed_temperature")
    assert "needs stress_free_temperature" in str(err)


@pytest.mark.parametrize("key", ["linear_expansion_coefficient", "thermal_conductivity"])
def test_bt6_a_material_without_a_thermal_constant(key, no_solve):
    data = column()
    del data["materials"]["steel"][key]
    err = _refusal(data)
    assert err.code == "E-PROPERTY-MISSING" and err.path == f"materials.steel.{key}"


def test_bt6_element_order_three_and_the_ten_node_size_bound(no_solve, monkeypatch):
    err = _refusal(column(order=3))
    assert [(d.code, d.path) for d in err.diagnostics] == [("E-VALUE-FORM", "physics.buckling.element_order")]
    import simcase.mechanics3d as m3
    monkeypatch.setattr(m3, "MAXIMUM_FACTORED_UNKNOWNS_P2", 3000)
    err = _refusal(column(order=2))
    assert (err.code, err.path) == ("E-MESH-COUNT", "mesh.element_size")
    assert "at element_order 2; the limit is 3,000" in str(err)


def test_bt6_no_mechanical_load_and_no_thermal_prestress(no_solve):
    data = column()
    for key in ("stress_free_temperature", "prescribed_temperature"):
        del data["physics"]["buckling"][key]
    err = _refusal(data)
    assert (err.code, err.path) == ("E-KEY-MISSING", "physics.buckling")
    assert "a buckling study needs a load" in str(err) and "or a thermal prestress" in str(err)


def test_bt6_no_rise_and_cooling():
    err = _refusal(column(rise=0.0))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.buckling") and "prestress is zero" in str(err)
    err = _refusal(column(rise=-1.0))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.buckling.mode_count")
    assert "no positive load factor" in str(err)
