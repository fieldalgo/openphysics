# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``orthotropic`` materials and ``material_axes`` of ``mechanics.elasticity3d`` and ``mechanics.thermoelastic3d``.

Registered before the implementation (2026-12-23); errors are relative to the largest reference value:

- D1: a record holding isotropic constants gives the isotropic document's u, sigma and reactions within 1e-11,
  for both kinds on the extrude, meshloom and builder routes.
- D2: a document equals galerkin called directly on its mesh bit for bit (both kinds, ten-node elements too, with
  an isotropic region and one turned 30 degrees).
- D3: (a) a box held on all six faces and heated uniformly has sigma = -C alpha dT, with material axes turned
  0.7 rad about [1, 2, 3], within 1e-9 of refsol's tensor; (b) tension along and across the fibre gives E1, E2 and
  the Poisson ratios within 1e-9.
- D4: the curvatures of a [0/90] laminate cooled by 100 K are 1.257569717 1/m, of opposite sign, within 1 %. The
  model is a quarter plate on a soft pad under its centre, whose influence is part of the error.
- D10: refusals before any solve, with their code and path.
- D11: swapped axes and an ignored rotation each fail D3. A reversed shear order was registered to fail D3 or D4
  too, but C alpha of an orthotropic solid holds no shear modulus and the laminate's curvature hardly any; it is
  checked instead against refsol under a skew traction (changed after that measurement).
"""
import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.elasticity3d  # noqa: E402
import galerkin.thermal3d  # noqa: E402
import galerkin.thermoelasticity3d  # noqa: E402
from galerkin import QuadraticMesh3D  # noqa: E402
from galerkin.anisotropic_material import (isotropic_elasticity_tensor, orthotropic_elasticity_tensor,  # noqa: E402
                                           rotate_elasticity_tensor, rotate_expansion_tensor)
from refsol import anisotropic_elasticity as ref  # noqa: E402
from simcase import Document, DocumentError, anisotropic3d, build_thermal3d_mesh, run  # noqa: E402

ELASTIC, THERMO = "mechanics.elasticity3d", "mechanics.thermoelastic3d"
CARBON = dict(youngs_modulus=(140e9, 10e9, 10e9), poisson_ratio=(.3, .3, .45), shear_modulus=(5e9, 5e9, 3.4e9))
ALPHA = (.5e-6, 30e-6, 30e-6)
CFRP = {"youngs_modulus": ["140 GPa", "10 GPa", "10 GPa"], "poisson_ratio": [0.3, 0.3, 0.45],
        "shear_modulus": ["5 GPa", "5 GPa", "3.4 GPa"],
        "linear_expansion_coefficient": ["0.5 ppm/K", "30 ppm/K", "30 ppm/K"]}
K = {"thermal_conductivity": "1 W/(m K)"}
STEEL = {**K, "youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "linear_expansion_coefficient": "12 ppm/K"}
SHEAR = 200e9 / 2.6
STEEL_RECORD = {**K, "orthotropic": {
    "youngs_modulus": ["200 GPa"] * 3, "poisson_ratio": [0.3] * 3, "shear_modulus": [f"{SHEAR!r} Pa"] * 3,
    "linear_expansion_coefficient": ["12 ppm/K"] * 3}}
AXES_30 = {"axis_1": [np.cos(np.pi / 6), .5, 0], "axis_2": [-.5, np.cos(np.pi / 6), 0]}
PLY_90 = {"axis_1": [0, 1, 0], "axis_2": [-1, 0, 0]}
SIDES = ("x0", "x1", "y0", "y1", "z0", "z1")
EXTRUDE = dict(zip(SIDES, ("left", "right", "bottom", "top", "z0", "z1")))


def document(kind, features, domain, materials, physics, size, background=None):
    component = {"dimension": "3d", "length_unit": "mm", "background": {"material": background}, "features": features,
                 "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), domain))}
    return {"openphysics": "0.3", "name": "solid", "geometry": {"version": 1, "components": {"c": component}},
            "materials": materials, "physics": {"s": {"type": kind, **physics}}, "mesh": {"element_size": size}}


def box(name, x, y, z, material, **more):
    return {"name": name, "type": "box", **dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), (*x, *y, *z))),
            "material": material, **more}


def layer(name, thickness, material, **more):
    return {"name": name, "thickness": thickness, "material": material, **more}


def loads(kind, names=None):
    """A load that uses every stress component's stiffness: a skew traction, or heating between two faces."""
    n = names or dict(zip(SIDES, SIDES))
    if kind == ELASTIC:
        return {"supports": {n["z0"]: "fixed"}, "traction": {n["z1"]: ["1 MPa", "2 MPa", "3 MPa"]}}
    return {"supports": {n["z0"]: "fixed"}, "stress_free_temperature": "300 K",
            "prescribed_temperature": {n["z0"]: "320 K", n["z1"]: "400 K"}}


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def relative(got, want):
    return float(np.abs(np.asarray(got) - want).max() / np.abs(want).max())


# ----------------------------------------------------------------------------- D1

def one_material(route, kind, material):
    if route == "extrude":
        features = [{"name": "stack", "type": "layers", "z0": 0, "layers": [layer("a", 2, "m")]}]
        return document(kind, features, (0, 3, 0, 2, 0, 2), {"m": material}, loads(kind, EXTRUDE), "0.8 mm")
    if route == "meshloom":
        features = [box("block", (0, 3), (0, 2), (0, 2), "m"), box("core", (1, 2), (.5, 1.5), (.5, 1.5), "m")]
        return document(kind, features, (0, 3, 0, 2, 0, 2), {"m": material}, loads(kind), "0.8 mm")
    features = [{"name": "rod", "type": "cylinder", "cx": 1.5, "cy": 1, "r": .6, "zmin": 0, "zmax": 2, "material": "m"}]
    return document(kind, features, (0, 3, 0, 2, 0, 2), {"m": material}, loads(kind), "0.8 mm", background="m")


@pytest.mark.parametrize("kind", [ELASTIC, THERMO])
@pytest.mark.parametrize("route", ["extrude", "meshloom", "builder"])
def test_d1_isotropic_constants_in_a_record(route, kind):
    plain, record = (solve(one_material(route, kind, m)) for m in (STEEL, STEEL_RECORD))
    assert plain.route == record.route == route
    errors = [relative(getattr(record, k), getattr(plain, k)) for k in ("displacement", "stress", "reaction_force")]
    print("D1", route, kind, errors)
    assert max(errors) <= 1e-11


# ----------------------------------------------------------------------------- D2

def two_regions(kind, **physics):
    """A carbon layer turned 30 degrees about z on a steel layer."""
    features = [box("base", (0, 3), (0, 2), (0, 1), "steel"), box("ply", (0, 3), (0, 2), (1, 2), "cfrp")]
    return document(kind, features, (0, 3, 0, 2, 0, 2), {"steel": STEEL, "cfrp": {**K, "orthotropic": CFRP}},
                    {**loads(kind), "material_axes": {"ply": AXES_30}, **physics}, "0.8 mm")


def direct_materials(mesh, axes):
    carbon = rotate_elasticity_tensor(elasticity_tensor=orthotropic_elasticity_tensor(**CARBON), orientation=axes)
    alpha = rotate_expansion_tensor(linear_expansion_coefficient=np.array([*ALPHA, 0, 0, 0]), orientation=axes)
    steel = isotropic_elasticity_tensor(youngs_modulus=200e9, poisson_ratio=.3)
    assert set(mesh.region_names) == {"base", "ply"}
    return {"base": steel, "ply": carbon}, {"base": np.array([12e-6] * 3 + [0.] * 3), "ply": alpha}


@pytest.mark.parametrize("kind,order", [(ELASTIC, 1), (THERMO, 1), (THERMO, 2)])
def test_d2_document_equals_the_direct_solve(kind, order):
    data = two_regions(kind, **({"element_order": 2} if order == 2 else {}))
    result = solve(data)
    mesh = build_thermal3d_mesh(copy.deepcopy(data)).mesh
    x = np.array([[np.cos(np.pi / 6), -.5, 0], [.5, np.cos(np.pi / 6), 0], [0, 0, 1]])
    tensors, alphas = direct_materials(mesh, x)
    space = mesh if order == 1 else QuadraticMesh3D(mesh)
    z = space.nodes[:, 2]
    held = {(int(n), c): 0. for n in np.flatnonzero(z == z.min()) for c in range(3)}
    if kind == ELASTIC:
        solid = galerkin.elasticity3d.solve_elasticity_3d(mesh, elasticity_tensor=tensors, prescribed_displacement=held,
                                                          traction={"z1": [1e6, 2e6, 3e6]})
    else:
        fixed = {int(n): t for t, face in ((320., z.min()), (400., z.max())) for n in np.flatnonzero(z == face)}
        heat = galerkin.thermal3d.solve_steady_heat_3d(
            mesh, thermal_conductivity=1., prescribed_temperature=dict(sorted(fixed.items())),
            **({"element_order": 2} if order == 2 else {}))
        solid = galerkin.thermoelasticity3d.solve_thermoelasticity_3d(
            space, elasticity_tensor=tensors, linear_expansion_coefficient=alphas, stress_free_temperature=300.,
            temperature=heat.temperature if order == 1 else heat.full_temperature, prescribed_displacement=held)
    for key in ("displacement", "stress", "strain", "reaction_force"):
        np.testing.assert_array_equal(getattr(result, key), getattr(solid, key), err_msg=key)


# ----------------------------------------------------------------------------- D3 and D11

def turn(axis, angle):
    k = np.asarray(axis, float) / np.linalg.norm(axis)
    cross = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


def clamped_error():
    """sigma of a held, heated box against -C alpha dT, both built by refsol from the turned axes."""
    r = turn([1, 2, 3], .7)
    axes = {"axis_1": (2.5 * r[:, 0]).tolist(), "axis_2": (.3 * r[:, 1]).tolist()}
    data = document(THERMO, [box("ply", (0, 2), (0, 2), (0, 2), "cfrp")], (0, 2, 0, 2, 0, 2),
                    {"cfrp": {**K, "orthotropic": CFRP}},
                    {"supports": dict.fromkeys(SIDES, "fixed"), "stress_free_temperature": "300 K",
                     "prescribed_temperature": {"z0": "400 K"}, "material_axes": {"ply": axes}}, "0.8 mm")
    six = ref.elasticity_tensor(**CARBON, orientation=r)
    alpha = r @ np.diag(ALPHA) @ r.T
    pairs = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
    components = -100 * six @ [alpha[i, j] * (1 if i == j else 2) for i, j in pairs]
    want = np.empty((3, 3))
    for value, (i, j) in zip(components, pairs):
        want[i, j] = want[j, i] = value
    assert np.abs(want[np.triu_indices(3, 1)]).min() > .02 * np.abs(want).max()          # the shear is exercised
    return relative(solve(data).stress, np.broadcast_to(want, (1, 3, 3)))


def tension_error(axes):
    """(E, contraction ratios across y and z) under tension along x."""
    data = document(ELASTIC, [box("bar", (0, 3), (0, 2), (0, 2), "cfrp")], (0, 3, 0, 2, 0, 2),
                    {"cfrp": {"orthotropic": {k: v for k, v in CFRP.items() if k[0] != "l"}}},
                    {"supports": dict.fromkeys(("x0", "y0", "z0"), "roller"),
                     "traction": {"x1": ["10 MPa", "0 MPa", "0 MPa"]},
                     **({"material_axes": {"bar": axes}} if axes else {})}, "0.8 mm")
    strain = solve(data).strain
    assert np.ptp(strain, axis=0).max() <= 1e-9 * np.abs(strain).max()
    exx, eyy, ezz = np.diagonal(strain.mean(axis=0))
    return 10e6 / exx, -eyy / exx, -ezz / exx


def test_d3_a_held_and_heated_box_with_turned_axes():
    error = clamped_error()
    print("D3a", error)
    assert error <= 1e-9


@pytest.mark.parametrize("axes,want", [(None, (140e9, .3, .3)), (PLY_90, (10e9, .3 / 14, .45))], ids=["0", "90"])
def test_d3_tension_along_and_across_the_fibre(axes, want):
    got = tension_error(axes)
    print("D3b", got)
    np.testing.assert_allclose(got, want, rtol=1e-9)


@pytest.mark.parametrize("fault", ["swapped axes", "ignored rotation"])
def test_d11_faults_are_caught(fault, monkeypatch):
    make = anisotropic3d.axes_matrix
    swap = np.array([[0., 1, 0], [1, 0, 0], [0, 0, -1]])
    monkeypatch.setattr(anisotropic3d, "axes_matrix", lambda entry, path: (
        make(entry, path) @ swap if fault == "swapped axes" else np.eye(3)))
    error = clamped_error()
    print("D11", fault, error)
    assert error > 1e-3


def shear_error():
    """The stress of a loaded document against refsol's C times its strain."""
    data = two_regions(ELASTIC)
    result = solve(data)
    turned = np.column_stack([AXES_30["axis_1"], AXES_30["axis_2"], [0, 0, 1]])
    ply = result.mesh.regions == result.mesh.region_names.index("ply")
    e = result.strain[ply]
    six = np.stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], 2 * e[:, 1, 2], 2 * e[:, 0, 2], 2 * e[:, 0, 1]], axis=1)
    want = six @ ref.elasticity_tensor(**CARBON, orientation=turned)
    s = result.stress[ply]
    return relative(np.stack([s[:, 0, 0], s[:, 1, 1], s[:, 2, 2], s[:, 1, 2], s[:, 0, 2], s[:, 0, 1]], axis=1), want)


def test_the_shear_order_is_refsols(monkeypatch):
    assert shear_error() <= 1e-9
    make = anisotropic3d._stiffness
    monkeypatch.setattr(anisotropic3d, "_stiffness", lambda name, record: make(
        name, {**record, "shear_modulus": list(record["shear_modulus"])[::-1]}))
    error = shear_error()
    print("D11 reversed shear order", error)
    assert error > 1e-3


# ----------------------------------------------------------------------------- D4

def test_d4_warpage_of_a_cross_ply_laminate():
    layers = [layer("lower", 1, "cfrp", region="ply_0"), layer("upper", 1, "cfrp", region="ply_90")]
    features = [{"name": "stack", "type": "layers", "z0": 0, "layers": layers},
                box("pad", (0, 1), (0, 1), (-.5, 0), "pad")]
    pad = {**K, "youngs_modulus": "1 MPa", "poisson_ratio": 0.3, "linear_expansion_coefficient": "0 ppm/K"}
    result = solve(document(
        THERMO, features, (0, 20, 0, 20, -.5, 2), {"cfrp": {**K, "orthotropic": CFRP}, "pad": pad},
        {"stress_free_temperature": "393 K", "prescribed_temperature": {"pad.z0": "293 K"}, "element_order": 2,
         "supports": {"pad.z0": "fixed", "x0": "roller", "y0": "roller"}, "material_axes": {"ply_90": PLY_90}}, "1.6 mm"))
    assert (result.mesh.num_nodes, result.mesh.num_tets, 3 * result.quadratic.num_nodes) == (959, 3342, 17934)
    x, y, z = result.node_coordinates.T
    centre = (np.abs(z - 1e-3) < 1e-9) & (x <= 10e-3 + 1e-9) & (y <= 10e-3 + 1e-9)
    x, y = x[centre], y[centre]
    basis = np.column_stack([np.ones(len(x)), x, y, x**2 / 2, y**2 / 2, x * y])
    size = np.abs(basis).max(axis=0)
    fit = np.linalg.lstsq(basis / size, result.displacement[centre, 2], rcond=None)[0] / size
    print("D4", fit[3:5], fit[3:5] / [1.257569717, -1.257569717] - 1)
    np.testing.assert_allclose(fit[3:5], [1.257569717, -1.257569717], rtol=.01)


def test_a_poisson_ratio_above_one_half_is_taken_where_the_moduli_allow_it():
    wood = {"youngs_modulus": ["12 GPa", "0.9 GPa", "0.5 GPa"], "poisson_ratio": [0.37, 0.5, 0.67],
            "shear_modulus": ["0.8 GPa", "0.7 GPa", "0.07 GPa"]}
    data = document(ELASTIC, [box("bar", (0, 1), (0, 1), (0, 1), "wood")], (0, 1, 0, 1, 0, 1), {"wood": {"orthotropic": wood}},
                    {"supports": dict.fromkeys(("x0", "y0", "z0"), "roller"),
                     "traction": {"y1": ["0 MPa", "1 MPa", "0 MPa"]}}, "1 mm")
    exx, eyy, ezz = np.diagonal(solve(data).strain.mean(axis=0))
    np.testing.assert_allclose([1e6 / eyy, -ezz / eyy], [.9e9, .67], rtol=1e-9)


# ----------------------------------------------------------------------------- notes and the summary

def test_the_summary_names_the_axes_and_warns_about_von_mises():
    result = solve(two_regions(ELASTIC))
    s = result.summary()
    assert set(s["material_axes"]) == {"ply"}
    assert s["material_axes"]["ply"]["axis_3"] == {"unit": "1", "values": [0.0, 0.0, 1.0]}
    assert "isotropic" in s["von_mises_note"] and s["von_mises_note"] in result.doc.summary()
    assert s["materials"]["cfrp"]["orthotropic"]["youngs_modulus"] == {"unit": "Pa", "values": [140e9, 10e9, 10e9]}
    plain = solve(one_material("extrude", ELASTIC, STEEL))
    assert not {"material_axes", "von_mises_note"} & set(plain.summary())
    assert "von Mises" not in plain.doc.summary()


def test_default_axes_are_noted_once_and_an_unread_expansion_too():
    data = two_regions(ELASTIC)
    del data["physics"]["s"]["material_axes"]
    found = [(d.code, d.path) for d in solve(data).doc.diagnostics if d.code in ("I-DEFAULT-AXES", "I-UNUSED-PROPERTY")]
    assert found.count(("I-DEFAULT-AXES", "physics.s.material_axes")) == 1
    assert found.count(("I-UNUSED-PROPERTY", "materials.cfrp.orthotropic.linear_expansion_coefficient")) == 1
    codes = [d.code for d in Document.from_dict(two_regions(THERMO)).diagnostics]
    assert "I-DEFAULT-AXES" not in codes and "I-UNUSED-PROPERTY" not in codes


# ----------------------------------------------------------------------------- D10

def record(**change):
    def edit(d):
        d["materials"]["cfrp"]["orthotropic"].update(change)
        for key in [k for k, v in change.items() if v is None]:
            del d["materials"]["cfrp"]["orthotropic"][key]
    return edit


def axes(table):
    return lambda d: d["physics"]["s"].update(material_axes=table)


O = "materials.cfrp.orthotropic"
A = "physics.s.material_axes"
REFUSALS = {
    "both": (lambda d: d["materials"]["cfrp"].update(youngs_modulus="1 GPa"), "E-CONTRACT",
             "materials.cfrp.youngs_modulus", "isotropic or orthotropic"),
    "both expansions": (lambda d: d["materials"]["cfrp"].update(linear_expansion_coefficient="1 ppm/K"), "E-CONTRACT",
                        "materials.cfrp.linear_expansion_coefficient", "isotropic or orthotropic"),
    "two moduli": (record(youngs_modulus=["140 GPa", "10 GPa"]), "E-CONTRACT", f"{O}.youngs_modulus", "E1, E2, E3"),
    "one ratio": (record(poisson_ratio=0.3), "E-CONTRACT", f"{O}.poisson_ratio", "nu12, nu13, nu23"),
    "two expansions": (record(linear_expansion_coefficient=["1 ppm/K", "2 ppm/K"]), "E-CONTRACT",
                       f"{O}.linear_expansion_coefficient", "alpha1, alpha2, alpha3"),
    "no shear": (record(shear_modulus=None), "E-KEY-MISSING", f"{O}.shear_modulus", "shear_modulus"),
    "no expansion": (record(linear_expansion_coefficient=None), "E-PROPERTY-MISSING",
                     f"{O}.linear_expansion_coefficient", "expansion"),
    "ratio over its limit": (record(poisson_ratio=[0.3, 0.3, 1.01]), "E-DOMAIN", f"{O}.poisson_ratio",
                             "nu23"),
    "negative modulus": (record(youngs_modulus=["140 GPa", "-10 GPa", "10 GPa"]), "E-DOMAIN", f"{O}.youngs_modulus[1]",
                         "must be > 0"),
    "not perpendicular": (axes({"ply": {"axis_1": [1, 0, 0], "axis_2": [1e-6, 1, 0]}}), "E-CONTRACT",
                          f"{A}.ply.axis_2", "perpendicular"),
    "zero axis": (axes({"ply": {"axis_1": [0, 0, 0], "axis_2": [0, 1, 0]}}), "E-CONTRACT", f"{A}.ply.axis_1", "nonzero"),
    "two components": (axes({"ply": {"axis_1": [1, 0], "axis_2": [0, 1, 0]}}), "E-CONTRACT", f"{A}.ply.axis_1", "nonzero"),
    "one axis": (axes({"ply": {"axis_1": [1, 0, 0]}}), "E-KEY-MISSING", f"{A}.ply.axis_2", "axis_2"),
    "unknown region": (axes({"plies": AXES_30}), "E-SELECTION-UNKNOWN", f"{A}.plies", "its own region"),
    "isotropic region": (axes({"base": AXES_30}), "E-CONTRACT", f"{A}.base", "isotropic material"),
}


def refusal(data):
    with pytest.raises(DocumentError) as err:
        solve(data)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1
    return errors[0].code, errors[0].path, errors[0].message


@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.elasticity3d, "solve_elasticity_3d", boom)
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", boom)
    monkeypatch.setattr(galerkin.thermoelasticity3d, "solve_thermoelasticity_3d", boom)


@pytest.mark.parametrize("name", REFUSALS)
def test_d10_refusals(name, no_solve):
    change, code, path, words = REFUSALS[name]
    data = two_regions(THERMO)
    data["materials"]["cfrp"]["orthotropic"] = copy.deepcopy(CFRP)
    change(data)
    got = refusal(data)
    assert got[:2] == (code, path), got
    assert words in got[2], got


@pytest.mark.parametrize("kind", ["modes3d", "harmonic3d", "transient3d", "buckling3d", "contact3d", "plasticity3d",
                                  "hyperelasticity3d", "topology3d", "transient_thermoelastic3d",
                                  "finite_strain_plasticity3d", "prestressed_modes3d", "rotating_modes3d"])
def test_d10_other_3d_kinds_refuse_the_record_by_name(kind):
    data = two_regions(ELASTIC)
    data["physics"]["s"] = {"type": f"mechanics.{kind}", "supports": {"z0": "fixed"}}
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    found = {(d.code, d.path): d.message for d in err.value.diagnostics}
    assert "mechanics.elasticity3d" in found["E-CONTRACT", O]


@pytest.mark.parametrize("kind", ["modes3d", "prestressed_modes3d", "rotating_modes3d"])
def test_modal_kinds_say_why_they_take_no_material_axes(kind):
    data = two_regions(ELASTIC)
    data["physics"]["s"] = {"type": f"mechanics.{kind}", "supports": {"z0": "fixed"}, "material_axes": {"ply": AXES_30}}
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    found = {d.path: (d.code, d.message) for d in err.value.diagnostics}
    assert found[A][0] == "E-CONTRACT" and f"mechanics.{kind} takes isotropic materials only" in found[A][1]
    assert not any(code == "E-KEY-UNKNOWN" for code, _ in found.values())


@pytest.mark.parametrize("kind", ["elasticity3d", "thermoelastic3d", "hygrothermal3d", "transient_thermoelastic3d"])
def test_a_component_held_at_zero_is_not_called_a_nonzero_displacement(kind):
    data = two_regions(ELASTIC)
    data["physics"]["s"] = {"type": f"mechanics.{kind}", "supports": {"z0": "fixed"},
                            "prescribed_displacement": {"x0": {"x": "0 mm"}}}
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    found = {d.path: d.message for d in err.value.diagnostics}
    assert "neither zero components nor a moving support" in found["physics.s.prescribed_displacement"]
