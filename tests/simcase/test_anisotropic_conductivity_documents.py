# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal_conductivity`` of three values along the material axes, in ``thermal.steady3d``, ``thermal.transient3d``
and ``mechanics.thermoelastic3d``.

Registered before the implementation (2026-12-23); errors are relative to the largest rise over the reference:

- G1: a document equals galerkin called directly on its mesh, bit for bit: steady and transient on the extrude and
  meshloom routes, thermal stress with linear and ten-node elements, with and without ``material_axes``.
- G2: a cube of k = (4, 1, 0.25) W/(m K) with a uniform source and cold faces against the triple series: L2 <= 1 %
  with 16 cells along a side of the symmetric eighth.
- G3: the same cube with its axes turned by 90 degrees and its values reordered: <= 1e-11.
- G4: transient heat of k = D C and capacity C is a moisture document of the same D: <= 1e-11. Both use one solver, so
  this checks the reading and the units. A heat document may not start with a jump at a fixed temperature, so the
  jump is given to the solver beside the inputs the document makes.
- G7: the homogenized conductivity of a two-layer cell, written as three values, conducts what the drawn layers do and
  what the laminate formulas say, along and across layers stacked along x and along z: <= 1e-9.
- G8: refusals before any solve, with their code and path.
- G9: swapped axes, ignored axes, a thermal stress whose heat step ignores the directions and a smallest conductivity
  read from tensor entries are each caught.
"""
import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.thermal3d  # noqa: E402
import galerkin.transient_heat3d  # noqa: E402
from galerkin.anisotropic_material import principal_tensor  # noqa: E402
from simcase import Document, DocumentError, anisotropic3d, thermal_transient3d  # noqa: E402
from test_anisotropic3d_documents import (AXES_30, CFRP, SIDES, STEEL, THERMO, box, document, layer, refusal,  # noqa: E402
                                          relative, solve)

STEADY, TRANSIENT = "thermal.steady3d", "thermal.transient3d"
VALUES = (18.0, 6.0, 0.5)
C, S = np.cos(np.pi / 6), 0.5
TURN = np.array([[C, -S, 0], [S, C, 0], [0, 0, 1]])


def watts(values):
    return [f"{v!r} W/(m K)" for v in values]


def board(kind, route="meshloom", axes=True, k=VALUES, **physics):
    """A board of three values, turned 30 degrees about z or not, under a layer of 2 W/(m K); 3 x 2 x 2 mm."""
    if route == "extrude":
        features = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
            layer("low", 1, "fr4", region="board"), layer("up", 1, "mould", region="lid")]}]
    else:
        features = [box("board", (0, 3), (0, 2), (0, 1), "fr4"), box("lid", (0, 3), (0, 2), (1, 2), "mould")]
    side = "left" if route == "extrude" else "x0"
    entry = {"prescribed_temperature": {side: "300 K"}, "heat_source_density": {"lid": "2e7 W/m^3"},
             "convection": {"z1": {"heat_transfer_coefficient": "500 W/(m^2 K)", "ambient_temperature": "350 K"}}}
    if axes:
        entry["material_axes"] = {"board": AXES_30}
    materials = {"fr4": {"thermal_conductivity": watts(k)}, "mould": {"thermal_conductivity": "2 W/(m K)"}}
    if kind == TRANSIENT:
        entry["initial_temperature"] = "300 K"
        for m, c in (("fr4", "2e6 J/(m^3 K)"), ("mould", "1.5e6 J/(m^3 K)")):
            materials[m]["volumetric_heat_capacity"] = c
    if kind == THERMO:
        entry.update(supports={"z0": "fixed"}, stress_free_temperature="300 K")
        materials["fr4"]["orthotropic"] = CFRP
        materials["mould"] = {**STEEL, "thermal_conductivity": "2 W/(m K)"}
    data = document(kind, features, (0, 3, 0, 2, 0, 2), materials, {**entry, **physics}, "0.8 mm")
    if kind == TRANSIENT:
        data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.1, 0.3, 1]}}
    return data


def direct_heat(mesh, kind, axes, order=1):
    """The board solved by galerkin alone."""
    side = "left" if "left" in mesh.tagged_faces else "x0"
    data = {"thermal_conductivity": {"board": principal_tensor(principal_values=VALUES, orientation=TURN if axes else np.eye(3)),
                                     "lid": 2.0},
            "prescribed_temperature": dict.fromkeys(np.unique(mesh.tagged_faces[side]).tolist(), 300.0),
            "heat_source_density": {"board": 0.0, "lid": 2e7}, "convection": {"z1": (500.0, 350.0)}}
    if order == 2:
        return galerkin.thermal3d.solve_steady_heat_3d(mesh, element_order=2, **{**data, "prescribed_temperature": {side: 300.0}})
    if kind != TRANSIENT:
        return galerkin.thermal3d.solve_steady_heat_3d(mesh, **data)
    return galerkin.transient_heat3d.solve_transient_heat_3d(
        mesh, volumetric_heat_capacity={"board": 2e6, "lid": 1.5e6}, time=np.array([0, 0.1, 0.3, 1]),
        initial_temperature=np.full(mesh.num_nodes, 300.0), **data)


# ----------------------------------------------------------------------------- G1

@pytest.mark.parametrize("axes", [True, False], ids=["turned", "global"])
@pytest.mark.parametrize("route", ["extrude", "meshloom"])
@pytest.mark.parametrize("kind", [STEADY, TRANSIENT])
def test_g1_heat_documents_equal_the_direct_solves(kind, route, axes):
    result = solve(board(kind, route, axes))
    assert result.route == route
    want = direct_heat(result.mesh, kind, axes)
    np.testing.assert_array_equal(result.temperature, want.temperature)
    np.testing.assert_array_equal(result.solution.reaction_heat_rate, want.reaction_heat_rate)
    if kind == STEADY:
        np.testing.assert_array_equal(result.heat_flux, want.heat_flux)


def stress_document_is_direct(order, axes):
    result = solve(board(THERMO, axes=axes, element_order=order))
    want = direct_heat(result.mesh, THERMO, axes, order)
    np.testing.assert_array_equal(result.temperature, want.temperature if order == 1 else want.full_temperature)
    np.testing.assert_array_equal(result.heat.heat_flux, want.heat_flux)


@pytest.mark.parametrize("axes", [True, False], ids=["turned", "global"])
@pytest.mark.parametrize("order", [1, 2])
def test_g1_thermal_stress_reads_the_directions(order, axes):
    stress_document_is_direct(order, axes)


# ----------------------------------------------------------------------------- G2 and G3

CUBE = (4.0, 1.0, 0.25)


def cube(k=CUBE, axes=None):
    """One eighth of a 1 mm cube: 0.5 mm with 16 cells along a side, three faces of symmetry, three at 300 K."""
    entry = {"prescribed_temperature": dict.fromkeys(("right", "top", "z1"), "300 K"), "heat_source_density": "1e9 W/m^3"}
    if axes:
        entry["material_axes"] = {"cube": axes}
    return document(STEADY, [{"name": "s", "type": "layers", "z0": 0, "layers": [layer("cube", .5, "m", region="cube")]}],
                    (0, .5, 0, .5, 0, .5), {"m": {"thermal_conductivity": watts(k)}}, entry, "0.03125 mm")


def series(points, terms=39):
    """The rise of the whole cube, centred at the origin: 1 mm sides, 1e9 W/m^3."""
    n = np.arange(1, terms + 1, 2)
    sign = (-1.0) ** ((n - 1) // 2)
    wave = [sign * np.cos(np.pi * np.outer(points[:, d] * 1e3, n)) / n for d in range(3)]
    k = np.array(CUBE)
    bottom = k[0] * (n ** 2)[:, None, None] + k[1] * (n ** 2)[None, :, None] + k[2] * (n ** 2)[None, None, :]
    return 64 * 1e9 * 1e-6 / np.pi ** 5 * np.einsum("pi,pj,pk,ijk->p", *wave, 1 / bottom, optimize=True)


@pytest.fixture(scope="module")
def cooled():
    return solve(cube())


def test_g2_a_cube_against_the_triple_series(cooled):
    mesh = cooled.mesh
    corners, volumes = mesh.nodes[mesh.tets], mesh.volumes()
    assert mesh.num_tets >= 5 * 16 ** 3 and np.isclose(volumes.sum(), 0.125e-9, atol=0)
    error = norm = 0.0
    for w, b in ((-0.8, [.25] * 4), *((0.45, np.full(4, 1 / 6) + np.eye(4)[i] / 3) for i in range(4))):  # degree 3
        points = np.einsum("n,tnd->td", b, corners)
        want = series(points)
        error += w * (volumes @ (cooled.temperature[mesh.tets] @ b - 300 - want) ** 2)
        norm += w * (volumes @ want ** 2)
    print("G2", np.sqrt(error / norm), mesh.num_tets, cooled.temperature.max() - 300)
    assert np.sqrt(error / norm) <= 0.01


def turned_error(cooled):
    """Axis 1 along y, 2 along z and 3 along x: the values there are the cube's ky, kz and kx."""
    turned = solve(cube((1.0, 0.25, 4.0), {"axis_1": [0, 1, 0], "axis_2": [0, 0, 1]}))
    return relative(turned.temperature - 300, cooled.temperature - 300)


def test_g3_turned_axes_and_reordered_values_are_the_same_cube(cooled):
    error = turned_error(cooled)
    print("G3", error)
    assert error <= 1e-11


# ----------------------------------------------------------------------------- G4

def test_g4_transient_heat_is_a_moisture_document():
    features = [box("board", (0, 3), (0, 2), (0, 1), "fr4"), box("lid", (0, 3), (0, 2), (1, 2), "mould")]
    diffusion, capacity = (8e-12, 4e-12, 0.5e-12), 5.0
    study = {"type": "transient", "time": {"unit": "s", "values": [0, 1e4, 3e4, 1e5]}}
    axes = {"material_axes": {"board": AXES_30}}
    wet = document("moisture.transient3d", features, (0, 3, 0, 2, 0, 2), {
        "fr4": {"diffusion_coefficient": [f"{d!r} m^2/s" for d in diffusion], "saturated_moisture_concentration": "5 kg/m^3"},
        "mould": {"diffusion_coefficient": "2e-12 m^2/s", "saturated_moisture_concentration": "3 kg/m^3"}},
        {"initial_relative_humidity": 0.1, "prescribed_relative_humidity": {"z1": 0.85}, **axes}, "0.8 mm")
    hot = document(TRANSIENT, features, (0, 3, 0, 2, 0, 2), {
        "fr4": {"thermal_conductivity": watts(d * capacity for d in diffusion), "volumetric_heat_capacity": "5 J/(m^3 K)"},
        "mould": {"thermal_conductivity": watts([2e-12 * 3])[0], "volumetric_heat_capacity": "3 J/(m^3 K)"}},
        {"initial_temperature": "300 K", "prescribed_temperature": {"z1": "300 K"}, **axes}, "0.8 mm")
    wet, hot = solve({**wet, "study": study}), solve({**hot, "study": study})
    np.testing.assert_array_equal(wet.mesh.nodes, hot.mesh.nodes)
    mesh, inputs, *_ = thermal_transient3d.solver_inputs(hot.doc, hot.mesh, hot.built)
    start = np.full(mesh.num_nodes, 0.1)
    start[list(inputs["prescribed_temperature"])] = 0.85
    inputs.update(initial_temperature=start, prescribed_temperature=dict.fromkeys(inputs["prescribed_temperature"], 0.85))
    heat = galerkin.transient_heat3d.solve_transient_heat_3d(mesh, **inputs)
    error = relative(heat.temperature[1:] - 0.1, wet.relative_humidity[1:] - 0.1)     # sample 0 is before the jump
    print("G4", error)
    assert error <= 1e-11


# ----------------------------------------------------------------------------- G7

FRACTION, LAYER_K = (0.25, 0.75), (20.0, 0.4)


def stack(axis, cells):
    """``cells`` cells of 1 mm, two layers each, stacked along ``axis``; the other sides 1 mm."""
    size = [1.0] * 3
    size[axis] = float(cells)
    features = []
    for i in range(cells):
        for j, (a, b) in enumerate(((0, FRACTION[0]), (FRACTION[0], 1))):
            sides = [(0, 1)] * 3
            sides[axis] = (i + a, i + b)
            features.append(box(f"s{i}_{j}", *sides, f"m{j}"))
    domain = [v for s in size for v in (0, s)]
    return features, domain, {f"m{j}": {"thermal_conductivity": watts([k])[0]} for j, k in enumerate(LAYER_K)}


def conducted(features, domain, materials, flow):
    """The heat rate (W) for 10 K between the two faces across ``flow``."""
    low, high = SIDES[2 * flow:2 * flow + 2]
    result = solve(document(STEADY, features, domain, materials, {"prescribed_temperature": {low: "300 K", high: "310 K"}},
                            "0.3 mm"))
    return result.summary()["reaction_heat_rate_by_boundary"][high]["value"]


@pytest.mark.parametrize("axis", [0, 2], ids=["stacked along x", "stacked along z"])
def test_g7_a_homogenized_cell_conducts_like_its_layers(axis):
    features, domain, materials = stack(axis, 1)
    cell = solve(document("thermal.homogenization3d", features, domain, materials, {"cell": "mirrored_octant"}, "0.3 mm")).tensor
    # the mirrored cell has the same share of each layer, and its faces match on any mesh
    assert np.abs(cell - np.diag(np.diag(cell))).max() <= 1e-9 * cell.max()
    features, domain, materials = stack(axis, 2)
    block = [box("block", *(tuple(domain[i:i + 2]) for i in (0, 2, 4)), "cell")]
    effective = {"cell": {"thermal_conductivity": watts(float(v) for v in np.diag(cell))}}
    along = np.dot(FRACTION, LAYER_K)
    for flow, exact in ((axis, 1 / np.dot(FRACTION, 1 / np.array(LAYER_K))), (1, along)):
        length, area = domain[2 * flow + 1] * 1e-3, np.prod(domain[1::2]) / domain[2 * flow + 1] * 1e-6
        want = exact * area * 10 / length
        layered = conducted(features, domain, materials, flow)
        smeared = conducted(block, domain, effective, flow)
        print("G7", axis, flow, smeared / layered - 1, smeared / want - 1)
        assert abs(smeared / layered - 1) <= 1e-9 and abs(smeared / want - 1) <= 1e-9


# ----------------------------------------------------------------------------- summaries and notes

def conductivity_range(summary):
    return [summary[f"{end}_thermal_conductivity"]["value"] for end in ("minimum", "maximum")]


@pytest.mark.parametrize("kind", [STEADY, TRANSIENT, THERMO])
def test_the_summary_names_the_axes_and_the_principal_values(kind):
    data = board(kind)
    result = solve(data)
    summary, text = result.summary(), result.doc.summary()
    assert "thermal conductivity along the material axes" in text and "axis_1" in text
    assert set(summary["material_axes"]) == {"board"}
    np.testing.assert_allclose(summary["material_axes"]["board"]["axis_1"]["values"], TURN[:, 0], atol=1e-12)
    assert ("von_mises_note" in summary) == (kind == THERMO)
    assert summary["materials"]["fr4"]["thermal_conductivity"] == {"unit": "W/(m K)", "values": list(VALUES)}
    if kind != TRANSIENT:
        np.testing.assert_allclose(conductivity_range(summary), (0.5, 18.0), rtol=1e-12)
    assert not [d for d in result.doc.diagnostics if d.code == "I-DEFAULT-AXES"]
    plain = Document.from_dict(board(kind, axes=False))
    assert [d.path for d in plain.diagnostics if d.code == "I-DEFAULT-AXES"] == ["physics.s.material_axes"]


def test_a_conductivity_beside_isotropic_constants_and_in_a_scalar_document():
    data = board(THERMO)
    data["materials"]["fr4"] = {**STEEL, "thermal_conductivity": watts(VALUES)}         # axes turn the conductivity alone
    summary = solve(data).summary()
    assert set(summary["material_axes"]) == {"board"} and "von_mises_note" not in summary
    data = board(STEADY, axes=False)
    data["materials"]["fr4"]["thermal_conductivity"] = "18 W/(m K)"
    result = solve(data)
    assert "material_axes" not in result.summary() and "material axes" not in result.doc.summary()


# ----------------------------------------------------------------------------- G8

def edited(kind=STEADY, k=None, lid=None, axes=None, **physics):
    data = board(kind, **physics)
    if k is not None:
        data["materials"]["fr4"]["thermal_conductivity"] = k
    if lid is not None:
        data["materials"]["mould"]["thermal_conductivity"] = lid
    if axes is not None:
        data["physics"]["s"]["material_axes"] = axes
    return data


K3, FR4, LID = watts(VALUES), "materials.fr4.thermal_conductivity", "materials.mould.thermal_conductivity"
TABLE = {"model": "temperature_table", "temperature": {"unit": "K", "values": [200, 500]},
         "values": {"unit": "W/(m K)", "values": [1, 2]}}
RADIATION = {"y0": {"emissivity": 0.8, "ambient_temperature": "300 K"}}
NATURAL = {"y0": {"heat_transfer_coefficient": "5 W/(m^2 K)", "ambient_temperature": "300 K",
                  "reference_temperature_difference": "20 K", "exponent": 0.25}}
REFUSED = {
    "two values": (edited(k=K3[:2]), "E-CONTRACT", FR4, "three along the material axes"),
    "one value in a list": (edited(k=K3[:1]), "E-CONTRACT", FR4, "three along the material axes"),
    "two values, stress": (edited(THERMO, k=K3[:2]), "E-CONTRACT", FR4, "three along the material axes"),
    "four values": (edited(k=[*K3, "1 W/(m K)"]), "E-VALUE-FORM", FR4, ""),
    "a zero": (edited(k=[*K3[:2], "0 W/(m K)"]), "E-DOMAIN", f"{FR4}[2]", ""),
    "a negative value": (edited(k=["-1 W/(m K)", *K3[1:]]), "E-DOMAIN", f"{FR4}[0]", ""),
    "no unit": (edited(k=[18, *K3[1:]]), "E-UNIT-MISSING", f"{FR4}[0]", ""),
    "a table in the list": (edited(k=[TABLE, *K3[1:]]), "E-VALUE-FORM", f"{FR4}[0]", ""),
    "axes of a scalar region": (edited(axes={"lid": AXES_30}), "E-CONTRACT", "physics.s.material_axes.lid",
                                "a thermal_conductivity of three values"),
    "axes of a scalar region, stress": (edited(THERMO, axes={"lid": AXES_30}), "E-CONTRACT", "physics.s.material_axes.lid",
                                        "orthotropic materials and a thermal_conductivity of three values"),
    "axes of no region": (edited(axes={"die": AXES_30}), "E-SELECTION-UNKNOWN", "physics.s.material_axes.die", ""),
    "oblique axes": (edited(TRANSIENT, axes={"board": {"axis_1": [1, 0, 0], "axis_2": [1, 1, 0]}}), "E-CONTRACT",
                     "physics.s.material_axes.board.axis_2", "perpendicular"),
    "beside a table": (edited(lid=TABLE), "E-CONTRACT", LID, "beside the three values of fr4"),
    "beside a table, transient": (edited(TRANSIENT, lid=TABLE), "E-CONTRACT", LID, "beside the three values of fr4"),
    "radiation": (edited(radiation=RADIATION), "E-CONTRACT", "physics.s.radiation", "along the material axes"),
    "radiation, transient": (edited(TRANSIENT, radiation=RADIATION), "E-CONTRACT", "physics.s.radiation",
                             "along the material axes"),
    "natural convection": (edited(natural_convection=NATURAL), "E-CONTRACT", "physics.s.natural_convection",
                           "along the material axes"),
}


@pytest.fixture
def no_solve(monkeypatch):
    def fail(*_args, **_kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.thermal3d, "solve_steady_heat_3d", fail)
    monkeypatch.setattr(galerkin.transient_heat3d, "solve_transient_heat_3d", fail)


@pytest.mark.parametrize("name", REFUSED)
def test_g8_refusals(name, no_solve):
    data, code, path, words = REFUSED[name]
    got = refusal(data)
    assert got[:2] == (code, path), got
    assert words in got[2], got


@pytest.mark.parametrize("kind", [
    "joule.steady3d", "joule.transient3d", "thermoelectric.steady3d", "thermoelectric.transient3d", "mechanics.buckling3d",
    "mechanics.modes3d", "mechanics.transient_thermoelastic3d", "mechanics.elasticity3d", "thermal.homogenization3d",
    "mechanics.homogenization3d", "thermal.steady2d", "thermal.transient2d", "mechanics.thermoelastic2d",
    "joule.temperature2d", "em.induction_heating3d", "moisture.transient3d"])
def test_g8_other_kinds_refuse_three_values_by_name(kind):
    data = board(STEADY)
    data["physics"]["s"] = {"type": kind}
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    found = {(d.code, d.path): d.message for d in err.value.diagnostics}
    assert "thermal.steady3d, thermal.transient3d and mechanics.thermoelastic3d only" in found["E-VALUE-FORM", FR4]


# ----------------------------------------------------------------------------- G9

@pytest.mark.parametrize("fault", ["swapped axes", "ignored axes"])
def test_g9_faults_in_the_axes_are_caught(fault, cooled, monkeypatch):
    make = anisotropic3d.axes_matrix
    swap = np.array([[0., 0, 1], [0, -1, 0], [1, 0, 0]])
    monkeypatch.setattr(anisotropic3d, "axes_matrix", lambda entry, path: (
        make(entry, path) @ swap if fault == "swapped axes" else np.eye(3)))
    error = turned_error(cooled)
    print("G9", fault, error)
    assert error > 1e-3


def test_g9_a_thermal_stress_whose_heat_step_ignores_the_directions_is_caught(monkeypatch):
    make = anisotropic3d.conductivities
    monkeypatch.setattr(anisotropic3d, "conductivities", lambda doc, table: {
        r: float(np.trace(k)) / 3 if np.ndim(k) else k for r, k in make(doc, table).items()})
    with pytest.raises(AssertionError):
        stress_document_is_direct(1, True)


def test_g9_a_smallest_tensor_entry_is_not_the_smallest_conductivity(monkeypatch):
    monkeypatch.setattr(anisotropic3d, "principal_range", lambda k: (np.min(k), np.max(k)))
    low, _high = conductivity_range(solve(board(STEADY)).summary())
    assert abs(low / 0.5 - 1) > 0.9
