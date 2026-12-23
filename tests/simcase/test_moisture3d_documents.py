# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``moisture.transient3d`` and ``mechanics.hygrothermal3d`` documents.

Registered before the implementation (2026-12-23):

- D5: a document equals galerkin called directly on its mesh, also on the mesh read back from its arrays, bit for
  bit (both kinds, linear and ten-node elements, an impermeable region and a turned orthotropic one).
- D6: uptake of a two-layer column (extrude route, 48 elements through the thickness, 125 s steps) against the exact
  series at 2e4, 5e4 and 2e5 s: L2 error at most 1 %. Rewriting the units changes no bit.
- D7: the mass balance closes to 1e-10 of the absorbed mass with an impermeable region, whose concentration and
  swelling are exactly 0.
- D8: a saturated moulding compound on impermeable copper bends with curvature 0.796458270 1/m, within 1 %. The
  model is a quarter plate on a soft pad under its centre, whose influence is part of the error.
- D10: refusals before any solve, with their code and path.
- D11: an ignored maximum_step fails D6 and an ignored impermeable flag fails D7.
- D13: documents over the size bounds are refused before any solve.
"""
import copy

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.moisture3d  # noqa: E402
from galerkin import QuadraticMesh3D  # noqa: E402
from galerkin.anisotropic_material import (isotropic_elasticity_tensor, orthotropic_elasticity_tensor,  # noqa: E402
                                           rotate_elasticity_tensor, rotate_expansion_tensor)
from refsol import moisture as ref  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     moisture3d, run, solve_moisture3d)
from test_anisotropic3d_documents import ALPHA, AXES_30, CARBON, CFRP, box, document, layer  # noqa: E402

DIFFUSION, STRESS = "moisture.transient3d", "mechanics.hygrothermal3d"
WET = {"diffusion_coefficient": "1e-12 m^2/s", "saturated_moisture_concentration": "4 kg/m^3"}
EMC = {**WET, "hygroscopic_expansion_coefficient": "2e-4 m^3/kg", "youngs_modulus": "24 GPa", "poisson_ratio": 0.3,
       "linear_expansion_coefficient": "10 ppm/K"}
BOARD = {"diffusion_coefficient": "3e-12 m^2/s", "saturated_moisture_concentration": "10 kg/m^3",
         "hygroscopic_expansion_coefficient": "1e-4 m^3/kg", "orthotropic": CFRP}
COPPER = {"impermeable": True, "youngs_modulus": "120 GPa", "poisson_ratio": 0.34, "linear_expansion_coefficient": "17 ppm/K"}
TIMES = {"unit": "s", "values": [0, 2e4, 5e4], "maximum_step": "5000 s"}


def timed(data, times=TIMES):
    return {**data, "study": {"type": "transient", "time": dict(times)}}


def solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def package(kind=STRESS, **physics):
    """A copper die in a moulding compound on an orthotropic board, 3 x 2 x 2 mm, exposed on top."""
    features = [box("board", (0, 3), (0, 2), (0, 1), "board"), box("mould", (0, 3), (0, 2), (1, 2), "emc"),
                box("die", (1, 2), (.5, 1.5), (1, 1.5), "copper")]
    entry = {"initial_relative_humidity": "10 %", "prescribed_relative_humidity": {"z1": "85 %"}}
    materials = {"emc": EMC, "board": BOARD, "copper": COPPER}
    if kind == STRESS:
        entry.update(supports={"z0": "fixed"}, temperature="358 K", stress_free_temperature="448 K",
                     material_axes={"board": AXES_30})
    else:
        materials = {"emc": WET, "board": {k: BOARD[k] for k in WET}, "copper": {"impermeable": True}}
    return timed(document(kind, features, (0, 3, 0, 2, 0, 2), materials, {**entry, **physics}, "0.8 mm"))


# ----------------------------------------------------------------------------- D5

def direct(mesh, order=1):
    """The package solved by galerkin alone: (moisture history on 11 times, the stored indices, stresses)."""
    top = np.unique(mesh.tagged_faces["z1"]).tolist()
    times = np.array([0., 5e3, 1e4, 1.5e4, 2e4, 2.5e4, 3e4, 3.5e4, 4e4, 4.5e4, 5e4])
    saturated = {"board": 10., "mould": 4.}
    wet = galerkin.moisture3d.solve_transient_moisture_3d(
        mesh, diffusion_coefficient={"board": 3e-12, "mould": 1e-12}, saturated_moisture_concentration=saturated,
        time=times, initial_relative_humidity=.1, prescribed_relative_humidity=dict.fromkeys(top, .85),
        impermeable_regions=["die"])
    space = mesh if order == 1 else QuadraticMesh3D(mesh)
    c, s = np.cos(np.pi / 6), .5
    axes = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    tensors = {"board": rotate_elasticity_tensor(elasticity_tensor=orthotropic_elasticity_tensor(**CARBON), orientation=axes),
               "mould": isotropic_elasticity_tensor(youngs_modulus=24e9, poisson_ratio=.3),
               "die": isotropic_elasticity_tensor(youngs_modulus=120e9, poisson_ratio=.34)}
    alphas = {"board": rotate_expansion_tensor(linear_expansion_coefficient=np.array([*ALPHA, 0, 0, 0]), orientation=axes),
              "mould": np.array([10e-6] * 3 + [0.] * 3), "die": np.array([17e-6] * 3 + [0.] * 3)}
    z = space.nodes[:, 2]
    held = {(int(n), k): 0. for n in np.flatnonzero(z == z.min()) for k in range(3)}
    solids = [galerkin.moisture3d.solve_hygrothermal_elasticity_3d(
        space, relative_humidity=wet.relative_humidity[k], saturated_moisture_concentration=saturated,
        hygroscopic_expansion_coefficient={"board": 1e-4, "mould": 2e-4}, impermeable_regions=["die"],
        temperature=np.full(space.num_nodes, 358.), stress_free_temperature=448., linear_expansion_coefficient=alphas,
        elasticity_tensor=tensors, prescribed_displacement=held) for k in (0, 4, 10)]
    return wet, solids


@pytest.mark.parametrize("order", [1, 2])
def test_d5_documents_equal_the_direct_solves(order):
    data = package(**({"element_order": 2} if order == 2 else {}))
    built = build_thermal3d_mesh(copy.deepcopy(data))
    wet, solids = direct(built.mesh, order)
    back = mesh3d_from_arrays(mesh3d_to_arrays(built, copy.deepcopy(data)), copy.deepcopy(data))
    for result in (solve(data), solve_moisture3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False)):
        np.testing.assert_array_equal(result.relative_humidity, wet.relative_humidity[[0, 4, 10]])
        np.testing.assert_array_equal(result.moisture_mass, wet.moisture_mass[[0, 4, 10]])
        assert result.exposure_mass == wet.exposure_mass
        for key in ("displacement", "stress", "strain", "reaction_force"):
            np.testing.assert_array_equal(getattr(result, key), np.stack([getattr(s, key) for s in solids]), err_msg=key)
    if order == 1:
        diffusion = solve(package(DIFFUSION))
        np.testing.assert_array_equal(diffusion.relative_humidity, wet.relative_humidity[[0, 4, 10]])


# ----------------------------------------------------------------------------- D6

def column(step="125 s", **change):
    materials = {"a": dict(WET), "b": {"diffusion_coefficient": "3e-12 m^2/s",
                                       "saturated_moisture_concentration": "10 kg/m^3"}}
    layers = [{"name": "stack", "type": "layers", "z0": 0, "layers": [layer("a", 1, "a"), layer("b", .5, "b")]}]
    data = document(DIFFUSION, layers, (0, .1, 0, .1, 0, 1.5), materials,
                    {"initial_relative_humidity": 0, "prescribed_relative_humidity": {"z0": 1, "z1": 1}}, "0.03125 mm")
    times = {"unit": "s", "values": [0, 2e4, 5e4, 2e5], **({"maximum_step": step} if step else {})}
    return {**timed(data, times), **change}


def uptake_errors(result):
    """L2 errors of w over the L2 norm of the series at the stored times after the first (4-point rule)."""
    mesh = result.mesh
    a, b = (5 + 3 * 5**.5) / 20, (5 - 5**.5) / 20
    points = np.full((4, 4), b) + (a - b) * np.eye(4)
    z = mesh.nodes[mesh.tets][:, :, 2] @ points
    out = []
    for t, w in zip(result.time[1:], result.relative_humidity[1:]):
        level, back = np.unique(np.round(z, 15), return_inverse=True)
        exact = ref.two_layer_uptake(level, thickness=(1e-3, .5e-3), diffusion_coefficient=(1e-12, 3e-12),
                                     saturated_moisture_concentration=(4., 10.), time=t)[back].reshape(z.shape)
        volume = np.asarray(mesh.volumes())
        out.append(float(np.sqrt(volume @ ((w[mesh.tets] @ points - exact)**2).sum(axis=1)
                                 / (volume @ (exact**2).sum(axis=1)))))
    return out


def test_d6_two_layer_uptake_and_units():
    result = solve(column())
    z = np.unique(np.round(result.mesh.nodes[:, 2], 12))
    assert (result.route, result.mesh.num_nodes, len(z)) == ("extrude", 1225, 49)
    errors = uptake_errors(result)
    print("D6", errors)
    assert max(errors) <= .01
    other = column()
    other["study"]["time"].update(unit="ms", values=[0, 2e7, 5e7, 2e8], maximum_step="125000 ms")
    other["materials"]["b"]["diffusion_coefficient"] = "3e-8 cm^2/s"
    other["physics"]["s"].update(initial_relative_humidity="0 %", prescribed_relative_humidity={"z0": "100 %", "z1": 1})
    again = solve(other)
    for key in ("time", "relative_humidity", "moisture_mass", "inward_moisture_mass_rate"):
        np.testing.assert_array_equal(getattr(again, key), getattr(result, key), err_msg=key)


def test_d11_an_ignored_maximum_step_is_caught(monkeypatch):
    make = moisture3d.solver_times
    monkeypatch.setattr(moisture3d, "solver_times", lambda times, step: make(times, None))
    errors = uptake_errors(solve(column()))
    print("D11 maximum_step ignored", errors)
    assert max(errors) > .05


# ----------------------------------------------------------------------------- D7

def corner_die():
    """The package with the die as a post through its full height at one corner, whose edge holds its own nodes."""
    data = package(DIFFUSION)
    data["geometry"]["components"]["c"]["features"][2] = box("die", (0, 1), (0, 1), (0, 2), "copper")
    return data


def humidity_inside_the_die(result):
    """The largest humidity at the nodes of the die alone."""
    die = result.mesh.regions == result.mesh.region_names.index("die")
    inside = np.setdiff1d(result.mesh.tets[die], result.mesh.tets[~die])
    assert len(inside)
    return np.abs(result.relative_humidity[:, inside]).max()


def test_d7_mass_balance_with_an_impermeable_die():
    result = solve(corner_die())
    imbalance = np.abs(result.diffusion.mass_imbalance()).max() / result.moisture_mass.max()
    print("D7", imbalance)
    assert imbalance <= 1e-10 and result.exposure_mass > 0
    assert humidity_inside_the_die(result) == 0
    assert all(largest["die"].max() == 0 for largest in result.concentration_by_region())
    s = result.summary()
    assert s["impermeable_regions"] == ["die"]
    assert s["minimum_relative_humidity"]["values"][0] == .1                # over the nodes that take up moisture
    assert np.abs(s["moisture_mass_imbalance"]["values"]).max() <= 1e-10 * max(s["moisture_mass"]["values"])
    # the exposed top changes at once, the sealed die does not store any of it
    total = sum(v["value"] * s["mean_moisture_concentration_by_region"][r]["values"][-1]
                for r, v in ((r, s["regions"][r]["volume"]) for r in s["region_names"]))
    assert total == pytest.approx(s["moisture_mass"]["values"][-1], rel=1e-12)


def held_die_stress():
    """The die's stress less C times its strain, over the largest stress: its swelling strain."""
    data = package(initial_relative_humidity="100 %", prescribed_relative_humidity={"z1": "100 %"},
                   supports=dict.fromkeys(("x0", "x1", "y0", "y1", "z0", "z1"), "fixed"))
    for key in ("temperature", "stress_free_temperature"):
        del data["physics"]["s"][key]
    data["study"]["time"] = {"unit": "s", "values": [0, 1], "maximum_step": "1 s"}
    result = solve(data)
    die = result.mesh.regions == result.mesh.region_names.index("die")
    c = isotropic_elasticity_tensor(youngs_modulus=120e9, poisson_ratio=.34)
    e = result.strain[-1][die]
    six = np.stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], 2 * e[:, 1, 2], 2 * e[:, 0, 2], 2 * e[:, 0, 1]], axis=1) @ c
    s = result.stress[-1][die]
    got = np.stack([s[:, 0, 0], s[:, 1, 1], s[:, 2, 2], s[:, 1, 2], s[:, 0, 2], s[:, 0, 1]], axis=1)
    return np.abs(got - six).max() / np.abs(result.stress).max()


def test_d7_the_die_does_not_swell():
    assert held_die_stress() <= 1e-14


def test_d11_an_ignored_impermeable_flag_is_caught(monkeypatch):
    make = moisture3d.diffusion_inputs

    def ignored(*arguments):
        out = make(*arguments)
        out["impermeable_regions"] = None
        out["diffusion_coefficient"]["die"], out["saturated_moisture_concentration"]["die"] = 1e-12, 4.
        return out
    monkeypatch.setattr(moisture3d, "diffusion_inputs", ignored)
    result = solve(corner_die())
    print("D11 impermeable ignored", humidity_inside_the_die(result))
    assert humidity_inside_the_die(result) > .01


# ----------------------------------------------------------------------------- D8

def test_d8_a_saturated_compound_on_copper_bends():
    layers = [layer("copper", .5, "copper"), layer("emc", 1, "emc")]
    features = [{"name": "stack", "type": "layers", "z0": 0, "layers": layers}, box("pad", (0, 1), (0, 1), (-.5, 0), "pad")]
    pad = {"impermeable": True, "youngs_modulus": "1 MPa", "poisson_ratio": 0.3}
    data = document(STRESS, features, (0, 15, 0, 15, -.5, 1.5), {"copper": COPPER, "emc": EMC, "pad": pad},
                    {"initial_relative_humidity": 1, "prescribed_relative_humidity": {"z1": 1}, "element_order": 2,
                     "supports": {"pad.z0": "fixed", "x0": "roller", "y0": "roller"}}, "1.25 mm")
    result = solve(timed(data, {"unit": "s", "values": [0, 1], "maximum_step": "1 s"}))
    assert (result.mesh.num_nodes, result.mesh.num_tets, 3 * result.quadratic.num_nodes) == (1331, 4951, 25605)
    x, y, z = result.node_coordinates.T
    centre = (np.abs(z - .5e-3) < 1e-9) & (x <= 7.5e-3 + 1e-9) & (y <= 7.5e-3 + 1e-9)
    x, y = x[centre], y[centre]
    basis = np.column_stack([np.ones(len(x)), x, y, x**2 / 2, y**2 / 2, x * y])
    size = np.abs(basis).max(axis=0)
    fit = np.linalg.lstsq(basis / size, result.displacement[-1][centre, 2], rcond=None)[0] / size
    print("D8", fit[3:5], np.abs(fit[3:5]) / .796458270 - 1)
    np.testing.assert_allclose(np.abs(fit[3:5]), .796458270, rtol=.01)
    assert np.all(fit[3:5] < 0)                                  # the swollen top bends the plate downward


# ----------------------------------------------------------------------------- steps, notes, output

def test_a_missing_maximum_step_is_a_warning_with_an_advised_step():
    data = column(step=None)
    found = [d for d in solve(data).doc.diagnostics if d.code == "W-STEP-UNBOUNDED"]
    assert len(found) == 1 and found[0].severity == "warning" and found[0].path == "study.time.maximum_step"
    assert "1.5e+05 s" in found[0].message and "maximum_step of about" in found[0].message
    assert not [d for d in Document.from_dict(column()).diagnostics if d.code == "W-STEP-UNBOUNDED"]


def test_solver_times_keep_the_stored_times():
    times, stored = moisture3d.solver_times([0., 1., 3.5], 1.)
    np.testing.assert_array_equal(times[stored], [0, 1, 3.5])
    assert np.diff(times).max() <= 1 and len(times) == 5
    assert moisture3d.step_count([0., .3], .1) == 3                    # .3 / .1 is not 3 in binary


def test_other_transient_kinds_refuse_maximum_step():
    data = package(DIFFUSION)
    data["physics"] = {"h": {"type": "thermal.transient3d", "initial_temperature": "300 K"}}
    data["materials"] = {m: {"thermal_conductivity": "1 W/(m K)", "volumetric_heat_capacity": "1e6 J/(m^3 K)"}
                         for m in data["materials"]}
    assert refusal(data)[:2] == ("E-KEY-UNKNOWN", "study.time.maximum_step")


def test_the_stress_result_saves_and_summarises(tmp_path):
    result = solve(package())
    s = result.summary()
    assert "isotropic" in s["von_mises_note"] and set(s["material_axes"]) == {"board"}
    assert s["stress_free_relative_humidity"] == {"value": 0.0, "unit": "1"}
    assert s["maximum_step"] == {"value": 5000.0, "unit": "s"} and s["time_steps"] == 10
    total = np.sum([v["values"] for v in s["reaction_force_by_support"].values()], axis=0)
    np.testing.assert_allclose(total, s["reaction_force"]["values"], atol=1e-9 * np.abs(result.reaction_force).max())
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        np.testing.assert_array_equal(f["relative_humidity"], result.relative_humidity)
        np.testing.assert_array_equal(f["stress"], result.stress)
        assert str(f["result_format"]) == "mechanics.hygrothermal3d-result-v1"
    assert {p.name for p in out.iterdir()} == {"summary.json", "fields.npz", "model.json", "log.txt"}


# ----------------------------------------------------------------------------- D10 and D13

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.moisture3d, "solve_transient_moisture_3d", boom)
    monkeypatch.setattr(galerkin.moisture3d, "solve_hygrothermal_elasticity_3d", boom)


def refusal(data):
    with pytest.raises(DocumentError) as err:
        solve(data)
    errors = [d for d in err.value.diagnostics if d.severity == "error"]
    assert len(errors) == 1, errors
    return errors[0].code, errors[0].path, errors[0].message


def material(name, **change):
    def edit(d):
        d["materials"][name].update(change)
        for key in [k for k, v in change.items() if v is None]:
            del d["materials"][name][key]
    return edit


def physics(**change):
    def edit(d):
        d["physics"]["s"].update(change)
        for key in [k for k, v in change.items() if v is None]:
            del d["physics"]["s"][key]
    return edit


def times(**change):
    return lambda d: d["study"]["time"].update(change)


P = "physics.s"
REFUSALS = {
    "impermeable with a property": (material("copper", diffusion_coefficient="1e-12 m^2/s"), "E-CONTRACT",
                                    "materials.copper.diffusion_coefficient", "impermeable"),
    "no saturation": (material("emc", saturated_moisture_concentration=None), "E-PROPERTY-MISSING",
                      "materials.emc.saturated_moisture_concentration", "impermeable: true"),
    "no swelling": (material("emc", hygroscopic_expansion_coefficient=None), "E-PROPERTY-MISSING",
                    "materials.emc.hygroscopic_expansion_coefficient", ""),
    "zero diffusion": (material("emc", diffusion_coefficient="0 m^2/s"), "E-DOMAIN",
                       "materials.emc.diffusion_coefficient", "impermeable: true"),
    "zero saturation": (material("emc", saturated_moisture_concentration="0 kg/m^3"), "E-DOMAIN",
                        "materials.emc.saturated_moisture_concentration", "impermeable: true"),
    "over 100 %": (physics(prescribed_relative_humidity={"z1": "120 %"}), "E-DOMAIN",
                   f"{P}.prescribed_relative_humidity.z1", ""),
    "below 0": (physics(initial_relative_humidity=-0.1), "E-DOMAIN", f"{P}.initial_relative_humidity", ""),
    "sealed": (physics(prescribed_relative_humidity={}), "E-KEY-MISSING", f"{P}.prescribed_relative_humidity", "sealed"),
    "unknown face": (physics(prescribed_relative_humidity={"lid": "85 %"}), "E-SELECTION-UNKNOWN",
                     f"{P}.prescribed_relative_humidity.lid", ""),
    "two humidities on an edge": (physics(prescribed_relative_humidity={"z1": "85 %", "x0": "50 %"}), "E-CONTRACT",
                                  f"{P}.prescribed_relative_humidity.x0", "share nodes"),
    "one temperature": (physics(stress_free_temperature=None), "E-KEY-MISSING", f"{P}.stress_free_temperature", "together"),
    "no expansion": (material("emc", linear_expansion_coefficient=None), "E-PROPERTY-MISSING",
                     "materials.emc.linear_expansion_coefficient", ""),
    "loose": (physics(supports={"z0": "roller"}), "E-CONTRACT", f"{P}.supports", "free to move"),
    "traction": (physics(traction={"z1": ["1 Pa", "0 Pa", "0 Pa"]}), "E-CONTRACT", f"{P}.traction", ""),
    "zero step": (times(maximum_step="0 s"), "E-DOMAIN", "study.time.maximum_step", ""),
    "a step without its unit": (times(maximum_step=5), "E-UNIT-MISSING", "study.time.maximum_step", ""),
    "too many steps": (times(maximum_step="1 us"), "E-CONTRACT", "study.time.maximum_step", "time steps"),
    "both records": (material("board", youngs_modulus="1 GPa"), "E-CONTRACT", "materials.board.youngs_modulus", ""),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_d10_refusals(name, no_solve):
    change, code, path, words = REFUSALS[name]
    data = copy.deepcopy(package())
    change(data)
    got = refusal(data)
    assert got[:2] == (code, path), got
    assert words in got[2], got


def test_d10_humidity_on_an_impermeable_face(no_solve):
    data = package()
    data["geometry"]["components"]["c"]["features"].append(box("lid", (0, 3), (0, 2), (1.5, 2), "copper"))
    got = refusal(data)
    assert got[:2] == ("E-CONTRACT", f"{P}.prescribed_relative_humidity.z1") and "impermeable" in got[2]
    data["physics"]["s"]["prescribed_relative_humidity"] = {"x0": "85 %"}          # lid, compound and board
    with pytest.raises(AssertionError, match="a solve ran"):
        solve(data)


@pytest.mark.parametrize("key,value", [("impermeable", True), ("diffusion_coefficient", "1e-12 m^2/s"),
                                       ("hygroscopic_expansion_coefficient", "1e-4 m^3/kg")])
def test_d10_other_kinds_refuse_the_moisture_keys(key, value, no_solve):
    data = package()
    data["physics"]["s"] = {"type": "mechanics.elasticity3d", "supports": {"z0": "fixed"}}
    del data["study"]
    data["materials"] = {m: {"youngs_modulus": "1 GPa", "poisson_ratio": 0.3} for m in data["materials"]}
    data["materials"]["emc"][key] = value
    got = refusal(data)
    assert got[:2] == ("E-CONTRACT", f"materials.emc.{key}") and STRESS in got[2]


@pytest.mark.parametrize("bound,code,path", [("MAXIMUM_VALUES", "E-MESH-COUNT", "study.time.maximum_step"),
                                             ("MAXIMUM_SOLID_VALUES", "E-MESH-COUNT", "mesh.element_size")])
def test_d13_documents_over_the_size_bounds(bound, code, path, no_solve, monkeypatch):
    monkeypatch.setattr(moisture3d, bound, 1000)
    assert refusal(package())[:2] == (code, path)
