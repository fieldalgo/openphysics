# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``joule.steady3d``: steady Joule heating on a ``3d`` geometry component (engine slice E-J).

Pre-registered checks (fixed before measuring; docs/packages/simcase/joule_steady3d.md):

- JH1: card 2 (the Studio "Copper via through a slab" document as a Joule document, 1 V between z0
  and z1) through ``simcase.run`` against ``solve_steady_electric_3d`` + ``solve_steady_heat_3d``
  called directly: SHA-256 of V, J.E, T and the reactions (terminal currents and reaction heat
  rate) identical; also through ``solve_joule3d`` on the ``mesh3d_from_arrays`` read-back.
- JH2: three layers sigma = 1, 0.01, 0.5 S/m, 1 V across z0-z1 (extrude route): V against the
  piecewise-linear potential <= 1e-10 V; I against dV / sum d_i/(sigma_i A) <= 1e-9 relative.
- JH3: card 2 with sigma_via = 100 and sigma_slab = 1 S/m, 1 V: (a) equal to thermal.steady3d with
  k = sigma and dT = 1 K on the same mesh (one shared assembly) <= 1e-10 relative, V against T - T0
  and the terminal current against the reaction heat rate; (b) the current against the parallel
  formula dV/L (sigma_via pi r^2 + sigma_slab (A - pi r^2)): relative error <= 1e-2 at h = 0.1 m.
- JH4: a powered bar along z (2 V, sigma = 10 S/m, k = 2 W/(m K), z0 at 300 K, z1 convecting at
  h = 20 W/(m^2 K) to 300 K; docs/packages/galerkin/electrothermomechanical_3d.md) at three sizes
  against Ohm's law and theta = b z - c z^2: I and P <= 1e-9 relative; the largest nodal temperature
  error over the largest rise <= 2 % at the finest size, and decreasing.
- JH5: power balance sum V_k I_k = integral J.E dV = generated heat = outward heat <= 1e-9 relative.
- JH6: refusals in words with code and path: an inner face, two keys sharing nodes, a missing
  electrical conductivity, a connected group without a fixed potential; and a Joule document with
  its own heat source.
"""

import copy
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import (Document, DocumentError, build_joule3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays,  # noqa: E402
                     run, solve_joule3d)

import simcase  # noqa: E402
from shared_meshes import shared_meshes  # noqa: E402,F401  (the runs differ in physics, not in shape)

#: the installed package's copy, so the installed-wheel suite (tests copied without the source tree) reads it
CARD2 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-via-slab-3d.json"
CARD2_PHYSICS = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                 "prescribed_temperature": {"z0": "300 K"},
                 "convection": {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}}


def card2(sigma_via=100, sigma_slab=1, physics=None):
    data = json.loads(CARD2.read_text(encoding="utf-8"))
    data["name"] = "Copper via through a slab (3D Joule)"
    data["materials"]["slab"]["electrical_conductivity"] = f"{sigma_slab} S/m"
    data["materials"]["copper"]["electrical_conductivity"] = f"{sigma_via} S/m"
    data["physics"] = {"joule": copy.deepcopy(physics or CARD2_PHYSICS)}
    return data


SIGMA = {"lower": 1.0, "core": 0.01, "upper": 0.5}
THICKNESS_MM = [1.0, 0.5, 1.0]
VIA = {"name": "via", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 1, "zmax": 1.5,
       "material": "cu"}


def layered(h_mm=0.8, *, via=False, physics=None, materials=None):
    features = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": n, "thickness": t, "material": n} for n, t in zip(SIGMA, THICKNESS_MM)]}]
    if via:
        features.append(dict(VIA))
    mats = {n: {"electrical_conductivity": f"{s} S/m", "thermal_conductivity": "1 W/(m K)"} for n, s in SIGMA.items()}
    mats["cu"] = {"electrical_conductivity": "6e7 S/m", "thermal_conductivity": "400 W/(m K)"}
    mats.update(materials or {})
    return {"openphysics": "0.3", "name": "Three layers in series",
            "geometry": {"version": 1, "components": {"pkg": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
                "background": {"material": None}, "features": features}}},
            "materials": mats,
            "physics": {"joule": physics or {"type": "joule.steady3d",
                                             "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                                             "prescribed_temperature": {"z0": "300 K"}}},
            "mesh": {"element_size": f"{h_mm} mm"}}


BAR = {"length": 0.2, "side": 0.05, "voltage": 2.0, "sigma": 10.0, "k": 2.0, "h": 20.0}


def bar(h_m, physics=None):
    L, s = BAR["length"], BAR["side"]
    return {"openphysics": "0.3", "name": "Powered bar",
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": s, "ymin": 0, "ymax": s, "zmin": 0, "zmax": L},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": L, "material": "rod"}]}]}}},
            "materials": {"rod": {"electrical_conductivity": f"{BAR['sigma']} S/m",
                                  "thermal_conductivity": f"{BAR['k']} W/(m K)"}},
            "physics": {"joule": physics or {
                "type": "joule.steady3d", "prescribed_electric_potential": {"z0": f"{BAR['voltage']} V", "z1": "0 V"},
                "prescribed_temperature": {"z0": "300 K"},
                "convection": {"z1": {"heat_transfer_coefficient": f"{BAR['h']} W/(m^2 K)",
                                      "ambient_temperature": "300 K"}}}},
            "mesh": {"element_size": f"{h_m} m"}}


def _sha(*arrays):
    h = hashlib.sha256()
    for a in arrays:
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


def _result_sha(r):
    return _sha(r.mesh.nodes, r.mesh.tets, r.electric_potential, r.joule_power_density, r.temperature,
                list(r.inward_current.values()), r.reaction_heat_rate)


def _npz(arrays):
    buf = io.BytesIO()
    np.savez(buf, **arrays)
    buf.seek(0)
    with np.load(buf, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


@pytest.fixture(scope="module")
def card2_run():
    return run(Document.from_dict(card2()), verbose=False)


# ----------------------------------------------------------------------------- JH1

def test_jh1_card2_equals_the_engines_called_directly_bit_for_bit(card2_run):
    from galerkin.electric3d import solve_steady_electric_3d
    from galerkin.thermal3d import solve_steady_heat_3d
    from simcase import build_mesh3d
    data = card2()
    mesh = build_mesh3d(data).mesh
    sigma = {"via": 100.0, "background": 1.0}
    electric = solve_steady_electric_3d(mesh, electrical_conductivity={r: sigma[r] for r in mesh.region_names},
                                        prescribed_electric_potential={"z0": 1.0, "z1": 0.0})
    fixed = {int(n): 300.0 for n in np.unique(mesh.tagged_faces["z0"])}
    heat = solve_steady_heat_3d(mesh, thermal_conductivity={r: sigma[r] for r in mesh.region_names},
                                prescribed_temperature=dict(sorted(fixed.items())),
                                heat_source_density=np.asarray(electric.joule_power_density),
                                convection={"z1": (20.0, 300.0)})
    assert card2_run.route == "builder"
    direct = _sha(mesh.nodes, mesh.tets, electric.electric_potential, electric.joule_power_density,
                  heat.temperature, list(electric.inward_current.values()), heat.reaction_heat_rate)
    assert _result_sha(card2_run) == direct

    built = build_joule3d_mesh(copy.deepcopy(data))
    back = mesh3d_from_arrays(_npz(mesh3d_to_arrays(built, data)), copy.deepcopy(data))
    for mesh_ in (built, back):
        got = solve_joule3d(Document.from_dict(copy.deepcopy(data)), mesh_, verbose=False)
        assert _result_sha(got) == direct
        assert {k: v for k, v in got.summary().items() if k != "timing"} == \
            {k: v for k, v in card2_run.summary().items() if k != "timing"}


# ----------------------------------------------------------------------------- JH2

@pytest.mark.parametrize("h_mm", [0.8, 0.4])
def test_jh2_three_layers_in_series_are_exact(h_mm):
    result = run(Document.from_dict(layered(h_mm)), verbose=False)
    assert result.route == "extrude"
    area = 1e-4                                               # m^2: the 10 x 10 mm footprint
    d = [t * 1e-3 for t in THICKNESS_MM]
    s = list(SIGMA.values())
    resistance = sum(di / (si * area) for di, si in zip(d, s))
    current = 1.0 / resistance
    levels = np.cumsum([0.0, *d])
    drops = np.cumsum([0.0, *[current * di / (si * area) for di, si in zip(d, s)]])
    z = result.node_coordinates[:, 2]
    exact = 1.0 - np.interp(z, levels, drops)
    error = float(np.max(np.abs(result.electric_potential - exact)))
    got = result.inward_current["z0"]
    assert error <= 1e-10, f"h={h_mm} mm: max |V_h - V| = {error:.3e} V"
    assert abs(got - current) <= 1e-9 * current, (got, current)
    b = result.summary()["balance"]
    assert b["resistance"]["unit"] == "Ohm"
    assert abs(b["resistance"]["value"] - resistance) <= 1e-9 * resistance


# ----------------------------------------------------------------------------- JH3

def test_jh3a_card2_equals_steady_heat_with_k_sigma(card2_run):
    data = json.loads(CARD2.read_text(encoding="utf-8"))
    data["physics"]["heat"]["prescribed_temperature"] = {"z0": "301 K", "z1": "300 K"}
    heat = run(Document.from_dict(data), verbose=False)
    assert np.array_equal(heat.mesh.nodes, card2_run.mesh.nodes) and np.array_equal(heat.mesh.tets,
                                                                                    card2_run.mesh.tets)
    v_error = float(np.max(np.abs(card2_run.electric_potential - (heat.temperature - 300.0))))
    current = card2_run.inward_current["z0"]
    rate = heat.heat_rates_by_boundary()["z0"]
    print(f"JH3a: max |V - (T - 300 K)| = {v_error:.3e} (relative to 1 V); I = {current:.15g} A, "
          f"Q = {rate:.15g} W, relative {abs(current - rate) / abs(rate):.3e}")
    assert v_error <= 1e-10
    assert abs(current - rate) <= 1e-10 * abs(rate)


def test_jh3b_card2_current_against_the_parallel_formula(card2_run):
    r, side, length = 0.3, 2.0, 1.0
    via = math.pi * r * r
    expected = 1.0 / length * (100.0 * via + 1.0 * (side * side - via))
    got = card2_run.inward_current["z0"]
    e = abs(got - expected) / expected
    print(f"JH3b: I = {got:.12g} A, parallel formula {expected:.12g} A, e_I = {e:.3e}")
    assert e <= 1e-2
    # Regression guard, not evidence: e_I within 1 % of its measured 7.506e-3 (the same under five CPU settings,
    # 2026-11-29); the gate is the line above.
    assert e == pytest.approx(7.506e-3, rel=1e-2)


# ----------------------------------------------------------------------------- JH4 and JH5

def _bar_reference(z):
    L, V, sigma, k, h = BAR["length"], BAR["voltage"], BAR["sigma"], BAR["k"], BAR["h"]
    q = sigma * (V / L) ** 2
    c = q / (2 * k)
    b = (q * L + h * c * L * L) / (k + h * L)
    return b * z - c * z * z, q


@pytest.fixture(scope="module")
def bar_runs():
    return {h: run(Document.from_dict(bar(h)), verbose=False) for h in (0.02, 0.01, 0.005)}


def test_jh4_powered_bar_against_ohm_and_the_quadratic_rise(bar_runs):
    area = BAR["side"] ** 2
    current = BAR["sigma"] * area * BAR["voltage"] / BAR["length"]          # 0.25 A
    power = current * BAR["voltage"]                                        # 0.5 W
    errors = []
    for h, result in bar_runs.items():
        assert result.route == "extrude"
        b = result.balance()
        assert abs(b["inward_current"]["z0"] - current) <= 1e-9 * current, (h, b["inward_current"])
        for key in ("joule_power", "inward_electric_power"):
            assert abs(b[key] - power) <= 1e-9 * power, (h, key, b[key])
        theta, _ = _bar_reference(result.node_coordinates[:, 2])
        errors.append(float(np.max(np.abs(result.temperature - 300.0 - theta)) / np.max(theta)))
    print("JH4: temperature-rise error " + ", ".join(f"{e:.3e}" for e in errors) + " at h = 0.02, 0.01, 0.005 m")
    assert errors[-1] <= 0.02
    assert errors[0] > errors[1] > errors[2]
    # Regression guards, not evidence: each error within 1 % of its measured value (the same under five CPU
    # settings, 2026-11-29); the gates are the two lines above.
    np.testing.assert_allclose(errors, [2.000e-3, 5.930e-4, 1.819e-4], rtol=1e-2)


def _power_balance(result):
    b = result.balance()
    potentials = result.electric_inputs["prescribed_electric_potential"]
    supplied = sum(potentials[k] * i for k, i in b["inward_current"].items())
    return supplied, b["joule_power"], b["generated_heat_rate"], b["outward_heat_rate"]


def test_jh5_power_balance(bar_runs, card2_run):
    for result in (*bar_runs.values(), card2_run):
        values = _power_balance(result)
        scale = max(abs(v) for v in values)
        spread = (max(values) - min(values)) / scale
        print(f"JH5 {result.doc.si['name']} ({result.mesh.num_tets} tetrahedra): "
              + ", ".join(f"{v:.15g}" for v in values) + f" W; spread {spread:.3e}")
        assert spread <= 1e-9, values


# ----------------------------------------------------------------------------- JH6

def _words(err):
    """The refusal's words: the message of its one error diagnostic."""
    (error,) = [d for d in err.diagnostics if d.severity == "error"]
    return error.message


def _refused(data, *, at_run=False):
    with pytest.raises(DocumentError) as err:
        doc = Document.from_dict(data)
        if at_run:
            run(doc, verbose=False)
    return err.value


def test_jh6_a_fixed_potential_on_an_inner_face_is_refused():
    physics = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "via.z1": "0 V"},
               "prescribed_temperature": {"z0": "300 K"}}
    err = _refused(layered(via=True, physics=physics))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.prescribed_electric_potential.via.z1")
    assert _words(err) == "Fixed potential needs an outer face; via.z1 is inside."


def test_jh6_two_fixed_potentials_sharing_nodes_are_refused():
    physics = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "left": "0 V"},
               "prescribed_temperature": {"z0": "300 K"}}
    err = _refused(bar(0.02, physics=physics), at_run=True)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.prescribed_electric_potential.left")
    assert _words(err) == ("physics.joule.prescribed_electric_potential.left: z0 and left share nodes; choose faces "
                           "that do not touch.")


def test_jh6_a_missing_electrical_conductivity_is_refused():
    data = layered()
    stack = data["geometry"]["components"]["pkg"]["features"][0]
    stack["layers"][1]["material"] = "SiO2"
    data["materials"]["SiO2"] = {"thermal_conductivity": "1.4 W/(m K)"}
    err = _refused(data)
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.SiO2.electrical_conductivity")
    assert _words(err) == ("Electrical conductivity is missing for SiO2; joule.steady3d needs it (an insulator takes "
                           "a small positive value).")


def test_jh6_a_connected_group_without_a_fixed_potential_is_refused():
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 1},
            "background": {"material": None},
            "features": [{"name": "pad", "type": "box", "xmin": 0, "xmax": 4, "ymin": 0, "ymax": 10, "zmin": 0,
                          "zmax": 1, "material": "cu"},
                         {"name": "via", "type": "box", "xmin": 6, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0,
                          "zmax": 1, "material": "cu"}]}
    data = {"openphysics": "0.3", "name": "Two pieces",
            "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"cu": {"electrical_conductivity": "6e7 S/m", "thermal_conductivity": "400 W/(m K)"}},
            "physics": {"joule": {"type": "joule.steady3d",
                                  "prescribed_electric_potential": {"pad.x0": "1 V", "pad.x1": "0 V"},
                                  "prescribed_temperature": {"z0": "300 K"}}},
            "mesh": {"element_size": "1 mm"}}
    err = _refused(data, at_run=True)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.prescribed_electric_potential")
    assert _words(err) == "physics.joule.prescribed_electric_potential: the connected group of regions via has no fixed potential."


def test_jh6_a_joule_document_with_its_own_heat_source_is_refused():
    physics = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
               "prescribed_temperature": {"z0": "300 K"}, "heat_source_density": "1 W/m^3"}
    err = _refused(layered(physics=physics))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.heat_source_density")
    assert "heated by its current only" in str(err)


# ----------------------------------------------------------------------------- saved results

def test_the_result_saves_like_thermal_steady3d(tmp_path):
    from simcase.export import export_fields
    result = run(Document.from_dict(layered(0.8)), verbose=False)
    out = result.save(tmp_path / "out")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert (summary["result_format"], summary["field_layout"]) == ("joule.steady3d-result-v2",
                                                                   "joule3d-p1-node-tet-regions-v1")
    assert summary["physics_type"] == "joule.steady3d" and summary["mesh_route"] == "extrude"
    b = summary["balance"]
    assert {k: b[k]["unit"] for k in ("current_imbalance", "potential_difference", "resistance", "joule_power",
                                      "outward_heat_rate", "maximum_electric_potential")} == \
        {"current_imbalance": "A", "potential_difference": "V", "resistance": "Ohm", "joule_power": "W",
         "outward_heat_rate": "W", "maximum_electric_potential": "V"}
    assert b["inward_current"]["z0"]["value"] > 0 > b["inward_current"]["z1"]["value"]
    assert summary["regions"]["core"]["electrical_conductivity"] == {"value": 0.01, "unit": "S/m"}
    infos = sorted(d["path"] for d in summary["diagnostics"] if d["code"] == "I-DEFAULT-BOUNDARY")
    assert infos == sorted([f"physics.joule.prescribed_electric_potential.{t}" for t in ("bottom", "left", "right", "top")]
                           + [f"physics.joule.prescribed_temperature.{t}" for t in ("bottom", "left", "right", "top", "z1")])
    with np.load(out / "fields.npz") as f:
        assert sorted(f.files) == sorted([
            "node_coordinates", "tetrahedra", "tetrahedron_regions", "electric_potential", "electric_field",
            "current_density", "electrical_conductivity", "joule_power_density", "electric_prescribed_node_ids",
            "prescribed_electric_potential", "temperature", "heat_flux", "generated_heat_rate", "reaction_heat_rate",
            "residual_heat_rate", "outward_convective_heat_rate", "thermal_prescribed_node_ids",
            "prescribed_temperature", "result_format", "field_layout", "metadata_json"])
        np.testing.assert_array_equal(f["electric_potential"], result.electric_potential)
        assert f["current_density"].shape == (result.mesh.num_tets, 3)
    assert summary["field_units"]["current_density"] == "A/m^2"
    with pytest.raises(ValueError, match="joule3d-p1-node-tet-regions-v1"):
        export_fields(out / "fields.npz", tmp_path / "x.vtu")


# ----------------------------------------------------------------------------- I-THIN-LAYER on the extrude route

def test_a_thin_layer_on_the_extrude_route_is_reported_as_the_steady_route_reports_it():
    """The three layers at 0.8 mm: the 0.5 mm core gets about 1 element through it. The run's diagnostics
    are the reader's, then the one I-THIN-LAYER of thermal.steady3d on the same geometry, then what the solve says of it."""
    data = layered()
    steady = copy.deepcopy(data)
    steady["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}}
    thin = [(d.code, d.path, d.message) for d in run(Document.from_dict(steady), verbose=False).doc.diagnostics
            if d.code == "I-THIN-LAYER"]
    assert [m for _c, _p, m in thin] == [
        "region 'core' is 0.5 mm thick and the mesh has about 1 element(s) through it (fewer than 2); results that "
        "vary across it are under-resolved. A 3d component that holds only a layers feature takes no mesh.controls "
        "entry: set mesh.element_size or the layers feature's element_size to at most half that thickness (0.25 mm) "
        "to add elements through it"]
    read = [(d.code, d.path, d.message) for d in Document.from_dict(data).diagnostics]
    got = [(d.code, d.path, d.message) for d in run(Document.from_dict(data), verbose=False).doc.diagnostics]
    assert got[:-1] == read + thin
    assert got[-1][0] == "W-SOURCE-RESOLUTION" and "in region 'core'" in got[-1][2]     # the core's heat, 5 % of the span off


# ----------------------------------------------------------------------------- balance-check refusals

def floating_conductor(sigma):
    """The stack with a box of ``sigma`` inside its lowest layer."""
    data = layered(0.8, materials={"loose": {"electrical_conductivity": sigma, "thermal_conductivity": "1 W/(m K)"}})
    data["geometry"]["components"]["pkg"]["features"].append(
        {"name": "loose", "type": "box", "xmin": 4, "xmax": 6, "ymin": 4, "ymax": 6, "zmin": 0.3, "zmax": 0.7, "material": "loose"})
    return data


def _ladder(core_sigma, *, uniform=False):
    data = layered(0.8)
    if uniform:
        for m in SIGMA:
            data["materials"][m]["electrical_conductivity"] = f"{core_sigma} S/m"
    else:
        data["materials"]["core"]["electrical_conductivity"] = f"{core_sigma} S/m"
    return data


@pytest.mark.parametrize("core", ["1e-2", "1e-3", "1e-4", "1e-5", "1e-6", "1e-7", "1e-10", "1e-22"])
def test_an_insulating_layer_runs_with_the_series_current(core):
    """The stack at h = 0.8 mm. 1e-7 and 1e-10 S/m were refused by name until the electric solve took each
    terminal's current from its own datum (galerkin, 2026-11-29), and 1e-22 S/m until a solution that the power balance
    refuses was corrected from its potential differences (2026-12-24)."""
    result = run(Document.from_dict(_ladder(core)), verbose=False)
    sigma = [1.0, float(core), 0.5]
    resistance = sum(t * 1e-3 / (s * 1e-4) for t, s in zip(THICKNESS_MM, sigma))
    assert abs(result.inward_current["z0"] * resistance - 1.0) <= 1e-12
    assert abs(result.inward_current["z1"] * resistance + 1.0) <= 1e-12


def test_a_conductivity_ratio_the_balance_checks_refuse_is_refused_in_the_words_of_its_class():
    """The stack with a layer of 1e-100 S/m: no correction resolves the drop in the others. The 3D heat kinds' words for a
    failed balance; a transient one is in test_joule_transient3d."""
    err = _refused(_ladder("1e-100"), at_run=True)
    assert (err.code, err.path) == ("E-DOMAIN", "physics.joule")
    assert _words(err) == ("the joule.steady3d solve does not balance within its tolerance with these values "
                           "(electric solve failed discrete power balance); check the material and boundary values "
                           "for numbers far apart in size.")


def test_a_conductor_that_no_terminal_touches_runs_at_any_ratio():
    """1e20 S/m was refused until 2026-12-25. From 1e12 on the current is that of an infinitely good conductor."""
    good, better = (run(Document.from_dict(floating_conductor(f"{sigma} S/m")), verbose=False) for sigma in ("1e12", "1e20"))
    for key in ("z0", "z1"):
        assert better.inward_current[key] == pytest.approx(good.inward_current[key], rel=1e-11, abs=0)


def test_a_tiny_joule_heat_near_300_k_runs_and_balances():
    """A uniform 1e-12 S/m stack: about 4e-14 W of Joule heat against nodes at 300 K. Before the galerkin
    heat-balance fix a uniform 1e-6 S/m stack already failed the heat balance check; now it runs,
    and its power balance holds to the JH5 bound (measured 2026-11-29: spread 3.3e-15)."""
    result = run(Document.from_dict(_ladder("1e-12", uniform=True)), verbose=False)
    values = _power_balance(result)
    spread = (max(values) - min(values)) / max(abs(v) for v in values)
    print(f"uniform 1e-12 S/m: Joule power {values[1]:.3e} W; spread {spread:.3e}")
    assert 1e-14 < values[1] < 1e-13
    assert spread <= 1e-9


def test_a_natural_condition_on_a_fixed_temperature_face_is_refused():
    physics = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
               "prescribed_temperature": {"z0": "300 K"},
               "convection": {"z0": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}}
    err = _refused(layered(physics=physics), at_run=True)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.convection.z0")
    assert _words(err) == ("physics.joule.convection.z0: z0 names faces that z0 holds at a fixed temperature; a "
                           "convection cannot act on a fully prescribed-temperature face")


def test_a_heat_flux_on_another_name_for_fixed_temperature_faces_is_refused():
    """Card 2: z1 at a fixed temperature and a heat flux on domain.z1, two names for the same faces (measured
    by the thermal owner: galerkin's bare ValueError before), refused as thermal.transient3d refuses it."""
    data = card2()
    data["mesh"]["element_size"] = "0.2 m"
    p = data["physics"]["joule"]
    p["prescribed_temperature"] = {"z1": "300 K"}
    p["inward_heat_flux"] = {"domain.z1": "1 W/m^2"}
    del p["convection"]
    err = _refused(data, at_run=True)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.inward_heat_flux.domain.z1")
    assert _words(err) == ("physics.joule.inward_heat_flux.domain.z1: domain.z1 names faces that z1 holds at a fixed "
                           "temperature; a heat flux cannot act on a fully prescribed-temperature face")


# ----------------------------------------------------------------------------- equal fixed potentials

NO_CURRENT = "Every fixed potential is 1 V: no current flows and nothing is heated."


def test_equal_fixed_potentials_solve_with_no_current():
    """A valid problem with a trivial answer: no current, no Joule heat, T from the heat conditions alone."""
    import warnings
    data = layered(0.8)
    data["physics"]["joule"]["prescribed_electric_potential"] = {"z0": "1 V", "z1": "1 V"}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = run(Document.from_dict(data), verbose=False)
        b = result.summary()["balance"]
    assert result.inward_current == {"z0": 0.0, "z1": 0.0}
    assert b["joule_power"]["value"] == 0.0 and b["potential_difference"] == {"value": 0.0, "unit": "V"}
    assert "resistance" not in b
    assert np.all(np.asarray(result.temperature) == 300.0)
    (found,) = [d for d in result.doc.diagnostics if d.code == "I-NO-CURRENT"]
    assert (found.path, found.message) == ("physics.joule.prescribed_electric_potential", NO_CURRENT)


def test_three_terminals_two_of_them_equal_run():
    data = card2()
    data["mesh"]["element_size"] = "0.2 m"
    data["physics"]["joule"]["prescribed_electric_potential"] = {"via.bottom": "1 V", "via.top": "1 V", "x0": "0 V"}
    result = run(Document.from_dict(data), verbose=False)
    currents = result.inward_current
    assert abs(sum(currents.values())) <= 1e-12 * max(abs(v) for v in currents.values())
    assert not [d for d in result.doc.diagnostics if d.code == "I-NO-CURRENT"]
    assert "resistance" not in result.summary()["balance"]


# ----------------------------------------------------------------------------- the words of a refusal
# A refusal other than E-CONTRACT is printed after its path, so its own words do not repeat the path.

def _drop_temperature(data):
    data["physics"]["joule"].pop("prescribed_temperature")
    data["physics"]["joule"].pop("convection")


@pytest.mark.parametrize("change, code, path, words", [
    (lambda d: d["mesh"].pop("element_size"), "E-KEY-MISSING", "mesh.element_size",
     'required by joule.steady3d (for example "0.5 mm")'),
    (lambda d: d["materials"]["rod"].pop("thermal_conductivity"), "E-PROPERTY-MISSING",
     "materials.rod.thermal_conductivity", "Thermal conductivity is missing for rod; joule.steady3d needs it."),
    (_drop_temperature, "E-KEY-MISSING", "physics.joule.prescribed_temperature",
     "a steady Joule document needs a prescribed temperature or a positive convection coefficient on an outer face; "
     "a fully insulated body has no steady state"),
    (lambda d: d["physics"]["joule"].update(inward_heat_flux={"nope": "1 W/m^2"}), "E-SELECTION-UNKNOWN",
     "physics.joule.inward_heat_flux.nope", None),
])
def test_a_refusal_names_its_path_once(change, code, path, words):
    data = bar(0.02)
    change(data)
    err = _refused(data)
    assert (err.code, err.path) == (code, path)
    assert str(err).count(path) == 1
    assert not _words(err).startswith(path)
    if words is not None:
        assert _words(err) == words


def test_a_missing_property_names_the_region_when_its_name_differs():
    data = card2()
    data["materials"]["copper"].pop("thermal_conductivity")
    err = _refused(data)
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.copper.thermal_conductivity")
    assert _words(err) == "Thermal conductivity is missing for copper (region via); joule.steady3d needs it."
