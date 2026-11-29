# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``joule.transient3d``: transient Joule heating with sigma(T) on a ``3d`` component (engine slice E-J).

Pre-registered check (fixed before measuring; docs/packages/simcase/joule_transient3d.md):

- JH7: an insulated bar (0.05 x 0.05 x 0.2 m along z, 2 V, sigma = 10 S/m / (1 + 0.25 (T - 300 K)),
  k = 2 W/(m K), C = 1000 J/(m^3 K); docs/packages/galerkin/temperature_dependent_heater_3d.md) at 8,
  16 and 32 intervals over 2 s against theta + beta theta^2 / 2 = P0 t / (C Vol): the largest nodal
  temperature error at the finest < 0.02 K, and each error ratio > 1.8.

Also: the voltage window (off intervals carry no current and no Joule heat), the energy balance of
the saved summary, the refusals the kind adds, and the saved result.
"""

import copy
import json

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, run  # noqa: E402

L, W, V, SIGMA0, K, C, BETA, T0 = 0.2, 0.05, 2.0, 10.0, 2.0, 1000.0, 0.25, 300.0
MODEL = {"model": "linear_resistivity", "reference_conductivity": f"{SIGMA0} S/m", "reference_temperature": "300 K",
         "resistivity_temperature_coefficient": f"{BETA} 1/K", "valid": {"temperature": ["298 K", "320 K"]}}


def bar(intervals=8, *, end=2.0, h=0.025, physics=None, sigma=None):
    return {"openphysics": "0.3", "name": "Insulated temperature-dependent bar",
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": W, "ymin": 0, "ymax": W, "zmin": 0, "zmax": L},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": L, "material": "rod"}]}]}}},
            "materials": {"rod": {"electrical_conductivity": copy.deepcopy(sigma or MODEL),
                                  "thermal_conductivity": f"{K} W/(m K)",
                                  "volumetric_heat_capacity": f"{C} J/(m^3 K)"}},
            "physics": {"joule": physics or {
                "type": "joule.transient3d", "prescribed_electric_potential": {"z0": f"{V} V", "z1": "0 V"},
                "initial_temperature": "300 K",
                "iteration": {"temperature_tolerance": "1e-10 K", "relative_tolerance": 1e-10}}},
            "mesh": {"element_size": f"{h} m"},
            "study": {"type": "transient",
                      "time": {"unit": "s", "values": np.linspace(0, end, intervals + 1).tolist()}}}


def uniform_rise(t):
    """theta(t) of theta + beta theta^2 / 2 = P0 t / (C Vol), the stable root."""
    dose = SIGMA0 * (V / L) ** 2 * np.asarray(t) / C
    return 2 * dose / (1 + np.sqrt(1 + 2 * BETA * dose))


# ----------------------------------------------------------------------------- JH7

def test_jh7_insulated_bar_with_sigma_t_against_the_closed_form():
    errors = []
    for intervals in (8, 16, 32):
        result = run(Document.from_dict(bar(intervals)), verbose=False)
        assert result.route == "extrude"
        rise = np.asarray(result.temperature) - T0
        errors.append(float(np.max(np.abs(rise - uniform_rise(result.time)[:, None]))))
        current = result.inward_current()["z0"]
        assert np.all(np.diff(current) < 0)                   # resistance rises with the temperature
        assert result.totals()["relative_energy_residual"] <= 1e-9
    ratios = [errors[i] / errors[i + 1] for i in range(2)]
    print("JH7: max |theta_h - theta| = " + ", ".join(f"{e:.3e}" for e in errors)
          + " K at 8, 16, 32 intervals; ratios " + ", ".join(f"{r:.3f}" for r in ratios))
    assert errors[-1] < 0.02
    assert all(r > 1.8 for r in ratios)


# ----------------------------------------------------------------------------- the window and the balance

def test_the_voltage_window_switches_the_heating_off_outside_it():
    data = bar(8)
    data["physics"]["joule"]["electric_potential_window"] = ["0 s", "1 s"]
    result = run(Document.from_dict(data), verbose=False)
    assert result.electric_on.tolist() == [1, 1, 1, 1, 0, 0, 0, 0]
    b = result.intervals()
    assert np.all(b["joule_power"][:4] > 0) and np.all(b["joule_power"][4:] == 0)
    assert np.all(result.inward_current()["z0"][4:] == 0)
    stored = np.asarray(result.solution.heat.stored_heat)
    assert abs(stored[-1] - stored[4]) <= 1e-12 * stored[4]   # insulated: nothing leaves once off
    s = result.summary()
    assert s["balance"]["interval_index"] == [0, 1, 2, 3]
    assert len(s["balance"]["resistance"]["values"]) == 4 and s["balance"]["resistance"]["unit"] == "Ohm"


def test_a_cooled_bar_balances_its_energy():
    physics = {"type": "joule.transient3d", "prescribed_electric_potential": {"z0": f"{V} V", "z1": "0 V"},
               "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
               "convection": {"z1": {"heat_transfer_coefficient": "40 W/(m^2 K)", "ambient_temperature": "300 K"}},
               "iteration": {"temperature_tolerance": "1e-10 K"}}
    result = run(Document.from_dict(bar(8, physics=physics)), verbose=False)
    t = result.totals()
    assert t["outward_heat"] > 0
    assert t["relative_energy_residual"] <= 1e-9
    i = result.intervals()
    np.testing.assert_allclose(i["joule_power"], i["generated_heat_rate"], rtol=1e-9)
    np.testing.assert_allclose(i["inward_electric_power"], i["joule_power"], rtol=1e-9)


# ----------------------------------------------------------------------------- refusals

def _refused(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    return err.value


@pytest.mark.parametrize("change, path, code", [
    (lambda d: d["physics"]["joule"].update(electric_potential_window=["0 s", "0.3 s"]),
     "physics.joule.electric_potential_window", "E-CONTRACT"),
    (lambda d: d["physics"]["joule"].update(prescribed_temperature={"z0": "310 K"}),
     "physics.joule.prescribed_temperature.z0", "E-CONTRACT"),
    (lambda d: d["physics"]["joule"].update(initial_temperature="330 K"),
     "physics.joule.initial_temperature", "E-OUTSIDE-VALID"),
    (lambda d: d["physics"]["joule"].update(heat_source_density="1 W/m^3"),
     "physics.joule.heat_source_density", "E-CONTRACT"),
    (lambda d: d["materials"]["rod"].pop("volumetric_heat_capacity"),
     "materials.rod.volumetric_heat_capacity", "E-PROPERTY-MISSING"),
    (lambda d: d.update(study={"type": "single"}), "study.type", "E-CONTRACT"),
])
def test_refusals_name_the_path(change, path, code):
    data = bar(8)
    change(data)
    err = _refused(data)
    assert (err.code, err.path) == (code, path), str(err)


def test_the_steady_kind_still_refuses_a_conductivity_model():
    data = bar(8)
    data["physics"]["joule"] = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                                "prescribed_temperature": {"z0": "300 K"}}
    del data["study"]
    err = _refused(data)
    assert err.path == "materials.rod.electrical_conductivity"
    assert _named(err) == 'materials.rod.electrical_conductivity: a conductivity model needs an evaluation temperature, which only joule.temperature2d and joule.transient3d have; give one constant value such as "2 S/m"'


# ----------------------------------------------------------------------------- saved results

def test_the_result_saves(tmp_path):
    result = run(Document.from_dict(bar(4)), verbose=False)
    out = result.save(tmp_path / "out")
    assert sorted(p.name for p in out.iterdir()) == ["fields.npz", "log.txt", "model.json", "summary.json"]
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert (summary["result_format"], summary["field_layout"]) == ("joule.transient3d-result-v1",
                                                                   "joule3d-p1-node-tet-regions-history-v1")
    assert summary["physics_type"] == "joule.transient3d"
    assert summary["study"]["time"] == {"unit": "s", "values": [0.0, 0.5, 1.0, 1.5, 2.0]}
    with np.load(out / "fields.npz") as f:
        n, t = result.mesh.num_nodes, result.mesh.num_tets
        assert f["temperature"].shape == (5, n)
        assert f["electric_potential"].shape == (4, n)
        assert f["current_density"].shape == (4, t, 3)
        assert f["iteration_count"].shape == (4,)
        np.testing.assert_array_equal(f["temperature"], result.temperature)
    assert summary["field_time_axes"]["temperature"] == "time"
    assert summary["field_time_axes"]["joule_power_density"] == "time[1:]"


def test_the_heat_history_has_thermal_transient3d_s_keys_and_shapes():
    physics = {"type": "joule.transient3d", "prescribed_electric_potential": {"z0": f"{V} V", "z1": "0 V"},
               "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
               "convection": {"z1": {"heat_transfer_coefficient": "40 W/(m^2 K)", "ambient_temperature": "300 K"}},
               "iteration": {"temperature_tolerance": "1e-10 K"}}
    result = run(Document.from_dict(bar(4, physics=physics)), verbose=False)
    s = result.summary()
    per_time = ("time", "minimum_temperature", "maximum_temperature", "stored_heat")
    per_interval = ("generated_heat_rate", "heat_storage_rate", "outward_heat_rate", "outward_reaction_heat_rate",
                    "outward_prescribed_heat_rate", "outward_convective_heat_rate", "heat_rate_imbalance",
                    "relative_conservation_residual")
    assert all(len(s[k]["values"]) == 5 for k in per_time)
    assert all(len(s[k]["values"]) == 4 for k in per_interval)
    assert len(s["minimum_temperature_location"]) == 5
    assert set(s["minimum_temperature_location"][0]) == {"node", "position", "regions"}
    assert set(s["outward_heat_rate_by_boundary"]) == {"z0", "z1"}
    by_boundary = sum(np.asarray(v["values"]) for v in s["outward_heat_rate_by_boundary"].values())
    np.testing.assert_allclose(by_boundary, s["outward_heat_rate"]["values"], rtol=1e-9)
    assert max(s["relative_conservation_residual"]["values"]) <= 1e-9
    assert s["insulated"] == ["bottom", "left", "right", "top"]
    for key in ("reaction_sign", "outward_sign", "balance_equation", "stored_heat_definition"):
        assert isinstance(s[key], str)
    assert len(s["balance"]["inward_current"]["z0"]["values"]) == 4



# ----------------------------------------------------------------------------- the ratio refusal's edge

def flipped_rod(oxide):
    """The two-layer rod of the measured ladder with the oxide at the z0 end (next to the solver's datum
    terminal), where the electric power balance fails from a conductivity ratio of about 1e5."""
    data = bar(4, sigma="10 S/m")
    data["geometry"]["components"]["bar"]["features"][0]["layers"] = [
        {"name": "oxide", "thickness": 0.1, "material": "oxide"}, {"name": "rod", "thickness": 0.1, "material": "rod"}]
    data["materials"]["oxide"] = dict(data["materials"]["rod"], electrical_conductivity=oxide)
    return data


def _named(err):
    return [d for d in err.diagnostics if d.severity == "error"][0].message


@pytest.mark.parametrize("oxide", ["1e-4", "1e-5", "1.1e-5"])
def test_the_flipped_rod_below_a_ratio_of_1e6_runs_with_the_series_current(oxide):
    """These failed the electric power balance (named, or as a bare ValueError) until the electric solve took
    each terminal's current from its own datum (galerkin, 2026-11-29). Closed form: I = V / (R_oxide + R_rod),
    R = 0.1 m / (sigma W^2); <= 1e-12 relative at both terminals."""
    result = run(Document.from_dict(flipped_rod(f"{oxide} S/m")), verbose=False)
    current = V / (0.1 / (float(oxide) * W ** 2) + 0.1 / (10.0 * W ** 2))
    for key, sign in (("z0", 1.0), ("z1", -1.0)):
        assert np.all(np.abs(sign * result.inward_current()[key] / current - 1.0) <= 1e-12)


def test_a_conductivity_ratio_the_balance_checks_refuse_is_named():
    """The flipped rod at oxide 1e-18 S/m (ratio 1e19): the electric power balance reads 1.34e-10 against
    its 1e-10 tolerance (measured 2026-11-29)."""
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(flipped_rod("1e-18 S/m")), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "materials.oxide.electrical_conductivity")
    assert _named(err.value) == ("The electrical conductivity ratio between regions is about 1e19 (rod 10 S/m, oxide "
                                 "1e-18 S/m); above about 1e14 the solve does not pass its balance checks. Give the "
                                 "insulator a conductivity closer to its neighbours.")


def _stubbed_power_balance_failure(monkeypatch):
    """Replace only galerkin's failure signal: the electric solve raises its power-balance message. No document
    reaches these branches since the electric solve takes each terminal's current from its own datum: the
    stack at h = 0.8, 0.5, 0.4 mm runs to ratios 1e20, 1e18, 1e18 and the rod to 1e17 (oxide at the datum
    end) and 1e23 (away from it), all far above the limit 1e14 (measured 2026-11-29)."""
    import galerkin.transient_joule_heat3d
    from simcase.joule3d import ELECTRIC_BALANCE

    def failing(*args, **kwargs):
        raise ValueError(ELECTRIC_BALANCE)

    monkeypatch.setattr(galerkin.transient_joule_heat3d, "solve_steady_electric_3d", failing)


@pytest.mark.parametrize("oxide, words", [
    ("1e-13", "The electrical conductivity ratio between regions is about 1e14 (rod 10 S/m, oxide 1e-13 S/m); above "
              "about 1e14 the solve does not pass its balance checks. Give the insulator a conductivity closer to its "
              "neighbours."),
    ("1.1e-13", "The electric solve did not pass its power balance check at a conductivity ratio of about 1e14 (rod "
                "10 S/m, oxide 1.1e-13 S/m); report this document.")])
def test_a_stubbed_power_balance_failure_is_named_on_either_side_of_the_limit(monkeypatch, oxide, words):
    """At the limit by its inputs (10 / 1e-13 = 1e14) the ratio words; just below it the words that ask for a
    report. The failure is stubbed: no document reaches either branch (see _stubbed_power_balance_failure)."""
    _stubbed_power_balance_failure(monkeypatch)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(flipped_rod(f"{oxide} S/m")), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "materials.oxide.electrical_conductivity")
    assert _named(err.value) == words


# ----------------------------------------------------------------------------- the iteration limit

def hard_driven_bar(relaxation=None):
    """The sigma(T) bar at 40 V over one 0.25 s interval (valid range widened to 600 K): undamped Picard
    oscillates past iteration_limit 100, and relaxation 0.5 converges in 15 passes (measured 2026-11-29)."""
    data = bar(1, end=0.25, sigma=dict(MODEL, valid={"temperature": ["298 K", "600 K"]}))
    data["physics"]["joule"]["prescribed_electric_potential"] = {"z0": "40 V", "z1": "0 V"}
    if relaxation is not None:
        data["physics"]["joule"]["iteration"]["relaxation_factor"] = relaxation
    return data


def test_an_exhausted_iteration_limit_is_refused_with_advice():
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(hard_driven_bar()), verbose=False)
    assert (err.value.code, err.value.path) == ("E-LOOP-DIVERGED", "physics.joule.iteration.relaxation_factor")
    message = _named(err.value)
    assert message.startswith("The temperature-dependent conductivity did not converge on interval 0 "
                              "(midpoint 0.125 s) within iteration_limit 100 (last temperature change ")
    assert message.endswith("lower iteration.relaxation_factor (now 1), for example to 0.5, or shorten the time step.")
    assert "did not converge on interval 0" in str(err.value.__cause__)


def test_the_same_document_converges_at_a_smaller_relaxation_factor():
    result = run(Document.from_dict(hard_driven_bar(0.5)), verbose=False)
    assert result.solution.iteration_count.tolist() == [15]


def test_fields_npz_holds_exactly_the_arrays(tmp_path):
    """save writes the electric history interval by interval; np.load gives arrays() bit for bit."""
    result = run(Document.from_dict(bar(4)), verbose=False)
    out = result.save(tmp_path / "out")
    with np.load(out / "fields.npz") as saved:
        arrays = result.arrays()
        assert set(saved.files) == set(arrays) | {"result_format", "field_layout", "metadata_json"}
        for key, value in arrays.items():
            assert saved[key].dtype == value.dtype and saved[key].shape == value.shape, key
            np.testing.assert_array_equal(saved[key], value)
        assert str(saved["result_format"]) == "joule.transient3d-result-v1"


# ----------------------------------------------------------------------------- the history bound

def test_more_than_200_study_times_are_refused():
    err = _refused(bar(200))
    assert (err.code, err.path) == ("E-CONTRACT", "study.time")
    assert [d for d in err.diagnostics if d.severity == "error"][0].message == \
        "study.time: 201 times; joule.transient3d takes at most 200"


def test_a_history_above_the_bound_is_refused_before_any_solve(monkeypatch):
    """199 intervals x 11,849 nodes (h = 5 mm) = 2.36e6 interval values against the bound of 2e6."""
    import galerkin.transient_joule_heat3d

    def never(*args, **kwargs):
        raise AssertionError("the transient solve must not start")

    monkeypatch.setattr(galerkin.transient_joule_heat3d, "solve_transient_joule_heat_3d", never)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(bar(199, h=0.005)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "study.time")
    assert _named(err.value) == ("study.time: 199 intervals × 11,849 nodes = 2.36e6 interval values; "
                                 "the limit is 2e6")


# ----------------------------------------------------------------------------- the energy residual

def card2_transient():
    """Card 2 (the copper via through a slab, builder route) as a transient, C = 1e6 J/(m^3 K): 1.2e9 J of
    stored heat against about 950 J of Joule energy."""
    from test_joule_steady3d import card2
    data = card2()
    for material in data["materials"].values():
        material["volumetric_heat_capacity"] = "1e6 J/(m^3 K)"
    p = data["physics"]["joule"]
    p.update(type="joule.transient3d", initial_temperature="300 K", iteration={"temperature_tolerance": "1e-10 K"})
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 10, 20, 30]}}
    return data


def two_layer_rod(oxide):
    data = flipped_rod(oxide)
    data["geometry"]["components"]["bar"]["features"][0]["layers"].reverse()   # the oxide at the z1 end
    return data


@pytest.mark.parametrize("case", ["card 2, C = 1e6", "two-layer rod, 1e-20 S/m"])
def test_the_energy_residual_is_summed_from_the_interval_increments(case):
    """The stored-heat change is the sum of dt x heat_storage_rate. The difference of the absolute stored heats
    gave 4.9e-11 on card 2 and 1.0 on the rod, from their roundoff (measured 2026-11-29)."""
    data = card2_transient() if case.startswith("card") else two_layer_rod("1e-20 S/m")
    result = run(Document.from_dict(data), verbose=False)
    t = result.totals()
    print(f"{case}: relative energy residual {t['relative_energy_residual']:.2e}; Joule energy "
          f"{t['joule_energy']:.3g} J; stored heat {float(result.solution.heat.stored_heat[-1]):.3g} J")
    assert t["relative_energy_residual"] <= 1e-9


# ----------------------------------------------------------------------------- inputs refused by name (review item 7, 9)

def padded_bar():
    """The constant bar with a box feature "pad" over its lowest 0.05 m: pad.z0 is the whole z0 face."""
    data = bar(2, sigma="10 S/m")
    comp = data["geometry"]["components"]["bar"]
    comp["background"] = {"material": "rod"}
    comp["features"] = [{"name": "pad", "type": "box", "xmin": 0, "xmax": W, "ymin": 0, "ymax": W, "zmin": 0,
                         "zmax": 0.05, "material": "rod"}]
    return data


def test_a_natural_condition_on_a_fixed_temperature_face_is_refused_at_validation():
    data = bar(4)
    p = data["physics"]["joule"]
    p["prescribed_temperature"] = {"z1": "300 K"}
    p["convection"] = {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}
    err = _refused(data)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.convection.z1")
    assert _named(err) == ("physics.joule.convection.z1: z1 has a fixed temperature; a convection cannot act on a "
                           "fully prescribed-temperature face")


def test_a_zero_conductivity_is_refused_at_validation():
    err = _refused(bar(4, sigma="0 S/m"))
    assert (err.code, err.path) == ("E-DOMAIN", "materials.rod.electrical_conductivity")
    assert _named(err) == "Electrical conductivity of rod is 0 S/m; an insulator needs a small positive value."


def test_a_model_with_an_open_valid_bound_is_refused_at_validation():
    err = _refused(bar(4, sigma=dict(MODEL, valid={"temperature": [None, "320 K"]})))
    assert (err.code, err.path) == ("E-VALUE-FORM", "materials.rod.electrical_conductivity.valid.temperature")
    assert _named(err) == "give two temperatures [low, high]; an open bound is not taken"


def test_a_temperature_leaving_the_valid_range_during_the_run_is_refused_by_name():
    """The sigma(T) bar heated for 100 s: the rod passes 320 K, the model's upper bound, on interval 6."""
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(bar(8, end=100.0)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-OUTSIDE-VALID",
                                                "materials.rod.electrical_conductivity.valid.temperature")
    message = _named(err.value)
    assert message.startswith("On interval 6 (midpoint 81.25 s) the temperature of material rod reached 321.5 K, "
                              "outside the conductivity model's valid range [298, 320] K")
    assert message.endswith("widen valid.temperature where the model holds, end the study earlier or lower the "
                            "potentials.")


def test_two_names_for_the_same_faces_are_told_to_use_one_name():
    data = padded_bar()
    p = data["physics"]["joule"]
    p["prescribed_electric_potential"] = {"pad.z0": "2 V", "z1": "0 V"}
    p["convection"] = {"z0": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.joule.convection.z0")
    assert _named(err.value) == ("pad.z0 and z0 name the same faces; joule.transient3d solves both fields on one "
                                 "mesh, where each face carries one name: give the fixed potential and the heat "
                                 "condition under one name.")


def test_a_2d_component_is_told_the_transient_kind():
    data = bar(4)
    data["geometry"]["components"]["bar"]["dimension"] = "2d"
    err = _refused(data)
    assert (err.code, err.path) == ("E-CONTRACT", "geometry.components.bar.dimension")
    assert _named(err) == ("joule.transient3d takes a 3d component; for 2d regions, joule.temperature2d solves "
                           "steady Joule heating with a conductivity model")


def test_a_conductivity_model_is_recorded_with_units():
    """As joule.temperature2d writes it: every model value a value object (review item 8)."""
    s = run(Document.from_dict(bar(2)), verbose=False).summary()
    expected = {"model": "linear_resistivity", "reference_conductivity": {"value": 10.0, "unit": "S/m"},
                "reference_temperature": {"value": 300.0, "unit": "K"},
                "resistivity_temperature_coefficient": {"value": 0.25, "unit": "1/K"},
                "valid": {"temperature": [{"value": 298.0, "unit": "K"}, {"value": 320.0, "unit": "K"}]}}
    assert s["regions"]["rod"]["electrical_conductivity"] == expected
    assert s["materials"]["rod"]["electrical_conductivity"] == expected


# ----------------------------------------------------------------------------- equal fixed potentials

def test_equal_fixed_potentials_solve_with_no_current():
    import warnings
    data = bar(4)
    data["physics"]["joule"]["prescribed_electric_potential"] = {"z0": "1 V", "z1": "1 V"}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        result = run(Document.from_dict(data), verbose=False)
        s = result.summary()
    assert result.inward_current()["z0"].tolist() == [0.0] * 4 == result.inward_current()["z1"].tolist()
    assert np.all(np.asarray(result.solution.heat.temperature) == 300.0)
    b = s["balance"]
    assert b["potential_difference"] == {"unit": "V", "values": [0.0] * 4} and "resistance" not in b
    (found,) = [d for d in result.doc.diagnostics if d.code == "I-NO-CURRENT"]
    assert (found.path, found.message) == ("physics.joule.prescribed_electric_potential",
                                           "Every fixed potential is 1 V: no current flows and nothing is heated.")


def test_three_terminals_two_of_them_equal_run():
    data = card2_transient()
    data["mesh"]["element_size"] = "0.2 m"
    data["physics"]["joule"]["prescribed_electric_potential"] = {"via.bottom": "1 V", "via.top": "1 V", "x0": "0 V"}
    del data["physics"]["joule"]["convection"]          # z1 holds via.top; one name per face
    result = run(Document.from_dict(data), verbose=False)
    currents = {k: v[-1] for k, v in result.inward_current().items()}
    assert abs(sum(currents.values())) <= 1e-12 * max(abs(v) for v in currents.values())
    assert "resistance" not in result.summary()["balance"]


# ----------------------------------------------------------------------------- the kind against galerkin called directly

def _history_sha(heat_temperature, electric, currents):
    import hashlib
    h = hashlib.sha256()
    for a in (heat_temperature, *[e.electric_potential for e in electric], *[e.joule_power_density for e in electric],
              currents):
        h.update(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes())
    return h.hexdigest()


@pytest.mark.parametrize("case", ["constant bar (extrude route)", "card 2 (builder route)"])
def test_the_kind_equals_galerkin_called_directly_bit_for_bit(case):
    """simcase.run against solve_transient_joule_heat_3d with inputs built here from the mesh tags, and
    solve_joule3d on the mesh3d_from_arrays read-back: the same SHA-256 of the temperature history, the
    potentials, the Joule power densities and the terminal currents."""
    import io
    from galerkin.transient_joule_heat3d import solve_transient_joule_heat_3d
    from simcase import build_joule3d_mesh, mesh3d_from_arrays, mesh3d_to_arrays, solve_joule3d
    if case.startswith("constant"):
        data = bar(4, sigma="10 S/m")
        sigma, kappa, capacity, volts = {"rod": 10.0}, {"rod": 2.0}, {"rod": 1000.0}, {"z0": V, "z1": 0.0}
        heat = {}
    else:
        data = card2_transient()
        data["mesh"]["element_size"] = "0.2 m"
        sigma, kappa = {"via": 100.0, "background": 1.0}, {"via": 100.0, "background": 1.0}
        capacity, volts = {"via": 1e6, "background": 1e6}, {"z0": 1.0, "z1": 0.0}
        heat = {"convection": {"z1": (20.0, 300.0)}}
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    built = build_joule3d_mesh(copy.deepcopy(data))
    mesh = getattr(built, "mesh", built)                 # the builder and meshloom routes return a Mesh3DResult
    regions = list(mesh.region_names)
    fixed = None
    if case.startswith("card"):
        fixed = {int(n): 300.0 for n in sorted(np.unique(mesh.tagged_faces["z0"]).tolist())}
    times = np.asarray(data["study"]["time"]["values"], dtype=float)
    direct = solve_transient_joule_heat_3d(
        mesh, time=times, initial_temperature=np.full(mesh.num_nodes, 300.0),
        electrical_conductivity={r: sigma[r] for r in regions}, prescribed_electric_potential=volts,
        thermal_conductivity={r: kappa[r] for r in regions}, volumetric_heat_capacity={r: capacity[r] for r in regions},
        temperature_tolerance=1e-10, relative_tolerance=1e-10, iteration_limit=100, relaxation_factor=1.0,
        prescribed_temperature=fixed, **heat)
    expected = _history_sha(direct.heat.temperature, direct.electric,
                            [[float(e.inward_current[k]) for k in volts] for e in direct.electric])

    def sha(r):
        return _history_sha(r.solution.heat.temperature, r.solution.electric,
                            [[float(e.inward_current[k]) for k in volts] for e in r.solution.electric])

    assert sha(result) == expected
    buf = io.BytesIO()
    np.savez(buf, **mesh3d_to_arrays(built, data))
    buf.seek(0)
    with np.load(buf) as f:
        back = mesh3d_from_arrays({k: f[k] for k in f.files}, copy.deepcopy(data))
    assert sha(solve_joule3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False)) == expected


# ----------------------------------------------------------------------------- routes, retagging, refusals

def test_the_meshloom_route_runs_and_balances():
    result = run(Document.from_dict(padded_bar()), verbose=False)
    assert result.route == "meshloom"
    current = result.inward_current()
    np.testing.assert_allclose(current["z1"], -current["z0"], rtol=1e-12)
    assert result.totals()["relative_energy_residual"] <= 1e-9


def test_retagged_selectors_carry_the_steady_kinds_current():
    """Builder parts (via.bottom, via.top) are not mesh tags: both kinds retag a copy of the mesh the same
    way, and with a constant conductivity the transient current equals the steady one bit for bit."""
    data = card2_transient()
    data["mesh"]["element_size"] = "0.2 m"
    p = data["physics"]["joule"]
    p["prescribed_electric_potential"] = {"via.bottom": "1 V", "via.top": "0 V"}
    del p["convection"]
    transient = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    steady = copy.deepcopy(data)
    del steady["study"]
    for material in steady["materials"].values():
        del material["volumetric_heat_capacity"]
    steady["physics"]["joule"] = {"type": "joule.steady3d", "prescribed_electric_potential": p["prescribed_electric_potential"],
                                  "prescribed_temperature": {"z0": "300 K"}}
    steady_result = run(Document.from_dict(steady), verbose=False)
    assert transient.route == steady_result.route == "builder"
    for key in ("via.bottom", "via.top"):
        assert transient.inward_current()[key].tolist() == [steady_result.inward_current[key]] * 3


def test_iteration_method_is_refused():
    data = bar(4)
    data["physics"]["joule"]["iteration"]["method"] = "newton"
    err = _refused(data)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.iteration.method")


def test_a_fixed_potential_and_a_heat_condition_on_overlapping_faces_are_refused():
    data = card2_transient()
    data["mesh"]["element_size"] = "0.2 m"
    p = data["physics"]["joule"]
    p["convection"] = {"via.bottom": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}
    p["prescribed_temperature"] = {"z1": "300 K"}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.joule.convection.via.bottom")
    assert _named(err.value) == ("z0 and via.bottom share some faces; joule.transient3d solves both fields on one "
                                 "mesh, where each face carries one name: put a fixed potential and a heat flux or "
                                 "convection on faces that do not overlap, or on the same faces under one name.")


# ----------------------------------------------------------------------------- the conservation residual

def _window_bar():
    data = bar(8)
    data["physics"]["joule"]["electric_potential_window"] = ["0 s", "1 s"]
    return data


def test_an_interval_with_no_flow_reads_against_the_capacity_scale():
    """The window bar: with the voltage off and the body insulated every flow is exactly 0, and the residual
    reads |imbalance| / (C Theta / dt) (it read 1.0 on the last four intervals before)."""
    result = run(Document.from_dict(_window_bar()), verbose=False)
    residual = result.intervals()["relative_conservation_residual"]
    assert residual.max() <= 1e-9
    s = result.summary()
    assert s["conservation_scale"]["unit"] == "J" and s["conservation_scale"]["value"] == result.conservation_scale()


@pytest.mark.parametrize("interval", [0, 5])
def test_a_broken_balance_is_still_seen(interval):
    """+1 % of the generated rate (interval 0, with flow) or of the run's largest generated rate (interval 5,
    no flow) added to the storage, through the summary's own formula: >= 1e-3 on that interval."""
    from simcase.thermal_transient3d import relative_conservation_residual
    result = run(Document.from_dict(_window_bar()), verbose=False)
    i = result.intervals()
    storage = i["heat_storage_rate"].copy()
    storage[interval] += 0.01 * (i["generated_heat_rate"][interval] if interval == 0 else i["generated_heat_rate"].max())
    residual = relative_conservation_residual(storage, i["generated_heat_rate"], -i["outward_reaction_heat_rate"],
                                              i["outward_prescribed_heat_rate"], i["outward_convective_heat_rate"],
                                              result.conservation_scale(), np.diff(np.asarray(result.solution.heat.time)))
    assert residual[interval] >= 1e-3


def test_an_interval_with_flow_keeps_the_sum_of_absolute_totals():
    result = run(Document.from_dict(bar(8)), verbose=False)
    i = result.intervals()
    magnitude = sum(np.abs(i[k]) for k in ("heat_storage_rate", "generated_heat_rate", "outward_reaction_heat_rate",
                                           "outward_prescribed_heat_rate", "outward_convective_heat_rate"))
    assert i["relative_conservation_residual"].tolist() == (np.abs(i["heat_rate_imbalance"]) / magnitude).tolist()
