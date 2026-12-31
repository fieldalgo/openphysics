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


def test_the_log_names_an_iterated_electric_solve(monkeypatch):
    data = bar()
    data["physics"]["joule"]["electric_potential_window"] = ["0 s", "1 s"]      # the last interval has nothing to iterate
    assert not any("electric solve" in line for line in run(Document.from_dict(copy.deepcopy(data)), verbose=False).log)
    monkeypatch.setattr("galerkin._spd_solve.ITERATIVE_ABOVE", 10)
    monkeypatch.setattr("galerkin.electric3d._iterates", lambda stiffness, increment, solves: bool(increment.any()))
    result = run(Document.from_dict(data), verbose=False)
    assert result.solution.electric[-1].solver_path["iterations"] == 0
    iterations = [e.solver_path["iterations"] for e in result.solution.electric if e.solver_path["iterations"]]
    assert f"electric solve: {iterations[-1]} iteration(s), preconditioner diagonal" in result.log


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


def test_the_steady_kind_takes_a_conductivity_model_with_its_iteration():
    """joule.steady3d takes the model since 2026-12-07 (tests/simcase/test_joule_steady3d_temperature.py); without
    its iteration block it asks for one."""
    data = bar(8)
    data["physics"]["joule"] = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": "1 V", "z1": "0 V"},
                                "prescribed_temperature": {"z0": "300 K"}}
    del data["study"]
    err = _refused(data)
    assert (err.code, err.path) == ("E-KEY-MISSING", "physics.joule.iteration")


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
    terminal), where the power balance of the uncorrected potential fails from a conductivity ratio of about 1e5."""
    data = bar(4, sigma="10 S/m")
    data["geometry"]["components"]["bar"]["features"][0]["layers"] = [
        {"name": "oxide", "thickness": 0.1, "material": "oxide"}, {"name": "rod", "thickness": 0.1, "material": "rod"}]
    data["materials"]["oxide"] = dict(data["materials"]["rod"], electrical_conductivity=oxide)
    return data


def _named(err):
    return [d for d in err.diagnostics if d.severity == "error"][0].message


@pytest.mark.parametrize("oxide", ["1e-4", "1e-5", "1.1e-5", "1e-20"])
def test_the_flipped_rod_runs_with_the_series_current(oxide):
    """These failed the electric power balance (named, or as a bare ValueError) until the electric solve took
    each terminal's current from its own datum (galerkin, 2026-11-29), and 1e-20 S/m (ratio 1e21) until a refused solution was
    corrected from its potential differences (2026-12-24). Closed form: I = V / (R_oxide + R_rod),
    R = 0.1 m / (sigma W^2); <= 1e-12 relative at both terminals."""
    result = run(Document.from_dict(flipped_rod(f"{oxide} S/m")), verbose=False)
    current = V / (0.1 / (float(oxide) * W ** 2) + 0.1 / (10.0 * W ** 2))
    for key, sign in (("z0", 1.0), ("z1", -1.0)):
        assert np.all(np.abs(sign * result.inward_current()[key] / current - 1.0) <= 1e-12)


def test_a_conductivity_ratio_the_balance_checks_refuse_is_refused_in_the_words_of_its_class():
    """The rod with an oxide of 1e-200 S/m: no correction resolves the drop in the rest. The 3D heat kinds' words for a failed
    balance. A conductor of 1e20 S/m inside the rod that no terminal touches, refused until 2026-12-25, runs."""
    data = flipped_rod("1 S/m")
    data["geometry"]["components"]["bar"]["features"].append(
        {"name": "loose", "type": "box", "xmin": W/4, "xmax": 3*W/4, "ymin": W/4, "ymax": 3*W/4, "zmin": 0.13, "zmax": 0.17,
         "material": "loose"})
    currents = []
    for sigma in ("1e12 S/m", "1e20 S/m"):
        data["materials"]["loose"] = dict(data["materials"]["rod"], electrical_conductivity=sigma)
        currents.append(run(Document.from_dict(data), verbose=False).inward_current()["z0"])
    np.testing.assert_allclose(currents[1], currents[0], rtol=1e-10, atol=0)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(flipped_rod("1e-200 S/m")), verbose=False)
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "physics.joule")
    assert _named(err.value) == ("the joule.transient3d solve does not balance within its tolerance with these "
                                 "values (electric solve failed discrete power balance); check the material and "
                                 "boundary values for numbers far apart in size.")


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
    """Damped, the document converges within iteration_limit 100, and more damping takes more passes (measured
    15 at 0.5 and 45 at 0.25). The counts themselves are not pinned: the pass that meets the tolerance sits
    within a few times the tolerance (2.4x at 0.5) and may move with rounding."""
    counts = {}
    for relaxation in (0.5, 0.25):
        result = run(Document.from_dict(hard_driven_bar(relaxation)), verbose=False)
        counts[relaxation] = int(result.solution.iteration_count[0])
        assert 1 < counts[relaxation] < 100
    assert counts[0.25] > counts[0.5]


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


# ----------------------------------------------------------------------------- inputs refused by name

def padded_bar():
    """The constant bar with a box feature "pad" over its lowest 0.05 m: pad.z0 is the whole z0 face."""
    data = bar(2, sigma="10 S/m")
    comp = data["geometry"]["components"]["bar"]
    comp["background"] = {"material": "rod"}
    comp["features"] = [{"name": "pad", "type": "box", "xmin": 0, "xmax": W, "ymin": 0, "ymax": W, "zmin": 0,
                         "zmax": 0.05, "material": "rod"}]
    return data


def test_a_natural_condition_on_a_fixed_temperature_face_is_refused():
    data = bar(4)
    p = data["physics"]["joule"]
    p["prescribed_temperature"] = {"z1": "300 K"}
    p["convection"] = {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.joule.convection.z1")
    assert _named(err.value) == ("physics.joule.convection.z1: z1 names faces that z1 holds at a fixed temperature; a "
                                 "convection cannot act on a fully prescribed-temperature face")


def test_a_zero_conductivity_is_refused_as_the_3d_heat_kinds_refuse_it():
    err = _no_warning_refusal(bar(4, sigma="0 S/m"))
    assert (err.code, err.path) == ("E-DOMAIN", "physics.joule")
    assert _named(err) == ("the joule.transient3d solve needs a finite positive value here (electrical_conductivity"
                           "['rod'] must be a finite positive number); check the material values.")


def test_the_start_and_window_refusals_print_plain_numbers_and_names():
    """No Python repr in the words: 300 K, not 300.0 K; rod, not 'rod'."""
    data = bar(2)
    data["physics"]["joule"]["initial_temperature"] = "330 K"
    err = _refused(data)
    assert (err.code, err.path) == ("E-OUTSIDE-VALID", "physics.joule.initial_temperature")
    assert _named(err) == "330 K lies outside the valid.temperature range [298, 320] K of material rod"
    data = bar(2, sigma="10 S/m")
    data["physics"]["joule"]["prescribed_temperature"] = {"z0": "310 K"}
    err = _refused(data)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.prescribed_temperature.z0")
    assert _named(err) == ("physics.joule.prescribed_temperature.z0: a fixed temperature must equal "
                           "initial_temperature (310 K and 300 K): the transient starts from a uniform temperature")
    data = bar(2, sigma="10 S/m")
    data["physics"]["joule"]["electric_potential_window"] = ["0 s", "0.5 s"]
    err = _refused(data)
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule.electric_potential_window")
    assert _named(err) == ("physics.joule.electric_potential_window: 0.5 s is not a study time; both ends of the "
                           "window must be study times (an interval is on when its midpoint lies inside the window)")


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
    """As joule.temperature2d writes it: every model value a value object."""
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
# Pre-registered (fixed before measuring; never loosened), thermal.transient3d's definition:
# relative_conservation_residual_k = |imbalance_k| / D, D = max_k D_k, D_k the sum over nodes of |storage| +
# |generated| + |reaction| + |prescribed| + |convective| (0 when D is 0). (i) A correct solve reads <= 1e-9 on every
# interval of JH7 at 8, 16 and 32 intervals, the cooled bar and the window bar; (ii) the key equals the helper on
# the heat solution's nodal rates, bit for bit; (iii) the summary has no conservation_scale; (iv) +1 % of the run's
# largest generated rate added to one interval's storage reads >= 1e-3, with flow (interval 0) and without
# (interval 5); (v) the window bar's intervals with no flow (4-7) read <= 1e-9; (vii) the summary's
# largest_gross_heat_rate is {value: D, unit: W}, D recomputed from the nodal rates bit for bit and equal to the
# helper's; (viii) |key_k x D - |heat_rate_imbalance_k|| <= 8 eps D on every interval (the summary's imbalance and the
# helper's add the same five totals, each at most D, in two orders: 4 roundings of eps D, then quotient and product).

def _window_bar():
    data = bar(8)
    data["physics"]["joule"]["electric_potential_window"] = ["0 s", "1 s"]
    return data


def _cooled_bar():
    physics = {"type": "joule.transient3d", "prescribed_electric_potential": {"z0": f"{V} V", "z1": "0 V"},
               "initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
               "convection": {"z1": {"heat_transfer_coefficient": "40 W/(m^2 K)", "ambient_temperature": "300 K"}},
               "iteration": {"temperature_tolerance": "1e-10 K"}}
    return bar(8, physics=physics)


def _nodal(result):
    """The five per-node rate histories (W, shape (S-1, N)) in the helper's order; reaction is inward."""
    h = result.solution.heat
    return [np.array(getattr(h, k), dtype=float) for k in ("heat_storage_rate", "generated_heat_rate",
                                                              "reaction_heat_rate", "outward_prescribed_heat_rate",
                                                              "outward_convective_heat_rate")]


RESIDUAL_CASES = {"JH7 8": lambda: bar(8), "JH7 16": lambda: bar(16), "JH7 32": lambda: bar(32),
                  "cooled bar": _cooled_bar, "window bar": _window_bar}


@pytest.mark.parametrize("case", list(RESIDUAL_CASES))
def test_the_residual_is_thermal_transient3d_s_and_reads_small_on_a_correct_solve(case):
    from simcase.thermal_transient3d import relative_conservation_residual
    result = run(Document.from_dict(RESIDUAL_CASES[case]()), verbose=False)
    s = result.summary()
    key = np.asarray(s["relative_conservation_residual"]["values"])
    print(f"{case}: {len(key)} intervals; largest key {key.max():.3e} at interval {int(key.argmax())}")
    assert key.max() <= 1e-9                                                               # (i)
    assert key.tolist() == relative_conservation_residual(*_nodal(result)).tolist()        # (ii)
    assert "conservation_scale" not in s and not hasattr(result, "conservation_scale")     # (iii)
    from simcase.thermal_transient3d import largest_gross_heat_rate
    nodal = _nodal(result)
    D = float(np.max(sum(np.abs(a).sum(axis=1) for a in nodal)))
    assert s["largest_gross_heat_rate"] == {"value": D, "unit": "W"}                       # (vii)
    assert D == largest_gross_heat_rate(*nodal)
    gap = np.abs(key * D - np.abs(np.asarray(s["heat_rate_imbalance"]["values"])))
    print(f"{case}: D {D!r} W; largest |key x D - |imbalance|| {gap.max():.3e} W = {gap.max() / D:.3e} D")
    assert gap.max() <= 8 * np.finfo(float).eps * D                                        # (viii)


def test_an_interval_with_no_flow_reads_small():
    """(v) The window bar: with the voltage off and the body insulated every flow is exactly 0 on intervals 4-7
    (it read 1.0 there before)."""
    result = run(Document.from_dict(_window_bar()), verbose=False)
    i = result.intervals()
    for k in ("generated_heat_rate", "outward_reaction_heat_rate", "outward_prescribed_heat_rate",
              "outward_convective_heat_rate"):
        assert not i[k][4:].any()
    residual = i["relative_conservation_residual"]
    print(f"window bar, intervals 4-7: {[f'{v:.3e}' for v in residual[4:]]}")
    assert residual[4:].max() <= 1e-9


@pytest.mark.parametrize("interval", [0, 5])
def test_a_broken_balance_is_still_seen(interval):
    """(iv) +1 % of the run's largest generated rate added to one node's storage on interval 0 (with flow) or 5
    (no flow), through the helper the summary uses: >= 1e-3 on that interval."""
    from simcase.thermal_transient3d import relative_conservation_residual
    result = run(Document.from_dict(_window_bar()), verbose=False)
    nodal = _nodal(result)
    nodal[0][interval, 0] += 0.01 * float(np.max(nodal[1].sum(axis=1)))
    broken = float(relative_conservation_residual(*nodal)[interval])
    print(f"broken interval {interval}: {broken:.3e}")
    assert broken >= 1e-3


# ----------------------------------------------------------------------------- the bounds on the Picard work
# A run ends at the first interval that does not converge within iteration_limit, so with these two bounds the
# work is at most (intervals) x MAXIMUM_ITERATION_LIMIT passes, each one electric and one heat solve.

def _iteration(**values):
    data = bar(1)
    data["physics"]["joule"]["iteration"].update(values)
    return data


@pytest.mark.parametrize("limit", [0, 1001, 10 ** 9])
def test_an_iteration_limit_outside_its_bounds_is_refused_at_validation(limit):
    from simcase.joule3d import MAXIMUM_ITERATION_LIMIT
    with pytest.raises(DocumentError) as err:
        Document.from_dict(_iteration(iteration_limit=limit))
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "physics.joule.iteration.iteration_limit")
    assert _named(err.value) == (f"iteration_limit is {limit}; joule.transient3d takes a whole number of passes "
                                 f"from 1 to {MAXIMUM_ITERATION_LIMIT}.")


@pytest.mark.parametrize("relaxation", [0.005, 1e-9, 1.5, 1.999])
def test_a_relaxation_factor_outside_its_bounds_is_refused_at_validation(relaxation):
    from simcase.joule3d import MAXIMUM_RELAXATION_FACTOR, MINIMUM_RELAXATION_FACTOR
    with pytest.raises(DocumentError) as err:
        Document.from_dict(_iteration(relaxation_factor=relaxation))
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "physics.joule.iteration.relaxation_factor")
    assert _named(err.value) == (f"relaxation_factor is {relaxation:g}; joule.transient3d takes a value from "
                                 f"{MINIMUM_RELAXATION_FACTOR:g} to {MAXIMUM_RELAXATION_FACTOR:g}.")


@pytest.mark.parametrize("relaxation", [0.0, -1.0, 2.0, 3.0])
def test_a_relaxation_factor_outside_the_schemas_domain_gets_the_schemas_words_first(relaxation):
    """Two layers: the shared quantity rule (0 < r < 2) answers first; the kind's range (0.01 to 1) inside it."""
    with pytest.raises(DocumentError) as err:
        Document.from_dict(_iteration(relaxation_factor=relaxation))
    assert (err.value.code, err.value.path) == ("E-DOMAIN", "physics.joule.iteration.relaxation_factor")
    assert _named(err.value).endswith("relaxation_factor must be > 0 and < 2.")
    assert "joule.transient3d takes" not in str(err.value)


def test_the_bounds_themselves_are_accepted():
    from simcase.joule3d import MAXIMUM_ITERATION_LIMIT, MINIMUM_RELAXATION_FACTOR
    for values in ({"iteration_limit": 1}, {"iteration_limit": MAXIMUM_ITERATION_LIMIT},
                   {"relaxation_factor": MINIMUM_RELAXATION_FACTOR}, {"relaxation_factor": 1.0}):
        Document.from_dict(_iteration(**values))


def test_a_document_asking_for_unbounded_picard_work_is_refused_before_any_solve(monkeypatch):
    """A document asking for 199 intervals, iteration_limit 1e9, relaxation_factor 1e-9 (about 19 years of
    passes); refused at validation, with no electric solve. An electric solve fails the test at once instead of
    running the document."""
    import galerkin.electric3d
    import galerkin.transient_joule_heat3d
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        raise AssertionError("an electric solve was reached")

    monkeypatch.setattr(galerkin.electric3d, "solve_steady_electric_3d", counted)
    monkeypatch.setattr(galerkin.transient_joule_heat3d, "solve_steady_electric_3d", counted)
    data = bar(199)
    data["physics"]["joule"]["iteration"].update(iteration_limit=10 ** 9, relaxation_factor=1e-9)
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert err.value.code == "E-DOMAIN" and err.value.path.startswith("physics.joule.iteration.")
    assert len(calls) == 0


def test_the_advice_never_names_a_relaxation_factor_below_the_bound():
    """Exhausted at the smallest relaxation factor, the refusal advises a shorter time step only."""
    from simcase.joule3d import MINIMUM_RELAXATION_FACTOR
    data = hard_driven_bar(MINIMUM_RELAXATION_FACTOR)
    data["physics"]["joule"]["iteration"]["iteration_limit"] = 2
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert err.value.code == "E-LOOP-DIVERGED"
    assert _named(err.value).endswith(f"iteration.relaxation_factor is already {MINIMUM_RELAXATION_FACTOR:g}, the "
                                      "smallest this kind takes; shorten the time step.")
    data = hard_driven_bar(0.015)
    data["physics"]["joule"]["iteration"]["iteration_limit"] = 2
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert _named(err.value).endswith(f"lower iteration.relaxation_factor (now 0.015), for example to "
                                      f"{MINIMUM_RELAXATION_FACTOR:g}, or shorten the time step.")


# ----------------------------------------------------------------------------- an accepted result is physical
# Rule: a result with a temperature at or below 0 K, or not finite, is refused (backstop), and so is a run whose
# relative_conservation_residual exceeds RESIDUAL_LIMIT on any interval. Accepted and refused cases keep a margin of at
# least 10x to the bound on every CPU setting tried (default, NPY_DISABLE_CPU_FEATURES "X86_V3 X86_V4 AVX512_ICL
# AVX512_SPR", OPENBLAS_CORETYPE=Haswell; 2026-12-01): one insulated interval of 1e6 s reads 5.9e-10 or 2.5e-10
# (accepted), one of 1e13 s reads 0.02 or 0.015 (refused). One of 1e11 s reads 1.1e-4 on SkylakeX kernels but 1.5e-5 on
# Haswell, 1.5x from the bound, so it is not a test case.

def _one_long_interval(end):
    data = bar(1, end=end, sigma="10 S/m")
    return data


def test_one_long_interval_whose_balance_holds_is_accepted():
    from simcase.joule3d import RESIDUAL_LIMIT
    result = run(Document.from_dict(_one_long_interval(1e6)), verbose=False)
    residual = result.intervals()["relative_conservation_residual"]
    assert residual.max() <= RESIDUAL_LIMIT / 10


def test_an_interval_too_long_for_the_balance_is_refused_by_name():
    from simcase.joule3d import RESIDUAL_LIMIT
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(_one_long_interval(1e13)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "study.time")
    words = _named(err.value)
    assert words.startswith("The heat balance of interval 0 (0 to 1e+13 s) is off by ")
    assert words.endswith(f"of the run's largest heat rate, more than {RESIDUAL_LIMIT:g}: the interval is too long "
                          "for the solve to keep its digits. Use shorter intervals.")
    off = float(words.split("is off by ")[1].split()[0])
    assert off >= 10 * RESIDUAL_LIMIT


#: what a document whose solve has lost every digit may end in: the backstop's code, the balance check's, or the
#: model's valid range, each at its path; never a result
LOST_DIGITS = {("E-TEMPERATURE-NONPOSITIVE", "study.time"), ("E-CONTRACT", "study.time"),
               ("E-OUTSIDE-VALID", "materials.rod.electrical_conductivity.valid.temperature")}


def _lost_digits(case):
    if case == "one interval of 1e15 s":
        return _one_long_interval(1e15)
    if case == "a heat capacity of 1e-300":
        data = bar(2, sigma="10 S/m")
        data["materials"]["rod"]["volumetric_heat_capacity"] = "1e-300 J/(m^3 K)"
        return data
    data = bar(1)
    data["study"]["time"]["values"] = [0, 1e300]
    return data


@pytest.mark.parametrize("case", ["one interval of 1e15 s", "a heat capacity of 1e-300", "sigma(T) over 1e300 s"])
def test_a_solve_that_lost_every_digit_never_returns_a_result(case):
    """The code is not pinned: the solve has lost every digit, and which garbage it produces depends on the BLAS
    kernel. On 2026-12-01 the SkylakeX kernels (default and with every numpy dispatch target off) gave
    E-TEMPERATURE-NONPOSITIVE for all three; the Haswell kernels gave E-CONTRACT (1e15 s, off by 0.85; the tiny
    capacity, off by 1) and E-OUTSIDE-VALID (sigma(T), 1.8e16 K). Nothing about an accepted result changes."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(DocumentError) as err:
            run(Document.from_dict(_lost_digits(case)), verbose=False)
    assert (err.value.code, err.value.path) in LOST_DIGITS


def test_the_rule_at_and_above_the_bound():
    """The check itself, on a hand-made ledger: equal to the bound is accepted, above it refused; a temperature at or
    below 0 K or not finite is refused with the time and the place."""
    from simcase.joule3d import RESIDUAL_LIMIT, check_heat_history
    doc = Document.from_dict(bar(2))
    temperature = np.full((3, 4), 300.0)
    times = np.array([0.0, 1.0, 2.0])
    nodes = np.array([[0.0, 0.0, 0.0], [0.05, 0.0, 0.0], [0.0, 0.05, 0.0], [0.0, 0.0, 0.2]])
    check_heat_history(doc, times, temperature, np.array([0.0, RESIDUAL_LIMIT]), nodes)
    with pytest.raises(DocumentError) as err:
        check_heat_history(doc, times, temperature, np.array([0.0, RESIDUAL_LIMIT * (1 + 1e-12)]), nodes)
    assert err.value.code == "E-CONTRACT" and "interval 1 (1 to 2 s)" in _named(err.value)
    temperature[2, 1] = -1.5
    with pytest.raises(DocumentError) as err:
        check_heat_history(doc, times, temperature, np.array([0.0, 0.0]), nodes)
    assert (err.value.code, err.value.path) == ("E-TEMPERATURE-NONPOSITIVE", "study.time")
    assert _named(err.value) == ("The solved temperature is at or below 0 K at t = 2 s (-1.5 K at (0.05, 0, 0) m); "
                                 "a temperature at or below 0 K is not physical. Use shorter intervals between study "
                                 "times, or check the heat flowing out of the body.")
    for bad in (0.0, np.nan, np.inf):
        temperature[2, 1] = bad
        with pytest.raises(DocumentError) as err:
            check_heat_history(doc, times, temperature, np.array([0.0, 0.0]), nodes)
        assert err.value.code == ("E-TEMPERATURE-NONPOSITIVE" if np.isfinite(bad) else "E-DOMAIN")
    assert _named(err.value) == ("The solved temperature is not a finite number at t = 2 s (at (0.05, 0, 0) m). Use "
                                 "shorter intervals between study times, or check the heat flowing into the body.")


# ----------------------------------------------------------------------------- every solver refusal is coded
# Rule: every galerkin ValueError the kinds can reach ends in a coded refusal with a path, named where
# its cause is known, and no numpy warning comes first.

def _no_warning_refusal(data):
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(DocumentError) as err:
            run(Document.from_dict(data), verbose=False)
    return err.value


@pytest.mark.parametrize("kind", ["joule.transient3d", "joule.steady3d"])
def test_potentials_beyond_floating_point_range_are_refused_in_the_words_of_their_class(kind):
    import test_joule_steady3d as steady
    data = bar(2, sigma="10 S/m") if kind == "joule.transient3d" else steady.bar(0.02)
    next(iter(data["physics"].values()))["prescribed_electric_potential"]["z0"] = "1e300 V"
    err = _no_warning_refusal(data)
    assert (err.code, err.path) == ("E-DOMAIN", "physics.joule")
    assert _named(err) == (f"the {kind} solve goes beyond the floating-point range with these values (electric "
                           "solution or Joule power exceeds floating-point range); check the material and boundary "
                           "values for very large or very small numbers.")


def test_a_temperature_below_absolute_zero_inside_the_solve_is_refused_by_name(monkeypatch):
    """galerkin stops when an interval hands a temperature below 0 K to the conductivity or to the next interval; its
    message names the interval it was solving, so the refusal names the time by which it happened. Stubbed: which
    document reaches this branch depends on the BLAS kernel (see the test above)."""
    import galerkin.transient_joule_heat3d

    def failing(*args, **kwargs):
        raise ValueError("Joule heat interval 1 (midpoint 1.5 s): temperature must have shape (N,) and contain "
                         "nonnegative Kelvin values")

    monkeypatch.setattr(galerkin.transient_joule_heat3d, "solve_transient_joule_heat_3d", failing)
    err = _no_warning_refusal(bar(2, sigma="10 S/m"))
    assert (err.code, err.path) == ("E-TEMPERATURE-NONPOSITIVE", "study.time")
    assert _named(err) == ("The solved temperature is at or below 0 K by t = 2 s; a temperature at or below 0 K is "
                           "not physical. Use shorter intervals between study times, or check the heat flowing out of "
                           "the body.")


@pytest.mark.parametrize("kind", ["joule.transient3d", "joule.steady3d"])
def test_any_other_solver_refusal_is_coded(kind, monkeypatch):
    """A galerkin ValueError no rule names still ends coded, with galerkin's words inside."""
    import galerkin.electric3d
    import galerkin.transient_joule_heat3d
    import test_joule_steady3d as steady

    def failing(*args, **kwargs):
        raise ValueError("a message no rule names")

    monkeypatch.setattr(galerkin.electric3d, "solve_steady_electric_3d", failing)
    monkeypatch.setattr(galerkin.transient_joule_heat3d, "solve_steady_electric_3d", failing)
    err = _no_warning_refusal(bar(2, sigma="10 S/m") if kind == "joule.transient3d" else steady.bar(0.02))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.joule")
    assert str(err).startswith(f"physics.joule: the {kind} solve cannot use these inputs (")
    assert str(err).endswith("a message no rule names).")


# ----------------------------------------------------------------------------- sigma at the end of each interval
# Gate: the insulated sigma(T) bar against an independent discrete backward Euler with sigma taken at
# each interval's end temperature, <= 1e-10 K (measured 5.8e-12 and 6.0e-12 K at 4 and 8 intervals; sigma taken at
# the start instead reads 1.2e-1 K at 4 intervals). The bar stays uniform, so each step is one quadratic:
# C (theta - theta_n) / dt = sigma0 / (1 + beta theta) (V / L)^2.

def _backward_euler_sigma_at_end(times):
    theta = [0.0]
    for a, b in zip(times[:-1], times[1:]):
        dose = (b - a) * SIGMA0 * (V / L) ** 2 / C
        lead = 1 - BETA * theta[-1]
        theta.append(2 * (theta[-1] + dose) / (lead + np.sqrt(lead * lead + 4 * BETA * (theta[-1] + dose))))
    return np.array(theta)


@pytest.mark.parametrize("intervals", [4, 8])
def test_sigma_is_taken_at_the_end_temperature_of_each_interval(intervals):
    result = run(Document.from_dict(bar(intervals)), verbose=False)
    rise = np.asarray(result.temperature) - T0
    error = float(np.max(np.abs(rise - _backward_euler_sigma_at_end(np.asarray(result.time))[:, None])))
    print(f"{intervals} intervals: max |theta - theta_BE(sigma at the end)| = {error:.3e} K")
    assert error <= 1e-10


# ----------------------------------------------------------------------------- the energy residual's scale

def test_the_energy_residual_is_the_imbalance_over_the_three_energies(monkeypatch):
    """relative_energy_residual = |joule - stored - outward| / (|joule| + |stored| + |outward|), on a stubbed ledger
    with a known imbalance (exact in floating point, so it does not depend on rounding): over two intervals of 1 s,
    Joule 6 J, stored 4 J, outward 1 J, imbalance 1 J, residual 1/11. A residual that dropped its scale reads 1."""
    result = run(Document.from_dict(bar(2, sigma="10 S/m")), verbose=False)
    assert np.diff(np.asarray(result.solution.heat.time)).tolist() == [1.0, 1.0]
    ledger = {"joule_power": np.array([4.0, 2.0]), "heat_storage_rate": np.array([3.0, 1.0]),
              "outward_heat_rate": np.array([0.5, 0.5])}
    monkeypatch.setattr(result, "intervals", lambda: ledger)
    t = result.totals()
    assert (t["joule_energy"], t["stored_heat_change"], t["outward_heat"], t["energy_imbalance"]) == (6.0, 4.0, 1.0, 1.0)
    assert t["relative_energy_residual"] == 1.0 / 11.0


def test_a_run_with_large_energies_keeps_a_small_energy_residual():
    """Reported, not asserted on the imbalance (one ulp of 1e10 J, or 0, depending on rounding): 1e10 J of Joule heat
    and the residual at rounding."""
    data = bar(4, sigma="10 S/m")
    data["physics"]["joule"]["prescribed_electric_potential"]["z0"] = "2e5 V"
    data["materials"]["rod"]["volumetric_heat_capacity"] = "1e9 J/(m^3 K)"
    t = run(Document.from_dict(data), verbose=False).totals()
    print(f"report: Joule energy {t['joule_energy']:.4g} J, |imbalance| {abs(t['energy_imbalance']):.3g} J, "
          f"relative {t['relative_energy_residual']:.3g}")
    assert t["relative_energy_residual"] <= 1e-9



@pytest.mark.parametrize("change, code, path, words", [
    (lambda d: d["materials"]["rod"].pop("volumetric_heat_capacity"), "E-PROPERTY-MISSING",
     "materials.rod.volumetric_heat_capacity", "Volumetric heat capacity is missing for rod; joule.transient3d needs it."),
    (lambda d: d["physics"]["joule"].update(initial_temperature="500 K"), "E-OUTSIDE-VALID",
     "physics.joule.initial_temperature", None),
])
def test_a_transient_refusal_names_its_path_once(change, code, path, words):
    data = bar(2)
    change(data)
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    assert (err.value.code, err.value.path) == (code, path)
    assert str(err.value).count(path) == 1
    assert not _named(err.value).startswith(path)
    if words is not None:
        assert _named(err.value) == words
