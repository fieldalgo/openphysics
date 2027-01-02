# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.transient3d``: transient heat on a ``3d`` geometry component (engine slice E-T).

Checks (fixed before measuring; docs/packages/simcase/thermal_transient3d.md):

- TH1-engine: E1 (three slab layers, the meshine.extrude route) and card 1 (the Studio card document
  "Via in a layer stack", the meshloom route) through ``simcase.run`` against
  ``build_thermal3d_mesh`` + ``galerkin.transient_heat3d.solve_transient_heat_3d`` called directly:
  SHA-256 of the nodes, tetrahedra, temperature (steps x nodes) and stored heat identical, and
  identical again through ``solve_transient_thermal3d`` on the ``mesh3d_from_arrays`` read-back.
- TH2: card 1 with every face insulated, Q_r = 4 K/s x C_r on 0.25-1 s, times 0, 0.25, 0.75, 1, 1.5,
  2 s, against the exact uniform rise: max |T - T_exact| <= 1e-10 K, and each stored-heat increment
  within 1e-9 relative of sum_r C_r V_r dT_exact.
- TH4: card 1 at 40 um, the source always on, geometric steps to 10 s, against the
  ``thermal.steady3d`` route on the same document: max |T(10 s) - T_steady| <= 1e-6 K. The threshold
  is reasoned, not measured.
- TH5: the energy ledger of every interval on card 1 (fixed z0, a flux on x0, convection on z1, a
  windowed source) and on the TH3 bar at h = 0.025 m: |dH - dt sum(generated + reaction - outward)| <=
  1e-9 dt (|generated| + |reaction| + |outward prescribed| + |outward convective|), with the interval
  totals (an interval where all four are zero has a zero defect); the summary's per-boundary rates add up to its outward total within the same bound.
- TH8-engine: refusals in words with code and path: an initial temperature that differs from a fixed
  temperature, a source window end that is not a study time, a material without
  volumetric_heat_capacity, a time list that does not increase, more than 200 times, and more than 2e7
  temperature values (times x nodes), refused before solving.

TH3 (the heater-pulse bar against its Fourier series) is main-only:
tests/simcase/test_thermal_transient3d_main.py.
"""

import copy
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, mesh3d_from_arrays,  # noqa: E402
                     mesh3d_to_arrays, run, solve_transient_thermal3d)

CARD = Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json"
#: J/(m^3 K) added to the card's materials (the card itself is a steady document)
CARD_CAPACITY = {"Si": "1.66e6 J/(m^3 K)", "Si (top)": "1.66e6 J/(m^3 K)", "SiO2": "1.75e6 J/(m^3 K)",
                 "Cu": "3.45e6 J/(m^3 K)"}
E1_K = {"lower": 1.0, "core": 0.01, "upper": 1.0}
E1_C = {"lower": 2.0e6, "core": 1.0e6, "upper": 3.0e6}


def _times(values):
    return {"type": "transient", "time": {"unit": "s", "values": list(values)}}


def e1(h_mm=0.8, physics=None, times=(0, 0.5, 1, 2, 4)):
    features = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "lower"},
        {"name": "b", "thickness": 0.5, "material": "core"},
        {"name": "c", "thickness": 1, "material": "upper"}]}]
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
            "background": {"material": None}, "features": features}
    return {"openphysics": "0.3", "name": "E1",
            "geometry": {"version": 1, "components": {"pkg": comp}},
            "materials": {m: {"thermal_conductivity": f"{E1_K[m]} W/(m K)",
                              "volumetric_heat_capacity": f"{E1_C[m]} J/(m^3 K)"} for m in E1_K},
            "physics": {"heat": physics or {"type": "thermal.transient3d", "initial_temperature": "300 K",
                                            "prescribed_temperature": {"z0": "300 K"},
                                            "heat_source_density": {"core": "2e5 W/m^3"},
                                            "heat_source_window": ["0.5 s", "2 s"]}},
            "study": _times(times),
            "mesh": {"element_size": f"{h_mm} mm"}}


def card(physics=None, times=(0, 1e-4, 2e-4, 5e-4, 1e-3)):
    data = json.loads(CARD.read_text(encoding="utf-8"))
    data["mesh"].pop("controls", None)  # card 1 without its via mesh control: its geometry at this file's sizes
    for m, c in CARD_CAPACITY.items():
        data["materials"][m]["volumetric_heat_capacity"] = c
    data["physics"] = {"heat": physics or {"type": "thermal.transient3d", "initial_temperature": "300 K",
                                           "prescribed_temperature": {"z0": "300 K"},
                                           "heat_source_density": {"Si (top)": "1e12 W/m^3"}}}
    data["study"] = _times(times)
    return data


def _sha(nodes, tets, temperature, stored):
    h = hashlib.sha256()
    for a in (np.asarray(nodes, dtype=float), np.asarray(tets, dtype=np.int64),
              np.asarray(temperature, dtype=float), np.asarray(stored, dtype=float)):
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()


def _refused(data):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(data)
    return err.value


# ----------------------------------------------------------------------------- TH1-engine

def _direct(data, kappa, capacity, source, window):
    """build_thermal3d_mesh, then solve_transient_heat_3d with inputs written out by hand."""
    from galerkin.transient_heat3d import solve_transient_heat_3d
    built = build_thermal3d_mesh(copy.deepcopy(data))
    mesh = getattr(built, "mesh", built)
    fixed = {int(n): 300.0 for n in np.unique(mesh.tagged_faces["z0"])}
    density = {r: source.get(r, 0.0) for r in mesh.region_names}
    if window is not None:
        zero = {r: 0.0 for r in density}
        on = density

        def density(t):
            return on if window[0] < t < window[1] else zero
    times = np.array(data["study"]["time"]["values"], dtype=float)
    solution = solve_transient_heat_3d(
        mesh, thermal_conductivity={r: kappa[r] for r in mesh.region_names},
        volumetric_heat_capacity={r: capacity[r] for r in mesh.region_names}, time=times,
        initial_temperature=np.full(mesh.num_nodes, 300.0), prescribed_temperature=dict(sorted(fixed.items())),
        heat_source_density=density)
    return built, mesh, solution


CASES = {
    "E1-extrude": (lambda: e1(), lambda: (E1_K, E1_C, {"core": 2e5}, (0.5, 2.0))),
    "card1-meshloom": (lambda: card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                                             "prescribed_temperature": {"z0": "300 K"},
                                             "heat_source_density": {"Si (top)": "1e12 W/m^3"},
                                             "heat_source_window": ["0.0001 s", "0.0005 s"]}),
                       lambda: ({"Si": 130.0, "SiO2": 1.4, "Si (top)": 130.0, "via": 400.0},
                                {"Si": 1.66e6, "SiO2": 1.75e6, "Si (top)": 1.66e6, "via": 3.45e6},
                                {"Si (top)": 1e12}, (1e-4, 5e-4))),
}


@pytest.mark.parametrize("case", list(CASES))
def test_th1_the_kind_equals_the_engines_called_directly_bit_for_bit(case, tmp_path):
    make, inputs = CASES[case]
    data = make()
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    assert result.route == ("extrude" if case.startswith("E1") else "meshloom")
    built, mesh, solution = _direct(data, *inputs())
    got = _sha(result.mesh.nodes, result.mesh.tets, result.temperature, result.stored_heat)
    assert got == _sha(mesh.nodes, mesh.tets, solution.temperature, solution.stored_heat)
    # the mesh3d_from_arrays read-back, through numpy.savez and numpy.load
    np.savez(tmp_path / "mesh.npz", **mesh3d_to_arrays(built, data))
    with np.load(tmp_path / "mesh.npz", allow_pickle=False) as f:
        back = mesh3d_from_arrays({k: f[k] for k in f.files}, copy.deepcopy(data))
    again = solve_transient_thermal3d(Document.from_dict(copy.deepcopy(data)), back, verbose=False)
    assert _sha(again.mesh.nodes, again.mesh.tets, again.temperature, again.stored_heat) == got
    assert again.summary()["maximum_temperature"] == result.summary()["maximum_temperature"]


# ----------------------------------------------------------------------------- TH2

def test_th2_an_insulated_card_rises_uniformly_and_exactly():
    capacity = {"Si": 1.66e6, "SiO2": 1.75e6, "Si (top)": 1.66e6, "via": 3.45e6}
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "heat_source_density": {r: f"{4 * c!r} W/m^3" for r, c in capacity.items()},
               "heat_source_window": ["0.25 s", "1 s"]}
    times = [0, 0.25, 0.75, 1, 1.5, 2]
    result = run(Document.from_dict(card(physics=physics, times=times)), verbose=False)
    assert result.route == "meshloom" and result.summary()["insulated"] == ["x0", "x1", "y0", "y1", "z0", "z1"]
    t = np.asarray(times, dtype=float)
    exact = 300.0 + 4.0 * np.clip(t - 0.25, 0.0, 0.75)
    error = float(np.max(np.abs(result.temperature - exact[:, None])))
    assert error <= 1e-10, f"max |T - T_exact| = {error:.3e} K"
    mesh = result.mesh
    p = mesh.nodes[mesh.tets]
    vol = np.abs(np.einsum("ti,ti->t", p[:, 1] - p[:, 0], np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 0]))) / 6
    heat_capacity = sum(capacity[r] * vol[mesh.regions == i].sum() for i, r in enumerate(mesh.region_names))
    expected = heat_capacity * np.diff(exact)
    got = np.diff(result.stored_heat)
    for i, (a, b) in enumerate(zip(got, expected)):
        assert abs(a - b) <= 1e-9 * max(abs(b), heat_capacity * 4.0 * (t[i + 1] - t[i])), (i, a, b)


# ----------------------------------------------------------------------------- TH4

def test_th4_the_long_time_state_is_the_steady_route_s():
    times = [0.0] + np.geomspace(1e-6, 10.0, 199).tolist()
    times[-1] = 10.0
    data = card(times=times)
    assert data["mesh"]["element_size"] == "40 um"
    transient = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    steady_doc = copy.deepcopy(data)
    del steady_doc["study"]
    steady_doc["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                                      "heat_source_density": {"Si (top)": "1e12 W/m^3"}}}
    steady = run(Document.from_dict(steady_doc), verbose=False)
    assert transient.time[-1] == 10.0
    assert np.array_equal(transient.mesh.nodes, steady.mesh.nodes)
    error = float(np.max(np.abs(transient.temperature[-1] - steady.temperature)))
    print(f"TH4: max |T(10 s) - T_steady| = {error:.3e} K; T_steady max {steady.temperature.max():.6f} K")
    assert error <= 1e-6, f"max |T(10 s) - T_steady| = {error:.3e} K"


# ----------------------------------------------------------------------------- TH5

def _bar(h=0.025):
    return {"openphysics": "0.3", "name": "Heater pulse in a bar",
            "materials": {"bar": {"thermal_conductivity": "2 W/(m K)", "volumetric_heat_capacity": "1000 J/(m^3 K)"}},
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 0.05, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.2},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": 0.2, "material": "bar"}]}]}}},
            "physics": {"heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                                 "prescribed_temperature": {"z0": "300 K", "z1": "300 K"},
                                 "heat_source_density": "1000 W/m^3", "heat_source_window": ["1 s", "3 s"]}},
            "study": _times([i / 16 for i in range(113)]),
            "mesh": {"element_size": f"{h} m"}}


LEDGER = {
    "card1": lambda: card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                                   "prescribed_temperature": {"z0": "300 K"},
                                   "inward_heat_flux": {"x0": "1e5 W/m^2"},
                                   "convection": {"z1": {"heat_transfer_coefficient": "1e4 W/(m^2 K)",
                                                         "ambient_temperature": "290 K"}},
                                   "heat_source_density": {"Si (top)": "1e12 W/m^3"},
                                   "heat_source_window": ["0.0001 s", "0.0005 s"]},
                          times=(0, 5e-5, 1e-4, 2e-4, 5e-4, 1e-3, 2e-3)),
    "TH3-bar": _bar,
}


@pytest.mark.parametrize("case", list(LEDGER))
def test_th5_every_interval_closes_its_energy_ledger(case):
    result = run(Document.from_dict(LEDGER[case]()), verbose=False)
    s = result.solution
    dt = np.diff(s.time)
    dh = np.diff(s.stored_heat)
    g, r = s.generated_heat_rate.sum(axis=1), s.reaction_heat_rate.sum(axis=1)
    pr, cv = s.outward_prescribed_heat_rate.sum(axis=1), s.outward_convective_heat_rate.sum(axis=1)
    scale = dt * (np.abs(g) + np.abs(r) + np.abs(pr) + np.abs(cv))
    defect = np.abs(dh - dt * (g + r - pr - cv))
    assert np.all(defect[scale == 0] == 0), defect[scale == 0]           # nothing flows before a window opens
    worst = float(np.max(defect[scale > 0] / scale[scale > 0]))
    assert worst <= 1e-9, f"{case}: worst interval relative ledger defect {worst:.3e}"
    summary = result.summary()
    total = np.asarray(summary["outward_heat_rate"]["values"])
    by = sum(np.asarray(v["values"]) for v in summary["outward_heat_rate_by_boundary"].values())
    assert np.all(np.abs(by - total) <= 1e-9 * scale / dt + 1e-300), (by, total)
    assert max(summary["relative_conservation_residual"]["values"]) <= 1e-9
    if case == "card1":
        assert sorted(summary["outward_heat_rate_by_boundary"]) == ["x0", "z0", "z1"]
        area = 200e-6 * 610e-6
        assert summary["outward_heat_rate_by_boundary"]["x0"]["values"][0] == pytest.approx(-1e5 * area, rel=1e-12)


# ----------------------------------------------------------------------------- TH8-engine

def test_th8_an_initial_temperature_that_differs_from_a_fixed_one_is_refused():
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}
    err = _refused(e1(physics=physics))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.heat.prescribed_temperature.z1")
    assert ("Initial temperature 300 K differs from Fixed temperature 301 K on z1; at t = 0 they must agree."
            in str(err))


def test_th8_a_source_window_end_that_is_not_a_study_time_is_refused():
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K", "heat_source_density": "1 W/m^3",
               "heat_source_window": ["0.3 s", "1 s"]}
    err = _refused(e1(physics=physics))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.heat.heat_source_window[0]")
    assert "Source window end 0.3 s is not a study time; add it to study.time." in str(err)


def test_th8_a_material_without_volumetric_heat_capacity_is_refused():
    data = e1()
    del data["materials"]["core"]["volumetric_heat_capacity"]
    err = _refused(data)
    assert (err.code, err.path) == ("E-PROPERTY-MISSING", "materials.core.volumetric_heat_capacity")
    assert "Volumetric heat capacity is missing for core; thermal.transient3d needs it." in str(err)


def test_th8_a_time_list_that_does_not_increase_is_refused():
    err = _refused(e1(times=(0, 1, 1, 2)))
    assert err.path == "study.time.values[2]"
    assert "study.time step[2]: expected increasing times" in str(err)


def test_th8_more_than_200_times_are_refused():
    err = _refused(e1(times=[i * 0.01 for i in range(201)]))
    assert (err.code, err.path) == ("E-CONTRACT", "study.time")
    assert "study.time: 201 times; thermal.transient3d takes at most 200" in str(err)


def test_th8_more_than_2e7_temperature_values_are_refused_before_solving(monkeypatch):
    import galerkin.transient_heat3d as engine

    def never(*args, **kwargs):
        raise AssertionError("the solver ran")
    monkeypatch.setattr(engine, "solve_transient_heat_3d", never)
    data = _bar(0.0021)                    # 105,633 nodes, under the default element count limit
    data["study"] = _times([i / 16 for i in range(200)])
    doc = Document.from_dict(data)
    with pytest.raises(DocumentError) as err:
        run(doc, verbose=False)
    n = build_thermal3d_mesh(copy.deepcopy(data)).num_nodes
    assert 200 * n > 2e7
    assert (err.value.code, err.value.path) == ("E-MESH-ESTIMATE", "study.time")
    assert n == 105_633
    assert str(err.value) == ("200 times × 105,633 nodes = 21,126,600 temperature values; the limit is 20,000,000. "
                              "Use fewer study times or a larger mesh.element_size.")


# ----------------------------------------------------------------------------- reading, saving, listing

def test_natural_conditions_on_a_fixed_or_an_interior_face_are_refused():
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "prescribed_temperature": {"z0": "300 K"}, "convection": {
                   "z0": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}}
    err = _refused(e1(physics=physics))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.heat.convection.z0")
    physics = {"type": "thermal.transient3d", "initial_temperature": "300 K",
               "inward_heat_flux": {"via.z0": "1 W/m^2"}}
    err = _refused(card(physics=physics))
    assert (err.code, err.path) == ("E-CONTRACT", "physics.heat.inward_heat_flux.via.z0")
    assert "Heat flux needs an outer face; via.z0 is inside" in str(err)


@pytest.mark.parametrize("physics, path, code", [
    ({"type": "thermal.transient3d", "prescribed_temperature": {"z0": "300 K"}},
     "physics.heat.initial_temperature", "E-KEY-MISSING"),
    ({"type": "thermal.transient3d", "initial_temperature": "300 K", "prescribed_temperature": {"lid": "300 K"}},
     "physics.heat.prescribed_temperature.lid", "E-SELECTION-UNKNOWN"),
    ({"type": "thermal.transient3d", "initial_temperature": "300 K", "thermal_conductivity": "1 W/(m K)"},
     "physics.heat.thermal_conductivity", "E-CONTRACT"),
])
def test_refusals_name_the_path(physics, path, code):
    err = _refused(e1(physics=physics))
    assert (err.code, err.path) == (code, path), str(err)


def test_insulated_boundaries_are_reported():
    doc = Document.from_dict(e1())
    infos = sorted(d.path for d in doc.diagnostics if d.code == "I-DEFAULT-BOUNDARY")
    assert infos == [f"physics.heat.prescribed_temperature.{t}" for t in ("bottom", "left", "right", "top", "z1")]


def test_the_result_saves_its_keys_and_arrays(tmp_path):
    result = run(Document.from_dict(e1()), verbose=False)
    out = result.save(tmp_path / "out")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert (summary["result_format"], summary["field_layout"]) == (
        "thermal.transient3d-result-v2", "thermal3d-transient-p1-node-tet-regions-v1")
    assert summary["time"] == {"unit": "s", "values": [0.0, 0.5, 1.0, 2.0, 4.0]}
    for key in ("minimum_temperature", "maximum_temperature", "stored_heat"):
        assert len(summary[key]["values"]) == 5
    for key in ("generated_heat_rate", "heat_storage_rate", "outward_heat_rate", "heat_rate_imbalance",
                "relative_conservation_residual", "outward_reaction_heat_rate"):
        assert len(summary[key]["values"]) == 4, key
    assert summary["generated_heat_rate"]["values"][0] == 0.0      # the window opens at 0.5 s
    assert max(summary["relative_conservation_residual"]["values"]) <= 1e-9
    gross = summary["largest_gross_heat_rate"]
    assert gross["unit"] == "W" and gross["value"] > 0
    top = summary["maximum_temperature_location"][-1]
    assert set(top) == {"node", "position", "regions"} and top["position"]["unit"] == "m"
    assert summary["insulated"] == ["bottom", "left", "right", "top", "z1"]
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        assert f["temperature"].shape == (5, result.mesh.num_nodes)
        assert f["heat_storage_rate"].shape == (4, result.mesh.num_nodes)
        assert str(f["result_format"]) == "thermal.transient3d-result-v2"
    assert (out / "model.json").exists() and (out / "log.txt").exists()


def test_the_kind_is_listed_by_the_built_in_provider():
    from simcase import providers
    manifest = providers.builtin_provider().manifest()["kinds"]["thermal.transient3d"]
    assert manifest["types"] == ["thermal.transient3d"] and manifest["field"] == "heat"


def test_export_refuses_the_transient_3d_layout_by_name(tmp_path):
    from simcase.export import export_fields
    out = run(Document.from_dict(e1()), verbose=False).save(tmp_path / "out")
    with pytest.raises(ValueError, match="thermal3d-transient-p1-node-tet-regions-v1"):
        export_fields(out / "fields.npz", tmp_path / "x.vtu")


def _step_sizes_info(times):
    data = e1(times=times)
    data["physics"]["heat"].pop("heat_source_window")
    return [(d.path, d.message) for d in Document.from_dict(data).diagnostics if d.code == "I-STEP-SIZES"]


THREE_SIZES = np.concatenate([[0.0], np.cumsum(np.tile([0.02, 0.035, 0.05], 33))]).tolist()


def test_step_sizes_are_counted_as_galerkin_factors_them():
    """The reader quotes galerkin's factorization plan for the times: sizes that differ only by
    rounding count as one, so linspace(0, 1, 11) (four float64 differences, one factorization) is
    not reported, and a cycle of three sizes is three, not its fourteen float64 differences."""
    from galerkin.transient_heat3d import transient_heat_3d_factorization_plan
    assert len(set(np.diff(np.linspace(0, 1, 11)).tolist())) == 4
    assert len(set(np.diff(THREE_SIZES).tolist())) == 14
    assert _step_sizes_info(np.linspace(0, 1, 11).tolist()) == []
    assert _step_sizes_info([i / 16 for i in range(65)]) == []
    cases = {"three sizes": (THREE_SIZES, (3, 3, 3)), "two sizes": ([0, 1 / 16, 2 / 16, 4 / 16], (2, 2, 2)),
             "geometric": ([0.0] + np.geomspace(1e-3, 4.0, 49).tolist(), (49, 49, 4))}
    for name, (times, counts) in cases.items():
        plan = transient_heat_3d_factorization_plan(time=times)
        assert (plan.step_size_groups, plan.factorizations, plan.held_at_most) == counts, name
        assert _step_sizes_info(times) == [
            ("study.time", f"{counts[0]} distinct step sizes (sizes that differ only by rounding count as one); "
                           f"the solve builds up to {counts[1]} factorizations and keeps at most {counts[2]} at a time")], name


def test_the_run_factors_as_many_times_as_the_reader_says(monkeypatch):
    import galerkin._thermal3d as thermal
    made, inner = [0], thermal.splu

    def splu(matrix, *args, **kwargs):
        made[0] += 1
        return inner(matrix, *args, **kwargs)

    monkeypatch.setattr(thermal, "splu", splu)
    data = e1(h_mm=2.5, times=THREE_SIZES)
    data["physics"]["heat"].pop("heat_source_window")
    run(Document.from_dict(data), verbose=False)
    assert made[0] == 3


# ----------------------------------------------------------------------------- natural-condition names
# inward_heat_flux and convection take every boundary name thermal.steady3d's selector rules take: a mesh
# tag, a provenance name (domain.z1), a selection, a builder part (via.top) and an extrude side (tz.right).
# Fixed before measuring:
# - NK1: on card 1, domain.z1 and a selection of it give the histories of the same document written with
#   the plain tag z1, bit for bit (temperature and stored heat), for a flux and for convection.
# - NK2: where no plain tag names the faces (via.top on card 2, the builder route; tz.right of a trapezoid
#   extrude in a void background, the meshloom route), the body is otherwise insulated, with no source:
#   - a flux q gives H(t_n) - H(0) = q A t_n within 1e-9 relative, A the summed mesh area of the exterior
#     triangles on that face, found from the geometry (z = 1 m and r <= 0.3 m; x + y/4 = 7.5 mm);
#   - convection (h, T_a) from T_0 gives the lumped backward-Euler history C T_(n+1) = C T_n + dt h A
#     (T_a - T_(n+1)), C = sum C_r V_r over the tetrahedra, at every node within (h L / k)(T_a - T_0), L
#     the domain diagonal and k the conductivity (Biot-number bound; k set large for the check).
# - NK3: a name whose faces another natural-condition name or a fixed temperature already holds is a
#   coded refusal at its path; one name in both maps acts on its faces twice, as with a tag.

NK_CONVECTION = {"heat_transfer_coefficient": "1e4 W/(m^2 K)", "ambient_temperature": "400 K"}
CARD2 = Path(simcase.__file__).parent / "studio" / "static" / "model3d-via-slab-3d.json"


def _nk(kind, key, value, fixed=True):
    p = {"type": "thermal.transient3d", "initial_temperature": "300 K", kind: {key: value}}
    if fixed:
        p["prescribed_temperature"] = {"z0": "300 K"}
    return p


def _history(data):
    r = run(Document.from_dict(data), verbose=False)
    return r, _sha(r.mesh.nodes, r.mesh.tets, r.solution.temperature, r.solution.stored_heat)


@pytest.mark.parametrize("kind, value", [("inward_heat_flux", "1e6 W/m^2"), ("convection", NK_CONVECTION)])
@pytest.mark.parametrize("form", ["domain.z1", "selection"])
def test_nk1_a_provenance_name_or_a_selection_runs_as_its_plain_tag(kind, value, form):
    _plain, want = _history(card(physics=_nk(kind, "z1", value)))
    data = card(physics=_nk(kind, "domain.z1" if form == "domain.z1" else "hot", value))
    if form == "selection":
        data["geometry"]["components"]["stack3d"]["selections"] = {"hot": {"boundary": "domain.z1"}}
    result, got = _history(data)
    assert got == want
    name = next(iter(result.doc.si["physics"]["heat"][kind]))
    assert np.array_equal(result.outward_heat_rate_by_boundary()[name],
                          _plain.outward_heat_rate_by_boundary()["z1"])


def _exterior(mesh):
    faces = np.sort(np.asarray(mesh.tets)[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    uniq, count = np.unique(faces, axis=0, return_counts=True)
    return uniq[count == 1]


def _area(nodes, faces):
    p = nodes[faces]
    return float(0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum())


def _volume_capacity(mesh, capacity):
    p = np.asarray(mesh.nodes)[np.asarray(mesh.tets)]
    vol = np.abs(np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])) / 6
    return float(sum(capacity[mesh.region_names[r]] * v for r, v in zip(np.asarray(mesh.regions), vol)))


def _card2(physics, k):
    data = json.loads(CARD2.read_text(encoding="utf-8"))
    data["materials"] = {"slab": {"thermal_conductivity": f"{k} W/(m K)", "volumetric_heat_capacity": "2e6 J/(m^3 K)"},
                         "copper": {"thermal_conductivity": f"{k} W/(m K)",
                                    "volumetric_heat_capacity": "3.45e6 J/(m^3 K)"}}
    data["physics"] = {"heat": physics}
    data["study"] = _times((0, 1e5, 3e5, 1e6))
    return data, {"background": 2e6, "via": 3.45e6}, 3.0


def _trapezoid(physics, k):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
            "background": {"material": None},
            "features": [{"name": "tz", "type": "extrude", "profile": {"type": "trapezoid", "cx": 5, "y": 2, "w": 4,
                                                                       "w_top": 2, "h": 4},
                          "zmin": 0, "zmax": 2.5, "material": "Cu"}]}
    data = {"openphysics": "0.3", "name": "Trapezoid", "geometry": {"version": 1, "components": {"pkg": comp}},
            "materials": {"Cu": {"thermal_conductivity": f"{k} W/(m K)", "volumetric_heat_capacity": "3.45e6 J/(m^3 K)"}},
            "physics": {"heat": physics}, "study": _times((0, 1, 3, 10)), "mesh": {"element_size": "1 mm"}}
    return data, {"tz": 3.45e6}, float(np.sqrt(10 ** 2 + 10 ** 2 + 2.5 ** 2)) * 1e-3


NK2 = {"via.top": (_card2, lambda n: (np.abs(n[:, 2] - 1) < 1e-12) & (np.hypot(n[:, 0], n[:, 1]) <= 0.3 + 1e-12)),
       "tz.right": (_trapezoid, lambda n: np.abs(n[:, 0] + n[:, 1] / 4 - 7.5e-3) < 1e-15)}


def _faces_on(mesh, on):
    nodes = np.asarray(mesh.nodes)
    faces = _exterior(mesh)
    return faces[np.all(on(nodes[faces].reshape(-1, 3)).reshape(-1, 3), axis=1)]


@pytest.mark.parametrize("key", list(NK2))
def test_nk2_a_flux_on_a_named_face_without_a_tag_adds_q_a_t(key):
    make, on = NK2[key]
    q = 1e3
    data, _cap, _L = make(_nk("inward_heat_flux", key, f"{q} W/m^2", fixed=False), 1)
    result = run(Document.from_dict(data), verbose=False)
    faces = _faces_on(result.mesh, on)
    area = _area(np.asarray(result.mesh.nodes), faces)
    assert len(faces) and area > 0
    t = np.asarray(result.solution.time)
    gained = np.asarray(result.solution.stored_heat) - result.solution.stored_heat[0]
    print(f"NK2 flux {key}: {len(faces)} triangles, A = {area:.12g} m^2, "
          f"max relative |dH - q A t| = {np.max(np.abs(gained[1:] - q * area * t[1:]) / (q * area * t[1:])):.3e}")
    assert np.all(np.abs(gained[1:] - q * area * t[1:]) <= 1e-9 * q * area * t[1:])


@pytest.mark.parametrize("key", list(NK2))
def test_nk2_convection_on_a_named_face_without_a_tag_follows_the_lumped_history(key):
    make, on = NK2[key]
    h, ambient, start, k = (1.0, 400.0, 300.0, 1e4) if key == "via.top" else (1e3, 400.0, 300.0, 1e4)
    value = {"heat_transfer_coefficient": f"{h} W/(m^2 K)", "ambient_temperature": f"{ambient} K"}
    data, capacity, L = make(_nk("convection", key, value, fixed=False), k)
    result = run(Document.from_dict(data), verbose=False)
    mesh = result.mesh
    area = _area(np.asarray(mesh.nodes), _faces_on(mesh, on))
    C = _volume_capacity(mesh, capacity)
    t = np.asarray(result.solution.time)
    lumped = [start]
    for dt in np.diff(t):
        lumped.append((C * lumped[-1] + dt * h * area * ambient) / (C + dt * h * area))
    T = np.asarray(result.solution.temperature)
    bound = h * L / k * (ambient - start)
    err = np.max(np.abs(T - np.asarray(lumped)[:, None]))
    print(f"NK2 convection {key}: A = {area:.12g} m^2, C = {C:.12g} J/K, T_lumped(end) = {lumped[-1]:.9g} K, "
          f"max |T - T_lumped| = {err:.3e} K, bound {bound:.3e} K")
    assert lumped[-1] - start > 10 * bound
    assert err <= bound


def _run_refused(data):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    return err.value


FLUX = "1e6 W/m^2"


@pytest.mark.parametrize("physics, selections, code, path, words", [
    ({"prescribed_temperature": {"z1": "300 K"}, "inward_heat_flux": {"domain.z1": FLUX}}, None,
     "E-CONTRACT", "physics.heat.inward_heat_flux.domain.z1",
     "physics.heat.inward_heat_flux.domain.z1: domain.z1 names faces that z1 holds at a fixed temperature; a heat "
     "flux cannot act on a fully prescribed-temperature face"),
    ({"prescribed_temperature": {"domain.z1": "300 K"}, "convection": {"z1": NK_CONVECTION}}, None,
     "E-CONTRACT", "physics.heat.convection.z1",
     "physics.heat.convection.z1: z1 names faces that domain.z1 holds at a fixed temperature; a convection "
     "cannot act on a fully prescribed-temperature face"),
    ({"prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": {"domain.z1": FLUX},
      "convection": {"z1": NK_CONVECTION}}, None, "E-CONTRACT", "physics.heat.convection.z1",
     "domain.z1 and z1 share faces; give each outer face one heat flux or convection key."),
    ({"prescribed_temperature": {"z0": "300 K"}, "inward_heat_flux": {"z1": FLUX, "hot": FLUX}},
     {"hot": {"boundary": "domain.z1"}}, "E-CONTRACT", "physics.heat.inward_heat_flux.hot",
     "z1 and hot share faces; give each outer face one heat flux or convection key."),
])
def test_nk3_a_name_on_faces_another_name_holds_is_refused(physics, selections, code, path, words):
    data = card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K", **physics})
    if selections:
        data["geometry"]["components"]["stack3d"]["selections"] = selections
    err = _run_refused(data)
    assert (err.code, err.path) == (code, path)
    assert str(err) == words


def test_nk3_one_name_in_both_maps_acts_twice_as_a_tag_does():
    both = {"inward_heat_flux": {"KEY": FLUX}, "convection": {"KEY": NK_CONVECTION}}
    plain = card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                          "prescribed_temperature": {"z0": "300 K"},
                          **json.loads(json.dumps(both).replace("KEY", "z1"))})
    alias = card(physics={"type": "thermal.transient3d", "initial_temperature": "300 K",
                          "prescribed_temperature": {"z0": "300 K"},
                          **json.loads(json.dumps(both).replace("KEY", "domain.z1"))})
    assert _history(alias)[1] == _history(plain)[1]


# ----------------------------------------------------------------------------- I-THIN-LAYER on the extrude route

def _steady_of(data):
    data = copy.deepcopy(data)
    data["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"}}}
    data.pop("study")
    return data


def test_a_thin_layer_on_the_extrude_route_is_reported_as_the_steady_route_reports_it():
    """E1 at 0.8 mm: the 0.5 mm core gets about 1 element through it. The run's diagnostics are the
    reader's, then the one I-THIN-LAYER of thermal.steady3d on the same geometry, then the W-HEAT-RESOLUTION of the
    last step (true: at 4 s the core's highest temperature is 300.026 K against 300.140 K at a quarter of the element
    size, 81 % of its rise low; the check reads 46.9 %), then the W-TIME-STEP of its four long steps (14 % of the
    temperature range off against 47 times as many)."""
    data = e1()
    thin = [(d.code, d.path, d.message) for d in run(Document.from_dict(_steady_of(data)), verbose=False).doc.diagnostics
            if d.code == "I-THIN-LAYER"]
    assert [m for _c, _p, m in thin] == [
        "region 'core' is 0.5 mm thick and the mesh has about 1 element(s) through it (fewer than 2); results that "
        "vary across it are under-resolved. A 3d component that holds only a layers feature takes no mesh.controls "
        "entry: set mesh.element_size or the layers feature's element_size to at most half that thickness (0.25 mm) "
        "to add elements through it"]
    read = [(d.code, d.path, d.message) for d in Document.from_dict(data).diagnostics]
    got = [(d.code, d.path, d.message) for d in run(Document.from_dict(data), verbose=False).doc.diagnostics]
    assert got[:-2] == read + thin and got[-1][:2] == ("W-TIME-STEP", "study.time")
    assert got[-2][:2] == ("W-HEAT-RESOLUTION", "physics.heat") and "at the last time only (t = 4 s;" in got[-2][2]


# ----------------------------------------------------------------------------- the relative residual
# The rule and its thresholds, set before measuring: relative_conservation_residual_k = |imbalance_k| / D,
# D = max_k D_k, D_k the sum over nodes of |storage| + |generated| + |reaction| + |prescribed| + |convective|
# (0 when D is 0); the summary reports D as largest_gross_heat_rate (W). A correct solve reads <= 1e-9 on every
# interval of RC1, RC6 and G1-G3 on their study times (RC8: the settling body on five grids); RC4 and
# RC5 read exactly 0 with D = 0; a 1 % storage error (RC2) reads >= 1e-3; an idle convection entry (h = 0) leaves
# the key's bytes unchanged; RC3 recomputes the key and D bit for bit from the saved nodal arrays, also where the
# largest interval is the first or the last; RC7 pins what the docs quote of the run-level scale's blind spot.

T0 = {"type": "thermal.transient3d", "initial_temperature": "300 K"}
GROSS_TIMES = [0.0] + np.geomspace(1e-3, 200, 60).tolist()
H4 = "1e4 W/(m^2 K)"


def _nodal(result):
    from simcase.thermal_transient3d import RATES
    t = {k: np.array(getattr(result.solution, k), dtype=float) for k in RATES}
    return [t["heat_storage_rate"], t["generated_heat_rate"], t["reaction_heat_rate"],
            t["outward_prescribed_heat_rate"], t["outward_convective_heat_rate"]]


def _key(result):
    return np.asarray(result.summary()["relative_conservation_residual"]["values"])


def _insulated_window(extra=None):
    capacity = {"Si": 1.66e6, "SiO2": 1.75e6, "Si (top)": 1.66e6, "via": 3.45e6}
    physics = {**T0, "heat_source_density": {r: f"{4 * c!r} W/m^3" for r, c in capacity.items()},
               "heat_source_window": ["0.25 s", "1 s"], **(extra or {})}
    return run(Document.from_dict(card(physics=physics, times=[0, 0.25, 0.75, 1, 1.5, 2])), verbose=False)


GATES = {
    "RC1 insulated window": lambda: _insulated_window(),
    "G1 settling": lambda: run(Document.from_dict(card(physics={**T0, "convection": {
        "z1": {"heat_transfer_coefficient": H4, "ambient_temperature": "400 K"}}}, times=GROSS_TIMES)), verbose=False),
    "G2 wall": lambda: run(Document.from_dict(card(physics={**T0, "convection": {
        "z0": {"heat_transfer_coefficient": H4, "ambient_temperature": "300 K"},
        "z1": {"heat_transfer_coefficient": H4, "ambient_temperature": "400 K"}}}, times=GROSS_TIMES)), verbose=False),
    "G3 flux card 1": lambda: run(Document.from_dict(card(physics={**T0, "inward_heat_flux": {
        "z1": "1e3 W/m^2", "z0": "-1e3 W/m^2"}}, times=(0, 1e-3, 1e-2, 0.1, 1, 10, 100))), verbose=False),
    "G3 flux extrude": lambda: run(Document.from_dict(e1(physics={**T0, "inward_heat_flux": {
        "z1": "1e3 W/m^2", "z0": "-1e3 W/m^2"}}, times=(0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048,
                                                         4096))), verbose=False),
}


@pytest.mark.parametrize("case", list(GATES))
def test_rc1_g1_g3_a_correct_solve_reads_small_on_every_interval(case):
    result = GATES[case]()
    key = _key(result)
    imbalance = np.abs(result.summary()["heat_rate_imbalance"]["values"])
    print(f"{case}: {len(key)} intervals; largest key {key.max():.3e} at interval {int(key.argmax())}; "
          f"largest |imbalance| {imbalance.max():.3e} W"
          + (f"; series {', '.join(f'{v:.3e}' for v in key)}" if len(key) <= 6 else ""))
    assert key.max() <= 1e-9


def test_rc2_a_broken_interval_still_reads_large_with_or_without_flow():
    from simcase.thermal_transient3d import relative_conservation_residual
    result = _insulated_window()
    nodal = _nodal(result)
    generated = nodal[1].sum(axis=1)
    broken = {}
    for k in (1, 3):                              # interval 1 has the source on; interval 3 (1-1.5 s) has no flow
        no_flow = not any(np.any(rate[k]) for rate in nodal[1:])  # generated, reaction, prescribed, convective
        assert no_flow == (k == 3)
        changed = [a.copy() for a in nodal]
        changed[0][k, 0] += 0.01 * float(np.max(generated))      # 1 % of the run's largest generated rate
        broken[k] = float(relative_conservation_residual(*changed)[k])
    print(f"RC2: the broken interval with flow reads {broken[1]:.3e}; the broken no-flow interval {broken[3]:.3e}")
    assert broken[1] >= 1e-3 and broken[3] >= 1e-3


RC3 = {**{case: (make, None) for case, make in LEDGER.items()},
       "G3 flux card 1": (lambda: card(physics={**T0, "inward_heat_flux": {"z1": "1e3 W/m^2", "z0": "-1e3 W/m^2"}},
                                       times=(0, 1e-3, 1e-2, 0.1, 1, 10, 100)), "first"),
       "source in the last interval": (lambda: card(physics={
           **T0, "heat_source_density": {"Si (top)": "1e12 W/m^3"}, "heat_source_window": ["1.5 s", "2 s"]},
           times=[0, 0.25, 0.75, 1, 1.5, 2]), "last")}


@pytest.mark.parametrize("case", list(RC3))
def test_rc3_the_key_is_the_formula_on_the_saved_nodal_arrays(case, tmp_path):
    make, where = RC3[case]
    result = run(Document.from_dict(make()), verbose=False)
    out = result.save(tmp_path / "out")
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    with np.load(out / "fields.npz", allow_pickle=False) as f:
        terms = [f[k] for k in ("heat_storage_rate", "generated_heat_rate", "reaction_heat_rate",
                                "outward_prescribed_heat_rate", "outward_convective_heat_rate")]
    per = [float(sum(np.abs(t[k]).sum() for t in terms)) for k in range(len(terms[0]))]
    gross, at = max(per), int(np.argmax(per))
    net = float(sum(abs(t[at].sum()) for t in terms))
    want = np.abs(np.asarray(summary["heat_rate_imbalance"]["values"])) / gross
    print(f"RC3 {case}: D = {gross:.12g} W at interval {at} of {len(per)}; gross / net there {gross / net:.3g}; "
          f"identical {np.array_equal(want, summary['relative_conservation_residual']['values'])}")
    if where == "first":
        assert at == 0 and gross / net > 1e6
    elif where == "last":
        assert at == len(per) - 1
    assert np.array_equal(want, np.asarray(summary["relative_conservation_residual"]["values"]))
    assert summary["largest_gross_heat_rate"] == {"value": gross, "unit": "W"}


def test_rc4_a_run_where_nothing_happens_reads_zero():
    summary = run(Document.from_dict(card(physics=dict(T0), times=[0, 0.5, 1])), verbose=False).summary()
    print(f"RC4: series {summary['relative_conservation_residual']['values']}")
    assert "conservation_scale" not in summary
    assert summary["relative_conservation_residual"]["values"] == [0.0, 0.0]
    assert summary["largest_gross_heat_rate"] == {"value": 0.0, "unit": "W"}


def test_rc5_a_steady_exchange_where_no_temperature_changes_reads_zero():
    physics = {**T0, "prescribed_temperature": {"z0": "300 K"},
               "convection": {"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "300 K"}}}
    summary = run(Document.from_dict(card(physics=physics, times=[0, 0.5, 1, 2])), verbose=False).summary()
    print(f"RC5: series {summary['relative_conservation_residual']['values']}; largest |imbalance| "
          f"{max(abs(v) for v in summary['heat_rate_imbalance']['values']):.3e} W")
    assert summary["relative_conservation_residual"]["values"] == [0.0, 0.0, 0.0]
    assert summary["largest_gross_heat_rate"] == {"value": 0.0, "unit": "W"}


RC6_TIMES = [0.0, 1e-3] + np.geomspace(2e-3, 20.0, 40).tolist()
RC6_PHYSICS = {**T0, "heat_source_density": {"Si (top)": "1e12 W/m^3"}, "heat_source_window": ["0 s", "0.001 s"],
               "convection": {"z1": {"heat_transfer_coefficient": "1e4 W/(m^2 K)", "ambient_temperature": "300 K"}}}


def test_rc6_flows_that_fall_to_rounding_read_small():
    """A source on for the first 1 ms, then the body cools through z1 (h = 1e4 W/(m^2 K) to 300 K) until it is
    back within rounding of 300 K by 20 s."""
    key = _key(run(Document.from_dict(card(physics=RC6_PHYSICS, times=RC6_TIMES)), verbose=False))
    print(f"RC6: largest key {key.max():.3e} at interval {int(key.argmax())}; largest while cooling (from interval 1) "
          f"{key[1:].max():.3e}; last 5 " + ", ".join(f"{v:.3e}" for v in key[-5:]))
    assert key.max() <= 1e-9


def test_an_idle_convection_entry_leaves_the_key_unchanged():
    from simcase.thermal_transient3d import relative_conservation_residual
    base = _insulated_window()
    idle = _insulated_window({"convection": {"z1": {"heat_transfer_coefficient": "0 W/(m^2 K)",
                                                    "ambient_temperature": "1000 K"}}})
    assert _key(base).tobytes() == _key(idle).tobytes()
    readings = []
    for result in (base, idle):
        nodal = _nodal(result)
        nodal[0][3, 0] += 0.01 * float(np.max(nodal[1].sum(axis=1)))
        readings.append(float(relative_conservation_residual(*nodal)[3]))
    print(f"idle ambient: the key is byte-identical; the injected error reads {readings[0]:.3e} and {readings[1]:.3e}")
    assert readings[0] == readings[1]


def test_rc7_what_a_run_level_scale_hides():
    """RC7: on RC6's decay, the first interval whose own gross rate D_k is at most 1e-6 of the run's D, with an error
    of 1 % of D_k injected into its storage; the numbers the docs quote, to the digits they quote."""
    from simcase.thermal_transient3d import relative_conservation_residual
    nodal = _nodal(run(Document.from_dict(card(physics=RC6_PHYSICS, times=RC6_TIMES)), verbose=False))
    gross = sum(np.abs(t).sum(axis=1) for t in nodal)
    k = int(np.flatnonzero(gross <= 1e-6 * gross.max())[0])
    nodal[0][k, 0] += 0.01 * float(gross[k])
    reading = float(relative_conservation_residual(*nodal)[k])
    ratio = float(gross[k] / gross.max())
    print(f"RC7: interval {k} (t = {RC6_TIMES[k]:.4g} to {RC6_TIMES[k + 1]:.4g} s), D_k / D = "
          f"{ratio:.3e} ({ratio!r}); a 1 % error of D_k reads {reading:.3e} ({reading!r})")
    # 2.7712e-07 lies 0.8 % above the 2.75e-07 rounding boundary of "2.8e-07", so the value is pinned, not its
    # one-digit text: it varies by 1e-12 relative over the CPU and BLAS settings measured
    assert k == 30 and abs(ratio / 2.7712e-07 - 1) <= 1e-4 and abs(reading / ratio / 0.01 - 1) <= 1e-6


RC8_TIMES = {"60 intervals to 200 s": GROSS_TIMES, "2 intervals to 200 s": [0, 100, 200],
             "2 intervals to 2000 s": [0, 1000, 2000], "2 intervals to 20000 s": [0, 10000, 20000],
             "1 interval to 100000 s": [0, 1e5]}
#: about 15x the worst |imbalance| of RC8 under the default and four forced CPU and BLAS settings while the
#: conduction terms rounded as eps |K| |dT| (3.279e-14 W, default and NPY_DISABLE_CPU_FEATURES; 2.580e-14 W with
#: OPENBLAS_CORETYPE Haswell or Zen)
RC8_IMBALANCE_BOUND = 5e-13
#: below that rounding: since galerkin splits each interval's increment by region (2026-12-06) the worst was
#: 3.955e-16 W on CI's Linux runner and 3.1e-16 W locally, both on the 60-interval grid
RC8_SPLIT_BOUND = 1e-14


def test_rc8_the_settling_body_on_five_grids():
    """RC8: the settling body (G1) on five study-time grids. While the imbalance stayed at the rounding of
    the conduction terms (about 3e-14 W) and D fell with the step, the largest key rose from grid to grid,
    and this test asserted that order. The body is held by convection only, and galerkin now splits each
    interval's increment into its conductance-weighted mean and the rest (2026-12-06): the imbalance is
    1e-19 to 4e-16 W, the keys are that rounding over D (5e-15 to 6e-12 on CI) and no longer order the
    grids (CI: 1.1e-13 at 2000 s, 1.1e-14 at 20000 s). The rule's threshold holds on every grid, and the
    imbalance stays below the conduction rounding of before."""
    largest, worst = [], 0.0
    for label, times in RC8_TIMES.items():
        summary = run(Document.from_dict(card(physics={**T0, "convection": {
            "z1": {"heat_transfer_coefficient": H4, "ambient_temperature": "400 K"}}}, times=times)), verbose=False).summary()
        key = max(summary["relative_conservation_residual"]["values"])
        imbalance = max(abs(v) for v in summary["heat_rate_imbalance"]["values"])
        largest.append(key)
        worst = max(worst, imbalance)
        print(f"RC8 {label}: D = {summary['largest_gross_heat_rate']['value']:.3e} W; largest key {key:.3e}; "
              f"largest |imbalance| {imbalance:.3e} W")
    assert max(largest) <= 1e-9
    assert worst <= RC8_IMBALANCE_BOUND
    assert worst <= RC8_SPLIT_BOUND


def test_a_gross_heat_rate_that_is_not_finite_is_refused():
    """Direct calls only: no document reaches rates near the limits of a double."""
    from simcase.thermal_transient3d import largest_gross_heat_rate, relative_conservation_residual
    big = np.full((1, 4), 1e308)
    for fn in (largest_gross_heat_rate, relative_conservation_residual):
        with pytest.raises(ValueError) as err:
            fn(big, big, big, big, big)
        assert str(err.value) == "the gross heat rate is not finite (inputs near the limits of a double)"
