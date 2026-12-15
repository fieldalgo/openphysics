# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``thermal.transient3d`` with ``radiation`` (surface radiation to the surroundings).

Checks fixed before measuring (docs/packages/simcase/thermal_transient3d.md#radiation):

- S1: the kind against ``build_thermal3d_mesh`` + ``galerkin.transient_heat3d.solve_transient_heat_3d``
  called directly with the inputs written out by hand, on the meshine.extrude route (the E1 stack) and
  the meshloom route (the Studio card "Via in a layer stack"): temperature history, outward radiative
  rate and Newton residual records bit for bit.
- S3: a 1 cm cube (k = 1e6 W/(m K), rho c = 1e6 J/(m^3 K)) radiating from its six faces (emissivity
  0.8, ambient 300 K) from 1000 K to about 500 K, against the implicit closed form t(T) with A/V =
  6/side, at 25, 50, 100 and 199 steps (a document holds at most 200 times): error of the mean
  temperature at the end <= 2e-3 of the drop at 199 steps, observed order >= 0.9 for each pair, and
  the Richardson-extrapolated error <= 2e-4 of the drop.
- S4: the E1 stack (fixed z0, radiation and convection on z1, the core source always on) after 1e7 s
  in 40 geometric steps against the ``thermal.steady3d`` document with the same mesh and boundaries:
  max nodal |T - T_steady| / max |T_steady| <= 1e-8.
- S5: the written summary's ``relative_conservation_residual`` (radiative rate included) <= 1e-10 on
  every interval.
- S8: refusals with a code and a path: radiation on a fixed-temperature name, an unknown name, an
  emissivity outside [0, 1], an ambient temperature at or below 0 K, an ambient temperature given as
  text that is not a quantity, and natural_convection (not taken by this kind).

S6 (scikit-fem on the simcase mesh) is test_crosscheck_skfem_thermal_transient3d_radiation.py; S2
(documents without the key unchanged byte for byte) and S7 (joint mesh and time refinement, reported
only) were run once against the base commit and are recorded in the doc page.
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA
from scipy.optimize import brentq

import simcase
from simcase import Document, DocumentError, build_thermal3d_mesh, run

E1_K = {"lower": 1.0, "core": 0.01, "upper": 1.0}
E1_C = {"lower": 2.0e6, "core": 1.0e6, "upper": 3.0e6}
RADIATION = {"emissivity": 0.8, "ambient_temperature": "250 K"}
CONVECTION = {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}


def _times(values):
    return {"type": "transient", "time": {"unit": "s", "values": [float(t) for t in values]}}


def e1(physics, times=(0, 0.5, 1, 2, 4), h_mm=0.8):
    features = [{"name": "stack", "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "lower"},
        {"name": "b", "thickness": 0.5, "material": "core"},
        {"name": "c", "thickness": 1, "material": "upper"}]}]
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
            "background": {"material": None}, "features": features}
    return {"openphysics": "0.3", "name": "E1 radiating",
            "geometry": {"version": 1, "components": {"pkg": comp}},
            "materials": {m: {"thermal_conductivity": f"{E1_K[m]} W/(m K)",
                              "volumetric_heat_capacity": f"{E1_C[m]} J/(m^3 K)"} for m in E1_K},
            "physics": {"heat": {"type": "thermal.transient3d", **physics}},
            "study": _times(times), "mesh": {"element_size": f"{h_mm} mm"}}


E1_PHYSICS = {"initial_temperature": "300 K", "prescribed_temperature": {"z0": "300 K"},
              "heat_source_density": {"core": "2e6 W/m^3"},
              "convection": {"z1": CONVECTION},
              "radiation": {"z1": RADIATION, "left": {"emissivity": 0.4, "ambient_temperature": "320 K"}}}


def _solve(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def _refusal(data, at_run=False):
    with pytest.raises(DocumentError) as err:
        if at_run:
            _solve(data)
        else:
            Document.from_dict(copy.deepcopy(data)).validate()
    return err.value.code, err.value.path, str(err.value)


# ----------------------------------------------------------------------------- S1

def _direct(data, kappa, capacity, fixed_tag, source, convection, radiation):
    from galerkin.transient_heat3d import solve_transient_heat_3d
    built = build_thermal3d_mesh(copy.deepcopy(data))
    mesh = getattr(built, "mesh", built)
    fixed = {int(n): 300.0 for n in np.unique(mesh.tagged_faces[fixed_tag])}
    times = np.array(data["study"]["time"]["values"], dtype=float)
    return mesh, solve_transient_heat_3d(
        mesh, thermal_conductivity={r: kappa[r] for r in mesh.region_names},
        volumetric_heat_capacity={r: capacity[r] for r in mesh.region_names}, time=times,
        initial_temperature=np.full(mesh.num_nodes, 300.0), prescribed_temperature=dict(sorted(fixed.items())),
        heat_source_density={r: source.get(r, 0.0) for r in mesh.region_names}, convection=convection,
        radiation=radiation)


def _card():
    data = json.loads((Path(simcase.__file__).parent / "studio" / "static" / "model3d-layer-stack-3d.json")
                      .read_text(encoding="utf-8"))
    for m, c in {"Si": 1.66e6, "Si (top)": 1.66e6, "SiO2": 1.75e6, "Cu": 3.45e6}.items():
        data["materials"][m]["volumetric_heat_capacity"] = f"{c} J/(m^3 K)"
    data["physics"] = {"heat": {"type": "thermal.transient3d", "initial_temperature": "300 K",
                                "prescribed_temperature": {"z0": "300 K"},
                                "heat_source_density": {"Si (top)": "1e12 W/m^3"},
                                "radiation": {"z1": {"emissivity": 0.9, "ambient_temperature": "290 K"},
                                              "x1": {"emissivity": 0.5, "ambient_temperature": "310 K"}}}}
    data["study"] = _times((0, 1e-4, 2e-4, 5e-4, 1e-3))
    return data


CARD_K = {"Si": 130.0, "SiO2": 1.4, "Si (top)": 130.0, "via": 400.0}
CARD_C = {"Si": 1.66e6, "SiO2": 1.75e6, "Si (top)": 1.66e6, "via": 3.45e6}


@pytest.mark.parametrize("case", ["E1-extrude", "card1-meshloom"])
def test_s1_the_kind_equals_the_engine_called_directly_bit_for_bit(case):
    if case == "E1-extrude":
        data = e1(E1_PHYSICS)
        inputs = (E1_K, E1_C, "z0", {"core": 2e6}, {"z1": (20.0, 300.0)},
                  {"z1": (0.8, 250.0), "left": (0.4, 320.0)})
    else:
        meshloom = pytest.importorskip("meshloom")
        if not meshloom.kernel_available():
            pytest.skip("meshloom's compiled kernel is not built in this environment")
        data = _card()
        inputs = (CARD_K, CARD_C, "z0", {"Si (top)": 1e12}, None, {"z1": (0.9, 290.0), "x1": (0.5, 310.0)})
    result = _solve(data)
    assert result.route == ("extrude" if case.startswith("E1") else "meshloom")
    assert result.result_format == "thermal.transient3d-result-v3"
    mesh, direct = _direct(data, *inputs)
    assert np.array_equal(result.mesh.nodes, mesh.nodes) and np.array_equal(result.mesh.tets, mesh.tets)
    assert np.array_equal(result.temperature, direct.temperature)
    assert np.array_equal(result.solution.outward_radiative_heat_rate, direct.outward_radiative_heat_rate)
    assert tuple(result.solution.newton_residuals) == tuple(direct.newton_residuals)


# ----------------------------------------------------------------------------- S3

CUBE = dict(side=0.01, k=1e6, rc=1e6, emissivity=0.8, ambient=300.0, start=1000.0)


def _cube(steps, end):
    comp = {"dimension": "3d", "length_unit": "mm",
            "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
            "background": {"material": None},
            "features": [{"name": "s", "type": "layers", "z0": 0,
                          "layers": [{"name": "a", "thickness": 10, "material": "m"}]}]}
    c = CUBE
    face = {"emissivity": c["emissivity"], "ambient_temperature": f"{c['ambient']} K"}
    return {"openphysics": "0.3", "name": "radiating cube", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {"m": {"thermal_conductivity": f"{c['k']} W/(m K)",
                                "volumetric_heat_capacity": f"{c['rc']} J/(m^3 K)"}},
            "physics": {"heat": {"type": "thermal.transient3d", "initial_temperature": f"{c['start']} K",
                                 "radiation": {t: dict(face) for t in ("left", "right", "bottom", "top", "z0", "z1")}}},
            "study": _times(np.linspace(0.0, end, steps + 1)), "mesh": {"element_size": "5 mm"}}


def _cube_time(T):
    """Exact time for the lumped cube to cool from the start to T (s): integral of dT / (T^4 - a^4)."""
    c = CUBE
    a = c["ambient"]

    def F(t):
        return (np.log((t - a) / (t + a)) - 2.0 * np.arctan(t / a)) / (4.0 * a ** 3)
    rate = c["emissivity"] * SIGMA * 6.0 / c["side"] / c["rc"]
    return (F(c["start"]) - F(T)) / rate


def test_s3_a_lumped_cube_cools_as_the_closed_form_at_first_order():
    end = _cube_time(500.0)
    exact = brentq(lambda T: _cube_time(T) - end, 400.0, 999.0, xtol=1e-13)
    drop = CUBE["start"] - exact
    errors = {}
    for steps in (25, 50, 100, 199):
        result = _solve(_cube(steps, end))
        T = np.asarray(result.temperature)[-1]
        errors[steps] = float(T.mean()) - exact
        print(f"S3 {steps} steps: T_end mean {T.mean():.9f} K (spread {np.ptp(T):.2e}), exact {exact:.9f} K, "
              f"error {errors[steps]:.6e} K = {abs(errors[steps]) / drop:.3e} of the drop")
    steps = sorted(errors)
    orders = [np.log(abs(errors[a] / errors[b])) / np.log(b / a) for a, b in zip(steps, steps[1:])]
    a, b = steps[-2], steps[-1]
    richardson = errors[b] + (errors[b] - errors[a]) / ((b / a) - 1.0)          # first order
    print(f"S3 orders {[round(o, 3) for o in orders]}; Richardson error {abs(richardson) / drop:.3e} of the drop")
    assert abs(errors[199]) / drop <= 2e-3
    assert all(o >= 0.9 for o in orders), orders
    assert abs(richardson) / drop <= 2e-4


# ----------------------------------------------------------------------------- S4

def test_s4_the_long_time_state_is_the_steady_document_s():
    times = [0.0] + np.geomspace(1.0, 1e7, 40).tolist()
    physics = copy.deepcopy(E1_PHYSICS)
    transient = _solve(e1(physics, times=times))
    steady_doc = e1(physics, times=times)
    del steady_doc["study"]
    for key in ("volumetric_heat_capacity",):
        for m in steady_doc["materials"].values():
            del m[key]
    steady_doc["physics"] = {"heat": {"type": "thermal.steady3d",
                                      **{k: v for k, v in physics.items() if k != "initial_temperature"}}}
    steady = _solve(steady_doc)
    assert np.array_equal(transient.mesh.nodes, steady.mesh.nodes)
    difference = float(np.max(np.abs(transient.temperature[-1] - steady.temperature)))
    relative = difference / float(np.max(np.abs(steady.temperature)))
    print(f"S4: max |T(1e7 s) - T_steady| = {difference:.3e} K, relative {relative:.3e}")
    assert relative <= 1e-8


# ----------------------------------------------------------------------------- S5

def test_s5_the_summary_balances_with_the_radiative_rate():
    result = _solve(e1(E1_PHYSICS))
    summary = result.summary()
    residual = np.asarray(summary["relative_conservation_residual"]["values"])
    print(f"S5: relative conservation residual {residual.max():.3e}")
    assert summary["result_format"] == "thermal.transient3d-result-v3"
    assert "outward_radiative_heat_rate" in summary["balance_equation"]
    assert residual.max() <= 1e-10


def test_the_radiation_split_by_boundary_adds_up_to_the_nodal_rate():
    """Added with the code, not pre-registered: the per-name radiative rate (exact quartic integral of the
    face's linear interpolant) against galerkin's nodal radiative rate, radiation alone on two names."""
    physics = {k: v for k, v in E1_PHYSICS.items() if k != "convection"}
    result = _solve(e1(physics))
    by = result.outward_heat_rate_by_boundary()
    total = np.asarray(result.solution.outward_radiative_heat_rate).sum(axis=1)
    assert np.allclose(by["z1"] + by["left"], total, rtol=1e-12, atol=0.0)


# ----------------------------------------------------------------------------- S8

def _with(**changes):
    physics = copy.deepcopy(E1_PHYSICS)
    physics.update(changes)
    return e1(physics)


@pytest.mark.parametrize("label, data, at_run, expected", [
    ("fixed name", lambda: _with(radiation={"z0": RADIATION}), False, ("E-CONTRACT", "physics.heat.radiation.z0")),
    ("unknown name", lambda: _with(radiation={"nowhere": RADIATION}), False,
     ("E-SELECTION-UNKNOWN", "physics.heat.radiation.nowhere")),
    ("emissivity above 1", lambda: _with(radiation={"z1": {**RADIATION, "emissivity": 1.5}}), False,
     (None, "physics.heat.radiation.z1.emissivity")),
    ("emissivity below 0", lambda: _with(radiation={"z1": {**RADIATION, "emissivity": -0.1}}), False,
     (None, "physics.heat.radiation.z1.emissivity")),
    ("ambient at 0 K", lambda: _with(radiation={"z1": {**RADIATION, "ambient_temperature": "0 K"}}), False,
     (None, "physics.heat.radiation.z1.ambient_temperature")),
    ("ambient as text", lambda: _with(radiation={"z1": {**RADIATION, "ambient_temperature": "300 + t K"}}), False,
     (None, "physics.heat.radiation.z1.ambient_temperature")),
    ("natural convection", lambda: _with(natural_convection={"z1": CONVECTION}), False,
     ("E-KEY-UNKNOWN", "physics.heat.natural_convection")),
])
def test_s8_refusals_are_coded(label, data, at_run, expected):
    code, path, words = _refusal(data(), at_run)
    print(f"S8 {label}: {code} {path} {words}")
    want_code, want_path = expected
    assert code and code.startswith("E-"), (label, code)
    if want_code is not None:
        assert code == want_code, (label, code, path, words)
    assert path == want_path or (path or "").startswith(want_path), (label, code, path, words)


def test_an_empty_radiation_is_the_same_as_an_absent_key():
    """Added with the code, not pre-registered: as in thermal.steady3d, ``radiation: {}`` names no face."""
    plain = {k: v for k, v in E1_PHYSICS.items() if k != "radiation"}
    absent = _solve(e1(plain))
    empty = _solve(e1({**plain, "radiation": {}}))
    assert absent.result_format == empty.result_format == "thermal.transient3d-result-v2"
    assert set(absent.summary()) == set(empty.summary())
    assert np.array_equal(absent.temperature, empty.temperature)
