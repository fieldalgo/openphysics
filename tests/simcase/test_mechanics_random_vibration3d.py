# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.random_vibration3d``: the RMS response of a supported 3d component to a random base acceleration.

Registered before implementation (2026-12-23):

- B1: the shipped example through ``simcase.run`` against ``solve_random_vibration_3d`` called directly with SI inputs
  written here: every array equal bit for bit, with its dtype and shape. B2: also through ``solve_random_vibration3d``
  on the mesh and on its ``mesh3d_from_arrays`` read-back. B3: also as saved.
- RV1: one mode under a flat density over [f1/100, 100 f1]: the RMS tip displacement against Miles' formula (1e-3) and
  an adaptive quadrature (1e-5), with the mode of a ``mechanics.modes3d`` document and a mass matrix written here.
- RV2: the RMS of the example's NAVMAT-type input against the closed form of its power laws: 1e-4.
- U1: the example written in other units: 1e-9.
- W2: a highest mode below the end of the band is reported (W-MODES-INCOMPLETE), and only then.
- the refusals, in words, before any solve.

Added after the registration, before measuring: the densities at a response point against a superposition written here
(1e-9), with a damping ratio per mode and with Rayleigh damping.
"""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.random_vibration3d as engine  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_random_vibration3d,  # noqa: E402
                     mesh3d_from_arrays, mesh3d_to_arrays, run, solve_random_vibration3d)
from structural_dynamics_reference import consistent_mass  # noqa: E402

KIND = "mechanics.random_vibration3d"
EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "random_vibration_cantilever.json"
MESH_ARRAYS = {"node_coordinates", "tetrahedra", "tetrahedron_regions", "prescribed_node_ids", "prescribed_components"}
#: saved name -> the engine's, where they differ
ENGINE_NAMES = {"modal_frequency": "natural_frequency", "response_node_ids": "response_nodes"}
KNOTS, DENSITY = (20.0, 80.0, 350.0, 2000.0), (0.9617, 3.847, 3.847, 0.6732)


def example():
    """The shipped document on the linear 4 mm mesh it had when these checks were registered; it is shipped at
    element_order 2."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    del data["physics"]["shaker"]["element_order"]
    return data


@pytest.mark.slow
def test_the_shipped_example_has_enough_elements_across():
    result = run(Document.load(EXAMPLE), verbose=False)
    assert not [d for d in result.doc.diagnostics if d.severity == "warning"]


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def node_at(mesh, *point):
    distance = np.linalg.norm(np.asarray(mesh.nodes) - np.array(point), axis=1)
    assert distance.min() < 1e-12
    return int(distance.argmin())


def modes_of(data, count):
    """The modes of the same body by a mechanics.modes3d document: (result, omega, shapes, participation)."""
    data = copy.deepcopy(data)
    data["physics"] = {"modes": {"type": "mechanics.modes3d", "supports": {"x0": "fixed"}, "mode_count": count}}
    modes = solved(data)
    shapes = np.asarray(modes.mass_normalized_displacement)
    participation = np.einsum("nm,im->i", consistent_mass(modes.mesh, 2700.0), shapes[:, :, 2])      # along z
    return modes, 2 * np.pi * np.asarray(modes.frequency), shapes, participation


@pytest.fixture(scope="module")
def shipped():
    return solved(example())


@pytest.fixture(scope="module")
def direct(shipped):
    mesh = shipped.mesh
    held = np.flatnonzero(np.abs(np.asarray(mesh.nodes)[:, 0]) < 1e-12)
    return engine.solve_random_vibration_3d(
        mesh, youngs_modulus=70e9, poisson_ratio=0.33, mass_density=2700.0,
        prescribed_displacement={(int(n), c): 0.0 for n in held for c in range(3)},
        excitation_direction=[0.0, 0.0, 1.0], frequency=list(KNOTS), base_acceleration_spectral_density=list(DENSITY),
        mode_count=6, modal_damping_ratio=0.02, response_nodes=[node_at(mesh, 0.12, 0, 0)])


def assert_same(arrays, direct):
    names = [name for name in arrays if name not in MESH_ARRAYS]
    engine_name = {name: ENGINE_NAMES.get(name, name) for name in names}
    engine_arrays = {f for f in direct.__dataclass_fields__ if isinstance(getattr(direct, f), np.ndarray)}
    # a document asks no element densities, so the engine's two arrays of them are empty
    assert direct.response_elements.size == direct.stress_spectral_density.size == 0
    assert set(engine_name.values()) == engine_arrays - {"response_elements", "stress_spectral_density"}
    for name in names:
        want = getattr(direct, engine_name[name])
        assert arrays[name].dtype == want.dtype and arrays[name].shape == want.shape, name
        assert np.array_equal(arrays[name], want), name


# ----------------------------------------------------------------------------- B1-B3

def test_b1_the_run_equals_the_direct_engine_call_bit_for_bit(shipped, direct):
    assert_same(shipped.arrays(), direct)
    summary = shipped.summary()
    assert summary["base_excitation"]["rms_acceleration"]["value"] == direct.input_rms_acceleration
    tip = summary["response_points"]["tip"]
    assert tip["node"] == direct.response_nodes[0] and tip["position"]["values"] == [0.12, 0.0, 0.0]
    assert tip["rms_displacement"]["values"] == direct.rms_displacement[tip["node"]].tolist()
    assert summary["integration"]["points"] == direct.frequency.size


def test_b2_an_existing_mesh_and_its_read_back_give_the_same_arrays(direct):
    built = build_thermal3d_mesh(example())
    again = mesh3d_from_arrays(mesh3d_to_arrays(built, example()), example())
    for mesh in (built, again):
        check_random_vibration3d(example(), mesh)
        assert_same(solve_random_vibration3d(example(), mesh, verbose=False).arrays(), direct)


def test_b3_the_saved_arrays_are_the_same(shipped, direct, tmp_path):
    shipped.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz", allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k not in ("result_format", "field_layout", "metadata_json")}
        assert str(f["result_format"]) == KIND + "-result-v1"
    assert_same(arrays, direct)


def test_without_points_only_the_rms_fields_are_saved(direct):
    data = example()
    del data["physics"]["shaker"]["response_points"]
    result = solved(data)
    arrays = result.arrays()
    assert not {"response_node_ids", "displacement_spectral_density", "acceleration_spectral_density"} & set(arrays)
    assert np.array_equal(arrays["rms_stress"], direct.rms_stress) and result.summary()["response_points"] == {}


# ----------------------------------------------------------------------------- RV1, RV2 and the point densities

def test_rv1_one_mode_matches_miles_and_the_quadrature():
    data = example()
    modes, omega, shapes, participation = modes_of(data, 1)
    f1, w1, zeta, density = float(modes.frequency[0]), float(omega[0]), 0.02, 2.5
    entry = data["physics"]["shaker"]
    entry.update(mode_count=1, modal_damping_ratio=zeta,
                 frequency={"unit": "Hz", "values": [f1 / 100, 100 * f1]},
                 base_acceleration_spectral_density={"unit": "m^2/s^3", "values": [density, density]})
    result = solved(data)
    tip = node_at(result.mesh, 0.12, 0, 0)
    amplitude = abs(shapes[0, tip, 2] * participation[0])
    miles = amplitude * math.sqrt(density / (64 * math.pi ** 3 * f1 ** 3 * zeta))

    def response(f):
        w = 2 * math.pi * f
        return density / ((w1 ** 2 - w ** 2) ** 2 + (2 * zeta * w1 * w) ** 2)
    parts = [f1 / 100, f1 * (1 - 5 * zeta), f1, f1 * (1 + 5 * zeta), 100 * f1]
    integral = sum(quad(response, a, b, epsabs=0, epsrel=1e-11, limit=400)[0] for a, b in zip(parts, parts[1:]))
    exact = amplitude * math.sqrt(integral)
    got = float(result.rms_displacement[tip, 2])
    print(f"RV1: Miles {got / miles - 1:.2e}, quadrature {got / exact - 1:.2e}")
    assert abs(got / miles - 1) <= 1e-3
    assert abs(got / exact - 1) <= 1e-5


def test_rv2_the_input_rms_matches_the_closed_form_of_its_power_laws(shipped):
    total = 0.0
    for f0, f1, s0, s1 in zip(KNOTS, KNOTS[1:], DENSITY, DENSITY[1:]):
        m = math.log(s1 / s0) / math.log(f1 / f0)
        total += s0 * f0 * (math.log(f1 / f0) if abs(m + 1) < 1e-9 else ((f1 / f0) ** (m + 1) - 1) / (m + 1))
    got = shipped.response.input_rms_acceleration
    print(f"RV2: {got / math.sqrt(total) - 1:.2e}")
    assert abs(got / math.sqrt(total) - 1) <= 1e-4


@pytest.mark.parametrize("damping", ["per mode", "rayleigh"])
def test_the_densities_at_a_point_match_a_superposition_written_here(damping):
    data = example()
    entry = data["physics"]["shaker"]
    modes, omega, shapes, participation = modes_of(data, 6)
    if damping == "per mode":
        zeta = np.array([0.01, 0.02, 0.03, 0.04, 0.05, 0.06])
        entry["modal_damping_ratio"] = {"values": zeta.tolist()}
    else:
        del entry["modal_damping_ratio"]
        entry["mass_proportional_damping_coefficient"] = "30 1/s"
        entry["stiffness_proportional_damping_coefficient"] = "2e-6 s"
        zeta = 30 / (2 * omega) + 2e-6 * omega / 2
    result = solved(data)
    f = np.asarray(result.frequency)
    w = 2 * np.pi * f
    density = np.exp(np.interp(np.log(f), np.log(KNOTS), np.log(DENSITY)))
    receptance = -participation[:, None] / (omega[:, None] ** 2 - w ** 2 - 2j * (zeta * omega)[:, None] * w)
    tip = node_at(result.mesh, 0.12, 0, 0)
    u = np.einsum("ic,if->fc", shapes[:, tip], receptance)
    a = np.array([0, 0, 1]) - w[:, None] ** 2 * u
    for got, want in ((result.displacement_spectral_density[:, 0], np.abs(u) ** 2 * density[:, None]),
                      (result.acceleration_spectral_density[:, 0], np.abs(a) ** 2 * density[:, None]),
                      (result.modal_damping_ratio, zeta)):
        error = np.abs(got - want).max() / np.abs(want).max()
        print(f"point densities, {damping}: {error:.2e}")
        assert error <= 1e-9


# ----------------------------------------------------------------------------- U1, W2

def test_u1_the_units_of_the_document_do_not_change_the_result(shipped):
    data = example()
    beam = data["geometry"]["components"]["beam"]
    beam["length_unit"] = "m"
    beam["domain"] = {"xmin": 0, "xmax": 0.12, "ymin": 0, "ymax": 0.018, "zmin": 0, "zmax": 0.012}
    data["materials"]["aluminium"]["youngs_modulus"] = "70000000000 Pa"
    data["mesh"]["element_size"] = "0.004 m"
    entry = data["physics"]["shaker"]
    entry["frequency"] = {"unit": "kHz", "values": [0.02, 0.08, 0.35, 2]}
    entry["response_points"] = {"tip": {"unit": "m", "values": [0.12, 0, 0]}}
    entry["excitation_direction"] = [0, 0, 5]
    other = solved(data)
    for name in ("modal_frequency", "rms_displacement", "rms_acceleration", "rms_stress",
                 "displacement_spectral_density"):
        got, want = getattr(other, name), getattr(shipped, name)
        error = np.abs(got - want).max() / np.abs(want).max()
        print(f"U1 {name}: {error:.2e}")
        assert error <= 1e-9, name


def test_w2_a_band_above_the_highest_mode_is_reported(shipped):
    def warnings(result):
        return [d for d in result.doc.diagnostics if d.code == "W-MODES-INCOMPLETE"]
    assert shipped.modal_frequency[-1] > 2000 and not warnings(shipped)
    data = example()
    data["physics"]["shaker"]["mode_count"] = 2                          # 762 and 1070 Hz
    found, = warnings(solved(data))
    assert found.path == "physics.shaker.mode_count" and found.acknowledged is None
    assert "1070.21 Hz" in found.message and "2000 Hz" in found.message
    data["physics"]["shaker"]["accept"] = {"W-MODES-INCOMPLETE": "only the first mode matters"}
    found, = warnings(solved(data))
    assert found.acknowledged == "only the first mode matters"


# ----------------------------------------------------------------------------- refusals

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(engine, "solve_random_vibration_3d", boom)


def ta(unit, *values):
    return {"unit": unit, "values": list(values)}


HERE = "physics.shaker"
REFUSED = {
    "no damping": ({"modal_damping_ratio": None}, "E-KEY-MISSING", HERE, "unbounded"),
    "zero rayleigh": ({"modal_damping_ratio": None, "mass_proportional_damping_coefficient": "0 1/s"}, "E-KEY-MISSING",
                      HERE, "unbounded"),
    "two dampings": ({"stiffness_proportional_damping_coefficient": "1e-6 s"}, "E-CONTRACT",
                     HERE + ".modal_damping_ratio", "is also given"),
    "a damping per mode, too few": ({"modal_damping_ratio": [0.01, 0.02]}, "E-VALUE-FORM",
                                    HERE + ".modal_damping_ratio", "2 values for 6 modes"),
    "zero damping": ({"modal_damping_ratio": 0}, "E-DOMAIN", HERE + ".modal_damping_ratio", ""),
    "length": ({"frequency": ta("Hz", 20, 80)}, "E-VALUE-FORM", HERE + ".base_acceleration_spectral_density",
               "4 values for 2 breakpoints"),
    "decreasing": ({"frequency": ta("Hz", 20, 80, 70, 2000)}, "E-DOMAIN", HERE + ".frequency", "increase"),
    "zero frequency": ({"frequency": ta("Hz", 0, 80, 350, 2000)}, "E-DOMAIN", HERE + ".frequency", "above 0"),
    "one breakpoint": ({"frequency": ta("Hz", 20), "base_acceleration_spectral_density": ta("m^2/s^3", 1)}, "E-DOMAIN",
                       HERE + ".frequency", "at least two"),
    "zero density": ({"base_acceleration_spectral_density": ta("m^2/s^3", 1, 0, 1, 1)}, "E-DOMAIN",
                     HERE + ".base_acceleration_spectral_density.values[1]", "must be > 0"),
    "no density": ({"base_acceleration_spectral_density": None}, "E-KEY-MISSING",
                   HERE + ".base_acceleration_spectral_density", ""),
    "g^2/Hz": ({"base_acceleration_spectral_density": ta("g^2/Hz", 1, 1, 1, 1)}, None,
               HERE + ".base_acceleration_spectral_density", ""),
    "a design spectrum": ({"design_spectrum": {}}, "E-CONTRACT", HERE + ".design_spectrum",
                          "mechanics.response_spectrum3d"),
    "mesh numbers": ({"response_nodes": [1]}, "E-CONTRACT", HERE + ".response_nodes", "response_points"),
    "a load": ({"gauge_pressure": {"x1": "1 Pa"}}, "E-CONTRACT", HERE + ".gauge_pressure", "shakes the supports"),
    "a point in the plane": ({"response_points": {"tip": ["1 mm", "2 mm"]}}, "E-VALUE-FORM",
                             HERE + ".response_points.tip", "three entries"),
    "no direction": ({"excitation_direction": None}, "E-KEY-MISSING", HERE + ".excitation_direction", ""),
    "no supports": ({"supports": {}}, "E-KEY-MISSING", HERE + ".supports", "at least one support"),
}


def refusal(data):
    with pytest.raises(DocumentError) as err:
        solved(data)
    first = next(d for d in err.value.diagnostics if d.severity == "error")
    return err.value.code, err.value.path, first.message


@pytest.mark.parametrize("case", REFUSED)
def test_refusals_name_the_key_before_any_solve(case, no_solve):
    data = example()
    change, code, path, words = REFUSED[case]
    for key, value in change.items():
        if value is None:
            data["physics"]["shaker"].pop(key)
        else:
            data["physics"]["shaker"][key] = value
    got = refusal(data)
    if code is None:                                 # the reader's own unit refusal
        assert got[0].startswith("E-UNIT") and got[1].startswith(path), got
    else:
        assert got[:2] == (code, path), got
    assert words in got[2], got


def test_a_point_that_is_no_node_is_refused_with_the_nearest_one(no_solve):
    data = example()
    data["physics"]["shaker"]["response_points"] = {"near": ["120 mm", "0.001 mm", "0 mm"]}
    code, path, message = refusal(data)
    assert (code, path) == ("E-DOMAIN", HERE + ".response_points.near")
    assert "nearest is at [0.12, 0, 0] m, 1e-06 m away" in message
    with pytest.raises(DocumentError):
        check_random_vibration3d(data, build_thermal3d_mesh(example()))


def test_a_grid_above_the_engine_s_limit_is_refused_at_the_band():
    data = example()
    data["physics"]["shaker"]["modal_damping_ratio"] = 1e-6
    code, path, message = refusal(data)
    assert (code, path) == ("E-DOMAIN", HERE + ".frequency") and "more damping" in message
