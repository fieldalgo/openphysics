# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.response_spectrum3d``: the peak response of a supported 3d component to a design spectrum.

Registered before implementation (2026-12-23):

- B1: the shipped example through ``simcase.run`` against ``solve_response_spectrum_3d`` called directly with SI
  inputs written here: every array equal bit for bit, with its dtype and shape. B2: also through
  ``solve_response_spectrum3d`` on the mesh and on its ``mesh3d_from_arrays`` read-back. B3: also as saved.
- RS1: the combined displacement, effective masses and base shear against a superposition written here on the modes of
  a ``mechanics.modes3d`` document: consistent mass, participation factors, log-log spectrum, SRSS and the CQC double
  sum of Wilson, Der Kiureghian and Bayo (1981, eq. 13); 1e-9 of the largest value.
- RS2: the effective-mass ratios of the first three bending modes of a cantilever (1 x 0.05 x 0.1 m, nu 0) at 12.5 mm
  against Euler-Bernoulli 0.6131, 0.1883, 0.0647: 0.5, 1.5, 2.5 %. RS3: mode 1's error falls from 50 to 25 to 12.5 mm.
- U1: the example written in mm and GPa, and in m and Pa: 1e-9.
- W1: less than 90 % of the mass and no zero-period acceleration (absent or 0) is reported (W-MODES-INCOMPLETE), and only then.
- the refusals, in words, before any solve.
"""
import copy
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.response_spectrum3d as engine  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, check_response_spectrum3d,  # noqa: E402
                     mesh3d_from_arrays, mesh3d_to_arrays, run, solve_response_spectrum3d)
from simcase.cli import main  # noqa: E402
from structural_dynamics_reference import consistent_mass  # noqa: E402

KIND = "mechanics.response_spectrum3d"
#: the example as it was shipped until 2026-12-24: every mode above the frequency where the spectrum comes down
EXAMPLE = Path(__file__).with_name("response_spectrum_rigid_cantilever.json")
SHIPPED = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "response_spectrum_cantilever.json"
MESH_ARRAYS = {"node_coordinates", "tetrahedra", "tetrahedron_regions", "prescribed_node_ids", "prescribed_components"}
#: saved name -> the engine's, where they differ
ENGINE_NAMES = {"frequency": "natural_frequency",
                **{f"missing_mass_{k}": f"residual_{k}" for k in ("displacement", "stress", "reaction_force",
                                                                  "base_shear")}}
BEAM_MASS_RATIOS = (0.6131, 0.1883, 0.0647)


def example():
    """The former example on the linear 25 mm mesh it had when these checks were registered; it was shipped on 20 mm
    at element_order 2."""
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["mesh"]["element_size"] = "25 mm"
    del data["physics"]["quake"]["element_order"]
    return data


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def clamp(mesh):
    """Every component of the nodes at x = 0, read from the coordinates."""
    nodes = np.flatnonzero(np.abs(np.asarray(mesh.nodes)[:, 0]) < 1e-12)
    return {(int(n), c): 0.0 for n in nodes for c in range(3)}


@pytest.fixture(scope="module")
def shipped():
    return solved(example())


@pytest.fixture(scope="module")
def direct(shipped):
    spectrum = engine.DesignSpectrum(modal_damping_ratio=0.05, period=[0.0001, 0.03, 0.1, 0.5, 4.0],
                                     spectral_acceleration=[3.0, 3.0, 7.5, 7.5, 0.9])
    return engine.solve_response_spectrum_3d(
        shipped.mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0,
        prescribed_displacement=clamp(shipped.mesh), excitation_direction=[0.0, 1.0, 0.0], spectrum=spectrum,
        mode_count=8, combination="cqc", zero_period_acceleration=3.0)


def assert_same(arrays, direct):
    names = [name for name in arrays if name not in MESH_ARRAYS]
    engine_name = {name: ENGINE_NAMES.get(name, name) for name in names}
    engine_arrays = {f for f in direct.__dataclass_fields__ if isinstance(getattr(direct, f), np.ndarray)}
    assert set(engine_name.values()) == engine_arrays and len(names) == len(engine_arrays)     # nothing is left out
    for name in names:
        want = getattr(direct, engine_name[name])
        assert arrays[name].dtype == want.dtype and arrays[name].shape == want.shape, name
        assert np.array_equal(arrays[name], want), name


# ----------------------------------------------------------------------------- B1-B3

def test_b1_the_run_equals_the_direct_engine_call_bit_for_bit(shipped, direct):
    assert_same(shipped.arrays(), direct)
    summary = shipped.summary()
    assert summary["total_mass"]["value"] == direct.total_mass
    assert summary["missing_mass"]["value"] == direct.missing_mass
    assert [m["frequency"]["value"] for m in summary["modes"]] == direct.natural_frequency.tolist()
    assert summary["base_shear"] == {"unit": "N", "values": direct.base_shear.tolist()}


def test_b2_an_existing_mesh_and_its_read_back_give_the_same_arrays(direct):
    built = build_thermal3d_mesh(example())
    again = mesh3d_from_arrays(mesh3d_to_arrays(built, example()), example())
    for mesh in (built, again):
        check_response_spectrum3d(example(), mesh)
        assert_same(solve_response_spectrum3d(example(), mesh, verbose=False).arrays(), direct)


def test_b3_the_saved_arrays_are_the_same(shipped, direct, tmp_path):
    shipped.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz", allow_pickle=False) as f:
        arrays = {k: f[k] for k in f.files if k not in ("result_format", "field_layout", "metadata_json")}
        assert str(f["result_format"]) == KIND + "-result-v1"
    assert_same(arrays, direct)
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert set(summary["field_units"]) | {"tetrahedra", "tetrahedron_regions", "prescribed_node_ids",
                                          "prescribed_components"} == set(arrays)


# ----------------------------------------------------------------------------- RS1

def correlation(omega, zeta):
    out = np.empty((len(omega), len(omega)))
    for i, wi in enumerate(omega):
        for j, wj in enumerate(omega):
            r = wj / wi
            out[i, j] = (8 * zeta ** 2 * (1 + r) * r ** 1.5
                         / ((1 - r ** 2) ** 2 + 4 * zeta ** 2 * r * (1 + r) ** 2))      # eq. 14, equal damping
    return out


@pytest.mark.parametrize("combination", ["cqc", "srss"])
def test_rs1_a_superposition_of_the_modes3d_document_gives_the_same_peaks(combination):
    data = example()
    data["mesh"]["element_size"] = "50 mm"
    entry = data["physics"]["quake"]
    del entry["zero_period_acceleration"]
    entry["combination"] = combination
    entry["excitation_direction"] = [1, 2, -2]
    result = solved(data)
    modes = copy.deepcopy(data)
    modes["physics"] = {"modes": {"type": "mechanics.modes3d", "supports": {"x0": "fixed"}, "mode_count": 8}}
    modes = solved(modes)
    assert np.array_equal(modes.mesh.nodes, result.mesh.nodes)

    mass = consistent_mass(result.mesh, 7800.0)
    direction = np.array([1.0, 2.0, -2.0]) / 3
    omega = 2 * np.pi * np.asarray(modes.frequency)
    shapes = np.asarray(modes.mass_normalized_displacement)
    momentum = np.einsum("nm,imc->ic", mass, shapes)                 # sum over the body of M phi, per axis
    participation = momentum @ direction
    period = 2 * np.pi / omega
    knots, values = np.log([0.0001, 0.03, 0.1, 0.5, 4.0]), np.log([3.0, 3.0, 7.5, 7.5, 0.9])
    sa = np.exp([np.interp(np.log(t), knots, values) for t in period])
    peaks = shapes * (participation * sa / omega ** 2)[:, None, None]
    shears = momentum * (participation * sa)[:, None]
    rho = correlation(omega, 0.05) if combination == "cqc" else np.eye(8)

    def combine(r):
        total = sum(rho[i, j] * r[i] * r[j] for i in range(8) for j in range(8))
        return np.sqrt(np.maximum(total, 0))

    for got, want in ((result.displacement, combine(peaks)), (result.base_shear, combine(shears)),
                      (result.effective_mass, participation ** 2), (result.spectral_acceleration, sa)):
        print(f"RS1 {combination}: {np.abs(got - want).max() / np.abs(want).max():.2e}")
        assert np.abs(got - want).max() <= 1e-9 * np.abs(want).max()


# ----------------------------------------------------------------------------- RS2, RS3

def test_rs2_rs3_effective_masses_approach_the_euler_bernoulli_beam():
    errors = []
    for size in ("50 mm", "25 mm", "12.5 mm"):
        data = example()
        data["materials"]["steel"]["poisson_ratio"] = 0
        data["mesh"]["element_size"] = size
        ratio = np.asarray(solved(data).effective_mass_ratio)
        bending = np.sort(ratio)[::-1][:3]                   # the modes that bend along y carry nearly all of it
        errors.append(bending / BEAM_MASS_RATIOS - 1)
    print("effective-mass ratio errors:", errors)
    first = [abs(e[0]) for e in errors]
    assert first[0] > first[1] > first[2]
    assert np.all(np.abs(errors[-1]) <= (0.005, 0.015, 0.025))


# ----------------------------------------------------------------------------- U1

def test_u1_the_units_of_the_document_do_not_change_the_result(shipped):
    data = example()
    beam = data["geometry"]["components"]["beam"]
    beam["length_unit"] = "m"
    beam["domain"] = {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.05, "zmin": 0, "zmax": 0.1}
    data["materials"]["steel"]["youngs_modulus"] = "200000000000 Pa"
    data["mesh"]["element_size"] = "0.025 m"
    entry = data["physics"]["quake"]
    entry["zero_period_acceleration"] = "3000 mm/s^2"
    entry["design_spectrum"]["period"] = {"unit": "ms", "values": [0.1, 30, 100, 500, 4000]}
    entry["design_spectrum"]["spectral_acceleration"] = {"unit": "mm/s^2", "values": [3000, 3000, 7500, 7500, 900]}
    other = solved(data)
    for name in ("frequency", "displacement", "stress", "reaction_force", "base_shear", "effective_mass"):
        got, want = getattr(other, name), getattr(shipped, name)
        print(f"U1 {name}: {np.abs(got - want).max() / np.abs(want).max():.2e}")
        assert np.abs(got - want).max() <= 1e-9 * np.abs(want).max(), name


def test_the_four_spellings_of_a_spectrum_agree(shipped):
    """Sa over frequency, and Sd over either abscissa, at the example's breakpoints."""
    period, sa = np.array([0.0001, 0.03, 0.1, 0.5, 4.0]), np.array([3.0, 3.0, 7.5, 7.5, 0.9])
    sd = sa * (period / (2 * np.pi)) ** 2
    for spec in ({"frequency": {"unit": "Hz", "values": (1 / period[::-1]).tolist()},
                  "spectral_acceleration": {"unit": "m/s^2", "values": sa[::-1].tolist()}},
                 {"frequency": {"unit": "Hz", "values": (1 / period[::-1]).tolist()},
                  "spectral_displacement": {"unit": "m", "values": sd[::-1].tolist()}},
                 {"period": {"unit": "s", "values": period.tolist()},
                  "spectral_displacement": {"unit": "m", "values": sd.tolist()}}):
        data = example()
        data["physics"]["quake"]["design_spectrum"] = {"modal_damping_ratio": 0.05, **spec}
        got = solved(data).displacement
        assert np.abs(got - shipped.displacement).max() <= 1e-12 * shipped.displacement.max()


# ----------------------------------------------------------------------------- W1

def warnings(result):
    return [d for d in result.doc.diagnostics if d.code == "W-MODES-INCOMPLETE"]


def test_w1_missing_mass_without_a_correction_is_reported(shipped, tmp_path, capsys):
    assert shipped.cumulative_effective_mass_ratio[-1] < 0.9 and not warnings(shipped)    # corrected
    data = example()
    del data["physics"]["quake"]["zero_period_acceleration"]
    found, = warnings(solved(data))
    assert found.path == "physics.quake.mode_count" and "86.7 % of the total mass" in found.message
    assert "zero_period_acceleration" in found.message
    model = tmp_path / "m.json"
    model.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(model), "-q", "--strict", "-o", str(tmp_path / "a")]) == 3
    assert "W-MODES-INCOMPLETE" in capsys.readouterr().err
    data["physics"]["quake"]["accept"] = {"W-MODES-INCOMPLETE": "the first mode is the one of interest",
                                            "W-P1-LOCKING": "one element through: this test is about the modes",
                                            "W-RIGID-MODES": "every mode is above 1/0.03 s"}
    model.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(model), "-q", "--strict", "-o", str(tmp_path / "b")]) == 0


def test_w1_a_zero_acceleration_corrects_nothing_and_is_reported():
    """Added after the review: 0 m/s^2 silenced the warning while the peaks stayed those without a correction."""
    data = example()
    entry = data["physics"]["quake"]
    entry["zero_period_acceleration"] = "0 m/s^2"
    zero = solved(data)
    found, = warnings(zero)
    assert found.path == "physics.quake.mode_count" and "zero_period_acceleration above 0" in found.message
    del entry["zero_period_acceleration"]
    assert np.array_equal(zero.response.displacement, solved(data).response.displacement)


def test_w1_enough_mass_is_not_reported():
    data = example()
    data["physics"]["quake"].update(mode_count=16)
    data["mesh"]["element_size"] = "12.5 mm"
    del data["physics"]["quake"]["zero_period_acceleration"]
    result = solved(data)
    assert result.cumulative_effective_mass_ratio[-1] >= 0.9 and not warnings(result)


# ----------------------------------------------------------------------------- rigid_response

def test_a_rigid_response_reaches_the_engine_and_is_saved_with_its_shares(shipped, tmp_path):
    """Every mode of this example is above the frequency where the spectrum comes down: its base shear is the moving mass times
    the zero-period acceleration, half as large again as without the key."""
    data = example()
    data["physics"]["quake"]["rigid_response"] = "lindley_yow"
    result = solved(data)
    spectrum = engine.DesignSpectrum(modal_damping_ratio=0.05, period=[0.0001, 0.03, 0.1, 0.5, 4.0],
                                     spectral_acceleration=[3.0, 3.0, 7.5, 7.5, 0.9])
    assert_same(result.arrays(), engine.solve_response_spectrum_3d(
        result.mesh, youngs_modulus=200e9, poisson_ratio=0.3, mass_density=7800.0, prescribed_displacement=clamp(result.mesh),
        excitation_direction=[0.0, 1.0, 0.0], spectrum=spectrum, mode_count=8, combination="cqc", zero_period_acceleration=3.0,
        rigid_response="lindley_yow"))
    assert result.base_shear[1] == pytest.approx(3 * result.response.all_mode_effective_mass, rel=0.05)
    assert result.base_shear[1] > 1.4 * shipped.base_shear[1]
    result.save(tmp_path / "out")
    summary = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))
    assert summary["rigid_response"] == "lindley_yow" and "rigid_response" not in shipped.summary()
    assert [m["rigid_response_coefficient"]["value"] for m in summary["modes"]] == pytest.approx([1.0] * 8)
    assert "rigid_response_coefficient" in summary["field_units"] and "rigid_response_coefficient" not in shipped.arrays()


def test_a_random_vibration_has_no_rigid_response():
    data = json.loads((SHIPPED.parent / "random_vibration_cantilever.json").read_text(encoding="utf-8"))
    data["physics"]["shaker"]["rigid_response"] = "lindley_yow"
    with pytest.raises(DocumentError) as err:
        solved(data)
    assert err.value.path == "physics.shaker.rigid_response"
    assert "a design spectrum belongs to mechanics.response_spectrum3d" in str(err.value)


# ----------------------------------------------------------------------------- refusals

@pytest.fixture
def no_solve(monkeypatch):
    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(engine, "solve_response_spectrum_3d", boom)


def ta(unit, *values):
    return {"unit": unit, "values": list(values)}


SPEC = "physics.quake.design_spectrum"
REFUSED = {
    "no direction": ({"excitation_direction": None}, "E-KEY-MISSING", "physics.quake.excitation_direction", ""),
    "zero direction": ({"excitation_direction": [0, 0, 0]}, "E-DOMAIN", "physics.quake.excitation_direction", "zero"),
    "short direction": ({"excitation_direction": [0, 1]}, "E-VALUE-FORM", "physics.quake.excitation_direction",
                        "three entries"),
    "no combination": ({"combination": None}, "E-KEY-MISSING", "physics.quake.combination", ""),
    "another combination": ({"combination": "abs"}, "E-VALUE-FORM", "physics.quake.combination", "cqc"),
    "negative zpa": ({"zero_period_acceleration": "-1 m/s^2"}, "E-DOMAIN", "physics.quake.zero_period_acceleration", ""),
    "rigid response without a zpa": ({"zero_period_acceleration": None, "rigid_response": "lindley_yow"}, "E-KEY-MISSING",
                                     "physics.quake.zero_period_acceleration", "it is not guessed"),
    "rigid response with zpa 0": ({"zero_period_acceleration": "0 m/s^2", "rigid_response": "lindley_yow"}, "E-DOMAIN",
                                  "physics.quake.zero_period_acceleration", "it is not guessed"),
    "another rigid response": ({"rigid_response": "gupta"}, "E-VALUE-FORM", "physics.quake.rigid_response", "lindley_yow"),
    "no supports": ({"supports": {}}, "E-KEY-MISSING", "physics.quake.supports", "at least one support"),
    "a loose support": ({"supports": {"x0": "roller"}}, "E-CONTRACT", "physics.quake.supports", ""),
    "an unknown boundary": ({"supports": {"nowhere": "fixed"}}, "E-SELECTION-UNKNOWN", "physics.quake.supports.nowhere",
                            ""),
    "too many modes": ({"mode_count": 101}, "E-DOMAIN", "physics.quake.mode_count", "100"),
    "no modes": ({"mode_count": 0}, "E-DOMAIN", "physics.quake.mode_count", ""),
    "a load": ({"traction": {"x1": ["1 Pa", "0 Pa", "0 Pa"]}}, "E-CONTRACT", "physics.quake.traction",
               "shakes the supports"),
    "a flat spectrum key": ({"spectral_acceleration": ta("m/s^2", 1, 2)}, "E-CONTRACT",
                            "physics.quake.spectral_acceleration", "design_spectrum.spectral_acceleration"),
    "a psd": ({"base_acceleration_spectral_density": ta("m^2/s^3", 1, 2)}, "E-CONTRACT",
              "physics.quake.base_acceleration_spectral_density", "not a power"),
    "rayleigh": ({"mass_proportional_damping_coefficient": "1 1/s"}, "E-CONTRACT",
                 "physics.quake.mass_proportional_damping_coefficient", "design_spectrum.modal_damping_ratio"),
    "order 3": ({"element_order": 3}, "E-VALUE-FORM", "physics.quake.element_order", "2"),
}
SPECTRUM_REFUSED = {
    "both abscissae": ({"frequency": ta("Hz", 1, 2, 3, 4, 5)}, "E-CONTRACT", SPEC, "exactly one of frequency and period"),
    "no abscissa": ({"period": None}, "E-KEY-MISSING", SPEC, "exactly one of frequency and period"),
    "both ordinates": ({"spectral_displacement": ta("m", 1, 2, 3, 4, 5)}, "E-CONTRACT", SPEC, "spectral_displacement"),
    "no ordinate": ({"spectral_acceleration": None}, "E-KEY-MISSING", SPEC, "spectral_displacement"),
    "length": ({"spectral_acceleration": ta("m/s^2", 1, 2)}, "E-VALUE-FORM", SPEC + ".spectral_acceleration",
               "2 values for 5 breakpoints"),
    "decreasing": ({"period": ta("s", 4, 3, 2, 1, 0.5)}, "E-DOMAIN", SPEC + ".period", "increase"),
    "one breakpoint": ({"period": ta("s", 1), "spectral_acceleration": ta("m/s^2", 1)}, "E-DOMAIN", SPEC + ".period",
                       "at least two"),
    "zero ordinate": ({"spectral_acceleration": ta("m/s^2", 0, 1, 1, 1, 1)}, "E-DOMAIN",
                      SPEC + ".spectral_acceleration.values[0]", "must be > 0"),
    "zero frequency": ({"period": None, "frequency": ta("Hz", 0, 1, 2, 3, 4)}, "E-DOMAIN", SPEC + ".frequency",
                       "above 0"),
    "no damping": ({"modal_damping_ratio": None}, "E-KEY-MISSING", SPEC + ".modal_damping_ratio", ""),
    "critical damping": ({"modal_damping_ratio": 1}, "E-DOMAIN", SPEC + ".modal_damping_ratio", "between 0 and 1"),
}


def refusal(data):
    with pytest.raises(DocumentError) as err:
        solved(data)
    first = next(d for d in err.value.diagnostics if d.severity == "error")
    return err.value.code, err.value.path, first.message


def changed(target, change):
    for key, value in change.items():
        if value is None:
            target.pop(key, None)
        else:
            target[key] = value


@pytest.mark.parametrize("case", [*REFUSED, *SPECTRUM_REFUSED])
def test_refusals_name_the_key_before_any_solve(case, no_solve):
    data = example()
    entry = data["physics"]["quake"]
    change, code, path, words = {**REFUSED, **SPECTRUM_REFUSED}[case]
    changed(entry["design_spectrum"] if case in SPECTRUM_REFUSED else entry, change)
    got = refusal(data)
    assert got[:2] == (code, path), got
    assert words in got[2], got


def test_refusals_outside_the_physics_entry(no_solve):
    data = example()
    del data["materials"]["steel"]["mass_density"]
    assert refusal(data)[:2] == ("E-PROPERTY-MISSING", "materials.steel.mass_density")
    data = example()
    data["study"] = {"type": "transient", "time": ta("s", 0, 1)}
    assert refusal(data)[:2] == ("E-CONTRACT", "study.type")
    data = example()
    data["results"] = {"plots": True}
    assert refusal(data)[:2] == ("E-CONTRACT", "results.plots")
    data = example()
    data["geometry"]["components"]["beam"]["dimension"] = "2d"
    assert refusal(data)[1] == "geometry.components.beam.dimension"


def test_a_mode_outside_the_spectrum_is_refused_with_its_number_and_frequency():
    data = example()
    data["physics"]["quake"]["design_spectrum"]["period"]["values"][0] = 0.002          # up to 500 Hz only
    code, path, message = refusal(data)
    assert (code, path) == ("E-DOMAIN", SPEC)
    assert "mode 4 at 513.38" in message and "Hz" in message


def test_the_size_bound_counts_the_modal_arrays(monkeypatch, no_solve):
    from simcase import mechanics_dynamics3d
    monkeypatch.setattr(mechanics_dynamics3d, "MAXIMUM_MODAL_VALUES", 1000)
    code, path, message = refusal(example())
    assert (code, path) == ("E-DOMAIN", "physics.quake.mode_count") and "above 1,000" in message


# ----------------------------------------------------------------------------- the shipped example

def test_the_shipped_example_says_nothing_and_the_former_one_names_its_rigid_modes():
    """The former example's base shear is 2/3 of the static answer; the shipped one's first mode is amplified."""
    def codes(path):
        result = solved(json.loads(path.read_text(encoding="utf-8")))
        return result, [d.code for d in result.doc.diagnostics if d.code.startswith("W-")]
    result, found = codes(SHIPPED)
    assert found == [] and result.spectral_acceleration[0] > 2 * 3
    former, found = codes(EXAMPLE)
    assert found == ["W-RIGID-MODES"]
    assert former.base_shear[1] < 0.7 * 3 * former.response.all_mode_effective_mass
