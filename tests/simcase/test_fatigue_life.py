# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``results.fatigue``: the fatigue life of each tetrahedron from the stress history a 3D transient run stores.

Registered before implementation (2026-12-23):

- B1: Miner's sum and the repeats to failure against ``equivalent_stress`` and ``basquin_damage`` called directly on
  the stored stress with SI constants written here, bit for bit. (That the stress itself is the engine's is checked by
  the tests of the two physics types.) B2: also on an existing mesh and its read-back. B3: also as saved.
- B4: a document without ``results.fatigue`` keeps its arrays, their names and their order.
- F1: a bar between rigid walls, heated uniformly: sigma_xx = -E alpha (T - T0) and nothing else, so one period is one
  cycle, D = 1 / N_f, and the history once is half of it: 1e-9, every tetrahedron. F2: the same with two materials that
  differ in their Basquin constants only. F3: the same in tension, with each mean stress correction.
- F4: the free vibration after a step load (many reversals) against another definition of rainflow, written here: 1e-12.
- U1: the example written in other units: 1e-9.
- the refusals, in words, before any solve.
"""
import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from galerkin.fatigue import basquin_damage, equivalent_stress  # noqa: E402
from simcase import (Document, DocumentError, build_thermal3d_mesh, fatigue_life, mesh3d_from_arrays,  # noqa: E402
                     mesh3d_to_arrays, run)
from simcase.cli import main  # noqa: E402
from simcase.mechanics_transient3d import solve_transient_thermoelastic3d  # noqa: E402

EXAMPLE = Path(__file__).resolve().parents[2] / "examples" / "simcase" / "fatigue_power_cycle.json"
YOUNG, EXPANSION, RISE = 120e9, 17e-6, 2e7 * 10 / 3.4e6                    # Pa, 1/K, K: q t / (rho c) after 10 s


def example(**fatigue):
    data = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    data["results"]["fatigue"].update(fatigue)
    return data


def solved(data):
    return run(Document.from_dict(copy.deepcopy(data)), verbose=False)


def insulated(**fatigue):
    """The example without convection: the bar warms uniformly by RISE, then stays."""
    data = example(**fatigue)
    del data["physics"]["cycle"]["convection"]
    data["study"]["time"]["values"] = [0, 5, 10, 20]
    return data


def vibration(**fatigue):
    """A clamped bar under a step traction, 150 study times, elastic only (mechanics.transient3d)."""
    data = example(**fatigue)
    data["materials"]["copper"] = {"youngs_modulus": "120 GPa", "poisson_ratio": 0.34, "mass_density": "8960 kg/m^3",
                                   "fatigue_strength_coefficient": "500 MPa", "fatigue_strength_exponent": -0.12}
    data["physics"] = {"ring": {"type": "mechanics.transient3d", "supports": {"x0": "fixed"},
                                "traction": {"x1": ["20 MPa", "0 MPa", "5 MPa"]}}}
    data["study"]["time"]["values"] = [round(4e-6 * k, 9) for k in range(150)]
    return data


@pytest.fixture(scope="module")
def shipped():
    return solved(example())


@pytest.fixture(scope="module")
def ringing():
    return solved(vibration())


def life(amplitude, coefficient=500e6, exponent=-0.12):
    return 0.5 * (amplitude / coefficient) ** (1 / exponent)


# ----------------------------------------------------------------------------- B1-B4

@pytest.mark.parametrize("measure", ["signed_von_mises", "maximum_principal"])
@pytest.mark.parametrize("periodic", [True, False])
def test_b1_equals_the_direct_engine_calls_bit_for_bit(measure, periodic):
    data = example(equivalent_stress_measure=measure, periodic=periodic, mean_stress_correction="goodman")
    data["materials"]["copper"]["ultimate_tensile_strength"] = "220 MPa"
    result = solved(data)
    direct = basquin_damage(stress=equivalent_stress(stress=result.stress, measure=measure), periodic=periodic,
                            fatigue_strength_coefficient=500e6, fatigue_strength_exponent=-0.12,
                            mean_stress_correction="goodman", ultimate_tensile_strength=220e6)
    arrays = result.arrays()
    for name in ("miner_sum", "repeats_to_failure"):
        assert arrays[name].dtype == np.float64 and np.array_equal(arrays[name], getattr(direct, name)), name


def test_b1_b3_the_vibration_kind_and_the_saved_file(ringing, tmp_path):
    direct = basquin_damage(stress=equivalent_stress(stress=ringing.history.stress, measure="signed_von_mises"),
                            periodic=True, fatigue_strength_coefficient=500e6, fatigue_strength_exponent=-0.12)
    ringing.save(tmp_path / "out")
    with np.load(tmp_path / "out" / "fields.npz", allow_pickle=False) as f:
        for name in ("miner_sum", "repeats_to_failure"):
            assert np.array_equal(f[name], getattr(direct, name)), name
    found = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))["fatigue"]
    worst = int(np.argmax(direct.miner_sum))
    assert found["tetrahedron"] == worst and found["maximum_miner_sum"]["value"] == direct.miner_sum[worst]
    assert found["counted_cycles"] == len(direct.cycles[worst].count) > 10
    damage = [c["damage"]["value"] for c in found["largest_cycles"]]
    assert len(damage) <= 20 and damage == sorted(damage, reverse=True)
    assert damage[0] == direct.cycle_damage[worst].max()


def test_b2_an_existing_mesh_and_its_read_back_give_the_same(shipped):
    built = build_thermal3d_mesh(example())
    again = mesh3d_from_arrays(mesh3d_to_arrays(built, example()), example())
    for mesh in (built, again):
        got = solve_transient_thermoelastic3d(Document.from_dict(example()), mesh, verbose=False)
        assert np.array_equal(got.fatigue.miner_sum, shipped.fatigue.miner_sum)


@pytest.mark.parametrize("make", [example, vibration])
def test_b4_without_a_request_nothing_changes(make, shipped, ringing):
    data = make()
    del data["results"]
    for key in fatigue_life.CURVE_KEYS:
        del data["materials"]["copper"][key]
    plain, asked = solved(data), shipped if make is example else ringing
    arrays, more = plain.arrays(), asked.arrays()
    assert list(more) == list(arrays) + ["miner_sum", "repeats_to_failure"]
    for name, a in arrays.items():
        assert a.dtype == more[name].dtype and np.array_equal(a, more[name]), name
    summary, wide = plain.summary(), asked.summary()
    assert set(wide) - set(summary) == {"fatigue"} and not set(summary) - set(wide)
    assert "fatigue" not in "\n".join(plain.log) and plain.fatigue is None


# ----------------------------------------------------------------------------- F1-F3

@pytest.mark.parametrize("periodic, cycles", [(True, 1.0), (False, 0.5)])
def test_f1_a_uniformly_heated_bar_between_walls(periodic, cycles):
    result = solved(insulated(periodic=periodic))
    want = cycles / life(YOUNG * EXPANSION * RISE / 2)
    error = np.abs(result.fatigue.miner_sum / want - 1).max()
    print(f"F1 periodic={periodic}: {error:.2e}")
    assert error <= 1e-9
    assert np.abs(result.fatigue.repeats_to_failure * want - 1).max() <= 1e-9


def test_f2_each_region_takes_its_own_curve():
    data = insulated()
    second = {**data["materials"]["copper"], "fatigue_strength_coefficient": "800 MPa",
              "fatigue_strength_exponent": -0.09}
    data["materials"]["other"] = second
    data["geometry"]["components"]["bar"]["features"] = [
        {"name": "upper", "type": "box", "xmin": 0, "xmax": 40, "ymin": 5, "ymax": 10, "zmin": 0, "zmax": 10,
         "material": "other"}]
    result = solved(data)
    amplitude = YOUNG * EXPANSION * RISE / 2
    want = {"upper": 1 / life(amplitude, 800e6, -0.09)}
    seen = set()
    for j, region in enumerate(result.mesh.region_names):
        mine = result.fatigue.miner_sum[np.asarray(result.mesh.regions) == j]
        error = np.abs(mine / want.get(region, 1 / life(amplitude)) - 1).max()
        print(f"F2 {region}: {error:.2e}")
        assert mine.size and error <= 1e-9
        seen.add(region)
    assert len(seen) == 2 and "upper" in seen
    by_region = result.summary()["fatigue"]["by_region"]
    assert set(by_region) == seen
    assert by_region["upper"]["maximum_miner_sum"]["value"] == pytest.approx(want["upper"], rel=1e-9, abs=0)


@pytest.mark.parametrize("correction", ["none", "goodman", "gerber", "swt"])
def test_f3_mean_stress_corrections_in_tension(correction):
    data = insulated(mean_stress_correction=correction)
    data["physics"]["cycle"]["stress_free_temperature"] = "400 K"
    strength = 400e6
    if correction in ("goodman", "gerber"):
        data["materials"]["copper"]["ultimate_tensile_strength"] = "400 MPa"
    high, low = YOUNG * EXPANSION * 100, YOUNG * EXPANSION * (100 - RISE)
    amplitude, mean = (high - low) / 2, (high + low) / 2
    equivalent = {"none": amplitude, "goodman": amplitude / (1 - mean / strength),
                  "gerber": amplitude / (1 - (mean / strength) ** 2), "swt": math.sqrt(high * amplitude)}[correction]
    error = np.abs(solved(data).fatigue.miner_sum * life(equivalent) - 1).max()
    print(f"F3 {correction}: {error:.2e}")
    assert error <= 1e-9


# ----------------------------------------------------------------------------- F4

def cycles_by_the_crossing_rule(x):
    """(range, mean) of each cycle of a repeating series, from its maxima: the cycle of a local maximum ends at the
    larger of the two lowest values met on either side before the series rises above it."""
    x = np.asarray(x, dtype=float)
    x = np.roll(x, -int(np.argmax(x)))
    n, out = len(x), []
    for i in range(n):
        if not (x[i] > x[i - 1] and x[i] >= x[(i + 1) % n]):
            continue
        lows = []
        for step, passed in ((1, lambda v: v > x[i]), (-1, lambda v: v >= x[i])):
            low = x[i]
            for k in range(1, n + 1):
                value = x[(i + step * k) % n]
                if passed(value):
                    break
                low = min(low, value)
            lows.append(low)
        out.append((x[i] - max(lows), (x[i] + max(lows)) / 2))
    return out


def test_f4_a_vibration_history_matches_another_definition_of_rainflow(ringing):
    tensors = np.asarray(ringing.history.stress)
    trace = np.trace(tensors, axis1=2, axis2=3)
    deviator = tensors - trace[..., None, None] / 3 * np.eye(3)
    history = np.sqrt(1.5 * np.einsum("stij,stij->st", deviator, deviator)) * np.where(trace >= 0, 1, -1)
    want, counts = [], []
    for column in history.T:
        cycles = cycles_by_the_crossing_rule(column)
        counts.append(len(cycles))
        want.append(math.fsum(1 / life(r / 2) for r, _mean in cycles if r > 0))
    error = np.abs(ringing.fatigue.miner_sum / np.array(want) - 1).max()
    print(f"F4: {error:.2e}, {min(counts)} to {max(counts)} cycles")
    assert min(counts) > 5 and error <= 1e-12


# ----------------------------------------------------------------------------- U1, an unbounded sum

def test_u1_the_units_of_the_document_do_not_change_the_result(shipped):
    data = example()
    bar = data["geometry"]["components"]["bar"]
    bar["length_unit"] = "m"
    bar["domain"] = {"xmin": 0, "xmax": 0.04, "ymin": 0, "ymax": 0.01, "zmin": 0, "zmax": 0.01}
    data["mesh"]["element_size"] = "0.005 m"
    data["materials"]["copper"].update(youngs_modulus="120000000000 Pa", fatigue_strength_coefficient="0.5 GPa")
    data["study"]["time"] = {"unit": "ms", "values": [1000 * t for t in data["study"]["time"]["values"]]}
    error = np.abs(solved(data).fatigue.miner_sum / shipped.fatigue.miner_sum - 1).max()
    print(f"U1: {error:.2e}")
    assert error <= 1e-9


def test_a_mean_stress_at_the_strength_is_infinite_reported_and_saved(tmp_path, capsys):
    data = insulated(mean_stress_correction="goodman")
    data["physics"]["cycle"]["stress_free_temperature"] = "400 K"          # 144 MPa of mean tension
    data["materials"]["copper"]["ultimate_tensile_strength"] = "100 MPa"
    model = tmp_path / "m.json"
    model.write_text(json.dumps(data), encoding="utf-8")
    assert main(["run", str(model), "-q", "--strict", "-o", str(tmp_path / "out")]) == 3
    assert "W-FATIGUE-UNBOUNDED" in capsys.readouterr().err
    with np.load(tmp_path / "out" / "fields.npz", allow_pickle=False) as f:
        assert np.isinf(f["miner_sum"]).all() and (f["repeats_to_failure"] == 0).all()
        count = f["miner_sum"].size
    found = json.loads((tmp_path / "out" / "summary.json").read_text(encoding="utf-8"))["fatigue"]
    assert found["maximum_miner_sum"]["value"] is None and found["largest_bounded_miner_sum"]["value"] is None
    assert found["unbounded_tetrahedra"] == count and found["minimum_repeats_to_failure"]["value"] == 0


def unbounded(result):
    return [d.message for d in result.doc.diagnostics if d.code == "W-FATIGUE-UNBOUNDED"]


@pytest.mark.parametrize("correction", ["none", "goodman"])
def test_an_overflowing_sum_is_not_called_a_static_failure(correction):
    """Added after the review: the message blamed the tensile strength even without a correction that reads it."""
    data = insulated(mean_stress_correction=correction)
    copper = data["materials"]["copper"]
    copper.update(fatigue_strength_coefficient="1 Pa", fatigue_strength_exponent=-0.02)
    if correction == "goodman":
        copper["ultimate_tensile_strength"] = "1e6 MPa"                    # far above any mean stress
    result = solved(data)
    assert np.isinf(result.fatigue.miner_sum).all()
    message, = unbounded(result)
    assert "largest floating-point number" in message and "tensile strength" not in message


def test_a_static_failure_is_named_as_one():
    data = insulated(mean_stress_correction="gerber")
    data["physics"]["cycle"]["stress_free_temperature"] = "400 K"
    data["materials"]["copper"]["ultimate_tensile_strength"] = "100 MPa"
    message, = unbounded(solved(data))
    assert "reaches the ultimate tensile strength" in message and "floating-point" not in message


# ----------------------------------------------------------------------------- refusals

@pytest.fixture
def no_solve(monkeypatch):
    import galerkin.thermoelasticity3d

    def boom(*args, **kwargs):
        raise AssertionError("a solve ran")
    monkeypatch.setattr(galerkin.thermoelasticity3d, "ThermoelasticOperator3D", boom)


def refusal(data):
    with pytest.raises(DocumentError) as err:
        solved(data)
    first = next(d for d in err.value.diagnostics if d.severity == "error")
    return err.value.code, err.value.path, first.message


COPPER, HERE = "materials.copper.", "results.fatigue"
REFUSED = {
    "no periodic": ({"periodic": None}, {}, "E-KEY-MISSING", HERE + ".periodic", ""),
    "no measure": ({"equivalent_stress_measure": None}, {}, "E-KEY-MISSING", HERE + ".equivalent_stress_measure", ""),
    "no correction": ({"mean_stress_correction": None}, {}, "E-KEY-MISSING", HERE + ".mean_stress_correction", ""),
    "another correction": ({"mean_stress_correction": "morrow"}, {}, "E-VALUE-FORM", HERE + ".mean_stress_correction",
                           "goodman"),
    "periodic as a word": ({"periodic": "yes"}, {}, "E-VALUE-FORM", HERE + ".periodic", ""),
    "a plastic strain": ({"plastic_strain": 1}, {}, "E-KEY-UNKNOWN", HERE + ".plastic_strain", ""),
    "a positive exponent": ({}, {"fatigue_strength_exponent": 0.1}, "E-DOMAIN", COPPER + "fatigue_strength_exponent",
                            ""),
    "a zero coefficient": ({}, {"fatigue_strength_coefficient": "0 MPa"}, "E-DOMAIN",
                           COPPER + "fatigue_strength_coefficient", ""),
    "no coefficient": ({}, {"fatigue_strength_coefficient": None}, "E-PROPERTY-MISSING",
                       COPPER + "fatigue_strength_coefficient", "every material"),
    "goodman without a strength": ({"mean_stress_correction": "goodman"}, {}, "E-PROPERTY-MISSING",
                                   COPPER + "ultimate_tensile_strength", '"goodman"'),
    "a strength no one uses": ({}, {"ultimate_tensile_strength": "220 MPa"}, "E-CONTRACT",
                               COPPER + "ultimate_tensile_strength", "goodman"),
    "coffin-manson": ({}, {"fatigue_ductility_coefficient": 0.3}, "E-CONTRACT",
                      COPPER + "fatigue_ductility_coefficient", "plastic strain history"),
}


@pytest.mark.parametrize("case", REFUSED)
def test_refusals_name_the_key_before_any_solve(case, no_solve):
    request_, material, code, path, words = REFUSED[case]
    data = example()
    for target, change in ((data["results"]["fatigue"], request_), (data["materials"]["copper"], material)):
        for key, value in change.items():
            if value is None:
                del target[key]
            else:
                target[key] = value
    got = refusal(data)
    assert got[:2] == (code, path), got
    assert words in got[2], got


def test_constants_without_a_request_are_refused(no_solve):
    data = example()
    del data["results"]
    code, path, message = refusal(data)
    assert (code, path) == ("E-CONTRACT", COPPER + "fatigue_strength_coefficient")
    assert "does not ask for" in message


def test_a_type_without_a_stress_history_is_refused_by_name():
    data = vibration()
    data["physics"] = {"static": {"type": "mechanics.elasticity3d", "supports": {"x0": "fixed"},
                                  "traction": {"x1": ["1 MPa", "0 MPa", "0 MPa"]}}}
    del data["study"], data["materials"]["copper"]["mass_density"]
    for key in fatigue_life.CURVE_KEYS:
        del data["materials"]["copper"][key]
    code, path, message = refusal(data)
    assert (code, path) == ("E-CONTRACT", HERE)
    assert "mechanics.transient_thermoelastic3d and mechanics.transient3d" in message


@pytest.mark.parametrize("make", [example, vibration])
def test_the_count_of_values_is_bounded(make, monkeypatch, no_solve):
    monkeypatch.setattr(fatigue_life, "MAXIMUM_VALUES", 1000)
    code, path, message = refusal(make())
    assert (code, path) == ("E-DOMAIN", HERE) and "above 1,000" in message
