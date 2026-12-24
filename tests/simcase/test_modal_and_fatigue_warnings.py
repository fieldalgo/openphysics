# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Answers that were wrong without a word, now with a warning: modes left out of a random vibration and of a response
spectrum with a zero-period acceleration, SRSS of close modes, and a fatigue measure that misses a reversal.

Each case is also run where the answer is right, and there nothing is said. The numbers are those of the run before.
"""
import copy

import pytest

from simcase import Document, run

CODES = ("W-MODES-INCOMPLETE", "W-CLOSE-MODES", "W-RIGID-MODES", "W-FATIGUE-SIGN")


def document(material, length, width, height, size, entry, supports=None, **more):
    return {"openphysics": "0.3", "name": "bar",
            "geometry": {"version": 1, "components": {"bar": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": length, "ymin": 0, "ymax": width, "zmin": 0, "zmax": height},
                "background": {"material": None},
                "features": [{"name": "bar", "type": "layers", "z0": 0,
                              "layers": [{"name": "bar", "thickness": height, "material": "metal"}]}]}}},
            "materials": {"metal": material}, "physics": {"p": {"supports": supports or {"left": "fixed"}, **entry}},
            "mesh": {"element_size": f"{size} mm"}, **more}


STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7800 kg/m^3"}


def told(data):
    result = run(Document.from_dict(copy.deepcopy(data)), verbose=False)
    return result, [d for d in result.doc.diagnostics if d.code in CODES]


def shaker(direction, count, band):
    return document(STEEL, 200, 50, 30, 15, {
        "type": "mechanics.random_vibration3d", "excitation_direction": direction, "mode_count": count,
        "frequency": {"unit": "Hz", "values": band}, "modal_damping_ratio": 0.02,
        "base_acceleration_spectral_density": {"unit": "m^2/s^3", "values": [1.0, 1.0]}})


def test_a_random_vibration_without_the_modes_of_its_direction_is_told():
    few, (found,) = told(shaker([1, 0, 0], 2, [20, 80]))
    assert few.response.natural_frequency[-1] > 80                        # the end of the band is covered: silent before
    assert found.code == "W-MODES-INCOMPLETE" and found.path == "physics.p.mode_count"
    many, none = told(shaker([1, 0, 0], 40, [20, 80]))
    assert not none and many.rms_stress.max() > 10 * few.rms_stress.max()


def test_modes_that_do_not_matter_are_not_told():
    """Two bending modes carry 4/5 of the mass, and the resonance inside the band is all of the answer."""
    few, none = told(shaker([0, 0, 1], 4, [20, 2000]))
    many, _ = told(shaker([0, 0, 1], 40, [20, 2000]))
    assert not none and few.rms_stress.max() == pytest.approx(many.rms_stress.max(), rel=0.02)


def quake(width, direction, count, combination, length=500, size=17):
    return document(STEEL, length, width, 50, size, {
        "type": "mechanics.response_spectrum3d", "excitation_direction": direction, "mode_count": count,
        "combination": combination, "zero_period_acceleration": "2 m/s^2",
        "design_spectrum": {"modal_damping_ratio": 0.05, "frequency": {"unit": "Hz", "values": [1, 1000, 3000, 1e7]},
                            "spectral_acceleration": {"unit": "m/s^2", "values": [10, 10, 2, 2]}}})


def test_a_zero_period_acceleration_does_not_hide_modes_on_the_plateau():
    data = quake(50, [1, 0, 0], 4, "cqc", 1500, 50)
    few, (found,) = told(data)
    many, _ = told(quake(50, [1, 0, 0], 40, "cqc", 1500, 50))
    assert found.code == "W-MODES-INCOMPLETE" and "zero_period_acceleration" in found.message
    assert many.base_shear[0] > 3 * few.base_shear[0]
    data["physics"]["p"]["accept"] = {"W-MODES-INCOMPLETE": "compared with 40 modes"}
    _again, (found,) = told(data)
    assert found.acknowledged == "compared with 40 modes"


def test_srss_of_a_square_bar_is_told_and_cqc_is_not():
    """The two bending modes of a square section peak together: at a corner their stresses add."""
    square, found = told(quake(50, [0, 1, 1], 12, "srss"))
    close, = [d for d in found if d.code == "W-CLOSE-MODES"]
    assert close.path == "physics.p.combination"
    other, found = told(quake(50, [0, 1, 1], 12, "cqc"))
    assert not [d for d in found if d.code == "W-CLOSE-MODES"]
    assert other.stress.max() > 1.05 * square.stress.max()


def test_rigid_modes_combined_as_unrelated_are_told():
    data = quake(30, [0, 0, 1], 8, "cqc", 200, 15)
    data["physics"]["p"]["design_spectrum"]["frequency"]["values"] = [1, 10, 33, 1e7]
    result, (found,) = told(data)
    assert found.code == "W-RIGID-MODES" and 'rigid_response: "lindley_yow"' in found.message
    static = 2 * result.response.all_mode_effective_mass
    assert result.base_shear[2] < 0.95 * static
    data["physics"]["p"]["rigid_response"] = "lindley_yow"
    result, none = told(data)
    assert not none and result.base_shear[2] == pytest.approx(static, rel=0.05)      # the mass at the clamp is coarse


def test_a_flat_end_without_a_zero_period_acceleration_asks_for_both_keys():
    data = quake(30, [0, 0, 1], 8, "cqc", 200, 15)
    entry = data["physics"]["p"]
    entry["design_spectrum"]["frequency"]["values"] = [1, 10, 33, 1e7]
    del entry["zero_period_acceleration"]
    _result, found = told(data)
    rigid, = [d for d in found if d.code == "W-RIGID-MODES"]
    assert "Give zero_period_acceleration and rigid_response" in rigid.message


def test_a_mode_partly_moving_with_the_base_is_told():
    """The spectrum comes down between the second and the third mode of a 500 mm bar, from only 1.3 times a0: the modes on
    the plateau move with the base for a0/Sa of their peaks. With the key set the only thing left to say is a missing mode."""
    data = quake(30, [0, 0, 1], 8, "cqc")
    entry = data["physics"]["p"]
    entry["design_spectrum"]["frequency"]["values"] = [1, 200, 300, 1e7]
    entry["design_spectrum"]["spectral_acceleration"]["values"] = [2.6, 2.6, 2, 2]
    result, (found,) = told(data)
    assert int((result.response.natural_frequency < 300).sum()) == 2 and found.code == "W-RIGID-MODES"
    entry["mode_count"] = 2
    _result, (found,) = told(data)
    assert found.code == "W-RIGID-MODES" and "below the peak" not in found.message
    entry["rigid_response"] = "lindley_yow"
    for count in (2, 8):
        entry["mode_count"] = count
        assert not told(data)[1]
    entry["mode_count"] = 1
    _result, (found,) = told(data)
    assert found.code == "W-MODES-INCOMPLETE" and "the next mode, at" in found.message


def test_one_mode_of_a_nearly_square_section_is_told():
    """Found in review (2026-12-24): the spectrum is down to 1.03 times a0 at the second bending mode, so the bound of the missing
    mass is small and nothing was said. The mode left out moves with the base, and so does most of the first one."""
    data = quake(62, [0, 1, 1], 1, "cqc", 1000, 17)
    entry = data["physics"]["p"]
    entry["supports"] = {"left": "fixed", "right": "fixed"}
    entry["design_spectrum"]["frequency"]["values"] = [1, 310, 328, 400, 1e7]
    entry["design_spectrum"]["spectral_acceleration"]["values"] = [2.4, 2.4, 2.08, 2, 2]
    one, (found,) = told(data)
    assert found.code == "W-RIGID-MODES"
    entry["rigid_response"] = "lindley_yow"
    with_it, none = told(data)
    entry["mode_count"] = 20
    many, _ = told(data)
    assert not none and with_it.base_shear[1:] == pytest.approx(many.base_shear[1:], rel=0.05)
    assert one.base_shear[2] < 0.85 * many.base_shear[2]


def test_the_modes_below_the_peak_are_named():
    """The first two modes of the 500 mm bar lie below the peak at 200 Hz."""
    data = quake(30, [0, 0, 1], 8, "cqc")
    spectrum = data["physics"]["p"]["design_spectrum"]
    spectrum["frequency"]["values"], spectrum["spectral_acceleration"]["values"] = [1, 200, 400, 1e7], [0.005, 3, 2, 2]
    result, found = told(data)
    rigid, = [d for d in found if d.code == "W-RIGID-MODES"]
    below = int((result.response.natural_frequency < 200).sum())
    assert below == 2 and 'It leaves the 2 modes below the peak to "cqc"' in rigid.message


COPPER = {"thermal_conductivity": "400 W/(m K)", "volumetric_heat_capacity": "3.4e6 J/(m^3 K)", "youngs_modulus": "120 GPa",
          "poisson_ratio": 0.34, "linear_expansion_coefficient": "17e-6 1/K", "fatigue_strength_coefficient": "500 MPa",
          "fatigue_strength_exponent": -0.12}


def heated(measure, stress_free):
    """A bar between rigid walls heated from 300 to 380 K: E alpha (T_free - T) along it and nothing else."""
    return document(COPPER, 40, 10, 10, 10, {
        "type": "mechanics.transient_thermoelastic3d", "initial_temperature": "300 K",
        "stress_free_temperature": f"{stress_free} K", "heat_source_density": "2.72e7 W/m^3",
        "heat_source_window": ["0 s", "10 s"]}, {"left": "roller", "right": "roller", "bottom": "roller", "z0": "roller"},
        study={"type": "transient", "time": {"unit": "s", "values": [0, 5, 10]}},
        results={"fatigue": {"periodic": True, "equivalent_stress_measure": measure, "mean_stress_correction": "none"}})


def test_a_reversed_stress_counted_by_its_largest_principal_is_told():
    read, (found,) = told(heated("maximum_principal", 340))
    assert found.code == "W-FATIGUE-SIGN" and found.path == "results.fatigue.equivalent_stress_measure"
    whole, none = told(heated("signed_von_mises", 340))
    life = 0.5 * (120e9 * 17e-6 * 40 / 500e6) ** (1 / -0.12)
    assert not none and whole.fatigue.repeats_to_failure.min() == pytest.approx(life, rel=1e-6)
    assert read.fatigue.repeats_to_failure.min() == pytest.approx(life * 2 ** (1 / 0.12), rel=1e-6)
    data = heated("maximum_principal", 340)
    data["physics"]["p"]["accept"] = {"W-FATIGUE-SIGN": "crack opening only"}
    assert told(data)[1][0].acknowledged == "crack opening only"


def test_a_stress_that_stays_tensile_is_not_told():
    for measure in ("maximum_principal", "signed_von_mises"):
        assert not told(heated(measure, 390))[1]
