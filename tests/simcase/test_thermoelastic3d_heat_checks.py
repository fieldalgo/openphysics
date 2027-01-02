"""The steady heat checks of ``thermal.steady3d`` on the heat solve of ``mechanics.thermoelastic3d``: the stress comes from
that temperature, so a run says when its temperature is off, with the same words and limits."""
import copy

import numpy as np
import pytest

import simcase

from test_heat_resolution3d import CHIP, FINS


def _thermoelastic(data):
    out = copy.deepcopy(data)
    heat = out["physics"]["heat"]
    heat.update({"type": "mechanics.thermoelastic3d", "stress_free_temperature": "300 K", "supports": {"z0": "fixed"}})
    for m in out["materials"].values():
        m.update({"youngs_modulus": "70 GPa", "poisson_ratio": 0.3, "linear_expansion_coefficient": "12 ppm/K"})
    return out


def _run(data):
    return simcase.run(simcase.Document.from_dict(copy.deepcopy(data)), verbose=False)


def _found(result, code="W-HEAT-RESOLUTION"):
    return [d for d in result.doc.diagnostics if d.code == code]


@pytest.fixture(scope="module")
def chip():
    return _run(_thermoelastic(CHIP))


def test_a_coarse_chip_warns_as_the_steady_kind_does(chip):
    steady = _found(_run(CHIP))
    found = _found(chip)
    assert len(found) == 1 and found[0].path == "physics.heat"
    assert found[0].message == steady[0].message                      # the same heat problem, the same sentence
    assert "highest temperature is 14.3 % of the span too low" in found[0].message


def test_a_region_off_while_both_ends_are_held_warns():
    found = _found(_run(_thermoelastic(FINS)))
    assert len(found) == 1
    assert "while both ends of the whole model are within 3.5 %" in found[0].message


def test_the_checks_change_no_result(chip):
    off = _thermoelastic(CHIP)
    off["physics"]["heat"]["check_resolution"] = False
    quiet = _run(off)
    assert not _found(quiet)
    for name in ("temperature", "displacement", "stress", "von_mises_stress"):
        assert np.array_equal(np.asarray(getattr(quiet, name)), np.asarray(getattr(chip, name))), name


def test_check_resolution_false_leaves_one_line():
    off = _thermoelastic(CHIP)
    off["physics"]["heat"]["check_resolution"] = False
    found = _found(_run(off), "I-HEAT-RESOLUTION-SKIPPED")
    assert len(found) == 1 and "check_resolution is false" in found[0].message


def test_check_resolution_takes_true_or_false():
    wrong = _thermoelastic(CHIP)
    wrong["physics"]["heat"]["check_resolution"] = "no"
    with pytest.raises(simcase.DocumentError) as refused:
        _run(wrong)
    assert "check_resolution" in str(refused.value)


def test_quadratic_elements_are_not_checked():
    p2 = _thermoelastic(CHIP)
    p2["physics"]["heat"]["element_order"] = 2
    codes = [d.code for d in _run(p2).doc.diagnostics]
    assert "W-HEAT-RESOLUTION" not in codes and "I-HEAT-RESOLUTION-SKIPPED" not in codes
