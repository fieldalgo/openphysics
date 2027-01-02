"""The mesh check of ``thermal.transient3d`` at its last time: ``W-HEAT-RESOLUTION`` of ``thermal.steady3d`` on the last
step of backward Euler, the heat stored over it taken off the source (linear inside each tetrahedron)."""
import copy

import numpy as np
import pytest

import simcase

from simcase import heat_resolution3d

from test_heat_resolution3d import CHIP


def _transient(data, end=200.0, steps=20, capacity="2e6 J/(m^3 K)"):
    out = copy.deepcopy(data)
    heat = out["physics"]["heat"]
    heat.update({"type": "thermal.transient3d", "initial_temperature": "300 K"})
    for m in out["materials"].values():
        m["volumetric_heat_capacity"] = capacity
    out["study"] = {"type": "transient", "time": {"unit": "s", "values": [end * k / steps for k in range(steps + 1)]}}
    return out


def _run(data):
    return simcase.run(simcase.Document.from_dict(copy.deepcopy(data)), verbose=False)


def _found(result, code="W-HEAT-RESOLUTION"):
    return [d for d in result.doc.diagnostics if d.code == code]


@pytest.fixture(scope="module")
def chip():
    return _run(_transient(CHIP))


def test_a_coarse_chip_warns_at_its_last_time(chip):
    found = _found(chip)
    assert len(found) == 1 and found[0].path == "physics.heat"
    words = found[0].message
    assert words.startswith("at the last time only (t = 200 s; earlier times are not checked), quadratic elements on "
                            "this mesh move the temperature")
    assert "the highest temperature is" in words and "too low" in words


def test_the_check_changes_no_result(chip):
    off = _transient(CHIP)
    off["physics"]["heat"]["check_resolution"] = False
    quiet = _run(off)
    assert not _found(quiet)
    assert [d.code for d in _found(quiet, "I-HEAT-RESOLUTION-SKIPPED")] == ["I-HEAT-RESOLUTION-SKIPPED"]
    for name in ("temperature", "stored_heat", "heat_storage_rate"):
        assert np.array_equal(np.asarray(getattr(quiet, name)), np.asarray(getattr(chip, name))), name


def test_check_resolution_takes_true_or_false():
    wrong = _transient(CHIP)
    wrong["physics"]["heat"]["check_resolution"] = "no"
    with pytest.raises(simcase.DocumentError) as refused:
        _run(wrong)
    assert "check_resolution: expected true or false" in str(refused.value)


def test_a_run_still_warming_is_judged_on_its_last_step():
    early = _run(_transient(CHIP, end=2.0, steps=10))                  # far from steady: the stored heat is most of it
    found = _found(early)
    assert len(found) == 1 and found[0].message.startswith("at the last time only (t = 2 s; ")
    assert "W-SOURCE-RESOLUTION" not in [d.code for d in early.doc.diagnostics]     # not made for this kind


def test_the_initial_temperature_counts_among_the_given_ones(monkeypatch):
    seen = []
    original = heat_resolution3d.error_of
    monkeypatch.setattr(heat_resolution3d, "error_of", lambda *a: seen.append(a[2]) or original(*a))
    warmed = _transient(CHIP)
    del warmed["physics"]["heat"]["prescribed_temperature"]              # only an ambient above the initial 300 K
    warmed["physics"]["heat"]["convection"] = {"z0": {"heat_transfer_coefficient": "50 W/(m^2 K)",
                                                      "ambient_temperature": "340 K"}}
    _run(warmed)
    assert seen == [(300.0, 340.0)]                                    # without it the span would start at 340 K


def test_radiation_is_not_checked():
    hot = _transient(CHIP)
    hot["physics"]["heat"]["radiation"] = {"z1": {"emissivity": 0.8, "ambient_temperature": "300 K"}}
    skipped = _found(_run(hot), "I-HEAT-RESOLUTION-SKIPPED")
    assert len(skipped) == 1 and "radiation" in skipped[0].message


def test_one_temperature_all_through_is_quiet():
    still = _transient(CHIP)
    del still["physics"]["heat"]["heat_source_density"]
    codes = [d.code for d in _run(still).doc.diagnostics]
    assert "W-HEAT-RESOLUTION" not in codes and "W-SOURCE-RESOLUTION" not in codes


def test_a_coupled_source_is_not_checked_and_says_so():
    result = simcase.run(simcase.Document.load("examples/simcase/multiphysics_current_pulse3d.json"), verbose=False)
    skipped = [d for d in result.doc.diagnostics if d.code == "I-HEAT-RESOLUTION-SKIPPED"]
    assert len(skipped) == 1 and "brought in by a multiphysics coupling" in skipped[0].message
    assert "W-HEAT-RESOLUTION" not in [d.code for d in result.doc.diagnostics]
