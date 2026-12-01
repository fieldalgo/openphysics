# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The backstop of the transient 3D kinds (simcase.transient_checks.check_transient_result).

A result is refused, before it is returned, when any solved temperature is
- not finite (NaN or infinite): E-CONTRACT at physics.<name>;
- at or below 0 K: E-TEMPERATURE-NONPOSITIVE at physics.<name>, the registry's "A solved temperature is
  at or below 0 K.".
The order is: not finite first, then not positive. The message gives the value (for the second), the
time and the node position, and says what to change.

A bar insulated except for a flux into z0, solved in one backward-Euler interval of 1e15 s (about 5e13
times its storage time), was returned near -3.8e15 K with no refusal. Which way the lost digits fall
depends on the BLAS kernel (OpenBLAS's Haswell kernel returns about +6.0e16 K), so that document is not a
test of this check; the document case here is heat leaving an insulated bar, whose temperature truly falls
below 0 K in the linear model.
"""

import numpy as np
import pytest

import simcase
from simcase import Document, DocumentError, run
from simcase.transient_checks import check_transient_result

from test_thermal_transient3d import _bar

POSITIONS = np.array([[0.0, 0.0, 0.0], [0.05, 0.0, 0.0], [0.0, 0.05, 0.0], [0.0, 0.0, 0.2]])
TIME = np.array([0.0, 1.0, 2.0])


def _flux_bar(t_end):
    data = _bar()
    p = data["physics"]["heat"]
    for key in ("heat_source_density", "heat_source_window", "prescribed_temperature"):
        p.pop(key)
    p["inward_heat_flux"] = {"z0": "1e3 W/m^2"}
    data["study"]["time"]["values"] = [0, t_end]
    return data


def test_heat_leaving_an_insulated_body_for_long_enough_is_refused_below_0_k():
    """1e3 W/m^2 leaves the insulated bar through z0 for 1000 s. The linear model's mean temperature is
    exactly 300 - q t / (C L) = -4700 K. The solve is accurate here; the result is not physical."""
    data = _flux_bar(1e3)
    data["physics"]["heat"]["inward_heat_flux"] = {"z0": "-1e3 W/m^2"}
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(data), verbose=False)
    assert (err.value.code, err.value.path) == ("E-TEMPERATURE-NONPOSITIVE", "physics.heat")
    message = err.value.diagnostics[0].message
    assert message.startswith("the solved temperature falls to -47")
    assert " K at t = 1000 s, at (" in message and ") m; " in message
    assert message.endswith("check the heat leaving the body; with no heat sink, use shorter intervals between "
                            "study times.")


def test_the_same_bar_on_a_shorter_interval_is_accepted():
    result = run(Document.from_dict(_flux_bar(1e3)), verbose=False)
    assert float(np.min(result.solution.temperature)) > 0.0


def test_a_temperature_below_0_k_at_any_time_is_refused_with_its_time_and_place():
    temperature = np.full((3, 4), 300.0)
    temperature[1, 2] = -1.5
    with pytest.raises(DocumentError) as err:
        check_transient_result("heat", TIME, temperature, POSITIONS)
    assert (err.value.code, err.value.path) == ("E-TEMPERATURE-NONPOSITIVE", "physics.heat")
    assert err.value.diagnostics[0].message == (
        "the solved temperature falls to -1.5 K at t = 1 s, at (0, 0.05, 0) m; check the heat leaving the body; "
        "with no heat sink, use shorter intervals between study times.")


def test_exactly_0_k_is_refused():
    temperature = np.full((3, 4), 300.0)
    temperature[2, 0] = 0.0
    with pytest.raises(DocumentError) as err:
        check_transient_result("heat", TIME, temperature, POSITIONS)
    assert err.value.code == "E-TEMPERATURE-NONPOSITIVE"
    assert "falls to 0 K at t = 2 s, at (0, 0, 0) m" in err.value.diagnostics[0].message


@pytest.mark.parametrize("bad", [np.nan, np.inf, -np.inf])
def test_a_temperature_that_is_not_finite_is_refused_first(bad):
    temperature = np.full((3, 4), 300.0)
    temperature[1, 0] = -5.0                       # also below 0 K, at an earlier node: not finite wins
    temperature[2, 3] = bad
    with pytest.raises(DocumentError) as err:
        check_transient_result("heat", TIME, temperature, POSITIONS)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.heat")
    assert str(err.value) == ("physics.heat: the solved temperature is not finite at t = 2 s, at (0, 0, 0.2) m; "
                              "use shorter intervals between study times or check the inputs.")


def test_a_result_with_every_temperature_above_0_k_passes():
    assert check_transient_result("heat", TIME, np.full((3, 4), 1e-300), POSITIONS) is None


def test_the_code_s_registry_sentence_is_the_condition():
    from physmat.units import DIAGNOSTIC_CODES
    assert DIAGNOSTIC_CODES["E-TEMPERATURE-NONPOSITIVE"]["en"] == "A solved temperature is at or below 0 K."
    assert simcase.transient_checks.check_transient_result is check_transient_result


# ----------------------------------------------------------------------------- (b) the level-error bound

from simcase.transient_checks import BALANCE_BOUND                    # noqa: E402


def test_the_bound_is_one_in_a_million():
    assert BALANCE_BOUND == 1e-6


def test_one_very_long_interval_without_a_heat_sink_is_refused_at_its_interval():
    """The no-sink bar at t = 1e12 s: e / T_max is 1.0e-3 (2.4e-3 with OpenBLAS's Haswell kernel), at
    least 1000 times the bound; the temperature stays above 0 K, so the backstop alone returns it."""
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(_flux_bar(1e12)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "study.time")
    message = str(err.value)
    assert message.startswith("study.time: on the interval from 0 s to 1e+12 s the energy balance leaves an error "
                              "of the temperature level of ")
    assert " K, more than the limit of " in message
    assert message.endswith(" K (1e-06 of the largest temperature); the solve cannot keep its digits on this "
                            "interval. Use shorter intervals between study times, or check the material values "
                            "(thermal conductivity, heat capacity).")
    error, limit = (float(x) for x in message.split("level of ")[1].split(" K (")[0].split(" K, more than the limit of "))
    assert error >= 100 * limit


def test_the_same_bar_on_a_long_but_safe_interval_is_accepted():
    """At t = 1e6 s e / T_max is 1.2e-9 (5.0e-10 Haswell), at least 800 times below the bound."""
    result = run(Document.from_dict(_flux_bar(1e6)), verbose=False)
    assert result.summary()["relative_conservation_residual"]["values"][0] < 1e-8


def test_the_same_long_interval_with_a_heat_sink_is_accepted():
    """With convection on z1 the level is held: e / T_max stays at 1e-14 for every interval up to 1e15 s."""
    data = _flux_bar(1e15)
    data["physics"]["heat"]["convection"] = {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)",
                                                    "ambient_temperature": "300 K"}}
    result = run(Document.from_dict(data), verbose=False)
    assert float(np.max(result.solution.temperature)) == pytest.approx(450.0, rel=1e-9)


def test_the_balance_check_follows_the_temperature_checks_and_names_the_worst_interval():
    temperature = np.full((3, 4), 300.0)
    imbalance = np.array([1e-9, 3e-6])                # W
    level_rate = np.array([1.0, 1.0])                 # W/K: errors 1e-9 K and 3e-6 K; limit 1e-6 * 300 = 3e-4 K
    assert check_transient_result("heat", TIME, temperature, POSITIONS, imbalance=imbalance,
                                  level_rate=level_rate) is None
    with pytest.raises(DocumentError) as err:
        check_transient_result("heat", TIME, temperature, POSITIONS, imbalance=np.array([1e-9, 3e-3]),
                               level_rate=level_rate)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "study.time")
    assert str(err.value) == ("study.time: on the interval from 1 s to 2 s the energy balance leaves an error of the "
                              "temperature level of 0.003 K, more than the limit of 0.0003 K (1e-06 of the largest "
                              "temperature); the solve cannot keep its digits on this interval. Use shorter "
                              "intervals between study times, or check the material values (thermal conductivity, "
                              "heat capacity).")
    temperature[2, 1] = -1.0
    with pytest.raises(DocumentError) as err:
        check_transient_result("heat", TIME, temperature, POSITIONS, imbalance=np.array([1e-9, 3e-3]),
                               level_rate=level_rate)
    assert err.value.code == "E-TEMPERATURE-NONPOSITIVE"


def test_a_flux_bar_over_one_1e15_s_interval_is_refused_whichever_way_the_digits_fall():
    """The default kernels return about -3.8e15 K (the backstop refuses it first); OpenBLAS's Haswell
    kernel about +6.0e16 K (positive, so the level-error check refuses it: e / T_max is 0.92)."""
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(_flux_bar(1e15)), verbose=False)
    assert (err.value.code, err.value.path) in {("E-TEMPERATURE-NONPOSITIVE", "physics.heat"),
                                                ("E-CONTRACT", "study.time")}


# ----------------------------------------------------------------------------- the bound, pinned without a solve

@pytest.mark.parametrize("error, refused", [(2.97e-4, False), (3.03e-4, True)])
def test_the_bound_is_pinned_on_a_synthetic_ledger(error, refused):
    """Literal numbers, no solve: every temperature is 300 K and the level rate 1 W/K, so the level error in K
    is the imbalance in W and the limit is 1e-6 x 300 K = 3e-4 K. 2.97e-4 K (0.99 of the limit) is
    accepted, 3.03e-4 K (1.01 of it) refused. BALANCE_BOUND = 1e-5 accepts the second; 1e-8 refuses the
    first."""
    temperature = np.full((2, 4), 300.0)
    keys = dict(imbalance=np.array([error]), level_rate=np.array([1.0]))
    if not refused:
        assert check_transient_result("heat", np.array([0.0, 1.0]), temperature, POSITIONS, **keys) is None
        return
    with pytest.raises(DocumentError) as err:
        check_transient_result("heat", np.array([0.0, 1.0]), temperature, POSITIONS, **keys)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "study.time")
    assert "more than the limit of 0.0003 K (1e-06 of the largest temperature)" in str(err.value)


def test_an_error_exactly_at_the_bound_is_accepted():
    """Strictly greater refuses: the error equal to BALANCE_BOUND x T_max (computed as the code computes it)."""
    temperature = np.full((2, 4), 300.0)
    keys = dict(imbalance=np.array([BALANCE_BOUND * 300.0]), level_rate=np.array([1.0]))
    assert check_transient_result("heat", np.array([0.0, 1.0]), temperature, POSITIONS, **keys) is None


def test_the_page_quotes_the_bound_formatted_from_the_constant():
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    words = f"({format(BALANCE_BOUND, '.6g')} of the largest temperature)"
    for page in ("docs/packages/simcase/thermal_transient3d.md",
                 "docs/locales/ko/pages/packages/simcase/thermal_transient3d.md"):
        assert words in (root / page).read_text(encoding="utf-8"), page


# ----------------------------------------------------------------------------- very large conductivity

def _hot_bar(k, t):
    """The heater bar insulated all round, 1000 W/m^3 everywhere and C = 1000 J/(m^3 K): exactly 300 + t K."""
    data = _bar()
    p = data["physics"]["heat"]
    for key in ("prescribed_temperature", "heat_source_window"):
        p.pop(key)
    p["heat_source_density"] = "1000 W/m^3"
    data["materials"]["bar"]["thermal_conductivity"] = f"{k} W/(m K)"
    data["study"]["time"]["values"] = [0, t]
    return data


@pytest.mark.parametrize("k", ["1e20", "1e300"])
def test_a_conductance_that_swamps_the_capacity_over_0_5_s_is_refused(k):
    """The rise of 0.5 K is lost (300.00003 or 300 K returned); e / T_max reads 1.7e-3 on every setting."""
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(_hot_bar(k, 0.5)), verbose=False)
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "study.time")


def test_k_1e20_over_1e_9_s_is_accepted_and_right():
    """Error 1.1e-13 K (default) and 5.7e-14 K (Haswell) against an exact rise of 1e-9 K."""
    result = run(Document.from_dict(_hot_bar("1e20", 1e-9)), verbose=False)
    error = float(np.max(np.abs(np.asarray(result.solution.temperature)[-1] - (300.0 + 1e-9))))
    assert error <= 1e-11                              # 88x the worst setting's error (1.1e-13 K)


def test_k_1e300_over_1e_9_s_returns_with_the_rise_lost_a_documented_limit():
    """A known limit, pinned: the capacity term (C V / dt) is below the rounding of the conductance term and
    the body has no fixed temperature or convection, so the 1e-9 K rise is lost while the level error
    (1e-9 K, 3.3e-12 of 300 K) is far under the bound. A later detection must move this test and the
    Limitations text together."""
    result = run(Document.from_dict(_hot_bar("1e300", 1e-9)), verbose=False)
    rise = float(np.max(np.asarray(result.solution.temperature)[-1])) - 300.0
    assert rise < 0.5e-9


# ----------------------------------------------------------------------------- what each part of the check uses

def test_a_fixed_face_holds_the_level_over_one_1e15_s_interval():
    """The bar fixed at 300 K on z0 and heated by 1000 W/m^3, over one interval of 1e15 s: the free capacity over
    the step is about 1e-15 of the conduction to the fixed face, so the level rate is that conduction. The result
    is accepted and is thermal.steady3d's on the same mesh (about 310 K at z1, 300 K + Q L^2 / (2 k)). Without
    the coupling term the same imbalance would read as a level error of about 5e-2 of T_max."""
    data = _bar()
    physics = data["physics"]["heat"]
    physics.pop("heat_source_window")
    physics["prescribed_temperature"] = {"z0": "300 K"}
    data["study"]["time"]["values"] = [0, 1e15]
    result = run(Document.from_dict(data), verbose=False)
    steady = {k: v for k, v in data.items() if k != "study"}
    steady["materials"] = {"bar": {"thermal_conductivity": "2 W/(m K)"}}
    steady["physics"] = {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                                  "heat_source_density": "1000 W/m^3"}}
    reference = run(Document.from_dict(steady), verbose=False)
    assert np.array_equal(result.mesh.nodes, reference.mesh.nodes)
    assert np.allclose(result.solution.temperature[-1], reference.solution.temperature, rtol=1e-9, atol=0)


def test_the_level_rate_is_each_interval_s_capacity_over_its_own_step_plus_convection_plus_coupling(monkeypatch):
    """Unequal steps, a fixed face and a convection face: the rate the check receives is, per interval,
    free capacity / dt_k + convection + coupling from galerkin's uniform_shift_terms."""
    import simcase.transient_checks as tc
    from galerkin.transient_heat3d import uniform_shift_terms
    seen = {}
    original = tc.check_transient_result

    def spy(*args, level_rate=None, **kwargs):
        seen["rate"] = np.asarray(level_rate)
        return original(*args, level_rate=level_rate, **kwargs)
    monkeypatch.setattr(tc, "check_transient_result", spy)
    data = _bar()
    physics = data["physics"]["heat"]
    physics.pop("heat_source_window")
    physics["prescribed_temperature"] = {"z0": "300 K"}
    physics["convection"] = {"z1": {"heat_transfer_coefficient": "20 W/(m^2 K)", "ambient_temperature": "300 K"}}
    times = [0.0, 1.0, 3.0, 7.0]
    data["study"]["time"]["values"] = times
    result = run(Document.from_dict(data), verbose=False)
    capacity, convection, coupling = uniform_shift_terms(result.mesh, **{
        k: result.inputs[k] for k in ("thermal_conductivity", "volumetric_heat_capacity", "prescribed_temperature",
                                      "convection")})
    assert convection > 0 and coupling > 0
    assert np.array_equal(seen["rate"], capacity / np.diff(times) + convection + coupling)


def test_the_limit_uses_the_largest_temperature_at_any_time():
    """The largest temperature, 1000 K, is at the first time; at the last every node is 300 K. 5e-4 K is
    accepted against 1e-6 x 1000 K, though it is more than 1e-6 x 300 K."""
    temperature = np.array([[1000.0, 300.0, 300.0, 300.0], [300.0] * 4])
    check_transient_result("heat", TIME[:2], temperature, POSITIONS, imbalance=np.array([5e-4]),
                           level_rate=np.array([1.0]))


def test_the_limit_uses_the_largest_temperature_not_the_mean():
    """One node at 3000 K, three at 300 K (mean 975 K): 2e-3 K is accepted against 1e-6 x 3000 K, though it
    is more than 1e-6 x 975 K."""
    temperature = np.array([[300.0, 300.0, 300.0, 3000.0]] * 2)
    check_transient_result("heat", TIME[:2], temperature, POSITIONS, imbalance=np.array([2e-3]),
                           level_rate=np.array([1.0]))


def test_an_interval_with_no_positive_level_rate_has_no_level_error():
    """A rate of 0 or below cannot come from a solve (the free capacity is positive); the check reads such an
    interval as no level error, whatever its imbalance."""
    temperature = np.full((3, 4), 300.0)
    check_transient_result("heat", TIME, temperature, POSITIONS, imbalance=np.array([1.0, 1.0]),
                           level_rate=np.array([0.0, -1.0]))


def test_the_first_value_that_is_not_finite_is_named():
    """Two values that are not finite at t = 1 s, at the second and the fourth node: the message names the
    second node's position, (0.05, 0, 0) m."""
    temperature = np.full((3, 4), 300.0)
    temperature[1, 1] = np.nan
    temperature[1, 3] = np.inf
    with pytest.raises(DocumentError) as err:
        check_transient_result("heat", TIME, temperature, POSITIONS)
    assert "at t = 1 s, at (0.05, 0, 0) m;" in str(err.value)
