# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""The backstop of the transient 3D kinds (simcase.transient_checks.check_transient_result).

A result is refused, before it is returned, when any solved temperature is
- not finite (NaN or infinite): E-CONTRACT at physics.<name>;
- at or below 0 K: E-TEMPERATURE-NONPOSITIVE at physics.<name>, the registry's "A solved temperature is
  at or below 0 K.".
The order is: not finite first, then not positive. The message gives the value (for the second), the
time and the node position, and says what to change.

An independent review found a bar insulated except for a flux into z0, solved in one backward-Euler
interval of 1e15 s (about 5e13 times its storage time), returned near -3.8e15 K with no refusal. Which
way the lost digits fall depends on the BLAS kernel (OpenBLAS's Haswell kernel returns about +6.0e16 K),
so that document is not a test of this check; the document case here is heat leaving an insulated bar,
whose temperature truly falls below 0 K in the linear model.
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
