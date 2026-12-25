# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.lithium_ion: the radial mesh's error estimate (docs/packages/galerkin/lithium_ion.md, "Radial
estimate").

R0 (the estimate never changes the solution) on two small cases; a case whose estimate warns for the voltage (W1),
with its true radial error against n_r = 80 and 160 on the same x mesh and steps (R2a, R2c); the interior estimate,
reported without a warning; the injections r1 (the auxiliary mesh equal to the solution's: no estimate) and r7 (the
auxiliary particle fed back into the solution); R4 on the documentation example. The judging and held-out cases
were run once outside the test suite; their numbers are on the page.
"""
import warnings

import numpy as np
import pytest

import lithium_ion_cases as lc
from galerkin import lithium_ion as li

from test_lithium_ion_step_estimate import DOC_EXAMPLE

FIELDS = ("time", "cell_voltage", "concentration", "electric_potential", "electrode_potential",
          "particle_surface_concentration", "interfacial_current_density", "exchange_current_density",
          "overpotential", "open_circuit_potential", "relative_charge_balance", "relative_species_balance",
          "voltage_step_error_estimate")


def run(current, nr, times, m=1, **kw):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        kw.setdefault("radial_error_estimate", True)
        r = lc.run(current=current, times=times, m=m, nr=nr, **kw)
    return r, [str(w.message) for w in caught if w.category is li.RadialMeshWarning]


def largest_difference(a, b):
    out = 0.0
    for name in FIELDS:
        x, y = np.asarray(getattr(a, name)), np.asarray(getattr(b, name))
        assert x.shape == y.shape, name
        ok = np.isfinite(x)
        assert np.array_equal(ok, np.isfinite(y)), name
        out = max(out, float(np.max(np.abs(x[ok] - y[ok]), initial=0.0)))
    for name in ("negative", "positive"):
        out = max(out, float(np.abs(a.particle_concentration[name] - b.particle_concentration[name]).max()))
    return out


W1_CASE = (lc.ONE_C, 2, lc.graded(1e-3, 1.2, 5.0, 5.0, 60.0))
INTERIOR_CASE = (5 * lc.ONE_C, 3, lc.graded(1e-3, 1.2, 1.0, 1.0, 120.0))


@pytest.mark.parametrize("case", [W1_CASE, (lc.ONE_C, 10, lc.graded(1e-3, 1.2, 5.0, 5.0, 300.0))])
def test_r0_the_estimate_leaves_the_solution_unchanged(case):
    on, _ = run(*case)
    off, _ = run(*case, radial_error_estimate=False)
    d = largest_difference(on, off)
    print(f"R0: largest difference with and without the estimate {d}")
    assert d == 0.0
    assert off.radial_voltage_error_estimate is None and off.radial_concentration_error_estimate is None


def true_voltage_error(case):
    """|V(n_r) - R| over the common steps, R = V160 + (V160 - V80)/3 on the same x mesh and steps."""
    current, nr, times = case
    v = {n: run(current, n, times, radial_error_estimate=False)[0] for n in (nr, 80, 160)}
    ref = v[160].cell_voltage + (v[160].cell_voltage - v[80].cell_voltage) / 3.0
    return float(np.abs(v[nr].cell_voltage - ref).max())


def test_w1_a_coarse_radial_mesh_warns_for_the_voltage_and_r1_removes_the_warning(monkeypatch):
    r, words = run(*W1_CASE)
    true = true_voltage_error(W1_CASE)
    ratio = r.radial_voltage_error_estimate / true
    print(f"W1 case (1C, n_r 2, level 1, to 60 s): estimate {r.radial_voltage_error_estimate * 1e3:.3g} mV, true "
          f"{true * 1e3:.3g} mV, effectivity {ratio:.3g}; words {words}")
    assert true > li.RADIAL_VOLTAGE_LIMIT and words and "cell voltage" in words[0]     # R2a
    assert "about half (early in the run) to a quarter (later)" in words[0] and "(4, 4)" in words[0]
    assert 0.33 <= ratio <= 3.0                                                          # R2c
    monkeypatch.setattr(li, "_radial_auxiliary_elements", lambda nr: nr)                 # r1: no estimate
    r1, words1 = run(*W1_CASE)
    print(f"r1: estimate {r1.radial_voltage_error_estimate}, words {words1}")
    assert not words1                                                                    # caught by R2a


def test_the_interior_estimate_is_reported_without_a_warning():
    # W2 (1 % of c_max inside a particle) is not raised: no judging case at usual settings (n_r >= 10, 2C or less)
    # reached it, the registered rule for dropping it; the interior estimate is in the fields and the summary
    r, words = run(*INTERIOR_CASE)
    c = r.radial_concentration_error_estimate
    print(f"interior (5C, n_r 3, level 1, to 120 s): {c['negative']['interior']:.4g} and "
          f"{c['positive']['interior']:.4g} mol/m^3; words {words}")
    assert c["negative"]["interior"] > 0.01 * lc.NEG["maximum_concentration"]
    assert not [w for w in words if "inside" in w] and "inside" in r.summary()


def test_r7_an_estimate_fed_back_into_the_solution_is_caught_by_r0(monkeypatch):
    off, _ = run(*W1_CASE, radial_error_estimate=False)
    monkeypatch.setattr(li, "_RADIAL_FEEDBACK", True)
    on, _ = run(*W1_CASE)
    d = largest_difference(on, off)
    print(f"r7: largest difference {d:.3g}")
    assert d > 0.0


def test_r4_the_documentation_example_gives_no_radial_warning():
    scope = {}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        exec(DOC_EXAMPLE, scope)
    r = scope["result"]
    print(f"R4 documentation example: radial voltage estimate {r.radial_voltage_error_estimate * 1e3:.3g} mV")
    assert not [w for w in caught if w.category is li.RadialMeshWarning]


def test_the_estimate_is_reported_and_refuses_a_non_bool_switch():
    r, _ = run(lc.ONE_C, 10, lc.graded(1e-3, 1.2, 5.0, 5.0, 60.0))
    assert "radial estimate (radial_elements (10, 10))" in r.summary()
    assert set(r.radial_concentration_error_estimate) == {"negative", "positive"}
    with pytest.raises(TypeError, match="radial_error_estimate"):
        lc.run(times=[0.0, 1.0], radial_error_estimate="yes")
