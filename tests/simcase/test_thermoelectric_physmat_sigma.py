# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A local material's ``electrical_conductivity`` written as ``"physmat:<record>"`` in the thermoelectric kinds
(thermoelectric.steady3d and thermoelectric.transient3d).

The record is read as physmat gives it: the resistivity 1/sigma linear between the printed points, sigma its
reciprocal, nothing extrapolated. It is the model the Joule kinds hand to their engine. A table typed in the
document, a thermal conductivity record and a Seebeck table stay linear between their points.

Checks registered before the fix (never loosened):

- E1: for each of physmat's three sigma(T) records, the model the steady and the transient kind hand to galerkin
  equals, bit for bit on a probe (every point, every midpoint, 3001 even temperatures over the range, 450 K), the
  model joule.steady3d hands to its engine for the same electrical_conductivity entry, and physmat's own
  evaluation. Copper at 450 K is 36416605.97232337 S/m. The runaway check and the result hold that same object.
- E2: its derivative equals the Joule kinds' bit for bit (one call on the same probe), agrees with a central
  difference inside the intervals (relative 1e-6) and is, at a point, the slope of the interval to its right (at
  the last point, the last interval).
- E3: a copper bar, 1 mm by 1 mm by 10 mm, V = 0.05508613944197478 V between its ends, both at 300 K, insulated
  sides, k = 400 W/(m K), Seebeck coefficient 0: k T'' + J^2 rho(T) = 0 with J the same along the bar and
  int J rho dz = V. The reference is written here with physmat's own evaluation:
  - the maximum from the first integral, int_{T0}^{Tmax} rho dT = V^2 / (8 k) (rho is linear between the points,
    so the integral is exact);
  - the profile from that maximum outwards as an initial-value problem, with J found so that the end is at T0.
  - Its own error: two tolerances and step limits agree to 1e-7 K; the voltage it implies, 2 J int rho dz over half the bar, is V
    to 1e-10; solve_bvp on the whole bar at tol 1e-6 agrees to 1e-6 K.
  - Pinned before the engine run: T_max = 350.06183870259395 K. Sigma linear between the points would give
    350.30575595346147 K, 0.2439 K higher: 4.9 times the gate, so the gate tells the two laws apart.
  - Gate: nodal maximum error <= 1e-3 (T_max - T0) = 0.0501 K at h = 0.625 mm. The error at h = 1.25 mm and the
    observed order are reported.
- E3b: with no Seebeck effect the kind solves joule.steady3d's problem: on the same mesh (h = 1.25 mm) and the same
  electrical_conductivity entry the temperatures agree to 1e-6 K, at 0.05508613944197478 V and at 0.08 V.
- E3c: the bar with a given current, 300 A. The reference is the same initial-value problem with J given and
  T_max found so that the end is at T0; pinned before the engine run, T_max = 357.6096550747702 K (sigma linear
  between the points: 357.39683081592676 K, lower: at a given current that reading was too cold, at a given
  voltage too hot). Gate: nodal maximum error <= 1e-3 (T_max - T0) = 0.0576 K at h = 0.3125 mm; a given current
  needs the finer mesh (measured before the fix against the law it used: -0.082 K at 0.625 mm, -0.021 K at
  0.3125 mm).
- E3d: 450 A, pinned T_max = 469.3992215071851 K (sigma linear between the points: 466.13633476761305 K, 3.26 K
  lower). The maxima at h = 0.625 mm and 0.3125 mm, extrapolated at second order, are within
  1e-3 (T_max - T0) = 0.169 K of it.
- E4: the transient kind hands the same model (E1, E2); a run of 24 intervals to 3 s at h = 0.625 mm ends within
  the E3 gate of the E3 reference and within 1e-3 K of the steady result on the same mesh.
- E5: a typed sigma(T) table, a thermal conductivity record ("physmat:copper_vs_temperature") and a typed Seebeck
  table are handed linear between their points, bit for bit numpy.interp of their values; so they are in a
  document that also holds a sigma(T) record, in another material.
- E8: a start outside the record's range is refused before the solve and a solve that leaves it at the property,
  both E-OUTSIDE-VALID, naming the range.
"""
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.steady_joule_heat3d  # noqa: E402
import galerkin.thermoelectric3d  # noqa: E402
import galerkin.transient_thermoelectric3d  # noqa: E402
from scipy.integrate import quad, solve_bvp, solve_ivp  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

import physmat  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402

RECORDS = ("copper_vs_temperature", "aluminum_vs_temperature", "tungsten_vs_temperature")
CU = "physmat:copper_vs_temperature"
K, LENGTH, T0, VOLTS = 400.0, 0.010, 300.0, 0.05508613944197478
TMAX = 350.06183870259395                      # pinned before the engine run (the closed form below)
TMAX_SIGMA_LINEAR = 350.30575595346147         # what sigma linear between the points would give
TMAX_300_A, TMAX_300_A_SIGMA_LINEAR = 357.6096550747702, 357.39683081592676      # E3c, pinned the same way
TMAX_450_A, TMAX_450_A_SIGMA_LINEAR = 469.3992215071851, 466.13633476761305      # E3d
AREA = 1e-6                                    # m^2
TYPED_SIGMA, TYPED_K = [6.9e7, 5.8e7, 4.9e7, 4.3e7, 3.8e7, 3.4e7], [410.0, 400.0, 395.0, 392.0, 389.0, 386.0]
TYPED_SEEBECK = [1.2, 1.8, 2.4, 2.9, 3.4, 3.9]                                   # uV/K
TYPED_AXIS = np.array([250.0, 300.0, 350.0, 400.0, 450.0, 500.0])
STEADY, TRANSIENT = "thermoelectric.steady3d", "thermoelectric.transient3d"


def physmat_sigma(record):
    return physmat.material(record).properties["electrical_conductivity"].value


def points(record):
    table = physmat_sigma(record)
    return np.asarray(table.temperature, dtype=float), np.asarray(table.values, dtype=float)


def probe(record):
    t, _s = points(record)
    return np.concatenate([t, (t[:-1] + t[1:]) / 2, np.linspace(t[0], t[-1], 3001), [450.0]])


def typed(unit, values):
    return {"model": "temperature_table", "temperature": {"unit": "K", "values": [250, 300, 350, 400, 450, 500]},
            "values": {"unit": unit, "values": values}}


def bar(sigma=CU, kind=STEADY, size="1.25 mm", volts=f"{VOLTS!r} V", t0="300 K", k="400 W/(m K)",
        seebeck="0 V/K"):
    material = {"electrical_conductivity": sigma, "thermal_conductivity": k}
    if kind != "joule.steady3d":
        material["seebeck_coefficient"] = seebeck
    doc = {"openphysics": "0.3", "name": "bar",
           "geometry": {"version": 1, "components": {"c": {
               "dimension": "3d", "length_unit": "mm",
               "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 10},
               "background": {"material": None},
               "features": [{"name": "stack", "type": "layers", "z0": 0,
                             "layers": [{"name": "rod", "thickness": 10, "material": "m"}]}]}}},
           "materials": {"m": material},
           "physics": {"p": {"type": kind, "prescribed_electric_potential": {"z0": volts, "z1": "0 V"},
                             "prescribed_temperature": {"z0": t0, "z1": t0}, "initial_temperature": t0,
                             "iteration": {"temperature_tolerance": "1e-9 K"}}},
           "mesh": {"element_size": size}}
    if kind == TRANSIENT:
        material["volumetric_heat_capacity"] = "3.45e6 J/(m^3 K)"
        doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.5, 1, 2]}}
    return doc


def driven(amperes, size="1.25 mm"):
    """The bar with a current through it in place of a voltage across it."""
    doc = bar(size=size)
    doc["physics"]["p"]["prescribed_electric_potential"] = {"z1": "0 V"}
    doc["physics"]["p"]["inward_current"] = {"z0": f"{amperes} A"}
    return doc


def two_materials(kind):
    """Half the bar of copper by physmat's records, half of a material with typed tables of all three properties."""
    doc = bar(CU, kind, k=CU)
    doc["geometry"]["components"]["c"]["features"][0]["layers"] = [
        {"name": "lead", "thickness": 5, "material": "m"}, {"name": "leg", "thickness": 5, "material": "typed"}]
    doc["materials"]["typed"] = {"electrical_conductivity": typed("S/m", TYPED_SIGMA),
                                 "thermal_conductivity": typed("W/(m K)", TYPED_K),
                                 "seebeck_coefficient": typed("uV/K", TYPED_SEEBECK)}
    if kind == TRANSIENT:
        doc["materials"]["typed"]["volumetric_heat_capacity"] = "3.45e6 J/(m^3 K)"
    return doc


ENGINES = {STEADY: (galerkin.thermoelectric3d, "solve_steady_thermoelectric_3d"),
           TRANSIENT: (galerkin.transient_thermoelectric3d, "solve_transient_thermoelectric_3d"),
           "joule.steady3d": (galerkin.steady_joule_heat3d, "solve_steady_temperature_joule_heat_3d")}


def handed(monkeypatch, doc):
    """(the keyword arguments the kind hands to its galerkin solve, the run's result)."""
    module, name = ENGINES[next(iter(doc["physics"].values()))["type"]]
    real, seen = getattr(module, name), {}

    def spy(*args, **kwargs):
        seen["kwargs"] = kwargs
        return real(*args, **kwargs)
    with monkeypatch.context() as patch:
        patch.setattr(module, name, spy)
        result = run(Document.from_dict(doc), verbose=False)
    return seen["kwargs"], result


def one(value):
    """The model of the bar's one region."""
    return next(iter(value.values())) if isinstance(value, dict) else value


def same_bits(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return a.shape == b.shape and a.tobytes() == b.tobytes()


# -- E1, E2, E4 ----------------------------------------------------------------------------------------------

@pytest.mark.parametrize("kind", [STEADY, TRANSIENT])
@pytest.mark.parametrize("record", RECORDS)
def test_e1_e2_the_engine_receives_the_record_s_own_law(monkeypatch, record, kind):
    ref = f"physmat:{record}"
    model = one(handed(monkeypatch, bar(ref, kind))[0]["electrical_conductivity"])
    joule = one(handed(monkeypatch, bar(ref, "joule.steady3d"))[0]["electrical_conductivity"])
    T = probe(record)
    t, s = points(record)
    assert model.temperature_range == joule.temperature_range == (float(t[0]), float(t[-1]))
    # E1: the Joule kinds' values, and physmat's own
    assert same_bits(model.evaluate(T), joule.evaluate(T))
    assert same_bits(model.evaluate(T), physmat_sigma(record)(T))
    assert all(float(model.evaluate(float(x))) == float(physmat_sigma(record)(float(x))) for x in T[:len(t)])
    # the reading that was wrong: sigma linear between the points is larger inside every interval that bends
    middle = (t[:-1] + t[1:]) / 2
    assert float(np.max(np.interp(middle, t, s) / model.evaluate(middle))) > 1.015
    # E2: the Joule kinds' derivative; a central difference inside the intervals; the right interval at a point
    assert same_bits(model.derivative(T), joule.derivative(T))
    rho = 1.0 / s
    slopes = np.diff(rho) / np.diff(t)
    inside = np.concatenate([middle, t[:-1] + 0.25 * np.diff(t), t[:-1] + 0.9 * np.diff(t)])
    h = 1e-4 * np.min(np.diff(t))
    difference = (model.evaluate(inside + h) - model.evaluate(inside - h)) / (2 * h)
    assert float(np.max(np.abs(model.derivative(inside) / difference - 1))) <= 1e-6
    right = np.minimum(np.arange(len(t)), len(slopes) - 1)
    assert np.allclose(model.derivative(t), -s ** 2 * slopes[right], rtol=1e-12, atol=0)


def test_e1_copper_at_450_k():
    assert float(physmat_sigma("copper_vs_temperature")(450.0)) == 36416605.97232337


def test_e1_copper_at_450_k_in_both_kinds(monkeypatch):
    own = float(physmat_sigma("copper_vs_temperature")(450.0))     # physmat's own value on this platform
    for kind in (STEADY, TRANSIENT):
        model = one(handed(monkeypatch, bar(CU, kind))[0]["electrical_conductivity"])
        assert float(model.evaluate(450.0)) == own


def test_e1_the_runaway_check_and_the_result_hold_the_engine_s_model(monkeypatch):
    import simcase.thermoelectric_runaway as runaway
    real_flag, real_distance, seen = runaway.flag, runaway.distance, {"flag": [], "distance": []}

    def flag(doc, mesh, arguments, *rest):
        seen["flag"].append(arguments)
        return real_flag(doc, mesh, arguments, *rest)

    def distance(arguments, *rest):
        seen["distance"].append(arguments)
        return real_distance(arguments, *rest)
    monkeypatch.setattr(runaway, "flag", flag)
    monkeypatch.setattr(runaway, "distance", distance)
    kwargs, result = handed(monkeypatch, driven(450))
    model = one(kwargs["electrical_conductivity"])
    # at 450 A the conductivity changes enough for the check to build a problem of its own
    assert len(seen["flag"]) == 1 and len(seen["distance"]) == 1
    for arguments in (*seen["flag"], *seen["distance"], result.inputs):
        assert one(arguments["electrical_conductivity"]) is model
    assert float(model.evaluate(450.0)) == float(physmat_sigma("copper_vs_temperature")(450.0))


# -- E5 ------------------------------------------------------------------------------------------------------

def _stays_linear(sigma_model, k_model, seebeck_model, k_points):
    T = np.concatenate([TYPED_AXIS, (TYPED_AXIS[:-1] + TYPED_AXIS[1:]) / 2, np.linspace(250.0, 500.0, 1001)])
    middle = (TYPED_AXIS[:-1] + TYPED_AXIS[1:]) / 2
    assert same_bits(sigma_model.evaluate(T), np.interp(T, TYPED_AXIS, np.array(TYPED_SIGMA)))
    assert same_bits(sigma_model.derivative(middle), np.diff(np.array(TYPED_SIGMA)) / np.diff(TYPED_AXIS))
    assert same_bits(k_model.evaluate(T), np.interp(T, *k_points))
    assert np.allclose(seebeck_model.evaluate(T), np.interp(T, TYPED_AXIS, 1e-6 * np.array(TYPED_SEEBECK)),
                       rtol=1e-15, atol=0)


@pytest.mark.parametrize("kind", [STEADY, TRANSIENT])
def test_e5_typed_tables_and_a_thermal_conductivity_record_stay_linear(monkeypatch, kind):
    kwargs, _result = handed(monkeypatch, bar(typed("S/m", TYPED_SIGMA), kind, k=CU,
                                              seebeck=typed("uV/K", TYPED_SEEBECK)))
    table = physmat.material("copper_vs_temperature").properties["thermal_conductivity"].value
    record = (np.asarray(table.temperature, dtype=float), np.asarray(table.values, dtype=float))
    _stays_linear(one(kwargs["electrical_conductivity"]), one(kwargs["thermal_conductivity"]),
                  one(kwargs["seebeck_coefficient"]), record)


@pytest.mark.parametrize("kind", [STEADY, TRANSIENT])
def test_e5_the_law_is_each_record_s_own_in_a_document_that_holds_both(monkeypatch, kind):
    kwargs, _result = handed(monkeypatch, two_materials(kind))
    joule = one(handed(monkeypatch, bar(CU, "joule.steady3d"))[0]["electrical_conductivity"])
    T = probe("copper_vs_temperature")
    # the regions carry their materials' names
    assert set(kwargs["electrical_conductivity"]) == {"m", "typed"}
    assert same_bits(kwargs["electrical_conductivity"]["m"].evaluate(T), joule.evaluate(T))
    assert same_bits(kwargs["electrical_conductivity"]["m"].derivative(T), joule.derivative(T))
    _stays_linear(kwargs["electrical_conductivity"]["typed"], kwargs["thermal_conductivity"]["typed"],
                  kwargs["seebeck_coefficient"]["typed"], (TYPED_AXIS, np.array(TYPED_K)))
    table = physmat.material("copper_vs_temperature").properties["thermal_conductivity"].value
    t, k = np.asarray(table.temperature, dtype=float), np.asarray(table.values, dtype=float)
    assert same_bits(kwargs["thermal_conductivity"]["m"].evaluate(T), np.interp(T, t, k))


# -- E3 ------------------------------------------------------------------------------------------------------

def rho(T):
    return 1.0 / physmat_sigma("copper_vs_temperature")(T)


def first_integral_t_max(integral):
    """T_max of a bar with both ends at T0: ``integral(T0, T_max) = V^2 / (8 k)``, ``integral`` that of rho."""
    return brentq(lambda top: integral(T0, top) - VOLTS ** 2 / (8 * K), T0 + 1e-9, 1300.0, xtol=1e-13, rtol=1e-15)


def _pieces(low, top):
    t, _s = points("copper_vs_temperature")
    return np.concatenate([[low], t[(t > low) & (t < top)], [top]])


def rho_integral(low, top):
    """rho is linear between the points, so the trapezoid rule on them is exact."""
    x = _pieces(low, top)
    r = rho(x)
    return float(np.sum((r[1:] + r[:-1]) / 2 * np.diff(x)))


def rho_integral_if_sigma_were_linear(low, top):
    """The reading that was wrong: sigma linear between the points, rho = 1 / (c + m T), a logarithm on each piece."""
    t, s = points("copper_vs_temperature")
    x = _pieces(low, top)
    v = np.interp(x, t, s)
    return float(sum(math.log(v[i + 1] / v[i]) * (x[i + 1] - x[i]) / (v[i + 1] - v[i]) for i in range(len(x) - 1)))


def half_bar(current_density, top, rtol, steps=400):
    """T from the maximum ``top`` at the middle of the bar to its end, as an initial-value problem, in at least
    ``steps`` steps."""
    def rhs(_z, y):
        return [y[1], -current_density ** 2 * float(rho(min(max(y[0], 150.0), 1357.6))) / K]
    return solve_ivp(rhs, (LENGTH / 2, LENGTH), [top, 0.0], method="DOP853", rtol=rtol, atol=[1e-11, 1e-7],
                     max_step=LENGTH / (2 * steps), dense_output=True)


def _profile(half):
    return lambda z: half.sol(LENGTH / 2 + np.abs(np.asarray(z, dtype=float) - LENGTH / 2))[0]


def reference(rtol=1e-12, steps=400):
    """(J in A/m^2, z -> T in K) of the bar with the voltage across it: T_max is the first integral's."""
    guess = VOLTS / LENGTH / float(rho(T0))
    current_density = brentq(lambda j: half_bar(j, TMAX, rtol, steps).y[0, -1] - T0, 0.8 * guess, 1.2 * guess,
                             xtol=1e-6, rtol=1e-15)
    return current_density, _profile(half_bar(current_density, TMAX, rtol, steps))


def driven_reference(amperes, rtol=1e-12, steps=400):
    """(T_max in K, z -> T in K) of the bar with the current through it: J is given."""
    current_density = amperes / AREA
    top = brentq(lambda top: half_bar(current_density, top, rtol, steps).y[0, -1] - T0, T0 + 1e-6, 1300.0,
                 xtol=1e-12, rtol=1e-15)
    return top, _profile(half_bar(current_density, top, rtol, steps))


def test_e3_the_reference_is_the_pinned_one_and_its_own_error_is_small():
    assert first_integral_t_max(rho_integral) == pytest.approx(TMAX, rel=1e-13)
    # the gate tells the two laws apart: sigma linear between the points gives a maximum 4.9 gates higher
    assert first_integral_t_max(rho_integral_if_sigma_were_linear) == pytest.approx(TMAX_SIGMA_LINEAR, rel=1e-13)
    assert TMAX_SIGMA_LINEAR - TMAX > 4.8 * 1e-3 * (TMAX - T0)
    z = np.linspace(0, LENGTH, 801)
    (_j, loose), (current_density, tight) = reference(1e-10, steps=25), reference()
    assert float(np.max(np.abs(loose(z) - tight(z)))) <= 1e-7
    assert abs(float(tight(LENGTH / 2)) - TMAX) <= 1e-12 and abs(float(tight(0.0)) - T0) <= 1e-9
    # the voltage the profile implies
    kink = brentq(lambda x: float(tight(x)) - 350.0, LENGTH / 2, LENGTH, xtol=1e-15)
    implied = 2 * current_density * quad(lambda x: float(rho(tight(x))), LENGTH / 2, LENGTH, points=[kink],
                                         epsabs=0, epsrel=1e-13, limit=500)[0]
    assert implied == pytest.approx(VOLTS, rel=1e-10)
    # the whole bar as a boundary-value problem: (T, dT/ds, phi/V) on s = z/L and q = J L rho(T0) / V
    r0 = float(rho(T0))
    rise = VOLTS ** 2 / (2 * K * r0)
    s = np.linspace(0, 1, 401)
    bvp = solve_bvp(lambda _s, y, p: np.vstack([y[1], -p[0] ** 2 * VOLTS ** 2 * rho(y[0]) / (K * r0 * r0),
                                                -p[0] * rho(y[0]) / r0]),
                    lambda left, right, _p: np.array([left[0] - T0, right[0] - T0, left[2] - 1, right[2]]), s,
                    np.vstack([T0 + rise * s * (1 - s), rise * (1 - 2 * s), 1 - s]), p=[1.0], tol=1e-6)
    assert bvp.success, bvp.message
    assert float(np.max(np.abs(bvp.sol(z / LENGTH)[0] - tight(z)))) <= 1e-6
    assert float(bvp.p[0]) * VOLTS / (LENGTH * r0) == pytest.approx(current_density, rel=1e-7)


@pytest.mark.parametrize("amperes,pinned,sigma_linear", [(300, TMAX_300_A, TMAX_300_A_SIGMA_LINEAR),
                                                         (450, TMAX_450_A, TMAX_450_A_SIGMA_LINEAR)])
def test_e3c_e3d_the_references_of_a_given_current_are_the_pinned_ones(amperes, pinned, sigma_linear):
    (loose, _p), (top, profile) = driven_reference(amperes, 1e-10, steps=25), driven_reference(amperes)
    assert top == pytest.approx(pinned, abs=1e-6) and abs(loose - top) <= 1e-6
    # the first integral with the voltage this profile implies gives the same maximum
    kinks = [brentq(lambda x, at=at: float(profile(x)) - at, LENGTH / 2, LENGTH, xtol=1e-15)
             for at in points("copper_vs_temperature")[0] if T0 < at < top]
    volts = 2 * amperes / AREA * quad(lambda x: float(rho(profile(x))), LENGTH / 2, LENGTH, points=kinks, epsabs=0,
                                      epsrel=1e-13, limit=500)[0]
    assert rho_integral(T0, top) == pytest.approx(volts ** 2 / (8 * K), rel=1e-9)
    # at a given current sigma linear between the points is too cold, by more than three gates
    assert pinned - sigma_linear > 3 * 1e-3 * (pinned - T0)


def test_e3_bar_against_the_one_dimensional_reference(record_property):
    (_j, exact), errors = reference(), []
    for size in ("1.25 mm", "0.625 mm"):
        r = run(Document.from_dict(bar(size=size)), verbose=False)
        z = np.asarray(r.node_coordinates)[:, 2]
        errors.append(float(np.max(np.abs(np.asarray(r.temperature) - exact(z)))))
    order = math.log2(errors[0] / errors[1])
    record_property("e3_errors_K", errors)
    record_property("e3_order", order)                        # reported, not gated
    print(f"E3: errors {errors[0]:.4e} K (1.25 mm), {errors[1]:.4e} K (0.625 mm); order {order:.3f}")
    assert errors[1] <= 1e-3 * (TMAX - T0)


@pytest.mark.parametrize("volts", [VOLTS, 0.08])
def test_e3b_with_no_seebeck_effect_the_kind_gives_joule_steady3d_s_temperatures(volts):
    ours = run(Document.from_dict(bar(volts=f"{volts!r} V")), verbose=False)
    joule = run(Document.from_dict(bar(kind="joule.steady3d", volts=f"{volts!r} V")), verbose=False)
    assert np.array_equal(np.asarray(ours.node_coordinates), np.asarray(joule.arrays()["node_coordinates"]))
    assert float(np.max(np.abs(np.asarray(ours.temperature) - np.asarray(joule.temperature)))) <= 1e-6
    assert float(np.max(ours.temperature)) > 345.0


def test_e3c_bar_with_a_given_current_against_the_reference(record_property):
    (top, exact), errors = driven_reference(300), []
    for size in ("0.625 mm", "0.3125 mm"):
        r = run(Document.from_dict(driven(300, size)), verbose=False)
        z = np.asarray(r.node_coordinates)[:, 2]
        errors.append(float(np.max(np.abs(np.asarray(r.temperature) - exact(z)))))
    order = math.log2(errors[0] / errors[1])
    record_property("e3c_errors_K", errors)
    record_property("e3c_order", order)                       # reported, not gated
    print(f"E3c: errors {errors[0]:.4e} K (0.625 mm), {errors[1]:.4e} K (0.3125 mm); order {order:.3f}")
    assert errors[1] <= 1e-3 * (TMAX_300_A - T0)


def test_e3d_the_maximum_at_450_a_converges_to_the_reference(record_property):
    peaks = [float(np.max(run(Document.from_dict(driven(450, size)), verbose=False).temperature))
             for size in ("0.625 mm", "0.3125 mm")]
    extrapolated = peaks[1] + (peaks[1] - peaks[0]) / 3
    record_property("e3d_maxima_K", peaks)
    print(f"E3d: maxima {peaks[0]:.6f} K (0.625 mm), {peaks[1]:.6f} K (0.3125 mm); extrapolated "
          f"{extrapolated:.6f} K against {TMAX_450_A:.6f} K")
    assert abs(extrapolated - TMAX_450_A) <= 1e-3 * (TMAX_450_A - T0)


def test_e4_a_transient_run_settles_on_the_reference_and_on_the_steady_result():
    doc = bar(kind=TRANSIENT, size="0.625 mm")
    doc["study"]["time"]["values"] = [float(v) for v in np.linspace(0.0, 3.0, 25)]
    transient = run(Document.from_dict(doc), verbose=False)
    steady = run(Document.from_dict(bar(size="0.625 mm")), verbose=False)
    last = np.asarray(transient.temperature)[-1]
    z = np.asarray(transient.node_coordinates)[:, 2]
    assert np.asarray(transient.temperature).shape[0] == 25
    assert float(np.max(np.abs(last - reference()[1](z)))) <= 1e-3 * (TMAX - T0)
    assert float(np.max(np.abs(last - np.asarray(steady.temperature)))) <= 1e-3


# -- E8 ------------------------------------------------------------------------------------------------------

def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


def test_e8_a_start_outside_the_record_is_refused_before_the_solve():
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(bar(t0="100 K")), verbose=False)
    assert ("E-OUTSIDE-VALID", "physics.p.initial_temperature") in _codes(err.value), _codes(err.value)
    assert "100 K lies outside the 150 to 1357.6 K of material m's electrical_conductivity" in str(err.value)


@pytest.mark.parametrize("kind", [STEADY, TRANSIENT])
def test_e8_a_solve_that_leaves_the_record_is_refused_at_the_property(kind):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(bar(kind=kind, volts="1.6525841832592434 V")), verbose=False)
    assert ("E-OUTSIDE-VALID", "materials.m.electrical_conductivity") in _codes(err.value), _codes(err.value)
    words = str(err.value)
    assert "the solution leaves the 150 to 1357.6 K of material m's electrical_conductivity" in words, words
    assert "the property is not extrapolated" in words, words
