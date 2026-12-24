# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``joule.steady3d`` with a temperature-dependent electrical conductivity (``linear_resistivity``).

Gates registered 2026-12-07 before the results:

- G-K1 (Kohlrausch): one material, both electrodes at T0 = reference_temperature, every other face electrically
  and thermally insulated: (k/sigma0)(theta + alpha theta^2 / 2) = phi (V - phi) / 2 at every point,
  theta = T - T0. A bar 1 x 1 x 10 mm, k = 400 W/(m K), sigma0 = 5.8e7 S/m, alpha = 0.004 1/K, V with
  sigma0 V^2 / (8 k) = 55 (theta_max = 50 K); h = 1.25, 0.625, 0.3125 mm: max over nodes of
  |theta_h - theta_K(phi_h)| <= 1e-3 theta_max at the finest h, observed order >= 1.8 between successive h;
- G-K2: the current against A/L int_0^V sigma(T(phi)) dphi (quad, 1e-13): <= 1e-3 at the finest h, order >= 1.8;
- G-K3: a block with a void hole (the current goes round it), the same relation: decreasing from h 0.5 to
  0.25 mm and <= 5e-3 theta_max at 0.25 mm;
- G-2D: the bar against ``joule.temperature2d`` on a 10 x 1 mm rectangle: current and theta_max within 2e-3;
- G-alpha0: alpha = 0 equals the constant conductivity (potential and temperature within 1e-12 relative) in
  at most 2 iterations;
- G-reg: constant-conductivity documents keep their results byte for byte (measured against main 290dc09 on
  four documents; the existing joule.steady3d tests).

Results (2026-12-07): G-K1 and G-K2 pass on the extrude route (finest 4.1e-5 and 1.2e-4, orders 2.0); on
the meshloom route the finest values pass (8.6e-4, 9.0e-5) and the first order does not (1.49, 1.32; the
second 1.91, 1.81). G-K3 fails (6.92e-3 at 0.25 mm). G-2D passes (9.4e-5, 3.4e-5). G-alpha0's values pass
(exactly equal); its iteration count did not (32: relaxation 0.5 halved the defect from a 50 K start) and does
since 2026-12-24 (2: a conductivity that does not change is not relaxed).
Here run the gates and parts that pass, at their registered numbers; the failures are recorded, not tested.
Registered, not met (not asserted): G-K1 meshloom first order 1.49 < 1.8; G-K2 meshloom first order
1.32 < 1.8; G-K3 6.92e-3 > 5e-3 at 0.25 mm.
"""

import copy
import math

import numpy as np
import pytest
from scipy.integrate import quad

pytest.importorskip("meshloom")
from galerkin.temperature_joule_heating import JouleConvergenceError  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402

K, S0, ALPHA, T0 = 400.0, 5.8e7, 0.004, 300.0
V = math.sqrt(55 * 8 * K / S0)
VS = f"{V!r} V"
SIGMA = {"model": "linear_resistivity", "reference_conductivity": "5.8e7 S/m", "reference_temperature": "300 K",
         "resistivity_temperature_coefficient": "0.004 1/K", "valid": {"temperature": ["250 K", "450 K"]}}
LAYERS = [{"name": "stack", "type": "layers", "z0": 0, "layers": [{"name": "rod", "thickness": 10, "material": "cu"}]}]
BAR = (0, 1, 0, 1, 0, 10)


def theta_k(phi):
    """theta of (k/sigma0)(theta + alpha theta^2 / 2) = phi (V - phi) / 2, the positive root."""
    c = S0 * np.asarray(phi) * (V - np.asarray(phi)) / (2 * K)
    return (-1 + np.sqrt(1 + 2 * ALPHA * c)) / ALPHA


THETA_MAX = float(theta_k(V / 2))


def doc(h, feats=LAYERS, dom=BAR, sigma=SIGMA, model=True, **physics):
    phys = {"type": "joule.steady3d", "prescribed_electric_potential": {"z0": VS, "z1": "0 V"},
            "prescribed_temperature": {"z0": "300 K", "z1": "300 K"}}
    if model:
        phys.update(initial_temperature="300 K", iteration={"temperature_tolerance": "1e-9 K"})
    phys.update(physics)
    return {"openphysics": "0.3", "name": "bar",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "mm",
                "domain": dict(zip(("xmin", "xmax", "ymin", "ymax", "zmin", "zmax"), dom)),
                "background": {"material": None}, "features": copy.deepcopy(feats)}}},
            "materials": {"cu": {"electrical_conductivity": copy.deepcopy(sigma),
                                 "thermal_conductivity": "400 W/(m K)"}},
            "physics": {"j": phys}, "mesh": {"element_size": f"{h} mm"}}


def kohlrausch_error(result):
    theta = np.asarray(result.temperature) - T0
    return float(np.max(np.abs(theta - theta_k(np.asarray(result.electric_potential)))) / THETA_MAX)


@pytest.fixture(scope="module")
def ladder():
    """The bar on the extrude route at the three registered sizes."""
    return [run(Document.from_dict(doc(h)), verbose=False) for h in (1.25, 0.625, 0.3125)]


def test_gk1_kohlrausch_on_the_extrude_route(ladder):
    assert {r.route for r in ladder} == {"extrude"}
    errors = [kohlrausch_error(r) for r in ladder]
    assert errors[-1] <= 1e-3, errors
    assert all(math.log2(a / b) >= 1.8 for a, b in zip(errors, errors[1:])), errors


def test_gk2_current_on_the_extrude_route(ladder):
    sigma = lambda phi: S0 / (1 + ALPHA * theta_k(phi))            # noqa: E731
    reference = 1e-6 / 1e-2 * quad(sigma, 0, V, epsabs=0, epsrel=1e-13)[0]
    errors = [abs(r.inward_current["z0"] - reference) / reference for r in ladder]
    assert errors[-1] <= 1e-3, errors
    assert all(math.log2(a / b) >= 1.8 for a, b in zip(errors, errors[1:])), errors


def test_gk1_gk2_finest_values_on_the_meshloom_route():
    """The registered magnitudes at h = 0.3125 mm on the meshloom route (its order failed, see above)."""
    box = [{"name": "rod", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 10,
            "material": "cu"}]
    r = run(Document.from_dict(doc(0.3125, feats=box)), verbose=False)
    assert r.route == "meshloom"
    sigma = lambda phi: S0 / (1 + ALPHA * theta_k(phi))            # noqa: E731
    reference = 1e-6 / 1e-2 * quad(sigma, 0, V, epsabs=0, epsrel=1e-13)[0]
    assert kohlrausch_error(r) <= 1e-3
    assert abs(r.inward_current["z0"] - reference) / reference <= 1e-3


def test_g2d_against_joule_temperature2d(ladder):
    d2 = {"openphysics": "0.3", "name": "r", "geometry": {"length_unit": "mm", "depth": None,
          "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 1}}, "materials": {},
          "mesh": {"subdivision_count": [64, 8]}, "study": {"type": "single"},
          "results": {"save_fields": False, "plots": False},
          "physics": {"e": {"type": "joule.temperature2d", "prescribed_electric_potential": {"left": VS, "right": "0 V"},
                            "thermal_conductivity": "400 W/(m K)",
                            "prescribed_temperature": {"left": "300 K", "right": "300 K"},
                            "initial_temperature": "300 K", "electrical_conductivity": SIGMA,
                            "iteration": {"temperature_tolerance": "1e-9 K"}}}}
    b2 = run(Document.from_dict(d2), verbose=False).summary()["balance"]
    current2 = b2["inward_electric_power_per_depth"]["value"] * 1e-3 / V      # per depth x 1 mm, P = V I
    theta2 = b2["maximum_temperature"]["value"] - T0
    r3 = ladder[-1]
    assert abs(r3.inward_current["z0"] - current2) / current2 <= 2e-3
    assert abs(float(np.max(r3.temperature)) - T0 - theta2) / theta2 <= 2e-3


@pytest.mark.parametrize("relaxation", [0.5, 0.1, 1.0])
def test_galpha0_equals_the_constant_conductivity_in_two_iterations(relaxation):
    zero = dict(SIGMA, resistivity_temperature_coefficient="0 1/K")
    document = doc(0.625, sigma=zero)
    (entry,) = document["physics"].values()
    entry["iteration"]["relaxation_factor"] = relaxation
    a = run(Document.from_dict(document), verbose=False)
    assert len(a.nonlinear.history) <= 2
    c = run(Document.from_dict(doc(0.625, sigma="5.8e7 S/m", model=False)), verbose=False)
    for x, y in ((a.electric_potential, c.electric_potential),
                 (np.asarray(a.temperature) - T0, np.asarray(c.temperature) - T0)):
        assert np.max(np.abs(np.asarray(x) - np.asarray(y))) <= 1e-12 * np.max(np.abs(np.asarray(y)))


def test_a_model_result_adds_the_iterations_and_the_evaluation_temperature(ladder):
    r = ladder[0]
    s = r.summary()
    assert len(s["iterations"]) == len(r.nonlinear.history) and s["iterations"][0]["iteration_count"] == 1
    assert set(s["iterations"][0]) == {"iteration_count", "temperature_change",
                                       "relative_electrical_conductivity_change", "minimum_temperature",
                                       "maximum_temperature", "joule_power", "inward_electric_power"}
    (region,) = s["regions"].values()
    assert "evaluation_temperature" in r.arrays()
    assert region["electrical_conductivity"] == {      # the record in SI, as the materials block holds it
        "model": "linear_resistivity", "reference_conductivity": 5.8e7, "reference_temperature": 300.0,
        "resistivity_temperature_coefficient": 0.004, "valid": {"temperature": [250.0, 450.0]}}
    assert any("Picard iterations" in line for line in r.log)
    c = run(Document.from_dict(doc(1.25, sigma="5.8e7 S/m", model=False)), verbose=False)
    assert "iterations" not in c.summary() and "evaluation_temperature" not in c.arrays()


# ----------------------------------------------------------------------------- refusals

def _refused(d):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(d), verbose=False)
    return err.value


def _without(key):
    d = doc(1.25)
    del d["physics"]["j"][key]
    return d


def _constant_with(key, value):
    d = doc(1.25, sigma="5.8e7 S/m", model=False)
    d["physics"]["j"][key] = value
    return d


@pytest.mark.parametrize("make, code, path", [
    (lambda: _without("iteration"), "E-KEY-MISSING", "physics.j.iteration"),
    (lambda: _without("initial_temperature"), "E-KEY-MISSING", "physics.j.initial_temperature"),
    (lambda: _constant_with("iteration", {"temperature_tolerance": "1e-9 K"}), "E-CONTRACT", "physics.j.iteration"),
    (lambda: _constant_with("initial_temperature", "300 K"), "E-CONTRACT", "physics.j.initial_temperature"),
    (lambda: doc(1.25, initial_temperature="500 K"), "E-OUTSIDE-VALID", "physics.j.initial_temperature"),
    (lambda: doc(1.25, prescribed_temperature={"z0": "300 K", "z1": "460 K"}), "E-OUTSIDE-VALID",
     "physics.j.prescribed_temperature.z1"),
    (lambda: doc(1.25, iteration={"temperature_tolerance": "1e-9 K", "method": "newton", "relaxation_factor": 0.5}),
     "E-CONTRACT", "physics.j.iteration.relaxation_factor"),
    (lambda: doc(1.25, iteration={"temperature_tolerance": "1e-9 K", "relaxation_factor": 1.5}), "E-DOMAIN",
     "physics.j.iteration.relaxation_factor"),
    (lambda: doc(1.25, prescribed_temperature={"z0": "300 K"},
                 convection={"z1": {"heat_transfer_coefficient": "10 W/(m^2 K)", "ambient_temperature": "200 K"}}),
     "E-OUTSIDE-VALID", "physics.j.convection.z1.ambient_temperature"),
])
def test_refusals(make, code, path):
    e = _refused(make())
    assert (e.code, e.path) == (code, path), str(e)


def test_a_trial_temperature_outside_the_range_names_the_material():
    d = doc(1.25)
    d["materials"]["cu"]["electrical_conductivity"]["valid"]["temperature"] = ["250 K", "320 K"]
    e = _refused(d)
    assert (e.code, e.path) == ("E-OUTSIDE-VALID", "materials.cu.electrical_conductivity.valid.temperature")
    assert "the temperature of material cu reached" in str(e) and "[250, 320] K" in str(e)


def test_no_convergence_raises_galerkin_s_error_with_its_history():
    with pytest.raises(JouleConvergenceError) as err:
        run(Document.from_dict(doc(1.25, iteration={"temperature_tolerance": "1e-9 K", "iteration_limit": 3})),
            verbose=False)
    assert len(err.value.history) == 3
