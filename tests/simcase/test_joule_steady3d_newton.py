# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""``joule.steady3d`` with ``iteration.method: "newton"`` against its pre-registration (simcase level).

Pre-registration written after the Picard validation results were seen. Gates here, on the Picard validation's documents
(``test_joule_steady3d_temperature.py``):
- N-P: Newton and Picard (both temperature_tolerance 1e-9 K, relative_tolerance 1e-12) on the same mesh agree
  to 1e-7 K: G-K1 at h = 0.3125 mm on the extrude route (also G-2D's 3D side) and on the meshloom route, G-K3
  at h = 0.25 mm; Picard's observed contraction is recorded (the 1e-7 K bound assumes q <= 0.99; a larger q is
  recorded, the threshold stays);
- N-Q: on G-K1's finest extrude bar and G-K3 at 0.25 mm, with the exact dsigma/dT (the linear_resistivity
  model is given its derivative here: instrumentation, the document's model has none), order >= 1.8 over the
  last three undamped states above 1e3*2.2e-16, e_i = max|H - T| / max|T_i|; at most 30 states, last ratio
  <= 1e-2;
- N-alpha0: alpha = 0 equals the constant conductivity (1e-12) in at most 2 states;
- D-N3: ``iteration.method`` takes "picard" or "newton"; Newton refuses an authored relaxation_factor; a
  Newton summary adds ``iteration_method``, a Picard one is unchanged.
Report only (not gates): N-K, the Picard validation's analytic gates measured with Newton. Newton solves the
same discrete equations, so its accuracy is inherited from the Picard results through N-P, the Picard verdicts included (the
meshloom first orders and G-K3 stay failed); N-S, strong feedback (V x 2, x 3).
"""

import copy
import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

pytest.importorskip("meshloom")
sys.path.insert(0, str(Path(__file__).parent))
from galerkin import steady_joule_heat3d as sj  # noqa: E402
from galerkin.temperature_joule_heating import ConductivityModel  # noqa: E402
from simcase import Document, DocumentError, electric_joule, run  # noqa: E402
from test_joule_steady3d_temperature import ALPHA, S0, SIGMA, T0, V, doc, kohlrausch_error, theta_k  # noqa: E402

FLOOR = 1e3*2.2e-16
BOX = [{"name": "rod", "type": "box", "xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 10,
        "material": "cu"}]
HOLE = [{"name": "blk", "type": "box", "xmin": 0, "xmax": 4, "ymin": 0, "ymax": 4, "zmin": 0, "zmax": 2,
         "material": "cu"},
        {"name": "hole", "type": "box", "xmin": 1.5, "xmax": 2.5, "ymin": 1, "ymax": 3, "zmin": 0.5, "zmax": 1.5,
         "material": None}]
TIGHT = {"temperature_tolerance": "1e-9 K", "relative_tolerance": 1e-12}


def bar(h, method, feats=None, **iteration):
    d = doc(h, **({"feats": feats} if feats else {}))
    d["physics"]["j"]["iteration"] = {**TIGHT, **iteration, "method": method}
    return d


def block(h, method):
    d = doc(h, feats=HOLE, dom=(0, 4, 0, 4, 0, 2))
    d["physics"]["j"]["prescribed_electric_potential"] = {"x0": f"{V!r} V", "x1": "0 V"}
    d["physics"]["j"]["prescribed_temperature"] = {"x0": "300 K", "x1": "300 K"}
    d["physics"]["j"]["iteration"] = {**TIGHT, "method": method}
    return d


def solve(d):
    return run(Document.from_dict(d), verbose=False)


_SOLVED: dict = {}


def solved(d):
    """``solve`` once per document in this file, for the tests that only read the result."""
    key = json.dumps(d)
    if key not in _SOLVED:
        _SOLVED[key] = solve(copy.deepcopy(d))
    return _SOLVED[key]


def contraction(history):
    d = [h.temperature_change for h in history]
    return max(b/a for a, b in zip(d[-4:-1], d[-3:]) if a > 0)


CASES = {
    "gk1_extrude": lambda method: bar(0.3125, method),
    "gk1_meshloom": lambda method: bar(0.3125, method, feats=BOX),
    "gk3": lambda method: block(0.25, method),
}


@pytest.mark.parametrize("case", sorted(CASES))
def test_np_newton_matches_picard(case, record_property):
    picard, newton = solved(CASES[case]("picard")), solved(CASES[case]("newton"))
    assert picard.route == newton.route
    gap = float(np.max(np.abs(np.asarray(newton.temperature) - np.asarray(picard.temperature))))
    q = contraction(picard.nonlinear.history)
    record_property(f"{case}_gap_K", gap)
    record_property(f"{case}_picard_contraction", q)
    record_property(f"{case}_states", [len(newton.nonlinear.history), len(picard.nonlinear.history)])
    record_property(f"{case}_kohlrausch", [kohlrausch_error(newton), kohlrausch_error(picard)])   # N-K, report
    assert gap <= 1e-7


@pytest.fixture
def exact_derivative(monkeypatch):
    """The linear_resistivity model with its exact dsigma/dT, and a record of the states evaluated."""
    def model(spec):
        sigma, reference = spec["reference_conductivity"], spec["reference_temperature"]
        alpha = spec["resistivity_temperature_coefficient"]
        lo, hi = spec["valid"]["temperature"]
        return ConductivityModel(lambda t: sigma/(1. + alpha*(t - reference)), (lo, hi),
                                 derivative=lambda t: -sigma*alpha/(1. + alpha*(t - reference))**2)
    monkeypatch.setattr(electric_joule, "conductivity_model_03", model)
    seen = []
    original = sj.conductivity_at_temperature

    def spy(mesh, law, temperature):
        seen.append(np.array(temperature, dtype=float))
        return original(mesh, law, temperature)
    monkeypatch.setattr(sj, "conductivity_at_temperature", spy)
    return seen


@pytest.mark.parametrize("case", ["gk1_extrude", "gk3"])
def test_nq_quadratic(case, exact_derivative, record_property):
    history = solve(CASES[case]("newton")).nonlinear.history
    starts = exact_derivative
    assert len(starts) == 2*len(history), "a damped or rejected candidate: N-Q uses undamped states only"
    e = [h.temperature_change/float(np.max(np.abs(t))) for h, t in zip(history, starts[::2])]
    record_property(f"{case}_defects", e)
    assert len(e) <= 30 and e[-1] <= 1e-2*e[-2], e
    above = [x for x in e if x > FLOOR]
    small = [x for x in above if x <= 1e-3]
    record_property(f"{case}_C", max((b/a**2 for a, b in zip(small, small[1:])), default=0.0))
    if len(above) >= 3:
        a, b, c = above[-3:]
        order = math.log(c/b)/math.log(b/a)
        record_property(f"{case}_order", order)
        assert order >= 1.8, e
    else:
        record_property(f"{case}_order", "fewer than three states above the floor (ratio rule only)")


def test_nalpha0_equals_the_constant_conductivity_in_two_states():
    zero = dict(SIGMA, resistivity_temperature_coefficient="0 1/K")
    d = doc(0.625, sigma=zero)
    d["physics"]["j"]["iteration"]["method"] = "newton"
    a = solve(d)
    c = solve(doc(0.625, sigma="5.8e7 S/m", model=False))
    assert len(a.nonlinear.history) <= 2
    for x, y in ((a.electric_potential, c.electric_potential),
                 (np.asarray(a.temperature) - T0, np.asarray(c.temperature) - T0)):
        assert np.max(np.abs(np.asarray(x) - np.asarray(y))) <= 1e-12*np.max(np.abs(np.asarray(y)))


# -- report only: N-K (the Picard validation's analytic gates) and N-S (strong feedback) --------------

def test_nk_report(record_property):
    sigma = lambda phi: S0/(1 + ALPHA*theta_k(phi))                       # noqa: E731
    reference = 1e-6/1e-2*quad(sigma, 0, V, epsabs=0, epsrel=1e-13)[0]
    for route, feats in (("extrude", None), ("meshloom", BOX)):
        runs = [solved(bar(h, "newton", feats=feats)) for h in (1.25, 0.625, 0.3125)]
        k1 = [kohlrausch_error(r) for r in runs]
        k2 = [abs(r.inward_current["z0"] - reference)/reference for r in runs]
        record_property(f"nk_k1_{route}", k1)
        record_property(f"nk_k1_{route}_orders", [math.log2(a/b) for a, b in zip(k1, k1[1:])])
        record_property(f"nk_k2_{route}", k2)
        record_property(f"nk_k2_{route}_orders", [math.log2(a/b) for a, b in zip(k2, k2[1:])])
    record_property("nk_k3", [kohlrausch_error(solved(block(h, "newton"))) for h in (0.5, 0.25)])


def test_ns_strong_feedback_report(record_property):
    for scale in (2, 3):
        out = {}
        for method in ("newton", "picard"):
            d = doc(0.625)
            d["physics"]["j"]["prescribed_electric_potential"] = {"z0": f"{scale*V!r} V", "z1": "0 V"}
            d["materials"]["cu"]["electrical_conductivity"]["valid"]["temperature"] = ["250 K", "2000 K"]
            if method == "newton":
                d["physics"]["j"]["iteration"]["method"] = "newton"
            try:
                r = solve(d)
                out[method] = [len(r.nonlinear.history), float(np.max(r.temperature))]
            except Exception as exc:            # noqa: BLE001 - recorded, not judged
                out[method] = f"{type(exc).__name__}: {str(exc)[:120]}"
        record_property(f"ns_V_x{scale}", out)


# -- D-N3: the document contract -----------------------------------------------------------------------

def test_newton_refuses_an_authored_relaxation_factor():
    with pytest.raises(DocumentError) as err:
        solve(bar(1.25, "newton", relaxation_factor=0.5))
    assert (err.value.code, err.value.path) == ("E-CONTRACT", "physics.j.iteration.relaxation_factor")


def test_an_unknown_method_is_refused_at_its_path():
    with pytest.raises(DocumentError) as err:
        solve(bar(1.25, "secant"))
    assert err.value.path == "physics.j.iteration.method"


def test_the_newton_summary_names_the_method_and_picard_s_is_unchanged():
    n = solved(bar(1.25, "newton"))
    p = solved(doc(1.25))
    assert n.summary()["iteration_method"] == "newton" and "iteration_method" not in p.summary()
    assert any("Newton states" in line for line in n.log) and any("Picard iterations" in line for line in p.log)
    assert not any(d["path"] == "physics.j.iteration.relaxation_factor" for d in n.doc.defaults_applied)
