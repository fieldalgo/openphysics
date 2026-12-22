# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A local material's ``electrical_conductivity`` written as ``"physmat:<record>"`` in the Joule kinds that evaluate
sigma at a temperature: joule.temperature2d region documents, joule.steady3d and joule.transient3d.

The table is the record's own, read as physmat gives it: the resistivity 1/sigma linear between the printed
points, sigma its reciprocal, nothing extrapolated. The record states its constant thermal_conductivity itself
(the Joule kinds take a constant k).

Checks registered before the implementation (never loosened; registration, amendments 1, 4 and 5):

- J1: a joule.temperature2d region strip and a joule.steady3d bar, written once in mm and degC, give the
  engine's temperatures and currents of a direct galerkin call on the same arguments with a ConductivityModel
  this test builds from physmat's points (the reciprocal law, written here independently): relative maximum
  difference <= 1e-12.
- J2: a strip, 20 mm by W = 10 mm, current along x under E = 7.5 V/m, 300 K on the long sides, k = 400 W/(m K):
  k T'' + sigma(T) E^2 = 0 in y. The reference is the exact first integral, evaluated by quadrature with physmat's
  reciprocal law (amendments 4 and 5); its own error is below 1e-6 K (quad 1e-10 against 1e-13; solve_bvp at
  tol 1e-6 agrees to 7.49e-7 K).
  - Pinned before the engine run: T_max = 380.7444630125283 K (sigma held at 300 K would give 401.90 K), and the
    one table point inside the range, 350 K, at 1.872993 mm from each long side.
  - Gate: nodal maximum error <= 1e-3 (T_max - T0) = 0.0807 K at h = 0.5 mm. The error at h = 1 mm and the
    observed order are reported.
- R1: refusals by name, never a constant in place of the table:
  - an initial, prescribed or ambient temperature outside the table's entered range is E-DOMAIN naming the record
    and the range, before the solve;
  - a solve that leaves the range is E-DOMAIN at materials.<m>.electrical_conductivity naming the record, the range
    and the reached temperatures (with the iteration in joule.steady3d and the time step in joule.transient3d);
  - a constant record ("physmat:copper") or a record without the property is refused with the reason;
  - a linear_resistivity key beside the table reference is refused as two definitions (A2);
  - a kind that evaluates no sigma(T) refuses the reference by name.
- R2: the summaries name the record, points, interpolation, range, uncertainty and source.
"""
import copy
import math

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import galerkin.steady_joule_heat3d  # noqa: E402
import galerkin.temperature_joule_heating as tjh  # noqa: E402
from scipy.integrate import quad, solve_bvp  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

import physmat  # noqa: E402
from simcase import Document, DocumentError, run  # noqa: E402

CU = "physmat:copper_vs_temperature"
K, W, T0, E = 400.0, 0.010, 300.0, 7.5
TMAX = 380.7444630125283                       # amendment 5, pinned before the engine run
KINK_MM = 1.872993                             # where T = 350 K, from each long side
SIGMA = physmat.material(CU[8:]).properties["electrical_conductivity"]
T_PTS = np.asarray(SIGMA.value.temperature, dtype=float)
RHO = 1.0 / np.asarray(SIGMA.value.values, dtype=float)


def sigma(T):
    """physmat's law, written here: 1/sigma linear between the points."""
    return 1.0 / np.interp(T, T_PTS, RHO)


def own_model():
    """This test's ConductivityModel of the table (dsigma/dT = -sigma^2 drho/dT on the right interval)."""
    slopes = np.diff(RHO) / np.diff(T_PTS)

    def derivative(T):
        i = np.clip(np.searchsorted(T_PTS, T, side="right") - 1, 0, len(slopes) - 1)
        return -sigma(T) ** 2 * slopes[i]
    return tjh.ConductivityModel(evaluate=sigma, temperature_range=(float(T_PTS[0]), float(T_PTS[-1])),
                                 derivative=derivative)


# -- the J2 reference (amendments 4 and 5) -------------------------------------------------------------------

def _s_over(delta, top_t):
    """(int_{Tm-delta}^{Tm} sigma dT) / delta, exact for the reciprocal law, summed down from Tm."""
    total, left, top = 0.0, delta, top_t
    while left > 0:
        below = T_PTS[T_PTS < top]
        width = min(left, top - (below[-1] if below.size else -np.inf))
        i = min(max(int(np.searchsorted(T_PTS, top, side="left")) - 1, 0), len(T_PTS) - 2)
        m = (RHO[i + 1] - RHO[i]) / (T_PTS[i + 1] - T_PTS[i])
        r_top = float(np.interp(top, T_PTS, RHO))
        total += (-math.log1p(-m * width / r_top) / m) if m != 0 else width / r_top
        left -= width
        top -= width
    return total / delta


def _integrand(u, tm):
    return 2 / math.sqrt(2 * E * E * _s_over(u * u, tm) / K) if u > 0 else 2 / math.sqrt(2 * E * E * float(sigma(tm)) / K)


def _distance(T, tm, eps):
    """The distance from a long side at which the temperature is T (T = Tm - u^2 removes the singularity)."""
    um, ut = math.sqrt(tm - T0), math.sqrt(tm - T)
    breaks = sorted(math.sqrt(tm - x) for x in T_PTS if T0 < x < tm and math.sqrt(tm - x) > ut)
    return quad(_integrand, ut, um, args=(tm,), points=breaks or None, epsabs=0, epsrel=eps, limit=500)[0]


def t_max(eps=1e-13):
    return brentq(lambda tm: _distance(tm, tm, eps) - W / 2, T0 + 1e-6, 1000.0, xtol=1e-13, rtol=1e-15)


def reference(y, tm):
    d = min(y, W - y)
    if d <= 0:
        return T0
    if d >= W / 2:
        return tm
    return brentq(lambda T: _distance(T, tm, 1e-12) - d, T0, tm, xtol=1e-12, rtol=1e-15)


def strip(size, sigma_ref=CU, volts=f"{E * 0.02!r} V", t0="300 K", length_unit="mm"):
    return {"openphysics": "0.3", "name": "J2 strip",
            "geometry": {"version": 1, "components": {"strip": {
                "dimension": "2d", "length_unit": length_unit, "depth": "1 m",
                "domain": {"xmin": 0.0, "xmax": 20.0, "ymin": 0.0, "ymax": 10.0},
                "background": {"material": "cu"}, "features": []}}},
            "materials": {"cu": {"electrical_conductivity": sigma_ref, "thermal_conductivity": "400 W/(m K)"}},
            "mesh": {"element_size": size}, "study": {"type": "single"},
            "results": {"save_fields": False, "plots": False},
            "physics": {"joule": {"type": "joule.temperature2d",
                                  "prescribed_electric_potential": {"left": "0 V", "right": volts},
                                  "prescribed_temperature": {"bottom": t0, "top": t0},
                                  "initial_temperature": t0,
                                  "iteration": {"method": "newton", "temperature_tolerance": "1e-9 K",
                                                "relative_tolerance": 1e-12, "iteration_limit": 200}}}}


def bar(size="0.625 mm", sigma_ref=CU, volts="0.05508613944197478 V", t0="300 K", kind="joule.steady3d"):
    phys = {"type": kind, "prescribed_electric_potential": {"z0": volts, "z1": "0 V"},
            "prescribed_temperature": {"z0": t0, "z1": t0}, "initial_temperature": t0,
            "iteration": {"temperature_tolerance": "1e-9 K"}}
    doc = {"openphysics": "0.3", "name": "bar",
           "geometry": {"version": 1, "components": {"c": {
               "dimension": "3d", "length_unit": "mm",
               "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 10},
               "background": {"material": None},
               "features": [{"name": "stack", "type": "layers", "z0": 0,
                             "layers": [{"name": "rod", "thickness": 10, "material": "cu"}]}]}}},
           "materials": {"cu": {"electrical_conductivity": sigma_ref, "thermal_conductivity": "400 W/(m K)"}},
           "physics": {"j": phys}, "mesh": {"element_size": size}}
    if kind == "joule.transient3d":
        doc["materials"]["cu"]["volumetric_heat_capacity"] = "3.45e6 J/(m^3 K)"
        doc["study"] = {"type": "transient", "time": {"unit": "s", "values": [0, 0.5, 1, 2]}}
    return doc


def _relative(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    assert a.shape == b.shape
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def _codes(exc):
    found = getattr(exc, "diagnostics", None) or [exc]
    return {(getattr(d, "code", None), getattr(d, "path", None)) for d in found}


def _refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    return err.value


# -- J1 ------------------------------------------------------------------------------------------------------

def test_j1_2d_engine_with_the_record_equals_the_test_s_model(monkeypatch):
    real, seen = tjh.solve_temperature_joule_heat, {}

    def spy(mesh, **kwargs):
        seen.update(mesh=mesh, kwargs=kwargs)
        out = real(mesh, **kwargs)
        seen["result"] = out
        return out
    monkeypatch.setattr(tjh, "solve_temperature_joule_heat", spy)
    # written once in mm and degC (A4)
    run(Document.from_dict(strip("1 mm", t0="26.85 degC")), verbose=False)
    kwargs = dict(seen["kwargs"])
    kwargs["electrical_conductivity"] = {r: own_model() for r in kwargs["electrical_conductivity"]}
    own = real(seen["mesh"], **kwargs)
    a, b = seen["result"].coupled, own.coupled
    assert _relative(a.thermal.temperature, b.thermal.temperature) <= 1e-12
    assert _relative(a.electrical.current_density, b.electrical.current_density) <= 1e-12
    assert float(np.max(a.thermal.temperature)) > 370.0            # the table was used well away from 300 K


def test_j1_3d_engine_with_the_record_equals_the_test_s_model(monkeypatch):
    module = galerkin.steady_joule_heat3d
    real, seen = module.solve_steady_temperature_joule_heat_3d, {}

    def spy(*args, **kwargs):
        seen.update(args=args, kwargs=kwargs)
        out = real(*args, **kwargs)
        seen["result"] = out
        return out
    monkeypatch.setattr(module, "solve_steady_temperature_joule_heat_3d", spy)
    run(Document.from_dict(bar(t0="26.85 degC")), verbose=False)
    kwargs = dict(seen["kwargs"])
    sig = kwargs["electrical_conductivity"]
    kwargs["electrical_conductivity"] = ({r: own_model() for r in sig} if isinstance(sig, dict) else own_model())
    own = real(*seen["args"], **kwargs)
    a, b = seen["result"], own
    assert _relative(a.heat.temperature, b.heat.temperature) <= 1e-12
    assert _relative(a.electric.electric_potential, b.electric.electric_potential) <= 1e-12
    assert float(np.max(a.heat.temperature)) > 340.0


# -- J2 ------------------------------------------------------------------------------------------------------

def test_j2_the_reference_is_the_pinned_one_and_its_own_error_is_small():
    assert t_max(1e-13) == pytest.approx(TMAX, rel=1e-12)
    assert abs(t_max(1e-10) - t_max(1e-13)) <= 1e-9
    kink = brentq(lambda y: reference(y, TMAX) - 350.0, 0, W / 2, xtol=1e-12)
    assert 1000 * kink == pytest.approx(KINK_MM, abs=1e-6)
    y = np.linspace(0, W, 20001)
    a = float(sigma(T0)) * E * E / (2 * K)
    bvp = solve_bvp(lambda y_, u: np.vstack([u[1], -sigma(u[0]) * E * E / K]),
                    lambda l, r: np.array([l[0] - T0, r[0] - T0]), y,
                    np.vstack([T0 + a * y * (W - y), a * (W - 2 * y)]), tol=1e-6, max_nodes=2 * 10 ** 6)
    assert bvp.success
    probe = np.linspace(0, W, 41)
    assert max(abs(float(bvp.sol(v)[0]) - reference(float(v), TMAX)) for v in probe) <= 1e-6


def test_j2_strip_against_the_first_integral(record_property):
    errors = []
    for size in ("1 mm", "0.5 mm"):
        r = run(Document.from_dict(strip(size)), verbose=False)
        x, T = np.asarray(r.fields["node_coordinates"]), np.asarray(r.fields["temperature"])
        errors.append(max(abs(float(t) - reference(float(y), TMAX)) for y, t in zip(x[:, 1], T)))
    order = math.log2(errors[0] / errors[1])
    record_property("j2_errors_K", errors)
    record_property("j2_order", order)                        # reported, not gated
    print(f"J2: errors {errors[0]:.4e} K (1 mm), {errors[1]:.4e} K (0.5 mm); order {order:.3f}")
    assert errors[1] <= 1e-3 * (TMAX - T0)


# -- R1 ------------------------------------------------------------------------------------------------------

def _named(words):
    assert CU in words and "1357.6" in words and "150" in words and "not extrapolated" in words, words


def test_r1_2d_initial_temperature_outside_the_table_is_refused_before_the_solve():
    with pytest.raises(DocumentError) as err:
        Document.from_dict(strip("1 mm", t0="100 K"))
    assert ("E-DOMAIN", "physics.joule.initial_temperature") in _codes(err.value), _codes(err.value)
    words = str(err.value)
    _named(words)
    assert "100.0 K lies outside the electrical conductivity table physmat:copper_vs_temperature (materials.cu, " \
           "as entered), which covers 150.0 to 1357.6 K" in words, words


def test_r1_3d_initial_temperature_outside_the_table_is_refused_before_the_solve():
    with pytest.raises(DocumentError) as err:
        Document.from_dict(bar(t0="100 K"))
    assert ("E-DOMAIN", "physics.j.initial_temperature") in _codes(err.value), _codes(err.value)
    _named(str(err.value))


def test_r1_2d_a_solve_that_leaves_the_table_is_named():
    exc = _refusal(strip("1 mm", volts="1.5 V"))
    assert ("E-DOMAIN", "materials.cu.electrical_conductivity") in _codes(exc), _codes(exc)
    words = str(exc)
    _named(words)
    assert "the solve reached 300 to" in words and "in region 'background'" in words, words


def test_r1_3d_steady_a_solve_that_leaves_the_table_names_the_iteration():
    exc = _refusal(bar(volts="1.6525841832592434 V"))
    assert ("E-DOMAIN", "materials.cu.electrical_conductivity") in _codes(exc), _codes(exc)
    words = str(exc)
    _named(words)
    assert "in Picard iteration 1 the temperature of material cu reached" in words, words


def test_r1_3d_transient_a_solve_that_leaves_the_table_names_the_step():
    exc = _refusal(bar(volts="1.6525841832592434 V", kind="joule.transient3d"))
    assert ("E-DOMAIN", "materials.cu.electrical_conductivity") in _codes(exc), _codes(exc)
    words = str(exc)
    _named(words)
    assert "during the time step from 0 s to 0.5 s the temperature of material cu reached" in words, words


def test_r1_3d_transient_with_the_record_runs():
    r = run(Document.from_dict(bar(kind="joule.transient3d")), verbose=False)
    assert 300.0 < float(np.max(r.temperature)) < 1357.6


@pytest.mark.parametrize("ref,why", [("physmat:copper", "gives no electrical_conductivity"),
                                     ("physmat:silicon_vs_temperature", "gives no electrical_conductivity")])
def test_r1_a_record_without_the_table_is_refused_with_the_reason(ref, why):
    with pytest.raises(DocumentError) as err:
        Document.from_dict(strip("1 mm", sigma_ref=ref))
    assert ("E-CONTRACT", "materials.cu.electrical_conductivity") in _codes(err.value), _codes(err.value)
    assert f'"{ref}" {why}' in str(err.value)


def test_r1_a2_a_linear_resistivity_key_beside_the_table_is_two_definitions():
    doc = strip("1 mm")
    doc["materials"]["cu"]["resistivity_temperature_coefficient"] = "0.004 1/K"
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    assert ("E-CONTRACT", "materials.cu.electrical_conductivity") in _codes(err.value), _codes(err.value)
    assert (f'materials.cu.electrical_conductivity: "{CU}" defines sigma(T) by its table, and '
            "resistivity_temperature_coefficient beside it would define it a second time") in str(err.value)


def test_r1_a_kind_that_evaluates_no_sigma_t_refuses_the_reference():
    doc = strip("1 mm")
    doc["physics"] = {"e": {"type": "electric.steady2d",
                            "prescribed_electric_potential": {"left": "0 V", "right": "0.15 V"}}}
    doc["materials"]["cu"].pop("thermal_conductivity")
    with pytest.raises(DocumentError) as err:
        Document.from_dict(doc)
    assert ("E-CONTRACT", "materials.cu.electrical_conductivity") in _codes(err.value), _codes(err.value)
    assert f'"{CU}" names a temperature table; a conductivity model needs an evaluation temperature' \
        in str(err.value)


# -- R2 ------------------------------------------------------------------------------------------------------

def _entry_checks(entry):
    assert entry["model"] == "temperature_table" and entry["record"] == CU
    assert entry["interpolation"] == "reciprocal_of_linear" and entry["points"] == len(T_PTS)
    assert entry["temperature_range"] == {"unit": "K", "values": [150.0, 1357.6]}
    assert entry["relative_uncertainty"] == SIGMA.relative_uncertainty and entry["source"] == SIGMA.source


def test_r2_2d_and_3d_summaries_name_the_record_and_its_source():
    r2 = run(Document.from_dict(strip("1 mm")), verbose=False)
    _entry_checks(r2.summary()["regions"]["background"]["electrical_conductivity"])
    r3 = run(Document.from_dict(bar()), verbose=False)
    _entry_checks(r3.summary()["regions"]["cu"]["electrical_conductivity"])
    words = Document.from_dict(strip("1 mm")).summary()
    assert (f"material cu: electrical_conductivity {CU} (electrical_conductivity temperature table, 20 points, 150 "
            "to 1357.6 K, 1/sigma linear, not extrapolated (physmat, relative uncertainty 4.5%; Matula, R.A.") \
        in words, words


def test_r2_the_reference_survives_save_and_load(tmp_path):
    doc = Document.from_dict(strip("1 mm"))
    path = tmp_path / "doc.json"
    doc.save(path)
    back = Document.load(path)
    assert back.to_dict()["materials"]["cu"]["electrical_conductivity"] == CU
    assert back.si["materials"]["cu"]["electrical_conductivity"] == doc.si["materials"]["cu"]["electrical_conductivity"]
