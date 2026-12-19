# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""physmat's nonlinear records: magnetization curves and hyperelastic constants.

Checks of the sourced data (decimal rule, B = J + mu0 H, the cross-check rule), the interpolation and
its range refusal, closed forms of the hyperelastic constants, and the hand-off to galerkin's B-H curve
and hyperelastic solver. docs/packages/physmat/overview.md describes the records.
"""
import copy
import json
from fractions import Fraction
from importlib import resources

import numpy as np
import pytest
from scipy.constants import mu_0

import physmat
from physmat import _nonlinear

DATA = json.loads(resources.files("physmat").joinpath("nonlinear_materials.json").read_text(encoding="utf-8"))
CURVES = [r["name"] for r in DATA["materials"] if "magnetization_curve" in r["properties"]]
OGDEN = [r["name"] for r in DATA["materials"] if "hyperelastic_ogden" in r["properties"]]


def _prop(name, key):
    return physmat.material(name).properties[key]


def test_names_are_listed_found_and_disjoint_from_the_other_libraries():
    names = physmat.nonlinear_names()
    assert names == [r["name"] for r in DATA["materials"]] and len(names) == len(set(names)) == 17
    assert len(CURVES) == 16 and OGDEN == ["natural_rubber_treloar_1944"]
    others = set(physmat.names()) | set(physmat.thermomechanical_names()) | set(physmat.temperature_table_names())
    assert not set(names) & others
    for name in names:
        assert physmat.material(name).name == name and physmat.material(name).optical is None


# ---- N1 the transcription, pinned ---------------------------------------------------------------------------
# The printed typical polarization J (T) at 2500, 5000, 10000 A/m, primary then second, as read twice (text layer
# and page image) by the study; a change of the data file's numbers must fail here.
TRANSCRIBED = {
    "electrical_steel_m270_35a": (1.60, 1.69, 1.80, 1.54, 1.65, 1.77),
    "electrical_steel_m300_35a": (1.53, 1.62, 1.74, 1.55, 1.65, 1.78),
    "electrical_steel_m330_35a": (1.56, 1.65, 1.77, 1.56, 1.66, 1.78),
    "electrical_steel_m310_50a": (1.53, 1.62, 1.74, 1.57, 1.66, 1.79),
    "electrical_steel_m330_50a": (1.53, 1.62, 1.74, 1.58, 1.67, 1.79),
    "electrical_steel_m350_50a": (1.58, 1.67, 1.78, 1.58, 1.67, 1.79),
    "electrical_steel_m400_50a": (1.59, 1.67, 1.79, 1.58, 1.67, 1.79),
    "electrical_steel_m470_50a": (1.59, 1.67, 1.79, 1.58, 1.67, 1.79),
    "electrical_steel_m530_50a": (1.61, 1.70, 1.81, 1.59, 1.68, 1.80),
    "electrical_steel_m600_50a": (1.63, 1.71, 1.82, 1.63, 1.72, 1.83),
    "electrical_steel_m700_50a": (1.62, 1.71, 1.82, 1.64, 1.72, 1.84),
    "electrical_steel_m800_50a": (1.63, 1.71, 1.82, 1.65, 1.74, 1.85),
    "electrical_steel_m400_65a": (1.57, 1.66, 1.78, 1.58, 1.68, 1.79),
    "electrical_steel_m470_65a": (1.60, 1.69, 1.80, 1.59, 1.68, 1.80),
    "electrical_steel_m600_65a": (1.62, 1.71, 1.82, 1.60, 1.69, 1.80),
    "electrical_steel_m800_65a": (1.64, 1.73, 1.84, 1.65, 1.74, 1.85),
}


def test_n1_data_file_holds_the_transcribed_numbers():
    assert set(TRANSCRIBED) == set(CURVES)
    for r in DATA["materials"]:
        if r["name"] not in TRANSCRIBED:
            continue
        entry = r["properties"]["magnetization_curve"]
        printed = [float(j) for _, j in entry["source_points"]] + [float(j) for _, j in entry["second"]["source_points"]]
        assert tuple(printed) == TRANSCRIBED[r["name"]]
        assert [h for h, _ in entry["source_points"]] == [h for h, _ in entry["second"]["source_points"]] == \
            ["2500", "5000", "10000"]
    ogden = next(r for r in DATA["materials"] if r["name"] == "natural_rubber_treloar_1944")["properties"][
        "hyperelastic_ogden"]
    assert ogden["parameters"] == {"mu": ["6.3", "-0.1", "0.012"], "alpha": ["1.3", "-2.0", "5.0"]}
    assert ogden["second"]["parameters"] == {"mu": ["0.3829", "1.309E-3", "1.545E-2"],
                                             "alpha": ["1.452", "5.489", "-1.875"]}
    assert (ogden["scale"], ogden["second"]["scale"], ogden["second"]["moduli_convention"]) == \
        ("98066.5", "1000000", "abaqus")


# ---- N2 decimal rule and B = J + mu0 H ----------------------------------------------------------------------
@pytest.mark.parametrize("name", CURVES)
def test_n2_curve_points_are_the_printed_values_in_si(name):
    entry = next(r for r in DATA["materials"] if r["name"] == name)["properties"]["magnetization_curve"]
    curve = _prop(name, "magnetization_curve").value
    assert entry["printed"] == "polarization"
    for (h_text, j_text), h, b, j in zip(entry["source_points"], curve.magnetic_field, curve.magnetic_flux_density,
                                         curve.polarization):
        assert h == float(Fraction(h_text)) and j == float(Fraction(j_text))
        exact = Fraction(j_text) + Fraction(mu_0) * Fraction(h_text)
        assert b == float(exact)                                   # rounded once
        assert abs(b - (j + mu_0 * h)) <= 1e-15 * b


def test_n2_ogden_constants_are_the_printed_values_in_si():
    o = _prop("natural_rubber_treloar_1944", "hyperelastic_ogden").value
    assert o.moduli == tuple(float(Fraction(m) * Fraction("98066.5")) for m in ("6.3", "-0.1", "0.012"))
    assert o.exponents == (1.3, -2.0, 5.0) and o.stretch_range == (1.0, 7.6)
    assert o.shear_modulus == pytest.approx(0.5 * 98066.5 * (6.3 * 1.3 + 0.1 * 2.0 + 0.012 * 5.0), rel=1e-15)
    assert o.terms == tuple(zip(o.moduli, o.exponents))


# ---- N3 cross-check rule --------------------------------------------------------------------------------------
def _independent_spreads():
    """The largest spreads, recomputed from the printed numbers with plain floats (not the loader's code)."""
    b = lambda j, h: j + mu_0 * h                                   # noqa: E731
    m270 = abs(b(1.60, 2500) - b(1.54, 2500)) / ((b(1.60, 2500) + b(1.54, 2500)) / 2)
    m330 = abs(b(1.53, 2500) - b(1.58, 2500)) / ((b(1.53, 2500) + b(1.58, 2500)) / 2)
    k = 98066.5
    og = [(6.3 * k, 1.3), (-0.1 * k, -2.0), (0.012 * k, 5.0)]
    abq = [(2 * m * 1e6 / a, a) for m, a in ((0.3829, 1.452), (1.309e-3, 5.489), (1.545e-2, -1.875))]
    p = lambda terms, x: sum(m * (x ** (a - 1) - x ** (-a / 2 - 1)) for m, a in terms)   # noqa: E731
    lams = 1 + 0.25 * np.arange(1, 27)                              # 1.25 ... 7.5
    rub = max(abs(p(og, x) - p(abq, x)) / ((p(og, x) + p(abq, x)) / 2) for x in lams)
    return {"electrical_steel_m270_35a": (m270, 2500.0), "electrical_steel_m330_50a": (m330, 2500.0),
            "natural_rubber_treloar_1944": (rub, 7.5)}


SPREADS = _independent_spreads()


def test_n3_spreads_and_verdicts():
    assessed = _nonlinear._LOADED.assessments
    assert len(assessed) == 17
    for (name, key), (worst, at, count, wide) in assessed.items():
        tol = DATA["tolerances"][DATA_CLASS[name]][key]
        assert worst <= 2 * tol and wide == (worst > tol)
        if name in SPREADS:
            assert worst == pytest.approx(SPREADS[name][0], rel=1e-12) and at == SPREADS[name][1]
        prop = _prop(name, key)
        assert ("wide" in prop.cross_check) == wide and prop.relative_uncertainty == pytest.approx(worst, rel=1e-12)
    assert [n for (n, _), v in assessed.items() if v[3]] == ["natural_rubber_treloar_1944"]
    assert all(assessed[(n, "magnetization_curve")][2] == 3 for n in CURVES)


DATA_CLASS = {r["name"]: r["class"] for r in DATA["materials"]}


def _broken(mutate):
    data = copy.deepcopy(DATA)
    mutate(data)
    return data


def test_n3_n11_loader_refuses_a_record_beyond_twice_the_tolerance_or_without_a_second_source():
    def far(d):
        d["materials"][0]["properties"]["magnetization_curve"]["second"]["source_points"][0][1] = "1.20"
    with pytest.raises(ValueError, match="exceeds twice the class B tolerance"):
        _nonlinear.load(_broken(far))

    def single(d):
        del d["materials"][0]["properties"]["magnetization_curve"]["second"]
    with pytest.raises(ValueError, match="no independent second source: not entered"):
        _nonlinear.load(_broken(single))

    def disjoint(d):
        d["materials"][0]["properties"]["magnetization_curve"]["second"]["source_points"] = [["20000", "1.9"],
                                                                                             ["30000", "2.0"]]
    with pytest.raises(ValueError, match="covers none"):
        _nonlinear.load(_broken(disjoint))
    assert len(_nonlinear.load(DATA).materials) == 17


def test_n11_every_candidate_is_entered_or_listed_as_not_entered():
    out = {(e["name"], e["property"]) for e in DATA["not_entered"]}
    assert {("natural_rubber_treloar_1944", "hyperelastic_mooney_rivlin"), ("copper_ofhc", "flow_curve"),
            ("aluminum_6061_t6", "flow_curve"), ("sac305", "flow_curve"),
            ("electrical_steel_m19_29ga_dc", "magnetization_curve")} <= out
    for e in DATA["not_entered"]:
        assert e["reason"] and e["name"] not in physmat.nonlinear_names() or e["property"] not in \
            physmat.material(e["name"]).properties


def test_every_property_records_its_redistribution_and_condition():
    for r in DATA["materials"]:
        for entry in r["properties"].values():
            assert entry["redistribution"] and entry["second"]["redistribution"] and entry["condition"]
            assert entry["independence"].startswith("independent")


# ---- N4 interpolation --------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", CURVES)
def test_n4_curve_is_linear_and_its_inverse_is_exact(name):
    curve = _prop(name, "magnetization_curve").value
    h, b = np.array(curve.magnetic_field), np.array(curve.magnetic_flux_density)
    assert np.all(curve.flux_density(magnetic_field=h) == b)
    assert np.all(curve.field_strength(magnetic_flux_density=b) == h)
    hs = np.linspace(h[0], h[-1], 200)
    back = curve.field_strength(magnetic_flux_density=curve.flux_density(magnetic_field=hs))
    assert np.max(np.abs(back - hs) / hs) <= 1e-12
    mid = (h[0] + h[1]) / 2
    assert curve.flux_density(magnetic_field=mid) == pytest.approx((b[0] + b[1]) / 2, rel=1e-15)
    got_b, got_h = curve.bh_points()
    assert np.all(got_b == b) and np.all(got_h == h) and curve.range_h == (h[0], h[-1])


# ---- N5 hyperelastic closed forms --------------------------------------------------------------------------
def _energy(o, stretches):
    s = np.asarray(stretches, dtype=float)
    return sum(m / a * (np.sum(s ** a) - 3) for m, a in zip(o.moduli, o.exponents))


def test_n5_uniaxial_stress_is_the_derivative_of_the_energy():
    o = _prop("natural_rubber_treloar_1944", "hyperelastic_ogden").value
    for lam in np.linspace(1.1, 7.5, 10):
        d = 1e-6 * lam
        w = [_energy(o, (x, x ** -0.5, x ** -0.5)) for x in (lam - d, lam + d)]
        fd = (w[1] - w[0]) / (2 * d)
        assert o.uniaxial_nominal_stress(stretch=lam) == pytest.approx(fd, rel=1e-6)
    d = 1e-5
    slope = (o.uniaxial_nominal_stress(stretch=1 + d) - o.uniaxial_nominal_stress(stretch=1.0)) / d
    assert slope / 3 == pytest.approx(o.shear_modulus, rel=1e-4)      # P'(1) = 3 mu (forward difference)
    assert o.uniaxial_nominal_stress(stretch=1.0) == 0.0


# ---- N6 range refusal --------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", CURVES[:3])
def test_n6_curves_refuse_outside_their_points(name):
    curve = _prop(name, "magnetization_curve").value
    (h0, h1), (b0, b1) = curve.range_h, curve.range_b
    for h in (h0 * (1 - 1e-9), h1 * (1 + 1e-9), h0 - 2500.0, h1 + 5000.0, 0.0):
        with pytest.raises(physmat.OutOfRange, match=f"{name}.magnetization_curve: field strength .* outside the "
                                                     "source's range"):
            curve.flux_density(magnetic_field=h)
    with pytest.raises(physmat.OutOfRange, match="not extrapolated"):
        curve.flux_density(magnetic_field=[h0, (h0 + h1) / 2, h1 + 1])
    for b in (b0 * (1 - 1e-9), b1 * (1 + 1e-9)):
        with pytest.raises(physmat.OutOfRange, match="flux density"):
            curve.field_strength(magnetic_flux_density=b)
    with pytest.raises(ValueError, match="NaN"):
        curve.flux_density(magnetic_field=np.nan)
    assert curve.flux_density(magnetic_field=h0) == b0 and curve.flux_density(magnetic_field=h1) == b1
    with pytest.raises(TypeError):
        curve.flux_density(magnetic_field="5000 A/m")


def test_n6_ogden_refuses_outside_the_fitted_range():
    o = _prop("natural_rubber_treloar_1944", "hyperelastic_ogden").value
    for lam in (1 - 1e-9, 0.5, 7.6 * (1 + 1e-9), 8.0):
        with pytest.raises(physmat.OutOfRange, match="natural_rubber_treloar_1944.hyperelastic_ogden: stretch"):
            o.uniaxial_nominal_stress(stretch=lam)
    with pytest.raises(ValueError, match="NaN"):
        o.uniaxial_nominal_stress(stretch=np.nan)
    assert np.all(np.isfinite(o.uniaxial_nominal_stress(stretch=[1.0, 7.6])))


def test_n6_no_extrapolation_switch_exists():
    import inspect
    source = inspect.getsource(_nonlinear)
    for word in ("extrapolate=", "strict=", "clamp"):
        assert word not in source


# ---- N7 galerkin hand-off: B-H ----------------------------------------------------------------------------
@pytest.mark.parametrize("name", CURVES)
def test_n7_galerkin_bh_curve_takes_the_points(name):
    from galerkin import _bh_laws
    from galerkin.magnetostatics import BHCurve
    b, h = _prop(name, "magnetization_curve").value.bh_points()
    curve = BHCurve(magnetic_flux_density=np.r_[0.0, b], magnetic_field=np.r_[0.0, h])   # the origin is the user's
    law = _bh_laws.material_law(curve)
    assert np.max(np.abs(law.h(b) - h) / h) <= 1e-12


# ---- N8 galerkin hand-off: hyperelastic -------------------------------------------------------------------
def test_n8_galerkin_ogden_uniaxial_cube_matches_the_incompressible_record():
    from galerkin.hyperelasticity3d import Ogden, solve_hyperelastic_3d
    from galerkin.mesh3d import box_mesh
    o = _prop("natural_rubber_treloar_1944", "hyperelastic_ogden").value
    nu, stretch = 0.4999, 1.5
    mesh = box_mesh(1.0, 1.0, 1.0, 1, 1, 1)
    prescribed = {}
    for tag, c in (("x0", 0), ("y0", 1), ("z0", 2)):
        prescribed.update({(int(n), c): 0.0 for n in mesh.boundary[tag]})
    prescribed.update({(int(n), 0): stretch - 1.0 for n in mesh.boundary["x1"]})
    r = solve_hyperelastic_3d(mesh, youngs_modulus=2 * o.shear_modulus * (1 + nu), poisson_ratio=nu,
                              prescribed_displacement=prescribed, model=Ogden(o.terms), load_steps=10)
    p = r.first_piola_kirchhoff_stress[..., 0, 0]
    want = o.uniaxial_nominal_stress(stretch=stretch)
    assert np.max(np.abs(p - want)) <= 0.01 * want
