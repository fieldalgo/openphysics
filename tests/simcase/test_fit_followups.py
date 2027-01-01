# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""simcase.fit's follow-ups (the parameter-fit study, amendments 6 and 6a), each gate with its registered threshold:

* O1-O6: a parameter that one curve determines is named at that curve when the other curves check it only to a
  standard error F = SE_add / SE_c more than 10 times larger; SE_add from the split problem (the curve given its own
  copy of the parameter, every other parameter shared), infinite when the parameter is then not determined;
* C1-C5: point, port, contact and coil names that a CSV writes are refused when they start with "=", "@", a tab or a
  carriage return; "+" and "-" are kept, and every CSV cell is the name as written;
* S1-S5: a strict fit runs to its end as without strict, then refuses an unacknowledged warning with
  ``E-FIT-STRICT`` and carries the finished result.
"""
from __future__ import annotations

import copy
import math
import re
from pathlib import Path

import numpy as np
import pytest

from simcase import FitError, fit
from simcase import parameter_fit as driver

PACKAGE = Path(driver.__file__).parent


def rows(prefix, y, sigma=None):
    return [{"name": f"{prefix}{i}", "result": f"y[{i}]", "value": float(v), **({} if sigma is None else
                                                                               {"sigma": float(sigma)})}
            for i, v in enumerate(y)]


def split_factor(XA, XB, j):
    """F by hand (amendment 6a): SE of j from the stacked information with A's rows on their own copy of j, over
    A's own-fit SE of j. XA, XB: the noise-scaled designs (rows / sigma) in the same parameter columns."""
    own = math.sqrt(np.linalg.inv(XA.T @ XA)[j, j])
    n = XA.shape[1]
    A = np.zeros((XA.shape[0], n + 1))
    A[:, :n] = XA
    A[:, n] = XA[:, j]
    A[:, j] = 0.0
    B = np.hstack([XB, np.zeros((XB.shape[0], 1))])
    S = np.vstack([A, B])
    keep = [k for k in range(n + 1) if np.linalg.norm(S[:, k]) > 0]
    info = S[:, keep].T @ S[:, keep]
    if np.linalg.matrix_rank(info) < len(keep) or j not in keep:
        return math.inf
    return math.sqrt(np.linalg.inv(info)[keep.index(j), keep.index(j)]) / own


def two_lines(x, sa, sb, b_model="line", seed=0):
    rng = np.random.default_rng(seed)
    ya = 1 + 2 * x + rng.normal(0, sa, x.size)
    if b_model == "line":
        yb, mb = 1 + 2 * x + rng.normal(0, sb, x.size), (lambda v: {"y": v["a"] + v["b"] * x})
    else:
        yb, mb = 3 + rng.normal(0, sb, x.size), (lambda v: {"y": (v["a"] + v["b"]) * np.ones(x.size)})
    params = [{"name": "a", "lower": -10, "upper": 10, "start": 0.5},
              {"name": "b", "lower": -10, "upper": 10, "start": 0.5}]
    return {"parameters": params,
            "curves": [{"name": "A", "model": lambda v: {"y": v["a"] + v["b"] * x}, "data": rows("A", ya), "sigma": sa},
                       {"name": "B", "model": mb, "data": rows("B", yb), "sigma": sb}]}


def named(result):
    return {p["name"]: p.get("one_curve") for p in result.parameters}


X01 = np.linspace(0.0, 1.0, 20)
XPM = np.linspace(-1.0, 1.0, 20)


# -- O1-O6 ---------------------------------------------------------------------------------------------------------

def test_o1_the_reviewers_case():
    D = np.column_stack([np.ones(20), X01])
    result = fit(two_lines(X01, 0.1, 1000.0))
    assert result.status == "converged", result.message
    for j, name in enumerate("ab"):
        want = split_factor(D / 0.1, D / 1000.0, j)
        got = named(result)[name]
        assert got["curve"] == "A" and got["factor"] == pytest.approx(want, rel=1e-6), (got, want)
        print(f"O1: F({name}) = {got['factor']:.6g} (prototype 5189)")
    result = fit(two_lines(X01, 0.1, 0.1))
    assert named(result) == {"a": None, "b": None}
    print(f"O1: with B at sigma 0.1, F = {split_factor(D / 0.1, D / 0.1, 0):.4g} (prototype 0.797)")


@pytest.mark.parametrize("ratio, want", [(9.0, False), (11.0, True)])
def test_o2_the_boundary_on_an_uncorrelated_design(ratio, want):
    D = np.column_stack([np.ones(20), XPM])
    result = fit(two_lines(XPM, 0.1, 0.1 * ratio))
    assert result.status == "converged", result.message
    for j, name in enumerate("ab"):
        assert split_factor(D / 0.1, D / (0.1 * ratio), j) == pytest.approx(ratio, rel=1e-9)
        got = named(result)[name]
        assert (got is not None) == want
        if want:
            assert got["factor"] == pytest.approx(ratio, rel=1e-9) and got["curve"] == "A"
    flags = {p["name"]: p["flags"] for p in result.parameters}
    if want:
        assert flags["a"] == ["only curve 'A' determines a well; the other curves check it only to a standard error "
                              "11 times larger"], flags


@pytest.mark.parametrize("s", [0.1, 100.0])
def test_o3_a_combination_the_other_curve_sees(s):
    DA = np.column_stack([np.ones(20), X01]) / 0.1
    DB = np.ones((20, 2)) / s
    result = fit(two_lines(X01, 0.1, s, b_model="sum"))
    assert result.status == "converged", result.message
    for j, name in enumerate("ab"):
        want = split_factor(DA, DB, j)
        got = named(result)[name]
        print(f"O3 s={s}: F({name}) = {want:.4g}")
        assert (got is not None) == (want > 10)
        if got is not None:
            assert got["factor"] == pytest.approx(want, rel=1e-9)


def test_o4_an_offset_only_its_own_curve_sees():
    rng = np.random.default_rng(4)
    spec = two_lines(X01, 0.1, 0.1)
    spec["parameters"].append({"name": "d", "lower": -5, "upper": 5, "start": 0})
    spec["curves"].append({"name": "D", "model": lambda v: {"y": v["a"] + v["d"] * X01}, "sigma": 0.1,
                           "data": rows("D", 1 + 0.5 * X01 + rng.normal(0, 0.1, 20))})
    result = fit(spec)
    assert named(result)["d"] == {"curve": "D", "factor": None}
    flags = {p["name"]: p["flags"] for p in result.parameters}
    assert flags["d"] == ["only curve 'D' determines d; nothing else in these data checks it"]


def test_o6_the_review_case_where_the_difference_formula_fails():
    rng = np.random.default_rng(6)
    u = rng.normal(size=20)
    u /= np.linalg.norm(u)
    z = rng.normal(size=20)
    z -= (z @ u) * u
    z /= np.linalg.norm(z)
    v = 0.9 * u + math.sqrt(1 - 0.81) * z
    assert u @ v == pytest.approx(0.9, abs=1e-12)
    ya = 1.0 * u + 2.0 * v + rng.normal(0, 0.1, 20)
    yb = 2.0 + rng.normal(0, 1e-3, 20)
    spec = {"parameters": [{"name": "j", "lower": -10, "upper": 10, "start": 0.5},
                           {"name": "k", "lower": -10, "upper": 10, "start": 0.5}],
            "curves": [{"name": "A", "model": lambda p: {"y": p["j"] * u + p["k"] * v}, "data": rows("A", ya),
                        "sigma": 0.1},
                       {"name": "B", "model": lambda p: {"y": p["k"] * np.ones(20)}, "parameters": ["k"],
                        "data": rows("B", yb), "sigma": 1e-3}]}
    result = fit(spec)
    assert result.status == "converged", result.message
    assert named(result)["j"] == {"curve": "A", "factor": None}
    # amendment 6's difference formula would give F = sqrt(1 - r^2) / r = 0.48 here (K78)
    a, b, c = 1.0, 0.9, 1.0
    print(f"O6: amendment 6's F would be {math.sqrt(a * c / b ** 2 - 1):.3g}")
    # k: B determines it far better; A checks it with j free
    XA, XB = np.column_stack([u, v]) / 0.1, np.column_stack([np.zeros(20), np.ones(20)]) / 1e-3
    own_b = 1e-3 / math.sqrt(20)
    se_add = math.sqrt(np.linalg.inv(XA.T @ XA)[1, 1])        # A's rows with j free, nothing else shared
    want = se_add / own_b
    got = named(result)["k"]
    print(f"O6: F(k) at curve B = {want:.6g}")
    assert (got is not None) == (want > 10) and got["curve"] == "B" and got["factor"] == pytest.approx(want, rel=1e-9)


# -- C1-C5 ---------------------------------------------------------------------------------------------------------

def writers():
    """Every module of simcase with a csv writer, and whether its rows carry a name a document gives."""
    found = {}
    for path in sorted(PACKAGE.rglob("*.py")):
        text = path.read_text(encoding="utf-8")
        if "csv.writer(" in text:
            found[path.relative_to(PACKAGE).as_posix()] = text
    return found


# the other writers, with what they write
NAMELESS = {"multiphysics_sweep.py": "fixed headers, numbers, statuses and codes of simcase; a document's names only in headers "
                                     "behind a physics name, which is an identifier when the document is read",
            "studio/modes3d_runs.py": "mode numbers and fixed headers",
            "studio/prestressed_modes3d_runs.py": "mode numbers and fixed headers",
            "studio/rotating3d_runs.py": "numbers, true or false, forward or backward, and fixed headers"}


# CSV text written by hand, not with csv.writer, and what its cells hold (fit amendment 6c, R2)
HAND_WRITTEN = {"mechanics_explicit3d.py": "history.csv: fixed headers and numbers",
                "studio/cad_sweep.py": "names behind fixed prefixes (bodies/, conditions_w/, reactions_n/, ...) and numbers"}


def hand_written():
    return sorted(path.relative_to(PACKAGE).as_posix() for path in PACKAGE.rglob("*.py")
                  if re.search(r'"\\n"\.join\(\[","\.join|",".join\(_cell', path.read_text(encoding="utf-8")))


def test_c1d_every_hand_written_csv_is_listed():
    assert hand_written() == sorted(HAND_WRITTEN), hand_written()


def test_c1_every_csv_writer_is_listed():
    from simcase import _csv_names
    found = set(writers())
    assert found == set(_csv_names.WRITERS) | set(NAMELESS), sorted(found ^ (set(_csv_names.WRITERS) | set(NAMELESS)))
    for module in _csv_names.WRITERS:
        text = (PACKAGE / module).read_text(encoding="utf-8")
        assert module == "studio/driven3d_runs.py" or "_csv_names import check" in text \
            or "check_csv_name(" in text, module


@pytest.mark.parametrize("name, words", [("=1+1", "'='"), ("@sum", "'@'"), ("\tx", "a tab"), ("\rx", "a carriage return")])
def test_c2_a_formula_name_is_refused_before_any_run(name, words):
    from simcase import _csv_names
    from simcase.diagnostics import DocumentError
    with pytest.raises(DocumentError) as caught:
        _csv_names.check(name, "physics.s.response_points." + name)
    assert caught.value.code == "E-NAME-FORMULA" and caught.value.path == "physics.s.response_points." + name
    assert words in str(caught.value) and "a spreadsheet reads as a formula" in str(caught.value)


@pytest.mark.parametrize("name", ["+x", "-z", "-x face", "x", "'=a"])
def test_c3_other_names_are_accepted(name):
    from simcase import _csv_names
    _csv_names.check(name, "anywhere")


def test_c3_the_fit_reads_a_user_csv_with_a_minus_name_as_before(tmp_path):
    x = np.linspace(0, 1, 6)
    (tmp_path / "data.csv").write_text("name,value,result\n" + "".join(f"-x face {i},{float(1 + 2 * v)!r},y[{i}]\n"
                                                                       for i, v in enumerate(x)), encoding="utf-8")
    spec = {"parameters": [{"name": "a", "lower": -5, "upper": 5, "start": 0},
                           {"name": "b", "lower": -5, "upper": 5, "start": 0}], "data": {"csv": str(tmp_path / "data.csv")}}
    result = fit(spec, model=lambda v: {"y": v["a"] + v["b"] * x})
    assert [r["name"] for r in result.residuals] == [f"-x face {i}" for i in range(6)]
    assert result.status == "converged"


# copies of the test documents of each kind (tests/simcase/test_response_points3d.py, test_em_driven3d.py and
# test_semiconductor2d.py), the smallest that pass validation

def rod(points):
    physics = {"type": "mechanics.harmonic3d", "supports": {"left": "fixed", "bottom": "roller", "z0": "roller"},
               "traction": {"right": ["1e6 Pa", "0 Pa", "0 Pa"]}, "element_order": 1,
               "frequency": {"unit": "Hz", "values": [3000.0]}, "response_points": points}
    return {"openphysics": "0.3", "name": "rod",
            "geometry": {"version": 1, "components": {"rod": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 100, "ymin": 0, "ymax": 5, "zmin": 0, "zmax": 5},
                "background": {"material": None},
                "features": [{"name": "rod", "type": "layers", "z0": 0,
                              "layers": [{"name": "rod", "thickness": 5, "material": "m"}]}]}}},
            "materials": {"m": {"youngs_modulus": "2e11 Pa", "poisson_ratio": 0.0, "mass_density": "8000 kg/m^3"}},
            "physics": {"p": physics}, "mesh": {"element_size": "5 mm"}, "study": {"type": "single"}}


def guide(ports):
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.012, "zmin": 0, "zmax": 0.02},
            "background": {"material": "physmat:vacuum"}, "features": [],
            "selections": {"a": {"boundary": "domain.z0"}, "b": {"boundary": "domain.z1"}}}
    return {"openphysics": "0.3", "name": "toy guide", "geometry": {"version": 1, "components": {"g": comp}},
            "materials": {}, "physics": {"em1": {"type": "em.driven3d", "frequency": "7 GHz", "ports": ports}},
            "mesh": {"element_size": "0.01 m"}}


def device(contact):
    def doping(donors, acceptors):
        return {"donor_concentration": f"{donors} 1/m^3", "acceptor_concentration": f"{acceptors} 1/m^3"}
    physics = {"type": "semiconductor.steady2d", "temperature": "300 K", "statistics": "boltzmann",
               "recombination": [], "doping": {"background": doping(0, 1e22), "n_side": doping(1e22, 0)},
               "contacts": {contact: {"type": "ohmic", "boundary": "left", "voltage": "0 V"},
                            "cathode": {"type": "ohmic", "boundary": "right", "voltage": "0 V"}}}
    comp = {"dimension": "2d", "length_unit": "m", "depth": None,
            "domain": {"xmin": 0, "xmax": 2e-6, "ymin": 0, "ymax": 1e-8}, "background": {"material": "si"},
            "features": [{"name": "n_side", "type": "rect", "x": 1e-6, "y": 0, "w": 1e-6, "h": 1e-8, "material": "si"}]}
    si = {"relative_permittivity": 11.7, "intrinsic_carrier_concentration": "1e16 1/m^3",
          "electron_mobility": "0.14 m^2/(V s)", "hole_mobility": "0.045 m^2/(V s)"}
    return {"openphysics": "0.3", "name": "device", "geometry": {"version": 1, "components": {"dev": comp}},
            "materials": {"si": si}, "physics": {"dev": physics}, "mesh": {"element_size": "1e-8 m"}}


def documents(name):
    import em_axisymmetric_documents as ax
    eddy = ax.cylinder("1 kHz", element_size="0.5 mm")
    eddy["physics"]["em"]["coils"] = {name: eddy["physics"]["em"]["coils"]["coil"]}
    tm0 = ax.radial_line("1 GHz", "0.05 mm", ports=(name, "right"))
    transient = rod({name: ["100 mm", "0 mm", "0 mm"]})
    transient["physics"]["p"]["type"] = "mechanics.transient3d"
    transient["physics"]["p"].pop("frequency")
    transient["study"] = {"type": "transient", "time": {"unit": "us", "values": [0.0, 1.0, 2.0]}}
    return {"response point (harmonic)": (rod({name: ["100 mm", "0 mm", "0 mm"]}), f"physics.p.response_points.{name}"),
            "response point (transient)": (transient, f"physics.p.response_points.{name}"),
            "port (em.driven3d)": (guide([name, "b"]), "physics.em1.ports[0]"),
            "port (em.tm0_axisymmetric)": (tm0, "physics.em.ports[0]"),
            "coil (em.eddy_current_axisymmetric)": (eddy, f"physics.em.coils.{name}"),
            "contact (semiconductor.steady2d)": (device(name), f"physics.dev.contacts.{name}")}


@pytest.mark.parametrize("name", ["=1+1", "@sum", "\tx", "\rx"])
def test_c2_each_kind_refuses_a_formula_name_at_validation(name):
    from simcase import Document
    from simcase.diagnostics import DocumentError
    for what, (doc, path) in documents(name).items():
        with pytest.raises(DocumentError) as caught:
            Document.from_dict(doc).validate()
        assert caught.value.code == "E-NAME-FORMULA" and caught.value.path == path, (what, caught.value)


def test_c3_each_kind_accepts_the_same_documents_with_a_plain_name():
    from simcase import Document
    for what, (doc, _path) in documents("x").items():
        if what.startswith("port (em.tm0"):
            doc["physics"]["em"]["ports"] = ["left", "right"]
        if what.startswith("port (em.driven3d"):
            doc["physics"]["em1"]["ports"] = ["a", "b"]
        Document.from_dict(doc).validate()


ROOT = Path(__file__).resolve().parents[2]
CSV_PAGES = ("em_axisymmetric", "em_driven3d", "mechanics_harmonic3d", "mechanics_transient3d", "semiconductor2d",
             "studio_3d", "mechanics_finite_plasticity3d")


@pytest.mark.parametrize("page", CSV_PAGES)
def test_c5_the_csv_pages_say_to_import_names_as_text(page):
    en = (ROOT / f"docs/packages/simcase/{page}.md").read_text(encoding="utf-8")
    ko = (ROOT / f"docs/locales/ko/pages/packages/simcase/{page}.md").read_text(encoding="utf-8")
    assert "import the name column as text" in en and "E-NAME-FORMULA" in en
    assert "이름 열은 텍스트로 가져오세요" in ko and "E-NAME-FORMULA" in ko
    for text in (en, ko):
        assert not re.search(r"(?i)safe in (excel|libreoffice|a spreadsheet)", text)


# C1 for Studio's heat3d CSVs: the face provenance names (feature.part.face) are built from the CAD feature and part
# names, so those are checked when the document is read (fit amendment 6c)

def stack(part="b", feature="stack"):
    """A copy of tests/simcase/test_studio_heat3d_run.py's E1 stack, with the names given."""
    feats = [{"name": feature, "type": "layers", "z0": 0, "layers": [
        {"name": "a", "thickness": 1, "material": "lower"}, {"name": part, "thickness": 0.5, "material": "core"},
        {"name": "c", "thickness": 1, "material": "upper"}]}]
    return {"openphysics": "0.3", "name": "E1",
            "geometry": {"version": 1, "components": {"pkg": {
                "dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 10, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 2.5},
                "background": {"material": None}, "features": feats}}},
            "materials": {"lower": {"thermal_conductivity": "1 W/(m K)"},
                          "core": {"thermal_conductivity": "0.01 W/(m K)"},
                          "upper": {"thermal_conductivity": "1 W/(m K)"}},
            "physics": {"heat": {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K", "z1": "301 K"}}},
            "mesh": {"element_size": "0.8 mm"}}


@pytest.mark.parametrize("names, path", [({"part": "=x"}, "geometry.components.pkg.features[0].layers[1].name"),
                                         ({"feature": "@stack"}, "geometry.components.pkg.features[0].name")])
def test_c1_a_cad_part_or_feature_named_as_a_formula_is_refused_before_a_heat3d_run(names, path):
    from simcase.studio import heat3d_runs
    with pytest.raises(heat3d_runs.Refused) as caught:
        heat3d_runs.read_document(stack(**names))
    assert caught.value.status == 400 and caught.value.extra == {"code": "E-NAME-FORMULA", "path": path}
    assert "a spreadsheet reads as a formula" in caught.value.message


def test_c1_the_same_stack_with_plain_names_is_read():
    from simcase.studio import heat3d_runs
    heat3d_runs.read_document(stack(part="-b"))


# -- A1-A4 (fit amendment 6c): the fit's own warning W-FIT-REPEATED-ROWS takes the spec's accept, with a reason ----

def repeated(accept=None):
    x = np.linspace(0.0, 1.0, 8)
    rng = np.random.default_rng(12)
    ya, yb = 1 + 2 * x + rng.normal(0, 0.01, 8), 1 + 2 * x + rng.normal(0, 0.01, 8)
    rows_a, rows_b = rows("A", ya), rows("B", yb)
    rows_b[2] = dict(rows_a[2], name="B2")                 # the same result and value as A's row 2
    model = lambda v: {"y": v["a"] + v["b"] * x}           # noqa: E731
    spec = {"parameters": [{"name": "a", "lower": -10, "upper": 10, "start": 0},
                           {"name": "b", "lower": -10, "upper": 10, "start": 0}],
            "curves": [{"name": "A", "model": model, "data": rows_a, "sigma": 0.01},
                       {"name": "B", "model": model, "data": rows_b, "sigma": 0.01}]}
    if accept is not None:
        spec["accept"] = accept
    return spec


REASON = "B repeats A's third point on purpose: the same specimen measured twice"


def test_a1_strict_refuses_an_unaccepted_repeated_row_after_the_fit():
    plain = fit(repeated())
    with pytest.raises(FitError) as caught:
        fit(repeated(), strict=True)
    assert caught.value.code == "E-FIT-STRICT" and "W-FIT-REPEATED-ROWS at curves[1].data[2] (the fit)" in str(caught.value)
    assert caught.value.result.as_dict()["parameters"] == plain.as_dict()["parameters"]


def test_a2_an_accepted_repeated_row_carries_its_reason_and_strict_does_not_refuse_it():
    result = fit(repeated({"W-FIT-REPEATED-ROWS": REASON}), strict=True)
    (w,) = result.warnings
    assert w["code"] == "W-FIT-REPEATED-ROWS" and w["acknowledged"] == REASON
    assert f"(acknowledged: {REASON})" in result.report()
    # the curve's own accept takes it too (the shared form of the correlated fit's accept)
    spec = repeated()
    spec["curves"][1]["accept"] = {"W-FIT-REPEATED-ROWS": REASON}
    (w,) = fit(spec, strict=True).warnings
    assert w["acknowledged"] == REASON
    plain = fit(repeated())
    assert result.as_dict()["parameters"] == plain.as_dict()["parameters"]


@pytest.mark.parametrize("accept, path, words", [
    ({"W-FIT-REPEATED-ROWS": ""}, "accept.W-FIT-REPEATED-ROWS", "must say why"),
    ({"W-FIT-REPEATED-ROWS": "x" * 201}, "accept.W-FIT-REPEATED-ROWS", "must say why"),
    ({"W-MAGNITUDE": "a model rubber"}, "accept.W-MAGNITUDE", "the fit acknowledges only"),
    (["W-FIT-REPEATED-ROWS"], "accept", "as a physics entry's accept")])
def test_a3_an_accept_without_a_reason_or_of_another_code_is_refused_before_a_run(accept, path, words):
    from simcase import fit_check
    with pytest.raises(FitError) as caught:
        fit_check(repeated(accept))
    assert caught.value.spec_path == path and words in str(caught.value)


def test_a4_every_fit_warning_code_can_be_accepted():
    # every W- code the catalogue says simcase.parameter_fit raises is one the spec's accept takes
    from physmat import units
    fit_codes = sorted(c for c, entry in units.DIAGNOSTIC_CODES.items()
                       if c.startswith("W-") and "simcase.parameter_fit" in entry.get("raised_by", ()))
    assert fit_codes == sorted(driver.FIT_WARNINGS), fit_codes


# -- R1 (fit amendment 6c, section 4): without sigma, the factor takes each curve's own scale ------------------------

T20 = np.linspace(0.0, 1.0, 20)
R1_CASES = ((1.0, 140, None), (0.3, 120, None), (0.1, None, 15), (0.03, None, 3))   # (sigma_B, at least, at most)


def r1_named(sb, draws):
    count, factors = 0, []
    model = lambda v: {"y": v["a"] + v["b"] * T20}          # noqa: E731
    for k in range(draws):
        rng = np.random.default_rng(97000 + k)
        ya = 1 + 2 * T20 + rng.normal(0, 0.01, 20)
        yb = 1 + 2 * T20 + rng.normal(0, sb, 20)
        spec = {"parameters": [{"name": "a", "lower": -10, "upper": 10, "start": 0.5},
                               {"name": "b", "lower": -10, "upper": 10, "start": 0.5}],
                "curves": [{"name": "A", "model": model, "data": rows("A", ya)},
                           {"name": "B", "model": model, "data": rows("B", yb)}]}
        got = named(fit(spec))["a"]
        if got is not None and got["curve"] == "A":
            count += 1
            factors.append(math.inf if got["factor"] is None else got["factor"])
    return count, (float(np.median(factors)) if factors else None)


# 150 draws take about 2 s per case, so the gate is a default test (amendment 6c: slow only above 30 s)
@pytest.mark.parametrize("sb, least, most", R1_CASES)
def test_r1_the_one_curve_flag_without_sigma(sb, least, most):
    n, median = r1_named(sb, 150)
    print(f"R1 sigma_B {sb}: named {n} of 150, median F where named {median}")
    assert (least is None or n >= least) and (most is None or n <= most), (sb, n, median)


# -- C1c (fit amendment 6c, R2): force_displacement.csv's headers start with support and prescribed names ----------

BAR = {"openphysics": "0.3", "name": "bar",
       "geometry": {"version": 1, "components": {"bar": {
           "dimension": "3d", "length_unit": "mm",
           "domain": {"xmin": 0, "xmax": 40, "ymin": 0, "ymax": 10, "zmin": 0, "zmax": 10},
           "background": {"material": None},
           "features": [{"name": "bar", "type": "layers", "z0": 0,
                         "layers": [{"name": "steel", "thickness": 10, "material": "steel"}]}]}}},
       "materials": {"steel": {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "yield_stress": "250 MPa",
                               "isotropic_hardening_modulus": "10 GPa"}},
       "physics": {"stretch": {"type": "mechanics.finite_strain_plasticity3d",
                               "supports": {"left": "roller", "bottom": "roller", "z0": "roller"},
                               "prescribed_displacement": {"right": {"x": "20 mm"}},
                               "load_factors": {"values": [0.25, 0.5]}}},
       "mesh": {"element_size": "5 mm"}}


@pytest.mark.parametrize("key, name", [("supports", "=1+1"), ("prescribed_displacement", "@x")])
def test_c1c_a_support_or_prescribed_name_a_spreadsheet_reads_as_a_formula_is_refused(key, name):
    from simcase import Document
    from simcase.diagnostics import DocumentError
    doc = copy.deepcopy(BAR)
    entry = doc["physics"]["stretch"][key]
    entry[name] = entry.pop(next(iter(entry)))
    with pytest.raises(DocumentError) as caught:
        Document.from_dict(doc).validate()
    assert caught.value.code == "E-NAME-FORMULA" and caught.value.path == f"physics.stretch.{key}.{name}"


def test_c1c_the_bar_with_its_names_validates():
    from simcase import Document
    Document.from_dict(copy.deepcopy(BAR)).validate()
