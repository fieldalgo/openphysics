"""simcase.fit on documents whose runs warn, and the checks of a fit's data (amendment 5 of the fit study).

* F23: a plane-strain cantilever of a nearly incompressible rubber (nu 0.495) warns W-MAGNITUDE at every run; the
  fit carries the code, names it beside the interval while it is unacknowledged, and strict runs nothing (the
  general strict rule: the model is checked before the first run); a warning only a run raises (W-P1-LOCKING)
  ends a strict fit at that run;
* F24: P1 radiation across a thin grey gas (W-RADIATION-THIN), the same;
* F25: a document fit says that mesh and time-step error are not in its interval; a callable fit does not;
* F33: a dimensionless leaf (a Poisson ratio) takes its bounds as bare numbers or numeric strings.

F23 (d) and F24 (c) are the review's own cases (amendment 5b): a 1 mm P1 cantilever whose fitted E is 7.06 against a
truth of 10 (locking: the interval note says that such error is not in the interval), and a P1 gas fitted to a
discrete-ordinates run, k 6.08 against 5; on 9f6238c8 neither fit held its run's warning.
"""

from __future__ import annotations

import copy
import functools
import json
from fractions import Fraction

import pytest

from simcase import FitError, fit, optimization

CANTILEVER = {"openphysics": "0.3", "name": "cantilever",
              "geometry": {"length_unit": "mm", "depth": None,
                           "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                           "background": {"material": "rubber"}},
              "materials": {"rubber": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.495}},
              "physics": {"beam": {"type": "mechanics.elasticity2d", "plane": "strain",
                                   "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                                   "traction": {"right": ["0 Pa", "1e4 Pa"]}}},
              "mesh": {"element_size": "2 mm"}}
ACCEPTED = copy.deepcopy(CANTILEVER)
ACCEPTED["materials"]["rubber"]["poisson_ratio"] = {"value": 0.495,
                                                     "accept": {"W-MAGNITUDE": "a nearly incompressible model rubber"}}
#: the runs of these P1 cantilevers also raise W-P1-LOCKING (a run warning); where it is not the subject it is accepted
LOCKING = "P1 locking is not what this test checks"
ACCEPTED["physics"]["beam"]["accept"] = {"W-P1-LOCKING": LOCKING}
E = {"name": "E", "path": "materials.rubber.youngs_modulus", "lower": "1 MPa", "upper": "30 MPa", "start": "5 MPa"}

THIN_GAS = {"openphysics": "0.3", "name": "thin gas",
            "geometry": {"version": 1, "components": {"medium": {
                "dimension": "2d", "length_unit": "m", "depth": None,
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 0.1}, "background": {"material": "gas"}}}},
            "materials": {"gas": {"thermal_conductivity": "5 W/(m K)", "absorption_coefficient": "0.01 1/m"}},
            "physics": {"heat": {"type": "thermal.participating_radiation2d", "method": "p1",
                                 "prescribed_temperature": {"left": "1000 K", "right": "500 K"},
                                 "wall_radiation": {"left": {"emissivity": 1}, "right": {"emissivity": 1}},
                                 "symmetry": ["bottom", "top"]}},
            "mesh": {"element_size": "50 mm"}, "study": {"type": "single"},
            "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                     "points": [[f"{x} m", "0.05 m"] for x in (0.2, 0.4, 0.6, 0.8)]}]}}
K_GAS = {"name": "k", "path": "materials.gas.thermal_conductivity", "lower": "0.5 W/(m K)", "upper": "50 W/(m K)",
         "start": "2 W/(m K)"}

MESH_WORDS = "mesh and time-step error are not in it"


def cantilever_rows(document=CANTILEVER):
    summary = optimization._run_point(document)["balance"]
    return [{"name": name, "result": f"balance.{key}", "value": summary[key]["value"], "unit": summary[key]["unit"],
             "sigma": 0.01 * summary[key]["value"]}
            for name, key in (("u", "maximum_displacement"), ("W", "strain_energy_per_depth"))]


def gas_rows():
    values = optimization._run_point(THIN_GAS)["derived"]["T"]["value"]
    return [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": v, "unit": "K", "sigma": 0.5}
            for i, v in enumerate(values)]


@pytest.fixture(scope="module")
def cantilever_fit():
    return fit({"parameters": [dict(E)], "data": cantilever_rows()}, model=CANTILEVER)


@pytest.fixture(scope="module")
def gas_fit():
    return fit({"parameters": [dict(K_GAS)], "data": gas_rows()}, model=THIN_GAS)


def check_unacknowledged(result, code, path, name):
    assert result.status == "converged"
    entries = [w for w in result.run_warnings if w["code"] == code]
    assert len(entries) == 1, result.run_warnings
    w = entries[0]
    assert w["path"] == path and w["acknowledged"] is None and w["last_run"] is True
    assert w["runs"] == result.evaluations and w["message"]
    assert result.as_dict()["run_warnings"] == result.run_warnings
    line = next(x for x in result.report().splitlines() if x.lstrip().startswith(f"{name} = "))
    assert "interval [" in line and "(unacknowledged in the last run: " in line
    assert code in line.split("(unacknowledged in the last run: ")[1].split(")")[0].split(", ")
    assert line.index("interval [") < line.index(code)
    assert any(code in x and path in x for x in result.report().splitlines() if "run warning" in x)


def test_f23_a_warning_of_every_run_is_carried_and_named_beside_the_interval(cantilever_fit):
    check_unacknowledged(cantilever_fit, "W-MAGNITUDE", "materials.rubber.poisson_ratio", "E")


def test_f24_a_thin_gas_warning_is_carried_and_named_beside_the_interval(gas_fit):
    check_unacknowledged(gas_fit, "W-RADIATION-THIN", "physics.heat.method", "k")


def test_f23_an_accepted_warning_is_carried_with_its_reason_and_not_beside_the_interval():
    result = fit({"parameters": [dict(E)], "data": cantilever_rows(ACCEPTED)}, model=ACCEPTED, strict=True)
    assert result.status == "converged"
    (w,) = [w for w in result.run_warnings if w["code"] == "W-MAGNITUDE"]
    assert w["acknowledged"] == "a nearly incompressible model rubber" and w["last_run"] is True
    assert "unacknowledged" not in result.report()


@pytest.mark.parametrize("document, parameter, code, path", [
    (CANTILEVER, E, "W-MAGNITUDE", "materials.rubber.poisson_ratio"),
    (THIN_GAS, K_GAS, "W-RADIATION-THIN", "physics.heat.method")])
def test_f23_f24_strict_finishes_then_refuses_a_model_with_an_unacknowledged_warning(document, parameter, code, path):
    # S4 (fit amendment 6): this was "strict runs nothing"; strict now finishes the fit as without strict, then refuses
    data = cantilever_rows() if document is CANTILEVER else gas_rows()
    plain, strict = [], []
    loose = fit({"parameters": [dict(parameter)], "data": data}, model=document,
                on_run=lambda point, summary: plain.append(point))
    with pytest.raises(FitError) as caught:
        fit({"parameters": [dict(parameter)], "data": data}, model=document, strict=True,
            on_run=lambda point, summary: strict.append(point))
    assert caught.value.code == "E-FIT-STRICT" and caught.value.path == path
    assert code in str(caught.value) and "the fit finished" in str(caught.value) and "accept" in str(caught.value)
    assert len(strict) == len(plain) > 0 and same_result(caught.value.result, loose)


def same_result(a, b) -> bool:
    """Two fit results alike apart from their timings (S1)."""
    da, db = a.as_dict(), b.as_dict()
    da.pop("timings", None), db.pop("timings", None)
    return da == db


def test_f23_strict_finishes_then_refuses_a_warning_a_run_raised():
    # S1 and S4 (fit amendment 6): the document acknowledges its own W-MAGNITUDE; W-P1-LOCKING is raised by every run
    # and, accepted in the physics entry, is not refused. Strict now runs as many runs as without strict, then refuses
    # with every code, its path and its run count, and carries the finished result
    model = copy.deepcopy(ACCEPTED)
    del model["physics"]["beam"]["accept"]
    plain, strict = [], []
    loose = fit({"parameters": [dict(E)], "data": cantilever_rows(ACCEPTED)}, model=model,
                on_run=lambda point, summary: plain.append(point))
    with pytest.raises(FitError) as caught:
        fit({"parameters": [dict(E)], "data": cantilever_rows(ACCEPTED)}, model=model, strict=True,
            on_run=lambda point, summary: strict.append(point))
    assert caught.value.code == "E-FIT-STRICT" and caught.value.path == "mesh.element_size"
    assert len(strict) == len(plain) > 1 and same_result(caught.value.result, loose)
    (w,) = [w for w in loose.run_warnings if w["code"] == "W-P1-LOCKING"]
    assert f"W-P1-LOCKING at mesh.element_size ({w['runs']} runs)" in str(caught.value), str(caught.value)
    assert "accept" in str(caught.value)


def test_s2_an_accepted_warning_gives_the_result_as_without_strict():
    assert same_result(fit({"parameters": [dict(E)], "data": cantilever_rows(ACCEPTED)}, model=ACCEPTED, strict=True),
                       fit({"parameters": [dict(E)], "data": cantilever_rows(ACCEPTED)}, model=ACCEPTED))


def test_s1_the_finished_result_writes_the_files_a_plain_fit_writes(tmp_path):
    # S5 has no command line to test (fit amendment 6a: registered, not decidable); the error's result writes them
    model = copy.deepcopy(ACCEPTED)
    del model["physics"]["beam"]["accept"]
    spec = {"parameters": [dict(E)], "data": cantilever_rows(ACCEPTED)}
    loose = fit(copy.deepcopy(spec), model=model)
    with pytest.raises(FitError) as caught:
        fit(copy.deepcopy(spec), model=model, strict=True)
    loose.save(tmp_path / "plain")
    caught.value.result.save(tmp_path / "strict")
    names = sorted(p.name for p in (tmp_path / "plain").iterdir())
    assert names == sorted(p.name for p in (tmp_path / "strict").iterdir()) and "fit.json" in names
    for name in names:
        a, b = (tmp_path / "plain" / name).read_bytes(), (tmp_path / "strict" / name).read_bytes()
        if name == "fit.json":
            ja, jb = json.loads(a), json.loads(b)
            ja.pop("timings", None), jb.pop("timings", None)
            assert ja == jb
        else:
            assert a == b, name
    print("S5: registered, not decidable (no fit command line)")


def test_f25_a_document_fit_says_that_mesh_and_time_step_error_are_not_in_its_interval(cantilever_fit):
    note = cantilever_fit.interval_note
    assert MESH_WORDS in note and "finer mesh" in note
    assert cantilever_fit.as_dict()["interval_note"] == note and note in cantilever_fit.report()
    callable_fit = fit({"parameters": [{"name": "a", "lower": 0, "upper": 2, "start": 0.5}],
                        "data": [{"name": "y", "result": "y", "value": 1.0, "sigma": 0.1}]},
                       model=lambda v: {"y": v["a"]})
    assert callable_fit.interval_note is None and callable_fit.run_warnings == []
    assert "mesh" not in callable_fit.report()


# -- F23 (d), F24 (c): the review's cases (amendment 5b) ----------------------------------------------------------

REVIEW_BAR = {"openphysics": "0.3", "name": "bar",
              "geometry": {"length_unit": "mm", "depth": None, "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 4},
                           "background": {"material": "m"}},
              "materials": {"m": {"youngs_modulus": "10 MPa", "poisson_ratio": 0.495}},
              "physics": {"b": {"type": "mechanics.elasticity2d", "plane": "strain",
                                "prescribed_displacement": {"left": {"x": "0 mm", "y": "0 mm"}},
                                "traction": {"right": ["0 Pa", "1e3 Pa"]}}},
              "mesh": {"element_size": "1 mm"}}
#: examples/simcase/participating_gas_slab.json as shipped, copied (the tests open no file of the checkout)
GAS_SLAB = json.loads(
    '{"openphysics": "0.3", "name": "Conduction and radiation across a gas layer", "geometry": {"version": 1, '
    '"components": {"medium": {"dimension": "2d", "length_unit": "m", "depth": null, "domain": {"xmin": 0, "xmax": 1, '
    '"ymin": 0, "ymax": 0.1}, "background": {"material": "gas"}}}}, "materials": {"gas": {"thermal_conductivity": '
    '"22.68 W/(m K)", "absorption_coefficient": "1 1/m", "source": "illustrative values: conduction and radiation of '
    'similar size, not a real gas"}}, "physics": {"heat": {"type": "thermal.participating_radiation2d", "method": '
    '"discrete-ordinates", "angular_quadrature": {"polar": 8, "azimuthal": 32}, "prescribed_temperature": {"left": '
    '"1000 K", "right": "500 K"}, "wall_radiation": {"left": {"emissivity": 1}, "right": {"emissivity": 1}}, '
    '"symmetry": ["bottom", "top"]}}, "mesh": {"element_size": "25 mm"}, "study": {"type": "single"}, "results": '
    '{"save_fields": true, "plots": false}}')


def review_bar():
    length, height, load, e_strain = 0.02, 0.004, 1e3 * 0.004, 1e7 / (1 - 0.495 ** 2)
    d = load * length ** 3 / (3 * e_strain * height ** 3 / 12) + load * length / ((5 / 6) * 1e7 / (2 * 1.495) * height)
    data = [{"name": f"u{i}", "result": "balance.maximum_displacement", "value": d * (1 + e) * 1e3, "unit": "mm",
             "sigma": d * 1e3 * 0.01} for i, e in enumerate((0.004, -0.006, 0.002, -0.003))]
    spec = {"parameters": [{"name": "E", "path": "materials.m.youngs_modulus", "lower": "1 MPa", "upper": "50 MPa",
                            "start": "5 MPa"}], "data": data}
    return spec, REVIEW_BAR


def review_gas():
    g = copy.deepcopy(GAS_SLAB)
    g["mesh"]["element_size"] = "50 mm"
    g["materials"]["gas"].update(thermal_conductivity="5 W/(m K)", absorption_coefficient="0.3 1/m")
    g["results"]["derived"] = [{"name": "T", "type": "probe", "field": "temperature",
                                "points": [[f"{x} m", "0.05 m"] for x in (0.1, 0.3, 0.5, 0.7, 0.9)]}]
    reference = optimization._run_point(g)
    p1 = copy.deepcopy(g)
    p1["physics"]["heat"]["method"] = "p1"
    p1["physics"]["heat"].pop("angular_quadrature")
    data = [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": v, "unit": "K", "sigma": 3.0}
            for i, v in enumerate(reference["derived"]["T"]["value"])]
    spec = {"parameters": [{"name": "k", "path": "materials.gas.thermal_conductivity", "lower": "0.5 W/(m K)",
                            "upper": "50 W/(m K)", "start": "2 W/(m K)"}], "data": data}
    return spec, p1


@pytest.mark.parametrize("case, code, path, name", [
    (review_bar, "W-MAGNITUDE", "materials.m.poisson_ratio", "E"),
    (review_gas, "W-RADIATION-THIN", "physics.heat.method", "k")], ids=["F23d", "F24c"])
def test_f23d_f24c_the_reviews_lost_warnings_are_carried_and_strict_refuses_them(case, code, path, name):
    spec, document = case()
    result = fit(spec, model=document)
    check_unacknowledged(result, code, path, name)
    if name == "E":                                   # the 1 mm P1 bar locks: its runs now say so as well
        check_unacknowledged(result, "W-P1-LOCKING", "mesh.element_size", name)
    assert MESH_WORDS in result.interval_note
    runs = []
    with pytest.raises(FitError) as caught:
        fit(spec, model=document, strict=True, on_run=lambda point, summary: runs.append(point))
    # S4: strict finishes, then refuses (it ran nothing before fit amendment 6)
    assert caught.value.code == "E-FIT-STRICT" and caught.value.path == path and len(runs) > 0
    assert same_result(caught.value.result, result)


# -- F33: a dimensionless leaf takes a bare number or a numeric string (point 5) ----------------------------------

CANTILEVER_03 = copy.deepcopy(CANTILEVER)
CANTILEVER_03["materials"]["rubber"]["poisson_ratio"] = 0.3


@pytest.mark.parametrize("lower, upper, start", [(0.1, 0.45, 0.2), ("0.1", "0.45", "0.2"), (0.1, "0.45", 0.2)])
def test_f33_a_poisson_ratio_takes_numbers_and_numeric_strings_as_bounds(lower, upper, start):
    from simcase import fit_check
    nu = {"name": "nu", "path": "materials.rubber.poisson_ratio", "lower": lower, "upper": upper, "start": start}
    checked = fit_check({"parameters": [nu], "data": cantilever_rows(CANTILEVER_03)}, CANTILEVER_03)
    (p,) = checked["parameters"]
    assert (p.lower, p.upper, p.start) == (Fraction(1, 10), Fraction(9, 20), Fraction(1, 5)) and p.unit == "1"


@pytest.mark.parametrize("bad, words", [("0.1 1", "never written"), ("0_1", "not a unit spelling"),
                                        ("nan", "does not start with a number"), (float("nan"), "not finite"),
                                        (True, "a number"), ("0.6", "0.5"), (0.6, "0.5")])
def test_f33_a_dimensionless_bound_that_is_not_a_number_in_its_domain_is_refused(bad, words):
    nu = {"name": "nu", "path": "materials.rubber.poisson_ratio", "lower": bad, "upper": 0.45, "start": 0.3}
    with pytest.raises(FitError) as caught:
        fit({"parameters": [nu], "data": cantilever_rows(CANTILEVER_03)}, model=CANTILEVER_03)
    assert caught.value.path == "parameters[0].lower" and words in str(caught.value)


def test_f33_a_fit_of_the_poisson_ratio_recovers_it():
    nu = {"name": "nu", "path": "materials.rubber.poisson_ratio", "lower": "0.1", "upper": "0.45", "start": "0.2"}
    rows = cantilever_rows(CANTILEVER_03)
    for row in rows:
        row["sigma"] = 1e-3 * row["value"]
    result = fit({"parameters": [nu], "data": rows}, model=CANTILEVER_03)
    (p,) = result.parameters
    assert result.status == "converged" and p["unit"] == "1"
    assert abs(p["value"] - 0.3) <= 3 * p["standard_error"] and p["interval"] is not None


def test_f23_a_warning_only_some_runs_give_is_not_marked_as_the_last_runs():
    # nu fitted from 0.495 (W-MAGNITUDE) down to the data's 0.3 (no warning): the start's runs warn, the last does not
    nu = {"name": "nu", "path": "materials.rubber.poisson_ratio", "lower": 0.25, "upper": 0.499, "start": 0.495}
    model = copy.deepcopy(CANTILEVER)
    model["physics"]["beam"]["accept"] = {"W-P1-LOCKING": LOCKING}
    result = fit({"parameters": [nu], "data": cantilever_rows(CANTILEVER_03)}, model=model)
    assert result.status == "converged" and abs(result.parameters[0]["value"] - 0.3) < 1e-3
    (w,) = [w for w in result.run_warnings if w["code"] == "W-MAGNITUDE"]
    assert w["last_run"] is False and 0 < w["runs"] < result.evaluations
    assert "unacknowledged in the last run" not in result.report()


# -- F32: a CSV with fewer rows than its summary list (point 4) -----------------------------------------------------

def test_f32_a_csv_whose_row_count_is_not_the_lists_length_is_refused_with_both_counts(tmp_path):
    spec, document = review_gas()
    values = [row["value"] for row in spec["data"]]
    assert len(values) == 5
    del values[2]                                     # one row lost: every row after it would shift by one
    (tmp_path / "data.csv").write_text("name,value,unit,sigma\n" + "".join(
        f"T{i},{v!r},K,3\n" for i, v in enumerate(values)), encoding="utf-8")
    spec["data"] = {"csv": str(tmp_path / "data.csv"), "result": "derived.T"}
    with pytest.raises(FitError) as caught:
        fit(spec, model=document)
    assert caught.value.path == "data.csv" and caught.value.code == "E-CONTRACT"
    assert "4 rows" in str(caught.value) and "5 values" in str(caught.value)


# -- F34: the noise source of a kind without a stated tolerance (point 6) -------------------------------------------

def test_f34_every_kind_is_direct_or_assumed_and_never_both():
    from simcase.registry import kinds
    types = sorted(t for k in kinds() for t in k.types)
    direct, assumed = set(driver_module().DIRECT_KINDS), set(driver_module().ASSUMED_KINDS)
    assert not direct & assumed, sorted(direct & assumed)
    assert [t for t in types if t not in direct | assumed] == []
    assert sorted(direct | assumed) == types


def driver_module():
    from simcase import parameter_fit
    return parameter_fit


@pytest.mark.parametrize("kind, direct", [("thermal.steady2d", True), ("thermal.participating_radiation2d", False),
                                          ("mechanics.plasticity3d", False), ("flow.navier_stokes2d", False)])
def test_f34_a_direct_solve_is_said_only_for_a_direct_kind(kind, direct):
    noise, source = driver_module()._document_noise({"physics": {"p": {"type": kind}}})
    if direct:
        assert (noise, source) == (1e-12, "a direct solve (no relative_tolerance in the document's physics)")
    else:
        assert noise == 1e-6 and "direct" not in source and "assumed 1e-6" in source


def _entry_points():
    """The iterative solver entry points a direct kind's run must not reach: SciPy's sparse iterative and eigen
    solvers and its root finders, and every function of simcase and galerkin named for Newton or Picard iteration.
    A Newton loop written inline in a solver, under no such name, is not seen (the docs say so)."""
    import importlib
    import inspect
    import pkgutil
    import re
    import sys
    import galerkin
    import scipy.optimize as so
    import scipy.sparse.linalg as sla
    for info in pkgutil.walk_packages(galerkin.__path__, "galerkin."):
        try:
            importlib.import_module(info.name)
        except Exception:                                      # noqa: BLE001 - an optional module may not import
            pass
    for name in ("simcase.thermal_nonlinear", "simcase.em_magnetic3d"):     # simcase's own Newton loops
        importlib.import_module(name)
    found = {}
    for module, names in ((sla, ("cg", "gmres", "bicgstab", "bicg", "cgs", "qmr", "minres", "lgmres", "gcrotmk",
                                 "tfqmr", "lsqr", "lsmr", "eigs", "eigsh", "lobpcg", "svds")),
                          (so, ("root", "fsolve", "newton_krylov", "anderson", "broyden1", "broyden2", "brentq",
                                "newton"))):
        for name in names:
            found[id(getattr(module, name))] = f"{module.__name__}.{name}"
    pattern = re.compile(r"(^|_)(newton|picard)", re.I)
    for module_name, module in list(sys.modules.items()):
        if module is None or not module_name.startswith(("simcase", "galerkin")):
            continue
        for name, obj in list(vars(module).items()):
            if inspect.isfunction(obj) and obj.__module__ == module_name and pattern.search(name):
                found[id(obj)] = f"{module_name}.{name}"
    return found


def test_f34_a_direct_kinds_smallest_example_reaches_no_iterative_solver(monkeypatch):
    import sys
    from simcase.examples import EXAMPLES
    found = _entry_points()

    def refuse(label):
        def call(*args, **kwargs):
            raise AssertionError(f"a direct kind reached {label}")
        return call
    for module_name, module in list(sys.modules.items()):
        if module is None or not module_name.startswith(("simcase", "galerkin", "scipy.sparse.linalg",
                                                         "scipy.optimize")):
            continue
        for name, obj in list(vars(module).items()):
            if id(obj) in found:
                monkeypatch.setattr(module, name, refuse(found[id(obj)]))
    for kind in sorted(driver_module().DIRECT_KINDS):
        shipped = [d for d in EXAMPLES.values() if [e.get("type") for e in (d.get("physics") or {}).values()
                                                    if isinstance(e, dict)] == [kind]]
        assert shipped, f"{kind} has no shipped example of its own"
        smallest = min(shipped, key=lambda d: len(str(d)))
        optimization._run_point(smallest, None)


# -- F26, F28: parameters seen only as a ratio (point 2) ----------------------------------------------------------

PROBES = [[f"{x} mm", f"{y} mm"] for x, y in [(4, 5), (8, 5), (10, 5), (12, 5), (16, 5), (10, 2), (10, 8)]]
HOST_INCLUSION = {"openphysics": "0.3", "name": "host and inclusion",
                  "geometry": {"length_unit": "mm", "depth": None,
                               "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 10},
                               "background": {"material": "host"},
                               "shapes": [{"name": "inclusion", "type": "circle", "cx": 10.0, "cy": 5.0, "r": 3.0,
                                           "material": "inclusion"}]},
                  "materials": {"host": {"thermal_conductivity": "1 W/(m K)"},
                                "inclusion": {"thermal_conductivity": "5 W/(m K)"}},
                  "physics": {"heat": {"type": "thermal.steady2d",
                                       "prescribed_temperature": {"left": "400 K", "right": "300 K"}}},
                  "mesh": {"element_size": "3 mm"},     # 3 mm since amendment 5f (was 1 mm): still fails on 9f6238c8
                  "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature", "points": PROBES}]}}
HOST_STARTS = [(0.1, 0.1), (0.2, 0.1), (1, 1), (10, 10), (100, 50), (300, 300)]


@functools.lru_cache(maxsize=None)
def host_reference():
    return tuple(optimization._run_point(HOST_INCLUSION)["derived"]["T"]["value"])


@functools.lru_cache(maxsize=None)
def host_fit(start, variant):
    """One fit, shared by the default test and its slow superset (amendment 5f)."""
    values = list(host_reference())
    if variant == "noisy":
        import numpy as np
        values = list(np.array(values) + np.random.default_rng(0).normal(0, 0.05, len(values)))
    sigma = None if variant == "exact" else 0.05
    data = [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": float(v), "unit": "K",
             **({} if sigma is None else {"sigma": sigma})} for i, v in enumerate(values)]
    spec = {"parameters": [{"name": n, "path": f"materials.{m}.thermal_conductivity", "lower": "0.01 W/(m K)",
                            "upper": "400 W/(m K)", "start": f"{s} W/(m K)"}
                           for n, m, s in (("kh", "host", start[0]), ("ki", "inclusion", start[1]))],
            "data": data, "jacobian": {"scheme": "central"}}
    return fit(spec, model=HOST_INCLUSION)


def no_interval(result):
    return all(p["interval"] is None for p in result.parameters)


def test_f26_a_host_and_inclusion_seen_only_by_their_ratio_get_no_interval():
    result = host_fit((0.1, 0.1), "exact")
    assert no_interval(result), [(p["value"], p["interval"]) for p in result.parameters]


@pytest.mark.slow
@pytest.mark.parametrize("variant", ["exact", "sigma", "noisy"])
@pytest.mark.parametrize("start", HOST_STARTS)
def test_f26_a_host_and_inclusion_get_no_interval_from_any_start(start, variant):
    result = host_fit(start, variant)
    assert no_interval(result), [(p["value"], p["interval"]) for p in result.parameters]


TRANSIENT_SLAB = {"openphysics": "0.3", "name": "transient slab",
                  "geometry": {"length_unit": "mm", "depth": None,
                               "domain": {"xmin": 0, "xmax": 20, "ymin": 0, "ymax": 2},
                               "background": {"material": "wall"}},
                  "materials": {"wall": {"thermal_conductivity": "2 W/(m K)",
                                         "volumetric_heat_capacity": "2e6 J/(m^3 K)"}},
                  "physics": {"heat": {"type": "thermal.transient2d", "initial_temperature": "300 K",
                                       "prescribed_temperature": {"left": {"unit": "K", "values": [300, 400, 400, 400,
                                                                                                    400, 400, 400]}}}},
                  "mesh": {"element_size": "2 mm"},     # 2 mm since amendment 5f (was 1 mm): still fails on 9f6238c8
                  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 10, 20, 40, 60, 80, 100]}},
                  "results": {"derived": [{"name": "T", "type": "probe", "field": "temperature",
                                           "points": [[f"{x} mm", "1 mm"] for x in (2, 5, 8, 12, 16)]}]}}


@functools.lru_cache(maxsize=None)
def slab_reference():
    return tuple(optimization._run_point(TRANSIENT_SLAB)["derived"]["T"]["value"])


@functools.lru_cache(maxsize=None)
def slab_k_c_fit(start, noisy):
    """One fit, shared by the default test and its slow superset (amendment 5f)."""
    import numpy as np
    values = np.array(slab_reference())
    if noisy:
        values = values + np.random.default_rng(0).normal(0, 0.05, values.size)
    data = [{"name": f"T{i}", "result": f"derived.T[{i}]", "value": float(v), "unit": "K",
             **({"sigma": 0.05} if noisy else {})} for i, v in enumerate(values)]
    spec = {"parameters": [{"name": "k", "path": "materials.wall.thermal_conductivity", "lower": "0.1 W/(m K)",
                            "upper": "100 W/(m K)", "start": f"{start[0]} W/(m K)"},
                           {"name": "c", "path": "materials.wall.volumetric_heat_capacity", "lower": "1e5 J/(m^3 K)",
                            "upper": "1e8 J/(m^3 K)", "start": f"{start[1]} J/(m^3 K)"}], "data": data}
    return fit(spec, model=TRANSIENT_SLAB)


def test_f28_a_transient_slab_seen_only_by_k_over_c_gives_no_interval():
    result = slab_k_c_fit((1, 1e6), noisy=False)
    assert no_interval(result), [(p["value"], p["interval"]) for p in result.parameters]


@pytest.mark.slow
@pytest.mark.parametrize("noisy", [False, True])
@pytest.mark.parametrize("start", [(1, 1e6), (10, 1e6), (0.5, 5e6)])
def test_f28_a_transient_slab_gives_no_interval_from_any_start(start, noisy):
    result = slab_k_c_fit(start, noisy)
    assert no_interval(result), [(p["value"], p["interval"]) for p in result.parameters]


def test_f29_a_well_determined_document_fit_keeps_its_intervals_and_the_probe_costs_at_most_2n_runs():
    result = fit({"parameters": [dict(E)], "data": cantilever_rows()}, model=CANTILEVER)
    assert result.status == "converged" and result.parameters[0]["interval"] is not None
    probe = result.identifiability["probe"]
    assert probe and probe[0]["verdict"] == "pass" and result.identifiability["probe_runs"] <= 2
