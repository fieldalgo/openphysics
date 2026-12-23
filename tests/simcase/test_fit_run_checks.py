"""simcase.fit on documents whose runs warn, and the checks of a fit's data (amendment 5 of the fit study).

* F23: a plane-strain cantilever of a nearly incompressible rubber (nu 0.495) warns W-MAGNITUDE at every run; the
  fit carries the code, names it beside the interval while it is unacknowledged, and strict refuses the first run;
* F24: P1 radiation across a thin grey gas (W-RADIATION-THIN), the same;
* F25: a document fit says that mesh and time-step error are not in its interval; a callable fit does not;
* F33: a dimensionless leaf (a Poisson ratio) takes its bounds as bare numbers or numeric strings.

F23 (d) and F24 (c) are the review's own cases (amendment 5b): a 1 mm P1 cantilever whose fitted E is 7.06 against a
truth of 10 (locking: the interval note says that such error is not in the interval), and a P1 gas fitted to a
discrete-ordinates run, k 6.08 against 5; on 9f6238c8 neither fit held its run's warning.
"""

from __future__ import annotations

import copy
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
    assert "interval [" in line and f"(unacknowledged in the last run: {code})" in line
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


@pytest.mark.parametrize("document, parameter, code", [(CANTILEVER, E, "W-MAGNITUDE"),
                                                       (THIN_GAS, K_GAS, "W-RADIATION-THIN")])
def test_f23_f24_strict_refuses_the_first_run_with_an_unacknowledged_warning(document, parameter, code):
    data = cantilever_rows() if document is CANTILEVER else gas_rows()
    runs = []
    with pytest.raises(FitError) as caught:
        fit({"parameters": [dict(parameter)], "data": data}, model=document, strict=True,
            on_run=lambda point, summary: runs.append(point))
    assert caught.value.code == "E-FIT-STRICT" and code in str(caught.value) and "accept" in str(caught.value)
    assert len(runs) == 1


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
    assert MESH_WORDS in result.interval_note
    runs = []
    with pytest.raises(FitError) as caught:
        fit(spec, model=document, strict=True, on_run=lambda point, summary: runs.append(point))
    assert caught.value.code == "E-FIT-STRICT" and len(runs) == 1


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
    result = fit({"parameters": [nu], "data": cantilever_rows(CANTILEVER_03)}, model=CANTILEVER)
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
