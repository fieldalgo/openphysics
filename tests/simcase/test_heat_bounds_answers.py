# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-HEAT-BOUNDS``: which check answers for galerkin's temperature bound warning in each heat document kind.

galerkin's heat solves warn after the solve about a temperature outside its bounds (kind "bounds") and about the heat
through a convective tag whose surface temperature bends within its elements (kind "heat"). In a simcase document the
warning is left out where simcase's own check warned about the same finding on that document (W-CONVECTION-CORNER on
that tag, beside a fixed temperature; W-TRANSIENT-OVERSHOOT on a transient heat document) and is W-HEAT-BOUNDS
elsewhere, also where the other check ran and stayed silent (amended 2026-12-25 after comparing the two estimates). ``ANSWERS`` is the table, by the simcase module that runs the solve; the source checks
below keep it true, and every module that solves heat or runs one of the checks must be in it.
"""
import copy
import json
import re
import warnings
from pathlib import Path

import galerkin
import pytest

import simcase
from simcase import examples, heat_checks
from simcase.cli import main

CORNER, RANGE, OURS = heat_checks.CORNER, heat_checks.RANGE, heat_checks.CODE
#: for kind "heat": CORNER where it warned on that tag (beside a fixed temperature), else OURS
CORNER_OR_OURS = f"{CORNER} where it warned on the tag, else {OURS}"
#: module -> (what may answer for kind "heat", what may answer for kind "bounds"); RANGE: where it warned, else OURS
ANSWERS = {
    "thermal": (CORNER_OR_OURS, OURS),
    "thermal_regions": (CORNER_OR_OURS, OURS),
    "thermal3d": (CORNER_OR_OURS, OURS),
    "transient_thermal": (CORNER_OR_OURS, RANGE),
    "thermal_transient3d": (CORNER_OR_OURS, RANGE),
    "transient_regions": (OURS, RANGE),
    "electric_joule": (CORNER_OR_OURS, OURS),
    "joule3d": (CORNER_OR_OURS, OURS),
    "joule_regions": (CORNER_OR_OURS, OURS),
    "joule_temperature_regions": (CORNER_OR_OURS, OURS),
    "thermoelectric3d": (CORNER_OR_OURS, OURS),
    "em_induction_heating3d": (CORNER_OR_OURS, OURS),
    "mechanics": (CORNER_OR_OURS, OURS),
    "mechanics3d": (CORNER_OR_OURS, OURS),
    "conjugate_heat2d": (CORNER_OR_OURS, OURS),
    "fatigue_time_error": (OURS, OURS),
    "structure3d_p2": (OURS, OURS),
    "transient_thermal_contract": (OURS, OURS),
    "mesh3d_hexahedra": (CORNER_OR_OURS, OURS),
    "mechanics_hexahedra3d": (OURS, OURS),
}
SOURCE = Path(simcase.__file__).parent
SOLVES = re.compile(r"\b(solve_steady_heat|solve_transient_heat|solve_steady_heat_3d|solve_transient_heat_3d"
                    r"|solve_steady_heat_hex_3d)\(")


def text(module):
    return (SOURCE / f"{module}.py").read_text(encoding="utf-8")


def test_every_module_that_solves_heat_or_runs_a_heat_check_is_in_the_table():
    found = set()
    for path in SOURCE.glob("*.py"):
        if path.stem in ("heat_range", "convection_corner", "heat_checks"):
            continue
        source = path.read_text(encoding="utf-8")
        if "convection_corner.flag(" in source or "add_range_note(" in source or SOLVES.search(source):
            found.add(path.stem)
    assert found == set(ANSWERS)


@pytest.mark.parametrize("module", sorted(ANSWERS))
def test_the_table_is_what_the_module_runs(module):
    heat, bounds = ANSWERS[module]
    source = text(module)
    assert (heat == CORNER_OR_OURS) == ("convection_corner.flag(" in source)
    assert (bounds == RANGE) == ("add_range_note(" in source)
    assert {heat, bounds} <= {CORNER_OR_OURS, RANGE, OURS}           # no kind without an answer


def test_every_kind_reports_what_no_check_answers():
    # the rule itself: a warning nobody judged is W-HEAT-BOUNDS, never W-ENGINE
    from simcase import engine_warnings
    assert engine_warnings.CODES["TemperatureBoundWarning"] == OURS


class Warned:
    def __init__(self, text, kind):
        self.text, self.kind = text, kind

    def __str__(self):
        return self.text


class Logged:
    def __init__(self, *found):
        from physmat.units import Diagnostic
        self.diagnostics = [Diagnostic(code, path, "...") for code, path in found]


AT_TOP = (CORNER, "physics.heat1.convection.top.heat_transfer_coefficient")
BENDS = "... The surface temperature on 'top' bends within elements ..."


@pytest.mark.parametrize("found, kind, text, answer", [
    ((), "heat", BENDS, None),
    ((AT_TOP,), "heat", BENDS, CORNER),
    (((CORNER, "physics.heat1.convection.left.heat_transfer_coefficient"),), "heat", BENDS, None),
    ((AT_TOP,), "bounds", "... a temperature ... outside ...", None),
    (((RANGE, "study.time"),), "bounds", "... a temperature ... outside ...", RANGE),
    (((RANGE, "study.time"),), "heat", BENDS, None),
])
def test_answered_by(found, kind, text, answer):
    assert heat_checks.answered_by(Logged(*found), Warned(text, kind)) == answer


def test_a_silent_corner_check_does_not_answer(tmp_path):
    # Held-out case H1 (i), graded, Bi 50, n 8: a 29 % heat error. The corner check runs on the tag beside the held
    # side and stays silent (its estimate 1.8 %); galerkin's heat warning (E 0.67) is then W-HEAT-BOUNDS. Under the
    # first rule ("left out where the corner check ran") it was dropped.
    import numpy as np
    from galerkin.mesh import Mesh
    from galerkin.thermal import solve_steady_heat
    from simcase import Document, convection_corner, engine_warnings
    side, n, h = 0.1, 8, 50.0 / 0.1
    xs = np.concatenate([[0.0], np.linspace(side / (10 * n), side, n)])
    ys = np.linspace(0.0, side, n + 1)
    X, Y = np.meshgrid(xs, ys, indexing="xy")
    nid = lambda i, j: j * len(xs) + i
    cells = [c for j in range(n) for i in range(len(xs) - 1)
             for c in ([nid(i, j), nid(i + 1, j), nid(i + 1, j + 1)], [nid(i, j), nid(i + 1, j + 1), nid(i, j + 1)])]
    edges = {"left": [[nid(0, j), nid(0, j + 1)] for j in range(n)],
             "top": [[nid(i, n), nid(i + 1, n)] for i in range(len(xs) - 1)]}
    edges = {k: np.array(v) for k, v in edges.items()}
    mesh = Mesh(np.column_stack([X.ravel(), Y.ravel()]), np.array(cells), {k: np.unique(v) for k, v in edges.items()},
                edges)
    held = {int(i): 400.0 for i in mesh.boundary["left"]}
    doc = Document.from_dict(probe())
    arguments = {"thermal_conductivity": 1.0, "prescribed_temperature": held, "convection": {"top": (h, 300.0)}}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with engine_warnings.collecting(doc):
            solved = solve_steady_heat(mesh, **arguments)
            convection_corner.flag(doc, mesh, arguments, solved.temperature)
    codes = [(d.code, d.message) for d in doc.diagnostics]
    assert not [c for c, _ in codes if c == CORNER]
    assert [m for c, m in codes if c == OURS and "'top' bends" in m]


def probe(transient=False, held=True, accept=None):
    """The probe square: 0.1 m, k 1, convection on the top at h dx/k = 50 on 4 x 4 cells (and the left side held at
    400 K), 300 K ambient."""
    tree = copy.deepcopy(examples.TRANSIENT_THERMAL_BOUNDARY if transient else examples.THERMAL_BOUNDARY)
    tree["geometry"]["domain"] = {"xmin": 0, "xmax": 0.1, "ymin": 0, "ymax": 0.1}
    entry = next(iter(tree["physics"].values()))
    for key in ("inward_heat_flux", "heat_source_density"):
        entry.pop(key, None)
    entry.update(thermal_conductivity="1 W/(m K)",
                 convection={"top": {"heat_transfer_coefficient": "2000 W/(m^2 K)", "ambient_temperature": "300 K"}})
    entry["prescribed_temperature"] = {"left": "400 K"} if held else {}
    if not held:
        entry["convection"]["left"] = {"heat_transfer_coefficient": "1 W/(m^2 K)", "ambient_temperature": "400 K"}
    tree["mesh"] = {"subdivision_count": [4, 4]}
    if accept:
        entry["accept"] = accept
    return tree


def run(tree, folder):
    folder.mkdir()
    (folder / "model.json").write_text(json.dumps(tree), encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        code = main(["run", "--strict", "-q", str(folder / "model.json"), "-o", str(folder / "out")])
    summary = json.loads((folder / "out" / "summary.json").read_text(encoding="utf-8"))
    return code, [d for d in summary["diagnostics"] if d["severity"] == "warning"]


def test_a_steady_document_reports_the_bound_and_leaves_the_corner_heat_to_its_check(tmp_path):
    code, found = run(probe(), tmp_path / "a")
    codes = [d["code"] for d in found]
    assert code == 3 and codes.count(CORNER) == 1 and codes.count(OURS) == 1
    ours = next(d for d in found if d["code"] == OURS)
    assert ours["message"].startswith("Temperature outside its bound: lower side") and "bends" not in ours["message"]
    assert ours["message"].endswith(galerkin._temperature_bounds.HEAT_FINDING)


def test_without_a_fixed_temperature_the_heat_finding_is_ours(tmp_path):
    code, found = run(probe(held=False), tmp_path / "a")
    assert CORNER not in [d["code"] for d in found]
    assert any(d["code"] == OURS and "bends" in d["message"] for d in found)


def test_a_transient_document_leaves_the_range_to_its_check(tmp_path):
    code, found = run(probe(transient=True), tmp_path / "a")
    ours = [d for d in found if d["code"] == OURS]
    assert not [d for d in ours if "bends" not in d["message"]]           # the bound finding: W-TRANSIENT-OVERSHOOT's


def test_accept_acknowledges_it(tmp_path):
    code, found = run(probe(accept={OURS: "looked at", CORNER: "looked at"}), tmp_path / "a")
    assert code == 0 and all(d["acknowledged"] == "looked at" for d in found if d["code"] in (OURS, CORNER))
