# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.topology3d``: the engine's 3D minimum-compliance topology optimization behind a document kind.

Pre-registered (fixed before implementation, 2026-12-21; never loosened):
- T1: simcase.run, solve_topology3d on the run's mesh and optimize_compliance_3d on that mesh with supports and
  tractions the test builds from the mesh's face tags have the same SHA-256 of every result array.
- T2 (the bar, t2): C >= C_LB(V)(1 - 1e-12) at every iterate; |C/C* - 1| <= 1e-2 with C* = b^2 A L^3 / (4 E0 f);
  the L1 difference of the filtered density from rho*(x) = 2 f (1 - x/L), volume-weighted (relative to the
  integral of rho*, as the engine's Q3), <= 5e-2.
- T3 (the cantilever, t1): |V - f| <= 1e-6 at every iterate; the compliance never rises by more than 1e-9
  relative between updates.
- T4: two runs of (t1) in one process and one in a fresh process: bit-identical arrays.
- T5: the refusals.
(t1) is examples/simcase/topology_cantilever3d.json; (t2) the bar of the engine's Q2/Q3 as a document (a box
feature), at element size h = 0.05 m with r = 2h, relative_tolerance 1e-3 and 300 updates (the engine test's
settings).
"""

from __future__ import annotations

import copy
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, run  # noqa: E402
from simcase.diagnostics import DocumentError  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE = ROOT / "examples" / "simcase" / "topology_cantilever3d.json"
E0, B, A, L, F = 200e9, 1e6, 0.25, 2.0, 0.5


def t1() -> dict:
    """The shipped document with the mesh and updates it had when these checks were registered; it is shipped on
    0.1 m with 60 updates."""
    d = json.loads(EXAMPLE.read_text(encoding="utf-8"))
    d["mesh"]["element_size"] = "0.125 m"
    d["physics"]["design"]["iteration_limit"] = 100
    return d


def t2() -> dict:
    d = t1()
    d["name"] = "Bar under its own axial body force, minimum compliance"
    comp = d["geometry"]["components"]["beam"]
    comp["domain"] = {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.5, "zmin": 0, "zmax": 0.5}
    # a box feature on the meshloom route: 22,727 tetrahedra at h = 0.05 m, where the layers feature's extrude route
    # gives 61,440 (chosen after measuring the run time of the latter, 177 s; the registered bar and h are unchanged)
    comp["features"] = [{"name": "design", "type": "box", "xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.5, "zmin": 0,
                         "zmax": 0.5, "material": "steel"}]
    d["materials"]["steel"]["poisson_ratio"] = 0
    d["physics"]["design"] = {"type": "mechanics.topology3d", "supports": {"x0": "fixed"},
                              "body_force_density": ["1e6 N/m^3", "0 N/m^3", "0 N/m^3"],
                              "volume_fraction": F, "filter_radius": "0.1 m", "penalization_exponent": 1,
                              "relative_tolerance": 1e-3, "iteration_limit": 300}
    d["mesh"]["element_size"] = "0.05 m"
    return d


def shas(arrays) -> dict:
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in arrays.items()}


@pytest.fixture(scope="module")
def cantilever():
    return run(Document.from_dict(t1()), verbose=False)


@pytest.fixture(scope="module")
def cantilever_again():
    """The cantilever a second time in this process, by the mesh and the solve apart."""
    return solved_on_its_mesh(t1())


def solved_on_its_mesh(doc):
    built = simcase.build_thermal3d_mesh(Document.from_dict(copy.deepcopy(doc)))   # the route's own mesh object
    return simcase.solve_topology3d(Document.from_dict(copy.deepcopy(doc)), built, verbose=False)


@pytest.fixture(scope="module")
def bar():
    return run(Document.from_dict(t2()), verbose=False)


# ----------------------------------------------------------------------------- T1

def direct(result):
    """optimize_compliance_3d on the run's mesh, with the supports and tractions built here from the face tags."""
    from galerkin.topology_optimization3d import optimize_compliance_3d
    doc = result.doc
    p = next(iter(doc.si["physics"].values()))
    mesh = result.mesh
    held = sorted({(int(n), c) for key in p["supports"] for n in np.unique(mesh.tagged_faces[key]) for c in range(3)})
    traction = {tag: tuple(float(v) for v in vector) for tag, vector in (p.get("traction") or {}).items()} or None
    body = p.get("body_force_density")
    keys = ("penalization_exponent", "minimum_stiffness_ratio", "move_limit", "relative_tolerance", "iteration_limit")
    defaults = {"penalization_exponent": 3.0, "minimum_stiffness_ratio": 1e-9, "move_limit": 0.2,
                "relative_tolerance": 1e-2, "iteration_limit": 200}
    extra = {k: (float(p[k]) if k in p else defaults[k]) for k in keys}
    extra["iteration_limit"] = int(extra["iteration_limit"])
    material = next(iter(doc.si["materials"].values()))
    return optimize_compliance_3d(mesh, youngs_modulus=float(material["youngs_modulus"]),
                                  poisson_ratio=float(material["poisson_ratio"]),
                                  prescribed_displacement={pair: 0.0 for pair in held},
                                  body_force_density=None if body is None else tuple(float(v) for v in body),
                                  traction=traction, volume_fraction=float(p["volume_fraction"]),
                                  filter_radius=float(p["filter_radius"]), **extra)


@pytest.mark.parametrize("case", ["t1", "t2"])
def test_t1_run_solve_on_mesh_and_the_engine_have_one_sha(case, cantilever, bar, request):
    whole = cantilever if case == "t1" else bar
    again = request.getfixturevalue("cantilever_again") if case == "t1" else solved_on_its_mesh(t2())
    eng = direct(whole)
    names = ("design_density", "filtered_density", "displacement", "compliance", "volume_fraction", "relative_update")
    a, b = shas(whole.arrays()), shas(again.arrays())
    c = shas({k: np.asarray(getattr(eng, k), dtype=float) for k in names})
    print(f"T1 {case}: {sum(a[k] == b[k] == c[k] for k in names)} of {len(names)} arrays with one SHA-256; "
          f"{whole.iteration_count} updates, {whole.reason}")
    assert a == b and all(a[k] == c[k] for k in names)
    assert whole.iteration_count == eng.iteration_count and whole.reason == eng.reason


# ----------------------------------------------------------------------------- T2

def test_t2_the_bar_s_closed_form_optimum(bar):
    comp = np.asarray(bar.compliance, dtype=float)
    volume = np.asarray(bar.volume_fraction, dtype=float) * L * A
    lower = (B * A * L ** 2 / 2) ** 2 / (E0 * volume + 1e-9 * E0 * (L * A - volume))
    cstar = B ** 2 * A * L ** 3 / (4 * E0 * F)
    error = abs(comp[-1] / cstar - 1)
    mesh = bar.mesh
    c = np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1)
    v = np.abs(np.asarray(mesh.volumes(), dtype=float))
    target = 2 * F * (1 - c[:, 0] / L)
    density = float(np.sum(v * np.abs(np.asarray(bar.filtered_density) - target)) / np.sum(v * target))
    print(f"T2: below the bound by {float(np.max((lower * (1 - 1e-12) - comp) / lower)):.3g} at worst; "
          f"|C/C* - 1| = {error:.3g}; L1 density {density:.3g}; {bar.iteration_count} updates, {bar.reason}; "
          f"{mesh.num_tets} tetrahedra")
    assert np.all(comp >= lower * (1 - 1e-12))
    assert error <= 1e-2
    assert density <= 5e-2


# ----------------------------------------------------------------------------- T3

def test_t3_the_cantilever_keeps_its_volume_and_never_stiffens_back(cantilever):
    v = np.asarray(cantilever.volume_fraction, dtype=float)
    c = np.asarray(cantilever.compliance, dtype=float)
    rise = float(np.max((c[1:] - c[:-1]) / c[:-1], initial=-np.inf))
    print(f"T3: largest |V - f| {float(np.abs(v - 0.3).max()):.3g}; largest relative compliance change between "
          f"updates {rise:.3g}")
    assert np.abs(v - 0.3).max() <= 1e-6
    assert rise <= 1e-9


# ----------------------------------------------------------------------------- T4

FRESH = """
import hashlib, json, sys
import numpy as np
from simcase import Document, run
r = run(Document.from_dict(json.loads(sys.stdin.read())), verbose=False)
print(json.dumps({k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in r.arrays().items()}))
"""


def test_k4_the_run_states_its_final_optimality_residual(cantilever):
    """Registered 2026-12-23: the summary's and the log's residual is the engine's last one, bit for bit."""
    engine = float(cantilever.optimization.optimality_residual[-1])
    stated = cantilever.summary()["optimality_residual"]
    assert stated["value"] == engine > 0 and "optimum" in stated["meaning"]
    assert any(f"optimality residual {engine:.3g} (0 at an optimum)" in line for line in cantilever.log)


def test_t4_bit_identical_in_one_process_and_in_a_fresh_one(cantilever, cantilever_again):
    fresh = subprocess.run([sys.executable, "-c", FRESH], input=json.dumps(t1()), capture_output=True, text=True,
                           check=True, cwd=ROOT)
    first = shas(cantilever.arrays())
    assert shas(cantilever_again.arrays()) == first
    assert json.loads(fresh.stdout.strip().splitlines()[-1]) == first


def test_a_run_leaves_nothing_behind_for_the_next_one():
    """Post hoc (2026-12-24): whole runs in one process, a small document again after itself and after another design."""
    small = t1()
    small["mesh"]["element_size"], p(small)["iteration_limit"] = "0.25 m", 8
    other = copy.deepcopy(small)
    p(other)["volume_fraction"] = 0.4
    first, second, _other, last = (shas(run(Document.from_dict(d), verbose=False).arrays()) for d in (small, small, other, small))
    assert first == second == last != _other


# ----------------------------------------------------------------------------- T5

def refusal(doc):
    with pytest.raises(DocumentError) as err:
        run(Document.from_dict(doc), verbose=False)
    e = err.value
    errs = [x for x in e.diagnostics if x.severity == "error"] if e.diagnostics else []
    return (errs[0].code, errs[0].path, errs[0].message) if len(errs) == 1 else (e.code, e.path, str(e))


def p(doc):
    return doc["physics"]["design"]


def cases():
    out = {}
    d = t1(); p(d)["supports"]["left"] = "roller"
    out["a roller"] = (d, "physics.design.supports.left")
    d = t1(); p(d)["prescribed_displacement"] = {"left": ["1 mm", "0 mm", "0 mm"]}
    out["a nonzero displacement"] = (d, "physics.design.prescribed_displacement")
    for value in (0, 1, 1.2):
        d = t1(); p(d)["volume_fraction"] = value
        out[f"volume fraction {value}"] = (d, "physics.design.volume_fraction")
    d = t1(); p(d)["filter_radius"] = "0 m"
    out["a filter radius of 0"] = (d, "physics.design.filter_radius")
    d = t1(); p(d)["penalization_exponent"] = 0.5
    out["p below 1"] = (d, "physics.design.penalization_exponent")
    for value in (0.005, 0.01):
        d = t1(); p(d)["move_limit"] = value
        out[f"a move limit of {value} within the tolerance"] = (d, "physics.design.move_limit")
    d = t1(); p(d)["relative_tolerance"] = 0.3
    out["a tolerance above the move limit"] = (d, "physics.design.move_limit")
    d = t1(); p(d)["iteration_limit"] = 1001
    out["an iteration limit above 1000"] = (d, "physics.design.iteration_limit")
    d = t1(); comp = d["geometry"]["components"]["beam"]
    comp["features"][0]["layers"] = [{"name": "a", "thickness": 0.25, "material": "steel"},
                                     {"name": "b", "thickness": 0.25, "material": "aluminium"}]
    d["materials"]["aluminium"] = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33}
    out["two solid materials"] = (d, "materials")
    d = t1(); del d["materials"]["steel"]["poisson_ratio"]
    out["a material without poisson_ratio"] = (d, "materials.steel.poisson_ratio")
    d = t1(); p(d)["traction"] = {"left": ["0 MPa", "-1 MPa", "0 MPa"]}
    out["a load on no free displacement"] = (d, "physics.design.traction.left")
    d = t1(); del p(d)["traction"]
    out["no load"] = (d, "physics.design")
    d = t1(); p(d)["traction"]["right"] = ["0 MPa", "-1 MPa"]
    out["a traction of two entries"] = (d, "physics.design.traction.right")
    d = t1(); comp = d["geometry"]["components"]["beam"]
    comp["dimension"] = "2d"
    out["a 2d component"] = (d, "geometry.components.beam.dimension")
    return out


@pytest.mark.parametrize("case", list(cases()))
def test_t5_refusals(case):
    doc, path = cases()[case]
    got = refusal(doc)
    print(f"T5 {case}: {got}")
    assert got[1] == path, got
