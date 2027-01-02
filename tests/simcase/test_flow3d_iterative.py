# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The iterative solvers of the 3D flow documents against the direct solve (registration "iterative solvers for the
3D flow documents", revised after its review; gates A1, A2, A2b, A3 and G).

Each compares the document run with ``"solver"`` against the same document without it, quantity by quantity, each
difference relative to the largest magnitude of that quantity in the direct run:
- A1: Stokes, minres-amg, on the duct at 0.25 mm (6,144 tetrahedra) and the cube at 0.15 mm (2,964): velocity,
  pressure, every flow rate, every wall shear stress and the dissipation, each ≤ 1e-7.
- A2: Navier–Stokes, gmres, the same two sizes, each ≤ 1e-8 (slow: the direct Navier–Stokes solves).
- A2b: Navier–Stokes, gmres, at Re about 100 (the duct at 0.25 mm, the inlet speed ten times A2's), each ≤ 1e-8;
  the iteration counts and Newton steps of both solves are printed, not asserted (slow).
- A3: the transient duct start-up example, 4 steps, gmres: velocity and pressure at every instant, every flow rate
  and wall force history, each ≤ 1e-8 (about 5 s).
- G: each iterative path twice in a process and once in a fresh process gives identical bytes.

Iteration counts, residual histories and times are printed, never asserted.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"


def steady(shape, size_mm, kind, inlet_mm_s=10.0, solver=None):
    """The probes' duct (1 x 1 x 8 mm) or cube (1 mm): an inlet on z0, no-slip sides, z1 traction free."""
    length = 8 if shape == "duct" else 1
    physics = {"type": "flow.navier_stokes3d" if kind == "ns" else "flow.stokes3d",
               "prescribed_velocity": {"z0": ["0 m/s", "0 m/s", f"{inlet_mm_s:g} mm/s"],
                                       **{s: ["0 m/s", "0 m/s", "0 m/s"] for s in ("left", "right", "bottom", "top")}},
               "traction": {"z1": ["0 Pa", "0 Pa", "0 Pa"]}}
    if solver:
        physics["solver"] = solver
    return {"openphysics": "0.3", "name": f"{shape} {size_mm} mm", "geometry": {"version": 1, "components": {"duct": {
        "dimension": "3d", "length_unit": "mm",
        "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": length},
        "background": {"material": None},
        "features": [{"name": "fluid", "type": "layers", "z0": 0,
                      "layers": [{"name": "fluid", "thickness": length, "material": "water"}]}]}}},
        "materials": {"water": {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3",
                                "source": "document value"}},
        "physics": {"flow": physics}, "mesh": {"element_size": f"{size_mm} mm"}, "study": {"type": "single"},
        "results": {"save_fields": False, "plots": False}}


def solved(data):
    return run(Document.from_dict(data), verbose=False)


def relative(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    scale = float(np.max(np.abs(b)))
    return float(np.max(np.abs(a - b))) / scale if scale > 0 else float(np.max(np.abs(a - b)))


def steady_differences(it, ref):
    s, r = it.solved, ref.solved
    out = {"velocity": relative(s.velocity, r.velocity), "pressure": relative(s.pressure, r.pressure),
           "dissipation": relative(s.viscous_dissipation, r.viscous_dissipation)}
    flows = {t: float(v) for t, v in r.volumetric_flow_rate.items()}
    scale = max(abs(v) for v in flows.values())
    out["flow rates"] = max(abs(float(s.volumetric_flow_rate[t]) - v) for t, v in flows.items()) / scale
    shear = {t: np.asarray(v) for t, v in r.wall_shear_stress.items() if len(v)}
    scale = max(float(np.max(np.abs(v))) for v in shear.values())
    out["wall shear"] = max(float(np.max(np.abs(np.asarray(s.wall_shear_stress[t]) - v))) for t, v in shear.items()) / scale
    return out


def compare_steady(shape, size_mm, kind, solver, bound, inlet_mm_s=10.0):
    ref = solved(steady(shape, size_mm, kind, inlet_mm_s))
    it = solved(steady(shape, size_mm, kind, inlet_mm_s, solver))
    found = steady_differences(it, ref)
    counts = {"linear_iterations": it.solved.linear_iterations,
              "newton (iterative, direct)": (getattr(it.solved, "iteration_count", None),
                                             getattr(ref.solved, "iteration_count", None))}
    print(f"{kind} {shape} {size_mm} mm, {solver}: {found}; {counts}")
    for name, value in found.items():
        assert value <= bound, (name, value)


@pytest.mark.parametrize("shape, size_mm", [("duct", 0.25), ("cube", 0.15)])
def test_a1_minres_amg_matches_direct(shape, size_mm):
    compare_steady(shape, size_mm, "stokes", "minres-amg", 1e-7)


@pytest.mark.slow
@pytest.mark.parametrize("shape, size_mm", [("duct", 0.25), ("cube", 0.15)])
def test_a2_gmres_matches_direct(shape, size_mm):
    compare_steady(shape, size_mm, "ns", "gmres", 1e-8)


@pytest.mark.slow
def test_a2b_gmres_matches_direct_at_re_about_100():
    """Re = rho U L / mu = 1000 * 0.1 * 1e-3 / 1e-3 = 100 on the 1 mm duct with a 100 mm/s inlet."""
    compare_steady("duct", 0.25, "ns", "gmres", 1e-8, inlet_mm_s=100.0)


def startup(solver=None, steps=4):
    data = json.loads((EXAMPLES / "transient_duct_startup3d.json").read_text(encoding="utf-8"))
    times = data["study"]["time"]["values"]
    data["study"]["time"]["values"] = times[:steps + 1]
    data["results"] = {**data.get("results", {}), "save_fields": False, "plots": False}
    if solver:
        data["physics"]["flow"]["solver"] = solver
    return data


def test_a3_transient_gmres_matches_direct():
    ref, it = solved(startup()), solved(startup("gmres"))
    found = {"velocity": relative(it.solved.velocity, ref.solved.velocity),
             "pressure": relative(it.solved.pressure, ref.solved.pressure),
             "flow rates": max(relative(it.flow_rate[b], v) for b, v in ref.flow_rate.items()),
             "wall forces": max(relative(it.wall_force[b], v) for b, v in ref.wall_force.items())}
    print("A3:", found, "linear iterations", it.solved.linear_iterations)
    for name, value in found.items():
        assert value <= 1e-8, (name, value)


DIGEST = """
import hashlib
import numpy as np


def digest(result):
    h = hashlib.sha256()
    for name, a in sorted(result.arrays().items()):
        h.update(name.encode())
        h.update(np.ascontiguousarray(a).tobytes())
    return h.hexdigest()
"""
exec(DIGEST)


@pytest.mark.parametrize("kind, solver", [("stokes", "minres-amg"), ("ns", "gmres")])
def test_g_determinism(kind, solver, tmp_path):
    data = steady("duct", 0.5, kind, solver=solver)
    first = digest(solved(data))
    assert digest(solved(data)) == first
    path = tmp_path / "doc.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    code = (DIGEST + "\nimport json\nfrom simcase import Document, run\n"
            f"print(digest(run(Document.from_dict(json.load(open({str(path)!r}))), verbose=False)))\n")
    env = {**os.environ, "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", "1"),
           "PYTHONPATH": os.pathsep.join(p for p in sys.path if p)}
    out = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env=env, capture_output=True, text=True, check=True)
    assert out.stdout.strip().splitlines()[-1] == first


# ----------------------------------------------------------------------------- R7: viscosity contrast (V1a, V1b, V2, V3, V4)

def layers(ratio, kind="stokes", solver=None, tolerance=None, size_mm=0.3):
    """The review's case: two equal layers of a 3 x 2 x 1 mm box, the upper one ``ratio`` times more viscous; a lid
    on top (z1) moving at 1 mm/s along x, every other face no-slip. At 0.3 mm the solve has 19,881 unknowns, near the
    review's 19,545 (post hoc: the first run used 0.25 mm, 24,273 unknowns; both are reported on the page)."""
    wall = ["0 m/s", "0 m/s", "0 m/s"]
    physics = {"type": "flow.navier_stokes3d" if kind == "ns" else "flow.stokes3d",
               "prescribed_velocity": {"z1": ["1 mm/s", "0 m/s", "0 m/s"],
                                       **{s: wall for s in ("z0", "left", "right", "bottom", "top")}}}
    if solver:
        physics["solver"] = solver
    if tolerance is not None:
        physics["relative_tolerance"] = tolerance
    low = {"dynamic_viscosity": "1e-3 Pa s", "mass_density": "1000 kg/m^3", "source": "document value"}
    high = {"dynamic_viscosity": f"{1e-3 * ratio:.6g} Pa s", "mass_density": "1000 kg/m^3",
            "source": "document value"}
    return {"openphysics": "0.3", "name": f"two layers, ratio {ratio:g}", "geometry": {"version": 1, "components": {
        "box": {"dimension": "3d", "length_unit": "mm",
                "domain": {"xmin": 0, "xmax": 3, "ymin": 0, "ymax": 2, "zmin": 0, "zmax": 1},
                "background": {"material": None},
                "features": [{"name": "stack", "type": "layers", "z0": 0,
                              "layers": [{"name": "lower", "thickness": 0.5, "material": "low"},
                                         {"name": "upper", "thickness": 0.5, "material": "high"}]}]}}},
        "materials": {"low": low, "high": high}, "physics": {"flow": physics},
        "mesh": {"element_size": f"{size_mm} mm"}, "study": {"type": "single"},
        "results": {"save_fields": False, "plots": False}}


def allowed_tolerance(ratio):
    from simcase import flow3d
    return max(flow3d.TOLERANCE_FLOOR, flow3d.MAXIMUM_RELATIVE_TOLERANCE / ratio)


def contrast_warnings(result):
    return [d for d in result.doc.diagnostics if d.code == "W-ITERATIVE-VISCOSITY-CONTRAST"]


@pytest.mark.parametrize("ratio", [1e2, 1e4, 1e6])
def test_v1a_minres_at_the_largest_allowed_tolerance_matches_direct(ratio):
    tolerance = allowed_tolerance(ratio)
    ref = solved(layers(ratio))
    it = solved(layers(ratio, solver="minres-amg", tolerance=tolerance))
    found = steady_differences(it, ref)
    met = all(value <= 1e-4 for value in found.values())
    print(f"V1a r = {ratio:g}, tolerance {tolerance:g}, {len(it.mesh.tets)} tetrahedra: {found}; "
          f"linear iterations {it.solved.linear_iterations}; verdict {'met' if met else 'registered, not met'}")
    # post hoc (2026-12-23): the warning starts at 1e6, the ratio where this test measured the bound exceeded (2.1e-4) until
    # MINRES judged the residual weighted by the viscosities too (2027-01-02); the rule and the bound are unchanged
    assert bool(contrast_warnings(it)) == (ratio >= 1e6)
    assert met, found


def test_v1b_a_tolerance_above_the_rule_is_refused(monkeypatch):
    import galerkin.stokes3d as st
    monkeypatch.setattr(st, "solve_stokes_3d", lambda *a, **k: (_ for _ in ()).throw(AssertionError("engine called")))
    from simcase import DocumentError
    with pytest.raises(DocumentError) as info:
        solved(layers(1e4, solver="minres-amg", tolerance=1e-8))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.flow.relative_tolerance")
    assert "1e+04" in str(info.value) or "10000" in str(info.value)


@pytest.mark.parametrize("solver, kind", [("minres-amg", "stokes"), ("gmres", "ns")])
def test_v2_the_contrast_warning_fires_at_1e6_and_not_at_1e5(solver, kind, monkeypatch):
    """The warning is raised in the kind's preparation, before the solve, so the solve is stubbed out here. Post hoc
    (2026-12-23): the registered 1e8 and 1e6 became 1e6 and 1e5 when the threshold moved from 1e7 to 1e6."""
    from simcase import Document, flow3d, thermal3d
    fired = {}
    for ratio in (1e6, 1e5):
        doc = Document.from_dict(layers(ratio, kind=kind, solver=solver))
        doc.validate()
        mesh, route, built = thermal3d.build(doc)
        flow3d.prepare(doc, mesh, route, built)
        fired[ratio] = [d for d in doc.diagnostics if d.code == "W-ITERATIVE-VISCOSITY-CONTRAST"]
    assert len(fired[1e6]) == 1 and fired[1e6][0].path == "physics.flow.solver" and '"direct"' in fired[1e6][0].message
    assert fired[1e5] == []


def inclusion(solver=None):
    """The probes' duct (1 x 1 x 8 mm, 0.25 mm) with a 0.25 mm cube of a fluid 1e4 times more viscous at its centre."""
    data = steady("duct", 0.25, "stokes", solver=solver)
    comp = data["geometry"]["components"]["duct"]
    comp["features"] = [{"name": "plug", "type": "box", "xmin": 0.375, "xmax": 0.625, "ymin": 0.375, "ymax": 0.625,
                         "zmin": 3.875, "zmax": 4.125, "material": "thick"}]
    comp["background"] = {"material": "water"}
    comp["selections"] = {"inlet": {"boundary": "domain.z0"}, "outlet": {"boundary": "domain.z1"},
                          "walls": {"boundary": {"any": ["domain.x0", "domain.x1", "domain.y0", "domain.y1"]}}}
    flow = data["physics"]["flow"]
    flow["prescribed_velocity"] = {"inlet": ["0 m/s", "0 m/s", "10 mm/s"], "walls": ["0 m/s", "0 m/s", "0 m/s"]}
    flow["traction"] = {"outlet": ["0 Pa", "0 Pa", "0 Pa"]}
    data["materials"]["thick"] = {"dynamic_viscosity": "10 Pa s", "mass_density": "1000 kg/m^3",
                                  "source": "document value"}
    return data


def test_v3_a_viscous_inclusion_at_the_default_tolerance_matches_direct():
    """Not met when registered (2026-12-23): restarted hundreds of times, MINRES stopped at its 5000-iteration limit and the run
    was refused. Met since it goes on without restarts (2027-01-02)."""
    ref, it = solved(inclusion()), solved(inclusion("minres-amg"))
    found = steady_differences(it, ref)
    print("V3:", found, "linear iterations", it.solved.linear_iterations)
    for name, value in found.items():
        assert value <= 1e-4, (name, value)


def test_an_iterative_solve_that_stops_across_a_contrast_is_refused_in_words(monkeypatch):
    from galerkin import _stokes3d_iterative
    from simcase import DocumentError
    monkeypatch.setattr(_stokes3d_iterative, "MAX_ITERATIONS", 30)
    with pytest.raises(DocumentError) as info:
        solved(layers(1e4, solver="minres-amg", size_mm=0.5))
    assert (info.value.code, info.value.path) == ("E-DOMAIN", "physics.flow.solver")
    assert '"direct"; many separate regions' in str(info.value) and "stretched" not in str(info.value)


@pytest.mark.slow
def test_v4_gmres_across_a_viscosity_contrast_is_reported():
    """Reported: if a case below 1e7 exceeds 1e-3, a gmres threshold is registered before coding one. Asserted: no
    wrong field comes back silently, so a run either completes (and is reported) or is refused at the solver. The
    three ratios are one test, so that it can stand on the slow list (each alone takes 20 to 30 s)."""
    from simcase import DocumentError
    for ratio in (1e2, 1e4, 1e6):
        ref = solved(layers(ratio, kind="ns"))
        try:
            it = solved(layers(ratio, kind="ns", solver="gmres"))
        except DocumentError as exc:
            print(f"V4 r = {ratio:g}: refused, {exc.code} at {exc.path}: {str(exc)[:140]}")
            assert (exc.code, exc.path) == ("E-DOMAIN", "physics.flow.solver")
            continue
        found = steady_differences(it, ref)
        print(f"V4 r = {ratio:g}: {found}; linear iterations {it.solved.linear_iterations}; Newton "
              f"{(it.solved.iteration_count, ref.solved.iteration_count)}; verdict "
              f"{'within 1e-3' if max(found.values()) <= 1e-3 else 'above 1e-3: a threshold must be registered'}")
