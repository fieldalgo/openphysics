# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The solver key of the 3D flow documents: refusals, the dependency check, the size bounds and the cost warning
(registration "iterative solvers for the 3D flow documents", revised after its review; gates R, C and W).

- R: coded refusals (plain "minres", a solver another type takes, keys that do not apply, no PyAMG, each iterative
  bound, a non-converging MINRES, a stalled GMRES); none falls back to direct.
- C: W-DIRECT-SOLVE-COST from DIRECT_COST_UNKNOWNS (a stubbed threshold) with the exact "solver" line, and not
  below; the warning changes no bit of the result; relative_tolerance 1e-5 refused, 1e-6 accepted; no PyAMG gives
  E-DEPENDENCY-MISSING before meshing; the memory comparison with a stubbed machine memory.
- W: W-ITERATIVE-STRETCHED-CELLS with the engine's measure on a layer ten times thinner than the element size, not
  on the examples' duct and never with direct.

The agreement gates (A1, A2, A2b, A3) are in test_flow3d_iterative.py.
"""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, DocumentError, flow3d, run  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "simcase"


def example(name, **physics):
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    entry = data["physics"][next(iter(data["physics"]))]
    entry.update(physics)
    return data


def stokes(**physics):
    return example("flow_duct_stokes3d", **physics)


def navier_stokes(**physics):
    return example("flow_duct_navier_stokes3d", **physics)


def transient(**physics):
    return example("transient_duct_startup3d", **physics)


def path_of(data, key):
    return f"physics.{next(iter(data['physics']))}.{key}"


def refusal(data):
    with pytest.raises(DocumentError) as info:
        run(Document.from_dict(data), verbose=False)
    exc = info.value
    found = [(d.code, d.path) for d in getattr(exc, "diagnostics", ())] or [(exc.code, exc.path)]
    return found


@pytest.fixture
def no_solve(monkeypatch):
    """Every engine call fails: a refusal raised before the solve never reaches it (and nothing falls back)."""
    import galerkin.navier_stokes3d as ns
    import galerkin.stokes3d as st
    import galerkin.transient_navier_stokes3d as tns

    def fail(*_a, **_k):
        raise AssertionError("the engine was called")
    for module, name in ((st, "solve_stokes_3d"), (ns, "solve_navier_stokes_3d"),
                         (tns, "solve_transient_navier_stokes_3d")):
        monkeypatch.setattr(module, name, fail)


REFUSALS = [
    ("plain minres", lambda: stokes(solver="minres"), "E-CONTRACT", "solver"),
    ("gmres for Stokes", lambda: stokes(solver="gmres"), "E-DOMAIN", "solver"),
    ("minres-amg for Navier-Stokes", lambda: navier_stokes(solver="minres-amg"), "E-DOMAIN", "solver"),
    ("an unknown solver", lambda: transient(solver="cg"), "E-DOMAIN", "solver"),
    ("relative_tolerance with direct", lambda: stokes(relative_tolerance=1e-8), "E-CONTRACT", "relative_tolerance"),
    ("relative_tolerance for Navier-Stokes", lambda: navier_stokes(solver="gmres", relative_tolerance=1e-8),
     "E-CONTRACT", "relative_tolerance"),
    ("relative_tolerance 1e-5", lambda: stokes(solver="minres-amg", relative_tolerance=1e-5), "E-DOMAIN",
     "relative_tolerance"),
    ("schur_complement with direct", lambda: navier_stokes(schur_complement="lsc"), "E-CONTRACT",
     "schur_complement"),
    ("schur_complement for Stokes", lambda: stokes(solver="minres-amg", schur_complement="lsc"), "E-CONTRACT",
     "schur_complement"),
]


@pytest.mark.parametrize("build, code, key", [(b, c, k) for _n, b, c, k in REFUSALS], ids=[n for n, *_ in REFUSALS])
def test_r_keys_that_do_not_apply_are_refused(build, code, key, no_solve):
    data = build()
    assert (code, path_of(data, key)) in refusal(data)


def test_c_relative_tolerance_1e6_is_accepted():
    doc = Document.from_dict(stokes(solver="minres-amg", relative_tolerance=1e-6))
    doc.validate()


@pytest.mark.parametrize("build", [lambda: stokes(solver="minres-amg"), lambda: navier_stokes(solver="gmres"),
                                   lambda: transient(solver="gmres")])
def test_c_no_pyamg_is_e_dependency_missing_before_meshing(build, monkeypatch, no_solve):
    from simcase import thermal3d
    real = importlib.util.find_spec
    monkeypatch.setattr(importlib.util, "find_spec", lambda name, *a: None if name == "pyamg" else real(name, *a))
    monkeypatch.setattr(thermal3d, "build", lambda *_a, **_k: (_ for _ in ()).throw(AssertionError("meshed")))
    data = build()
    with pytest.raises(DocumentError) as info:
        run(Document.from_dict(data), verbose=False)
    found = [(d.code, d.path) for d in getattr(info.value, "diagnostics", ())] or [(info.value.code, info.value.path)]
    assert ("E-DEPENDENCY-MISSING", path_of(data, "solver")) in found
    assert 'pip install "galerkin[amg]"' in str(info.value)


@pytest.mark.parametrize("build, kind", [(lambda: stokes(solver="minres-amg"), flow3d.STOKES),
                                         (lambda: navier_stokes(solver="gmres"), flow3d.NAVIER_STOKES),
                                         (lambda: transient(solver="gmres"), flow3d.TRANSIENT3D)])
def test_r_each_iterative_bound(build, kind, monkeypatch, no_solve):
    monkeypatch.setitem(flow3d.ITERATIVE_UNKNOWNS, kind, 100)
    assert ("E-MESH-COUNT", "mesh.element_size") in refusal(build())


def test_c_the_machine_memory_is_compared(monkeypatch, no_solve):
    monkeypatch.setattr(flow3d, "machine_memory", lambda: 1024 ** 2)            # 1 MiB
    assert ("E-MESH-COUNT", "mesh.element_size") in refusal(navier_stokes(solver="gmres"))
    monkeypatch.setattr(flow3d, "machine_memory", lambda: None)
    record = flow3d.memory_record(flow3d.NAVIER_STOKES, "gmres", 100_000)
    assert record["machine_memory_gib"] is None and "fixed bound" in record["compared_with"]
    assert record["memory_estimate_gib"] == round(100_000 * 19.6 * 1024 / 1024 ** 3, 3)


def digest(result):
    return {name: np.ascontiguousarray(a).tobytes() for name, a in result.arrays().items()}


def test_c_the_direct_cost_warning(monkeypatch):
    plain = run(Document.from_dict(stokes()), verbose=False)
    assert not any(d.code == "W-DIRECT-SOLVE-COST" for d in plain.doc.diagnostics)
    unknowns = int(plain.summary()["mesh"]["nodes"]) + 3 * (int(plain.summary()["mesh"]["nodes"])
                                                            + int(plain.summary()["mesh"]["edges"]))
    monkeypatch.setattr(flow3d, "DIRECT_COST_UNKNOWNS", unknowns + 1)
    assert not any(d.code == "W-DIRECT-SOLVE-COST" for d in run(Document.from_dict(stokes()), verbose=False)
                   .doc.diagnostics)
    monkeypatch.setattr(flow3d, "DIRECT_COST_UNKNOWNS", unknowns)
    warned = run(Document.from_dict(stokes()), verbose=False)
    found = [d for d in warned.doc.diagnostics if d.code == "W-DIRECT-SOLVE-COST"]
    assert len(found) == 1 and found[0].path == path_of(stokes(), "type").rsplit(".", 1)[0]
    assert '"solver": "minres-amg"' in found[0].message
    assert digest(warned) == digest(plain)
    seconds, gib = flow3d.direct_cost(flow3d.NAVIER_STOKES, 73_834)
    assert (seconds, gib) == (988.0, 4.70)


def test_c_the_cost_follows_the_cross_section():
    """The meshes of the extrude route: 1 for a cube, less for a rod, less for a U than for the box around it, and a long thin tube on a
    room, which costs nothing, does not hide the room."""
    from simcase import thermal3d

    def shape(x, y, z, *voids):
        data = stokes()
        component = next(iter(data["geometry"]["components"].values()))
        component["domain"] = {"xmin": 0, "xmax": x, "ymin": 0, "ymax": y, "zmin": 0, "zmax": z}
        component["features"][0]["layers"][0]["thickness"] = z
        data["mesh"] = {"element_size": "0.2 mm"}
        mesh = thermal3d.build(Document.from_dict(data))[0]
        if voids:
            from galerkin.mesh3d import Mesh3D
            tets, (x0, x1, top) = np.asarray(mesh.tets), voids
            middle = 1e3 * np.asarray(mesh.nodes)[tets].mean(axis=1)            # mm
            if top is not None:
                kept = tets[~((middle[:, 0] > x0) & (middle[:, 0] < x1) & (middle[:, 2] < top))]
            else:                                                    # a tube from x0 to x1 above the room
                kept = tets[(middle[:, 2] < 1) | ((middle[:, :2] > x0) & (middle[:, :2] < x1)).all(axis=1)]
            used, new = np.unique(kept, return_inverse=True)
            mesh = Mesh3D(np.asarray(mesh.nodes)[used], new.reshape(-1, 4), {})
        return flow3d.compactness(mesh)
    cube, rod, box, folded = shape(1, 1, 1), shape(1, 1, 8), shape(3, 1, 5), shape(3, 1, 5, 1, 2, 4)
    assert cube > 0.8 and rod < 0.5 * cube and folded < 0.8 * box
    room = shape(1, 1, 9, 0.4, 0.6, None)
    assert room > 1.5 * shape(1, 1, 9)
    whole, part = (flow3d.direct_cost(flow3d.STOKES, 90_000, shape=s) for s in (1.0, 0.5))
    assert part[0] == pytest.approx(whole[0] / 2 ** 1.5) and part[1] < whole[1]


def test_r_a_minres_that_does_not_converge_is_e_domain(monkeypatch):
    """The engine's own refusal (a true residual above 10 relative_tolerance), with the solve's residual replaced."""
    from galerkin import _stokes3d_iterative as iterative
    real = iterative.solve

    def unconverged(*args, **kwargs):
        x, iterations, _residual, info = real(*args, **kwargs)
        return x, iterations, 1.0, info
    monkeypatch.setattr(iterative, "solve", unconverged)
    data = stokes(solver="minres-amg")
    assert ("E-DOMAIN", path_of(data, "solver")) in refusal(data)
    with pytest.raises(DocumentError) as info:                    # R7 10.3: the refusal names the next step
        run(Document.from_dict(data), verbose=False)
    assert '"direct"' in str(info.value)


def test_r_a_stalled_gmres_is_e_domain(monkeypatch):
    from galerkin import _navier_stokes3d_krylov as kr
    monkeypatch.setitem(kr.INJECT, "max_iterations", 1)
    for data in (navier_stokes(solver="gmres"), transient(solver="gmres")):
        assert ("E-DOMAIN", path_of(data, "solver")) in refusal(data)


# ----------------------------------------------------------------------------- W

def stretched(build, thin_mm, element_mm):
    """The duct with its stack split into a thin first layer: tetrahedra about element/thin times flatter."""
    data = build(solver=flow3d.ITERATIVE[build()["physics"]["flow"]["type"]])
    feature = data["geometry"]["components"]["duct"]["features"][0]
    total = feature["layers"][0]["thickness"]
    feature["layers"] = [{"name": "fluid_wall", "thickness": thin_mm, "material": "water"},
                         {"name": "fluid", "thickness": total - thin_mm, "material": "water"}]
    data["mesh"] = {**data.get("mesh", {}), "element_size": f"{element_mm} mm"}
    return data


def stretch_diagnostics(data):
    """The kind's preparation of the solve (meshing, tagging, the size and stretch checks), without solving."""
    from simcase import thermal3d, transient_flow
    doc = Document.from_dict(data)
    doc.validate()
    if data["physics"]["flow"]["type"] == "flow.transient_navier_stokes3d":
        transient_flow.prepare3d(doc)
    else:
        mesh, route, built = thermal3d.build(doc)
        flow3d.prepare(doc, mesh, route, built)
    return [d for d in doc.diagnostics if d.code == "W-ITERATIVE-STRETCHED-CELLS"]


@pytest.mark.parametrize("build", [stokes, navier_stokes, transient], ids=["stokes", "navier-stokes", "transient"])
def test_w_layers_ten_times_thinner_than_the_element_size_warn(build):
    """W: a layer ten times thinner than the element size gives W-ITERATIVE-STRETCHED-CELLS with the engine's
    measure, before the solve; the duct of the examples with the iterative solver does not."""
    found = stretch_diagnostics(stretched(build, 0.025, 0.25))
    assert len(found) == 1 and found[0].path == "physics.flow"
    assert "times its shortest (above 4)" in found[0].message
    plain = build(solver=flow3d.ITERATIVE[build()["physics"]["flow"]["type"]])
    assert stretch_diagnostics(plain) == []


def test_w_direct_never_warns_on_stretched_cells():
    data = stretched(stokes, 0.025, 0.25)
    data["physics"]["flow"].pop("solver")
    assert stretch_diagnostics(data) == []


def cost_warnings(data, monkeypatch):
    from simcase import thermal3d
    monkeypatch.setattr(flow3d, "DIRECT_COST_UNKNOWNS", 1)
    doc = Document.from_dict(data)
    doc.validate()
    mesh, route, built = thermal3d.build(doc)
    flow3d.prepare(doc, mesh, route, built)
    return [d.message for d in doc.diagnostics if d.code == "W-DIRECT-SOLVE-COST"]


def test_c_the_cost_warning_gives_no_iterative_advice_on_stretched_cells(monkeypatch):
    """R7 10.2: on a thin layer (cells stretched beyond 4:1) the direct cost warning does not recommend the iterative
    solver; it always says what its estimate is from."""
    data = stretched(stokes, 0.025, 0.25)
    data["physics"]["flow"].pop("solver")
    (thin,) = cost_warnings(data, monkeypatch)
    assert '"solver": "minres-amg"' not in thin and "not validated" in thin and "cross-section of this body" in thin
    (plain,) = cost_warnings(stokes(), monkeypatch)
    assert '"solver": "minres-amg"' in plain and "cross-section of this body" in plain
