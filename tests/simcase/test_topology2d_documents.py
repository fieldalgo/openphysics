# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``mechanics.topology2d``: the engine's 2D minimum-compliance topology optimization behind a document type.

Registered before the implementation (2026-12-23), never loosened:
- C1: every array of a run, and of the fields.npz the command line writes, has the SHA-256 of
  ``optimize_compliance`` called by the test on the saved mesh with SI numbers the test writes itself.
- C2: twice in one process and once in a new process: bit-identical.
- C3: the refusals, by code and path, before any solve.
- T1: the strip under its own axial body force (nu = 0, p = 1, f = 0.5, r = 2h), h = 0.05 and 0.025 m: C >= C_LB(V)
  (1 - 1e-12) at every iterate, |C/C* - 1| <= 1e-2, the finer error <= the coarser, L1 density <= 5e-2.
- T2: with no update, C = W / [e + f^p (1 - e)], W the external work of the same document as mechanics.elasticity2d,
  <= 1e-9, at two values e of minimum_stiffness_ratio (1e-9 and 0.1).
- T3: the example: |V - f| <= 1e-6 at every iterate; the compliance never rises by more than 1e-9 relative.
- T4: the example at h and h/2 with the filter radius fixed: final compliances within 5e-2.
T5 (scikit-fem) is test_crosscheck_skfem_topology2d_documents.py.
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

from simcase import Document, run
from simcase import topology2d as kind
from simcase.diagnostics import DocumentError

ROOT = Path(__file__).resolve().parents[2]
EXAMPLE = ROOT / "examples" / "simcase" / "topology_cantilever2d.json"
E0 = 200e9
P, C = ("physics", "design"), ("geometry", "components", "plate")


def cantilever() -> dict:
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


def changed(d, path, value) -> dict:
    at = d
    for key in path[:-1]:
        at = at[key]
    if value is KeyError:
        del at[path[-1]]
    else:
        at[path[-1]] = value
    return d


def strip(h) -> dict:
    """2 m x 0.5 m, clamped at x = 0, a uniform axial body force of 1 MN/m^3."""
    d = cantilever()
    d["geometry"]["components"]["plate"] = {
        "dimension": "2d", "length_unit": "m", "depth": None, "background": {"material": "steel"}, "features": [],
        "domain": {"xmin": 0, "xmax": 2, "ymin": 0, "ymax": 0.5}}
    d["materials"]["steel"]["poisson_ratio"] = 0
    d["physics"]["design"] = {
        "type": kind.TYPE, "plane": "stress", "prescribed_displacement": {"left": {"x": "0 m", "y": "0 m"}},
        "body_force_density": ["1e6 N/m^3", "0 N/m^3"], "volume_fraction": 0.5, "filter_radius": f"{2 * h} m",
        "penalization_exponent": 1, "relative_tolerance": 1e-3, "iteration_limit": 300}
    d["mesh"]["element_size"] = f"{h} m"
    return d


def half_beam() -> dict:
    """A half beam on component supports: symmetry (x) on the left, a roller (y) on the right, the load on top."""
    d = cantilever()
    changed(d, (*C, "features"), [])
    changed(d, (*P, "prescribed_displacement"), {"left": {"x": "0 mm"}, "right": {"y": "0 mm"}})
    changed(d, (*P, "traction"), {"top": ["0 MPa", "-2 MPa"]})
    changed(d, (*P, "plane"), "strain")
    changed(d, (*P, "iteration_limit"), 5)
    return d


def solve(d):
    return run(Document.from_dict(copy.deepcopy(d)), verbose=False)


def shas(arrays) -> dict:
    return {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in arrays.items()}


@pytest.fixture(scope="module")
def example():
    return solve(cantilever())


# ----------------------------------------------------------------------------- C1, C2

def engine(saved, tagged_edges, supports, load, plane, iterations) -> dict:
    """The engine on the saved mesh. Supports are found here from the coordinates, and so are the loaded edges; their
    order is the mesh tag's, because the load sums edge by edge and another order changes its last bit (1.2e-16
    relative), which the updates then carry into every array."""
    from galerkin.mesh import Mesh
    from galerkin.topology_optimization import optimize_compliance
    nodes, tris = saved["node_coordinates"], saved["triangles"]
    lo, hi = nodes.min(axis=0), nodes.max(axis=0)
    at = {"left": nodes[:, 0] == lo[0], "right": nodes[:, 0] == hi[0], "top": nodes[:, 1] == hi[1]}
    pairs = np.sort(np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(pairs, axis=0, return_counts=True)
    side, vector = load
    found = unique[(counts == 1) & at[side][unique].all(axis=1)]
    edges = np.asarray(tagged_edges[side])
    assert {tuple(sorted(e)) for e in edges.tolist()} == {tuple(e) for e in found.tolist()}
    fixed = {(int(n), c): 0.0 for name, comps in supports.items() for n in np.flatnonzero(at[name]) for c in comps}
    r = optimize_compliance(Mesh(nodes, tris, {}, {side: edges}), youngs_modulus=200e9, poisson_ratio=0.3, plane=plane,
                            prescribed_displacement=fixed, traction={side: vector}, volume_fraction=0.4,
                            filter_radius=0.008, iteration_limit=iterations)
    return {k: getattr(r, k) for k in ("design_density", "filtered_density", "displacement", "compliance_per_depth",
                                       "volume_fraction", "relative_update", "optimality_residual")}


def test_c1_c2_run_command_line_and_engine_have_one_sha(example, tmp_path):
    arrays = example.arrays()
    assert shas(solve(cantilever()).arrays()) == shas(arrays)
    out = tmp_path / "out"
    subprocess.run([sys.executable, "-m", "simcase", "run", str(EXAMPLE), "-o", str(out)], check=True,
                   capture_output=True, cwd=ROOT)
    with np.load(out / "fields.npz") as f:
        saved = {k: f[k] for k in f.files if k not in ("result_format", "field_layout", "metadata_json")}
    assert shas(saved) == shas(arrays)
    direct = shas(engine(saved, example.mesh.boundary_edges, {"left": (0, 1)}, ("right", (0.0, -10e6)), "stress", 60))
    assert direct == {k: v for k, v in shas(arrays).items() if k in direct}
    assert len(arrays) == len(direct) + 3                                        # the rest is the mesh
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    assert summary["compliance_per_depth"]["value"] == arrays["compliance_per_depth"][-1]
    assert summary["compliance"]["value"] == arrays["compliance_per_depth"][-1] * 0.005       # the 5 mm depth


def test_c1_component_supports_and_plane_strain():
    r = solve(half_beam())
    arrays = r.arrays()
    direct = shas(engine(arrays, r.mesh.boundary_edges, {"left": (0,), "right": (1,)}, ("top", (0.0, -2e6)),
                         "strain", 5))
    assert direct == {k: v for k, v in shas(arrays).items() if k in direct}


def test_example_file_is_the_example_python_lists():
    from simcase.examples import EXAMPLES
    assert EXAMPLES["topology_cantilever2d"] == cantilever()


# ----------------------------------------------------------------------------- T1 to T4

def test_t1_the_strips_closed_form_optimum():
    b, H, L, f = 1e6, 0.5, 2.0, 0.5
    best = b ** 2 * H * L ** 3 / (4 * E0 * f)
    errors = []
    for h in (0.05, 0.025):
        r = solve(strip(h))
        volume = r.volume_fraction * L * H
        lower = (b * H * L ** 2 / 2) ** 2 / (E0 * volume + 1e-9 * E0 * (L * H - volume))
        assert np.all(r.compliance_per_depth >= lower * (1 - 1e-12))
        errors.append(abs(r.compliance_per_depth[-1] / best - 1))
        areas = r.mesh.areas()
        target = 2 * f * (1 - r.mesh.nodes[r.mesh.triangles].mean(axis=1)[:, 0] / L)
        density = np.sum(areas * np.abs(r.filtered_density - target)) / np.sum(areas * target)
        print(f"T1 h {h}: |C/C* - 1| {errors[-1]:.3g}, L1 density {density:.3g}, closest to the bound "
              f"{(r.compliance_per_depth / lower - 1).min():.3g}, {r.iteration_count} updates, {r.reason}")
        assert errors[-1] <= 1e-2
        assert density <= 5e-2
    assert errors[1] <= errors[0]


@pytest.mark.parametrize("ratio", [1e-9, 0.1])
def test_t2_a_uniform_design_scales_the_elasticity_document(ratio):
    d = cantilever()
    changed(d, (*P, "iteration_limit"), 0)
    changed(d, (*P, "minimum_stiffness_ratio"), ratio)
    r = solve(d)
    e = cantilever()
    e["physics"] = {"plate": {"type": "mechanics.elasticity2d", "plane": "stress",
                              "prescribed_displacement": d["physics"]["design"]["prescribed_displacement"],
                              "traction": d["physics"]["design"]["traction"]}}
    solid = solve(e).fields
    assert np.array_equal(solid["node_coordinates"], r.mesh.nodes)
    # the external work of the constant traction over the right side: P1 displacements are linear along each edge
    edges = np.asarray(r.mesh.boundary_edges["right"])
    length = np.linalg.norm(r.mesh.nodes[edges[:, 1]] - r.mesh.nodes[edges[:, 0]], axis=1)
    work = float(np.sum(length * solid["displacement"][edges].mean(axis=1)[:, 1]) * -10e6)
    expected = work / (ratio + 0.4 ** 3 * (1 - ratio))
    error = abs(r.compliance_per_depth[0] / expected - 1)
    print(f"T2 ratio {ratio}: {error:.3g}")
    assert len(r.compliance_per_depth) == 1
    assert error <= 1e-9


def test_t3_the_volume_holds_and_the_compliance_never_rises(example):
    c, v = example.compliance_per_depth, example.volume_fraction
    print("T3 |V - f|", np.abs(v - 0.4).max(), "largest change", np.max(np.diff(c) / c[:-1]))
    assert np.abs(v - 0.4).max() <= 1e-6
    assert np.max(np.diff(c) / c[:-1]) <= 1e-9


@pytest.mark.slow
def test_t4_the_compliance_does_not_depend_on_the_mesh(example):
    fine = solve(changed(cantilever(), ("mesh", "element_size"), "2 mm"))
    difference = abs(fine.compliance_per_depth[-1] / example.compliance_per_depth[-1] - 1)
    print("T4", example.compliance_per_depth[-1], fine.compliance_per_depth[-1], "difference", difference)
    assert difference <= 5e-2


# ----------------------------------------------------------------------------- C3

TWO = [{"name": "inlay", "type": "rect", "x": 150, "y": 0, "w": 50, "h": 100, "material": "aluminium"}]
SPLIT = [{"name": "inlay", "type": "rect", "x": 150, "y": 0, "w": 50, "h": 100, "material": "steel"}]
REFUSALS = {
    "a nonzero displacement": ((*P, "prescribed_displacement", "left", "x"), "1 mm", "E-CONTRACT",
                               "physics.design.prescribed_displacement.left.x"),
    "supports": ((*P, "supports"), {"left": "fixed"}, "E-CONTRACT", "physics.design.supports"),
    "no y support": ((*P, "prescribed_displacement"), {"left": {"x": "0 mm"}}, "E-CONTRACT",
                     "physics.design.prescribed_displacement"),
    "volume fraction 0": ((*P, "volume_fraction"), 0, "E-DOMAIN", "physics.design.volume_fraction"),
    "volume fraction 1": ((*P, "volume_fraction"), 1, "E-DOMAIN", "physics.design.volume_fraction"),
    "volume fraction 1.2": ((*P, "volume_fraction"), 1.2, None, "physics.design.volume_fraction"),
    "no volume fraction": ((*P, "volume_fraction"), KeyError, "E-KEY-MISSING", "physics.design.volume_fraction"),
    "filter radius 0": ((*P, "filter_radius"), "0 mm", None, "physics.design.filter_radius"),
    "p below 1": ((*P, "penalization_exponent"), 0.5, None, "physics.design.penalization_exponent"),
    "move limit 0": ((*P, "move_limit"), 0, None, "physics.design.move_limit"),
    "a step within the tolerance": ((*P, "move_limit"), 0.005, "E-DOMAIN", "physics.design.move_limit"),
    "a step equal to the tolerance": ((*P, "move_limit"), 0.01, "E-DOMAIN", "physics.design.move_limit"),
    "a tolerance above the step": ((*P, "relative_tolerance"), 0.3, "E-DOMAIN", "physics.design.move_limit"),
    "1001 updates": ((*P, "iteration_limit"), 1001, "E-DOMAIN", "physics.design.iteration_limit"),
    "no load": ((*P, "traction"), KeyError, "E-KEY-MISSING", "physics.design"),
    "a load on a held component": ((*P, "traction"), {"left": ["0 MPa", "1 MPa"]}, "E-CONTRACT",
                                   "physics.design.traction.left"),
    "a traction of three entries": ((*P, "traction"), {"right": ["0 MPa", "1 MPa", "0 MPa"]}, "E-VALUE-FORM",
                                    "physics.design.traction.right"),
    "an unknown boundary": ((*P, "traction"), {"rigth": ["0 MPa", "1 MPa"]}, "E-SELECTION-UNKNOWN",
                            "physics.design.traction.rigth"),
    "a gauge pressure": ((*P, "gauge_pressure"), {"right": "1 MPa"}, "E-CONTRACT", "physics.design.gauge_pressure"),
    "a point load": ((*P, "force"), {"right": ["1 N", "0 N"]}, "E-CONTRACT", "physics.design.force"),
    "a temperature": ((*P, "prescribed_temperature"), {"left": "300 K"}, "E-CONTRACT",
                      "physics.design.prescribed_temperature"),
    "a modulus on the entry": ((*P, "youngs_modulus"), "1 GPa", "E-CONTRACT", "physics.design.youngs_modulus"),
    "no poisson ratio": (("materials", "steel", "poisson_ratio"), KeyError, "E-PROPERTY-MISSING",
                         "materials.steel.poisson_ratio"),
    "two solids": ((*C, "features"), TWO, "E-CONTRACT", "materials"),
    "no element size": (("mesh", "element_size"), KeyError, "E-KEY-MISSING", "mesh.element_size"),
    "a 3d component": ((*C, "dimension"), "3d", None, None),
    "plots": (("results",), {"plots": True}, "E-CONTRACT", "results.plots"),
    "a filter over the whole body": (("mesh", "element_size"), "2 mm", None, None),
}


@pytest.mark.parametrize("name", REFUSALS)
def test_c3_refusals_come_before_any_solve(name, monkeypatch):
    import galerkin.topology_optimization as engine_module

    def solved(*_a, **_k):
        raise AssertionError("the engine was called")
    monkeypatch.setattr(engine_module, "optimize_compliance", solved)
    path, value, code, where = REFUSALS[name]
    d = changed(cantilever(), path, value)
    d["materials"]["aluminium"] = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33}
    if name == "a filter over the whole body":
        d["physics"]["design"]["filter_radius"] = "100 mm"
        code, where = "E-DOMAIN", "physics.design.filter_radius"
    with pytest.raises((DocumentError, ValueError)) as caught:
        solve(d)
    print(name, getattr(caught.value, "code", None), getattr(caught.value, "path", None))
    if where is not None:
        assert caught.value.path == where, str(caught.value)
    if code is not None:
        assert caught.value.code == code, str(caught.value)


def test_the_filter_limit_counts_the_pairs_of_a_locally_refined_mesh(monkeypatch):
    """Found in review: the limit used a mean triangle size, so a mesh fine in one place passed it with many times the
    pairs. Here a 10 mm corner of 0.4 mm triangles in the 200 x 100 mm plate, inside one filter radius."""
    fine = {"name": "fine", "type": "rect", "x": 190, "y": 90, "w": 10, "h": 10, "material": "steel",
            "element_size": "0.4 mm"}
    d = changed(cantilever(), (*C, "features"), [fine])
    doc = Document.from_dict(d)
    doc.validate()
    mesh, _materials, _seconds = kind.common.mesh(doc)
    centre = mesh.nodes[mesh.triangles].mean(axis=1)
    pairs = sum(int(np.count_nonzero(np.linalg.norm(centre - c, axis=1) <= 0.008)) for c in centre)
    area = float(mesh.areas().sum())
    mean_size = len(mesh.triangles) ** 2 * np.pi * 0.008 ** 2 / area
    print("pairs", pairs, "from the mean size", mean_size, "triangles", len(mesh.triangles))
    assert kind.filter_pairs(mesh, 0.008) == pairs
    assert pairs > 3 * mean_size
    monkeypatch.setattr(kind, "MAXIMUM_FILTER_ENTRIES", pairs - 1)
    with pytest.raises(DocumentError) as caught:
        solve(d)
    assert (caught.value.code, caught.value.path) == ("E-DOMAIN", "physics.design.filter_radius")
    monkeypatch.setattr(kind, "MAXIMUM_FILTER_ENTRIES", pairs)
    assert solve(changed(d, (*P, "iteration_limit"), 0)).iteration_count == 0


def test_regions_of_one_material_are_one_design_domain():
    d = changed(changed(cantilever(), (*C, "features"), SPLIT), (*P, "iteration_limit"), 1)
    r = solve(d)
    assert set(r.region_materials.values()) == {"steel"} and len(r.region_materials) == 2
