# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.magnetostatics against stored scikit-fem inductances for C1-C3 (report only).

The records are independent scikit-fem solves on their own structured meshes, extrapolated from
P1 and P2 sequences (a different discretization), so the comparison is reported, never gated:
pre-registered criterion 5 was judged in the lab from both tools' converged sequences
(openphysics-lab notes/magnetostatics-2026-12-07/criterion5-judgement.md). Here galerkin solves
each case once on a coarse structured mesh built from the record's own inputs, with every
material and conductor edge on mesh lines; the relative difference to the stored extrapolated
value is emitted. The record structure (keys, shapes, units, the symmetry of the stored matrix,
the agreement of its energy and flux-linkage routes) is asserted.
"""
import json
from pathlib import Path

import numpy as np
import pytest

import crosscheck
from reference_loader import load_reference
from galerkin.magnetostatics import inductance_matrix
from test_magnetostatics_solver import grid

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
#: the five records, each loaded by a literal file name (the record audit looks for it)
RECORDS = {
    "c1": lambda: load_reference(HERE / "magnetostatics_c1.json"),
    "c2_air": lambda: load_reference(HERE / "magnetostatics_c2_air.json"),
    "c2_plate": lambda: load_reference(HERE / "magnetostatics_c2_plate.json"),
    "c3_air": lambda: load_reference(HERE / "magnetostatics_c3_air.json"),
    "c3_disk": lambda: load_reference(HERE / "magnetostatics_c3_disk.json"),
}


def _coordinates(low, high, breaks, fine, coarse, growth=1.3):
    """Mesh lines from low to high through every breakpoint: cells of `fine` between two breakpoints
    inside the box, growing geometrically (capped at `coarse`) towards the box walls."""
    points = sorted({low, high, *breaks})
    inner = set(points[1:-1])
    out = [points[0]]
    for a, b in zip(points[:-1], points[1:]):
        if a in inner and b in inner:
            n = max(1, int(np.ceil((b - a)/fine - 1e-9)))
            out.extend(np.linspace(a, b, n + 1)[1:])
            continue
        steps, h = [0.0], fine
        while steps[-1] < b - a - 1e-15:
            steps.append(steps[-1] + h)
            h = min(h*growth, coarse)
        steps = np.array(steps)*(b - a)/steps[-1]
        out.extend(np.sort(b - steps[::-1])[1:] if b in inner else (a + steps)[1:])
    return np.array(out)


def _case_mesh(inputs, fine):
    box = inputs["domain_m"]
    rects = [c for c in inputs["conductors_m"]] + [r for r, _ in inputs["magnetic_regions_m_mu_r"]]
    xs = _coordinates(box["x0"], box["x1"], [v for r in rects for v in (r["x0"], r["x1"])], fine, 10*fine)
    ys = _coordinates(box["y0"], box["y1"], [v for r in rects for v in (r["y0"], r["y1"])], fine, 10*fine)

    def inside(r, x, y):
        return (x > r["x0"]) & (x < r["x1"]) & (y > r["y0"]) & (y < r["y1"])

    def region(x, y):
        out = np.zeros_like(x, dtype=int)
        for k, r in enumerate(rects):
            out[inside(r, x, y)] = k + 1
        return out
    names = (["air"] + [f"conductor{k}" for k in range(len(inputs["conductors_m"]))]
             + [f"magnetic{k}" for k in range(len(inputs["magnetic_regions_m_mu_r"]))])
    return grid(xs, ys, region, names)


@pytest.mark.parametrize("name", sorted(RECORDS))
def test_stored_skfem_inductance_report(name, record_property):
    ref = RECORDS[name]()
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "different-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_magnetostatics.py"]
    values = {v["name"]: v for v in record["values"]}
    count = len(inputs["conductors_m"])
    stored = np.asarray(ref.arrays["L_reference"])
    assert stored.shape == (count, count)
    assert np.max(np.abs(stored - stored.T)) <= 1e-12*np.max(np.abs(stored))
    unit = values["L_reference"]["unit"]
    axisymmetric = inputs["coordinates"].startswith("axisymmetric")
    assert unit == ("H" if axisymmetric else "H/m")
    for order in ("P1", "P2"):
        flux, energy = np.asarray(ref.arrays[f"L_{order}"]), np.asarray(ref.arrays[f"L_energy_{order}"])
        assert flux.shape == energy.shape and flux.shape[1:] == (count, count)
        assert np.max(np.abs(flux - energy)) <= 1e-10*np.max(np.abs(flux))

    mesh = _case_mesh(inputs, fine=(0.1e-3 if axisymmetric else 0.05e-3))
    mu_r = {"air": inputs["mu_r_elsewhere"], **{f"conductor{k}": 1.0 for k in range(count)},
            **{f"magnetic{k}": float(m) for k, (_, m) in enumerate(inputs["magnetic_regions_m_mu_r"])}}
    walls = [w for w in inputs["dirichlet_A_zero"] if w in ("left", "right", "bottom", "top")]
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        L = inductance_matrix(mesh, relative_permeability=mu_r,
                              conductors={f"conductor{k}": f"conductor{k}" for k in range(count)},
                              prescribed_magnetic_vector_potential={w: 0.0 for w in walls},
                              coordinate_system="axisymmetric" if axisymmetric else "cartesian")
    difference = np.abs(L - stored)/np.abs(np.diag(stored))[:, None]       # off-diagonals against their row's self term
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.magnetostatics.inductance_matrix",
        discretization=dict(kind="P1 on one coarse structured mesh (no extrapolation)",
                            triangles=int(len(mesh.triangles)), fine_cell_m=0.1e-3 if axisymmetric else 0.05e-3),
        tool="scikit-fem", tool_discretization=record["references"][0]["discretization"],
        matched=record["matched"], not_matched=record["not_matched"],
        observables=[crosscheck.observable("inductance matrix", unit,
                                           "largest |galerkin - stored extrapolation| / |self term of the row|",
                                           float(np.max(difference)))],
        analytical_acceptance="tests/galerkin/test_magnetostatics_solver.py and test_magnetostatics_refsol.py; "
                              "criterion 5 judged in the lab",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"stored_magnetostatics_{name}", json.dumps(
        dict(galerkin=L.tolist(), stored=stored.tolist(), relative_difference=difference.tolist(),
             content_sha256=record["content_sha256"]), sort_keys=True))
