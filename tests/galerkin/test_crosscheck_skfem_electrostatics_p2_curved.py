# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Curved (isoparametric) P2 electrostatics against stored scikit-fem values of the same discretization.

Registered before the results (openphysics-lab 746387e, amendment 1, and the supplement fixing the
comparison in C/eps0 because SciPy releases ship CODATA values of eps0 about 7e-10 apart). The records
(``electrostatics_p2_curved_c1_coax.json``, ``..._c2_sphere.json``) are scikit-fem MeshTri2 isoparametric P2
solves on the registered polar meshes, with the registered midpoint rule and the 6 x 6 Gauss-Duffy rule.
For every level n = 2, 4, 8, 16, curved and straight-sided:
- the mesh is the same: H-can (order-free) of galerkin's geometric element nodes equals the stored hash, and
  the stored H-ord equals H-ord of the registered vertex order (asserted first);
- X-1: |C_g/eps0 - C_s/eps0| / (C_s/eps0) <= 1e-10, C by the energy route u^T K u / V^2;
- X-2: the largest vertex-potential difference <= 1e-10 V.

Recorded misses (asserted as registered in ``test_crosscheck_skfem_electrostatics_p2_curved_misses.py``, kept
out of the gate batch): galerkin.Mesh turns every triangle counter-clockwise, and the registered polar
rule lists them clockwise, so the engine's element order is (0, 2, 1) of the registered one and its H-ord
differs from the stored one at every level (the registration described the builder's order, not the
engine's). The 6 x 6 Duffy rule collapses at local vertex 1, so on curved triangles the two orders integrate
the rational integrand with different points: on the coarsest curved spherical capacitor (C-2, n = 2) X-1 is
1.38e-10 and X-2 2.3e-9 V. Every other level, and every straight-sided level, is within the thresholds.

R2 (registered before its values, openphysics-lab 345cfa4): independent records of the same cases with each
triangle in the engine's counter-clockwise order, the registered rule permuted by (0, 2, 1, 5, 4, 3)
(``..._c1_coax_r2.json``, ``..._c2_sphere_r2.json``). Gates: H-ord of the engine's order equal at all 16 levels
(checked before any value), X-1 and X-2 <= 1e-10 at every level, curved and straight; the largest values are
reported (predicted <= 1e-12, report only). The R1 misses above stay recorded.
The inner-conductor charge over eps0 is reported. The planar case C-1 is the coax 1..3 (``annulus_mesh(1, 3, n,
4n)``), C-2 the axisymmetric spherical capacitor 1..3 (the half annulus of
``test_electrostatics_p2_curved_patch.sphere_capacitor``).
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import epsilon_0

import crosscheck
from reference_loader import load_reference
from galerkin import annulus_mesh, solve_electrostatics
from galerkin import _electrostatics_p2 as p2
from test_electrostatics_p2_curved_patch import sphere_capacitor

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
#: each record loaded by a literal file name (the record audit looks for it)
RECORDS = {
    "c1": lambda: load_reference(HERE / "electrostatics_p2_curved_c1_coax.json"),
    "c2": lambda: load_reference(HERE / "electrostatics_p2_curved_c2_sphere.json"),
}
RECORDS_R2 = {
    "c1": lambda: load_reference(HERE / "electrostatics_p2_curved_c1_coax_r2.json"),
    "c2": lambda: load_reference(HERE / "electrostatics_p2_curved_c2_sphere_r2.json"),
}
CIRCLES = {"inner": ((0.0, 0.0), 1.0), "outer": ((0.0, 0.0), 3.0)}
LEVELS = (2, 4, 8, 16)
#: the registered (case, map, n) whose X-1 and X-2 miss: kept as recorded misses, asserted in the misses file
MISSES = {("c2", "curved", 2)}
#: galerkin's element order (counter-clockwise) back to the registered polar rule's: vertices 0, 2, 1 and the
#: midpoints of the edges (0,2), (2,1), (1,0), that is local columns 0, 2, 1, 5, 4, 3
REGISTERED_ORDER = [0, 2, 1, 5, 4, 3]


def mesh_of(case, n):
    return annulus_mesh(1.0, 3.0, n, 4*n) if case == "c1" else sphere_capacitor(n)


def geometry(mesh, curved):
    """(T, 6, 2) geometric element nodes: vertices, then the midpoints of the local edges (0,1), (1,2), (2,0)."""
    space = p2.space(mesh)
    moved = p2.curved_midpoints(mesh, space, CIRCLES) if curved else {}
    return p2.element_nodes(mesh, space, moved)


def h_ord(X):
    rows = (",".join("%.12e" % v for v in tri.reshape(-1)) for tri in X)
    return hashlib.sha256("\n".join(rows).encode()).hexdigest()


def h_can(X):
    opposite = {0: 4, 1: 5, 2: 3}             # vertex k with the midpoint of the opposite edge: (1,2), (2,0), (0,1)
    rows = []
    for tri in X:
        pairs = sorted(",".join("%.12e" % v for v in (*tri[k], *tri[opposite[k]])) for k in range(3))
        rows.append(";".join(pairs))
    return hashlib.sha256("\n".join(sorted(rows)).encode()).hexdigest()


def solve(case, mesh, curved):
    result = solve_electrostatics(
        mesh, relative_permittivity=1.0, conductors={"inner": (mesh.boundary["inner"], 1.0)},
        ground=mesh.boundary["outer"], element_order=2, curved_edges=CIRCLES if curved else None,
        coordinate_system="axisymmetric" if case == "c2" else "cartesian")
    energy = result.stored_energy if case == "c2" else result.stored_energy_per_depth
    charge = result.charge["inner"] if case == "c2" else result.charge_per_depth["inner"]
    return 2*energy/epsilon_0, charge/epsilon_0, np.asarray(result.electric_potential)


@pytest.mark.parametrize("case", sorted(RECORDS))
def test_stored_skfem_curved_p2(case, record_property):
    ref = RECORDS[case]()
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_electrostatics_p2_curved.py"]
    assert list(inputs["levels_n"]) == list(LEVELS)
    measured = {}
    stopwatch = crosscheck.Stopwatch()
    for kind in ("curved", "straight"):
        stored_c = np.asarray(ref.arrays[f"capacitance_over_eps0_{kind}"])
        stored_q = np.asarray(ref.arrays[f"inner_charge_over_eps0_{kind}"])
        assert stored_c.shape == stored_q.shape == (len(LEVELS),)
        for k, n in enumerate(LEVELS):
            mesh = mesh_of(case, n)
            X = geometry(mesh, kind == "curved")
            hashes = inputs["mesh_hashes"][kind][f"n{n:02d}"]
            assert h_can(X) == hashes["H_can"], (kind, n)
            assert h_ord(X[:, REGISTERED_ORDER]) == hashes["H_ord"], (kind, n)
            with stopwatch("openphysics"):
                c, q, potential = solve(case, mesh, kind == "curved")
            stored_v = np.asarray(ref.arrays[f"vertex_potential_{kind}_n{n:02d}"])
            assert stored_v.shape == potential.shape
            x1 = abs(c - stored_c[k])/stored_c[k]
            x2 = float(np.max(np.abs(potential - stored_v)))
            charge = abs(q - stored_q[k])/abs(stored_q[k])
            measured[f"{kind}_n{n:02d}"] = dict(capacitance=x1, potential=x2, charge=charge)
            if (case, kind, n) in MISSES:
                continue
            assert x1 <= 1e-10, (kind, n, x1)
            assert x2 <= 1e-10, (kind, n, x2)
    record_property(f"curved_p2_{case}", json.dumps(measured, sort_keys=True))
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.solve_electrostatics(element_order=2, "
        "curved_edges)", discretization=dict(kind="isoparametric P2 on the registered polar meshes", levels=list(LEVELS)),
        tool="scikit-fem", tool_discretization=record["references"][0]["discretization"],
        matched=record["matched"], not_matched=record["not_matched"],
        observables=[crosscheck.observable("capacitance over eps0", "1" if case == "c1" else "m",
                                           "largest relative difference over levels and maps",
                                           max(v["capacitance"] for v in measured.values())),
                     crosscheck.observable("vertex potential", "V", "largest difference over levels and maps",
                                           max(v["potential"] for v in measured.values()))],
        analytical_acceptance="tests/galerkin/test_electrostatics_p2_curved.py and "
                              "test_electrostatics_p2_curved_patch.py",
        stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)


@pytest.mark.parametrize("case", sorted(RECORDS_R2))
def test_stored_skfem_curved_p2_r2(case, record_property):
    ref = RECORDS_R2[case]()
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_electrostatics_p2_curved.py"]
    assert list(inputs["levels_n"]) == list(LEVELS)
    meshes = {}
    for kind in ("curved", "straight"):          # every hash before any value
        for n in LEVELS:
            mesh = mesh_of(case, n)
            X = geometry(mesh, kind == "curved")
            hashes = inputs["mesh_hashes"][kind][f"n{n:02d}"]
            assert (h_ord(X), h_can(X)) == (hashes["H_ord"], hashes["H_can"]), (kind, n)
            meshes[kind, n] = mesh
    measured = {}
    for kind in ("curved", "straight"):
        stored_c = np.asarray(ref.arrays[f"capacitance_over_eps0_{kind}"])
        for k, n in enumerate(LEVELS):
            c, _, potential = solve(case, meshes[kind, n], kind == "curved")
            stored_v = np.asarray(ref.arrays[f"vertex_potential_{kind}_n{n:02d}"])
            measured[f"{kind}_n{n:02d}"] = (abs(c - stored_c[k])/stored_c[k], float(np.max(np.abs(potential - stored_v))))
    record_property(f"curved_p2_r2_{case}", json.dumps(measured, sort_keys=True))
    record_property(f"curved_p2_r2_{case}_max", [float(max(v[0] for v in measured.values())),
                                                 float(max(v[1] for v in measured.values()))])
    for key, (x1, x2) in measured.items():
        assert x1 <= 1e-10 and x2 <= 1e-10, (key, x1, x2)
