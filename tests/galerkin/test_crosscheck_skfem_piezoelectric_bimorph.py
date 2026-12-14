# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.piezoelectric against stored scikit-fem values of a PZT-5H bimorph (same mesh, same discretization).

Registered after the P2 displacement of the first stored comparison (test_crosscheck_skfem_piezoelectric2d.py)
missed its fixed 1e-10 gate, as a new case whose results nobody had seen: a 10 x 1 mm cantilever of two PZT-5H
layers poled +y (upper) and -y (lower), clamped on the left, electrodes at +50 V on the top face, -50 V on the
bottom face and 0 V on the middle plane (an interior mesh line), traction free on the right. The material is
refsol.piezoelectric.PZT_5H converted by strain_charge_to_e_form, as printed in the case definition, in plane
strain in the material (1, 3) plane. The stored record is an independent scikit-fem mixed (u, phi) solve computed blind from the written
case; the mesh is checked first through its canonical SHA-256.

Metrics (rows matched at coordinates rounded to 1e-12 m), P1 and P2 separately: displacement max |difference| /
max |stored| over both components; potential likewise; electrode charges max |difference| over top, bottom and
middle divided by max(|Q_top|, |Q_bottom|); tip deflection u_y at (L, 0) relative. Threshold per metric, fixed
before any value was exchanged: max(1e-10, 10 (floor of this engine + floor of the independent solve)), each floor
the largest metric over 22 variants of the same discrete problem (20 renumberings of vertices, triangles and the
vertex order inside each triangle; the potential block scaled; Jacobi scaling). The floors below were measured
before the values.

Result as registered: all eight metrics met (largest: P2 displacement 1.15e-9 against 1.24e-8). The thresholds
are large because this case's round-off floor is large (P2 displacement floor 1.1e-9 on this side): the comparison
catches only defects above about 1e-8 relative in the P2 displacement and tip deflection.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
from reference_loader import load_reference
from galerkin.mesh import Mesh
from galerkin.piezoelectric import solve_piezoelectric

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
L, H, NX, NY = 0.01, 0.001, 40, 8
VOLTS = {"top": 50.0, "bottom": -50.0, "middle": 0.0}
# Round-off floors measured before the comparison (engine side; independent side)
FLOORS = {
    1: {"displacement": (1.9359734760394983e-10, 5.445443026908171e-11),
        "electric_potential": (2.0883135221083648e-11, 5.938503022662189e-12),
        "charge_per_depth": (2.864906088707008e-11, 8.265533991770284e-12),
        "tip_deflection": (1.9450941088682547e-10, 5.4711461695132254e-11)},
    2: {"displacement": (1.0967501540220057e-09, 1.4467778868878588e-10),
        "electric_potential": (1.501479118815041e-10, 1.886292011477053e-11),
        "charge_per_depth": (1.8131706025014274e-10, 2.676859177983251e-11),
        "tip_deflection": (1.1004396367114763e-09, 1.4515991197206062e-10)}}


def threshold(order, name):
    return max(1e-10, 10 * sum(FLOORS[order][name]))


def bimorph_mesh():
    def k(i, j):
        return j * (NX + 1) + i

    nodes = np.array([[i * L / NX, -H / 2 + j * H / NY] for j in range(NY + 1) for i in range(NX + 1)])
    tri = np.array([t for j in range(NY) for i in range(NX)
                    for t in ([k(i, j), k(i + 1, j), k(i + 1, j + 1)], [k(i, j), k(i + 1, j + 1), k(i, j + 1)])])
    left = np.array([k(0, j) for j in range(NY + 1)])
    rows = {"top": [k(i, NY) for i in range(NX + 1)], "bottom": [k(i, 0) for i in range(NX + 1)],
            "middle": [k(i, NY // 2) for i in range(NX + 1)]}
    edges = {"left": np.array([[k(0, j), k(0, j + 1)] for j in range(NY)])}
    regions = (nodes[tri][:, :, 1].mean(axis=1) < 0).astype(int)                    # 0 upper, 1 lower
    mesh = Mesh(nodes, tri, {"left": left}, edges, regions, ["upper", "lower"])
    return mesh, {t: np.array(v, dtype=int) for t, v in rows.items()}


def canonical_sha256(mesh):
    keyed = np.array([sorted(map(tuple, t)) for t in mesh.nodes[mesh.triangles]], dtype=float).reshape(-1, 6)
    keyed = keyed[np.lexsort(keyed.T[::-1])]
    return hashlib.sha256(np.ascontiguousarray(keyed, "<f8").tobytes()).hexdigest()


def material(inputs):
    """The full Voigt c^E (Pa), e (C/m^2) and eps^S / eps0 of the upper layer, as printed in the case definition
    (refsol.piezoelectric.PZT_5H through strain_charge_to_e_form, each symmetrized); checked against the record's
    plane-strain reduction in the material (1, 3) plane (strain S1, S3, S5; field E1, E3)."""
    c = np.zeros((6, 6))
    c[0, 0] = c[1, 1] = 127204694594.02873
    c[0, 1] = c[1, 0] = 80212213391.02121
    c[0, 2] = c[2, 0] = 84670187076.0228
    c[1, 2] = c[2, 1] = 84670187076.02281
    c[2, 2] = 117436046453.37128
    c[3, 3] = c[4, 4] = 22988505747.12644
    c[5, 5] = 23474178403.755867
    e = np.zeros((3, 6))
    e[2, 0], e[2, 1], e[2, 2] = -6.622811851822157, -6.622811851822148, 23.240313029188673
    e[0, 4] = e[1, 3] = 17.03448275862069
    eps_r = np.diag([1704.3975639034215, 1704.3975639034215, 1433.6077258109153])
    m = inputs["material"]
    assert np.array_equal(c[np.ix_([0, 2, 4], [0, 2, 4])], np.array(m["c2_pa"]))
    assert np.array_equal(e[np.ix_([0, 2], [0, 2, 4])], np.array(m["e2_c_per_m2_upper"]))
    assert np.array_equal(eps_r[np.ix_([0, 2], [0, 2])], np.array(m["eps2_relative"]))
    return c, e, eps_r


def _rows(points, values):
    keys = np.round(points, 12)
    rows = np.concatenate([keys, values.reshape(len(points), -1)], axis=1)
    return rows[np.lexsort((rows[:, 1], rows[:, 0]))]


@pytest.mark.parametrize("order", [1, 2])
def test_stored_skfem_piezoelectric_bimorph(order, record_property):
    ref = load_reference(HERE / "piezoelectric2d_bimorph.json")
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_piezoelectric_bimorph.py"]
    mesh, rows = bimorph_mesh()
    assert canonical_sha256(mesh) == inputs["mesh"]["canonical_sha256"]
    c, e, eps_r = material(inputs)
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        result = solve_piezoelectric(
            mesh, elasticity_tensor=c, piezoelectric_stress_coefficient={"upper": e, "lower": -e},
            relative_permittivity=eps_r, electrodes={t: (rows[t], VOLTS[t]) for t in ("top", "bottom", "middle")},
            prescribed_displacement={"left": (0.0, 0.0)}, element_order=order)
    nodes = result.mesh.nodes
    points = nodes if order == 1 else np.concatenate([nodes, nodes[result.edges].mean(axis=1)])
    ours_u, ours_p = _rows(points, result.displacement), _rows(points, result.electric_potential)
    stored_u = np.asarray(ref.arrays[f"displacement_p{order}"])
    stored_p = np.asarray(ref.arrays[f"electric_potential_p{order}"])
    stored_q = np.asarray(ref.arrays[f"electrode_charge_p{order}"])
    stored_tip = float(ref.arrays[f"tip_deflection_p{order}"][0])
    assert np.array_equal(ours_u[:, :2], stored_u[:, :2]) and np.array_equal(ours_p[:, :2], stored_p[:, :2])
    ours_q = np.array([result.charge_per_depth[t] for t in ("top", "bottom", "middle")])
    charge = float(np.max(np.abs(ours_q - stored_q)) / max(abs(stored_q[0]), abs(stored_q[1])))
    tip = ours_u[(ours_u[:, 0] == np.round(L, 12)) & (ours_u[:, 1] == 0.0)]
    assert len(tip) == 1
    tip_difference = abs(float(tip[0, 3]) - stored_tip) / abs(stored_tip)
    observables = [
        crosscheck.observable("displacement", "m", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_u[:, 2:], stored_u[:, 2:]),
                              threshold(order, "displacement")),
        crosscheck.observable("electric_potential", "V", "max |difference| / max |stored|",
                              crosscheck.relative_difference(ours_p[:, 2], stored_p[:, 2]),
                              threshold(order, "electric_potential")),
        crosscheck.observable("charge_per_depth", "C/m", "max |difference| / max(|Q_top|, |Q_bottom|)",
                              charge, threshold(order, "charge_per_depth")),
        crosscheck.observable("tip_deflection", "m", "|difference| / |stored| at (L, 0)",
                              tip_difference, threshold(order, "tip_deflection"))]
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.piezoelectric.solve_piezoelectric",
        discretization=f"P{order} displacement and potential, the same 40 x 8 mesh", tool="scikit-fem",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_piezoelectric_solver.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property(f"stored_piezoelectric_bimorph_p{order}", {o["name"]: o["value"] for o in observables})
    for observable in observables:
        assert observable["passed"], observable
