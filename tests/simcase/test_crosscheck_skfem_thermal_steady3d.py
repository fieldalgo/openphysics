# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""An independent scikit-fem reference for ``thermal.steady3d`` on the two Studio 3D heat cards.

Card 1, "Via in a layer stack" (``model3d-layer-stack-3d.json``, meshloom route), in its default
state: 300 K on z0 only, the preset 1e12 W/m^3 in ``Si (top)``, every other face insulated. Si
(130 W/(m K)) 0-500 um, SiO2 (1.4) 500-510 um with a Cu (400) box [90, 110]^2 um through it, Si (top)
(130) 510-610 um, footprint 200 um x 200 um. It has no analytical solution. Card 2, "Copper via
through a slab" (``model3d-via-slab-3d.json``, builder route), has an exact one (T = 300 K + z), gated
with convergence in ``test_thermal_steady3d_builders.py`` (P2) and W18; here it gets X1 only.

Pre-registered (coordinator decision 2026-11-29, before any measurement):

- X1, same discretization: scikit-fem ``ElementTetP1`` assembles its own stiffness and load on our
  mesh (card 1 at h = 40 um, card 2 at h = 0.1 m), with each tetrahedron's k and Q taken from the
  document by an independent classification (card 1: the tetrahedron's centroid against the card's
  boxes and layers; card 2: the mesh region's feature in the document), Dirichlet on the nodes at
  z = 0 (and z = 1 m). Relative difference of nodal T and of the reaction heat rate of every
  ``prescribed_temperature`` name <= 1e-9.
- X2, card 1, different discretization: scikit-fem ``ElementTetP2`` on its own conforming
  tensor-product ``MeshTet`` of the quarter x, y in [100, 200] um (the card is mirror symmetric in x
  and y about the via axis; the symmetry planes are insulated). Grid lines (um from the via axis
  in x and y; z in um): ``LINES_XY`` and ``LINES_Z`` below (level L1); L2 halves every interval
  (nested). Ours: the card through ``simcase.run`` at h = 40, 20, 10 um. Quantities, as rises
  dT = T - 300 K: q1 Tmax; q2 the mean rise of the top Si layer (the thermal compliance over the
  source, exact P1 / P2 quadrature); q3 the probe at the via top centre (100, 100, 510) um; q4 the
  probe at the oxide/top interface corner (0, 0, 510) um (= (200, 200, 510) by symmetry).
  G0: |q(L2) - q(L1)| / q(L2) <= 2e-3 for q1-q4 (the reference's own convergence; failure means the
  reference is unresolved and stops the comparison).
  G1: e(h) = |q_ours(h) - q_ref(L2)| / q_ref(L2), e(10 um) <= 1e-2 for q1-q4.
  G2: for each of q1-q4, e(10 um) <= 0.5 e(40 um) or e(10 um) <= 2e-3. G2 is our convergence
  evidence (the gap shrinks with h); tool agreement alone is not.
  G3: the outward heat rate through z0 equals the source total, 4 W, within 1e-9 relative, on all
  three meshes.
  G4: q2 lies between the 1D bounds, which are rigorous for the exact solution (minimum potential
  energy with T = T(z): Voigt, the area-mean oxide-layer k; minimum complementary energy with a
  laterally uniform vertical flux: Reuss, the harmonic mean), on all three of our meshes and on L2.
  The bounds are the closed forms of ``mean_top_rise_1d``.

Result (Linux, 2026-11-29): X1, G0, G3 and G4 pass and stay gated. G1 and G2 FAILED as registered:
e(10 um) is 3.9e-2, 4.0e-2, 1.7e-2 and 3.9e-2 for q1-q4, and e(10)/e(40) is 0.73 for q3. The root
cause is the P1 resolution of the 10 um oxide (one tetrahedron layer through it at 40 and 20 um,
two at 10 um), not the solver: X1 agrees to 1e-14 on the same mesh. By the coordinator's decision
(2026-11-29) G1 and G2 are not re-registered on this sequence; the test reports the gaps and their
ratios, without a threshold. X2' (below) is the separate, oxide-refined check.

- X2', pre-registered after that result and before measuring (coordinator 2026-11-29): the card with
  ``mesh.controls`` ``element_size`` on ``SiO2`` and ``via`` at 3.4, 2.4 and 1.7 um, same reference,
  e(1.7) <= 1e-2 and e(1.7) <= 0.5 e(3.4). It FAILED for q1, q2 and q4 (e(1.7) 1.19e-2, 1.29e-2,
  1.23e-2; ratios 0.62-0.65) and was removed by the coordinator's decision of the same day; its
  table is in docs/packages/simcase/thermal_steady3d.md. The remaining gap is in the Si next to
  the via, which the controls left at 40 um.

- X3, the distance grading (decided 2026-11-29; the shipped card is not changed, the
  test adds one control): card 1 with ``mesh.controls`` ``{"select": {"feature": "via"}, "near": n,
  "far": "40 um", "refinement_distance": "200 um"}`` at n = 2, 1.5 and 1 um, same L2 reference.
  D1: e(1.5 um) <= 1e-2 for q1-q4. D2: e strictly decreasing over n = 2, 1.5, 1 um for each of q1-q4,
  and e(1 um) <= 0.6 e(2 um). D3: G3 and G4 on the three meshes, and X1 on the n = 2 um mesh.
  D1's 1e-2 and D2's 0.6 were chosen AFTER a prototype measurement of the same three settings (max e
  8.5e-3, 7.1e-3 and 4.3e-3; ratios 0.49-0.55): they are regression guards on the implementation, not
  blind thresholds. The convergence evidence is D2's strict decrease.
  Guard: each of the three meshes has at least 3 x the tetrahedra of the ungraded card (a multiple
  chosen knowing the counts), and M1 keeps the mutation in the suite: with the gradings lost at the
  hand-off X3 fails on that guard (without it, such a run would fail only D1 and D2).
- R0, the reference one level finer (L3, every interval of L2 halved; 1,085,177 P2 dofs):
  |L3 - L2| / L3 <= 1e-3 for q1-q4. It needs several GiB and minutes, so it is a study, not a test:
  ``studies/thermal_steady3d_card1_reference_l3.py`` (6.5e-4, 6.7e-4, 5.3e-4, 6.5e-4; its docstring
  names the run). L2 is below L3, so gaps measured against L2 (all of the above) are smaller than
  against L3 by that amount.
"""
import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse import diags
from scipy.sparse.linalg import cg

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

import simcase  # noqa: E402
from simcase import Document, run  # noqa: E402

STATIC = Path(simcase.__file__).parent / "studio" / "static"
CARD1 = STATIC / "model3d-layer-stack-3d.json"
CARD2 = STATIC / "model3d-via-slab-3d.json"
UM = 1e-6
T0 = 300.0
FULL = os.environ.get("OPENPHYSICS_GEOMETRY3D_FULL") == "1"

# Card 1 in SI (checked against the card's JSON in ``test_card1_is_the_registered_case``).
K_SI, K_OX, K_CU = 130.0, 1.4, 400.0
Q_TOP = 1e12
WIDTH, VIA = 200 * UM, 20 * UM
Z_OX, Z_TOP, Z_END = 500 * UM, 510 * UM, 610 * UM
SOURCE_TOTAL = Q_TOP * WIDTH * WIDTH * (Z_END - Z_TOP)          # 4 W

# The reference grid of X2 at level L1 (um): x, y measured from the via axis; z absolute.
LINES_XY = (0, 4, 8, 10, 12, 16, 22, 30, 42, 60, 80, 100)
LINES_Z = (0, 125, 250, 350, 420, 460, 485, 497, 500, 502.5, 505, 507.5, 510,
           513, 520, 535, 560, 610)
SIZES_UM = (40, 20, 10)
PROBES_UM = {"q3_via_top_centre": (100, 100, 510), "q4_interface_corner": (0, 0, 510)}
NAMES = ("q1_tmax", "q2_mean_top", "q3_via_top_centre", "q4_interface_corner")


def mean_top_rise_1d(k_oxide):
    """Mean rise of the top layer of the laterally uniform 1D stack with oxide conductivity k_oxide:
    the flux F = Q t_top crosses the substrate and oxide, and the top layer adds Q t_top^2 / (3 k)."""
    t_top = Z_END - Z_TOP
    flux = Q_TOP * t_top
    return flux * (Z_OX / K_SI + (Z_TOP - Z_OX) / k_oxide) + Q_TOP * t_top**2 / (3 * K_SI)


FRACTION = VIA**2 / WIDTH**2
VOIGT = mean_top_rise_1d(FRACTION * K_CU + (1 - FRACTION) * K_OX)
REUSS = mean_top_rise_1d(1 / (FRACTION / K_CU + (1 - FRACTION) / K_OX))


def card(path, size=None):
    doc = json.loads(path.read_text(encoding="utf-8"))
    if size is not None:
        doc = copy.deepcopy(doc)
        doc["mesh"]["element_size"] = size
    return doc


def card1_coefficients(centroids):
    """k and Q per cell from its centroid (m), from the card's boxes and layers alone."""
    x, y, z = centroids
    k = np.where(z < Z_OX, K_SI, np.where(z < Z_TOP, K_OX, K_SI))
    in_via = (np.abs(x - WIDTH / 2) < VIA / 2) & (np.abs(y - WIDTH / 2) < VIA / 2) & (z > Z_OX) & (z < Z_TOP)
    k = np.where(in_via, K_CU, k)
    return k, np.where(z > Z_TOP, Q_TOP, 0.0)


def skfem_p1_on(sk, nodes, tets, k, q, fixed):
    """scikit-fem's own P1 assembly on the given mesh; ``fixed``: {node: T}. Returns T and K T - f."""
    from skfem.models.poisson import laplace, unit_load
    mesh = sk.MeshTet(np.ascontiguousarray(nodes.T), np.ascontiguousarray(tets.T), sort_t=False)
    basis = sk.Basis(mesh, sk.ElementTetP1())
    stiffness = sum(value * laplace.assemble(basis.with_elements(np.flatnonzero(k == value)))
                    for value in np.unique(k))
    load = sum(value * unit_load.assemble(basis.with_elements(np.flatnonzero(q == value)))
               for value in np.unique(q) if value != 0) if np.any(q) else np.zeros(len(nodes))
    dofs = np.array(sorted(fixed))
    x = np.zeros(len(nodes))
    x[dofs] = [fixed[d] for d in dofs]
    x = sk.solve(*sk.condense(stiffness, load, x=x, D=dofs))
    return x, stiffness @ x - load


def _x1(case, doc, coefficients, faces):
    sk = require_tool("scikit-fem")
    clock = Stopwatch()
    with clock("openphysics"):
        ours = run(Document.from_dict(doc), verbose=False)
    nodes, tets = np.asarray(ours.mesh.nodes), np.asarray(ours.mesh.tets)
    k, q = coefficients(ours.mesh)
    fixed = {}
    for value, where in faces:
        fixed.update(dict.fromkeys(np.flatnonzero(where(nodes)).tolist(), value))
    with clock("reference"):
        temperature, reaction = skfem_p1_on(sk, nodes, tets, k, q, fixed)
    rates = ours.heat_rates_by_boundary()
    assert set(rates) == {name for name, _ in faces_names(doc)}
    observables = [observable("nodal temperature", "K", "max abs diff / max abs",
                              relative_difference(ours.temperature, temperature), 1e-9)]
    for (name, value), (_v, where) in zip(faces_names(doc), faces):
        mine = reaction[np.flatnonzero(where(nodes))].sum()
        observables.append(observable(f"reaction heat rate on {name}", "W", "relative difference",
                                      abs(rates[name] - mine) / abs(mine), 1e-9))
    emit(make_record(
        case=case, physics="steady heat conduction, thermal.steady3d (Studio 3D card)",
        api="simcase.run (thermal.steady3d)", discretization=f"P1 tetrahedra, {ours.route} route",
        tool="scikit-fem", tool_discretization="ElementTetP1 on the same mesh",
        matched=["mesh (nodes, tetrahedra)", "element (P1)", "per-tetrahedron k and Q",
                 "Dirichlet nodes and values"],
        not_matched=["k and Q classified independently of simcase's region mapping",
                     "Dirichlet nodes found by coordinate, not by simcase's tag resolution",
                     "linear solver"],
        observables=observables,
        analytical_acceptance="tests/simcase/test_thermal_steady3d_builders.py (card 2, P2); card 1 has none",
        stopwatch=clock))


def faces_names(doc):
    return list(doc["physics"]["heat"]["prescribed_temperature"].items())


def test_card1_is_the_registered_case():
    doc = card(CARD1)
    assert doc["physics"]["heat"] == {"type": "thermal.steady3d", "prescribed_temperature": {"z0": "300 K"},
                                      "heat_source_density": {"Si (top)": "1e12 W/m^3"}}
    assert {m: v["thermal_conductivity"] for m, v in doc["materials"].items()} == {
        "Si": "130 W/(m K)", "Si (top)": "130 W/(m K)", "SiO2": "1.4 W/(m K)", "Cu": "400 W/(m K)"}
    comp = doc["geometry"]["components"]["stack3d"]
    assert comp["length_unit"] == "um" and comp["background"] == {"material": None}
    assert {k: comp["domain"][k] for k in ("xmin", "xmax", "ymin", "ymax", "zmin")} == {
        "xmin": 0, "xmax": 200, "ymin": 0, "ymax": 200, "zmin": 0}
    assert doc["geometry"]["parameters"] == {"t_ox": {"value": "10 um"}, "via_w": {"value": "20 um"}}
    stack, via = comp["features"]
    assert [(layer["thickness"], layer["material"]) for layer in stack["layers"]] == [
        (500, "Si"), ("t_ox", "SiO2"), (100, "Si (top)")]
    assert (via["type"], via["material"], via["zmin"], via["zmax"]) == ("box", "Cu", 500, "500 + t_ox")
    assert abs(SOURCE_TOTAL - 4.0) < 1e-12


def card1_mesh_coefficients(mesh):
    return card1_coefficients(np.asarray(mesh.nodes)[np.asarray(mesh.tets)].mean(axis=1).T)


CARD1_FACES = [(T0, lambda p: p[:, 2] == 0.0)]


def test_x1_card1_same_mesh_against_skfem():
    _x1("thermal-steady3d-card1-layer-stack-40um", card(CARD1, "40 um"), card1_mesh_coefficients,
        CARD1_FACES)


def test_x1_card2_same_mesh_against_skfem():
    doc = card(CARD2)
    comp = doc["geometry"]["components"]["c"]
    features = {f["name"]: f["material"] for f in comp["features"]}
    conductivity = {m: float(v["thermal_conductivity"].split()[0]) for m, v in doc["materials"].items()}

    def coefficients(mesh):
        material = [features.get(name, comp["background"]["material"]) for name in mesh.region_names]
        k = np.array([conductivity[m] for m in material])[np.asarray(mesh.regions)]
        return k, np.zeros(len(k))
    assert doc["mesh"]["element_size"] == "0.1 m"
    _x1("thermal-steady3d-card2-via-slab-0.1m", doc, coefficients,
        [(300.0, lambda p: p[:, 2] == 0.0), (301.0, lambda p: p[:, 2] == 1.0)])


# ----------------------------------------------------------------------------- X2


def _refined(lines):
    lines = np.asarray(lines, dtype=float)
    return np.sort(np.concatenate([lines, (lines[1:] + lines[:-1]) / 2]))


def skfem_reference(sk, level):
    """q1-q4 of card 1 from scikit-fem P2 on the quarter tensor grid at level 1 or 2."""
    from skfem.models.poisson import laplace, unit_load
    xy, z = np.asarray(LINES_XY, dtype=float), np.asarray(LINES_Z, dtype=float)
    if level == 2:
        xy, z = _refined(xy), _refined(z)
    xs = (100 + xy) * UM
    mesh = sk.MeshTet.init_tensor(xs, xs, z * UM)
    basis = sk.Basis(mesh, sk.ElementTetP2())
    k, q = card1_coefficients(mesh.p[:, mesh.t].mean(axis=1))
    stiffness = sum(value * laplace.assemble(basis.with_elements(np.flatnonzero(k == value)))
                    for value in np.unique(k))
    top = np.flatnonzero(q > 0)
    load = Q_TOP * unit_load.assemble(basis.with_elements(top))
    dofs = basis.get_dofs(lambda p: np.isclose(p[2], 0.0)).all()
    matrix, rhs = sk.condense(stiffness, load, D=dofs)[:2]
    # Jacobi-preconditioned CG (a direct factorization of the 3D P2 matrix at L2 takes minutes). Its
    # normwise backward error is checked: the true residual stalls near 3e-10 of |b| at L2, the
    # rounding floor of this matrix, far below what could move q1-q4 by the 2e-3 of G0.
    solution, info = cg(matrix, rhs, rtol=1e-12, maxiter=100_000, M=diags(1 / matrix.diagonal()))
    backward = np.abs(matrix @ solution - rhs).max() / (
        abs(matrix).sum(axis=1).max() * np.abs(solution).max() + np.abs(rhs).max())
    assert info == 0 and backward <= 1e-12, (info, backward)
    rise = np.zeros(basis.N)
    rise[basis.complement_dofs(dofs)] = solution
    top_volume = (WIDTH / 2) ** 2 * (Z_END - Z_TOP)
    values = {"q1_tmax": rise.max(), "q2_mean_top": load @ rise / (Q_TOP * top_volume)}
    vertex_dofs = basis.nodal_dofs[0]
    for name, (px, py, pz) in PROBES_UM.items():
        # mirror (0, 0) to (200, 200): the quarter holds x, y >= 100 um.
        point = np.array([100 + abs(px - 100), 100 + abs(py - 100), pz]) * UM
        vertex = np.flatnonzero(np.all(np.isclose(mesh.p.T, point, rtol=0, atol=1e-3 * UM), axis=1))
        assert len(vertex) == 1, name
        values[name] = rise[vertex_dofs[vertex[0]]]
    return values, basis.N, mesh.t.shape[1]


def ours_card1(size_um=None, doc=None):
    result = run(Document.from_dict(doc if doc is not None else card(CARD1, f"{size_um} um")), verbose=False)
    return card1_values(result)


def card1_values(result):
    nodes, tets = np.asarray(result.mesh.nodes), np.asarray(result.mesh.tets)
    rise = np.asarray(result.temperature) - T0
    corners = nodes[tets]
    volume = np.abs(np.einsum("ij,ij->i", corners[:, 1] - corners[:, 0],
                              np.cross(corners[:, 2] - corners[:, 0], corners[:, 3] - corners[:, 0]))) / 6
    top = corners[:, :, 2].mean(axis=1) > Z_TOP
    values = {"q1_tmax": rise.max(),
              "q2_mean_top": (volume[top] * rise[tets[top]].mean(axis=1)).sum() / volume[top].sum()}
    for name, point in PROBES_UM.items():
        values[name] = _probe(nodes, tets, rise, np.array(point) * UM)
    outward = -result.heat_rates_by_boundary()["z0"]
    return values, outward, len(tets)



def _probe(nodes, tets, values, point):
    """P1 value at a point: barycentric coordinates in the first tetrahedron that holds it."""
    a = nodes[tets[:, 0]]
    m = np.stack([nodes[tets[:, i]] - a for i in (1, 2, 3)], axis=2)
    lam = np.linalg.solve(m, (point - a)[..., None])[..., 0]
    bary = np.column_stack([1 - lam.sum(axis=1), lam])
    inside = np.flatnonzero(bary.min(axis=1) >= -1e-9)
    assert len(inside), point
    return float(bary[inside[0]] @ values[tets[inside[0]]])


@pytest.fixture(scope="module")
def reference():
    """The L2 scikit-fem P2 values of q1-q4, after G0 and G4 on the reference."""
    sk = require_tool("scikit-fem")
    levels = {}
    for level in (1, 2):
        values, dofs, cells = skfem_reference(sk, level)
        levels[level] = values
        print(f"skfem L{level}: {dofs} P2 dofs, {cells} tetrahedra (quarter): "
              + ", ".join(f"{n} {v:.6f} K" for n, v in values.items()))
    g0 = {n: abs(levels[2][n] - levels[1][n]) / levels[2][n] for n in NAMES}
    print("G0 (<= 2e-3):", {n: f"{v:.3e}" for n, v in g0.items()})
    assert all(v <= 2e-3 for v in g0.values()), f"G0 failed, reference unresolved: {g0}"
    ref = levels[2]
    print(f"G4 bounds: Voigt {VOIGT:.6f} K <= q2 <= Reuss {REUSS:.6f} K; L2 q2 {ref['q2_mean_top']:.6f} K")
    assert VOIGT <= ref["q2_mean_top"] <= REUSS
    return ref


def test_x2_card1_independent_mesh_against_skfem_p2(reference):
    ref = reference

    gaps = {}
    for size in SIZES_UM:
        values, outward, cells = ours_card1(size)
        gaps[size] = {n: abs(values[n] - ref[n]) / ref[n] for n in NAMES}
        g3 = abs(outward - SOURCE_TOTAL) / SOURCE_TOTAL
        print(f"ours h = {size} um ({cells} tetrahedra): "
              + ", ".join(f"{n} {values[n]:.6f} K (e {gaps[size][n]:.3e})" for n in NAMES)
              + f"; outward z0 {outward:.12f} W (G3 {g3:.1e})")
        assert g3 <= 1e-9, (size, outward)
        assert VOIGT <= values["q2_mean_top"] <= REUSS, (size, values["q2_mean_top"])
    # G1 and G2 failed as registered (see the module docstring): reported, not asserted.
    print("G1 (registered 1e-2, not met; reported):", {n: f"{gaps[10][n]:.3e}" for n in NAMES})
    print("G2 e(10)/e(40) (registered 0.5, not met for q3; reported):",
          {n: f"{gaps[10][n] / gaps[40][n]:.3f}" for n in NAMES})


# ----------------------------------------------------------------------------- X3, the distance grading


def graded_card1(near_um):
    """Card 1 with one control added: a distance grading from its via (the shipped card is not changed)."""
    doc = card(CARD1)
    doc["mesh"]["controls"] = [{"select": {"feature": "via"}, "near": f"{near_um} um", "far": "40 um",
                                "refinement_distance": "200 um"}]
    return doc


def test_x1_card1_graded_same_mesh_against_skfem():
    """D3: X1 on the graded mesh (near 2 um)."""
    _x1("thermal-steady3d-card1-layer-stack-graded-2um", graded_card1(2), card1_mesh_coefficients, CARD1_FACES)


if FULL:
    @pytest.mark.slow
    def test_x3_card1_graded_from_its_via_against_skfem_p2(reference):
        """D1-D3. D1's 1e-2 and D2's 0.6 were chosen after the prototype measurement: they guard the
        implementation. The convergence evidence is D2's strict decrease."""
        ref = reference
        gaps = {}
        _values, _outward, ungraded = ours_card1(doc=card(CARD1))
        for near in (2, 1.5, 1):
            values, outward, cells = ours_card1(doc=graded_card1(near))
            # the guard (chosen knowing the counts): a grading dropped on the way to the mesher fails here
            assert cells >= 3 * ungraded, f"not refined: built {cells}, ungraded {ungraded}"
            gaps[near] = {n: abs(values[n] - ref[n]) / ref[n] for n in NAMES}
            g3 = abs(outward - SOURCE_TOTAL) / SOURCE_TOTAL
            print(f"ours graded near {near} um ({cells} tetrahedra): "
                  + ", ".join(f"{n} {values[n]:.6f} K (e {gaps[near][n]:.3e})" for n in NAMES)
                  + f"; outward z0 {outward:.12f} W (G3 {g3:.1e})")
            assert g3 <= 1e-9, (near, outward)                                        # D3
            assert VOIGT <= values["q2_mean_top"] <= REUSS, (near, values["q2_mean_top"])
        print("D1 e(1.5 um) (<= 1e-2):", {n: f"{gaps[1.5][n]:.3e}" for n in NAMES})
        print("D2 e(1 um) / e(2 um) (<= 0.6):", {n: f"{gaps[1][n] / gaps[2][n]:.3f}" for n in NAMES})
        for n in NAMES:
            assert gaps[1.5][n] <= 1e-2, (n, gaps[1.5][n])                           # D1
            assert gaps[2][n] > gaps[1.5][n] > gaps[1][n], (n, [gaps[k][n] for k in (2, 1.5, 1)])   # D2, the evidence
            assert gaps[1][n] <= 0.6 * gaps[2][n], (n, gaps[1][n] / gaps[2][n])     # D2, the guard

    @pytest.mark.slow
    def test_m1_x3_fails_with_the_gradings_dropped(reference, monkeypatch):
        """M1: with every grading lost at the hand-off, X3 fails on its guard."""
        from simcase import mesh3d_grading
        monkeypatch.setattr(mesh3d_grading, "resolve", lambda cx, comp, entries: [])
        with pytest.raises(AssertionError, match="not refined: built"):
            test_x3_card1_graded_from_its_via_against_skfem_p2(reference)

    @pytest.mark.slow
    def test_m1_x3_fails_with_the_gradings_dropped(reference, monkeypatch):
        """M1: with every grading lost at the hand-off, X3 fails on its guard."""
        from simcase import mesh3d_grading
        monkeypatch.setattr(mesh3d_grading, "resolve", lambda cx, comp, entries: [])
        with pytest.raises(AssertionError, match="not refined: built"):
            test_x3_card1_graded_from_its_via_against_skfem_p2(reference)


    @pytest.mark.slow
    def test_r0_the_reference_one_level_finer(reference):
        """R0: L3 (every interval of L2 halved again) against L2, recorded and bounded by 1e-3. Our gaps
        stay measured against L2, which is below L3: they are slightly smaller than against L3."""
        sk = require_tool("scikit-fem")
        global LINES_XY, LINES_Z
        coarse = LINES_XY, LINES_Z
        try:
            LINES_XY, LINES_Z = tuple(_refined(LINES_XY)), tuple(_refined(LINES_Z))
            values, dofs, cells = skfem_reference(sk, 2)       # level 2 of the once-refined lines is L3
        finally:
            LINES_XY, LINES_Z = coarse
        r0 = {n: (values[n] - reference[n]) / values[n] for n in NAMES}
        print(f"skfem L3: {dofs} P2 dofs, {cells} tetrahedra (quarter): "
              + ", ".join(f"{n} {v:.6f} K" for n, v in values.items()))
        print("R0 (L3 - L2) / L3 (<= 1e-3):", {n: f"{v:.3e}" for n, v in r0.items()})
        assert all(abs(v) <= 1e-3 for v in r0.values()), r0
