# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fracture against stored scikit-fem values (same meshes, same discretization).

The record is an independent scikit-fem 12.0.2 P1 solve with its own equivalent domain and interaction
integrals, computed blind from the written case definitions. It covers J, K_I and K_II for:
- a modified boundary layer disc (R = 1 m, h = R/64, plane strain), mode I and mixed (K_I = K_II = 1 MPa m^0.5)
- a centre-cracked plate in tension (W = 1 m, H = 2 m, a = 0.2 m, h = a/32, plane stress, 100 MPa)

The meshes are rebuilt here by the registered route and checked first through their SHA-256 (triangles as
little-endian int64, then nodes as little-endian float64, in mesh order). The route is: meshine regions
"upper" and "lower" sharing y = 0, meshed with candidate_order="canonical", the crack-face nodes duplicated
for the lower region and moved by 1e-9 R or 1e-9 a, a thin notch. The canonical order makes the mesh
independent of the CPU's SIMD level (measured at AVX-512, AVX2 and neither) and of Qhull's choice among
cocircular points (argued, not measured on macOS or Windows). On Linux a platform that still meshes
differently fails the hash check rather than comparing other meshes. On macOS and Windows (where the hash did
not hold) the hash is replaced by the fingerprint stored in ``platform_values/fracture2d_meshes.json``: the
triangles and regions exactly, the node coordinates to rounding (1e-12 of the mesh diagonal, see
``tests/_support/platform_values.py``). A mesh that differs beyond rounding still fails there rather than
comparing other meshes; the gate is unchanged.

Threshold, fixed before the comparison: relative difference <= 1e-10 for J, K_I and K_II, a zero target (K_II
in mode I and in the plate) measured against |K_I|.
"""
import hashlib
from pathlib import Path

import numpy as np
import pytest

import crosscheck
from reference_loader import load_reference
from galerkin import Mesh
from platform_values import ON_LINUX, fingerprint, fingerprint_mismatches, read_fingerprints
from galerkin.elasticity import solve_elasticity
from galerkin.fracture import _kappa, _williams_displacement, crack_tip_integrals

HERE = Path(__file__).parent / "reference_values" / "scikit-fem"
E, NU, K, SIGMA, NOTCH, TOL = 200e9, 0.3, 1e6, 100e6, 1e-9, 1e-12
W, H, A = 1.0, 2.0, 0.2
GATE = 1e-10
FINGERPRINTS = Path(__file__).parent / "platform_values" / "fracture2d_meshes.json"
MESH_ORDER = "canonical"   # registered with the record; the meshine default ("stable") gives other meshes


def _mesh_hash(nodes, triangles):
    return hashlib.sha256(np.ascontiguousarray(triangles, dtype="<i8").tobytes()
                          + np.ascontiguousarray(nodes, dtype="<f8").tobytes()).hexdigest()


def _notched(upper, lower, h, on_slit, notch):
    from meshine import Domain, generate
    d = Domain(size=h)
    d.add_region("upper", upper)
    d.add_region("lower", lower)
    mesh = generate(d, candidate_order=MESH_ORDER)
    nodes, tris = np.asarray(mesh.nodes, float), np.asarray(mesh.triangles, int).copy()
    regions = np.asarray(mesh.regions, int)
    lower_tris = regions == list(mesh.region_names).index("lower")
    slit = np.flatnonzero(on_slit(nodes))
    copies = nodes[slit].copy()
    copies[:, 1] -= notch
    mapping = {int(n): len(nodes) + i for i, n in enumerate(slit)}
    nodes = np.vstack([nodes, copies])
    sub = tris[lower_tris]
    for a, b in mapping.items():
        sub[sub == a] = b
    tris[lower_tris] = sub
    edges = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    exterior = unique[counts == 1]
    outer = exterior[np.abs(nodes[exterior].mean(axis=1)[:, 1]) > 2 * notch]
    return nodes, tris, regions, list(mesh.region_names), outer


def registered_mesh_hashes():
    """{"disc": SHA-256, "plate": SHA-256} as the record registers them."""
    cases = load_reference(HERE / "fracture2d_crack_tip_integrals.json").inputs["cases"]
    return {"disc": cases["f1_mode_1"]["mesh_sha256"], "plate": cases["f4_center_crack"]["mesh_sha256"]}


def mesh_fingerprint(built):
    """Fingerprint of a notched mesh: triangles, regions and region names exactly, nodes to rounding."""
    nodes, tris, regions, names, _ = built
    length = float(np.linalg.norm(nodes.max(axis=0) - nodes.min(axis=0)))
    return fingerprint({"triangles": np.asarray(tris), "regions": np.asarray(regions), "region_names": list(names)},
                       {"nodes": nodes}, length)


def _disc(R=1.0, h=1.0 / 64):
    th = np.linspace(0.0, np.pi, int(np.ceil(np.pi * R / h)) + 1)
    upper = [(R * np.cos(t), R * np.sin(t)) for t in th] + [(0.0, 0.0)]
    lower = [(R * np.cos(t), -R * np.sin(t)) for t in th[::-1]] + [(0.0, 0.0)]
    return _notched(upper, lower, h, lambda p: (np.abs(p[:, 1]) < TOL) & (p[:, 0] < -TOL), NOTCH * R)


def _plate(h=A / 32):
    upper = [(-W / 2, 0.0), (-A, 0.0), (A, 0.0), (W / 2, 0.0), (W / 2, H / 2), (-W / 2, H / 2)]
    lower = [(-W / 2, -H / 2), (W / 2, -H / 2), (W / 2, 0.0), (A, 0.0), (-A, 0.0), (-W / 2, 0.0)]
    return _notched(upper, lower, h, lambda p: (np.abs(p[:, 1]) < TOL) & (np.abs(p[:, 0]) < A - TOL), NOTCH * A)


def _boundary_layer(built, k1, k2):
    nodes, tris, regions, names, outer = built
    mesh = Mesh(nodes, tris, boundary={"outer": np.unique(outer)}, boundary_edges={"outer": outer},
                regions=regions, region_names=names)
    on = np.unique(outer)
    mu, kappa = E / (2 * (1 + NU)), _kappa(NU, "strain")
    u = sum(_williams_displacement(nodes[on], mode=m, stress_intensity=k, shear_modulus=mu, kappa=kappa)
            for m, k in ((1, k1), (2, k2)) if k)
    result = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                              prescribed_displacement={(int(n), c): float(u[i, c]) for i, n in enumerate(on)
                                                       for c in (0, 1)})
    return crack_tip_integrals(result, mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0), youngs_modulus=E,
                               poisson_ratio=NU, plane="strain", integration_annulus_radii=[(0.2, 0.6)])


def _center_crack(built):
    nodes, tris, regions, names, outer = built
    ends = nodes[outer]
    top = outer[np.all(np.abs(ends[:, :, 1] - H / 2) <= TOL, axis=1)]
    bottom = outer[np.all(np.abs(ends[:, :, 1] + H / 2) <= TOL, axis=1)]
    mesh = Mesh(nodes, tris, boundary={"outer": np.unique(outer)},
                boundary_edges={"outer": outer, "top": top, "bottom": bottom}, regions=regions, region_names=names)
    corner = [int(np.flatnonzero(np.all(np.abs(nodes - p) <= TOL, axis=1))[0]) for p in ((-W / 2, -H / 2), (W / 2, -H / 2))]
    traction = {"top": (0.0, SIGMA), "bottom": (0.0, -SIGMA)}
    result = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="stress", traction=traction,
                              prescribed_displacement={(corner[0], 0): 0.0, (corner[0], 1): 0.0, (corner[1], 1): 0.0})
    return crack_tip_integrals(result, mesh, position=(A, 0.0), crack_direction=(1.0, 0.0), youngs_modulus=E,
                               poisson_ratio=NU, plane="stress", integration_annulus_radii=[(0.2 * A, 0.6 * A)],
                               traction=traction)


def test_stored_skfem_crack_tip_integrals(record_property):
    ref = load_reference(HERE / "fracture2d_crack_tip_integrals.json")
    record, inputs = ref.record, ref.inputs
    assert record["comparison"] == "same-discretization"
    assert record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_fracture2d.py"]
    disc, plate = _disc(), _plate()
    cases = inputs["cases"]
    assert cases["f1_mode_1"]["mesh_sha256"] == cases["f3_mixed"]["mesh_sha256"]
    stored = read_fingerprints(FINGERPRINTS)
    if ON_LINUX:
        assert _mesh_hash(*disc[:2]) == cases["f1_mode_1"]["mesh_sha256"]
        assert _mesh_hash(*plate[:2]) == cases["f4_center_crack"]["mesh_sha256"]
    for name, built in (("disc", disc), ("plate", plate)):
        assert fingerprint_mismatches(mesh_fingerprint(built), stored[name]) == [], name
    stopwatch = crosscheck.Stopwatch()
    with stopwatch("openphysics"):
        ours = {"f1_mode_1": _boundary_layer(disc, K, 0.0), "f3_mixed": _boundary_layer(disc, K, K),
                "f4_center_crack": _center_crack(plate)}
    observables = []
    for case, result in ours.items():
        stored = {q: float(np.asarray(ref.arrays[f"{case}_{q}"])[0])
                  for q in ("j_integral", "stress_intensity_mode_1", "stress_intensity_mode_2")}
        mine = {"j_integral": float(result.j_integral[0]),
                "stress_intensity_mode_1": float(result.opening_stress_intensity_factor[0]),
                "stress_intensity_mode_2": float(result.sliding_stress_intensity_factor[0])}
        zero_mode_2 = case != "f3_mixed"
        for q, unit in (("j_integral", "N/m"), ("stress_intensity_mode_1", "Pa m^0.5"),
                        ("stress_intensity_mode_2", "Pa m^0.5")):
            zero_target = q == "stress_intensity_mode_2" and zero_mode_2
            against = stored["stress_intensity_mode_1"] if zero_target else stored[q]
            metric = "|difference| / |stored K_I|" if zero_target else "|difference| / |stored|"
            observables.append(crosscheck.observable(f"{case}_{q}", unit, metric,
                                                     abs(mine[q] - stored[q]) / abs(against), GATE))
    out = crosscheck.make_record(
        case=record["case"], physics=record["physics"], api="galerkin.fracture.crack_tip_integrals",
        discretization="P1 triangles on the same notched meshes (h = R/64, a/32)", tool="scikit-fem",
        tool_discretization=record["references"][0]["discretization"], matched=record["matched"],
        not_matched=record["not_matched"], observables=observables,
        analytical_acceptance="tests/galerkin/test_fracture2d.py", stopwatch=stopwatch, stored=ref)
    crosscheck.emit(out)
    record_property("stored_fracture2d", {o["name"]: o["value"] for o in observables})
    for observable in observables:
        assert observable["passed"], observable
