# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.adaptive_elasticity against stored scikit-fem 12.0.2 values on five meshes.

``adaptive_elasticity_lshape.json`` holds scikit-fem's displacement of a two-material L-shaped body in plane strain
(clamped, roller, loaded and free edges, a body force) and the four parts of the residual estimator written in
scikit-fem forms, generated before any galerkin value. Registered (X): max |u - u_skfem| <= 1e-10 max |u_skfem|, and
each part of eta_K^2 <= 1e-10 of its largest value.
"""
from pathlib import Path

import numpy as np

import crosscheck
from reference_loader import load_reference
from galerkin.adaptive_elasticity import solve_elasticity_adaptive
from galerkin.mesh import Mesh

RECORDS = Path(__file__).parent / "reference_values" / "scikit-fem"
MESHES = 5
PARTS = ("element", "jump", "roller", "traction")


def mesh_of(ref, i):
    nodes, triangles = np.asarray(ref.arrays[f"it{i}_p"]), np.asarray(ref.arrays[f"it{i}_t"]).astype(int)
    pairs = np.sort(np.vstack([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(pairs, axis=0, return_counts=True)
    outer = unique[counts == 1]
    x, y = nodes[outer].mean(axis=1).T
    tags = {"clamped": x == -1, "roller": y == -1, "loaded": x == 1}
    edges = {tag: outer[chosen] for tag, chosen in tags.items()}
    regions = (nodes[triangles].mean(axis=1)[:, 0] > 0).astype(int)
    return Mesh(nodes, triangles, {k: np.unique(v) for k, v in edges.items()}, edges, regions=regions,
                region_names=["a", "b"])


def test_x_stored_skfem_displacement_and_estimator():
    ref = load_reference(RECORDS / "adaptive_elasticity_lshape.json")
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_adaptive_elasticity.py"]
    stopwatch, worst = crosscheck.Stopwatch(), dict.fromkeys(("displacement", *PARTS), 0.0)
    for i in range(MESHES):
        mesh = mesh_of(ref, i)
        with stopwatch("openphysics"):
            result = solve_elasticity_adaptive(
                lambda size_fn: mesh, youngs_modulus={"a": 1.0, "b": 100.0}, poisson_ratio=0.3, plane="strain",
                prescribed_displacement={("clamped", 0): 0.0, ("clamped", 1): 0.0, ("roller", 1): 0.0},
                traction={"loaded": (0.3, -0.2)}, body_force_density=(1.0, -0.5), iteration_limit=1)
        u = np.asarray(ref.arrays[f"it{i}_u"])
        worst["displacement"] = max(worst["displacement"], np.max(np.abs(result.displacement - u))/np.max(np.abs(u)))
        stored = {part: np.asarray(ref.arrays[f"it{i}_{part}"]) for part in PARTS}
        ours = dict(zip(("element", "jump", "exterior"), estimator_parts(mesh, result)))
        # a triangle's exterior part is its roller part plus its loaded and free part
        roller = np.isin(np.asarray(mesh.triangles), np.unique(mesh.boundary_edges["roller"])).sum(axis=1) == 2
        only = stored["traction"] == 0
        pairs = {"element": (ours["element"], stored["element"]), "jump": (ours["jump"], stored["jump"]),
                 "roller": (ours["exterior"][roller & only], stored["roller"][roller & only]),
                 "traction": (ours["exterior"], stored["roller"] + stored["traction"])}
        for part, (got, want) in pairs.items():
            worst[part] = max(worst[part], np.max(np.abs(got - want))/np.max(stored[part]))
    assert max(worst.values()) <= 1e-10, worst
    crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin.adaptive_elasticity.solve_elasticity_adaptive (one solve on each stored mesh) and its estimator",
        discretization=dict(kind="P1 on the five stored scikit-fem meshes", meshes=MESHES), tool="scikit-fem",
        tool_discretization=ref.record["references"][0]["discretization"], matched=ref.record["matched"],
        not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable(name, "m" if name == "displacement" else "N",
                                           "largest difference over the largest value", value, gate=1e-10)
                     for name, value in worst.items()],
        analytical_acceptance="tests/galerkin/test_adaptive_elasticity.py and test_adaptive_elasticity_rates.py",
        stopwatch=stopwatch, stored=ref)


def estimator_parts(mesh, result):
    from galerkin import adaptive_elasticity
    young = np.where(np.asarray(mesh.regions) == 0, 1.0, 100.0)
    return adaptive_elasticity._estimate(mesh, result.stress, young, np.asarray(0.3), "strain",
                                         {("clamped", 0): 0, ("clamped", 1): 0, ("roller", 1): 0},
                                         {"loaded": (0.3, -0.2)}, (1.0, -0.5))[:3]
