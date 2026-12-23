# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The solve and estimator of galerkin.adaptive_elasticity3d against stored scikit-fem 12.0.2 values.

``adaptive_elasticity3d_cube.json`` holds scikit-fem's displacement of a two-material cube (clamped, roller, loaded
and free faces, a body force) on three of its meshes and the four parts of the residual estimator written in
scikit-fem forms, generated before any 3D galerkin value. Registered (X): the displacement and each part of eta_K^2
within 1e-10 of its largest value. The meshes are not Kuhn meshes, so the estimator is called directly.
"""
from pathlib import Path

import numpy as np

import crosscheck
from reference_loader import load_reference
from galerkin.adaptive_elasticity3d import _estimate
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D

RECORDS = Path(__file__).parent / "reference_values" / "scikit-fem"
MESHES = 3
FACES = ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))
BODY, PULL = (1.0, -0.5, 0.25), (0.3, -0.2, 0.1)


def mesh_of(ref, i):
    nodes, tets = np.asarray(ref.arrays[f"it{i}_p"]), np.asarray(ref.arrays[f"it{i}_t"]).astype(int)
    p = nodes[tets]
    tets[np.linalg.det(p[:, 1:] - p[:, :1]) < 0] = tets[np.linalg.det(p[:, 1:] - p[:, :1]) < 0][:, [0, 2, 1, 3]]
    regions = (p.mean(axis=1)[:, 0] > 0.5).astype(int)
    mesh = Mesh3D(nodes, tets, regions=regions, region_names=["a", "b"])
    faces = mesh.outward_boundary_faces()
    x, y, _ = nodes[faces].mean(axis=1).T
    tags = {"clamped": x == 0, "roller": y == 0, "loaded": x == 1}
    tags["free"] = ~np.any(list(tags.values()), axis=0)
    mesh.tagged_faces = {name: faces[chosen] for name, chosen in tags.items()}
    mesh.boundary = {name: np.unique(tri) for name, tri in mesh.tagged_faces.items()}
    return mesh


def test_x_stored_skfem_displacement_and_estimator():
    ref = load_reference(RECORDS / "adaptive_elasticity3d_cube.json")
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_skfem_adaptive_elasticity3d.py"]
    stopwatch, worst = crosscheck.Stopwatch(), dict.fromkeys(("displacement", "element", "jump", "exterior"), 0.0)
    held = {("clamped", 0): 0.0, ("clamped", 1): 0.0, ("clamped", 2): 0.0, ("roller", 1): 0.0}
    for i in range(MESHES):
        mesh = mesh_of(ref, i)
        fixed = {(int(n), c): 0.0 for tag, c in held for n in np.unique(mesh.tagged_faces[tag])}
        with stopwatch("openphysics"):
            solved = solve_elasticity_3d(mesh, youngs_modulus={"a": 1.0, "b": 100.0}, poisson_ratio=0.3,
                                         prescribed_displacement=fixed, traction={"loaded": PULL},
                                         body_force_density=BODY)
            element, jump, exterior = _estimate(mesh, solved.stress, np.where(mesh.regions == 0, 1.0, 100.0),
                                                np.asarray(0.3), held, {"loaded": PULL}, BODY)
        stored = {part: np.asarray(ref.arrays[f"it{i}_{part}"]) for part in ("u", "element", "jump", "roller", "traction")}
        # the roller part is far smaller than the traction part: tetrahedra with roller faces only judge it alone
        only = (stored["roller"] > 0) & (stored["traction"] == 0)
        worst.setdefault("roller", 0.0)
        for name, got, want, scale in (
                ("displacement", solved.displacement, stored["u"], np.max(np.abs(stored["u"]))),
                ("element", element, stored["element"], np.max(stored["element"])),
                ("jump", jump, stored["jump"], np.max(stored["jump"])),
                ("exterior", exterior, stored["roller"] + stored["traction"], np.max(stored["traction"])),
                ("roller", exterior[only], stored["roller"][only], np.max(stored["roller"]))):
            assert len(got)
            worst[name] = max(worst[name], float(np.max(np.abs(got - want))/scale))
    assert max(worst.values()) <= 1e-10, worst
    crosscheck.make_record(
        case=ref.record["case"], physics=ref.record["physics"],
        api="galerkin.elasticity3d.solve_elasticity_3d and the estimator of galerkin.adaptive_elasticity3d",
        discretization=dict(kind="P1 on the three stored scikit-fem meshes", meshes=MESHES), tool="scikit-fem",
        tool_discretization=ref.record["references"][0]["discretization"], matched=ref.record["matched"],
        not_matched=ref.record["not_matched"],
        observables=[crosscheck.observable(name, "m" if name == "displacement" else "N m",
                                           "largest difference over the largest value", value, gate=1e-10)
                     for name, value in worst.items()],
        analytical_acceptance="tests/galerkin/test_adaptive_elasticity3d.py", stopwatch=stopwatch, stored=ref)
