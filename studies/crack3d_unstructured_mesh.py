# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The unstructured mesh of tests/galerkin/test_fracture3d_accuracy.py: a quarter body with a quarter circular crack.

    python studies/crack3d_unstructured_mesh.py OUTPUT.npz

Gmsh (run by gmshio as a separate process) meshes 0 <= x, y <= 8, |z| <= 8 with the quarter disc x^2 + y^2 <= 1 of the
plane z = 0 as an internal face; elements are 0.1 at the front and grow by 0.3 per unit of distance from it. The file
holds nodes (N, 3) and tets (T, 4); the test doubles the vertices of the disc. Another Gmsh version gives another mesh,
so the tests read the stored file and nothing here runs in them.
"""
import sys

import numpy as np

import gmshio

GEO = """
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 8, 8, 8};
Box(2) = {0, 0, -8, 8, 8, 8};
Disk(100) = {0, 0, 0, 1, 1};
Rectangle(101) = {0, 0, 0, 8, 8};
q() = BooleanIntersection{ Surface{100}; Delete; }{ Surface{101}; Delete; };
BooleanFragments{ Volume{1, 2}; Delete; }{ Surface{q()}; Delete; }
Field[1] = MathEval;
Field[1].F = "0.1 + 0.3*sqrt((sqrt(x*x + y*y) - 1)^2 + z*z)";
Background Field = 1;
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Physical Volume("body") = {Volume{:}};
"""


def main(path):
    mesh = gmshio.generate(GEO, 3)
    tets = np.asarray(mesh.cells("tetra"), dtype=np.int32)
    used = np.unique(tets)
    number = np.zeros(used[-1] + 1, dtype=np.int32)
    number[used] = np.arange(len(used))
    nodes = np.asarray(mesh.points, dtype=float)[used]
    nodes[np.abs(nodes) < 1e-12] = 0.0
    np.savez_compressed(path, nodes=nodes, tets=number[tets])
    print(f"Gmsh {gmshio.gmsh_version()}: {len(nodes)} vertices, {len(tets)} tetrahedra")


if __name__ == "__main__":
    main(sys.argv[1])
