# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the registered test meshes that macOS and Windows solve on (see tests/_support/platform_values.py).

Run on Linux from the repository root: ``python tests/galerkin/platform_values/generate_platform_meshes.py``.
Each mesh is built by its test's registered rule and written only after it reproduces the registered SHA-256
that its test pins; the script refuses to run elsewhere and stops at the first mismatch. The files are the
registered meshes in another form, not new values.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[1]
sys.path[:0] = [str(TESTS / "_support"), str(TESTS / "galerkin")]

from platform_values import ON_LINUX, load_mesh3d, mesh3d_sha256, same_mesh3d, save_mesh3d  # noqa: E402


def registered():
    """(file name, builder, registered SHA-256 as the consuming test pins it)."""
    from magnetostatics3d_cases import magnet_spheres_mesh, solenoid_mesh, toroid_core_mesh, transformer_mesh, wire_mesh
    import test_crosscheck_magnetostatics3d_nonlinear as toroid
    import test_crosscheck_skfem_magnets3d as magnets
    import test_eddy_current3d_hx_judged as judged
    import test_eddy_current3d_stranded as stranded
    rows = [("toroid_core_m1.npz", lambda: toroid_core_mesh(0.1), toroid.MESH_SHA256),
            ("magnet_sphere_s1.npz", magnets.magnet_sphere_mesh, magnets.MESH_SHA256),
            ("solenoid_s1.npz", lambda: solenoid_mesh(1.0), stranded.S1_SHA256),
            ("transformer_s2.npz", lambda: transformer_mesh(1.0), stranded.S2_SHA256)]
    for ratio, sha in judged.WIRE_MESH.items():
        rows.append((judged.wire_file(ratio), lambda r=ratio: judged.wire_registered_mesh(r), sha))
    return rows


def main():
    if not ON_LINUX:
        raise SystemExit("the registered meshes are the Linux ones: run this on Linux")
    for name, build, sha in registered():
        mesh = build()
        got = mesh3d_sha256(mesh)
        if got != sha:
            raise SystemExit(f"{name}: built mesh hashes to {got}, registered {sha}; nothing written")
        save_mesh3d(HERE / name, mesh)
        back = load_mesh3d(HERE / name)
        assert mesh3d_sha256(back) == sha and same_mesh3d(mesh, back)
        print(f"{name}: SHA-256 {sha} matches the registered pin; {len(mesh.nodes)} nodes, "
              f"{len(mesh.tets)} tets, {(HERE / name).stat().st_size} bytes")
    cylinder()


def cylinder():
    """The meshine mesh of the Carreau cylinder case (2D: nodes and triangles), pinned by its scikit-fem record."""
    import numpy as np
    import test_crosscheck_skfem_non_newtonian as flow
    sha = flow.RECORDS["carreau_cylinder"]().record["inputs"]["mesh"]["array_sha256"]
    nodes, triangles = flow.cylinder_arrays()
    got = flow._array_sha(nodes, triangles)
    if got != sha:
        raise SystemExit(f"carreau_cylinder_mesh.npz: built mesh hashes to {got}, registered {sha}; not written")
    np.savez_compressed(flow.CYLINDER_MESH, nodes=np.asarray(nodes, "<f8"), triangles=np.asarray(triangles, "<i8"))
    print(f"{flow.CYLINDER_MESH.name}: SHA-256 {sha} matches the registered pin; {len(nodes)} nodes, "
          f"{len(triangles)} triangles, {flow.CYLINDER_MESH.stat().st_size} bytes")


if __name__ == "__main__":
    main()
