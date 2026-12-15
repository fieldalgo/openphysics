# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Write the fingerprints that macOS and Windows compare in place of Linux-recorded hashes
(see tests/_support/platform_values.py).

Run on Linux from the repository root:
``python tests/galerkin/platform_values/generate_platform_fingerprints.py``. Each object is built by its test's
registered rule and fingerprinted only after it reproduced the registered hash its test pins; the script
refuses to run elsewhere and stops at the first mismatch. The fingerprints describe the registered objects,
they are not new values.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
TESTS = HERE.parents[1]
sys.path[:0] = [str(TESTS / "_support"), str(TESTS / "galerkin")]

from platform_values import ON_LINUX, write_fingerprints  # noqa: E402


def check(name, got, registered):
    if got != registered:
        raise SystemExit(f"{name}: hashes to {got}, registered {registered}; nothing written")
    print(f"{name}: {got} matches the registered hash")


def fracture():
    import test_crosscheck_skfem_fracture2d as F
    from reference_loader import load_reference
    cases = load_reference(F.HERE / "fracture2d_crack_tip_integrals.json").inputs["cases"]
    out = {}
    for name, built, case in (("disc", F._disc(), "f1_mode_1"), ("plate", F._plate(), "f4_center_crack")):
        check(f"fracture {name}", F._mesh_hash(*built[:2]), cases[case]["mesh_sha256"])
        out[name] = F.mesh_fingerprint(built)
    return F.FINGERPRINTS, out


def curved_p2():
    import test_crosscheck_skfem_electrostatics_p2_curved as C
    out = {}
    for case, load in sorted(C.RECORDS.items()):
        hashes = load().inputs["mesh_hashes"]
        out[case] = {}
        for kind in ("curved", "straight"):
            for n in C.LEVELS:
                X = C.geometry(C.mesh_of(case, n), kind == "curved")
                key = f"n{n:02d}"
                check(f"curved P2 {case} {kind} {key} H_can", C.h_can(X), hashes[kind][key]["H_can"])
                check(f"curved P2 {case} {kind} {key} H_ord", C.h_ord(X[:, C.REGISTERED_ORDER]),
                      hashes[kind][key]["H_ord"])
                out[case][f"{kind}_{key}"] = C.nodes_fingerprint(X)
    return C.FINGERPRINTS, out


def holdout():
    import test_eddy_current_p2 as E
    from galerkin.mesh import disk_mesh
    out = {}
    for k in (2, 4, 8):
        raw = disk_mesh([E.A_WIRE, E.B_H1], [2*k, 3*k], 32*k, ["core", "air"])
        check(f"H1-{k}", E.digest(raw), E.HOLDOUT_SHA[f"H1-{k}"])
        out[f"H1-{k}"] = E.holdout_fingerprint(raw)
    return E.HOLDOUT_FINGERPRINTS, out


def main():
    if not ON_LINUX:
        raise SystemExit("the registered objects are the Linux ones: run this on Linux")
    for make in (fracture, curved_p2, holdout):
        path, prints = make()
        write_fingerprints(path, prints)
        print(f"wrote {path.name} ({path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
