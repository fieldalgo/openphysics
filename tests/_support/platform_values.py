# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linux-recorded meshes and fingerprints for the macOS/Windows side of tests pinned by a SHA-256.

Some tests pin a mesh, or a drawing, by the SHA-256 of its arrays as Linux makes them. On macOS and Windows
the same builder can give another mesh (Gmsh), or the same mesh with other last bits (libm ``sin``/``cos``,
NumPy SIMD loops), so the hash fails there before the test's own value gate is reached. On Linux
(``ON_LINUX``) every such test keeps its hash. Elsewhere it uses one of two devices, each fixed before any
platform result:

- **Stored mesh** (``save_mesh3d`` / ``load_mesh3d``): the registered mesh itself, written on Linux only after
  it reproduced the registered SHA-256. A same-discretization comparison then solves on the registered mesh on
  every OS: on macOS and Windows it exercises the solver on the Linux mesh, not that platform's Gmsh path.
- **Fingerprint** (``fingerprint`` / ``fingerprint_mismatches``): integer arrays and names exactly (SHA-256),
  float arrays through ``PROJECTIONS`` weighted sums, each the correctly rounded value of the exact sum
  (two-product splitting and ``math.fsum``, so neither the summation order nor fused multiply-add can differ
  by platform). Two float arrays X and Y are taken as the same to rounding when every projection agrees within
  sum(|w|) * delta + ulp, delta = ``RELATIVE_TOLERANCE`` * L, L the object's length scale stored with it.
  Rounding differences of libm and the meshers are estimated at about 1e-14 L or less; a different mesh moves
  nodes by about the element size, 1e-3 L or more.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

ON_LINUX = sys.platform == "linux"
PROJECTIONS = 4
RELATIVE_TOLERANCE = 1e-12
_SPLIT = 134217729.0                                # 2**27 + 1, Veltkamp's splitting constant


def weights(n: int, k: int) -> np.ndarray:
    """Weights w_k[i] = ((i * 2654435761 + k * 40503) mod 2**32) / 2**32 - 1/2, exact in binary64."""
    i = np.arange(n, dtype=np.uint64)
    v = (i * np.uint64(2654435761) + np.uint64(k * 40503)) & np.uint64(0xFFFFFFFF)
    return v.astype(np.float64) / 2.0 ** 32 - 0.5


def _split(a):
    c = _SPLIT * a
    high = c - (c - a)
    return high, a - high


def exact_dot(w: np.ndarray, x: np.ndarray) -> float:
    """The correctly rounded value of the exact sum of w * x (no overflow assumed)."""
    p = w * x
    wh, wl = _split(w)
    xh, xl = _split(x)
    e = ((wh * xh - p) + wh * xl + wl * xh) + wl * xl          # p + e == w * x exactly
    return math.fsum(np.concatenate([p, e]).tolist())


def _digest(value) -> str:
    if isinstance(value, np.ndarray):
        if value.dtype.kind in "biu":
            data = np.ascontiguousarray(value, dtype="<i8").tobytes()
        elif value.dtype.kind == "U":
            data = json.dumps(value.tolist()).encode()
        else:
            raise TypeError(f"exact arrays must be integer or text, got {value.dtype}")
        return hashlib.sha256(json.dumps(list(value.shape)).encode() + data).hexdigest()
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def fingerprint(exact: dict, floats: dict, length: float) -> dict:
    """The fingerprint of an object: ``exact`` {name: integer/text array or JSON value},
    ``floats`` {name: float array}, ``length`` its length scale L."""
    out = {"length": float(length), "exact": {}, "floats": {}}
    for name, value in exact.items():
        out["exact"][name] = _digest(np.asarray(value) if isinstance(value, np.ndarray) else value)
    for name, value in floats.items():
        x = np.ascontiguousarray(value, dtype=np.float64).reshape(-1)
        if not np.all(np.isfinite(x)):
            raise ValueError(f"{name}: non-finite values")
        ws = [weights(x.size, k) for k in range(PROJECTIONS)]
        out["floats"][name] = {"shape": list(np.shape(value)),
                               "projections": [exact_dot(w, x) for w in ws],
                               "weight_l1": [math.fsum(np.abs(w).tolist()) for w in ws]}
    return out


def fingerprint_mismatches(ours: dict, stored: dict) -> list:
    """Every way ``ours`` differs from ``stored`` beyond rounding: [] when they agree. The length scale and
    so the tolerance are the stored ones."""
    delta = RELATIVE_TOLERANCE * stored["length"]
    bad = []
    if sorted(ours["exact"]) != sorted(stored["exact"]) or sorted(ours["floats"]) != sorted(stored["floats"]):
        return [("names", sorted(ours["exact"]) + sorted(ours["floats"]),
                 sorted(stored["exact"]) + sorted(stored["floats"]))]
    for name, digest in stored["exact"].items():
        if ours["exact"][name] != digest:
            bad.append((name, "exact part differs"))
    for name, s in stored["floats"].items():
        o = ours["floats"][name]
        if o["shape"] != s["shape"]:
            bad.append((name, "shape", o["shape"], s["shape"]))
            continue
        for k, (p, q, l1) in enumerate(zip(o["projections"], s["projections"], s["weight_l1"])):
            limit = l1 * delta + math.ulp(max(abs(p), abs(q)))
            if abs(p - q) > limit:
                bad.append((name, k, abs(p - q), limit))
    return bad


def read_fingerprints(path: Path) -> dict:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_fingerprints(path: Path, fingerprints: dict) -> None:
    Path(path).write_text(json.dumps(fingerprints, indent=1, sort_keys=True) + "\n", encoding="utf-8")


# ----------------------------------------------------------------------------- stored 3D meshes

def save_mesh3d(path: Path, mesh) -> None:
    """Write a galerkin Mesh3D's arrays (nodes, tets, regions, names, tagged faces, boundary node sets)."""
    if mesh.interfaces or mesh.interface_names:
        raise ValueError("meshes with interfaces are not stored by this helper")
    arrays = {"nodes": np.asarray(mesh.nodes, dtype="<f8"), "tets": np.asarray(mesh.tets, dtype="<i8")}
    if mesh.regions is not None:
        arrays["regions"] = np.asarray(mesh.regions, dtype="<i8")
        arrays["region_names"] = np.asarray(mesh.region_names, dtype=str)
    for name, faces in mesh.tagged_faces.items():
        arrays[f"tagged_faces/{name}"] = np.asarray(faces, dtype="<i8")
    for name, ids in mesh.boundary.items():
        arrays[f"boundary/{name}"] = np.asarray(ids, dtype="<i8")
    np.savez_compressed(path, **arrays)


def load_mesh3d(path: Path):
    from galerkin.mesh3d import Mesh3D
    with np.load(path, allow_pickle=False) as z:
        a = {name: z[name] for name in z.files}
    tagged = {k.split("/", 1)[1]: v for k, v in a.items() if k.startswith("tagged_faces/")}
    boundary = {k.split("/", 1)[1]: v for k, v in a.items() if k.startswith("boundary/")}
    return Mesh3D(a["nodes"], a["tets"], boundary=boundary, regions=a.get("regions"),
                  region_names=a["region_names"].tolist() if "region_names" in a else None,
                  tagged_faces=tagged)


def mesh3d_sha256(mesh) -> str:
    """SHA-256 of nodes (<f8) then tetrahedra (<i8): the registered pin of the Gmsh test meshes."""
    return hashlib.sha256(np.ascontiguousarray(mesh.nodes, dtype="<f8").tobytes()
                          + np.ascontiguousarray(mesh.tets, dtype="<i8").tobytes()).hexdigest()


def registered_mesh3d(build, sha256: str, stored: Path, record_property=None, label="mesh"):
    """The registered mesh to solve on.

    Linux: ``build()`` must hash to ``sha256`` (the registered pin, unchanged) and equal the stored file array
    for array; that mesh is returned. macOS and Windows: the stored file must hash to ``sha256``; it is
    returned, so the test solves on the registered (Linux) mesh. The platform's own mesh is still built and its
    node and tetrahedron counts are recorded with ``record_property`` (reported, not asserted)."""
    if ON_LINUX:
        mesh = build()
        assert mesh3d_sha256(mesh) == sha256
        assert same_mesh3d(mesh, load_mesh3d(stored)), f"{stored.name} differs from the generated {label}"
        return mesh
    mesh = load_mesh3d(stored)
    assert mesh3d_sha256(mesh) == sha256, f"{stored.name} does not hash to the registered {label}"
    own = build()
    if record_property is not None:
        record_property(f"{label}_platform_gmsh_mesh",
                        json.dumps({"nodes": int(len(own.nodes)), "tets": int(len(own.tets)),
                                    "same_as_registered": mesh3d_sha256(own) == sha256}))
    return mesh


def same_mesh3d(a, b) -> bool:
    """Every stored array of two Mesh3D equal (bit for bit)."""
    def parts(m):
        out = {"nodes": np.asarray(m.nodes), "tets": np.asarray(m.tets)}
        if m.regions is not None:
            out["regions"] = np.asarray(m.regions)
            out["region_names"] = np.asarray(m.region_names, dtype=str)
        out.update({f"t/{k}": np.asarray(v) for k, v in m.tagged_faces.items()})
        out.update({f"b/{k}": np.asarray(v) for k, v in m.boundary.items()})
        return out
    pa, pb = parts(a), parts(b)
    return sorted(pa) == sorted(pb) and all(pa[k].shape == pb[k].shape and np.array_equal(pa[k], pb[k])
                                            for k in pa)
