# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Contact, plasticity and large-deformation documents as the 3D screen writes them (the one physics entry at
``physics.solid``), for the run record fixtures of the screen's checks
(studio_session_fixtures/model3d-contact-run-record.json, model3d-plasticity-run-record.json and
model3d-hyperelasticity-run-record.json; test_studio_nonlinear3d_fixtures.py checks they are the route's records).

Each is a shipped example's geometry and material with one fixed face and an asymmetric load, so that no
reaction is zero by symmetry and the largest displacement and stress lie at one node and one tetrahedron
(post hoc: the shipped examples themselves load a homogeneous or symmetric body, where the location of a
maximum is a tie the BLAS kernel's rounding decides)."""
import json
from pathlib import Path

EXAMPLES = Path(__file__).resolve().parents[2] / "examples" / "simcase"


def _solid(name: str, entry: dict) -> dict:
    data = json.loads((EXAMPLES / f"{name}.json").read_text(encoding="utf-8"))
    data["physics"] = {"solid": entry}
    return data


def contact_card() -> dict:
    """A rigid sphere pressed off centre into a block fixed at z0."""
    return _solid("contact_sphere_on_block", {
        "type": "mechanics.contact3d", "supports": {"z0": "fixed"},
        "contact": {"ball": {"slave": "z1", "rigid_sphere": {"center": ["1.3 mm", "1.7 mm", "54 mm"],
                                                             "radius": "50 mm",
                                                             "displacement": ["0 mm", "0 mm", "-0.02 mm"]}}}})


def plasticity_card() -> dict:
    """The steel bar fixed at x0, a traction with bending on x1, loaded past yield and partly unloaded."""
    return _solid("plasticity_bar_cycle", {
        "type": "mechanics.plasticity3d", "supports": {"left": "fixed"},
        "traction": {"right": ["150 MPa", "5 MPa", "2 MPa"]},
        "load_factors": {"values": [0.5, 1, 1.5, 0.75]}})


def hyperelasticity_card() -> dict:
    """The rubber block fixed at x0, a dead traction on x1 (5 steps, element_order 2)."""
    return _solid("hyperelastic_block_stretch", {
        "type": "mechanics.hyperelasticity3d", "supports": {"left": "fixed"},
        "traction": {"right": ["0.4 MPa", "0.03 MPa", "0.01 MPa"]}, "load_steps": 5, "element_order": 2})


# ----------------------------------------------------------------------------- stored meshes (post hoc, 2026-12-19)
# The 3D mesher does not build the same tetrahedra on every platform (macOS arm64 differs from Linux and
# Windows), so a record made from a fresh mesh cannot be compared across them. Each fixture's mesh is stored
# instead: the mesh job's own output files (``mesh3d_jobs.child``: the ARRAYS, summary.json and mesh.npz), made
# once on Linux. The test puts the stored mesh in the server's kept meshes through the job's own reader
# (``Mesh3DJobs._read``), so Run reuses it as it reuses any kept mesh, and only the solve runs on each platform.

def mesh_path(name: str) -> Path:
    """The stored mesh of a record fixture: ``model3d-<kind>-run-record.json`` -> ``model3d-<kind>-mesh.npz``."""
    return Path(__file__).parent / "studio_session_fixtures" / name.replace("-run-record.json", "-mesh.npz")


def write_mesh(doc: dict, path: Path) -> None:
    """Run the mesh job's child in this process and store its files in one ``.npz``."""
    import json as _json
    import tempfile

    import numpy as np
    from simcase.studio import mesh3d_jobs

    class Pipe:
        def __init__(self):
            self.messages = []

        def send(self, message):
            self.messages.append(message)

        def close(self):
            pass

    with tempfile.TemporaryDirectory() as tmp:
        pipe = Pipe()
        mesh3d_jobs.child(doc, None, tmp, pipe)
        assert pipe.messages[-1] == ("done", None), pipe.messages[-1]
        out = Path(tmp)
        stored = {f"job/{n}": np.load(out / f"{n}.npy", allow_pickle=False) for n in mesh3d_jobs.ARRAYS}
        with np.load(out / mesh3d_jobs.MESH, allow_pickle=False) as f:
            stored.update({f"mesh/{k}": f[k] for k in f.files})
        summary = _json.loads((out / mesh3d_jobs.SUMMARY).read_text(encoding="utf-8"))
        stored["summary"] = np.frombuffer(_json.dumps(summary, sort_keys=True).encode("utf-8"), dtype=np.uint8)
    np.savez_compressed(path, **stored)


def keep_stored_mesh(jobs, doc: dict, path: Path) -> None:
    """Put the stored mesh of ``doc`` in ``jobs``' kept meshes, read by the job's own reader."""
    import json as _json
    import tempfile
    from types import SimpleNamespace

    import numpy as np
    from simcase.studio import mesh3d_jobs

    component = mesh3d_jobs.estimate(doc, None)["component"]
    key = mesh3d_jobs.reuse_key(doc)
    with tempfile.TemporaryDirectory() as tmp, np.load(path, allow_pickle=False) as stored:
        out = Path(tmp)
        for n in mesh3d_jobs.ARRAYS:
            np.save(out / f"{n}.npy", stored[f"job/{n}"], allow_pickle=False)
        np.savez(out / mesh3d_jobs.MESH, **{k[5:]: stored[k] for k in stored.files if k.startswith("mesh/")})
        summary = _json.loads(bytes(stored["summary"]).decode("utf-8"))
        (out / mesh3d_jobs.SUMMARY).write_text(_json.dumps(summary), encoding="utf-8")
        kept = jobs._read(SimpleNamespace(tmpdir=tmp, doc=doc, component=component, key=key))
    with jobs.lock:
        jobs.kept[(component, key)] = kept
