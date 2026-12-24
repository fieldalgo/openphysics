# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Record fixtures of Studio's transient magnetics (2D) on stored meshes (amendment A4).

A fixture is the route's record (``magnetics2d_runs.record_of``) of a document solved on a stored mesh through the
public simcase API, with the field maps of its last kept instant only: ``kept`` is that one instant and
``kept_all`` the record's kept-instant list (A3.1), compared exactly. Meshes are stored as npz (a machine's rotor and
stator separately), so a mesher's result on another platform does not change the comparison.

The machines' stored meshes are cut along one diagonal direction, the default until 2026-12-23, so their documents say
``cell_diagonals: "one_direction"``. That also keeps their torques comparable: with alternating diagonals (m1') and the
end of (m3') have no torque but rounding noise, which differs between BLAS kernels by more than any relative gate.

    python tests/simcase/studio_magnetics2d_fixtures.py --write     # once, under OPENBLAS_CORETYPE=SkylakeX
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "studio_session_fixtures"
DOCUMENTS = FIXTURES / "magnetics2d-documents.json"
CASES = {"e1": ("busbar", "em.transient_eddy2d"), "e2": ("coil", "em.transient_eddy2d"),
         "m1": ("slotless", "em.rotating_machine2d"), "m3": ("cogging", "em.rotating_machine_static2d")}


def documents() -> dict:
    docs = json.loads(DOCUMENTS.read_text(encoding="utf-8"))
    for name in ("m1", "m3"):
        docs[name]["geometry"]["machine"]["cell_diagonals"] = "one_direction"
    for side in ("rotor", "stator"):           # m3's stored mesh has the radial divisions of the example until 2026-12-24
        for layer in docs["m3"]["geometry"]["machine"][side]["layers"]:
            layer["radial_divisions"] //= 4
    return docs


def mesh_path(name, part=None) -> Path:
    stem = CASES[name][0]
    return FIXTURES / (f"magnetics2d-{stem}-mesh.npz" if part is None else f"magnetics2d-{stem}-{part}-mesh.npz")


def record_path(name) -> Path:
    return FIXTURES / f"magnetics2d-{CASES[name][0]}-run-record.json"


def save_mesh(path, mesh, extra=None) -> None:
    arrays = {"nodes": np.asarray(mesh.nodes, float), "triangles": np.asarray(mesh.triangles, np.int64),
              "regions": np.asarray(mesh.regions, np.int64),
              "region_names": np.array(json.dumps(list(mesh.region_names)))}
    for group in ("boundary", "boundary_edges", "provenance_edges", "selection_edges"):
        table = getattr(mesh, group, None)
        arrays[f"{group}__keys"] = np.array(json.dumps(None if table is None else list(table)))
        for i, (k, v) in enumerate((table or {}).items()):
            arrays[f"{group}__{i}"] = np.asarray(v, np.int64)
    curves = getattr(mesh, "boundary_curves", None)
    arrays["boundary_curves"] = np.array(json.dumps(None if curves is None else
                                                    {k: [list(map(float, c)), float(r)] for k, (c, r) in curves.items()}))
    arrays["extra"] = np.array(json.dumps(extra))
    np.savez_compressed(path, **arrays)


def load_mesh(path):
    from galerkin.mesh import Mesh
    z = np.load(path)

    def table(group):
        keys = json.loads(str(z[f"{group}__keys"]))
        return None if keys is None else {k: z[f"{group}__{i}"] for i, k in enumerate(keys)}
    curves = json.loads(str(z["boundary_curves"]))
    mesh = Mesh(z["nodes"], z["triangles"], table("boundary") or {}, table("boundary_edges"), z["regions"],
                json.loads(str(z["region_names"])), provenance_edges=table("provenance_edges"),
                selection_edges=table("selection_edges"),
                boundary_curves=None if curves is None else {k: (tuple(c), r) for k, (c, r) in curves.items()})
    return mesh, json.loads(str(z["extra"]))


def write_mesh(name, doc) -> None:
    import simcase
    if CASES[name][1] == "em.transient_eddy2d":
        mesh, region_materials = simcase.transient_eddy2d_mesh(doc)
        save_mesh(mesh_path(name), mesh, region_materials)
    else:
        rotor, stator = simcase.machine_meshes(doc)
        save_mesh(mesh_path(name, "rotor"), rotor)
        save_mesh(mesh_path(name, "stator"), stator)


def solve_on_stored(name, doc):
    import simcase
    if CASES[name][1] == "em.transient_eddy2d":
        mesh, region_materials = load_mesh(mesh_path(name))
        return simcase.solve_transient_eddy2d(doc, (mesh, region_materials))
    rotor, _ = load_mesh(mesh_path(name, "rotor"))
    stator, _ = load_mesh(mesh_path(name, "stator"))
    return simcase.solve_rotating_machine2d(doc, (rotor, stator))


def fresh_record(name) -> dict:
    """The fixture's record as the route writes it today, on the stored mesh, trimmed as A4 says."""
    from simcase.studio import magnetics2d_runs as m
    doc = documents()[name]
    result = solve_on_stored(name, doc)
    record = m.record_of(f"m2d-fixture-{name}", doc, result, CASES[name][1])
    last = record["kept"][-1]
    record["kept_all"] = record["kept"]
    record["kept"] = [last]
    record["frames"] = {k: [v[-1]] for k, v in record["frames"].items()}
    return json.loads(json.dumps(record, default=str))


def main(argv) -> int:
    if argv != ["--write"]:
        print(__doc__)
        return 2
    for name in CASES:
        write_mesh(name, documents()[name])
        record_path(name).write_text(json.dumps(fresh_record(name), separators=(",", ":")) + "\n", encoding="utf-8")
        print(name, record_path(name).stat().st_size)
    return 0


if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    raise SystemExit(main(sys.argv[1:]))
