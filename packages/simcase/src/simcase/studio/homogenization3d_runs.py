# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The Studio 3D run of a periodic cell: what ``heat3d_runs`` adds for a ``mechanics.homogenization3d`` document, and what
``homogenization3d_heat_runs`` (``thermal.homogenization3d``) shares with it.

The kind's answers module (``run_kinds.RunKind.answers``). It has no temperature (``HEAT = False``) and a menu of load cases
(``MODES = True``): the unit strains, and the free cell heated by 1 K when the materials give their expansion.

- Reading and the check on a kept mesh: the engine's reader and ``simcase.check_homogenization3d``, in the engine's words,
  and Studio's bound ``MAXIMUM_UNKNOWNS``.
- Solving: ``simcase.solve_homogenization3d`` in the transient heat run's child (``heat3d_transient.child``), which Cancel
  ends; ``write`` and ``held_from`` are this kind's files.
- The view draws the part of the cell the document draws: of a mirrored cell the octant, whose nodes and tetrahedra come
  first in the full cell's mesh (``galerkin.homogenization.mirror_octant_cell``). The tensors are the full cell's.
- Fields: ``displacement_magnitude`` per node, of the periodic fluctuation, and ``von_mises_stress`` per tetrahedron, for a
  strain of 1 (or 1 K).
- Values: the engine summary's tensors, regions and cell; ``result_sha256``, the SHA-256 of every result array.
- ``material``: the run as a material of another document (``simcase.homogenized_material``), for ``material_api``.
- The record (``mechanics-homogenization3d-run-v1``) keeps every case's fields at the surface: ``case_node_fields``
  (cases x surface nodes) and ``case_triangle_fields`` (cases x triangles).
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import simcase
from simcase import DocumentError, mesh3d_from_arrays

from . import heat3d_transient, wave3d_common as w
from .joule3d_runs import triangle_tetrahedra  # noqa: F401  (the same surface triangle -> tetrahedron map)

PHYSICS = "mechanics.homogenization3d"
RECORD = "mechanics-homogenization3d-run-v1"
HEAT = False
MODES = True
ERROR_PATH = True
FIELDS = {"von_mises_stress": ("triangles", "Pa", "von_mises_stress_Pa"),
          "displacement_magnitude": ("nodes", "m", "displacement_magnitude_m")}
DEFAULT_FIELD = "von_mises_stress"
RECORD_FIELDS = ()
NO_CSV = "field: {field} has no CSV column"
UNKNOWN_FIELD = "field: von_mises_stress or displacement_magnitude"
NO_TEMPERATURE = "a homogenization run has no temperature"
MODE_WORDS = "case: 1 to {count}"
EXPORTS = ()
NO_SUCH_EXPORT = "no such export: cut.csv, surface.csv or run.json"
#: Studio's bound on the full cell's solver unknowns (the engine's is ``simcase.homogenization.MAXIMUM_UNKNOWNS``): of 10,125,
#: 20,577, 41,472 and 81,000 unknowns, the largest solved within 120 s and 2 GB (rule fixed before measuring, 2026-12-23):
#: 4 s and 0.4 GB, 22 s and 0.9 GB; 165 s and 3.0 GB for the third, so the fourth was not finished
MAXIMUM_UNKNOWNS = 20_577
OVER = ("mesh.element_size: the full cell has {count:,} unknowns; Studio solves at most {limit:,}. Use a larger "
        "mesh.element_size, or run the document with simcase and take its two result files under Materials")
#: the case of the free cell heated by 1 K, after the unit strains
FREE = "1 K"
#: summary keys the values repeat
VALUES = ("component_order", "elasticity_tensor", "linear_expansion_coefficient", "thermal_conductivity",
          "thermal_conductivity_component_order", "relative_asymmetry", "cell", "cell_size", "regions")

read = w.read
studio_words = w.studio_words


# ----------------------------------------------------------------------------- before the solve

def check(doc, mesh) -> None:
    """The engine's check on a mesh, then Studio's bound; nothing is solved."""
    count = simcase.check_homogenization3d(doc, mesh)
    if count > MAXIMUM_UNKNOWNS:
        raise DocumentError(OVER.format(count=count, limit=MAXIMUM_UNKNOWNS), path="mesh.element_size", code="E-MESH-COUNT")


def check_on_mesh(doc: dict, mesh, refused) -> None:
    w.check_with(check, doc, mesh, refused)


def solve(doc, mesh, verbose=False):
    """The kind's solver in the child."""
    check(doc, mesh)
    return simcase.solve_homogenization3d(doc, mesh, verbose=verbose)


def size_refusal(doc: dict, nodes: int) -> str | None:
    """None: ``solve`` refuses in the child, where the full cell's mesh is known."""
    return None


# ----------------------------------------------------------------------------- the child's files

@dataclass
class Held:
    """A finished run on the server: the component's mesh (metres), per case the fluctuation at its nodes (``node``) and the
    microscopic flux or stress in its tetrahedra (``tet``), the case names, the engine summary and the digests."""
    mesh: object = field(repr=False)
    node: np.ndarray = field(repr=False)
    tet: np.ndarray = field(repr=False)
    cases: list
    summary: dict = field(repr=False)
    digests: dict = field(repr=False)
    tensors: dict = field(repr=False)

    @property
    def doc(self):
        """What ``run_warnings`` reads."""
        return SimpleNamespace(diagnostics=[SimpleNamespace(as_dict=lambda d=d: d) for d in self.summary["diagnostics"]])

    @property
    def time(self) -> np.ndarray:                       # the menu's length, for ``Heat3DRuns._hold``
        return np.arange(len(self.cases), dtype=float)

    @property
    def nbytes(self) -> int:
        return int(self.node.nbytes + self.tet.nbytes + np.asarray(self.mesh.nodes).nbytes + np.asarray(self.mesh.tets).nbytes)


def cases_of(result) -> tuple[np.ndarray, np.ndarray, list]:
    """The full cell's fields per case: (cases, N, 3), (cases, T, 6) and the case names."""
    node, tet, names = result.solution.displacement, result.solution.stress, list(result.summary()["component_order"])
    if result.expansion is not None:
        node = np.concatenate([node, result.expansion.displacement[None]])
        tet = np.concatenate([tet, result.expansion.stress[None]])
        names.append(FREE)
    return node, tet, names


def write(out: Path, result) -> None:
    write_cell(out, result, *cases_of(result))


def write_cell(out: Path, result, node, tet, names) -> None:
    arrays = result.arrays()
    tets = np.asarray(result.mesh.tets)
    drawn = len(tets) // (1 if result.summary()["cell"] == "whole" else 8)
    nodes = int(tets[:drawn].max()) + 1
    small = {k: v for k, v in arrays.items() if k in ("elasticity_tensor", "thermal_conductivity",
                                                      "linear_expansion_coefficient")}
    digests = {k: hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest() for k, v in sorted(arrays.items())}
    heat3d_transient.write_arrays(out, {"node": node[:, :nodes], "tet": tet[:, :drawn], **small},
                                  {"summary": result.summary(), "result_sha256": digests, "cases": names,
                                   "tensors": sorted(small)})


def held_from(workdir: str, mesh_arrays: dict, doc: dict, component: str) -> Held:
    out = Path(workdir)
    written = json.loads((out / heat3d_transient.SUMMARY).read_text(encoding="utf-8"))
    arrays = {name: np.load(out / f"{name}.npy", allow_pickle=False) for name in ("node", "tet", *written["tensors"])}
    mesh = mesh3d_from_arrays(mesh_arrays, doc, component)
    mesh = getattr(mesh, "mesh", mesh)
    if arrays["node"].shape[1] != mesh.num_nodes or arrays["tet"].shape[1] != mesh.num_tets:
        raise ValueError("the cell's fields are not on the drawn mesh")
    return Held(mesh, arrays["node"], arrays["tet"], written["cases"], written["summary"], written["result_sha256"],
                {name: arrays[name] for name in written["tensors"]})


class _Cell:
    """A held run as ``simcase.homogenized_material`` reads a result."""

    def __init__(self, held: Held):
        t = held.tensors
        self.kind = held.summary["physics_type"]
        self.tensor = t["elasticity_tensor"] if "elasticity_tensor" in t else t["thermal_conductivity"]
        self.expansion = SimpleNamespace(linear_expansion_coefficient=t.get("linear_expansion_coefficient"))
        self.conductivity = SimpleNamespace(thermal_conductivity=t.get("thermal_conductivity"))
        self._summary = held.summary

    def summary(self) -> dict:
        return self._summary


def material(result: Held):
    """The run's ``simcase.HomogenizedMaterial``, or ``HomogenizedMaterialError`` in the command line's words."""
    return simcase.homogenized_material(_Cell(result))


# ----------------------------------------------------------------------------- answers for a case

class CaseView:
    """One menu entry of a held run: the mesh and the entry (``mode``, 1-based)."""

    def __init__(self, held: Held, entry: int):
        self.held, self.mesh, self.mode = held, held.mesh, entry
        self.name = held.cases[entry - 1]
        self.node, self.tet = held.node[entry - 1], held.tet[entry - 1]


def at_mode(result: Held, value) -> CaseView:
    return CaseView(result, w.entry_of(len(result.cases), value, MODE_WORDS))


def von_mises(stress) -> np.ndarray:
    xx, yy, zz, yz, xz, xy = np.moveaxis(np.asarray(stress, dtype=np.float64), -1, 0)
    return np.sqrt(((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) / 2 + 3 * (yz ** 2 + xz ** 2 + xy ** 2))


def node_values(view: CaseView, name: str) -> np.ndarray:
    if name == "displacement_magnitude":
        return np.linalg.norm(view.node, axis=1)
    raise KeyError(name)


def tet_values(view: CaseView, name: str) -> np.ndarray:
    if name == "von_mises_stress":
        return von_mises(view.tet)
    raise KeyError(name)


def probe_values(view: CaseView, mesh, found) -> dict:
    """The case, the fluctuation and the stress at the point."""
    u = found.barycentric @ view.node[np.asarray(mesh.tets)[found.tetrahedron]]
    stress = view.tet[found.tetrahedron]
    return {"case_index": view.mode, "case": view.name, "displacement": {"value": [float(v) for v in u], "unit": "m"},
            "displacement_magnitude": w.quantity(np.linalg.norm(u), "m"),
            "von_mises_stress": w.quantity(von_mises(stress), "Pa"),
            "stress": {"value": dict(zip(view.held.summary["component_order"], map(float, stress))), "unit": "Pa"}}


def values(result: Held, run, base: dict, mesh: dict) -> dict:
    s = result.summary
    return {**base, "physics_type": s["physics_type"],
            "cases": [{"index": k + 1, "name": name} for k, name in enumerate(result.cases)],
            **{k: s[k] for k in VALUES if k in s}, "cell_mesh": s["mesh"], "result_sha256": result.digests, "mesh": mesh}


def record_cases(result: Held, kept, tri_tets, node_field, tet_field, node_of, tet_of, units) -> tuple[dict, dict]:
    used = np.asarray(kept.surface["surface_nodes"], dtype=np.int64)
    views = [CaseView(result, k + 1) for k in range(len(result.cases))]
    arrays = {"case_node_fields": np.asarray([node_of(v, node_field)[used] for v in views]),
              "case_triangle_fields": np.asarray([tet_of(v, tet_field)[tri_tets] for v in views])}
    extra = {"case_node_field": node_field, "case_triangle_field": tet_field}
    for name, packed in ((node_field, "case_node_fields"), (tet_field, "case_triangle_fields")):
        per = [w.ranges(name, row, units[name][1]) for row in arrays[packed]]
        for end in ("min", "max"):
            extra[f"{name}_{end}"] = {"values": [r[f"{name}_{end}"]["value"] for r in per], "unit": units[name][1]}
    return {k: v.astype(np.float32) for k, v in arrays.items()}, extra


def record_menu(result: Held, kept, tri_tets) -> tuple[dict, dict]:
    return record_cases(result, kept, tri_tets, "displacement_magnitude", "von_mises_stress", node_values, tet_values, FIELDS)


def header_lines(view: CaseView) -> list[str]:
    return [f"# case: {view.name} (case {view.mode})"]


def field_of(value) -> str:
    if value is None:
        return DEFAULT_FIELD
    if value not in FIELDS:
        raise ValueError(UNKNOWN_FIELD)
    return value
