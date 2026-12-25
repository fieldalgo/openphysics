# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Meshes, files and documents of ``geometry.mesh_file`` for its tests: a bar of two materials and a sector of a wheel."""

import json
import math
from pathlib import Path

import numpy as np
from galerkin.mesh3d import Mesh3D, box_mesh
from meshine import TetMesh
from meshine.mesh3d import interface_faces
from simcase import Document, mesh_formats

ENDING = {"abaqus": "inp", "nastran": "nas", "exodus": "exo", "gmsh": "msh"}
METRE = {"m": 1.0, "mm": 1e-3, "um": 1e-6}
STEEL = {"youngs_modulus": "200 GPa", "poisson_ratio": 0.3, "mass_density": "7850 kg/m^3", "thermal_conductivity": "50 W/(m K)"}
SOFT = {"youngs_modulus": "70 GPa", "poisson_ratio": 0.33, "mass_density": "2700 kg/m^3", "thermal_conductivity": "160 W/(m K)"}
COUNT = 8
KINDS = ("mechanics.elasticity3d", "mechanics.modes3d", "thermal.steady3d", "mechanics.cyclic_modes3d", "mechanics.cyclic_elasticity3d")


def assembled(nodes, tets, regions, names, faces, keep=None):
    """A ``Mesh3D`` in the file's unit, its tetrahedra ordered by region as the writers order them."""
    order = np.argsort(regions, kind="stable")
    return Mesh3D(np.asarray(nodes, dtype=float), np.asarray(tets)[order], regions=np.asarray(regions)[order], region_names=list(names),
                  tagged_faces={k: np.asarray(v) for k, v in faces.items() if keep is None or k in keep})


def bar(size=(100.0, 20.0, 10.0), cells=(6, 2, 2)):
    m = box_mesh(*size, *cells)
    return assembled(m.nodes, m.tets, m.nodes[m.tets].mean(axis=1)[:, 0] > size[0] / 2, ("LEFT", "RIGHT"), m.tagged_faces)


def sector(cells=(4, 3, 2), axis=(0.0, 0.0, 1.0), twist=0.3):
    """An eighth of a ring with radii 30 and 60 and height 8, the inner half LEFT; the cuts lean by ``twist`` over the height."""
    m = box_mesh(1.0, 1.0, 1.0, *cells)
    r, t, z = 30 + 30 * m.nodes[:, 0], 2 * math.pi / COUNT * m.nodes[:, 1] + twist * m.nodes[:, 2], 8 * m.nodes[:, 2]
    nodes = np.stack([r * np.cos(t), r * np.sin(t), z], axis=1)
    if axis != (0.0, 0.0, 1.0):
        w = np.asarray(axis) / np.linalg.norm(axis)
        u = np.cross(w, [1.0, 0.0, 0.0])
        u /= np.linalg.norm(u)
        nodes = nodes @ np.stack([u, np.cross(w, u), w])
    names = {"x0": "BORE", "x1": "RIM", "y0": "LOW", "y1": "HIGH", "z0": "FOOT", "z1": "TOP"}
    return assembled(nodes, m.tets, m.nodes[m.tets].mean(axis=1)[:, 0] > 0.5, ("LEFT", "RIGHT"), {names[k]: v for k, v in m.tagged_faces.items()})


def as_tetmesh(mesh):
    t = TetMesh(nodes=mesh.nodes, tetrahedra=np.asarray(mesh.tets, dtype=np.int64), regions=np.asarray(mesh.regions, dtype=np.int64),
                region_names=list(mesh.region_names), boundary_faces={k: np.asarray(v, dtype=np.int64) for k, v in mesh.tagged_faces.items()})
    t.interfaces = interface_faces(t)
    return t


def gmsh_text(mesh):
    """The mesh in Gmsh format 2.2, a physical group for every region and face; ``galerkin.write_msh`` writes no regions."""
    faces, regions = list(mesh.tagged_faces), list(mesh.region_names)
    groups = [f'2 {i + 1} "{n}"' for i, n in enumerate(faces)] + [f'3 {len(faces) + i + 1} "{n}"' for i, n in enumerate(regions)]
    rows = [(2, i + 1, f) for i, n in enumerate(faces) for f in mesh.tagged_faces[n]]
    rows += [(4, len(faces) + 1 + int(r), t) for r, t in zip(mesh.regions, mesh.tets)]
    elements = [f"{i + 1} {kind} 2 {tag} {tag} " + " ".join(str(int(n) + 1) for n in row) for i, (kind, tag, row) in enumerate(rows)]
    nodes = [f"{i + 1} " + " ".join(repr(float(v)) for v in x) for i, x in enumerate(mesh.nodes)]
    return "\n".join(["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(groups)), *groups, "$EndPhysicalNames", "$Nodes", str(len(nodes)), *nodes,
                      "$EndNodes", "$Elements", str(len(elements)), *elements, "$EndElements", ""])


def write(mesh, folder, form, stem="part"):
    """The file of ``mesh`` in ``form``; its name."""
    path = Path(folder) / f"{stem}.{ENDING[form]}"
    path.unlink(missing_ok=True)
    if form == "gmsh":
        path.write_text(gmsh_text(mesh), encoding="ascii")
    else:
        getattr(mesh_formats, f"write_{form}")(as_tetmesh(mesh), path)
    return path.name


def physics(kind):
    wheel = {"sector_count": COUNT, "rotation_axis": [0, 0, 1], "position": ["0 mm", "0 mm", "0 mm"], "supports": {"BORE": "fixed"}}
    return {
        "mechanics.elasticity3d": {"supports": {"x0": "fixed"}, "traction": {"x1": ["1 MPa", "0 Pa", "0.1 MPa"]}},
        "mechanics.modes3d": {"supports": {"x0": "fixed"}, "mode_count": 3, "element_order": 2},
        "thermal.steady3d": {"prescribed_temperature": {"x0": "300 K"}, "convection": {"x1": {"heat_transfer_coefficient": "50 W/(m^2 K)", "ambient_temperature": "400 K"}}},
        "mechanics.cyclic_modes3d": {**wheel, "mode_count": 2, "harmonic_indices": [0, 1], "angular_velocity": "500 rad/s", "element_order": 1},
        "mechanics.cyclic_elasticity3d": {**wheel, "angular_velocity": "500 rad/s", "element_order": 1},
    }[kind]


def tree(name, form="abaqus", kind="mechanics.elasticity3d", unit="mm", **block):
    given = {"path": name, "format": form, "length_unit": unit, "regions": {"LEFT": "steel", "RIGHT": "soft"}, **block}
    if "cyclic" in kind:
        given.setdefault("cut_faces", ["LOW", "HIGH"])
    return {"openphysics": "0.3", "name": "mesh file", "geometry": {"mesh_file": given}, "materials": {"steel": STEEL, "soft": SOFT},
            "physics": {"part": {"type": kind, **physics(kind)}}}


def saved(folder, data, name="model.json"):
    path = Path(folder) / name
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


def loaded(folder, data):
    return Document.load(saved(folder, data))


def numbers(result):
    """Every number array of a result."""
    return {k: np.asarray(v) for k, v in result.arrays().items() if np.asarray(v).dtype.kind in "fiuc"}
