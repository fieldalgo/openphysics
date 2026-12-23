# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Tighten a bolt through two plates, lock it, load the joint and check that it has not opened.

The model has no contact: the plates stay joined on their common face whatever the load. Reading that face is part of
the analysis. Compression everywhere means the answer holds; tension anywhere means a real joint would open there.
"""
import numpy as np

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.structural_connections3d import PretensionSection, RigidLink, solve_connected_elasticity_3d

MM = 1e-3
PLATE, HOLE, WASHER, THICKNESS, SHANK = 30 * MM, 10 * MM, 20 * MM, 10 * MM, 9 * MM
STEEL = dict(youngs_modulus=210e9, poisson_ratio=0.3)


def plate(prefix, bottom):
    """A square plate with a square hole; ``seat`` is the washer's ring on the outer face, ``joint`` the common face."""
    box = box_mesh(PLATE, PLATE, THICKNESS, 12, 12, 4)
    centre = box.nodes[box.tets].mean(axis=1) - PLATE / 2
    tets = box.tets[np.max(np.abs(centre[:, :2]), axis=1) > HOLE / 2]
    used, tets = np.unique(tets, return_inverse=True)
    nodes, tets = box.nodes[used] - [PLATE / 2, PLATE / 2, 0], tets.reshape(-1, 4)
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    middle = nodes[faces].mean(axis=1)
    outer, joint = (0, THICKNESS) if prefix == "lower" else (THICKNESS, 0)
    on_outer, on_joint = np.isclose(middle[:, 2], outer), np.isclose(middle[:, 2], joint)
    reach = np.max(np.abs(middle[:, :2]), axis=1)
    groups = {"seat": on_outer & (reach < WASHER / 2), "face": on_outer & (reach > WASHER / 2), "joint": on_joint,
              "side": ~on_outer & ~on_joint & np.isclose(reach, PLATE / 2),
              "hole": ~on_outer & ~on_joint & np.isclose(reach, HOLE / 2)}
    return nodes + [0, 0, bottom], tets, {f"{prefix}_{name}": faces[mask] for name, mask in groups.items()}


def shank(prefix, bottom):
    """Half of the bolt's shank, cut at the joint plane."""
    box = box_mesh(SHANK, SHANK, THICKNESS, 3, 3, 4)
    return (box.nodes + [-SHANK / 2, -SHANK / 2, bottom], box.tets,
            {f"{prefix}_{tag}": faces for tag, faces in box.tagged_faces.items()})


def assembly():
    nodes, tets, regions, tags, start = [], [], [], {}, 0
    parts = {"lower": plate("lower", 0), "upper": plate("upper", THICKNESS), "bolt_low": shank("bolt_low", 0),
             "bolt_high": shank("bolt_high", THICKNESS)}
    for i, (x, t, faces) in enumerate(parts.values()):
        nodes.append(x)
        tets.append(t + start)
        regions.append(np.full(len(t), i))
        tags.update({tag: f + start for tag, f in faces.items()})
        start += len(x)
    return Mesh3D(np.vstack(nodes), np.vstack(tets), regions=np.concatenate(regions), region_names=list(parts),
                  tagged_faces=tags)


def joint_state(mesh, result):
    """Normal force on the joint (negative pushes the plates together) and the largest normal stress on it."""
    force = result.bond_resultant("lower_joint", position=(0, 0, THICKNESS)).normal_force
    touching = np.isin(mesh.tets, np.unique(mesh.tagged_faces["lower_joint"])).sum(axis=1) == 3
    return force, result.stress[touching, 2, 2].max()


def main():
    mesh = assembly()
    side = np.unique(mesh.tagged_faces["lower_side"])
    side = side[mesh.nodes[side, 2] < THICKNESS / 2]        # clear of the joint, whose stress is read below
    common = dict(
        prescribed_displacement={(int(node), axis): 0.0 for node in side for axis in range(3)},
        bonded_interfaces=[("lower_joint", "upper_joint")],
        links={"nut": RigidLink(("bolt_low_z0", "lower_seat"), position=(0, 0, 0)),
               "head": RigidLink(("bolt_high_z1", "upper_seat"), position=(0, 0, 2 * THICKNESS))}, **STEEL)
    cut = ("bolt_low_z1", "bolt_high_z0")
    preload = 20e3
    tightened = solve_connected_elasticity_3d(
        mesh, pretension_sections={"bolt": PretensionSection(cut, axial_force=preload)}, **common)
    adjustment = tightened.pretension_sections["bolt"].adjustment
    print(f"tightened by {adjustment * 1e6:.2f} um for {preload / 1e3:.0f} kN")
    states = []
    area = 4 * PLATE * THICKNESS
    for load in (0.0, 400.0, 5e3):                                  # N, pulling the upper plate off by its sides
        result = solve_connected_elasticity_3d(
            mesh, pretension_sections={"bolt": PretensionSection(cut, adjustment=adjustment)},
            traction={"upper_side": (0, 0, load / area)}, **common)
        bolt = result.pretension_sections["bolt"].axial_force
        force, tension = joint_state(mesh, result)
        opens = tension > 0
        states.append((load, bolt, force, tension, opens))
        print(f"load {load / 1e3:4.1f} kN: bolt {bolt / 1e3:6.2f} kN, joint {force / 1e3:7.2f} kN, "
              f"largest joint stress {tension / 1e6:7.2f} MPa -> {'OPENS: not valid without contact' if opens else 'closed'}")
    return adjustment, states


if __name__ == "__main__":
    main()
