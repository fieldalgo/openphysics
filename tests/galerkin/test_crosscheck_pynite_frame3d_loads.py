# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""X of the frame loads/springs pre-registration: galerkin.frame3d's loads inside members and nodal springs against
stored PyNite 3.3.0 values.

The record (reference_values/pynite/pynite_frame3d_loads_references.json) holds three frames solved by PyNite: the
T1 space frame with one base node on six springs and point forces, point moments and partial linear loads in global
axes; a portal with point and linear loads in local axes; a beam on two vertical springs. PyNite's members are
Euler-Bernoulli, so galerkin's sections take the stored A, Iy, Iz and J with a shear correction factor of 1e9.
Gate (registered): nodal displacements and rotations, rel <= 1e-9 (each scaled by its largest stored magnitude).
The local end forces are compared too, at the same bound (end moments on the scale of the largest end force times
the longest member, since they can all be zero). PyNite is not installed or imported here.
"""
from pathlib import Path

import numpy as np
import pytest

from galerkin.frame3d import Member, general_section, solve_frame_3d
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "pynite"
COMPONENT = {"X": 0, "Y": 1, "Z": 2}
DOF = {"DX": "ux", "DY": "uy", "DZ": "uz", "RX": "rx", "RY": "ry", "RZ": "rz"}


@pytest.fixture(scope="module")
def ref():
    return load_reference(HERE / "pynite_frame3d_loads_references.json")


def solve(ref, case):
    inp = ref.record["inputs"]
    c = inp["cases"][case]
    sections = {name: general_section(cross_section_area=s["A"], second_moment_of_area=(s["Iy"], s["Iz"]),
                                      torsion_constant=s["J"], shear_correction_factor=(1e9, 1e9))
                for name, s in inp["sections"].items()}
    members = [Member(m["start"], m["end"], section=sections[m["section"]], youngs_modulus=inp["youngs_modulus_Pa"],
                      shear_modulus=inp["shear_modulus_Pa"], orientation=tuple(m["orientation"]),
                      released=tuple(tuple(r) for r in m["released"])) for m in c["members"]]
    directions = {d for items in (*c["point_loads"].values(), *c["distributed_loads"].values()) for d in
                  [t[1] if len(t) == 3 else t[2] for t in items]}
    local = {d[1].islower() for d in directions}
    assert len(local) == 1, "one axes per case"
    axes = "local" if local.pop() else "global"
    point_forces, point_moments, line_loads = {}, {}, {}
    for k, items in c["point_loads"].items():
        for x, d, v in items:
            vec = np.zeros(3)
            vec[COMPONENT[d[1].upper()]] = v
            (point_forces if d[0] == "F" else point_moments).setdefault(int(k), []).append((x, vec))
    for k, items in c["distributed_loads"].items():
        for x1, x2, d, w1, w2 in items:
            q1, q2 = np.zeros(3), np.zeros(3)
            q1[COMPONENT[d[1].upper()]], q2[COMPONENT[d[1].upper()]] = w1, w2
            line_loads.setdefault(int(k), []).append((x1, x2, q1, q2))
    springs = {int(k): {DOF[d]: v for d, v in dofs.items()} for k, dofs in c["springs"].items()}
    return solve_frame_3d(np.array(c["nodes_m"], float), members, held={k: "clamped" for k in c["clamped"]},
                          springs=springs or None, force={int(k): v for k, v in c["force_N"].items()} or None,
                          moment={int(k): v for k, v in c["moment_N_m"].items()} or None,
                          point_forces=point_forces or None, point_moments=point_moments or None,
                          line_loads=line_loads or None, member_load_axes=axes, stations=2)


@pytest.mark.parametrize("case", ("space", "portal", "springs"))
def test_x_frames_with_loads_inside_members_and_springs_against_stored_pynite(ref, case):
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_pynite_frame3d_loads.py"]
    r = solve(ref, case)
    disp = np.asarray(ref.arrays[f"{case}.displacement_rotation"])
    ours = np.hstack([r.displacement, r.rotation])
    for cols in (slice(0, 3), slice(3, 6)):
        assert np.max(np.abs(ours[:, cols] - disp[:, cols])) <= 1e-9 * np.max(np.abs(disp[:, cols]))
    ends = np.asarray(ref.arrays[f"{case}.member_end_forces_local"])
    start = -np.column_stack([r.normal_force[:, 0], r.shear_force[:, 0], r.torsional_moment[:, 0],
                              r.bending_moment[:, 0]])
    end = np.column_stack([r.normal_force[:, -1], r.shear_force[:, -1], r.torsional_moment[:, -1],
                           r.bending_moment[:, -1]])
    ours_ends = np.hstack([start, end])
    forces, moments = [0, 1, 2, 6, 7, 8], [3, 4, 5, 9, 10, 11]
    lengths = [np.linalg.norm(np.subtract(*np.asarray(ref.record["inputs"]["cases"][case]["nodes_m"], float)[[m.end, m.start]]))
               for m in r_members(ref, case)]
    force_scale = np.max(np.abs(ends[:, forces]))
    moment_scale = max(np.max(np.abs(ends[:, moments])), force_scale * max(lengths))   # end moments can all be 0
    assert np.max(np.abs(ours_ends[:, forces] - ends[:, forces])) <= 1e-9 * force_scale
    assert np.max(np.abs(ours_ends[:, moments] - ends[:, moments])) <= 1e-9 * moment_scale


def r_members(ref, case):
    from types import SimpleNamespace
    return [SimpleNamespace(start=m["start"], end=m["end"]) for m in ref.record["inputs"]["cases"][case]["members"]]
