# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""T1 of the beams/frames pre-registration: galerkin.frame3d against stored PyNite 3.3.0 values.

The record (reference_values/pynite/) holds PyNite's solution of a space frame: 8 nodes, 9 beams, oblique members,
releases, nodal forces and moments, uniform member loads in global axes, the four base nodes clamped. PyNite's
members are Euler-Bernoulli, so galerkin's sections here take the stored A, Iy, Iz and J with a shear correction
factor of 1e9 (shear deformation negligible). Gates: displacements and rotations, and local member end forces,
rel <= 1e-8 (each scaled by its largest stored magnitude). PyNite is not installed or imported here.
"""
from pathlib import Path

import numpy as np

from galerkin.frame3d import Member, general_section, solve_frame_3d
from reference_loader import load_reference

HERE = Path(__file__).parent / "reference_values" / "pynite"


def test_t1_space_frame_against_stored_pynite():
    ref = load_reference(HERE / "pynite_frame3d_references.json")
    assert ref.record["consumers"] == ["tests/galerkin/test_crosscheck_pynite_frame3d.py"]
    inp = ref.record["inputs"]
    sections = {name: general_section(cross_section_area=s["A"], second_moment_of_area=(s["Iy"], s["Iz"]),
                                      torsion_constant=s["J"], shear_correction_factor=(1e9, 1e9))
                for name, s in inp["sections"].items()}
    members = [Member(m["start"], m["end"], section=sections[m["section"]], youngs_modulus=inp["youngs_modulus_Pa"],
                      shear_modulus=inp["shear_modulus_Pa"], orientation=tuple(m["orientation"]),
                      released=tuple(tuple(r) for r in m["released"])) for m in inp["members"]]
    nodes = np.array(inp["nodes_m"], float)
    r = solve_frame_3d(nodes, members, held={k: "clamped" for k in range(4)},
                       force={int(k): v for k, v in inp["force_N"].items()},
                       moment={int(k): v for k, v in inp["moment_N_m"].items()},
                       line_force_density={int(k): v for k, v in inp["line_force_density_N_per_m_global"].items()},
                       stations=2)
    disp = np.asarray(ref.arrays["displacement_rotation"])
    ours = np.hstack([r.displacement, r.rotation])
    for cols in (slice(0, 3), slice(3, 6)):
        assert np.max(np.abs(ours[:, cols] - disp[:, cols])) <= 1e-8 * np.max(np.abs(disp[:, cols]))
    ends = np.asarray(ref.arrays["member_end_forces_local"])
    # galerkin's section forces on the +x̂ face: at the start the node's force is minus them, at the end equal to them
    start = -np.column_stack([r.normal_force[:, 0], r.shear_force[:, 0], r.torsional_moment[:, 0],
                              r.bending_moment[:, 0]])
    end = np.column_stack([r.normal_force[:, -1], r.shear_force[:, -1], r.torsional_moment[:, -1],
                           r.bending_moment[:, -1]])
    ours_ends = np.hstack([start, end])
    for cols in ((0, 1, 2, 6, 7, 8), (3, 4, 5, 9, 10, 11)):
        c = list(cols)
        assert np.max(np.abs(ours_ends[:, c] - ends[:, c])) <= 1e-8 * np.max(np.abs(ends[:, c]))
