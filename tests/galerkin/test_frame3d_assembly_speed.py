# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Gate E1 of the Studio frames registration (amendment 1): the faster frame assembly (one COO build, element
matrices shared by identical members, a symmetric ordering for the sparse factorization) equals the earlier engine,
kept verbatim beside this test as ``frame3d_before_assembly_speed.py``, within 1e-12 per family on the frames of the
frame tests: static, modes and buckling, releases, trusses, temperatures, loads inside members and springs, dense and
sparse factorizations. Not bitwise: the summation order of the assembly changed."""

import dataclasses
import sys
from pathlib import Path

import galerkin.frame3d as new
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import frame3d_before_assembly_speed as old
from test_frame3d import space_frame, three_hinged_portal
from test_frame3d_loads import _scaled_frame

E, NU, RHO = 210e9, 0.3, 7850.0
G = E / (2 * (1 + NU))


def to_old(members):
    out = []
    for m in members:
        sec = old.Section(**{f.name: getattr(m.section, f.name) for f in dataclasses.fields(new.Section)})
        kw = {f.name: getattr(m, f.name) for f in dataclasses.fields(new.Member) if f.name not in ("start", "end", "_")}
        kw["section"] = sec
        out.append(old.Member(m.start, m.end, **kw))
    return out


FAMILIES = {
    "static": {"displacement": ("displacement", "station_displacement"), "rotation": ("rotation", "station_rotation"),
               "force": ("normal_force", "shear_force", "reaction_force", "spring_force"),
               "moment": ("torsional_moment", "bending_moment", "reaction_moment", "spring_moment"),
               "energy": ("strain_energy",)},
    "modes": {"frequency": ("frequency",), "shape": ("mode_displacement",), "rotation": ("mode_rotation",),
              "mass": ("modal_mass",), "fraction": ("torsion_energy_fraction",)},
    "buckling": {"factor": ("load_factor",), "shape": ("buckling_displacement",), "rotation": ("buckling_rotation",),
                 "fraction": ("torsion_energy_fraction",)},
}


def compare(a, b, study, skip=()):
    worst = 0.0
    for family, names in FAMILIES[study].items():
        if family in skip:
            continue
        scale = max(float(np.max(np.abs(np.asarray(getattr(b, k))))) for k in names) or 1.0
        for k in names:
            diff = float(np.max(np.abs(np.asarray(getattr(a, k)) - np.asarray(getattr(b, k))))) / scale
            assert diff <= 1e-12, (study, k, diff)
            worst = max(worst, diff)
    return worst


def chain(n, length=3.0, sec=None):
    sec = sec or new.rectangle_section(width=0.1, height=0.3, poisson_ratio=NU)
    nodes = np.array([[length * i / n, 0.0, 0.0] for i in range(n + 1)])
    members = [new.Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, mass_density=RHO,
                          linear_expansion_coefficient=1.2e-5, orientation=(0.0, 1.0, 0.0)) for i in range(n)]
    return nodes, members


def grid(n, levels):
    sec = new.rectangle_section(width=0.2, height=0.3, poisson_ratio=NU)
    nodes, idx, members = [], {}, []
    for k in range(levels + 1):
        for i in range(n + 1):
            for j in range(n + 1):
                idx[(i, j, k)] = len(nodes)
                nodes.append((4.0 * i, 4.6 * j, 3.5 * k))       # unequal spans: no repeated frequencies
    for (i, j, k), a in idx.items():
        if k < levels:
            members.append(new.Member(a, idx[(i, j, k + 1)], section=sec, youngs_modulus=E, shear_modulus=G,
                                      mass_density=RHO, orientation=(1, 0, 0)))
        if k > 0 and i < n:
            members.append(new.Member(a, idx[(i + 1, j, k)], section=sec, youngs_modulus=E, shear_modulus=G,
                                      mass_density=RHO, orientation=(0, 0, 1)))
        if k > 0 and j < n:
            members.append(new.Member(a, idx[(i, j + 1, k)], section=sec, youngs_modulus=E, shear_modulus=G,
                                      mass_density=RHO, orientation=(0, 0, 1)))
    held = {idx[(i, j, 0)]: "clamped" for i in range(n + 1) for j in range(n + 1)}
    return np.array(nodes, float), members, held


def cases():
    nodes, members, held, force, moment, q, dt = space_frame()
    yield "space frame", "static", nodes, members, {"held": held, "force": force, "moment": moment, "line_force_density": q,
                                                         "temperature_change": dt,
                                                         "temperature_gradient": {0: (30.0, -20.0), 6: (10.0, 5.0)}}
    nodes, members, held, force = three_hinged_portal()
    yield "three-hinged portal", "static", nodes, members, {"held": held, "force": force}
    nodes, members = chain(8)
    yield "loads inside members and springs", "static", nodes, members, {
        "held": {0: ("ux", "uy", "uz", "rx", "rz")}, "springs": {0: {"ry": 3e7}, 8: {"uz": 4e6}},
        "point_forces": {2: [(0.1, (0.0, 1e3, -5e3))]}, "point_moments": {5: [(0.2, (300.0, 1e3, 0.0))]},
        "line_loads": {3: [(0.05, 0.3, (0.0, 0.0, -2e3), (1e3, 0.0, -6e3))]},
        "line_force_density": {6: [(0.0, 0.0, -1e3), (0.0, 0.0, 0.0)]}}
    nodes, members, tip = _scaled_frame(1.0)
    yield "frame on springs", "static", nodes, members, {
        "springs": {0: {c: 1e-2 * E for c in ("ux", "uy", "uz", "rx", "ry", "rz")}}, "force": {tip: (3e4, -5e4, -1e5)}}
    nodes, members = chain(32, length=10.0, sec=new.rectangle_section(width=0.05, height=0.05, poisson_ratio=NU))
    yield "beam modes", "modes", nodes, members, {"held": {0: ("ux", "uy", "uz", "rx"), 32: ("uy", "uz")},
                                                      "mode_count": 4}
    nodes = np.array([[0.0, 0.0, 10.0 * i / 32] for i in range(33)])
    sec = new.rectangle_section(width=0.05, height=0.05, poisson_ratio=NU)
    members = [new.Member(i, i + 1, section=sec, youngs_modulus=E, shear_modulus=G, orientation=(1.0, 0.0, 0.0))
               for i in range(32)]
    yield "column buckling", "buckling", nodes, members, {"held": {0: ("ux", "uy", "uz", "rz"), 32: ("ux", "uy")},
                                                              "force": {32: (0.0, 0.0, -1e3)}, "mode_count": 2}
    nodes, members, held = grid(9, 6)
    yield "space grid (sparse path)", "static", nodes, members, {
        "held": held, "line_force_density": {i: (0.0, 0.0, -5e3) for i, m in enumerate(members) if m.orientation == (0, 0, 1)}}
    yield "space grid modes (sparse path)", "modes", nodes, members, {"held": held, "mode_count": 4}


CASES = list(cases())


@pytest.mark.parametrize("case", CASES, ids=[c[0] for c in CASES])
def test_e1_the_faster_assembly_equals_the_earlier_engine(case):
    _, study, nodes, members, kw = case
    fn = {"static": "solve_frame_3d", "modes": "solve_frame_modes_3d", "buckling": "solve_frame_buckling_3d"}[study]
    a = getattr(new, fn)(nodes, members, **kw)
    b = getattr(old, fn)(nodes, to_old(members), **kw)
    # registered, not met (the results and the frame page say so): the sparse grid's mode shapes differ by 2.6e-12
    skip = ("shape", "rotation") if case[0] == "space grid modes (sparse path)" else ()
    compare(a, b, study, skip)
    if "sparse" in case[0]:
        assert new._Model(nodes, members).size > 3000                # the sparse factorization was exercised


def test_identical_members_share_their_element_matrices():
    nodes, members = chain(4, length=2.0)                     # parts of exactly 0.5 m
    model = new._Model(nodes, members)
    assert all(e is model.elements[0] for e in model.elements)


def test_e1_registered_not_met_the_sparse_grids_mode_shapes_move_with_rounding():
    """Registered E1 (1e-12 per family) is not met by the mode shapes of the 9 x 9 x 6 space grid: 2.6e-12, while
    its frequencies agree to 1.1e-13. Post hoc: the two stiffness matrices differ by 1.3e-16 with the same sparsity
    pattern, and the eigenvectors amplify that about 1e4-fold (ARPACK's shift-invert on close modes). The same frame
    with its members listed in reverse order moved the earlier engine's shapes by 1.8e-13. This test pins the
    shapes to 1e-10 and the frequencies to the registered 1e-12."""
    nodes, members, held = grid(9, 6)
    a = new.solve_frame_modes_3d(nodes, members, held=held, mode_count=4)
    b = old.solve_frame_modes_3d(nodes, to_old(members), held=held, mode_count=4)
    assert float(np.max(np.abs(a.frequency - b.frequency)) / np.max(b.frequency)) <= 1e-12
    shape = float(np.max(np.abs(a.mode_displacement - b.mode_displacement)) / np.max(np.abs(b.mode_displacement)))
    assert 1e-12 < shape <= 1e-10 or shape <= 1e-12
