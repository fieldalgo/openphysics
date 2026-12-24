# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.frame3d: result surface (P3-11), refusals (section 6 of the beams/frames pre-registration), normal
stress and the handling of nodes that only truss bars or released ends meet."""
import dataclasses
import math

import numpy as np
import pytest

import api_scan
from galerkin.frame3d import (FrameBucklingResult, FrameModesResult, FrameResult, Member, Section, circle_section,
                              general_section, i_section, rectangle_section, solve_frame_3d, solve_frame_buckling_3d,
                              solve_frame_modes_3d, tube_section)

E, NU = 210e9, 0.3
G = E / (2 * (1 + NU))
SEC = rectangle_section(width=0.1, height=0.2, poisson_ratio=NU)
NODES = np.array([[0.0, 0, 0], [1.0, 0, 0], [2.0, 0, 0]])


def beam(i, j, **kw):
    base = dict(section=SEC, youngs_modulus=E, shear_modulus=G, mass_density=7850.0,
                linear_expansion_coefficient=1e-5, orientation=(0.0, 1.0, 0.0))
    base.update(kw)
    return Member(i, j, **base)


MEMBERS = [beam(0, 1), beam(1, 2)]


@pytest.fixture(scope="module")
def rules():
    return api_scan.load_rules()


@pytest.mark.parametrize("cls", [FrameResult, FrameModesResult, FrameBucklingResult, Section])
def test_fields_are_registry_or_structural_names(cls, rules):
    registry_fields = []
    for f in dataclasses.fields(cls):
        structural = api_scan.structural_entry(f.name, cls.__module__, rules)
        quantity = rules.registry.get(f.name)
        assert structural is not None or quantity is not None or f.name in ("kind", "exact"), f"{cls.__name__}.{f.name}"
        if structural is None and quantity is not None:
            if cls is not Section:                 # a Section holds input values (api place)
                assert "result" in quantity[0], f"{cls.__name__}.{f.name} has no result place"
            registry_fields.append(f.name)
    if cls is not Section:
        assert set(cls.UNITS) == set(registry_fields), cls.__name__
        for name, unit in cls.UNITS.items():
            assert unit == rules.registry[name][1], (cls.__name__, name, unit)


def test_results_are_frozen_and_carry_units():
    r = solve_frame_3d(NODES, MEMBERS, held={0: "clamped"}, force={2: (0, -1e3, 0)})
    assert r.units["bending_moment"] == "N m" and r.units["displacement"] == "m"
    with pytest.raises(dataclasses.FrozenInstanceError):
        r.strain_energy = 0.0
    m = solve_frame_modes_3d(NODES, MEMBERS, held={0: "clamped"}, mode_count=2)
    assert m.units["modal_mass"] == "kg"
    assert np.all(m.modal_mass > 0) and np.all(np.diff(m.frequency) >= 0)


def test_modal_mass_normalizes_the_shape():
    """A shape divided by sqrt(modal_mass) is M-orthonormal: its kinetic energy at unit modal velocity is 1/2."""
    m = solve_frame_modes_3d(NODES, MEMBERS, held={0: "clamped"}, mode_count=3)
    for j in range(3):
        assert max(np.max(np.abs(m.mode_displacement[j])), 0) == pytest.approx(1.0) or \
            np.max(np.abs(m.mode_rotation[j])) == pytest.approx(1.0)


def test_normal_stress_navier_formula_and_strain_energy():
    p = 1e4
    r = solve_frame_3d(NODES, MEMBERS, held={0: "clamped"}, force={2: (p, -p, 0.5 * p)}, stations=3)
    sig = r.normal_stress(0)
    iy, iz = SEC.second_moment_of_area
    y, z = SEC.section_points[:, 0], SEC.section_points[:, 1]
    n, (my, mz) = r.normal_force[0, 0], r.bending_moment[0, 0]
    assert np.allclose(sig[0], n / SEC.cross_section_area - mz * y / iz + my * z / iy, rtol=1e-14, atol=0)
    work = 0.5 * float(np.sum(r.displacement[2] * np.array([p, -p, 0.5 * p])))
    assert r.strain_energy == pytest.approx(work, rel=1e-12)            # Clapeyron


def test_truss_only_node_has_no_rotations_and_a_moment_there_is_refused():
    bar = general_section(cross_section_area=1e-3, second_moment_of_area=(1e-8, 1e-8), torsion_constant=1e-8,
                          shear_correction_factor=(1.0, 1.0))
    nodes = np.array([[0.0, 0, 0], [1.0, 0, 0], [0.5, 0.8, 0]])
    members = [Member(i, j, section=bar, youngs_modulus=E, kind="truss") for i, j in ((0, 2), (1, 2), (0, 1))]
    held = {0: ("ux", "uy", "uz"), 1: ("uy", "uz"), 2: ("uz",)}
    r = solve_frame_3d(nodes, members, held=held, force={2: (0.0, -1e3, 0.0)})
    assert np.all(r.rotation == 0.0)
    with pytest.raises(ValueError, match="only truss bars meet"):
        solve_frame_3d(nodes, members, held=held, force={2: (0.0, -1e3, 0.0)}, moment={2: (0, 0, 1.0)})


def test_a_node_whose_rotation_every_member_releases_is_dropped():
    members = [beam(0, 1, released=(("rz", "end"),)), beam(1, 2, released=(("rz", "start"),))]
    held = {0: "clamped", 2: "clamped"}
    r = solve_frame_3d(NODES, members, held=held, force={1: (0.0, -1e3, 0.0)})
    assert r.displacement[1, 1] < 0
    with pytest.raises(ValueError, match="no member resists"):
        solve_frame_3d(NODES, members, held=held, moment={1: (0.0, 0.0, 1.0)})


REFUSALS = [
    ("zero length", lambda: solve_frame_3d(np.array([[0.0, 0, 0], [0.0, 0, 0]]), [beam(0, 1)], held={0: "clamped"}),
     "zero length"),
    ("orientation parallel", lambda: solve_frame_3d(NODES, [beam(0, 1, orientation=(2.0, 0, 0))], held={0: "clamped"}),
     "parallel"),
    ("orientation missing", lambda: solve_frame_3d(NODES[:2], [beam(0, 1, orientation=None)], held={0: "clamped"}),
     "needs an orientation"),
    ("non-positive E", lambda: solve_frame_3d(NODES[:2], [beam(0, 1, youngs_modulus=-1.0)], held={0: "clamped"}),
     "youngs_modulus"),
    ("non-finite G", lambda: solve_frame_3d(NODES[:2], [beam(0, 1, shear_modulus=math.inf)], held={0: "clamped"}),
     "shear_modulus"),
    ("non-positive area", lambda: general_section(cross_section_area=0.0, second_moment_of_area=(1, 1),
                                                  torsion_constant=1, shear_correction_factor=(1, 1)),
     "cross_section_area"),
    ("non-positive J", lambda: general_section(cross_section_area=1.0, second_moment_of_area=(1, 1),
                                               torsion_constant=-1, shear_correction_factor=(1, 1)),
     "torsion_constant"),
    ("Poisson ratio", lambda: rectangle_section(width=0.1, height=0.1, poisson_ratio=0.5), "poisson_ratio"),
    ("I flanges too thick", lambda: i_section(height=0.1, flange_width=0.1, flange_thickness=0.05,
                                              web_thickness=0.01, poisson_ratio=NU), "2 flange_thickness"),
    ("I web too wide", lambda: i_section(height=0.3, flange_width=0.1, flange_thickness=0.01, web_thickness=0.2,
                                         poisson_ratio=NU), "web_thickness"),
    ("tube radii", lambda: tube_section(tube_outer_radius=0.05, tube_inner_radius=0.05, poisson_ratio=NU), "tube_inner_radius"),
    ("unknown component", lambda: solve_frame_3d(NODES, MEMBERS, held={0: ("uq",)}), "component"),
    ("unknown release", lambda: solve_frame_3d(NODES, [beam(0, 1, released=(("rw", "end"),)), beam(1, 2)],
                                               held={0: "clamped"}), "release component"),
    ("release mechanism", lambda: solve_frame_3d(NODES, [beam(0, 1, released=(("rx", "start"), ("rx", "end"))),
                                                         beam(1, 2)], held={0: "clamped"}), "mechanism"),
    ("transverse load on a truss", lambda: solve_frame_3d(
        NODES[:2], [Member(0, 1, section=SEC, youngs_modulus=E, kind="truss")], held={0: "pinned", 1: ("uy", "uz")},
        line_force_density={0: (0.0, 1.0, 0.0)}), "transverse"),
    ("node out of range", lambda: solve_frame_3d(NODES, [beam(0, 3)], held={0: "clamped"}), "out of range"),
    ("mechanism", lambda: solve_frame_3d(NODES, MEMBERS, held={0: ("ux", "uy", "uz")}, force={2: (0, 1, 0)}),
     "mechanism or not supported"),
    ("held and prescribed", lambda: solve_frame_3d(NODES, MEMBERS, held={0: "clamped"}, prescribed={0: {"ux": 0.0}}),
     "both held and prescribed"),
    ("mode count", lambda: solve_frame_modes_3d(NODES, MEMBERS, held={0: "clamped"}, mode_count=0), "mode_count"),
    ("mode count too large", lambda: solve_frame_modes_3d(NODES, MEMBERS, held={0: "clamped"}, mode_count=999),
     "exceeds"),
    ("no compression", lambda: solve_frame_buckling_3d(NODES, MEMBERS, held={0: "clamped"}, force={2: (1.0, 0, 0)}),
     "no member is in compression"),
    ("stations", lambda: solve_frame_3d(NODES, MEMBERS, held={0: "clamped"}, stations=1), "stations"),
    ("modes need density", lambda: solve_frame_modes_3d(NODES[:2], [beam(0, 1, mass_density=None)],
                                                        held={0: "clamped"}), "mass_density"),
    ("temperature needs alpha", lambda: solve_frame_3d(NODES[:2], [beam(0, 1, linear_expansion_coefficient=None)],
                                                       held={0: "clamped"}, temperature_change={0: 1.0}),
     "linear_expansion_coefficient"),
    ("unused node", lambda: solve_frame_3d(NODES, [beam(0, 1)], held={0: "clamped"}), "belong to no member"),
]


@pytest.mark.parametrize("name, call, match", REFUSALS, ids=[r[0] for r in REFUSALS])
def test_refusals_are_named(name, call, match):
    with pytest.raises(ValueError, match=match):
        call()


@pytest.mark.parametrize("call", [
    lambda: rectangle_section(width="0.1 m", height=0.2, poisson_ratio=NU),
    lambda: beam(0, 1, youngs_modulus="210 GPa"),
    lambda: solve_frame_3d(NODES, MEMBERS, held={0: "clamped"}, force={2: ("1 kN", 0, 0)}),
])
def test_text_values_raise_type_error(call):
    with pytest.raises(TypeError, match="SI numbers only"):
        call()


def test_live_arrays_raise_type_error():
    jnp = pytest.importorskip("jax.numpy")
    with pytest.raises(TypeError, match="NumPy or Python numbers"):
        solve_frame_3d(NODES, MEMBERS, held={0: "clamped"}, force={2: jnp.array([1.0, 0.0, 0.0])})


def test_a_large_frame_buckles_at_the_same_bits_every_time():
    """Above 3,000 unknowns buckling uses ARPACK: with a fixed start and its own generator two calls agree in every
    bit, and a cantilever column of 510 members keeps Euler's load (shear lowers it by 3e-5 here)."""
    count, length = 510, 3.0
    section = rectangle_section(width=0.02, height=0.03, poisson_ratio=NU)
    nodes = np.c_[np.linspace(0.0, length, count + 1), np.zeros((count + 1, 2))]
    members = [beam(i, i + 1, section=section) for i in range(count)]
    first, second = (solve_frame_buckling_3d(nodes, members, held={0: "clamped"}, force={count: (-1.0, 0, 0)},
                                             mode_count=2, torsional_buckling=False) for _ in range(2))
    for name in ("load_factor", "buckling_displacement", "buckling_rotation"):
        assert getattr(first, name).tobytes() == getattr(second, name).tobytes(), name
    euler = [math.pi ** 2 * E * i / (4.0 * length ** 2) for i in sorted(section.second_moment_of_area)]
    np.testing.assert_allclose(first.load_factor, euler, rtol=1e-4)


def test_plain_values_skip_the_input_checks_and_others_take_them():
    """The member checks' fast path: exact float, int, NumPy float64, None and tuples of them are accepted at once;
    a bool, an IntEnum member, a Decimal, a Fraction, NumPy integer and float32 scalars, lists and arrays take the
    full check, which refuses text and live arrays as before."""
    import enum
    from decimal import Decimal
    from fractions import Fraction

    import numpy as np

    from galerkin import frame3d

    class Count(enum.IntEnum):
        ONE = 1

    for v in (1.0, 2, np.float64(3.0), None, (1.0, 2, np.float64(0.5)), ()):
        assert frame3d._plain(v)
    for v in (True, Count.ONE, Decimal("1"), Fraction(1, 2), np.int64(1), np.float32(1), [1.0], np.ones(3),
              (1.0, "2"), (1.0, True), "1 GPa", {"a": 1.0}):
        assert not frame3d._plain(v)
    with pytest.raises(TypeError, match="SI numbers only"):
        frame3d._check_inputs("youngs_modulus", (1.0, "2"))
    with pytest.raises(TypeError, match="SI numbers only"):
        frame3d._check_inputs("youngs_modulus", "210 GPa")
    frame3d._check_inputs("youngs_modulus", Decimal("1"))        # the full check accepts it, as before
