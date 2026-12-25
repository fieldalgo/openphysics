# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Third registration R3 of 3D acoustics: the criteria registered as not met whose documentation named a next step.

The criteria are in docs/packages/galerkin/acoustics3d.md ("Third registration R3"); thresholds are the originally
registered ones and each verdict rests on a level not run before. The old verdicts stay with their own tests.

- R3-C1-a (met): the duct ladders with the sin^4 pulse, P1 n = 80, 160, 320 and P2 n = 40, 80, 160. The finest pair of each is
  a study run (the table is on the page); this file asserts the same order on the pair before it, P1 80, 160 and P2 40, 80.
- R3-C5 (registered, not met): the narrow duct on box_mesh(10, 0.4, 0.4 mm; 25k, k, k). The met clauses (the P2
  order at 10 kHz, the P2 error bound) are asserted; the unmet ones (the P2 order at 1 kHz, the P1 orders) are
  printed, and the P1 errors are pinned post hoc (not the gate).
- R3-C5-a (met): the discrete identity on the duct with absorbing side walls, record 0.6 s at dt = 4 us.
- R3-C3: m = 16 is a study run (its factorization alone takes about 24 minutes); this file runs m = 4 and 8 at
  dt = h/(8c) and pins them to the study values post hoc.
"""
import numpy as np
import pytest

import acoustics_transient_cases as tc
from galerkin import QuadraticMesh3D
from galerkin.acoustics3d import NarrowDuct, solve_acoustic_pressure_3d, solve_acoustic_transient_3d
from galerkin.mesh3d import Mesh3D, box_mesh

import test_acoustics3d_narrow as tn


def orders(errors):
    return [float(np.log2(a / b)) for a, b in zip(errors[:-1], errors[1:])]


# -- R3-C1-a ---------------------------------------------------------------------------------------------------------

#: post hoc (2026-12-24, not the gate): the errors at P1 n = 160 and P2 n = 80. Without the finest pair the orders let a defect pass four
#: times as large as before; these errors do not
C1A = {1: 8.59272e-3, 2: 6.97994e-3}


@pytest.mark.slow
def test_r3_c1a_smooth_pulse_ladders_reach_second_order():
    p1 = [tc.c1_error(n, 1, 0.5, power=4) for n in (80, 160)]
    p2 = [tc.c1_error(n, 2, 0.25, power=4) for n in (40, 80)]
    print(f"R3-C1-a: P1 {p1} orders {orders(p1)}; P2 {p2} orders {orders(p2)}")
    assert orders(p1)[-1] >= 1.8, p1
    assert orders(p2)[-1] >= 1.8, p2
    assert abs(p1[-1] / C1A[1] - 1) <= 0.01 and abs(p2[-1] / C1A[2] - 1) <= 0.01, (p1, p2)


# -- R3-C5 -----------------------------------------------------------------------------------------------------------

TUBE = NarrowDuct(cross_section="circle", radius=0.2e-3, **tn.AIR)


def narrow_mesh(k, order):
    box = box_mesh(tn.LENGTH, tn.SIDE, tn.SIDE, 25 * k, k, k)
    mesh = Mesh3D(box.nodes, box.tets, regions=np.zeros(box.num_tets, dtype=int), region_names=["narrow"],
                  tagged_faces=box.tagged_faces)
    return QuadraticMesh3D.from_mesh(mesh) if order == 2 else mesh


def narrow_error(mesh, frequency, end):
    omega = 2 * np.pi * frequency
    rho_eff, k_eff = TUBE.effective_fluid(frequency=frequency, mass_density=tn.RHO, speed_of_sound=tn.C)
    k = omega * np.sqrt(rho_eff / k_eff)
    k = k if k.imag >= 0 else -k
    impedance = {"x1": omega * rho_eff / k} if end == "anechoic" else None
    result = solve_acoustic_pressure_3d(mesh, frequency=frequency, mass_density=tn.RHO, speed_of_sound=tn.C,
                                        outward_normal_velocity={"x0": tn.VN}, specific_acoustic_impedance=impedance,
                                        narrow_regions={"narrow": TUBE})
    return tn.rel(np.asarray(result.acoustic_pressure), tn.exact_single(mesh.nodes[:, 0], rho_eff, k_eff, frequency, end))


#: post hoc pin of the measured P1 errors at k = 8, 16 (not the R3-C5 gate), 2026-12-22, Linux, one thread. The errors are
#: about 1e-7 to 1e-5 of the field's peak, so the solve's rounding moves them in their fifth digit between BLAS kernels
#: (1.1e-5 relative under Haswell); they are pinned to 1e-9 absolute in the same units, under 1 % of the finest error
P1_PIN = {(1e3, "rigid"): (5.465491368438008e-07, 1.6352677487834768e-07),
          (1e3, "anechoic"): (4.691050166088218e-07, 1.4248317477701502e-07),
          (1e4, "rigid"): (3.3355084169982116e-05, 1.0138025007982407e-05),
          (1e4, "anechoic"): (3.684794914513738e-05, 1.1020643806477769e-05)}


@pytest.mark.slow
def test_r3_c5_p2_narrow_duct_refined_in_three_directions():
    meshes = {k: narrow_mesh(k, 2) for k in (4, 8)}
    for frequency in (1e3, 1e4):
        for end in ("rigid", "anechoic"):
            errors = [narrow_error(meshes[k], frequency, end) for k in (4, 8)]
            order = orders(errors)[0]
            verdict = "met" if order >= 2.8 else "registered, not met"
            print(f"R3-C5 P2 {frequency:g} Hz {end}: rel {errors}, order 4 -> 8 {order:.2f} ({verdict})")
            assert errors[-1] <= 1e-4                                  # the P2 error bound (met)
            if frequency == 1e4:
                assert order >= 2.8                                    # met at 10 kHz
            else:
                # registered, not met: at 1 kHz the error at k = 4 (about 7e-11) is already near the solve's
                # rounding floor, and k = 8 sits on it (renumbering the nodes moves the field by 4.3e-10).
                # Post hoc check that it stays at that floor, not a gate:
                assert errors[-1] <= 1e-8


@pytest.mark.slow
def test_r3_c5_p1_narrow_duct_orders_printed_and_pinned():
    meshes = {k: narrow_mesh(k, 1) for k in (8, 16)}                   # k = 16: 614,400 tetrahedra
    for (frequency, end), pin in P1_PIN.items():
        errors = [narrow_error(meshes[k], frequency, end) for k in (8, 16)]
        print(f"R3-C5 P1 {frequency:g} Hz {end}: rel {errors}, order 8 -> 16 {orders(errors)[0]:.2f} "
              f"(registered >= 1.8: {'met' if orders(errors)[0] >= 1.8 else 'not met'}, printed, not asserted)")
        for value, pinned in zip(errors, pin):                         # post hoc pin, not the gate
            assert value == pytest.approx(pinned, rel=0.0, abs=1e-9)


# -- R3-C5-a ---------------------------------------------------------------------------------------------------------

@pytest.mark.slow
def test_r3_c5a_identity_with_absorbing_side_walls_and_a_record_to_round_off():
    dt, record = 4e-6, 0.6
    mesh = tc.duct_mesh(40, 2)
    t = np.arange(int(round(record / dt)) + 1) * dt
    unit = (lambda s: tc.drive(s) / tc.V0)
    z = {tag: tc.RHO * tc.C for tag in tc.WALLS}
    result = solve_acoustic_transient_3d(mesh, mass_density=tc.RHO, speed_of_sound=tc.C, time=t,
                                         outward_normal_velocity={"x0": unit}, specific_acoustic_impedance=z)
    pressure = result.acoustic_pressure
    tail = float(np.max(np.abs(pressure[-1])) / np.max(np.abs(pressure)))
    probe = int(np.argmin(np.linalg.norm(mesh.nodes - np.asarray((0.25, 0.0, 0.0)), axis=1)))
    p, v = pressure[:, probe], np.array([unit(s) for s in t])
    del result, pressure
    worst = 0.0
    for f in (500.0, 1000.0, 2000.0, 3000.0):
        w = 2 * np.pi * f
        h = np.sum(p * np.exp(1j * w * t)) / np.sum(v * np.exp(1j * w * t))
        tilde = (2 / dt) * np.tan(w * dt / 2) / (2 * np.pi)
        exact = solve_acoustic_pressure_3d(mesh, frequency=tilde, mass_density=tc.RHO, speed_of_sound=tc.C,
                                           outward_normal_velocity={"x0": 1.0},
                                           specific_acoustic_impedance=z).acoustic_pressure[probe]
        worst = max(worst, abs(h - exact) / abs(exact))
    print(f"R3-C5-a: tail {tail:.1e}, identity {worst:.2e}")
    assert tail < 1e-14                                                # the premise
    assert worst <= 1e-6


# -- R3-C3 -----------------------------------------------------------------------------------------------------------

#: post hoc pin of the study values at m = 4 and 8, dt = h/(8c) (the m = 16 study value is in the docs)
C3_PIN = {4: 0.3339114290778132, 8: 0.04813247821989817}


@pytest.mark.slow
def test_r3_c3_coarse_levels_match_the_study_run():
    for m, pinned in C3_PIN.items():
        assert tc.c3_error(m, divide=4) == pytest.approx(pinned, rel=1e-6)
