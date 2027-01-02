# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Ringdown of a clamped 120 mm beam after a smooth, 1 N transverse tip pulse."""
import argparse

import numpy as np
from scipy.signal import find_peaks

from galerkin.mesh3d import box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_modes3d import solve_structural_modes_3d
from galerkin.structural_transient3d import solve_structural_transient_3d


LENGTH, WIDTH, THICKNESS = .120, .018, .012  # m
PULSE_DURATION = .0005  # s
MASS_DAMPING, STIFFNESS_DAMPING = 16., 8e-6  # 1/s, s


def downward_force(time):
    """Applied downward end force in N. Its integral over the pulse is 0.25 mN·s."""
    return np.sin(np.pi * time / PULSE_DURATION)**2 if 0. < time < PULSE_DURATION else 0.


def cantilever_pulse(*, refinement=1, steps_per_pulse=32, samples_per_pulse=16, damped=True):
    """Return the first modal frequency in Hz, sampled structural history and area-mean downward tip motion in m."""
    if not 0 < samples_per_pulse <= steps_per_pulse or steps_per_pulse % samples_per_pulse:
        raise ValueError("samples_per_pulse must be a positive divisor of steps_per_pulse")
    # Ten-node tetrahedra: linear ones are too stiff in bending.
    mesh = QuadraticMesh3D.from_mesh(box_mesh(LENGTH, WIDTH, THICKNESS, 8*refinement, refinement, refinement))
    clamp = {(node, axis): 0. for node in mesh.boundary["x0"] for axis in range(3)}
    # The same idealized material and clamp as the cantilever mode and frequency-response examples.
    material = dict(youngs_modulus=70e9, poisson_ratio=0., mass_density=2700., prescribed_displacement=clamp)
    first = solve_structural_modes_3d(mesh, **material, mode_count=1).frequency[0]
    time = np.arange(16*steps_per_pulse + 1) * (PULSE_DURATION / steps_per_pulse)
    step_ids = np.arange(0, len(time), steps_per_pulse // samples_per_pulse)

    def tip_traction(t):
        return (0., 0., -downward_force(t) / (WIDTH * THICKNESS))

    history = solve_structural_transient_3d(
        mesh, time=time, **material, traction={"x1": tip_traction}, sample_indices=step_ids,
        mass_proportional_damping_coefficient=MASS_DAMPING if damped else 0.,
        stiffness_proportional_damping_coefficient=STIFFNESS_DAMPING if damped else 0.)
    # The structured free-end triangles have equal area; the mean of a P2 displacement is that of the edge midpoints.
    downward_tip = -history.displacement[:, mesh.tagged_faces["x1"][:, 3:], 2].mean(axis=(1, 2))
    return first, history, downward_tip


def ringdown_measurements(time, downward_tip, first_frequency):
    """Estimate period (s) and damping ratio from positive tip peaks after one free vibration cycle."""
    spacing = time[1] - time[0]
    period = 1. / first_frequency
    peaks = find_peaks(downward_tip, distance=max(1, int(.7 * period / spacing)))[0]
    peaks = peaks[(time[peaks] >= PULSE_DURATION + period) & (downward_tip[peaks] > 0.)]
    if len(peaks) < 3:
        raise ValueError("at least three positive ringdown peaks are needed")
    peak_times, amplitudes = [], []
    for i in peaks:
        # Locate the maximum between the three samples bracketing each peak.
        c, b, a = np.polynomial.polynomial.polyfit(time[i-1:i+2] - time[i], downward_tip[i-1:i+2], 2)
        offset = -b / (2*a)
        peak_times.append(time[i] + offset)
        amplitudes.append(c + b*offset + a*offset**2)
    measured_period = np.polyfit(np.arange(len(peaks)), peak_times, 1)[0]
    rate = -np.polyfit(peak_times, np.log(amplitudes), 1)[0]
    damping_ratio = rate / np.hypot(rate, 2 * np.pi / measured_period)
    return measured_period, damping_ratio


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refined", action="store_true", help="use 16×2×2 cells and 64 integration steps during the pulse")
    parser.add_argument("--undamped", action="store_true", help="set both Rayleigh coefficients to zero")
    args = parser.parse_args()
    refinement, n = (2, 64) if args.refined else (1, 32)
    first, response, tip = cantilever_pulse(refinement=refinement, steps_per_pulse=n, damped=not args.undamped)
    period, ratio = ringdown_measurements(response.time, tip, first)
    omega = 2 * np.pi * first
    nominal = 0. if args.undamped else .5 * (MASS_DAMPING / omega + STIFFNESS_DAMPING * omega)
    mechanical = response.kinetic_energy + response.strain_energy
    budget = mechanical - mechanical[0] + response.dissipated_energy - response.external_work
    print(f"120 × 18 × 12 mm cantilever, {6 * 8 * refinement**3} ten-node tetrahedra, "
          f"dt = {1e6*PULSE_DURATION/n:.4f} µs. Peak downward force 1 N, pulse duration 0.5 ms.")
    print(f"First mode {first:.3f} Hz. Predicted damped period {1e3/(first*np.sqrt(1-nominal**2)):.6f} ms "
          f"and damping ratio {100*nominal:.3f}%.")
    print(f"Tip ringdown period {1e3*period:.6f} ms and fitted damping ratio {100*ratio:.3f}%.")
    if args.undamped:
        print("Multiple undamped modes can modulate the tip peaks. Stored energy after release checks conservation.")
    if not args.refined:
        print("Use --refined to check the mesh dependence of the bending period and peak displacement.")
    print(f"Peak sampled downward tip {1e6*tip.max():.6f} µm. "
          f"Peak absolute energy-balance defect {np.abs(budget).max():.3e} J.")
    print("time (ms)  downward force (N)  downward tip (µm)  mechanical (µJ)  dissipated (µJ)  external work (µJ)")
    for t in (0., .00025, .0005, .001, .002, .004, .006, .008):
        i = np.argmin(np.abs(response.time-t))
        print(f"{1e3*response.time[i]:9.3f} {downward_force(response.time[i]):19.5f} {1e6*tip[i]:18.6f}"
              f" {1e6*mechanical[i]:16.7f} {1e6*response.dissipated_energy[i]:16.7f}"
              f" {1e6*response.external_work[i]:20.7f}")
