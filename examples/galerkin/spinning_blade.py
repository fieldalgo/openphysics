# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies of a spinning blade, and the speeds at which it resonates (3D, SI units).

    python examples/galerkin/spinning_blade.py [--quick] [--output spinning_blade.png]

``--quick`` uses a coarse mesh and three speeds; its numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.linalg import eigh  # noqa: E402

from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402
from galerkin.rotating_modes3d import campbell_diagram_3d  # noqa: E402

LENGTH, WIDTH, THICKNESS, HUB = 0.200, 0.030, 0.004, 0.050  # m; HUB is the distance from the axis to the clamp
YOUNGS_MODULUS, POISSON_RATIO, DENSITY = 200e9, 0.3, 7850.0  # Pa, -, kg/m^3 (steel, approximate)
TOP_SPEED = 100.0  # turns per second


def solve(cells, turns):
    """Blade along x, clamped at x = 0, turning about the z direction, in which it is thin."""
    mesh = QuadraticMesh3D(box_mesh(LENGTH, WIDTH, THICKNESS, 14 * cells, 2 * cells, cells))
    clamp = {(int(n), axis): 0.0 for n in mesh.boundary["x0"] for axis in range(3)}
    return mesh, campbell_diagram_3d(
        mesh, youngs_modulus=YOUNGS_MODULUS, poisson_ratio=POISSON_RATIO, mass_density=DENSITY,
        prescribed_displacement=clamp, rotation_axis=(0, 0, 1), position=(-HUB, WIDTH / 2, THICKNESS / 2),
        angular_velocity=2 * np.pi * np.asarray(turns), mode_count=4)


def beam_flap(turns):
    """First frequency of a thin blade bending out of the plane of rotation, by Ritz's method with eight powers of x."""
    s, w = np.polynomial.legendre.leggauss(40)
    s, w = (s + 1) / 2, w / 2 * LENGTH
    k = np.arange(2, 10)[:, None]
    shape, slope, bend = s**k, k * s**(k - 1) / LENGTH, k * (k - 1) * s**(k - 2) / LENGTH**2
    line = DENSITY * WIDTH * THICKNESS  # kg/m
    x = s * LENGTH
    pull = line * (2 * np.pi * turns) ** 2 * (HUB * (LENGTH - x) + (LENGTH**2 - x**2) / 2)  # N, centrifugal tension
    stiffness = YOUNGS_MODULUS * WIDTH * THICKNESS**3 / 12 * (bend * w) @ bend.T + (slope * w * pull) @ slope.T
    return float(np.sqrt(eigh(stiffness, line * (shape * w) @ shape.T, eigvals_only=True)[0]) / (2 * np.pi))


def crossing(turns, frequency, order):
    """Speed at which a frequency equals ``order`` pushes per turn, or None. f^2 is close to linear in speed^2."""
    square, gap = np.asarray(turns) ** 2, frequency**2 - (order * np.asarray(turns)) ** 2
    change = np.flatnonzero((gap[:-1] > 0) & (gap[1:] <= 0))
    if len(change) == 0:
        return None
    i = change[0]
    return float(np.sqrt(square[i] + gap[i] * (square[i + 1] - square[i]) / (gap[i] - gap[i + 1])))


def draw(path, turns, frequency, crossings):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 4.0), dpi=150, layout="constrained")
    turns = np.asarray(turns)
    left.plot(turns, frequency, color="#257de0", linewidth=2)
    for order in range(1, 7):
        left.plot(turns, order * turns, color="0.75", linewidth=1)
        left.text(turns[-1] * 1.01, order * turns[-1], f"{order}×", va="center", fontsize=8, color="0.35")
    for speed, value in crossings:
        left.plot(speed, value, "o", color="#f47230", markersize=7)
    left.set(xlabel="Speed [turns per second]", ylabel="Frequency [Hz]", xlim=(0, turns[-1] * 1.07),
             ylim=(0, 700), title="Campbell diagram")
    fine = np.linspace(0, turns[-1], 60)
    right.plot(fine, [beam_flap(t) for t in fine], color="#257de0", linewidth=2, label="Thin blade, Ritz")
    right.plot(turns, frequency[:, 0], "o", color="#f47230", markersize=5, label="Computed, 3D")
    right.set(xlabel="Speed [turns per second]", ylabel="Frequency [Hz]", title="First frequency rises with speed",
              ylim=(0, None), xlim=(0, None))
    right.legend(frameon=False, loc="lower right")
    for ax in (left, right):
        ax.grid(color="0.92")
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh and three speeds; not converged")
    parser.add_argument("--output", default="spinning_blade.png")
    options = parser.parse_args(argv)
    turns = np.linspace(0, TOP_SPEED, 3 if options.quick else 11)
    results = []
    for cells in (1,) if options.quick else (1, 2):
        mesh, diagram = solve(cells, turns)
        frequency = np.asarray(diagram.frequency)
        found = {order: crossing(turns, frequency[:, 0], order) for order in (2, 3)}
        values = {"tetrahedra": mesh.num_tets, "turns": turns, "frequency": frequency, "crossing": found,
                  "beam": np.array([beam_flap(t) for t in turns]), "growth": float(abs(diagram.growth_rate).max())}
        results.append(values)
        print(f"{values['tetrahedra']:5d} tetrahedra: first frequency {frequency[0, 0]:.2f} Hz at rest and "
              f"{frequency[-1, 0]:.2f} Hz at {turns[-1]:g} turns/s (thin blade {values['beam'][0]:.2f} and "
              f"{values['beam'][-1]:.2f}); meets 3 pushes per turn at {found[3]:.1f} and 2 at {found[2]:.1f} turns/s")
    print("turns/s  frequencies [Hz]")
    for speed, row in zip(turns, frequency):
        print(f"{speed:7.0f}  " + "  ".join(f"{value:8.2f}" for value in row))
    draw(options.output, turns, frequency, [(found[order], order * found[order]) for order in (2, 3)])
    return results


if __name__ == "__main__":
    main()
