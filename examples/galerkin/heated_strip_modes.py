# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A steel strip between rigid walls: cooling raises its pitch, warming lowers it until it buckles (3D, SI units).

    python examples/galerkin/heated_strip_modes.py [--quick] [--output heated_strip_modes.png]

``--quick`` uses a coarse mesh and three temperatures; its numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.prestressed_modes3d import solve_prestressed_modes_3d  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402

LENGTH, WIDTH, THICKNESS = 0.200, 0.010, 0.002  # m
YOUNGS_MODULUS, POISSON_RATIO, DENSITY, EXPANSION = 200e9, 0.3, 7850.0, 12e-6  # Pa, -, kg/m^3, 1/K (steel, approximate)
REST = 293.15  # K, no stress
BENDING, AREA = YOUNGS_MODULUS * WIDTH * THICKNESS**3 / 12, WIDTH * THICKNESS  # N m^2, m^2
BUCKLING_WARMING = 4 * np.pi**2 * BENDING / LENGTH**2 / (YOUNGS_MODULUS * AREA * EXPANSION)  # K, thin beam


def beam_frequency(warming):
    """First frequency of a thin beam with clamped ends under the axial force of a temperature change, exact."""
    half = -YOUNGS_MODULUS * AREA * EXPANSION * warming / (2 * BENDING)  # half the tension over the bending stiffness

    def balance(frequency):
        root = np.sqrt(half**2 + DENSITY * AREA * (2 * np.pi * frequency) ** 2 / BENDING)
        a, b = np.sqrt(root + half) * LENGTH, np.sqrt(root - half) * LENGTH
        return 2 * a * b * (1 / np.cosh(a) - np.cos(b)) + (a**2 - b**2) * np.tanh(a) * np.sin(b)

    grid = np.linspace(1.0, 2000.0, 4000)
    value = np.array([balance(f) for f in grid])
    first = np.flatnonzero(np.sign(value[1:]) != np.sign(value[:-1]))[0]
    return float(brentq(balance, grid[first], grid[first + 1]))


def solve(cells, warming):
    mesh = QuadraticMesh3D(box_mesh(LENGTH, WIDTH, THICKNESS, 20 * cells, 2 * cells, cells))
    walls = {(int(n), axis): 0.0 for tag in ("x0", "x1") for n in mesh.boundary[tag] for axis in range(3)}
    return mesh, solve_prestressed_modes_3d(
        mesh, youngs_modulus=YOUNGS_MODULUS, poisson_ratio=POISSON_RATIO, mass_density=DENSITY, mode_count=2,
        prescribed_displacement=walls, temperature=np.full(mesh.num_nodes, REST + warming),
        stress_free_temperature=REST, linear_expansion_coefficient=EXPANSION)


def buckling_warming(warmings, frequency):
    """Warming at which the first frequency reaches zero: f^2 is close to linear, so extend its last two values."""
    a, b = np.asarray(warmings)[-2:]
    p, q = np.asarray(frequency)[-2:] ** 2
    return float(b + q * (b - a) / (p - q))


def draw(path, warmings, frequency):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 3.8), dpi=150, layout="constrained")
    fine = np.linspace(warmings[0], 0.999 * BUCKLING_WARMING, 120)
    beam = np.array([beam_frequency(w) for w in fine])
    for ax, power, label in ((left, 1, "First frequency [Hz]"), (right, 2, "First frequency squared [10⁴ Hz²]")):
        scale = 1 if power == 1 else 1e-4
        ax.plot(fine, beam**power * scale, color="#257de0", linewidth=2, label="Thin beam, exact")
        ax.plot(warmings, np.asarray(frequency) ** power * scale, "o", color="#f47230", markersize=5,
                label="Computed, 3D")
        ax.axvline(0, color="0.7", linewidth=0.8)
        ax.set(xlabel="Warming [K]", ylabel=label, ylim=(0, None))
        ax.grid(color="0.92")
        ax.spines[["top", "right"]].set_visible(False)
        ax.legend(frameon=False, loc="lower left" if power == 1 else "upper right")
    left.set_title("Cooler: higher pitch. Warmer: lower")
    right.set_title("Its square falls in a line to buckling")
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh and three temperatures; not converged")
    parser.add_argument("--output", default="heated_strip_modes.png")
    options = parser.parse_args(argv)
    warmings = (-20.0, 0.0, 20.0) if options.quick else (-60.0, -40.0, -20.0, 0.0, 10.0, 20.0, 25.0)
    results = []
    for cells in (1,) if options.quick else (1, 2):
        solved = [solve(cells, warming) for warming in warmings]
        frequency = np.array([modes.frequency[0] for _, modes in solved])
        values = {"tetrahedra": solved[0][0].num_tets, "warming": warmings, "frequency": frequency,
                  "beam": np.array([beam_frequency(w) for w in warmings]),
                  "buckled": max(int(modes.unstable_static_modes) for _, modes in solved),
                  "buckling_warming": buckling_warming(warmings, frequency)}
        results.append(values)
        print(f"{values['tetrahedra']:5d} tetrahedra: frequency reaches zero at {values['buckling_warming']:.2f} K of warming")
    print(f"Thin beam: buckles at {BUCKLING_WARMING:.2f} K")
    print("warming [K]  computed [Hz]  thin beam [Hz]")
    for warming, value, beam in zip(warmings, frequency, values["beam"]):
        print(f"{warming:11.0f}  {value:13.2f}  {beam:14.2f}")
    draw(options.output, warmings, frequency)
    return results


if __name__ == "__main__":
    main()
