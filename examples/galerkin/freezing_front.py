# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Water freezing from a cold wall, against the exact Neumann solution (1D strip, SI units).

    python examples/galerkin/freezing_front.py [--quick] [--output freezing_front.png]

``--quick`` uses a coarse strip and fewer time steps.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import erf, erfc  # noqa: E402

from galerkin.mesh import rectangle_mesh  # noqa: E402
from galerkin.phase_change import solve_phase_change_heat  # noqa: E402

LENGTH = 0.10  # m, long enough that the far end stays at the starting temperature
WALL, MELTING, START = 263.15, 273.15, 278.15  # K: -10, 0 and 5 degrees Celsius
END_TIME = 3600.0  # s
DENSITY = 1000.0  # kg/m^3, the same for ice and water: expansion on freezing is left out
CONDUCTIVITY = {"solid": 2.2, "liquid": 0.57}  # W/(m K)
HEAT_CAPACITY = {"solid": DENSITY * 2100.0, "liquid": DENSITY * 4200.0}  # J/(m^3 K)
LATENT_HEAT = DENSITY * 334e3  # J/m^3

ICE = CONDUCTIVITY["solid"] / HEAT_CAPACITY["solid"]  # m^2/s, diffusivity
WATER = CONDUCTIVITY["liquid"] / HEAT_CAPACITY["liquid"]


def front_constant():
    """lambda in s = 2 lambda sqrt(ICE t), from the heat balance at the front."""
    def balance(value):
        ice = CONDUCTIVITY["solid"] * (MELTING - WALL) * np.exp(-value**2) / (np.sqrt(np.pi * ICE) * erf(value))
        ratio = value * np.sqrt(ICE / WATER)
        water = CONDUCTIVITY["liquid"] * (START - MELTING) * np.exp(-ratio**2) / (np.sqrt(np.pi * WATER) * erfc(ratio))
        return ice - water - LATENT_HEAT * value * np.sqrt(ICE)
    return brentq(balance, 1e-6, 2.0)


def exact_front(time):
    return 2 * front_constant() * np.sqrt(ICE * np.asarray(time))


def exact_temperature(x, time):
    value = front_constant()
    ice = WALL + (MELTING - WALL) * erf(x / (2 * np.sqrt(ICE * time))) / erf(value)
    water = START - (START - MELTING) * erfc(x / (2 * np.sqrt(WATER * time))) / erfc(value * np.sqrt(ICE / WATER))
    return np.where(x < exact_front(time), ice, water)


def solve(cells, steps):
    mesh = rectangle_mesh(LENGTH, LENGTH / cells, cells, 1)  # one cell high; top and bottom insulated
    initial = np.full(mesh.num_nodes, START)
    initial[mesh.boundary["left"]] = WALL
    time = END_TIME * np.linspace(0, 1, steps + 1) ** 2  # short steps first: the front starts fast
    result = solve_phase_change_heat(
        mesh, thermal_conductivity=CONDUCTIVITY, volumetric_heat_capacity=HEAT_CAPACITY,
        volumetric_latent_heat=LATENT_HEAT, solidus_temperature=MELTING, liquidus_temperature=MELTING, time=time,
        initial_temperature=initial, prescribed_temperature={int(n): WALL for n in mesh.boundary["left"]})
    bottom = mesh.boundary["bottom"][np.argsort(mesh.nodes[mesh.boundary["bottom"], 0])]
    x = mesh.nodes[bottom, 0]
    # Frozen length: each node stands for the strip half way to its neighbours.
    weight = np.convolve(np.diff(x), [0.5, 0.5])
    front = (1 - result.liquid_fraction[:, bottom]) @ weight
    return x, time, result.temperature[:, bottom], front


def draw(path, x, time, temperature, front):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 3.8), dpi=150, layout="constrained")
    fine = np.linspace(0, 0.05, 800)
    for wanted, color in ((600.0, "#84b9f3"), (1800.0, "#257de0"), (3600.0, "#0e3d7e")):
        k = int(np.argmin(abs(time - wanted)))
        every = max(1, len(x) // 80)
        left.plot(fine * 1e3, exact_temperature(fine, time[k]) - 273.15, color=color, linewidth=2,
                  label=f"{time[k] / 60:.0f} min")
        left.plot(x[::every] * 1e3, temperature[k, ::every] - 273.15, "o", color=color, markersize=4)
    left.axhline(MELTING - 273.15, color="0.6", linewidth=0.8)
    left.set(xlabel="Distance from the cold wall [mm]", ylabel="Temperature [°C]", xlim=(0, 50),
             title="Lines: exact, dots: computed")
    left.legend(frameon=False, loc="lower right")
    right.plot(time / 60, exact_front(time) * 1e3, color="#257de0", linewidth=2, label="Exact")
    every = max(1, len(time) // 20)
    right.plot(time[::every] / 60, front[::every] * 1e3, "o", color="#f47230", markersize=5, label="Computed")
    right.set(xlabel="Time [min]", ylabel="Ice thickness [mm]", title="Position of the freezing front",
              xlim=(0, None), ylim=(0, None))
    right.legend(frameon=False, loc="lower right")
    for ax in (left, right):
        ax.grid(color="0.9")
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse strip and fewer time steps")
    parser.add_argument("--output", default="freezing_front.png")
    options = parser.parse_args(argv)
    results = []
    exact = float(exact_front(END_TIME))
    print(f"Exact ice thickness after {END_TIME / 60:.0f} min: {exact * 1e3:.3f} mm")
    for cells, steps in ((100, 60),) if options.quick else ((100, 100), (200, 200), (400, 400)):
        x, time, temperature, front = solve(cells, steps)
        off = temperature[-1] - exact_temperature(x, END_TIME)
        values = {"cells": cells, "steps": steps, "front": float(front[-1]), "exact_front": exact,
                  "relative_front_error": float(front[-1] / exact - 1), "maximum_temperature_error": float(abs(off).max()),
                  "far_end_change": float(abs(temperature[-1, -1] - START))}
        results.append(values)
        print(f"{cells:4d} cells, {steps:4d} steps: {values['front'] * 1e3:.3f} mm "
              f"({100 * values['relative_front_error']:+.2f} %), largest temperature error "
              f"{values['maximum_temperature_error']:.3f} K, far end changed by {values['far_end_change']:.1e} K")
    draw(options.output, x, time, temperature, front)
    return results


if __name__ == "__main__":
    main()
