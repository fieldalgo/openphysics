# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A coil heats a steel rod by induction (axisymmetric, full revolution, SI units).

    python examples/galerkin/induction_heated_rod.py [--quick] [--output induction_heated_rod.png]

Two solves on one mesh: eddy currents at the coil frequency, then steady heat with their loss as the
source. ``--quick`` uses a coarse mesh whose numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from galerkin.eddy_current_axisymmetric import solve_axisymmetric_eddy_current  # noqa: E402
from galerkin.induction_heating import solve_steady_induction_heat  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402

FREQUENCY, CURRENT, TURNS = 30e3, 100.0, 10  # Hz, A (amplitude), turns of the coil
WALL_TEMPERATURE = 300.0  # K: water-cooled coil and the far boundary
ROD = (0.010, 0.030)  # m: radius and half length
LINING = (0.014, 0.040)  # m: insulation around the rod, outer radius and half length
COIL = (0.014, 0.018, 0.025)  # m: inner radius, outer radius, half length
OUTER = (0.080, 0.100)  # m: outer radius and half length of the surrounding air

REGIONS = ["air", "rod", "lining", "coil"]
ELECTRICAL_CONDUCTIVITY = {"air": 0.0, "rod": 1.4e6, "lining": 0.0, "coil": 0.0}  # S/m
THERMAL_CONDUCTIVITY = {"air": 0.026, "rod": 15.0, "lining": 0.2, "coil": 400.0}  # W/(m K)


def graded(stops, sizes):
    """Coordinates through every stop, with about the given cell size between each pair."""
    parts = [np.linspace(a, b, max(1, round((b - a) / h)) + 1)[:-1] for a, b, h in zip(stops, stops[1:], sizes)]
    return np.append(np.concatenate(parts), stops[-1])


def rod_mesh(size):
    """Rectangles cut into triangles in the (r, z) half plane; ``size`` is the cell size in the rod."""
    r = graded([0, ROD[0], COIL[0], COIL[1], 0.030, OUTER[0]], [size, size, size, 2 * size, 8 * size])
    half = graded([0, COIL[2], ROD[1], LINING[1], 0.050, OUTER[1]], [2 * size, size, 2 * size, 4 * size, 8 * size])
    z = np.concatenate([-half[:0:-1], half])
    R, Z = np.meshgrid(r, z)
    node = np.arange(R.size).reshape(R.shape)
    a, b, c, d = node[:-1, :-1].ravel(), node[:-1, 1:].ravel(), node[1:, 1:].ravel(), node[1:, :-1].ravel()
    rm, zm = np.meshgrid((r[1:] + r[:-1]) / 2, abs(z[1:] + z[:-1]) / 2)
    rm, zm = rm.ravel(), zm.ravel()
    region = np.zeros(rm.size, dtype=int)
    region[(rm < LINING[0]) & (zm < LINING[1])] = 2
    region[(rm < ROD[0]) & (zm < ROD[1])] = 1
    region[(rm > COIL[0]) & (rm < COIL[1]) & (zm < COIL[2])] = 3
    triangles = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    line = np.concatenate([node[0], node[1:, -1], node[-1, -2::-1]])  # bottom, outer side, top
    edges = {"far": np.column_stack([line[:-1], line[1:]])}
    return Mesh(np.column_stack([R.ravel(), Z.ravel()]), triangles, {"far": np.unique(line)}, edges,
                np.tile(region, 2), REGIONS)


def solve(size):
    mesh = rod_mesh(size)
    eddy = solve_axisymmetric_eddy_current(mesh, frequency=FREQUENCY, electrical_conductivity=ELECTRICAL_CONDUCTIVITY,
                                           coils={"coil": ("coil", TURNS)}, current={"coil": CURRENT},
                                           prescribed_magnetic_vector_potential={"far": 0.0})
    cooled = np.union1d(mesh.boundary["far"], np.unique(mesh.triangles[mesh.regions == REGIONS.index("coil")]))
    heat = solve_steady_induction_heat(mesh, eddy_current_result=eddy, thermal_conductivity=THERMAL_CONDUCTIVITY,
                                       prescribed_temperature={int(n): WALL_TEMPERATURE for n in cooled})
    return mesh, eddy, heat


def summary(mesh, eddy, heat):
    rod = mesh.regions == REGIONS.index("rod")
    temperature = heat.thermal.temperature
    mid = np.flatnonzero((np.abs(mesh.nodes[:, 1]) < 1e-12) & (mesh.nodes[:, 0] <= ROD[0] + 1e-12))
    return {"triangles": mesh.num_triangles,
            "skin_depth": float(1 / np.sqrt(np.pi * FREQUENCY * 4e-7 * np.pi * ELECTRICAL_CONDUCTIVITY["rod"])),
            "joule_power": float(eddy.joule_power),
            "outward_heat_rate": float(heat.outward_heat_rate),
            "maximum_loss_density": float(eddy.joule_power_density[rod].max()),
            "maximum_temperature": float(temperature.max()),
            "midplane_temperature_drop": float(temperature[mid].max() - temperature[mid].min())}


def draw(path, mesh, eddy, heat):
    r, z = mesh.nodes.T * 1e3
    rod = mesh.triangles[mesh.regions == REGIONS.index("rod")]
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.0, 5.2), dpi=150, sharey=True, layout="constrained")
    loss = left.tripcolor(r, z, rod, eddy.joule_power_density[mesh.regions == REGIONS.index("rod")] * 1e-6,
                          cmap="Purples", vmin=0, rasterized=True)
    fig.colorbar(loss, ax=left, label="Loss density [MW/m³]")
    left.set_title("Eddy-current loss in the rod")
    heat_map = right.tripcolor(r, z, mesh.triangles, heat.thermal.temperature, shading="gouraud", cmap="OrRd",
                               vmin=WALL_TEMPERATURE, rasterized=True)
    fig.colorbar(heat_map, ax=right, label="Temperature [K]")
    right.set_title("Steady temperature")
    outlines = {"rod": (0, ROD[0], ROD[1]), "lining": (0, LINING[0], LINING[1]), "coil": COIL}
    for ax in (left, right):
        for r0, r1, h in outlines.values():
            ax.plot(1e3 * np.array([r0, r1, r1, r0, r0]), 1e3 * np.array([-h, -h, h, h, -h]), color="0.2", lw=0.9)
        ax.text(16, 0, "coil", rotation=90, ha="center", va="center", fontsize=9)
        ax.text(7, 35, "lining", ha="center", va="center", fontsize=9)
        ax.set(xlabel="r [mm]", xlim=(0, 30), ylim=(-45, 45))
        ax.set_aspect("equal")
    left.set_ylabel("z [mm]")
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh; numbers not converged")
    parser.add_argument("--output", default="induction_heated_rod.png")
    options = parser.parse_args(argv)
    results = []
    for size in (1e-3,) if options.quick else (1e-3, 0.5e-3, 0.25e-3):
        solution = solve(size)
        values = summary(*solution)
        results.append(values)
        print(f"{values['triangles']:6d} triangles: loss {values['joule_power']:.3f} W, "
              f"hottest point {values['maximum_temperature']:.2f} K")
    print(f"Skin depth {values['skin_depth'] * 1e3:.2f} mm, peak loss {values['maximum_loss_density'] * 1e-6:.2f} MW/m^3")
    print(f"Heat leaving {values['outward_heat_rate']:.3f} W; "
          f"midplane axis-to-surface difference {values['midplane_temperature_drop']:.2f} K")
    draw(options.output, *solution)
    return results


if __name__ == "__main__":
    main()
