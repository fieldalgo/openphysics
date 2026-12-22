# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Air flowing through a channel cools a chip set in its floor (2D, per metre of depth, SI units).

    python examples/galerkin/chip_cooling_channel.py [--quick] [--output chip_cooling_channel.png]

Two solves: laminar Navier-Stokes flow in the air, then heat carried by that flow and conducted in the
air, the board and the chip together. ``--quick`` uses a coarse mesh whose numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from galerkin.conjugate_heat import region_submesh, solve_conjugate_heat  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402
from galerkin.navier_stokes import solve_navier_stokes  # noqa: E402

LENGTH, BOARD, GAP = 0.060, 0.002, 0.008  # m: channel length, board thickness, air gap above the board
CHIP_X, CHIP_BOTTOM = (0.020, 0.030), 0.001  # m: the chip fills the upper half of the board here
MEAN_SPEED, INLET_TEMPERATURE = 0.5, 293.15  # m/s, K
CHIP_POWER = 10.0  # W per metre of depth

DENSITY, VISCOSITY = 1.2, 1.8e-5  # air, kg/m^3 and Pa s
CONDUCTIVITY = {"air": 0.026, "board": 0.3, "chip": 150.0}  # W/(m K)
HEAT_CAPACITY = {"air": DENSITY * 1005.0, "board": 0.0, "chip": 0.0}  # J/(m^3 K); the solids do not move


def channel_mesh(cells_per_mm):
    """Square cells cut into triangles, with regions "air", "board" and "chip"."""
    nx, ny = round(LENGTH * 1e3) * cells_per_mm, round((BOARD + GAP) * 1e3) * cells_per_mm
    x, y = np.linspace(0, LENGTH, nx + 1), np.linspace(0, BOARD + GAP, ny + 1)
    X, Y = np.meshgrid(x, y)
    node = np.arange((nx + 1) * (ny + 1)).reshape(ny + 1, nx + 1)
    triangles, regions = [], []
    for j in range(ny):
        for i in range(nx):
            a, b, c, d = node[j, i], node[j, i + 1], node[j + 1, i + 1], node[j + 1, i]
            xm, ym = x[i:i + 2].mean(), y[j:j + 2].mean()
            # The flow solver needs a free vertex in every triangle, so the diagonal must run into each
            # corner of the air gap: one direction in its lower half, the other in its upper half. At the
            # outlet, which is free, either direction works.
            triangles += [[a, b, c], [a, c, d]] if ym < BOARD + GAP / 2 else [[a, b, d], [b, c, d]]
            chip = CHIP_X[0] < xm < CHIP_X[1] and CHIP_BOTTOM < ym < BOARD
            regions += [0 if ym > BOARD else 2 if chip else 1] * 2
    air = y >= BOARD - 1e-9
    left, right = node[:, 0], node[:, -1]
    edges = {"inlet": np.column_stack([left[air][:-1], left[air][1:]]),
             "outlet": np.column_stack([right[air][:-1], right[air][1:]]),
             "top": np.column_stack([node[-1, :-1], node[-1, 1:]])}
    return Mesh(np.column_stack([X.ravel(), Y.ravel()]), triangles, {k: np.unique(e) for k, e in edges.items()},
                edges, regions, ["air", "board", "chip"])


def inflow(x, y):
    """Parabolic (fully developed) velocity profile with the chosen mean speed."""
    s = (y - BOARD) / GAP
    return np.stack([6 * MEAN_SPEED * s * (1 - s), np.zeros_like(s)], axis=-1)


def outflow_traction(x, y):
    """Shear of the same developed profile at the outlet; the reference pressure there is zero."""
    s = (y - BOARD) / GAP
    return np.stack([np.zeros_like(s), VISCOSITY * 6 * MEAN_SPEED * (1 - 2 * s) / GAP], axis=-1)


def solve(cells_per_mm):
    mesh = channel_mesh(cells_per_mm)
    air = region_submesh(mesh, "air")  # its edges against the solids are tagged "interface"
    still = (0.0, 0.0)
    flow = solve_navier_stokes(air, mass_density=DENSITY, dynamic_viscosity=VISCOSITY,
                               prescribed_velocity={"inlet": inflow, "top": still, "interface": still},
                               traction={"outlet": outflow_traction})
    chip_area = (CHIP_X[1] - CHIP_X[0]) * (BOARD - CHIP_BOTTOM)
    heat = solve_conjugate_heat(mesh, thermal_conductivity=CONDUCTIVITY, volumetric_heat_capacity=HEAT_CAPACITY,
                                prescribed_velocity=flow, prescribed_temperature={"inlet": INLET_TEMPERATURE},
                                heat_source_density={"air": 0.0, "board": 0.0, "chip": CHIP_POWER / chip_area},
                                element_order=2)
    return mesh, air, flow, heat


def summary(mesh, air, flow, heat):
    temperature = heat.temperature[:mesh.num_nodes]
    chip_nodes = np.unique(mesh.triangles[mesh.regions == mesh.region_names.index("chip")])
    inlet = air.boundary["inlet"]
    capacity_flow = HEAT_CAPACITY["air"] * MEAN_SPEED * GAP  # W/(m K)
    return {"triangles": mesh.num_triangles,
            "reynolds_number": DENSITY * MEAN_SPEED * GAP / VISCOSITY,
            "maximum_speed": float(np.hypot(*flow.velocity.T).max()),
            "pressure_drop": float(flow.pressure[inlet].mean()),
            "chip_temperature_rise": float(temperature[chip_nodes].max() - INLET_TEMPERATURE),
            "expected_mean_outlet_rise": CHIP_POWER / capacity_flow,
            "outlet_heat_rate_per_depth": float(heat.outward_enthalpy_flow_per_depth["outlet"]
                                                - capacity_flow * INLET_TEMPERATURE)}


def draw(path, mesh, air, flow, heat):
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8.0, 3.6), dpi=150, sharex=True, layout="constrained")
    speed = np.hypot(*flow.velocity[:air.num_nodes].T)
    rise = heat.temperature[:mesh.num_nodes] - INLET_TEMPERATURE
    panels = [(top, air, speed, "Blues", "[m/s]", "Air speed"),
              (bottom, mesh, rise, "OrRd", "[K]", "Temperature above the inlet air")]
    for ax, m, values, cmap, label, title in panels:
        drawn = ax.tripcolor(m.nodes[:, 0] * 1e3, m.nodes[:, 1] * 1e3, m.triangles, values, shading="gouraud",
                             cmap=cmap, vmin=0, rasterized=True)
        fig.colorbar(drawn, ax=ax, label=label, shrink=0.8, aspect=10)
        ax.axhline(BOARD * 1e3, color="0.35", linewidth=0.8)
        x0, x1 = (1e3 * v for v in CHIP_X)
        ax.plot([x0, x0, x1, x1, x0], 1e3 * np.array([CHIP_BOTTOM, BOARD, BOARD, CHIP_BOTTOM, CHIP_BOTTOM]),
                color="0.1", linewidth=1.0)
        ax.set(title=title, ylabel="y [mm]", xlim=(0, LENGTH * 1e3), ylim=(0, (BOARD + GAP) * 1e3))
        ax.set_aspect("equal")
    top.text(1, BOARD * 5e2, "board", va="center", fontsize=8)
    top.text(5e2 * sum(CHIP_X), 5e2 * (BOARD + CHIP_BOTTOM), "chip", ha="center", va="center", fontsize=7)
    bottom.set_xlabel("x [mm]")
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh; numbers not converged")
    parser.add_argument("--output", default="chip_cooling_channel.png")
    options = parser.parse_args(argv)
    results = []
    for cells_per_mm in (1,) if options.quick else (1, 2, 4):
        solution = solve(cells_per_mm)
        values = summary(*solution)
        results.append(values)
        print(f"{values['triangles']:6d} triangles: chip rise {values['chip_temperature_rise']:.2f} K, "
              f"pressure drop {values['pressure_drop'] * 1e3:.2f} mPa")
    print(f"Reynolds number {values['reynolds_number']:.0f}, maximum speed {values['maximum_speed']:.3f} m/s")
    print(f"Heat leaving with the air {values['outlet_heat_rate_per_depth']:.3f} W/m of {CHIP_POWER:g} W/m; "
          f"mean outlet rise {values['expected_mean_outlet_rise']:.2f} K")
    draw(options.output, *solution)
    return results


if __name__ == "__main__":
    main()
