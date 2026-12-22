# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Oil set in motion by a shaft that starts to turn, against the exact solution (2D transient flow, SI units).

    python examples/galerkin/shaft_spin_up.py [--quick] [--output shaft_spin_up.png]

``--quick`` uses a coarse mesh and few time steps; its numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import trapezoid  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import j1, y1  # noqa: E402

from galerkin.mesh import annulus_mesh  # noqa: E402
from galerkin.transient_navier_stokes import solve_transient_navier_stokes  # noqa: E402

SHAFT, HOUSING = 0.010, 0.020  # m, radii
SPIN = 10.0  # rad/s, counter-clockwise, reached at once at time 0
DENSITY, VISCOSITY = 900.0, 0.09  # oil, kg/m^3 and Pa s
END_TIME = 0.4  # s
SHOWN = (0.02, 0.08, 0.40)  # s, the instants in the picture


def exact_speed(radius, time):
    """Speed around the shaft: the steady profile minus modes that die out, each a pair of Bessel functions."""
    steady = lambda r: SPIN * SHAFT**2 / (HOUSING**2 - SHAFT**2) * (HOUSING**2 / r - r)  # noqa: E731
    mode = lambda b, r: j1(b * r) * y1(b * SHAFT) - j1(b * SHAFT) * y1(b * r)  # noqa: E731
    gap, r = HOUSING - SHAFT, np.linspace(SHAFT, HOUSING, 4001)
    speed = steady(np.asarray(radius, dtype=float))
    for n in range(1, 41):  # each root lies close to n pi / gap
        root = brentq(lambda b: mode(b, HOUSING), (n - 0.4) * np.pi / gap, (n + 0.4) * np.pi / gap)
        share = trapezoid(r * steady(r) * mode(root, r), r) / trapezoid(r * mode(root, r) ** 2, r)
        speed = speed - share * mode(root, radius) * np.exp(-VISCOSITY / DENSITY * root**2 * time)
    return speed


def solve(cells, steps):
    """``cells`` across the gap and six times as many around it."""
    mesh = annulus_mesh(SHAFT, HOUSING, cells, 6 * cells)
    flow = solve_transient_navier_stokes(
        mesh, mass_density=DENSITY, dynamic_viscosity=VISCOSITY, time=np.linspace(0, END_TIME, steps + 1),
        initial_velocity=lambda x, y: np.zeros(np.shape(x) + (2,)),
        prescribed_velocity={"inner": lambda x, y, t: SPIN * np.stack([-y, x], axis=-1), "outer": (0.0, 0.0)})
    return mesh, flow


def around(mesh, flow, time):
    """Radius and speed around the shaft at every node, at one stored instant."""
    x, y = mesh.nodes.T
    u, v = flow.velocity[int(np.argmin(abs(flow.time - time))), :mesh.num_nodes].T
    radius = np.hypot(x, y)
    return radius, (x * v - y * u) / radius


def draw(path, mesh, flow):
    fig, axes = plt.subplots(1, 4, figsize=(11.0, 3.3), dpi=150, layout="constrained",
                             gridspec_kw={"width_ratios": [1, 1, 1, 1.5]})
    top = SPIN * SHAFT
    fine = np.linspace(SHAFT, HOUSING, 200)
    for ax, time, color in zip(axes, SHOWN, ("#84b9f3", "#257de0", "#0e3d7e")):
        radius, speed = around(mesh, flow, time)
        drawn = ax.tripcolor(mesh.nodes[:, 0] * 1e3, mesh.nodes[:, 1] * 1e3, mesh.triangles, speed, shading="gouraud",
                             cmap="Blues", vmin=0, vmax=top, rasterized=True)
        ax.add_patch(plt.Circle((0, 0), SHAFT * 1e3, facecolor="0.8", edgecolor="0.3", linewidth=0.8))
        ax.add_patch(plt.Circle((0, 0), HOUSING * 1e3, fill=False, edgecolor="0.3", linewidth=0.8))
        ax.text(0, 0, "shaft", ha="center", va="center", fontsize=9)
        ax.set(title=f"{time:.2f} s", xlabel="x [mm]", xlim=(-21, 21), ylim=(-21, 21))
        ax.set_aspect("equal")
        axes[3].plot(fine * 1e3, exact_speed(fine, time) * 1e3, color=color, linewidth=2, label=f"{time:.2f} s")
        at = np.unique(np.round(radius, 9))
        axes[3].plot(at * 1e3, [1e3 * speed[abs(radius - r) < 1e-8].mean() for r in at], "o", color=color, markersize=4)
    axes[0].set_ylabel("y [mm]")
    fig.colorbar(drawn, ax=axes[:3], label="Speed [m/s]", shrink=0.8)
    axes[3].set(xlabel="Radius [mm]", ylabel="Speed [mm/s]", title="Lines: exact, dots: computed", ylim=(0, None))
    axes[3].legend(frameon=False)
    axes[3].grid(color="0.9")
    axes[3].spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh and few time steps")
    parser.add_argument("--output", default="shaft_spin_up.png")
    options = parser.parse_args(argv)
    results = []
    for cells, steps in ((4, 20),) if options.quick else ((4, 20), (6, 40), (8, 80)):
        mesh, flow = solve(cells, steps)
        errors = []
        for time in SHOWN:
            radius, speed = around(mesh, flow, time)
            errors.append(float(abs(speed - exact_speed(radius, time)).max() / (SPIN * SHAFT)))
        results.append({"triangles": mesh.num_triangles, "steps": steps, "errors": errors})
        print(f"{mesh.num_triangles:5d} triangles, {steps:3d} steps: largest error "
              + ", ".join(f"{100 * e:.2f} % at {t:.2f} s" for e, t in zip(errors, SHOWN)) + " (of the shaft's speed)")
    middle = (SHAFT + HOUSING) / 2
    print("mid-gap speed, exact: " + ", ".join(f"{1e3 * float(exact_speed(middle, t)):.2f} mm/s at {t:.2f} s" for t in SHOWN))
    draw(options.output, mesh, flow)
    return results


if __name__ == "__main__":
    main()
