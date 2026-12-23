# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A silicon beam pulled down by a voltage until it snaps (2D, per metre of depth, SI units).

    python examples/galerkin/beam_pull_in.py [--quick] [--output beam_pull_in.png]

``--quick`` uses a coarse mesh whose numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.constants import epsilon_0  # noqa: E402

from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d  # noqa: E402
from galerkin.mesh import Mesh, rectangle_mesh  # noqa: E402

LENGTH, THICKNESS, GAP = 100e-6, 2e-6, 1e-6  # m
YOUNGS_MODULUS, POISSON_RATIO = 169e9, 0.06  # Pa, - (silicon, approximate)


def beam_mesh(level):
    """The gap (below) and the beam (above): 24 x (2 + 4) rectangles on level 0, halved on each level."""
    n = 2**level
    grid = rectangle_mesh(LENGTH, 6 * n, 24 * n, 6 * n)  # rows of height 1: 2 n in the gap, 4 n in the beam
    row = grid.nodes[:, 1]
    # Give the rows their real heights, so that the surface of the beam is a mesh line for any gap and thickness.
    height = np.where(row <= 2 * n, row / (2 * n) * GAP, GAP + (row - 2 * n) / (4 * n) * THICKNESS)
    beam = row[grid.triangles].mean(axis=1) > 2 * n
    ends = np.concatenate([grid.boundary_edges["left"], grid.boundary_edges["right"]])
    clamps, ground = ends[row[ends].mean(axis=1) > 2 * n], grid.boundary_edges["bottom"]
    return Mesh(np.column_stack([grid.nodes[:, 0], height]), grid.triangles,
                {"clamps": np.unique(clamps), "ground": np.unique(ground)}, {"clamps": clamps, "ground": ground},
                beam.astype(int), ["gap", "solid"])


def solve(level):
    mesh = beam_mesh(level)
    return mesh, electrostatic_actuation_path_2d(
        mesh, youngs_modulus=YOUNGS_MODULUS, poisson_ratio=POISSON_RATIO, ground=mesh.boundary["ground"],
        prescribed_displacement={"clamps": (0, 0)})


def plate_estimate():
    """Pull-in voltage of a stiff plate on a spring as stiff as the beam's middle under an even load."""
    modulus = YOUNGS_MODULUS / (1 - POISSON_RATIO**2)
    spring = 384 * modulus * THICKNESS**3 / 12 / LENGTH**4  # N/m^3: even pressure over deflection
    return float(np.sqrt(8 * spring * GAP**3 / (27 * epsilon_0)))


def middle_drop(mesh, path):
    """Downward movement of the middle of the beam's underside, for every state of the curve."""
    node = int(np.argmin(np.hypot(mesh.nodes[:, 0] - LENGTH / 2, mesh.nodes[:, 1] - GAP)))
    return -path.displacement[:, node, 1]


def draw(path, mesh, curve):
    volts, drop = curve.electric_potential, middle_drop(mesh, curve)
    top = int(np.argmax(volts))
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 3.8), dpi=150, layout="constrained")
    moved = mesh.nodes + curve.displacement[top, :mesh.num_nodes]
    beam = mesh.triangles[mesh.regions == mesh.region_names.index("solid")]
    left.tripcolor(moved[:, 0] * 1e6, moved[:, 1] * 1e6, beam, np.zeros(len(beam)), rasterized=True,
                   cmap=matplotlib.colors.ListedColormap(["#84b9f3"]))
    left.axhline(0, color="0.1", linewidth=4)
    left.axhline(GAP * 1e6, color="0.5", linewidth=0.8, linestyle="--")
    left.text(50, 0.12, "ground, 0 V", ha="center", fontsize=9)
    left.set(xlabel="x [µm]", ylabel="Height [µm]", xlim=(0, LENGTH * 1e6), ylim=(-0.05, 3.3),
             title=f"Beam at pull-in, {volts[top]:.1f} V (height stretched)")
    share = drop / GAP
    right.plot(volts[:top + 1], share[:top + 1], "o-", color="#257de0", linewidth=2, markersize=4, label="Stable")
    right.plot(volts[top:], share[top:], "o--", color="#f47230", linewidth=2, markersize=4, label="Unstable")
    right.axvline(plate_estimate(), color="0.6", linewidth=1)
    right.text(plate_estimate() - 2, 0.55, "plate on\na spring", ha="right", fontsize=9, color="0.35")
    right.set(xlabel="Voltage [V]", ylabel="Drop of the middle / gap [-]", title="No equilibrium beyond the turning point",
              xlim=(0, 1.12 * volts[top]), ylim=(0, None))
    right.legend(frameon=False, loc="upper left")
    right.grid(color="0.9")
    right.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh; not converged")
    parser.add_argument("--output", default="beam_pull_in.png")
    options = parser.parse_args(argv)
    results = []
    for level in (0,) if options.quick else (0, 1):
        mesh, curve = solve(level)
        top = int(np.argmax(curve.electric_potential))
        values = {"triangles": mesh.num_triangles, "pull_in_voltage": float(curve.pull_in_electric_potential),
                  "usable_voltage": float(curve.stability_limit_electric_potential),
                  "drop_at_pull_in": float(middle_drop(mesh, curve)[top] / GAP)}
        results.append(values)
        print(f"{values['triangles']:5d} triangles: pull-in at {values['pull_in_voltage']:.2f} V, "
              f"middle {100 * values['drop_at_pull_in']:.1f} % of the gap down")
    print(f"Limit of stable states {values['usable_voltage']:.2f} V ({curve.stability_limit_reason})")
    print(f"Plate on a spring: {plate_estimate():.1f} V, 33.3 % of the gap")
    draw(options.output, mesh, curve)
    return results


if __name__ == "__main__":
    main()
