# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Find the stiffest layout of a cantilever for a given amount of material (2D, per metre of depth, SI units).

    python examples/galerkin/cantilever_layout.py [--quick] [--output cantilever_layout.png]

``--quick`` stops after a few updates on a coarse mesh: the layout is NOT converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from galerkin.mesh import rectangle_mesh  # noqa: E402
from galerkin.topology_optimization import optimize_compliance  # noqa: E402

LENGTH, HEIGHT = 2.0, 1.0  # m
YOUNGS_MODULUS, POISSON_RATIO = 200e9, 0.3  # Pa, -
EDGE_LOAD = 1e6  # Pa, downward shear on the whole right edge
VOLUME_FRACTION, FILTER_RADIUS = 0.4, 0.08  # share of the area that may be solid, m


def solve(cells, tolerance, limit):
    mesh = rectangle_mesh(LENGTH, HEIGHT, 2 * cells, cells)
    return mesh, optimize_compliance(
        mesh, youngs_modulus=YOUNGS_MODULUS, poisson_ratio=POISSON_RATIO, plane="stress",
        prescribed_displacement={("left", 0): 0.0, ("left", 1): 0.0}, traction={"right": (0.0, -EDGE_LOAD)},
        volume_fraction=VOLUME_FRACTION, filter_radius=FILTER_RADIUS, relative_tolerance=tolerance,
        iteration_limit=limit)


def draw(path, mesh, result, converged):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 3.4), dpi=150, layout="constrained",
                                      gridspec_kw={"width_ratios": [1.6, 1]})
    drawn = left.tripcolor(mesh.nodes[:, 0], mesh.nodes[:, 1], mesh.triangles, result.filtered_density,
                           cmap="Greys", vmin=0, vmax=1, rasterized=True)
    fig.colorbar(drawn, ax=left, label="Material density [-]", shrink=0.8)
    left.plot([0, 0], [0, HEIGHT], color="#257de0", linewidth=5, clip_on=False)
    left.annotate("", xy=(LENGTH + 0.07, 0.3), xytext=(LENGTH + 0.07, 0.7), annotation_clip=False,
                  arrowprops={"arrowstyle": "-|>", "color": "#f47230", "linewidth": 2})
    left.set(xlabel="x [m]", ylabel="y [m]", xlim=(0, LENGTH), ylim=(0, HEIGHT),
             title="Layout" if converged else "Layout (NOT converged)")
    left.set_aspect("equal")
    right.plot(np.arange(len(result.compliance_per_depth)), result.compliance_per_depth, color="#257de0", linewidth=2)
    right.set(xlabel="Update", ylabel="Compliance [J/m]", title="Lower is stiffer", ylim=(0, None), xlim=(0, None))
    right.grid(color="0.9")
    right.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="a few updates on a coarse mesh; not converged")
    parser.add_argument("--output", default="cantilever_layout.png")
    options = parser.parse_args(argv)
    results = []
    for cells, limit in ((15, 15),) if options.quick else ((20, 1000), (40, 1000)):
        mesh, result = solve(cells, 1e-2, limit)
        converged = result.reason != "iteration_limit"
        rho = result.filtered_density
        values = {"triangles": mesh.num_triangles, "converged": converged, "updates": result.iteration_count,
                  "initial_compliance": float(result.compliance_per_depth[0]),
                  "final_compliance": float(result.compliance_per_depth[-1]),
                  "volume_fraction": float(result.volume_fraction[-1]),
                  "grayness": float(4 * np.average(rho * (1 - rho), weights=mesh.areas()))}
        results.append(values)
        print(f"{values['triangles']:5d} triangles: {values['updates']} updates, compliance "
              f"{values['initial_compliance']:.2f} -> {values['final_compliance']:.3f} J/m, "
              f"volume fraction {values['volume_fraction']:.6f}, grayness {values['grayness']:.2f}")
        print(f"      stopped by: {result.reason}" + ("" if converged else " -- NOT CONVERGED, do not use this layout"))
    draw(options.output, mesh, result, converged)
    return results


if __name__ == "__main__":
    main()
