# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Light focused by a glass rod whose refractive index falls away from its axis (3D ray tracing, SI units).

    python examples/galerkin/graded_rod_lens.py [--quick] [--output graded_rod_lens.png]

``--quick`` uses long steps and few rays.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from galerkin.mesh3d import Mesh3D, box_mesh  # noqa: E402
from galerkin.ray_tracing import trace_rays_3d  # noqa: E402

FRONT, ROD, BEHIND, SIDE = 1e-3, 4e-3, 2e-3, 2.4e-3  # m: air, rod and air along x; side of the square section
# index^2 = AXIS_INDEX^2 (1 - (GRADING r)^2) at the distance r from the axis
AXIS_INDEX, GRADING = 1.6, 300.0  # -, 1/m


def rod_index(points):
    """Index and its gradient at (P, 3) points."""
    y, z = points[:, 1] - SIDE / 2, points[:, 2] - SIDE / 2
    index = AXIS_INDEX * np.sqrt(1 - GRADING**2 * (y**2 + z**2))
    slope = -((AXIS_INDEX * GRADING) ** 2) / index
    return index, np.column_stack([np.zeros_like(index), slope * y, slope * z])


def exact_focus(height):
    """Where a ray that enters parallel to the axis at ``height`` crosses it, measured from the rod's far face."""
    entry = AXIS_INDEX * np.sqrt(1 - (GRADING * height) ** 2)  # index times the slope along the axis stays at this value
    turn = AXIS_INDEX * GRADING * ROD / entry  # the ray swings like a pendulum; this is its phase at the far face
    distance, sideways = height * np.cos(turn), -height * AXIS_INDEX * GRADING * np.sin(turn)
    return -distance * np.sqrt(1 - sideways**2) / sideways


def solve(step, heights):
    length = FRONT + ROD + BEHIND
    box = box_mesh(length, SIDE, SIDE, round(length / 1e-3), 3, 3)  # 1 mm cells: keep the three lengths whole mm
    x = box.nodes[box.tets].mean(axis=1)[:, 0]
    region = ((x > FRONT) & (x < FRONT + ROD)).astype(int)
    mesh = Mesh3D(box.nodes, box.tets, regions=region, region_names=["air", "rod"], tagged_faces=box.tagged_faces)
    start = np.column_stack([np.full(len(heights), 1e-6), SIDE / 2 + heights, np.full(len(heights), SIDE / 2)])
    return trace_rays_3d(mesh, position=start, ray_direction=(1.0, 0.0, 0.0), step_length=step,
                         refractive_index={"air": 1.0, "rod": rod_index})


def crossing(path):
    """Where a path crosses the axis, measured from the rod's far face."""
    x, y = path[:, 0], path[:, 1] - SIDE / 2
    i = np.flatnonzero(np.sign(y[1:]) != np.sign(y[:-1]))[0]
    return float(x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i]) - FRONT - ROD)


def draw(path, rays, heights, places):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.8), dpi=150, layout="constrained",
                                      gridspec_kw={"width_ratios": [1.7, 1]})
    y = np.linspace(-SIDE / 2, SIDE / 2, 200)
    index = AXIS_INDEX * np.sqrt(1 - (GRADING * y) ** 2)
    shown = left.imshow(index[:, None], extent=(1, 5, -1.2, 1.2), aspect="auto", cmap="Blues", origin="lower",
                        vmin=index.min() - 0.03, vmax=AXIS_INDEX + 0.03)
    fig.colorbar(shown, ax=left, label="Refractive index of the rod [-]")
    for k in range(len(heights)):
        ray = rays.path(k)
        left.plot(ray[:, 0] * 1e3, (ray[:, 1] - SIDE / 2) * 1e3, color="#f47230", linewidth=1.2)
    left.set(xlabel="x [mm]", ylabel="Distance from the axis [mm]", xlim=(0, 7), ylim=(-1.2, 1.2),
             title="Rays bend towards the higher index")
    upper = heights > 0
    fine = np.linspace(0.02e-3, heights.max(), 100)
    right.plot(fine * 1e3, exact_focus(fine) * 1e3, color="#257de0", linewidth=2, label="Exact")
    right.plot(heights[upper] * 1e3, places[upper] * 1e3, "o", color="#f47230", markersize=5, label="Computed")
    right.set(xlabel="Entry height of the ray [mm]", ylabel="Focus behind the rod [mm]", ylim=(0, None), xlim=(0, None),
              title="Outer rays cross the axis earlier")
    right.legend(frameon=False, loc="lower left")
    right.grid(color="0.92")
    right.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="long steps and few rays")
    parser.add_argument("--output", default="graded_rod_lens.png")
    options = parser.parse_args(argv)
    one_side = np.linspace(0.1e-3, 0.9e-3, 3 if options.quick else 9)
    heights = np.concatenate([-one_side[::-1], one_side])
    exact = exact_focus(abs(heights))
    results = []
    for step in (4e-4,) if options.quick else (4e-4, 2e-4, 1e-4, 5e-5):
        rays = solve(step, heights)
        places = np.array([crossing(rays.path(k)) for k in range(len(heights))])
        values = {"step": step, "focus": places, "exact": exact, "largest_error": float(abs(places - exact).max()),
                  "lost": int(np.sum(np.asarray(rays.status) != "escaped"))}
        results.append(values)
        print(f"step {step * 1e3:.2f} mm: focus {places[-1] * 1e3:.4f} mm for the outermost ray and "
              f"{places[len(one_side)] * 1e3:.4f} mm for the innermost; largest error {values['largest_error'] * 1e6:.2f} µm")
    print(f"Exact: {exact[-1] * 1e3:.4f} mm and {exact[len(one_side)] * 1e3:.4f} mm")
    draw(options.output, rays, heights, places)
    return results


if __name__ == "__main__":
    main()
