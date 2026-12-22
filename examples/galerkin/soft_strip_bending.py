# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A soft strip bent far by an end load: large deformation against linear theory (3D, SI units).

    python examples/galerkin/soft_strip_bending.py [--quick] [--output soft_strip_bending.png]

``--quick`` uses a coarse mesh and few load steps.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.integrate import solve_bvp  # noqa: E402

from galerkin.elasticity3d import solve_elasticity_3d  # noqa: E402
from galerkin.hyperelasticity3d import solve_neo_hookean_3d  # noqa: E402
from galerkin.mesh3d import box_mesh  # noqa: E402
from galerkin.quadratic_mesh3d import QuadraticMesh3D  # noqa: E402

LENGTH, WIDTH, THICKNESS = 0.100, 0.010, 0.005  # m
YOUNGS_MODULUS, POISSON_RATIO = 2.0e6, 0.3  # Pa, - (soft and compressible, approximate)
END_LOAD = 0.075  # N, downwards, spread over the free end; it keeps its direction as the strip turns


def elastica(force):
    """Tip position of a thin, inextensible beam under a dead end load, from its exact bending equation."""
    load = force * LENGTH**2 / (YOUNGS_MODULUS * WIDTH * THICKNESS**3 / 12)
    s = np.linspace(0, 1, 101)
    solution = solve_bvp(lambda s, y: [y[1], -load * np.cos(y[0])], lambda a, b: [a[0], b[1]], s, np.zeros((2, 101)),
                         tol=1e-10, max_nodes=100000)
    angle = solution.sol(np.linspace(0, 1, 2001))[0]
    return LENGTH * np.trapezoid(np.cos(angle), dx=1 / 2000), LENGTH * np.trapezoid(np.sin(angle), dx=1 / 2000)


def solve(cells, steps):
    """``cells`` along the thickness; second-order tetrahedra."""
    mesh = QuadraticMesh3D(box_mesh(LENGTH, WIDTH, THICKNESS, 20 * cells, 2 * cells, cells))
    shared = dict(youngs_modulus=YOUNGS_MODULUS, poisson_ratio=POISSON_RATIO,
                  prescribed_displacement={(int(n), axis): 0.0 for n in mesh.boundary["x0"] for axis in range(3)},
                  traction={"x1": (0.0, 0.0, -END_LOAD / (WIDTH * THICKNESS))})
    return mesh, solve_neo_hookean_3d(mesh, load_steps=steps, **shared), solve_elasticity_3d(mesh, **shared)


def summary(mesh, large, linear):
    tip = mesh.boundary["x1"]
    drop = np.array([-u[tip, 2].mean() for u in large.displacement_history])
    return {"tetrahedra": mesh.num_tets, "load_factor": np.array(large.load_factor), "tip_drop": drop,
            "tip_shift": float(-large.displacement[tip, 0].mean()), "linear_tip_drop": float(-linear.displacement[tip, 2].mean()),
            "support_force": float(large.reaction_force[:, 2].sum())}


def draw(path, mesh, large, linear, values):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 4.2), dpi=150, layout="constrained")
    # The side face y = 0 at five load levels, each six-node face drawn as its straight-sided triangle.
    faces = mesh.linear_mesh.tagged_faces["y0"]
    colors = ["#cce3fd", "#84b9f3", "#519ced", "#257de0", "#0e3d7e"]
    count = len(large.load_factor)
    shown = [round(count * share) - 1 for share in (0.2, 0.4, 0.6, 0.8, 1.0)]
    for color, k in zip(colors, shown):
        x, _, z = (mesh.nodes + large.displacement_history[k]).T * 1e3
        left.tripcolor(x, z, faces, np.zeros(len(faces)), cmap=matplotlib.colors.ListedColormap([color]))
        left.text(x[mesh.boundary["x1"]].mean() + 2, z[mesh.boundary["x1"]].mean(),
                  f"{1e3 * END_LOAD * large.load_factor[k]:.0f} mN", va="center", fontsize=8)
    rest = np.array([[0, 0], [LENGTH, 0], [LENGTH, THICKNESS], [0, THICKNESS], [0, 0]]) * 1e3
    left.plot(*rest.T, color="0.5", linewidth=1, linestyle="--")
    left.axvline(0, color="0.1", linewidth=4)
    left.set(xlabel="x [mm]", ylabel="z [mm]", title="Computed shape, true scale", xlim=(-2, 120), ylim=(-75, 15))
    left.set_aspect("equal")
    force = END_LOAD * np.append(0, values["load_factor"])
    right.plot(force * 1e3, force / END_LOAD * values["linear_tip_drop"] * 1e3, color="0.55", linewidth=2, linestyle="--",
               label="Linear theory (3D)")
    fine = np.linspace(1e-3, 1, 30) * END_LOAD
    right.plot(fine * 1e3, [elastica(f)[1] * 1e3 for f in fine], color="#257de0", linewidth=2, label="Thin beam, exact")
    right.plot(force * 1e3, np.append(0, values["tip_drop"]) * 1e3, "o", color="#f47230", markersize=5,
               label="Computed, large deformation")
    right.axhline(LENGTH * 1e3, color="0.7", linewidth=0.8)
    right.text(1, LENGTH * 1e3 + 1.5, "length of the strip", fontsize=8, color="0.35")
    right.set(xlabel="End load [mN]", ylabel="Tip drop [mm]", title="Linear theory fails early", xlim=(0, None),
              ylim=(0, None))
    right.legend(frameon=False, loc="lower right", fontsize=9)
    right.grid(color="0.9")
    right.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh and few load steps")
    parser.add_argument("--output", default="soft_strip_bending.png")
    options = parser.parse_args(argv)
    results = []
    beam_x, beam_drop = elastica(END_LOAD)
    for cells, steps in ((1, 5),) if options.quick else ((1, 10), (2, 10)):
        mesh, large, linear = solve(cells, steps)
        values = summary(mesh, large, linear) | {"beam_tip_drop": beam_drop}
        results.append(values)
        print(f"{values['tetrahedra']:5d} tetrahedra: tip drops {values['tip_drop'][-1] * 1e3:.2f} mm and moves back "
              f"{values['tip_shift'] * 1e3:.2f} mm; linear theory: drops {values['linear_tip_drop'] * 1e3:.2f} mm")
    print(f"Thin beam, exact: tip drops {beam_drop * 1e3:.2f} mm and moves back {(LENGTH - beam_x) * 1e3:.2f} mm")
    print("load [mN]  computed drop [mm]  linear drop [mm]  linear theory is off by")
    for factor, drop in zip(values["load_factor"], values["tip_drop"]):
        line = factor * values["linear_tip_drop"]
        print(f"{1e3 * factor * END_LOAD:9.1f}  {drop * 1e3:18.2f}  {line * 1e3:16.2f}  {100 * (line / drop - 1):+.1f} %")
    draw(options.output, mesh, large, linear, values)
    return results


if __name__ == "__main__":
    main()
