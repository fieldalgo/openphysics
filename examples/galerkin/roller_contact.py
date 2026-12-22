# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A rigid roller pressed into an elastic block, against Hertz's formula (2D, per metre of depth, SI units).

    python examples/galerkin/roller_contact.py [--quick] [--output roller_contact.png]

``--quick`` uses a coarse mesh whose numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from galerkin.contact2d import ContactPair2D, ElasticBody2D, RigidSurface2D, solve_frictionless_contact_2d  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402

RADIUS, PRESS = 0.050, 10e-6  # m: roller radius, and how far it moves down after first touch
HALF_WIDTH, HEIGHT = 0.040, 0.040  # m, block
YOUNGS_MODULUS, POISSON_RATIO = 70e9, 0.33  # Pa, - (aluminium, approximate)
FINE = 0.0010  # m: half width and depth of the finely meshed zone under the roller


def graded(fine, size, end):
    """0 to ``end``: equal cells of ``size`` up to ``fine``, then cells that grow by about 30 % each."""
    points = list(np.linspace(0, fine, round(fine / size) + 1))
    while points[-1] < end:
        size *= 1.3
        points.append(points[-1] + size)
    points = np.array(points)
    outer = points > fine * (1 + 1e-9)
    points[outer] = fine + (points[outer] - fine) * (end - fine) / (points[-1] - fine)
    return points


def halved(points, times):
    """The coordinates with every cell cut in half, ``times`` times over."""
    for _ in range(times):
        points = np.insert(points, np.arange(1, len(points)), (points[1:] + points[:-1]) / 2)
    return points


def block_mesh(level):
    """The block below y = 0, with edge tag "top": 0.1 mm cells under the roller, halved on each level."""
    half = halved(graded(FINE, 1e-4, HALF_WIDTH), level)
    x, y = np.concatenate([-half[:0:-1], half]), -halved(graded(FINE, 1e-4, HEIGHT), level)[::-1]
    X, Y = np.meshgrid(x, y)
    node = np.arange(X.size).reshape(X.shape)
    a, b, c, d = node[:-1, :-1].ravel(), node[:-1, 1:].ravel(), node[1:, 1:].ravel(), node[1:, :-1].ravel()
    # One diagonal direction throughout: where the direction changes, the pressure of that surface node is off.
    triangles = np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])])
    edges = {"top": np.column_stack([node[-1, :-1], node[-1, 1:]])}
    return Mesh(np.column_stack([X.ravel(), Y.ravel()]), triangles, {"top": node[-1], "bottom": node[0]}, edges)


def solve(level):
    mesh = block_mesh(level)
    held = {(int(n), axis): 0.0 for n in mesh.boundary["bottom"] for axis in (0, 1)}
    block = ElasticBody2D(mesh, youngs_modulus=YOUNGS_MODULUS, poisson_ratio=POISSON_RATIO, prescribed_displacement=held)
    x = np.linspace(-0.004, 0.004, 4001)
    roller = RigidSurface2D(np.column_stack([x, RADIUS - np.sqrt(RADIUS**2 - x**2)]),
                            prescribed_displacement=(0.0, -PRESS))
    return mesh, solve_frictionless_contact_2d([block], [ContactPair2D((0, "top"), roller)], plane="strain")


def hertz(force):
    """Half width of the contact and peak pressure for a force per metre, for a half-space."""
    modulus = YOUNGS_MODULUS / (1 - POISSON_RATIO**2)
    half_width = np.sqrt(4 * force * RADIUS / (np.pi * modulus))
    return half_width, 2 * force / (np.pi * half_width)


def draw(path, mesh, result, half_width, peak):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 3.8), dpi=150, layout="constrained")
    x, y = mesh.nodes.T * 1e3
    sxx, syy, sxy = result.stress[0].T
    shear = np.hypot((sxx - syy) / 2, sxy)  # largest shear stress in the plane
    drawn = left.tripcolor(x, y, mesh.triangles, shear * 1e-6, cmap="Purples", vmin=0, rasterized=True)
    fig.colorbar(drawn, ax=left, label="Largest in-plane shear stress [MPa]")
    arc = np.linspace(-0.001, 0.001, 200)
    left.plot(arc * 1e3, (RADIUS - np.sqrt(RADIUS**2 - arc**2) - PRESS) * 1e3, color="0.1", linewidth=1.5)
    left.text(0, 0.06, "rigid roller", ha="center", fontsize=9)
    left.set(xlabel="x [mm]", ylabel="y [mm]", xlim=(-1, 1), ylim=(-1.2, 0.15), title="Stress under the roller")
    left.set_aspect("equal")
    contact = result.contact[0]
    fine = np.linspace(-half_width, half_width, 400)
    right.plot(fine * 1e3, peak * np.sqrt(1 - (fine / half_width) ** 2) * 1e-6, color="#257de0", linewidth=2,
               label="Hertz, same force")
    shown = abs(contact.coordinates[:, 0]) < 1.6 * half_width
    right.plot(contact.coordinates[shown, 0] * 1e3, contact.contact_pressure[shown] * 1e-6, "o", color="#f47230",
               markersize=4, label="Computed")
    right.set(xlabel="x [mm]", ylabel="Contact pressure [MPa]", title="Pressure between roller and block",
              ylim=(0, 1.3 * peak * 1e-6))
    right.legend(frameon=False, loc="upper right")
    right.grid(color="0.9")
    right.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh; numbers not converged")
    parser.add_argument("--output", default="roller_contact.png")
    options = parser.parse_args(argv)
    results = []
    for level in (0,) if options.quick else (0, 1, 2):
        mesh, result = solve(level)
        contact = result.contact[0]
        force = -float(contact.contact_force_per_depth[1])  # the roller pushes the block down
        half_width, peak = hertz(force)
        sxx, syy, sxy = result.stress[0].T
        shear = np.hypot((sxx - syy) / 2, sxy)
        deepest = int(np.argmax(shear))
        values = {"triangles": mesh.num_triangles, "force_per_depth": force,
                  "support_force_per_depth": float(result.reaction_force_per_depth[0][:, 1].sum()),
                  "contact_width": float(contact.contact_width), "hertz_width": 2 * half_width,
                  "peak_pressure": float(contact.contact_pressure.max()), "hertz_peak": peak,
                  "peak_shear": float(shear[deepest]),
                  "peak_shear_depth": -float(mesh.nodes[mesh.triangles[deepest], 1].mean())}
        results.append(values)
        print(f"{values['triangles']:6d} triangles: force {force * 1e-3:.2f} kN/m, "
              f"contact width {values['contact_width'] * 1e3:.3f} mm (Hertz {2e3 * half_width:.3f}), "
              f"peak pressure {values['peak_pressure'] * 1e-6:.1f} MPa (Hertz {peak * 1e-6:.1f})")
    print(f"Largest shear stress {values['peak_shear'] * 1e-6:.1f} MPa, "
          f"{values['peak_shear_depth'] * 1e3:.2f} mm below the surface")
    draw(options.output, mesh, result, half_width, peak)
    return results


if __name__ == "__main__":
    main()
