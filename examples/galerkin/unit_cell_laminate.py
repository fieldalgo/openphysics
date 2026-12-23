# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Effective stiffness, conductivity and thermal expansion of a copper-in-resin cell, against laminate theory.

The cell is 100 x 100 x 100 um: resin with a 40 um copper layer in the middle. The layer is first a full sheet, which
laminate theory describes exactly, then an 80 um square pad (64 % copper cover), which it does not. The material
constants are approximate example inputs.

    python examples/galerkin/unit_cell_laminate.py [--cells 10] [--figure unit_cell_laminate.png]
"""
import argparse

import numpy as np

from galerkin.homogenization import homogenize_conductivity, homogenize_thermal_expansion
from galerkin.mesh3d import Mesh3D, box_mesh
from refsol.homogenization import laminate_conductivity_3d, laminate_stiffness_3d

UM = 1e-6
SIDE, LAYER, PAD = 100*UM, 40*UM, 80*UM
NAMES = ("resin", "copper")
YOUNG, POISSON = (3.5e9, 120e9), (0.35, 0.34)           # Pa, -
CONDUCTIVITY, EXPANSION = (0.25, 400.0), (60e-6, 17e-6)  # W/(m K), 1/K
ROWS = ("k in plane, W/(m K)", "k through, W/(m K)", "E in plane, GPa", "E through, GPa", "expansion in plane, ppm/K",
        "expansion through, ppm/K")


def table(values):
    return dict(zip(NAMES, values))


def cell(width, cells):
    """The cell with a copper square of side ``width`` (``SIDE``: a full sheet) in ``cells`` cubes per side."""
    mesh = box_mesh(SIDE, SIDE, SIDE, cells, cells, cells)
    x, y, z = np.abs(mesh.nodes[mesh.tets].mean(axis=1) - SIDE/2).T
    copper = (z < LAYER/2) & (np.maximum(x, y) < width/2)
    return Mesh3D(mesh.nodes, mesh.tets, regions=copper.astype(int), region_names=list(NAMES))


def rows(conductivity, stiffness, expansion):
    """The six numbers of ROWS from the tensors (z is the layer normal)."""
    compliance = np.linalg.inv(stiffness)
    return np.array([conductivity[0, 0], conductivity[2, 2], 1e-9/compliance[0, 0], 1e-9/compliance[2, 2],
                     1e6*expansion[0], 1e6*expansion[2]])


def solve(mesh):
    """(rows, expansion result) of one periodic cell."""
    heat = homogenize_conductivity(mesh, thermal_conductivity=table(CONDUCTIVITY))
    solid = homogenize_thermal_expansion(mesh, youngs_modulus=table(YOUNG), poisson_ratio=table(POISSON),
                                         linear_expansion_coefficient=table(EXPANSION))
    return rows(heat.thermal_conductivity, solid.elasticity_tensor, solid.linear_expansion_coefficient), solid


def laminate(copper):
    """The same numbers for flat layers with the volume fraction ``copper``, from closed forms."""
    layers = np.array([1 - copper, copper])
    turn = [2, 1, 0, 5, 4, 3]                            # the references stack along x, the cell along z
    stiffness = laminate_stiffness_3d(youngs_modulus=YOUNG, poisson_ratio=POISSON, thickness=layers)[np.ix_(turn, turn)]
    conductivity = laminate_conductivity_3d(thermal_conductivity=CONDUCTIVITY, thickness=layers)[::-1, ::-1]
    young, poisson, alpha = map(np.array, (YOUNG, POISSON, EXPANSION))
    weight = layers*young/(1 - poisson)                  # free layers share the in-plane strain and carry no net force
    along = weight @ alpha/weight.sum()
    through = layers @ (alpha - 2*poisson/(1 - poisson)*(along - alpha))
    return rows(conductivity, stiffness, [along, along, through])


def figure(path, mesh, solid, ratio):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    ink, quiet, blue = "#191919", "#666666", "#257de0"
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), dpi=160, layout="constrained")
    # von Mises stress of the free cell, 1 K warmer, in the elements just above the middle plane
    s = solid.stress
    mises = np.sqrt(((s[:, 0] - s[:, 1])**2 + (s[:, 1] - s[:, 2])**2 + (s[:, 2] - s[:, 0])**2)/2
                    + 3*(s[:, 3:]**2).sum(axis=1))
    n = round(len(mesh.tets)**(1/3)/6**(1/3))
    index = np.floor(mesh.nodes[mesh.tets].mean(axis=1)/SIDE*n).astype(int)
    plane = index[:, 2] == n//2
    total = np.zeros((n, n))
    np.add.at(total, (index[plane, 1], index[plane, 0]), mises[plane]/6)       # six equal tetrahedra per cube
    ramp = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
    image = left.imshow(total/1e6, extent=(0, 100, 0, 100), origin="lower", cmap=ramp, vmin=0)
    edge = (SIDE - PAD)/2/UM
    left.add_patch(plt.Rectangle((edge, edge), PAD/UM, PAD/UM, fill=False, color=ink, lw=1.2))
    left.annotate("copper pad", (edge + 3, 100 - edge - 8), color=ink, fontsize=9)
    left.set(xlabel="x, µm", ylabel="y, µm", title="Stress in the free cell, 1 K warmer")
    fig.colorbar(image, ax=left, label="von Mises stress, MPa", shrink=.9)
    y = np.arange(len(ROWS))[::-1]
    right.axvline(1, color=quiet, lw=1)
    right.hlines(y, 1, ratio, color=blue, lw=2)
    right.plot(ratio, y, "o", color=blue, ms=8)
    for value, at in zip(ratio, y):
        right.annotate(f"{value:.3g}", (value, at), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=9,
                       color=ink, bbox=dict(facecolor="white", edgecolor="none", pad=.5))
    right.set_xscale("log")
    right.set(yticks=y, yticklabels=[row.split(",")[0] for row in ROWS], ylim=(-.6, len(ROWS) - .3), xlim=(.004, 3),
              xlabel="pad cell / laminate with the same copper volume", title="How far the laminate is off")
    right.grid(axis="x", color="#e1e0d9", lw=.6)
    right.set_axisbelow(True)
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cells", type=int, default=10, help="cubes per side, a multiple of 10 (default 10)")
    parser.add_argument("--figure", default=None, help="also draw the pad cell here (needs matplotlib)")
    args = parser.parse_args(argv)
    if args.cells < 10 or args.cells % 10:
        parser.error("--cells must be a multiple of 10: the copper faces lie on tenths of the cell")
    sheet, _ = solve(cell(SIDE, args.cells))
    mesh = cell(PAD, args.cells)
    pad, solid = solve(mesh)
    copper = LAYER/SIDE
    columns = np.array([sheet, laminate(copper), pad, laminate(copper*(PAD/SIDE)**2)])
    print(f"{'':26}{'sheet cell':>12}{'laminate':>12}{'pad cell':>12}{'laminate*':>12}")
    for name, *values in zip(ROWS, *columns):
        print(f"{name:26}" + "".join(f"{v:12.5g}" for v in values))
    print("* the copper of the pad, spread into a sheet")
    if args.figure:
        figure(args.figure, mesh, solid, columns[2]/columns[3])
    return columns


if __name__ == "__main__":
    main()
