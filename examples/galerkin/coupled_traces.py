# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Capacitance and coupling of two traces on a circuit board (2D section, per metre of length, SI units).

    python examples/galerkin/coupled_traces.py [--quick] [--output coupled_traces.png]

``--quick`` uses a coarse mesh and two gaps; its numbers are not converged.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.constants import epsilon_0  # noqa: E402

from galerkin import capacitance_matrix, solve_electrostatics  # noqa: E402
from galerkin.mesh import Mesh  # noqa: E402

TRACE, BOARD = 3.0e-3, 1.6e-3  # m: trace width, board thickness; the ground plane is the board's underside
BOARD_PERMITTIVITY = 4.3  # relative, typical of FR-4
GAP = 1.0e-3  # m, between the traces in the picture
MARGIN = 40e-3  # m: air above the board and board and air beside the traces


def graded(length, size, ends):
    """0 to ``length`` with cells of about ``size`` at the chosen ends, growing by about 25 % away from them."""
    if ends == "both":
        half = graded(length / 2, size, "start")
        return np.concatenate([half, length - half[-2::-1]])
    steps = [size]
    while sum(steps) < length:
        steps.append(steps[-1] * 1.25)
    points = np.concatenate([[0], np.cumsum(steps)]) * length / sum(steps)
    return points if ends == "start" else length - points[::-1]


def halved(points, times):
    """The coordinates with every cell cut in half, ``times`` times over."""
    for _ in range(times):
        points = np.insert(points, np.arange(1, len(points)), (points[1:] + points[:-1]) / 2)
    return points


def board_mesh(gap, level):
    """Rectangles cut into triangles, 0.2 mm at the trace edges on level 0; each level halves every cell."""
    size = 2e-4
    pieces = [(MARGIN, "end"), (TRACE, "both"), (gap, "both"), (TRACE, "both"), (MARGIN, "start")]
    x = [np.array([-(MARGIN + TRACE + gap / 2)])]
    for length, ends in pieces:
        x.append(x[-1][-1] + graded(length, size, ends)[1:])
    x = halved(np.concatenate(x), level)
    y = halved(np.concatenate([graded(BOARD, size, "end"), BOARD + graded(MARGIN, size, "start")[1:]]), level)
    X, Y = np.meshgrid(x, y)
    node = np.arange(X.size).reshape(X.shape)
    a, b, c, d = node[:-1, :-1].ravel(), node[:-1, 1:].ravel(), node[1:, 1:].ravel(), node[1:, :-1].ravel()
    air = np.repeat(y[:-1] >= BOARD - 1e-12, len(x) - 1).astype(int)
    mesh = Mesh(np.column_stack([X.ravel(), Y.ravel()]),
                np.concatenate([np.column_stack([a, b, c]), np.column_stack([a, c, d])]),
                {"ground": node[0]}, regions=np.tile(air, 2), region_names=["board", "air"])
    surface = node[int(np.argmin(abs(y - BOARD)))]
    at = np.abs(x)
    on_trace = (at >= gap / 2 - 1e-12) & (at <= gap / 2 + TRACE + 1e-12)
    return mesh, {"left": surface[on_trace & (x < 0)], "right": surface[on_trace & (x > 0)]}


def capacitance(gap, level):
    mesh, traces = board_mesh(gap, level)
    matrix = capacitance_matrix(mesh, relative_permittivity={"board": BOARD_PERMITTIVITY, "air": 1.0},
                                conductors=traces, ground=mesh.boundary["ground"])
    return mesh, traces, matrix


def draw(path, mesh, traces, gaps, coupling):
    result = solve_electrostatics(mesh, relative_permittivity={"board": BOARD_PERMITTIVITY, "air": 1.0},
                                  conductors={"left": (traces["left"], 1.0), "right": (traces["right"], 0.0)},
                                  ground=mesh.boundary["ground"])
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.0, 3.6), dpi=150, layout="constrained",
                                      gridspec_kw={"width_ratios": [1.5, 1]})
    x, y = mesh.nodes.T * 1e3
    drawn = left.tripcolor(x, y, mesh.triangles, result.electric_potential, shading="gouraud", cmap="Blues",
                           vmin=0, vmax=1, rasterized=True)
    left.tricontour(x, y, mesh.triangles, result.electric_potential, levels=np.arange(0.1, 1.0, 0.1), colors="0.25",
                    linewidths=0.7)
    fig.colorbar(drawn, ax=left, label="Potential [V]", shrink=0.9)
    left.axhline(BOARD * 1e3, color="0.5", linewidth=0.7)
    left.axhline(0, color="0.1", linewidth=4)
    for name, volts in (("left", "1 V"), ("right", "0 V")):
        ends = x[traces[name]][[0, -1]]
        left.plot(ends, [BOARD * 1e3] * 2, color="#f47230", linewidth=4, solid_capstyle="butt")
        left.text(ends.mean(), BOARD * 1e3 + 0.18, volts, ha="center", va="bottom", fontsize=9,
                  bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
    left.text(-5.8, 0.25, "board", fontsize=9)
    left.set(xlabel="x [mm]", ylabel="y [mm]", xlim=(-6, 6), ylim=(-0.1, 5), title="Left trace at 1 V")
    left.set_aspect("equal")
    right.plot(np.array(gaps) * 1e3, np.array(coupling) * 100, "o-", color="#257de0", linewidth=2, markersize=6)
    right.set(xlabel="Gap between the traces [mm]", ylabel="Coupled share of the charge [%]",
              title="Coupling falls with the gap", xlim=(0, None), ylim=(0, None))
    right.grid(color="0.9")
    right.spines[["top", "right"]].set_visible(False)
    fig.savefig(path)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarse mesh and two gaps; not converged")
    parser.add_argument("--output", default="coupled_traces.png")
    options = parser.parse_args(argv)
    levels, gaps = ((0,), (1e-3, 3e-3)) if options.quick else ((0, 1, 2), (0.5e-3, 1e-3, 2e-3, 3e-3, 5e-3, 8e-3))
    results = []
    for level in levels:
        mesh, traces, matrix = capacitance(GAP, level)
        results.append({"triangles": mesh.num_triangles, "self": float(matrix[0, 0]), "mutual": float(-matrix[0, 1]),
                        "to_ground": float(matrix[0].sum())})
        print(f"{mesh.num_triangles:6d} triangles: self {matrix[0, 0] * 1e12:.2f} pF/m, "
              f"trace to trace {-matrix[0, 1] * 1e12:.3f} pF/m, trace to ground {matrix[0].sum() * 1e12:.2f} pF/m")
    plate = epsilon_0 * BOARD_PERMITTIVITY * TRACE / BOARD
    print(f"Plate formula eps0 eps_r w / h, without fringe fields: {plate * 1e12:.2f} pF/m")
    coupling = []
    for gap in gaps:
        matrix = capacitance(gap, levels[-1])[2]
        coupling.append(float(-matrix[0, 1] / matrix[0, 0]))
        print(f"gap {gap * 1e3:.1f} mm: {100 * coupling[-1]:.2f} % of the charge couples to the other trace")
    draw(options.output, mesh, traces, gaps, coupling)
    return {"levels": results, "gap": gaps, "coupling": coupling}


if __name__ == "__main__":
    main()
