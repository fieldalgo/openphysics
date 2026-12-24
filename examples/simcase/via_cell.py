# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How well a circuit board with copper vias conducts heat, along the vias and across them, run and by hand.

The guide is docs/packages/simcase/homogenization_tutorial.md. Run from the repository root:

    python examples/simcase/via_cell.py --output via_cell.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

FOLDER = Path(__file__).parent
BOARD, COPPER, PITCH = 0.3, 390.0, 1.0           # W/(m K), W/(m K), mm


def solve(name, change=lambda data: None):
    data = json.loads((FOLDER / f"{name}.json").read_text(encoding="utf-8"))
    change(data)
    return run(Document.from_dict(data))


def warnings(*results):
    return [d["code"] for result in results for d in result.summary()["diagnostics"] if d["code"].startswith("W-")]


def by_hand(diameter):
    """(across, along) the vias, W/(m K): Maxwell's formula for round rods, and the average by area."""
    share = np.pi * (diameter / PITCH)**2 / 4
    across = BOARD * (COPPER * (1 + share) + BOARD * (1 - share)) / (BOARD * (1 + share) + COPPER * (1 - share))
    return across, share * COPPER + (1 - share) * BOARD


def draw(path, result, found):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    nodes, tets = result.mesh.nodes, result.mesh.tets
    total = 1e3 * (nodes[:, 0] + result.solution.temperature[0])              # K for 1 K/mm along x, the wavy part added
    faces = np.concatenate([tets[:, corners] for corners in ([0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3])])
    faces = faces[np.isclose(nodes[faces, 2], nodes[:, 2].min()).all(axis=1)]
    lines = axes[0].tricontourf(1e3 * nodes[:, 0], 1e3 * nodes[:, 1], faces, total - total.min(), levels=20, cmap="inferno")
    for x in (0.5, 1.5):
        for y in (0.5, 1.5):
            axes[0].add_patch(Circle((x, y), 0.15, fill=False, color="white"))
    axes[0].set(aspect="equal", xlabel="x (mm)", ylabel="y (mm)", title="Heat driven across: four vias seen from above")
    figure.colorbar(lines, ax=axes[0], label="Temperature (K)")
    d = np.linspace(0.05, 0.7, 60)
    for column, (name, colour) in enumerate((("across the vias", "#1f6feb"), ("along the vias", "#b35900"))):
        axes[1].plot(d, [by_hand(v)[column] for v in d], color=colour, label=f"{name}, by hand")
        axes[1].plot(list(found), [v[column] for v in found.values()], "o", color=colour, label=f"{name}, run")
    axes[1].axhline(BOARD, color="0.5", linestyle=":")
    axes[1].text(0.69, BOARD * 0.88, "board alone", color="0.3", ha="right", va="top")
    axes[1].set(xlabel="Via diameter (mm)", ylabel="Conductivity (W/(m K))", yscale="log", ylim=(0.18, 300),
                title="One via per square millimetre")
    axes[1].grid(alpha=0.3)
    axes[1].legend(loc="center right", fontsize=9)
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("via_cell.png"))
    options = parser.parse_args(argv)
    found, seen, shown = {}, [], None
    for diameter in (0.3, 0.6):
        def widen(data):
            data["geometry"]["components"]["cell"]["features"][0]["r"] = diameter / 2
        result = solve("homogenization_copper_via3d", widen)
        shown = shown or result                                                # the shipped document comes first
        found[diameter] = result.tensor[0, 0], result.tensor[2, 2]
        seen += warnings(result)
        across, along = by_hand(diameter)
        print(f"{diameter} mm: across {found[diameter][0]:.3f} W/(m K), by hand {across:.3f}; "
              f"along {found[diameter][1]:.2f}, by hand {along:.2f}")
    draw(options.output, shown, found)
    return {"found": found, "by_hand": {d: by_hand(d) for d in found}, "warnings": seen}


if __name__ == "__main__":
    main()
