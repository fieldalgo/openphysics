# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How hot a cooled chip gets, layer by layer, from a 3D heat document and by hand.

The guide is docs/packages/simcase/thermal_steady3d_tutorial.md. Run from the repository root:

    python examples/simcase/chip_stack.py --output chip_stack.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

DOCUMENT = Path(__file__).with_name("thermal_chip_stack3d.json")


def by_hand(data):
    """(heights m, temperatures K) at the faces of the layers, for heat that flows straight down."""
    layers = data["geometry"]["components"]["package"]["features"][0]["layers"]
    k = {name: float(record["thermal_conductivity"].split()[0]) for name, record in data["materials"].items()}
    cooling = data["physics"]["heat"]["convection"]["z0"]
    thickness = np.array([1e-3 * layer["thickness"] for layer in layers])
    source = float(data["physics"]["heat"]["heat_source_density"]["silicon"].split()[0])
    flux = source * thickness[-1]                                             # W/m^2, all of it leaves below
    drop = flux * thickness / [k[layer["material"]] for layer in layers]
    drop[-1] /= 2                                                             # the heat starts inside the chip
    foot = float(cooling["ambient_temperature"].split()[0]) + flux / float(cooling["heat_transfer_coefficient"].split()[0])
    return np.r_[0.0, np.cumsum(thickness)], foot + np.r_[0.0, np.cumsum(drop)]


def draw(path, results, heights, hand, ambient=300.0):
    import matplotlib.pyplot as plt
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    axes[0].plot(results.temperature, 1e3 * results.node_coordinates[:, 2], ".", color="#1f6feb", markersize=5,
                 label="run, every node")
    axes[0].plot(hand, 1e3 * heights, "o--", color="#b35900", markerfacecolor="none", markersize=9, label="by hand")
    colours = {"copper": "#f2d7c0", "grease": "#8a8a8a", "silicon": "#d5e3f5"}
    for (name, colour), low, high in zip(colours.items(), 1e3 * heights[:-1], 1e3 * heights[1:]):
        axes[0].axhspan(low, high, color=colour, zorder=0)
        if name != "grease":
            axes[0].text(hand.mean(), (low + high) / 2, name, ha="center", va="center")
    axes[0].annotate("grease", (hand.mean(), 1e3 * heights[1]), (hand.mean(), 1e3 * heights[1] - 0.6), ha="center",
                     arrowprops={"arrowstyle": "->", "color": "0.2"})
    axes[0].set(xlabel="Temperature (K)", ylabel="Height (mm)", title="Temperature through the stack",
                ylim=(-0.12, 1e3 * heights[-1] + 0.12))
    axes[0].legend(loc="lower right")
    parts = np.r_[hand[0] - ambient, np.diff(hand)]
    bars = axes[1].barh(["cooling", "copper", "grease", "silicon"], parts, color=["#1f6feb", "#b35900", "#6e7781", "#6639ba"])
    axes[1].bar_label(bars, fmt="%.1f K", padding=3)
    axes[1].set(xlabel="Temperature difference (K)", title="Where the degrees go", xlim=(0, 1.15 * parts.max()))
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("chip_stack.png"))
    options = parser.parse_args(argv)
    data = json.loads(DOCUMENT.read_text(encoding="utf-8"))
    results, (heights, hand) = run(Document.from_dict(data)), by_hand(data)
    summary = results.summary()
    print(f"Hottest point {results.temperature.max():.2f} K, by hand {hand[-1]:.2f} K")
    print(f"Cooled face   {results.temperature.min():.2f} K, by hand {hand[0]:.2f} K")
    print(f"Heat made {summary['generated_heat_rate']['value']:.3f} W, heat leaving "
          f"{summary['outward_convective_heat_rate']['value']:.3f} W")
    draw(options.output, results, heights, hand)
    return {"hottest": results.temperature.max(), "by_hand": hand, "summary": summary}


if __name__ == "__main__":
    main()
