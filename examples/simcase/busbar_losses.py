# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Alternating current in two copper bars: where it flows and what it costs, from a document.

The guide is docs/packages/simcase/em_eddy_current_tutorial.md. Run from the repository root:

    python examples/simcase/busbar_losses.py --output busbar_losses.png
"""
import argparse
import copy
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

DOCUMENT = Path(__file__).with_name("eddy_current_busbar_pair.json")
FREQUENCIES = [50, 500, 2000, 10000, 20000]      # Hz
ELEMENT_SIZE = "0.1 mm"                          # in the bars; the skin depth at 20 kHz is 0.47 mm
GAP = 2.0                                        # mm between the bars
WIDTH, HEIGHT = 4.0, 4.0                         # mm of each bar


def model(frequencies=FREQUENCIES, element_size=ELEMENT_SIZE):
    """The shipped document with other frequencies, a finer mesh in the bars, and the bars placed by GAP."""
    data = json.loads(DOCUMENT.read_text(encoding="utf-8"))
    for bar, left in zip(data["geometry"]["components"]["bars"]["features"], (-GAP / 2 - WIDTH, GAP / 2)):
        bar.update(x=left, y=-HEIGHT / 2, w=WIDTH, h=HEIGHT, element_size=element_size)
    data["physics"]["field"]["frequency"] = {"unit": "Hz", "values": list(frequencies)}
    return Document.from_dict(copy.deepcopy(data))


def direct_loss():
    """W/m of both bars if 1 A (peak) spread evenly: twice R I^2 / 2, with R = 1 / (sigma area)."""
    return 1.0 / (5.8e7 * WIDTH * HEIGHT * 1e-6)


def draw(path, results):
    import matplotlib.pyplot as plt
    nodes, triangles = 1e3 * results.mesh.nodes, results.mesh.triangles
    figure, axes = plt.subplots(1, 3, figsize=(12.0, 4.2), layout="constrained")
    chosen = [0, len(results.frequency) - 1]
    density = 1e-6 * np.abs(results.current_density)                                   # A/mm^2, peak
    top = density[chosen].max()
    for axis, k in zip(axes, chosen):
        drawn = axis.tripcolor(nodes[:, 0], nodes[:, 1], triangles, facecolors=density[k], vmin=0, vmax=top,
                               cmap="viridis")
        reach = GAP / 2 + WIDTH + 1
        axis.set(xlim=(-reach, reach), ylim=(-reach, reach), aspect="equal", xlabel="x (mm)", ylabel="y (mm)",
                 title=f"{results.frequency[k]:,.0f} Hz")
    figure.colorbar(drawn, ax=axes[:2], label="Current density, peak (A/mm²)", shrink=0.8)
    ratio = results.joule_power_per_depth / direct_loss()
    axes[2].semilogx(results.frequency, ratio, "o-", color="#1f6feb")
    axes[2].axhline(1.0, color="0.4", linestyle="--")
    axes[2].text(results.frequency[-1], 0.98, "evenly spread current", ha="right", va="top", color="0.3")
    axes[2].set(xlabel="Frequency (Hz)", ylabel="Loss over that of an even current", title="Loss of both bars",
                ylim=(0.8, None))
    axes[2].grid(alpha=0.3)
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--quick", action="store_true", help="coarser mesh, about a second")
    parser.add_argument("--output", type=Path, default=Path("busbar_losses.png"))
    options = parser.parse_args(argv)
    results = run(model(element_size="0.25 mm" if options.quick else ELEMENT_SIZE))
    ratio = results.joule_power_per_depth / direct_loss()
    for frequency, loss, r in zip(results.frequency, results.joule_power_per_depth, ratio):
        print(f"{frequency:7g} Hz: loss {1e3 * loss:.4f} mW/m, {r:.3f} times an even current")
    draw(options.output, results)
    return {"frequency": results.frequency, "loss": results.joule_power_per_depth, "ratio": ratio,
            "warnings": [d["code"] for d in results.summary()["diagnostics"] if d["code"].startswith("W-")]}


if __name__ == "__main__":
    main()
