# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far a strip of two metals bends when it is warmed, from a 3D document and by hand.

The guide is docs/packages/simcase/mechanics_thermoelastic3d_tutorial.md. Run from the repository root:

    python examples/simcase/bimetal_strip.py --output bimetal_strip.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

DOCUMENT = Path(__file__).with_name("thermoelastic_bimetal3d.json")
LENGTH, THICKNESS, WARMING = 40e-3, 1e-3, 50.0   # m, m of each metal, K
MODULUS = np.array([200e9, 100e9])               # Pa: steel below, brass above
POISSON_RATIO = np.array([0.3, 0.34])
EXPANSION = np.array([12e-6, 19e-6])             # 1/K


def by_hand(wide=False):
    """(stiffness of each metal Pa, strain at z = 0, curvature 1/m) that leave no total force and no moment.

    A narrow strip is free to change its width. In a wide one the metals hold each other sideways too, which makes
    each stiffer by 1 / (1 - Poisson ratio).
    """
    stiffness = MODULUS / (1 - POISSON_RATIO) if wide else MODULUS
    low, high = np.array([0.0, THICKNESS]), np.array([THICKNESS, 2 * THICKNESS])
    a, b, c = (np.sum(stiffness * (high**n - low**n) / n) for n in (1, 2, 3))
    force = np.sum(stiffness * EXPANSION * WARMING * (high - low))
    moment = np.sum(stiffness * EXPANSION * WARMING * (high**2 - low**2) / 2)
    return stiffness, *np.linalg.solve([[a, b], [b, c]], [force, moment])


def layer_stress(layer, z, wide=False):
    stiffness, strain, curvature = by_hand(wide)
    return stiffness[layer] * (strain + curvature * z - EXPANSION[layer] * WARMING)


def draw(path, results, middle, heights):
    import matplotlib.pyplot as plt
    nodes = results.node_coordinates
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained", width_ratios=(1.35, 1))
    x = np.linspace(0.0, LENGTH, 100)
    line = np.isclose(nodes[:, 1], 0) & np.isclose(nodes[:, 2], THICKNESS)
    axes[0].plot(1e3 * x, 1e6 * by_hand()[-1] * x**2 / 2, color="#b35900", label="by hand")
    axes[0].plot(1e3 * nodes[line, 0], -1e6 * results.displacement[line, 2], ".", color="#1f6feb", label="run")
    axes[0].invert_yaxis()
    axes[0].set(xlabel="Distance from the held end (mm)", ylabel="Deflection, downwards (µm)",
                title=f"Shape of the strip, {WARMING:.0f} K warmer")
    for layer, (name, colour) in enumerate((("steel", "#d5e3f5"), ("brass", "#f5e6b8"))):
        z = THICKNESS * np.array([layer, layer + 1])
        axes[1].axhspan(*(1e3 * z), color=colour, zorder=0)
        axes[1].text(-55, 1e3 * z.mean(), name, ha="left", va="center")
        for wide, style, label in ((False, "--", "by hand, narrow strip"), (True, "-", "by hand, wide strip")):
            axes[1].plot(1e-6 * layer_stress(layer, z, wide), 1e3 * z, style, color="#b35900", label=None if layer else label)
    axes[1].plot(1e-6 * middle, 1e3 * heights, "o", color="#1f6feb", label="run")
    axes[1].axvline(0, color="0.5", linewidth=0.8)
    axes[1].set(xlabel="Stress along the strip (MPa)", ylabel="Height (mm)", title="Stress at half length", xlim=(-60, 60),
                ylim=(0, 2))
    for ax, place in zip(axes, ("lower left", "lower right")):
        ax.grid(alpha=0.3)
        ax.legend(loc=place)
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("bimetal_strip.png"))
    options = parser.parse_args(argv)
    data = json.loads(DOCUMENT.read_text(encoding="utf-8"))
    results = run(Document.from_dict(data))
    tip, theory = np.abs(results.displacement[:, 2]).max(), by_hand()[-1] * LENGTH**2 / 2
    centres = results.node_coordinates[results.mesh.tets].mean(axis=1)
    slices = np.minimum((centres[:, 2] / (THICKNESS / 2)).astype(int), 3)      # four slices, two in each metal
    near = np.abs(centres[:, 0] - LENGTH / 2) < 3e-3
    middle = np.array([results.stress[near & (slices == s), 0, 0].mean() for s in range(4)])
    heights = np.array([centres[near & (slices == s), 2].mean() for s in range(4)])
    print(f"Tip deflection {1e6 * tip:.1f} µm, by hand {1e6 * theory:.1f} µm ({100 * (tip / theory - 1):+.1f} %)")
    for s, (stress, z) in enumerate(zip(middle, heights)):
        print(f"Stress at half length, {1e3 * z:.2f} mm high: {1e-6 * stress:6.1f} MPa, by hand "
              f"{1e-6 * layer_stress(s // 2, z):6.1f} (narrow) and {1e-6 * layer_stress(s // 2, z, True):6.1f} MPa (wide)")
    draw(options.output, results, middle, heights)
    return {"tip": tip, "theory": theory, "stress": middle, "wide": [layer_stress(s // 2, z, True) for s, z in enumerate(heights)],
            "warnings": [d["code"] for d in results.summary()["diagnostics"] if d["code"].startswith("W-")]}


if __name__ == "__main__":
    main()
