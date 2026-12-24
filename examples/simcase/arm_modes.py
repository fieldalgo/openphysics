# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The natural frequencies of a steel arm, from a 3D modes document and by hand.

The guide is docs/packages/simcase/mechanics_modes3d_tutorial.md. Run from the repository root:

    python examples/simcase/arm_modes.py --output arm_modes.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

DOCUMENT = Path(__file__).with_name("modes_arm3d.json")
YOUNGS_MODULUS, POISSON_RATIO, DENSITY = 200e9, 0.3, 7850.0
LENGTH, WIDTH, HEIGHT = 80e-3, 4e-3, 10e-3       # m


def by_hand():
    """{kind of motion: frequencies Hz} of a thin arm held at one end."""
    speed = np.sqrt(YOUNGS_MODULUS / DENSITY)                                  # m/s, of sound along the arm
    bending = np.array([1.8751, 4.6941, 7.8548])**2 / (2 * np.pi * LENGTH**2) * speed / np.sqrt(12)
    shear = np.sqrt(YOUNGS_MODULUS / (2 * (1 + POISSON_RATIO)) / DENSITY)
    torsion = 0.249 * HEIGHT * WIDTH**3                                        # m^4, 0.249 for sides of 2.5 to 1
    polar = WIDTH * HEIGHT * (WIDTH**2 + HEIGHT**2) / 12
    return {"sideways": bending * WIDTH, "up and down": bending[:2] * HEIGHT,
            "twist": np.array([shear * np.sqrt(torsion / polar) / (4 * LENGTH)])}


def kind(nodes, shape):
    """What a mode does: the direction its middle line moves in, or a twist when that line stays at rest."""
    line = np.isclose(nodes[:, 1], WIDTH / 2) & np.isclose(nodes[:, 2], HEIGHT / 2)
    moves = np.abs(shape[line]).max(axis=0) / np.abs(shape).max()
    return "twist" if moves.max() < 0.1 else ("along", "sideways", "up and down")[int(moves.argmax())]


def draw(path, results, kinds):
    import matplotlib.pyplot as plt
    nodes = 1e3 * results.node_coordinates
    faces = np.concatenate(list(results.mesh.tagged_faces.values()))
    figure = plt.figure(figsize=(10.5, 4.6))
    for place, (frequency, shape, name) in enumerate(zip(results.frequency, results.mass_normalized_displacement, kinds)):
        ax = figure.add_axes((0.30 * (place % 3), 0.48 * (1 - place // 3), 0.30, 0.48), projection="3d")
        size = np.linalg.norm(shape, axis=1)
        moved = nodes + 9 * shape / size.max()
        drawn = ax.plot_trisurf(*moved.T, triangles=faces, cmap="viridis", linewidth=0, antialiased=False,
                                clip_on=False)
        drawn.set_array((size / size.max())[faces].mean(axis=1))
        drawn.set_clim(0, 1)
        for y in (0, 1e3 * WIDTH):                                               # the arm at rest, as an outline
            ax.plot([0, 80, 80, 0, 0], [y] * 5, [0, 0, 10, 10, 0], color="0.6", linewidth=0.8, clip_on=False)
        ax.set_title(f"{frequency:.0f} Hz, {name}", y=0.90)
        ax.set(xlim=(0, 80), ylim=(-10, 14), zlim=(-6, 16))
        ax.set_box_aspect((80, 24, 22), zoom=1.5)
        ax.set_proj_type("ortho")
        ax.set_axis_off()
        ax.view_init(28, -58)
    figure.colorbar(drawn, cax=figure.add_axes((0.925, 0.15, 0.015, 0.7)), label="Size of the motion (largest = 1)")
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("arm_modes.png"))
    options = parser.parse_args(argv)
    data = json.loads(DOCUMENT.read_text(encoding="utf-8"))
    results, hand = run(Document.from_dict(data)), by_hand()
    kinds = [kind(results.node_coordinates, shape) for shape in results.mass_normalized_displacement]
    theory = [hand[name][kinds[:row].count(name)] for row, name in enumerate(kinds)]
    for frequency, name, value in zip(results.frequency, kinds, theory):
        print(f"{frequency:7.1f} Hz  {name:<12} by hand {value:7.1f} Hz ({100 * (frequency / value - 1):+.1f} %)")
    draw(options.output, results, kinds)
    return {"frequency": results.frequency, "kinds": kinds, "theory": theory,
            "warnings": [d["code"] for d in results.summary()["diagnostics"] if d["code"].startswith("W-")]}


if __name__ == "__main__":
    main()
