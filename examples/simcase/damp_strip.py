# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How fast a moulding compound takes up moisture, and how far that bends it, run and by hand.

The guide is docs/packages/simcase/moisture3d_tutorial.md. Run from the repository root:

    python examples/simcase/damp_strip.py --output damp_strip.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

FOLDER = Path(__file__).parent
THICKNESS, COPPER, LENGTH = 1e-3, 0.5e-3, 6e-3   # m: compound, copper below it, length of the strip
DIFFUSION = 1e-12                                # m^2/s
HELD = 0.85 * 4.0                                # kg/m^3 at 85 % relative humidity, at the end
SWELLING = 2e-4 * HELD                           # strain at the end
MODULUS = {"copper": 120e9, "compound": 24e9}    # Pa
HOUR = 3600.0


def solve(name, change=lambda data: None):
    data = json.loads((FOLDER / f"{name}.json").read_text(encoding="utf-8"))
    change(data)
    return run(Document.from_dict(data))


def warnings(*results):
    return [d["code"] for result in results for d in result.summary()["diagnostics"] if d["code"].startswith("W-")]


def humidity(time, height):
    """Part of the final moisture at the height above the copper (m) after the time (s): the series of a sealed-back plate."""
    odd = 2 * np.arange(60) + 1
    waves = 4 / (np.pi * odd) * (-1.0)**(odd // 2) * np.exp(-(odd * np.pi / 2)**2 * DIFFUSION * time / THICKNESS**2)
    return 1 - (np.cos(np.multiply.outer(np.asarray(height), odd) * np.pi / 2 / THICKNESS) * waves).sum(axis=-1)


def by_hand(time):
    """(part of the final moisture, downward tip deflection m) of a narrow strip with no total force and no moment."""
    cells = 400
    z = (np.arange(3 * cells) + 0.5) * (COPPER + THICKNESS) / (3 * cells)       # a third of the height is copper
    share = np.where(z > COPPER, humidity(time, z - COPPER), 0.0)
    stiffness = np.where(z > COPPER, MODULUS["compound"], MODULUS["copper"])
    a, b, c = (np.mean(stiffness * z**n) for n in (0, 1, 2))
    _, curvature = np.linalg.solve([[a, b], [b, c]], [np.mean(stiffness * SWELLING * share), np.mean(stiffness * SWELLING * share * z)])
    return share[z > COPPER].mean(), curvature * LENGTH**2 / 2


def draw(path, uptake, tip, hand, times):
    import matplotlib.pyplot as plt
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), layout="constrained")
    for ax, (time, value), column, scale in zip(axes, (uptake, tip), (0, 1), (100, 1e6)):
        ax.plot(times / 24, scale * hand[:, column], color="#b35900", label="by hand")
        ax.plot(time / 24, scale * value, "o", color="#1f6feb", label="run")
        ax.set_xlabel("Time (days)")
        ax.grid(alpha=0.3)
    axes[0].set(ylabel="Moisture (% of the final amount)", title="The compound fills with moisture")
    axes[1].set(ylabel="Deflection, downwards (µm)", title="The strip bends")
    axes[1].invert_yaxis()
    axes[0].legend(loc="lower right")
    axes[1].legend(loc="upper right")
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("damp_strip.png"))
    options = parser.parse_args(argv)
    moist, strip = solve("moisture_compound3d"), solve("hygrothermal_strip3d")
    full = HELD * THICKNESS * np.prod(np.ptp(moist.node_coordinates[:, :2], axis=0))              # kg
    uptake = moist.time / HOUR, moist.moisture_mass / full
    tip = strip.time / HOUR, -strip.displacement[:, :, 2].min(axis=1)
    rows = {"uptake": [], "tip": []}
    for hours, share in zip(*uptake):
        rows["uptake"].append((share, by_hand(hours * HOUR)[0] if hours else 0.0))
        print("Moisture after {:3.0f} h {:5.1f} %, by hand {:5.1f} %".format(hours, *(100 * v for v in rows["uptake"][-1])))
    for hours, value in list(zip(*tip))[1:]:
        rows["tip"].append((value, by_hand(hours * HOUR)[1]))
        print("Tip after {:3.0f} h {:5.2f} µm down, by hand {:5.2f} µm".format(hours, *(1e6 * v for v in rows["tip"][-1])))
    times = np.geomspace(0.1, 672.0, 120)
    draw(options.output, uptake, tip, np.array([by_hand(time * HOUR) for time in times]), times)
    return {**rows, "warnings": warnings(moist, strip)}


if __name__ == "__main__":
    main()
