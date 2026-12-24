# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How fast a cooled chip warms up, from a 3D transient heat document and by hand.

The guide is docs/packages/simcase/thermal_transient3d_tutorial.md. Run from the repository root:

    python examples/simcase/chip_warmup.py --output chip_warmup.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

DOCUMENT = Path(__file__).with_name("thermal_chip_warmup3d.json")
FLUX = 4e8 * 0.5e-3                              # W/m^2: the heat of the silicon, all of it leaves below
COOLING, COOLANT = 5000.0, 300.0                 # W/(m^2 K), K
#         thickness m, conductivity W/(m K), heat capacity J/(m^3 K)
LAYERS = {"copper": (3e-3, 390.0, 3.45e6), "grease": (0.1e-3, 3.0, 2e6), "silicon": (0.5e-3, 130.0, 1.63e6)}
TIME_CONSTANT = sum(d * c for d, _, c in LAYERS.values()) / COOLING          # s


def by_hand(time):
    """(cooled face K, hottest point K) if the whole stack warms up as one block."""
    foot = COOLANT + FLUX / COOLING * (1 - np.exp(-np.asarray(time) / TIME_CONSTANT))
    drop = sum(FLUX * d / k for d, k, _ in LAYERS.values()) - FLUX * LAYERS["silicon"][0] / LAYERS["silicon"][1] / 2
    return foot, foot + drop


def draw(path, results, even):
    import matplotlib.pyplot as plt
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    fine = np.linspace(0.0, results.time[-1], 200)
    foot, hot = by_hand(fine)
    axes[0].plot(fine, foot, color="#b35900", label="cooled face, by hand")
    axes[0].plot(results.time, results.temperature.min(axis=1), ".", color="#b35900", label="cooled face, run")
    axes[0].plot(results.time, results.temperature.max(axis=1), ".", color="#1f6feb", label="hottest point, run")
    axes[0].axvline(TIME_CONSTANT, color="0.5", linestyle=":")
    axes[0].text(TIME_CONSTANT + 0.15, 301, f"time constant {TIME_CONSTANT:.2f} s", color="0.3")
    axes[0].set(xlabel="Time (s)", ylabel="Temperature (K)", title="The stack warms up", ylim=(298, 352))
    axes[0].legend(loc="center right")
    early = results.time <= 1.0
    axes[1].plot(results.time[early], results.temperature.max(axis=1)[early], ".-", color="#1f6feb", label="steps of the document")
    early = even.time <= 1.0
    axes[1].plot(even.time[early], even.temperature.max(axis=1)[early], "s--", color="#6e7781", label="even steps of 0.5 s")
    axes[1].set(xlabel="Time (s)", ylabel="Hottest point (K)", title="The first second needs short steps")
    axes[1].legend(loc="lower right")
    for ax in axes:
        ax.grid(alpha=0.3)
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("chip_warmup.png"))
    options = parser.parse_args(argv)
    data = json.loads(DOCUMENT.read_text(encoding="utf-8"))
    results = run(Document.from_dict(data))
    data["study"]["time"]["values"] = [0.5 * step for step in range(25)]
    even = run(Document.from_dict(data))
    table = {}
    print(f"Time constant by hand {TIME_CONSTANT:.3f} s")
    for time in (1.0, 2.0, 5.0, 12.0):
        row = int(np.argmin(abs(results.time - time)))
        table[time] = (results.temperature[row].min(), results.temperature[row].max(), *map(float, by_hand(time)))
        print("{:4.0f} s: cooled face {:.2f} K, hottest {:.2f} K; by hand {:.2f} K and {:.2f} K".format(time, *table[time]))
    draw(options.output, results, even)
    return {"table": table, "warnings": [d["code"] for d in results.summary()["diagnostics"] if d["code"].startswith("W-")],
            "even_warnings": [d["code"] for d in even.summary()["diagnostics"] if d["code"].startswith("W-")]}


if __name__ == "__main__":
    main()
