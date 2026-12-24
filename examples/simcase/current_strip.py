# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How warm a copper strip gets that carries a current, steady and over time, run and by hand.

The guide is docs/packages/simcase/joule3d_tutorial.md. Run from the repository root:

    python examples/simcase/current_strip.py --output current_strip.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

FOLDER = Path(__file__).parent
VOLTAGE, LENGTH, AREA = 0.04, 0.1, 1e-5          # V, m, m^2
SIGMA, CONDUCTIVITY, CAPACITY = 5.8e7, 390.0, 3.45e6    # S/m, W/(m K), J/(m^3 K)
ENDS, SWITCH_OFF = 300.0, 30.0                   # K, s
RISE = VOLTAGE**2 * SIGMA / (8 * CONDUCTIVITY)   # K, of the middle above the ends in the steady state
TIME_CONSTANT = LENGTH**2 * CAPACITY / (np.pi**2 * CONDUCTIVITY)              # s


def solve(name, change=lambda data: None):
    data = json.loads((FOLDER / f"{name}.json").read_text(encoding="utf-8"))
    change(data)
    return run(Document.from_dict(data))


def warnings(*results):
    return [d["code"] for result in results for d in result.summary()["diagnostics"] if d["code"].startswith("W-")]


def heating(time):
    """Rise of the middle, K, at the time after the current is switched on: the Fourier series of the strip."""
    n = np.arange(1, 200, 2)
    waves = 32 / (np.pi * n)**3 * np.sin(np.pi * n / 2) * np.exp(-np.multiply.outer(np.asarray(time), n**2) / TIME_CONSTANT)
    return RISE * (1 - waves.sum(axis=-1))


def middle(time):
    """Temperature of the middle, K: switched on at zero, and the same with a minus sign from the switching off on."""
    time = np.asarray(time, float)
    return ENDS + heating(time) - np.where(time > SWITCH_OFF, heating(np.maximum(time - SWITCH_OFF, 0.0)), 0.0)


def draw(path, steady, history):
    import matplotlib.pyplot as plt
    figure, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), layout="constrained")
    x = np.linspace(0, LENGTH, 100)
    axes[0].plot(1e3 * x, ENDS + 4 * RISE * x * (LENGTH - x) / LENGTH**2, color="#b35900", label="by hand")
    axes[0].plot(1e3 * steady.node_coordinates[:, 0], steady.temperature, ".", color="#1f6feb", label="run, every node")
    axes[0].set(xlabel="Distance along the strip (mm)", ylabel="Temperature (K)", title="Steady: the middle is warmest")
    time = np.linspace(0, history.time[-1], 300)
    axes[1].plot(time, middle(time), color="#b35900", label="by hand")
    axes[1].plot(history.time, history.temperature.max(axis=1), ".", color="#1f6feb", label="run")
    axes[1].axvline(SWITCH_OFF, color="0.5", linestyle=":")
    axes[1].text(SWITCH_OFF + 1, 330.5, "current off", color="0.3")
    axes[1].set(xlabel="Time (s)", ylabel="Middle of the strip (K)", title="Current on for 30 s, then off",
                ylim=(298.5, 332.5))
    for ax in axes:
        ax.grid(alpha=0.3)
        ax.legend(loc="lower center")
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("current_strip.png"))
    options = parser.parse_args(argv)
    steady, history = solve("joule_strip3d"), solve("joule_strip_warmup3d")
    balance = steady.balance()
    print(f"Current {steady.inward_current['left']:.2f} A, by hand {VOLTAGE * SIGMA * AREA / LENGTH:.2f} A")
    print(f"Heat made {balance['joule_power']:.3f} W, by hand {VOLTAGE**2 * SIGMA * AREA / LENGTH:.3f} W")
    print(f"Middle, steady {steady.temperature.max():.2f} K, by hand {ENDS + RISE:.2f} K")
    table = {}
    for time in (4.0, 10.0, 30.0, 40.0, 60.0):
        table[time] = float(np.interp(time, history.time, history.temperature.max(axis=1))), float(middle(time))
        print("Middle after {:2.0f} s {:.2f} K, by hand {:.2f} K".format(time, *table[time]))
    draw(options.output, steady, history)
    return {"current": steady.inward_current["left"], "power": balance["joule_power"], "steady": steady.temperature.max(),
            "by_hand": ENDS + RISE, "table": table, "warnings": warnings(steady, history)}


if __name__ == "__main__":
    main()
