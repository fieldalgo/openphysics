# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A direct voltage on two insulation layers: how the stress moves from one to the other, from a document.

The guide is docs/packages/simcase/em_electroquasistatic_tutorial.md. Run from the repository root:

    python examples/simcase/charging_insulation.py --output charging_insulation.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

DOCUMENT = Path(__file__).with_name("em_charging_two_layer_insulation.json")
OIL_CONDUCTIVITY = 3e-9          # S/m
BOARD_CONDUCTIVITY = 1e-10       # S/m
VOLTAGE = 1000.0                 # V
LAYER = 1e-3                     # m, each
VACUUM_PERMITTIVITY = 8.8541878188e-12


def model():
    data = json.loads(DOCUMENT.read_text(encoding="utf-8"))
    data["materials"]["oil"]["electrical_conductivity"] = f"{OIL_CONDUCTIVITY!r} S/m"
    data["materials"]["pressboard"]["electrical_conductivity"] = f"{BOARD_CONDUCTIVITY!r} S/m"
    return Document.from_dict(data)


def exact(time):
    """(voltage on the board at ``time``, relaxation time): two layers of equal thickness in series."""
    oil, board = VACUUM_PERMITTIVITY * 2.2, VACUUM_PERMITTIVITY * 4.4
    start = VOLTAGE * oil / (oil + board)                                              # as capacitors
    end = VOLTAGE * OIL_CONDUCTIVITY / (OIL_CONDUCTIVITY + BOARD_CONDUCTIVITY)         # as resistors
    tau = (oil + board) / (OIL_CONDUCTIVITY + BOARD_CONDUCTIVITY)
    return end + (start - end) * np.exp(-np.asarray(time) / tau), tau


def board_voltage(results):
    """The potential of the common face, y = 1 mm, at every instant."""
    face = np.isclose(results.mesh.nodes[:, 1], LAYER)
    return results.electric_potential[:, face].mean(axis=1)


def draw(path, results):
    import matplotlib.pyplot as plt
    time, board = results.time, board_voltage(results)
    fine = np.linspace(0.0, time[-1], 400)
    figure, axes = plt.subplots(1, 2, figsize=(11.0, 4.2), layout="constrained")
    for name, volts, curve, colour in (("pressboard", board, exact(fine)[0], "#b35900"),
                                       ("oil", VOLTAGE - board, VOLTAGE - exact(fine)[0], "#1f6feb")):
        axes[0].plot(1e3 * fine, 1e-3 * curve / (1e3 * LAYER), color=colour)
        axes[0].plot(1e3 * time, 1e-3 * volts / (1e3 * LAYER), "o", color=colour, markersize=4, label=name)
    axes[0].set(xlabel="Time (ms)", ylabel="Electric field (kV/mm)", title="Field in each layer", ylim=(0, 1.05))
    axes[0].legend(loc="center right", title="dots: run, lines: formula")
    (charge,) = results.interface_charge.values()                                      # C/m, one common face
    axes[1].plot(1e3 * time, 1e9 * charge, "o-", color="#6639ba", markersize=4)
    axes[1].set(xlabel="Time (ms)", ylabel="Charge (nC per metre of depth)", title="Charge on the common face", ylim=(0, None))
    for axis in axes:
        axis.grid(alpha=0.3)
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("charging_insulation.png"))
    options = parser.parse_args(argv)
    results = run(model())
    board, (formula, tau) = board_voltage(results), exact(results.time)
    print(f"Relaxation time {1e3 * tau:.1f} ms")
    for k in (0, len(board) - 1):
        print(f"t = {1e3 * results.time[k]:5.1f} ms: pressboard {board[k]:.1f} V, oil {VOLTAGE - board[k]:.1f} V")
    print(f"Largest difference from the formula {np.abs(board - formula).max():.2f} V")
    draw(options.output, results)
    return {"time": results.time, "board_voltage": board, "difference": np.abs(board - formula).max(), "relaxation_time": tau}


if __name__ == "__main__":
    main()
