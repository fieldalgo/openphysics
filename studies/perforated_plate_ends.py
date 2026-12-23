# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The friction and the mass at the ends of a hole in a perforated plate, computed with solve_thermoviscous_acoustics.

    python studies/perforated_plate_ends.py [gates runs]

One hole in a round cell of gas (tests/_support/perforated_plate_cell.py). ``gates`` checks the computation itself; ``runs``
prints beta = R_end / Rs, R_end d / eta and the end mass over x = d sqrt(omega rho / (4 eta)), h / d, the open share and the
shape of the edge, beside the published values (docs/packages/galerkin/perforated_plates.md).
"""
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tests" / "_support"), *(str(p / "src") for p in (ROOT / "packages").iterdir())]

from perforated_plate_cell import Cell  # noqa: E402


def fok(s):
    a = (1, -1.40925, 0, 0.33818, 0, 0.06793, -0.02287, 0.03015, -0.01641, 0.01729, -0.01248, 0.01205, -0.00985)
    return sum(c * s ** n for n, c in enumerate(a))


def show(name, value, limit):
    print(f"{name}: {value:.2e} (at most {limit:g}) {'met' if abs(value) <= limit else 'NOT MET'}", flush=True)


def gates():
    # the diameter follows from x and the length of the cell: cells of different length are compared by beta, not by R_end
    for share in (0.01, 0.0025):
        c = Cell(0.1, 2.0, share).solve()
        off = c.steady / (6 * np.pi) - 1
        print(f"A1 x 0.1, h/d 2, open share {share:g}: R_end d/eta {c.steady:.4f}, 6 pi {6 * np.pi:.4f}")
        if share == 0.01:
            show("A1", off, 5e-2)
    worst = 0.0
    for x in (0.3, 3.0, 30.0):
        one, two = Cell(x).solve(), Cell(x, refinements=1).solve()
        show(f"A2 x {x:g} R_end", one.end_resistance / two.end_resistance - 1, 2e-2)
        show(f"A2 x {x:g} m_end", one.end_mass / two.end_mass - 1, 5e-3)
        show(f"A3 x {x:g} columns twice as long, R_end", Cell(x, column=2.0).solve().beta / one.beta - 1, 1e-3)
        cold = Cell(x, adiabatic=True).solve()
        show(f"heat x {x:g}: adiabatic plate, R_end", cold.end_resistance / one.end_resistance - 1, 2e-2)
        print(f"   thermal over viscous loss {one.thermal:.2e}; {len(one.mesh.triangles)} triangles, {one.messages}")
        worst = max(worst, abs(one.balance), abs(two.balance))
        if x == 30.0:
            exact = fok(0.1)
            print(f"A6 m_end/d {one.end_mass:.4f}; 0.85 psi {0.85 * exact:.4f}, 0.785 psi {0.785 * exact:.4f}")
            show("A6", one.end_mass / (0.85 * exact) - 1, 5e-2)
    show("A4 h/d 2 against 4, x 3", Cell(3.0, 2.0).solve().beta / Cell(3.0, 4.0).solve().beta - 1, 2e-2)
    full, layer = Cell(30.0, rounding=0.25).solve(), Cell(30.0, rounding=0.25, layer=True, refinements=1).solve()
    show("A5 rounded, x 30, Re Z against the wall condition", layer.impedance.real / full.impedance.real - 1, 5e-2)
    show("A7 power", worst, 1e-10)


def runs():
    print("    x   h/d  share  edge |   beta  R_end d/eta  m_end/d |  steady value as beta")
    cases = [(h, 0.01, 0.0) for h in (0.5, 1.0, 2.0)] + [(1.0, 0.04, 0.0), (1.0, 0.01, 0.1)]
    for x in (0.3, 1.0, 3.0, 10.0, 30.0):
        for h, share, rounding in cases:
            c = Cell(x, h, share, rounding).solve()
            print(f"{x:5g} {h:5g} {share:6g}  {'round' if rounding else 'sharp'} | {c.beta:6.3f} {c.steady:9.3f} {c.end_mass:9.4f}   | "
                  f"{6 * np.pi / (np.sqrt(2) * x):6.3f}", flush=True)


if __name__ == "__main__":
    for name in sys.argv[1:] or ("gates", "runs"):
        start = time.perf_counter()
        {"gates": gates, "runs": runs}[name]()
        print(f"{name}: {time.perf_counter() - start:.0f} s")
