# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Causes of the radiation3d misses B1, P2 and M1p-M3p (docs/packages/galerkin/radiation3d.md).

A study run after the results, with its rules fixed before the runs: it prints the numbers the page quotes and
asserts nothing. Run from the repository root, one subcommand at a time:

    python studies/radiation3d_unmet_causes.py r0          # reproduce the pinned values
    python studies/radiation3d_unmet_causes.py b1          # g against h (E-B1a) and against L (E-B1b)
    python studies/radiation3d_unmet_causes.py p2          # source mesh (S-P2), strength (E-P2b), h = 0.05 (E-P2a)
    python studies/radiation3d_unmet_causes.py m           # case M: layer thickness and sphere mesh

The test modules of tests/galerkin are imported for their cases, so the operators are those of the tests.
`p2` runs each h = 0.05 box in its own process and stops one that passes 12 GB or 30 minutes.
"""
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, "tests/galerkin")

from galerkin.core.spaces import EdgeSpace3D  # noqa: E402
from galerkin.radiation3d import far_field_pattern_3d, solve_edge_current_3d  # noqa: E402

from radiation3d_cases import (DIPOLE, FREQUENCY, WALLS, centred_box, segment_currents, sphere_grid,  # noqa: E402
                               unit)

GRID, WEIGHTS = sphere_grid(16, 32)
K = 2.0 * np.pi
MEMORY_LIMIT = 12 * 2 ** 30
TIME_LIMIT = 1800.0


def first_order(length, n):
    """Case D in the first-order box: signed s = (P_in - P_rad)/P_rad, as test_radiation3d (S_A, same grid)."""
    mesh = centred_box(length, n)
    space = EdgeSpace3D(mesh)
    result = solve_edge_current_3d(mesh, frequency=FREQUENCY, relative_permittivity=1.0,
                                   current=segment_currents(mesh, space, DIPOLE), absorbing_faces=WALLS)
    enclosed = np.abs(mesh.nodes[mesh.tets].mean(axis=1)).max(axis=1) < 0.2
    directions = np.concatenate([GRID, unit([[np.pi / 2]], [[0.0]]).reshape(1, 3)])
    far = far_field_pattern_3d(mesh, result.electric_field_line_integral, frequency=FREQUENCY, enclosed=enclosed,
                              directions=directions)
    p_in = float(np.ravel(result.input_power)[0])
    return (p_in - far.radiated_power) / far.radiated_power, space.num_edges


def r0():
    from test_radiation3d import B1_PIN
    import test_radiation3d_pml as pml
    import test_radiation3d_pml_mie as mie
    for length, n in ((0.6, 6), (0.8, 8), (1.4, 14), (1.8, 18)):
        s, _ = first_order(length, n)
        print(f"R0-B1 L={length}: g={abs(s):.12g} pin {B1_PIN[length]:.12g} rel {abs(abs(s) / B1_PIN[length] - 1):.1e}")
    powers = []
    for length in (0.6, 0.8, 1.0):
        p = pml.solve(length)[1].input_power
        powers.append(p)
        print(f"R0-P2 L={length}: P_in={p:.9f} pin {pml.P2_PIN[length]:.9f} rel {abs(p / pml.P2_PIN[length] - 1):.1e}")
    powers = np.array(powers)
    print(f"R0-P2 spread {(powers.max() - powers.min()) / powers.mean():.4e}")
    e45, s45, _ = mie.scatter(0.45)
    e60, s60, _ = mie.scatter(0.6)
    for key, value in (("e45", e45), ("s45", s45), ("e60", e60), ("s60", s60)):
        print(f"R0-M {key}={value:.5e} pin {mie.MIE_PIN[key]:.5e} rel {abs(value / mie.MIE_PIN[key] - 1):.1e}")


def _fit(design, s):
    coef, *_ = np.linalg.lstsq(design, s, rcond=None)
    residual = s - design @ coef
    return coef, residual, 1.0 - float(residual @ residual) / float(((s - s.mean()) ** 2).sum())


def b1():
    print("E-B1a: g against h (first-order faces)")
    for length, ladder in ((0.6, (6, 12, 18)), (0.8, (8, 16, 24))):
        values = []
        for n in ladder:
            t = time.perf_counter()
            s, edges = first_order(length, n)
            values.append(abs(s))
            print(f"  L={length} n={n} h={length / n:.4f} edges={edges} s={s:+.5e} g={abs(s):.5e} "
                  f"({time.perf_counter() - t:.0f} s)")
        print(f"  L={length}: g(finest)/g(h=0.1) = {values[-1] / values[0]:.3f} (H >= 0.5, R1 <= 0.35)")
    print("E-B1b: signed s against L at h = 0.1")
    lengths = np.round(np.arange(0.6, 2.01, 0.2), 10)
    s = np.array([first_order(length, int(round(length / 0.1)))[0] for length in lengths])
    for length, value in zip(lengths, s):
        print(f"  L={length:.1f} s={value:+.5e}")
    fits = {}
    for p in (1, 2):
        design = np.column_stack([np.ones_like(lengths), np.cos(K * lengths) / lengths ** p,
                                  np.sin(K * lengths) / lengths ** p])
        fits[f"osc p={p}"] = _fit(design, s)
    fits["mono"] = _fit(np.column_stack([np.ones_like(lengths), 1.0 / lengths]), s)
    for name, (coef, residual, r2) in fits.items():
        print(f"  {name}: R2={r2:.4f} coef={np.array2string(coef, precision=4)} "
              f"residuals=[{', '.join(f'{r:+.2e}' for r in residual)}]")
    best = max(fits["osc p=1"][2], fits["osc p=2"][2])
    print(f"  R2(M_osc) best {best:.4f} (H >= 0.9); R2(M_mono) {fits['mono'][2]:.4f} (H <= 0.5, R2 >= 0.9)")


def _source_region(length, cell=0.1, radius=0.35-1e-9):
    """Tetrahedra with centroid max-norm below 0.35 m. Kuhn centroids fall on multiples of h/4, so 0.35 m itself
    is a centroid value: the bound sits 1e-9 m inside it, or rounding of the coordinates picks the set."""
    from test_radiation3d_pml import THICKNESS
    n = int(round((length + 2 * THICKNESS) / cell))
    mesh = centred_box(length + 2 * THICKNESS, n)
    centroid = mesh.nodes[mesh.tets].mean(axis=1)
    inside = np.abs(centroid).max(axis=1) < radius
    tets = np.sort(np.round(mesh.nodes[mesh.tets[inside]], 9).reshape(-1, 12), axis=0)
    return tets


def _p2_one(length, cell):
    import test_radiation3d_pml as pml
    t = time.perf_counter()
    _, result, _, far = pml.solve(length, cell)
    p = result.input_power
    print(f"P2A {length} {cell} {p!r} {far.radiated_power!r} {time.perf_counter() - t:.1f}", flush=True)


def _watch(args):
    """Run one box in a child process; stop it past MEMORY_LIMIT or TIME_LIMIT. Returns (stdout, peak, note)."""
    child = subprocess.Popen([sys.executable, __file__, *args], stdout=subprocess.PIPE, text=True)
    start, peak = time.perf_counter(), 0
    while child.poll() is None:
        try:
            with open(f"/proc/{child.pid}/status") as status:
                for line in status:
                    if line.startswith("VmRSS:"):
                        peak = max(peak, int(line.split()[1]) * 1024)
        except FileNotFoundError:
            pass
        if peak > MEMORY_LIMIT or time.perf_counter() - start > TIME_LIMIT:
            child.kill()
            child.wait()
            return "", peak, "stopped: over 12 GB" if peak > MEMORY_LIMIT else "stopped: over 30 min"
        time.sleep(0.5)
    return child.stdout.read(), peak, f"{time.perf_counter() - start:.0f} s"


def p2():
    import test_radiation3d_pml as pml
    lengths = (0.6, 0.8, 1.0)
    base = [_source_region(length) for length in lengths]
    same = all(b.shape == base[0].shape and np.array_equal(b, base[0]) for b in base[1:])
    print(f"S-P2: tetrahedra with centroid max-norm < 0.35 m identical for L = 0.6, 0.8, 1.0: {same} "
          f"({base[0].shape[0]} tetrahedra)")
    print("E-P2b: spread against the target R0 at h = 0.1")
    spreads = {}
    for reflection in (1e-2, 1e-4, 1e-6):
        powers = np.array([pml.solve(length, 0.1, reflection)[1].input_power for length in lengths])
        spreads[reflection] = (powers.max() - powers.min()) / powers.mean()
        print(f"  R0={reflection:.0e}: P_in={np.array2string(powers, precision=5)} spread {spreads[reflection]:.4e}")
    print(f"  spread(1e-6)/spread(1e-2) = {spreads[1e-6] / spreads[1e-2]:.3f} (R1 <= 0.5, H >= 0.8)")
    print("E-P2a: h = 0.05, one process per box, 12 GB / 30 min limits")
    powers = {}
    for length in lengths:
        out, peak, note = _watch(["_p2_one", str(length), "0.05"])
        print(f"  L={length}: peak {peak / 2 ** 30:.2f} GB, {note}; {out.strip()}")
        for line in out.splitlines():
            if line.startswith("P2A"):
                powers[length] = float(line.split()[3])
    if len(powers) == 3:
        values = np.array([powers[length] for length in lengths])
        spread = (values.max() - values.min()) / values.mean()
        print(f"  spread(0.05) = {spread:.4e} (H <= 1.09e-2, R1 >= 1.74e-2); P_in errors vs 15.3743 W "
              f"{np.array2string(np.abs(values / pml.P_EXACT - 1), precision=3)}")
    else:
        print("  E-P2a not run in full (a box was stopped by the limits)")


def m():
    import test_radiation3d_pml_mie as mie
    from radiation3d_cases import relative_l2
    a = mie.RADIUS

    def run(half, thickness, near):
        mie.THICKNESS = thickness
        mie.box_shell_mesh.cache_clear()
        mie.scatter.cache_clear()
        t = time.perf_counter()
        e, s, field = mie.scatter(half, near, 0.1)
        print(f"  h={half} d={thickness} near=a/{a / near:.0f}: e={e:.4e} sigma error={s:.4e} "
              f"({time.perf_counter() - t:.0f} s)", flush=True)
        return e, s, field

    print("E-Ma: layer thickness at (a/5, 0.1)")
    table = {}
    for thickness in (0.3, 0.5, 0.7):
        for half in (0.45, 0.6):
            table[(half, thickness)] = run(half, thickness, a / 5)
        gap = relative_l2(table[(0.45, thickness)][2], table[(0.6, thickness)][2], mie.WEIGHTS)
        print(f"  d={thickness}: far-field gap h=0.45 vs 0.6 = {gap:.3e}")
    for half in (0.45, 0.6):
        e3, e7 = table[(half, 0.3)][0], table[(half, 0.7)][0]
        print(f"  h={half}: e(0.7)/e(0.3) = {e7 / e3:.3f} (H <= 0.7; R1 within 0.85-1.15)")
    print("E-Mb: sphere region at d = 0.3, far 0.1, h = 0.45")
    sphere = {k: run(0.45, 0.3, a / k)[0] for k in (5, 6, 7)}
    print(f"  e(a/7)/e(a/5) = {sphere[7] / sphere[5]:.3f} (H within 0.85-1.15; R1 <= 0.8)")
    mie.THICKNESS = 0.3


if __name__ == "__main__":
    command = sys.argv[1] if len(sys.argv) > 1 else "r0"
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    if command == "_p2_one":
        _p2_one(float(sys.argv[2]), float(sys.argv[3]))
    else:
        {"r0": r0, "b1": b1, "p2": p2, "m": m}[command]()
