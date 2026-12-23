# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The registered runs of galerkin.thermoviscous_acoustics that are too long for the test suite.

    python studies/thermoviscous_acoustics_judgement.py [refinement spheres resonator document_slit document_resonator]

The last two are D2b and D5 of the document kind acoustics.thermoviscous2d, on the registered frequencies.
G3 to the third refinement, G9 to 24 elements across, and G12 with its scan and fifteen frequencies
(docs/packages/galerkin/thermoviscous_acoustics.md, Validation). About four minutes on one thread.
"""
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tests" / "_support"), *(str(p / "src") for p in (ROOT / "packages").iterdir())]

from thermoviscous_cases import (Duct, back_wall_pressure, errors, kernel, polar_mesh, resonance,  # noqa: E402
                                 resonator_document, resonator_mesh, slit_wavenumbers)
from thermoviscous_reference import SHAPES, Air, DuctMode, SphereField  # noqa: E402
from galerkin import thermoviscous_acoustics as tv  # noqa: E402

AIR = Air()


def refinement():
    for shape in SHAPES:
        a = 3 * AIR.delta_v
        exact = DuctMode(shape, a, AIR).K
        found = np.array([errors(Duct(shape, a, AIR, refinements=n).solve().extract()[0], exact) for n in range(4)])
        print(f"G3 {shape}: K {found[:, 0]}, Im K {found[:, 1]}, orders {np.log2(found[:-1] / found[1:])[:, 0]}")


def spheres():
    a, gas = 3 * AIR.delta_v, tv._gas(**AIR.arguments(), isobaric_expansion_coefficient=None)
    for order in (0, 1):
        exact, found = SphereField(order, a, AIR), []
        for n in (6, 12, 24):
            b, _resolution, (u, _p, warm, _powers, _flow) = tv._solve(
                polar_mesh(a, 3 * a, n), gas, {"inner": exact.velocity, "outer": exact.velocity},
                coordinate_system="axisymmetric", boundary_temperature_change=exact.temperature_change)
            mass, _stiff = kernel._scalar_matrices(b, kernel._volume(b))
            size = lambda *fields: np.sqrt(sum(kernel._energy(f, mass) for f in fields))
            u0, warm0 = exact.velocity(*b.coords.T), exact.temperature_change(*b.coords.T)
            found.append([size(*(u - u0).T) / size(*u0.T), size(warm - warm0) / size(warm0)])
        found = np.array(found)
        print(f"G9 order {order}: u {found[:, 0]}, T {found[:, 1]}, orders {np.log2(found[:-1] / found[1:])}")


def resonator():
    at = AIR.at(frequency=2000.0)
    mesh = resonator_mesh(0.5 * min(at.delta_v, at.delta_t))
    case = dict(prescribed_acoustic_pressure={"top": 1.0}, slip_walls=("left",))
    layer = lambda f: back_wall_pressure(mesh, tv.solve_boundary_layer_acoustics(
        mesh, **AIR.at(frequency=f).arguments(True), **case).acoustic_pressure)
    full = lambda f: back_wall_pressure(mesh, tv.solve_thermoviscous_acoustics(
        mesh, **AIR.at(frequency=f).arguments(), **case).acoustic_pressure)
    scan = np.arange(1000.0, 2001.0, 10.0)
    peak = int(np.argmax([abs(layer(f)) for f in scan]))
    near = scan[max(0, peak - 7):peak + 8]
    middle, quality = resonance(near, [layer(f) for f in near])
    frequency = middle + np.linspace(-3, 3, 15) * middle / (2 * quality)
    (f1, q1), (f2, q2) = (resonance(frequency, [model(f) for f in frequency]) for model in (full, layer))
    print(f"G12: full {f1:.2f} Hz, Q {q1:.3f}; wall condition {f2:.2f} Hz, Q {q2:.3f}; "
          f"differences {f2 / f1 - 1:.2e}, {q2 / q1 - 1:.2e}")


def document_slit():
    for f, wave, determinants in slit_wavenumbers((1.0, 3.0, 10.0)):
        off = errors(wave, DuctMode("slit", 1e-4, AIR.at(frequency=f)).K)
        print(f"D2b {f:g} Hz: K {off[0]:.2e}, Im K {off[1]:.2e}, determinants off by {np.abs(determinants - 1)}")


def document_resonator():
    (f1, q1), (f2, q2) = (resonance(*resonator_document(model, 0.5)) for model in ("resolved", "boundary_layer"))
    print(f"D5: resolved {f1:.2f} Hz, Q {q1:.3f}; boundary_layer {f2:.2f} Hz, Q {q2:.3f}; "
          f"differences {f2 / f1 - 1:.2e}, {q2 / q1 - 1:.2e}")


RUNS = {f.__name__: f for f in (refinement, spheres, resonator, document_slit, document_resonator)}

if __name__ == "__main__":
    for name in sys.argv[1:] or RUNS:
        RUNS[name]()
