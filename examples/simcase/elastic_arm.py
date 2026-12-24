# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far a loaded steel arm bends, from a 3D elasticity document and by beam theory.

The guide is docs/packages/simcase/mechanics_elasticity3d_tutorial.md. Run from the repository root:

    python examples/simcase/elastic_arm.py --output elastic_arm.png
"""
import argparse
import json
from pathlib import Path

import numpy as np
from simcase import Document, run

DOCUMENT = Path(__file__).with_name("elastic_arm3d.json")
YOUNGS_MODULUS, POISSON_RATIO = 200e9, 0.3
LENGTH, WIDTH, HEIGHT = 80e-3, 4e-3, 10e-3       # m
FORCE = 1e6 * WIDTH * HEIGHT                     # N: 1 MPa on the end face
EXAGGERATION = 60                                # of the drawn shape


def beam(x):
    """(downward deflection m, bending stress on the upper face Pa) at the distance x from the support."""
    inertia, area = WIDTH * HEIGHT**3 / 12, WIDTH * HEIGHT
    bending = FORCE * x**2 * (3 * LENGTH - x) / (6 * YOUNGS_MODULUS * inertia)
    shear = FORCE * x / (5 / 6 * area * YOUNGS_MODULUS / (2 * (1 + POISSON_RATIO)))
    return bending + shear, FORCE * (LENGTH - x) * HEIGHT / 2 / inertia


def side(results):
    """(nodes of the side y = 0, its triangles, the stress along the arm averaged at every node)."""
    tets = results.mesh.tets
    share = np.bincount(tets.ravel(), minlength=len(results.node_coordinates))
    stress = np.bincount(tets.ravel(), np.repeat(results.stress[:, 0, 0], 4), minlength=len(share)) / share
    faces = results.mesh.tagged_faces["bottom"]                                # the side at y min of a layers body
    return faces, stress


def draw(path, results):
    import matplotlib.pyplot as plt
    nodes, (faces, stress) = results.node_coordinates, side(results)
    moved = 1e3 * (nodes + EXAGGERATION * results.displacement)
    figure, axes = plt.subplots(2, 1, figsize=(9.0, 6.4), layout="constrained", height_ratios=(1.0, 1.2))
    limit = 1e-6 * beam(0.0)[1]
    drawn = axes[0].tripcolor(moved[:, 0], moved[:, 2], faces, 1e-6 * stress, shading="gouraud", cmap="RdBu_r",
                              vmin=-limit, vmax=limit)
    axes[0].set(aspect="equal", xlabel="x (mm)", ylabel="z (mm)",
                title=f"Side view, deflection drawn {EXAGGERATION} times larger")
    figure.colorbar(drawn, ax=axes[0], label="Stress along the arm (MPa)")
    x = np.linspace(0.0, LENGTH, 100)
    line = np.isclose(nodes[:, 1], 0) & np.isclose(nodes[:, 2], HEIGHT / 2)
    axes[1].plot(1e3 * x, 1e6 * beam(x)[0], color="#b35900", label="beam theory")
    axes[1].plot(1e3 * nodes[line, 0], -1e6 * results.displacement[line, 2], ".", color="#1f6feb", label="run")
    axes[1].invert_yaxis()
    axes[1].set(xlabel="Distance from the support (mm)", ylabel="Deflection, downwards (µm)", title="Deflection along the arm")
    axes[1].grid(alpha=0.3)
    axes[1].legend()
    figure.savefig(path, dpi=100)
    plt.close(figure)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output", type=Path, default=Path("elastic_arm.png"))
    options = parser.parse_args(argv)
    data = json.loads(DOCUMENT.read_text(encoding="utf-8"))
    results = run(Document.from_dict(data))
    tip, theory = np.abs(results.displacement[:, 2]).max(), float(beam(LENGTH)[0])
    support = results.summary()["reaction_force_by_support"]["left"]["values"]
    middle = np.isclose(results.node_coordinates[:, 0], LENGTH / 2) & np.isclose(results.node_coordinates[:, 2], HEIGHT)
    stress = side(results)[1][middle].mean()
    print(f"Tip deflection {1e6 * tip:.1f} µm, beam theory {1e6 * theory:.1f} µm ({100 * (tip / theory - 1):+.1f} %)")
    print(f"Upper face at half length {1e-6 * stress:.1f} MPa, beam theory {1e-6 * beam(LENGTH / 2)[1]:.1f} MPa")
    print(f"Support pushes up with {support[2]:.3f} N against a load of {FORCE:.3f} N")
    draw(options.output, results)
    return {"tip": tip, "theory": theory, "stress": stress, "support": support,
            "warnings": [d["code"] for d in results.summary()["diagnostics"] if d["code"].startswith("W-")]}


if __name__ == "__main__":
    main()
