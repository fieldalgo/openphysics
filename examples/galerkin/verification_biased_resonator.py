# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Deflection, pull-in and frequencies of a clamped microresonator over an electrode.

A polysilicon beam (45 um long, 2 um thick, held at both ends) hangs 0.1985 um above an electrode under its middle 20 um. Reference: the COMSOL application
library 6.4, "biased resonator 2D" (stationary, pull-in and normal modes), **another program's solution** of the same plane-strain problem: 11 nm at 35 V, pull-in at
63.3 V and about 37 % of the gap, 8.5, 23 and 44 MHz without voltage and 7.7 MHz at 45 V. Its text names the material but not its constants. 160 GPa, 0.22 and 2320 kg/m^3
are listed for polysilicon by another paper that uses the program; that they are the same material is our reading.

    python examples/galerkin/verification_biased_resonator.py [--quick | --smoke]
"""
import numpy as np

from galerkin.electrostatic_actuation import electrostatic_actuation_path_2d, solve_electrostatic_actuation_modes_2d
from galerkin.mesh import Mesh, rectangle_mesh
from verification_common import run

TITLE = "Biased microresonator"
REFERENCE_KIND = "another program"
REFERENCE = {"pull-in voltage": (63.3, "V"), "travel at pull-in": (0.37, "of the gap"), "deflection at 35 V": (11.0, "nm"),
             "mode 1": (8.5, "MHz"), "mode 1 at 45 V": (7.7, "MHz"), "mode 2": (23.0, "MHz"), "mode 3": (44.0, "MHz")}
LADDER = (1, 2, 4)                          # refinement of the grid in both directions
CI_LADDER = LADDER[:2]
LENGTH, BEAM, GAP, ELECTRODE = 45e-6, 2e-6, 0.1985e-6, 20e-6
MATERIAL = dict(youngs_modulus=160e9, poisson_ratio=0.22)


def graded(start, end, n):
    """n cells between start and end, the end cells about a fifth of the middle ones."""
    s = np.linspace(-1.0, 1.0, n + 1)
    return start + (end - start)*(np.tanh(1.5*s)/np.tanh(1.5) + 1)/2


def resonator(level):
    edge = (LENGTH - ELECTRODE)/2
    x = np.concatenate([graded(0, edge, 8*level)[:-1], graded(edge, LENGTH - edge, 8*level)[:-1], graded(LENGTH - edge, LENGTH, 8*level)])
    y = np.concatenate([np.linspace(0, GAP, 2*level + 1)[:-1], graded(GAP, GAP + BEAM, 4*level)])
    grid = rectangle_mesh(1.0, 1.0, len(x) - 1, len(y) - 1)
    i, j = np.rint(grid.nodes*[len(x) - 1, len(y) - 1]).astype(int).T
    nodes = np.column_stack([x[i], y[j]])
    solid = nodes[grid.triangles].mean(axis=1)[:, 1] > GAP
    ends = np.concatenate([grid.boundary_edges["left"], grid.boundary_edges["right"]])
    clamps = ends[nodes[ends].mean(axis=1)[:, 1] > GAP]
    below = grid.boundary_edges["bottom"]
    electrode = below[np.abs(nodes[below].mean(axis=1)[:, 0] - LENGTH/2) < ELECTRODE/2]
    return Mesh(nodes, grid.triangles, {"clamps": np.unique(clamps), "ground": np.unique(electrode)},
                {"clamps": clamps, "ground": electrode}, solid.astype(int), ["gap", "solid"])


def solve(level):
    mesh = resonator(level)
    model = dict(ground=mesh.boundary["ground"], prescribed_displacement={"clamps": (0, 0)}, **MATERIAL)
    curve = electrostatic_actuation_path_2d(mesh, maximum_travel=0.5, **model)
    modes = solve_electrostatic_actuation_modes_2d(mesh, mass_density=2320.0, electric_potential=[35.0, 45.0], mode_count=3, **model)
    middle = int(np.argmin(np.hypot(mesh.nodes[:, 0] - LENGTH/2, mesh.nodes[:, 1] - GAP)))
    return {"pull-in voltage": curve.pull_in_electric_potential, "travel at pull-in": float(curve.travel[curve.pull_in_index]),
            "deflection at 35 V": float(-modes.static.displacement[0, middle, 1]*1e9), "mode 1 at 45 V": float(modes.frequency[1, 0]/1e6),
            **{f"mode {k + 1}": float(f/1e6) for k, f in enumerate(modes.unbiased_frequency)}}


if __name__ == '__main__':
    run(globals())
