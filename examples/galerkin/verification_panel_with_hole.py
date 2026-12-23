# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Buckling of a laminated cylindrical panel with a hole.

A graphite-epoxy panel (16 plies of 0.0056 in, radius 15 in, 14 in long, 14.556 in along the arc) with a hole of 2 in is shortened between a clamped end
and an end that stays plane; its straight edges are simply supported. Published: G. M. Stanley (1985) and the Abaqus Example Problems Guide 2016,
1.2.2 (element S9R5), whose values are used here. Both are computed. Stanley's buckling loads are 107.0, 109.6 and 116.2 kN.

The shortened panel gives the membrane forces, which then buckle it. The moving end is held while the panel buckles; the reference lets it move as a whole.

    python examples/galerkin/verification_panel_with_hole.py [--quick | --smoke]
"""
import numpy as np

from galerkin.laminated_plate import OrthotropicPly
from galerkin.mesh import ShellMesh
from galerkin.plate_shell_buckling import solve_laminated_shell_buckling
from galerkin.shell import solve_laminated_shell
from verification_common import run

TITLE = "Buckling of a laminated panel with a hole"
REFERENCE_KIND = "Abaqus S9R5"
REFERENCE = {"force at 0.803 mm": (100.2, "kN"), "first load": (113.4, "kN"), "second load": (117.6, "kN"), "third load": (120.3, "kN")}
LADDER = (4, 8, 16)                         # rings of cells from the hole to the edge
CI_LADDER = LADDER[:2]
INCH, PSI = 0.0254, 6894.757
RADIUS, LENGTH, ARC, HOLE, SHORTENING = 15*INCH, 14*INCH, 14.556*INCH, 1*INCH, 0.0316*INCH
PLIES = (45, -45, 90, 0, 0, 90, -45, 45)*2


def panel(n):
    """n rings of 8 n cells between the hole and the rectangle, on the cylinder about z."""
    side = np.linspace(-1, 1, 2*n + 1)[:-1]
    rectangle = np.vstack([np.column_stack([side, -np.ones(2*n)]), np.column_stack([np.ones(2*n), side]),
                           np.column_stack([-side, np.ones(2*n)]), np.column_stack([-np.ones(2*n), -side])])*(ARC/2, LENGTH/2)
    turn = -3*np.pi/4 + 2*np.pi*np.arange(8*n)/(8*n)
    circle = HOLE*np.column_stack([np.cos(turn), np.sin(turn)])
    # the rings grow by a fixed ratio, so that the cells near the hole are about as long as wide
    grown = (np.power(3.0, np.arange(n + 1)/n) - 1)/2
    flat = (circle + grown[:, None, None]*(rectangle - circle)).reshape(-1, 2)
    i, j = (v.ravel() for v in np.meshgrid(np.arange(n), np.arange(8*n), indexing='ij'))
    at = lambda i, j: i*8*n + j % (8*n)
    quad = np.column_stack([at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)])
    flip = (i + j) % 2 == 1
    quad[flip] = np.roll(quad[flip], 1, axis=1)
    rim = np.column_stack([n*8*n + np.arange(8*n), n*8*n + (np.arange(8*n) + 1) % (8*n)]).reshape(4, 2*n, 2)
    angle = flat[:, 0]/RADIUS
    nodes = np.column_stack([RADIUS*np.cos(angle), RADIUS*np.sin(angle), flat[:, 1]])
    return ShellMesh(nodes, np.vstack([quad[:, [0, 1, 2]], quad[:, [0, 2, 3]]]), dict(zip(('fixed end', 'right', 'moving end', 'left'), rim)))


def laminate(hoop):
    """The plies, their fibres turned from the axis of the panel; from the hoop direction the same angles are 90 degrees further."""
    return [OrthotropicPly(thickness=0.0056*INCH, youngs_modulus=(19.6e6*PSI, 1.89e6*PSI), poisson_ratio=0.38,
                           shear_modulus=(0.93e6*PSI, 0.93e6*PSI, 0.63e6*PSI), rotation=np.radians(angle + 90*hoop)) for angle in PLIES]


def solve(n, hoop=True):
    """``hoop``: the plies' angles count from the hoop direction, as in the reference's input; otherwise from the axis."""
    mesh = panel(n)
    section = dict(layers=laminate(hoop), material_axis=(0.0, 0.0, 1.0))
    ends = {'fixed end': 'clamped', 'left': ('ux', 'uy'), 'right': ('ux', 'uy')}
    still = lambda p: np.zeros((len(p), 3))
    shortened = solve_laminated_shell(mesh, held=ends, **section,
                                      prescribed={'moving end': (lambda p: np.tile((0.0, 0.0, -SHORTENING), (len(p), 1)), still)})
    force = 2*shortened.strain_energy/SHORTENING
    frame, n_local = shortened.frame[:, :2], shortened.membrane_force_per_width
    tensor = np.stack([n_local[:, [0, 2]], n_local[:, [2, 1]]], axis=1)
    field = np.einsum('tai,tab,tbj->tij', frame, tensor, frame)
    centre = mesh.nodes[mesh.triangles].mean(axis=1)

    def membrane(points):
        """The force of the triangle that holds each group of points."""
        groups = points.reshape(len(centre), -1, 3)
        assert np.allclose(groups.mean(axis=1), centre, atol=1e-9*RADIUS)
        return np.repeat(field, groups.shape[1], axis=0)

    result = solve_laminated_shell_buckling(mesh, held=ends | {'moving end': 'clamped'}, **section,
                                            membrane_force_per_width=membrane, mode_count=3)
    loads = result.load_factor*force/1e3
    return {"force at 0.803 mm": force/1e3} | {name: float(load) for name, load in zip(("first load", "second load", "third load"), loads)}


if __name__ == '__main__':
    run(globals())
