"""One round hole of a rigid plate with foam or gas behind it, solved with its hole meshed, its walls loss-free or with the
boundary-layer condition: what the
foam that touches the plate adds to the plate's impedance."""
import numpy as np

from galerkin.thermoviscous_acoustics import solve_boundary_layer_acoustics
from perforated_plate_cell import away, halved
from porous_reference import stack_impedance, with_regions
from thermoviscous_meshes import grid_mesh


def plate_impedance(d, share, air, material, fluid, layer=24e-3, refinements=0, hole_volume=False, losses=False):
    """Z of the plate, h = d, in a cell of radius d / (2 sqrt(share)): the impedance in front of it less that of ``layer`` on
    a rigid end. ``material`` and ``fluid`` (rho, K) are the absorber behind, or None and the gas's. ``hole_volume``: the
    gas in the hole gives way too, half of it to each side; without that its spring counts as a part of Z. ``losses``: the walls
    of the hole and the faces of the plate on the gas rub; a wall on the foam never does."""
    b = d / (2 * np.sqrt(share))
    side = max(2 * b, 3 * d)
    first = d / 40
    r = np.concatenate([d / 2 - away(d / 2, first, 1.35, d / 12)[::-1], d / 2 + away(b - d / 2, first, 1.35, b / 8)[1:]])
    front = -away(side, first, 1.35, b / 6)[::-1]
    half = away(d / 2, first, 1.35, d / 8)
    z = np.concatenate([front, half[1:], d - half[::-1][1:], d + away(layer, first, 1.35, min(b / 6, 2e-3))[1:]])
    for _ in range(refinements):
        r, z = halved(r), halved(z)
    middle = lambda v: (v[1:] + v[:-1]) / 2
    keep = (middle(r)[:, None] < d / 2) | (middle(z)[None, :] < 0) | (middle(z)[None, :] > d)
    mesh = with_regions(grid_mesh(r, z, keep), ["gas", "behind"], lambda c: (c[:, 1] > d).astype(int))
    result = solve_boundary_layer_acoustics(
        mesh, **air.arguments(True), coordinate_system="axisymmetric", outward_normal_velocity={"bottom": -1e-3},
        slip_walls=("right", "top") + (() if losses else ("inner",)), porous_regions=None if material is None else {"behind": material})
    nodes = result.mesh.nodes
    into = result.acoustic_pressure[:len(nodes)][nodes[:, 1] == z[0]].mean() / 1e-3
    zc, t = air.rho * air.c, np.tan(air.omega / air.c * side)
    at_plate = zc * (into + 1j * zc * t) / (zc + 1j * into * t)
    behind = stack_impedance([(*fluid, layer)], air)
    spring = -1j * air.omega * share * d / 2 / (air.rho * air.c ** 2) if hole_volume else 0.0
    return 1 / (1 / at_plate - spring) - 1 / (1 / behind + spring)
