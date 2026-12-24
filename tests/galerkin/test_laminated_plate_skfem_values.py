# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.laminated_plate against stored values from an independent scikit-fem 12.0.2 laminate model.

The values were computed and stored before this solver's values on the same cases, by a script written
from a specification only (no galerkin code read or imported): first-order shear deformation with all
five fields in P2 (``ElementVector(ElementTriP2(), 5)``), full integration (intorder 4), its own laminate
stiffness and assembly, ``MeshTri.init_symmetric().refined(k)``, k = 3..6, and Richardson extrapolation
of the last two levels with the observed order. Material: E2 = 1 MPa, E1 = 25 E2, G12 = G13 = 0.5 E2,
G23 = 0.2 E2, nu12 = 0.25, equal plies, h = 0.1 (a/h = 10), k = 5/6, uniform pressure 1 Pa.

S2, [45/-45], all edges clamped (w = beta = 0) and held in plane (u = 0): the comparison this file
asserts, at the registered bounds (w within 5e-3, u within 1e-2 of the largest stored value).
Measured: w 1.1e-3, u 7.6e-4; the reference's own last-two-level change 3.9e-6 (w), 8.6e-7 (u).
Not asserted, in the document: S1 ([0/90], SS-1; report only: 7.0e-4 from scikit-fem, which is itself
1.5e-8 from the Navier solution) and S3' (a clamped bimetal under dT = 100 x K: registered, not met,
1.8e-2 at n = 64, converging to the stored value at order 2).
"""
import numpy as np
import pytest

from galerkin.laminated_plate import OrthotropicPly, solve_laminated_plate
from galerkin.mesh import rectangle_mesh

pytestmark = pytest.mark.slow

E2 = 1.0e6
M1 = dict(youngs_modulus=(25 * E2, E2), poisson_ratio=0.25, shear_modulus=(0.5 * E2, 0.5 * E2, 0.2 * E2),
          linear_expansion_coefficient=(1e-6, 3e-6))
POINTS_W = [(x, y) for y in (0.25, 0.5, 0.75) for x in (0.25, 0.5, 0.75)]
POINTS_U = [(0.25, 0.5), (0.5, 0.25)]
S2_W = [-3.251399035420667e-06, -4.73749003711541e-06, -3.2513990354187103e-06, -4.737490037118116e-06,
        -6.983649211471816e-06, -4.73749003711463e-06, -3.2513990354259283e-06, -4.737490037118979e-06,
        -3.2513990354225876e-06]
S2_U = [[3.0266604787764287e-18, 2.8136691270584347e-07], [2.8136691270236057e-07, -1.5051069611919537e-18]]


def test_angle_ply_clamped_plate_matches_scikit_fem():
    sides = ("left", "right", "bottom", "top")
    layers = [OrthotropicPly(thickness=0.05, rotation=np.deg2rad(a), **M1) for a in (45, -45)]
    mesh = rectangle_mesh(1, 1, 64, 64)
    iw = [int(np.argmin(np.hypot(*(mesh.nodes - p).T))) for p in POINTS_W]
    iu = [int(np.argmin(np.hypot(*(mesh.nodes - p).T))) for p in POINTS_U]
    r = solve_laminated_plate(mesh, layers=layers, gauge_pressure=1.0, supports={s: "clamped" for s in sides},
                              membrane_supports={s: "fixed" for s in sides}, shear_correction_factor=5 / 6)
    w, u = np.array(S2_W), np.array(S2_U)
    assert np.max(np.abs(r.deflection[iw] - w)) <= 5e-3 * np.max(np.abs(w))
    assert np.max(np.abs(r.displacement[iu] - u)) <= 1e-2 * np.max(np.abs(u))
