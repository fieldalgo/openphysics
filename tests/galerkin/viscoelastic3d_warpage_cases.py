"""Cases of the bilayer warpage checks (galerkin._viscoelastic3d, two materials): a quarter plate of a mold
compound on an elastic substrate under uniform temperature histories.

Quarter plate [0, a]^2 x [0, h_s + h_m]: symmetry planes x0 and y0, one node held in z. The curvature is
the least-squares paraboloid w = c - kappa r^2 / 2 of the bottom face within r <= a/2; kappa = d eps/dz.
"""
import numpy as np

from galerkin import _viscoelastic3d as ve
from galerkin.mesh3d import box_mesh

A = 5e-3
H_S = H_M = 0.5e-3
E_S, NU_S, ALPHA_S = 130e9, 0.28, 2.6e-6
G_S, K_S = E_S / (2 * (1 + NU_S)), E_S / (3 * (1 - 2 * NU_S))
G_INF, SHEAR = 0.2e9, ((2e9, 1.0), (4e9, 100.0))
G0 = G_INF + sum(g for g, _ in SHEAR)
K_M, ALPHA_M = 8e9, 1e-5
T_SF = 448.0
SHIFT = ve.ArrheniusShift(2.5e5, 448.0)
LEVELS = {"L1": (10, 4), "L2": (20, 8), "L3": (40, 16)}

SUBSTRATE = ve.ViscoelasticMaterial(G_S, K_S, linear_expansion_coefficient=ALPHA_S, stress_free_temperature=T_SF)
MOLD = ve.ViscoelasticMaterial(G_INF, K_M, shear_terms=SHEAR, linear_expansion_coefficient=ALPHA_M,
                               stress_free_temperature=T_SF, shift=SHIFT)
MOLD_GLASSY = ve.ViscoelasticMaterial(G0, K_M, linear_expansion_coefficient=ALPHA_M, stress_free_temperature=T_SF)
MOLD_RELAXED = ve.ViscoelasticMaterial(G_INF, K_M, linear_expansion_coefficient=ALPHA_M,
                                       stress_free_temperature=T_SF)


def plate(level):
    n, nz = LEVELS[level]
    mesh = box_mesh(A, A, H_S + H_M, n, n, nz)
    centroid_z = mesh.nodes[mesh.tets, 2].mean(axis=1)
    index = (centroid_z > H_S).astype(int)                 # 0 substrate, 1 mold
    fixed = {}
    for i, x in enumerate(mesh.nodes):
        if x[0] == 0.0:
            fixed[(i, 0)] = 0.0
        if x[1] == 0.0:
            fixed[(i, 1)] = 0.0
        if x[0] == 0.0 and x[1] == 0.0 and x[2] == 0.0:
            fixed[(i, 2)] = 0.0
    bottom = np.flatnonzero((mesh.nodes[:, 2] == 0.0) & (np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1]) <= A / 2))
    return mesh, index, fixed, bottom


def curvature(mesh, bottom, displacement):
    """kappa per instant from displacement (K, N, 3): least squares of w = c - kappa r^2 / 2 on ``bottom``."""
    r2 = mesh.nodes[bottom, 0] ** 2 + mesh.nodes[bottom, 1] ** 2
    basis = np.column_stack([np.ones(bottom.size), -r2 / 2])
    coef, *_ = np.linalg.lstsq(basis, displacement[:, bottom, 2].T, rcond=None)
    return coef[1]


def history(level, mold, time, temperature):
    """kappa (K,) of the plate with ``mold`` on the substrate under a uniform temperature (K,)."""
    mesh, index, fixed, bottom = plate(level)
    temp = np.repeat(np.asarray(temperature, dtype=float)[:, None], mesh.num_nodes, axis=1)
    h = ve.solve_viscoelastic_history_3d(mesh, time=time, temperature=temp, material=[SUBSTRATE, mold],
                                         element_material=index, prescribed_displacement=fixed)
    return curvature(mesh, bottom, h.displacement)


def elastic(level, mold, temperature=398.0):
    """kappa of an elastic mold (MOLD_GLASSY or MOLD_RELAXED) at a uniform temperature."""
    return float(history(level, mold, np.array([0.0, 1.0]), np.full(2, temperature))[0])


SEGMENTS = ((0.0, 448.0), (1800.0, 298.0), (5400.0, 298.0), (7200.0, 398.0), (10800.0, 398.0),
            (12600.0, 298.0), (16200.0, 298.0))


def cycle_temperature(t):
    ts, ys = zip(*SEGMENTS)
    return np.interp(t, ts, ys)
