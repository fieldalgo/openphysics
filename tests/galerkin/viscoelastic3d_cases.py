"""Cases of the 3D linear viscoelasticity checks (galerkin._viscoelastic3d): homogeneous fields on a unit box.

Homogeneous strain is exact in P1, so each case isolates the material and its time integration. Each
function returns the element-mean response; the closed forms live in test_viscoelastic3d.py.
"""
import numpy as np

from galerkin import _viscoelastic3d as ve
from galerkin.mesh3d import box_mesh

BOX = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
SQ2 = np.sqrt(2.0)
T_SF = 400.0

# SLS: one shear term, elastic bulk; M3: two shear terms and one bulk term (SI)
SLS_PARAMS = dict(shear_modulus=1e9, shear_terms=((3e9, 1.0),), bulk_modulus=8e9)
M3_PARAMS = dict(shear_modulus=0.5e9, shear_terms=((2e9, 0.1), (1.5e9, 10.0)), bulk_modulus=6e9,
                 bulk_terms=((2e9, 1.0),))
WLF = ve.WLFShift(17.44, 51.6, 400.0)
ARRHENIUS = ve.ArrheniusShift(2e5, 400.0)
ALPHA = 2e-5


def material(params, shift=None, alpha=0.0, stress_free_temperature=T_SF):
    return ve.ViscoelasticMaterial(**params, shift=shift, linear_expansion_coefficient=alpha,
                                   stress_free_temperature=stress_free_temperature)


def uniform_temperature(time, value):
    value = np.broadcast_to(np.asarray(value, dtype=float), (len(time),))
    return np.repeat(value[:, None], BOX.num_nodes, axis=1)


def every_node(displacement):
    """Prescribe all three components of every node: displacement(x) -> (K, 3) per node."""
    fixed = {}
    for i, x in enumerate(BOX.nodes):
        values = displacement(x)
        for c in range(3):
            fixed[(i, c)] = values[:, c]
    return fixed


def simple_shear(mat, time, gamma, temperature=None):
    """u_x = gamma(t) y on every node; element-mean shear stress tau_xy (K,)."""
    gamma = np.asarray(gamma, dtype=float)
    zero = np.zeros(len(time))
    fixed = every_node(lambda x: np.stack([gamma * x[1], zero, zero], axis=1))
    temp = uniform_temperature(time, T_SF if temperature is None else temperature)
    h = ve.solve_viscoelastic_history_3d(BOX, time=time, temperature=temp, material=mat,
                                         prescribed_displacement=fixed)
    return h.stress[:, :, 5].mean(axis=1) / SQ2, h


def hydrostatic(mat, time, theta, temperature=None):
    """u = theta(t) x / 3 on every node; element-mean pressure (mean normal stress) (K,)."""
    theta = np.asarray(theta, dtype=float)
    fixed = every_node(lambda x: theta[:, None] * x[None, :] / 3.0)
    temp = uniform_temperature(time, T_SF if temperature is None else temperature)
    h = ve.solve_viscoelastic_history_3d(BOX, time=time, temperature=temp, material=mat,
                                         prescribed_displacement=fixed)
    return h.stress[:, :, :3].mean(axis=(1, 2)), h


def rollers(end=None, fixed_end=False):
    """Symmetry planes x0, y0, z0; x1 takes ``end`` (K,) in x, or is held at 0 with fixed_end."""
    fixed = {}
    for i, x in enumerate(BOX.nodes):
        if x[0] == 0.0:
            fixed[(i, 0)] = 0.0
        if x[1] == 0.0:
            fixed[(i, 1)] = 0.0
        if x[2] == 0.0:
            fixed[(i, 2)] = 0.0
        if x[0] == 1.0 and (end is not None or fixed_end):
            fixed[(i, 0)] = 0.0 if end is None else end
    return fixed


def uniaxial_strain_driven(mat, time, strain, temperature=None):
    """Axial strain strain(t) on x1, lateral faces free; element-mean sigma_xx (K,)."""
    temp = uniform_temperature(time, T_SF if temperature is None else temperature)
    h = ve.solve_viscoelastic_history_3d(BOX, time=time, temperature=temp, material=mat,
                                         prescribed_displacement=rollers(np.asarray(strain, dtype=float)))
    return h.stress[:, :, 0].mean(axis=1), h


def uniaxial_creep(mat, time, stress, temperature=None):
    """Traction stress on x1 from time[0], held; element-mean axial strain eps_xx (K,)."""
    temp = uniform_temperature(time, T_SF if temperature is None else temperature)
    h = ve.solve_viscoelastic_history_3d(BOX, time=time, temperature=temp, material=mat,
                                         prescribed_displacement=rollers(), traction={"x1": (stress, 0.0, 0.0)})
    return h.strain[:, :, 0].mean(axis=1), h


def restrained_bar(mat, time, temperature):
    """x0 and x1 held in x, rollers on y0 and z0, uniform temperature (K,); element-mean sigma_xx (K,)."""
    temp = uniform_temperature(time, temperature)
    h = ve.solve_viscoelastic_history_3d(BOX, time=time, temperature=temp, material=mat,
                                         prescribed_displacement=rollers(fixed_end=True))
    return h.stress[:, :, 0].mean(axis=1), h


def harmonic_moduli(time, sigma, strain_amplitude, omega, period_steps):
    """Least-squares E', E'' over the last full period of sigma = eps0 (E' sin wt + E'' cos wt)."""
    t, s = time[-period_steps - 1:-1], sigma[-period_steps - 1:-1]
    a = np.column_stack([np.sin(omega * t), np.cos(omega * t)]) * strain_amplitude
    (storage, loss), *_ = np.linalg.lstsq(a, s, rcond=None)
    return storage, loss
