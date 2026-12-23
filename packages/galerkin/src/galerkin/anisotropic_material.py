# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Stiffness and thermal expansion of anisotropic solids for the 3D elastic and thermoelastic solves, and the (3, 3)
tensors of the 3D heat and moisture solves (``principal_tensor``).

Six components are ordered xx, yy, zz, yz, xz, xy. Stress components are tensor components; the shear
components of strain and of thermal expansion are engineering ones (gamma_yz = 2 eps_yz, and the fourth
expansion component is 2 alpha_yz), so stress = elasticity_tensor @ strain.

An ``orientation`` is a proper orthogonal (3, 3) matrix R whose columns are the material axes 1, 2, 3 written in
global coordinates: v_global = R v_material and C_abcd = R_ai R_bj R_ck R_dl C_ijkl. Both rotate functions
go from material axes to global axes.

A stiffness must be symmetric to 1e-12 of its largest entry and positive definite (its smallest eigenvalue
above 1e-12 of that entry: a smaller one is not told from 0 once the axes are turned); in the engineering form
that is the positivity of the strain energy. Differences between C and its transpose within that tolerance
are rounding, and the mean of the two is used. Everything else is refused with a message that says what is
wrong. NumPy values only, SI units.
"""
import numpy as np

from ._public import refuse_text
from ._tetra_materials import DEFINITE_TOLERANCE, refuse_live_3d
from .core.checks import finite_scalar, real_array
from ._wording import told_apart

__all__ = ["isotropic_elasticity_tensor", "orthotropic_elasticity_tensor", "rotate_elasticity_tensor",
           "rotate_expansion_tensor", "principal_tensor"]

COMPONENTS = ("xx", "yy", "zz", "yz", "xz", "xy")
FIRST_INDEX = np.array([0, 1, 2, 1, 0, 0])
SECOND_INDEX = np.array([0, 1, 2, 2, 2, 1])
SYMMETRY_TOLERANCE = 1e-12
_ROTATION_TOLERANCE = 1e-12


def checked_tensors(values, where):
    """(M, 6, 6) checked stiffnesses with the rounding asymmetry averaged out; ``where(i)`` names entry i."""
    values = np.asarray(values, dtype=float)
    finite = np.isfinite(values).all(axis=(1, 2))
    if not finite.all():
        raise ValueError(f"{where(int(np.argmin(finite)))} must contain finite values")
    size = np.max(np.abs(values), axis=(1, 2))
    gap = np.abs(values - values.swapaxes(1, 2))
    bad = np.max(gap, axis=(1, 2)) > SYMMETRY_TOLERANCE * size
    if bad.any():
        i = int(np.argmax(bad))
        row, column = np.unravel_index(int(np.argmax(gap[i])), (6, 6))
        told = told_apart(values[i, row, column], values[i, column, row])
        raise ValueError(f"{where(i)} must be symmetric: entry ({COMPONENTS[row]}, {COMPONENTS[column]}) is "
                         f"{told[0]} Pa and ({COMPONENTS[column]}, {COMPONENTS[row]}) is "
                         f"{told[1]} Pa")
    values = values / 2 + values.swapaxes(1, 2) / 2
    scale = np.where(size > 0, size, 1.0)
    lowest = np.linalg.eigvalsh(values / scale[:, None, None])[:, 0]
    bad = ~(lowest > DEFINITE_TOLERANCE)
    if bad.any():
        i = int(np.argmax(bad))
        raise ValueError(f"{where(i)} must be positive definite: its smallest eigenvalue is "
                         f"{lowest[i] * size[i]:.6g} Pa, not above {DEFINITE_TOLERANCE:g} of its largest entry")
    return values


def _one_tensor(value, name):
    refuse_text(name, value)
    refuse_live_3d(value, name)
    tensor = real_array(value, name)
    if tensor.shape != (6, 6):
        raise ValueError(f"{name} must have shape (6, 6) (components {', '.join(COMPONENTS)}), got {tensor.shape}")
    return checked_tensors(tensor[None], lambda i: name)[0]


def _three(value, name, positive):
    refuse_text(name, value)
    refuse_live_3d(value, name)
    numbers = real_array(value, name)
    if numbers.shape != (3,):
        raise ValueError(f"{name} must hold three values, got shape {numbers.shape}")
    if positive and np.any(numbers <= 0):
        raise ValueError(f"{name} must be > 0, got {tuple(numbers.tolist())}")
    return numbers


def _orientation(value):
    refuse_text("orientation", value)
    refuse_live_3d(value, "orientation")
    r = real_array(value, "orientation")
    if r.shape != (3, 3):
        raise ValueError(f"orientation must be a (3, 3) matrix whose columns are the material axes, got shape {r.shape}")
    error = float(np.max(np.abs(r.T @ r - np.eye(3))))
    if not error <= _ROTATION_TOLERANCE:
        raise ValueError(f"orientation must be orthogonal: max |R^T R - I| is {error:.3g}")
    determinant = float(np.dot(r[:, 0], np.cross(r[:, 1], r[:, 2])))
    if determinant < 0:
        raise ValueError("orientation must be proper: its determinant is -1 (the material axes are left-handed)")
    return r


def _stress_rotation(r):
    """(6, 6) M with stress_global = M stress_material for the ordering above."""
    a, b = FIRST_INDEX, SECOND_INDEX
    direct = r[np.ix_(a, a)] * r[np.ix_(b, b)]
    crossed = r[np.ix_(a, b)] * r[np.ix_(b, a)]
    return np.where(np.arange(6) < 3, direct, direct + crossed)


def isotropic_elasticity_tensor(*, youngs_modulus, poisson_ratio):
    """(6, 6) stiffness in Pa of an isotropic solid: E (Pa) > 0 and Poisson's ratio in (-1, 0.5)."""
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio)):
        refuse_text(name, value)
        refuse_live_3d(value, name)
    e = finite_scalar(youngs_modulus, "youngs_modulus")
    nu = finite_scalar(poisson_ratio, "poisson_ratio")
    if not e > 0:
        raise ValueError(f"youngs_modulus must be > 0, got {e:.6g}")
    if not -1 < nu < 0.5:
        raise ValueError(f"poisson_ratio must lie strictly between -1 and 0.5, got {nu:.6g}")
    shear, lame = e / (2 * (1 + nu)), e * nu / ((1 + nu) * (1 - 2 * nu))
    tensor = np.diag([2 * shear] * 3 + [shear] * 3)
    tensor[:3, :3] += lame
    return tensor


def orthotropic_elasticity_tensor(*, youngs_modulus, poisson_ratio, shear_modulus):
    """(6, 6) stiffness in Pa, on the material axes, of an orthotropic solid.

    youngs_modulus (E1, E2, E3) and shear_modulus (G12, G13, G23) in Pa, the shear order of
    ``laminated_plate.OrthotropicPly``; poisson_ratio (nu12, nu13, nu23), where nu12 = -eps_22 / eps_11
    under tension along axis 1, so nu12 / E1 = nu21 / E2. The strain energy is positive only when
    |nu_ij| < sqrt(E_i / E_j) for each pair and the determinant
    1 - nu12 nu21 - nu13 nu31 - nu23 nu32 - 2 nu21 nu32 nu13 is positive; otherwise ValueError.
    """
    e = _three(youngs_modulus, "youngs_modulus", True)
    nu = _three(poisson_ratio, "poisson_ratio", False)
    g = _three(shear_modulus, "shear_modulus", True)
    pairs = ((0, 1), (0, 2), (1, 2))
    # the compliance scaled by sqrt(E_i E_j): a unit diagonal and -nu_ij sqrt(E_j / E_i)
    ratio = np.array([nu[k] * np.sqrt(e[j] / e[i]) for k, (i, j) in enumerate(pairs)])
    for k, (i, j) in enumerate(pairs):
        if not abs(ratio[k]) < 1:
            told = told_apart(nu[k], np.sqrt(e[i] / e[j]))
            raise ValueError(f"poisson_ratio nu{i + 1}{j + 1} = {told[0]} is not possible: its magnitude must be "
                             f"below sqrt(E{i + 1}/E{j + 1}) = {told[1]}")
    a, b, c = ratio
    determinant = 1 - a * a - b * b - c * c - 2 * a * b * c
    if not determinant > 0:
        raise ValueError("poisson_ratio (nu12, nu13, nu23) = "
                         f"{tuple(nu.tolist())} is not possible: 1 - nu12 nu21 - nu13 nu31 - nu23 nu32 "
                         f"- 2 nu21 nu32 nu13 = {determinant:.6g} must be > 0")
    # the inverse of that scaled compliance, by cofactors, scaled back
    inverse = np.array([[1 - c * c, a + b * c, b + a * c],
                        [a + b * c, 1 - b * b, c + a * b],
                        [b + a * c, c + a * b, 1 - a * a]]) / determinant
    tensor = np.zeros((6, 6))
    root = np.sqrt(e)
    tensor[:3, :3] = inverse * root[:, None] * root
    tensor[3, 3], tensor[4, 4], tensor[5, 5] = g[2], g[1], g[0]
    return checked_tensors(tensor[None], lambda i: "the orthotropic stiffness")[0]


def rotate_elasticity_tensor(*, elasticity_tensor, orientation):
    """(6, 6) stiffness in Pa on the global axes of one given on the material axes.

    orientation: (3, 3) matrix whose columns are the material axes 1, 2, 3 in global coordinates."""
    tensor = _one_tensor(elasticity_tensor, "elasticity_tensor")
    m = _stress_rotation(_orientation(orientation))
    rotated = m @ tensor @ m.T
    return rotated / 2 + rotated.T / 2


def rotate_expansion_tensor(*, linear_expansion_coefficient, orientation):
    """(6,) thermal expansion in 1/K on the global axes of one given on the material axes.

    Both use the component order and engineering shear of the module; principal coefficients
    (alpha_1, alpha_2, alpha_3) are (alpha_1, alpha_2, alpha_3, 0, 0, 0). orientation: as for
    ``rotate_elasticity_tensor``."""
    name = "linear_expansion_coefficient"
    refuse_text(name, linear_expansion_coefficient)
    refuse_live_3d(linear_expansion_coefficient, name)
    alpha = real_array(linear_expansion_coefficient, name)
    if alpha.shape != (6,):
        raise ValueError(f"{name} must have shape (6,) (components {', '.join(COMPONENTS)}, engineering shear), "
                         f"got {alpha.shape}")
    m = _stress_rotation(_orientation(orientation))
    half = np.array([1, 1, 1, 0.5, 0.5, 0.5])
    return m @ (alpha * half) / half


def principal_tensor(*, principal_values, orientation=None):
    """(3, 3) tensor R diag(v1, v2, v3) R^T on the global axes, in the unit of the values: the thermal conductivity
    (W/(m K)) or moisture diffusion coefficient (m^2/s) of a solid with the principal values v1, v2, v3 > 0 along its
    material axes 1, 2, 3.

    orientation: as for ``rotate_elasticity_tensor``; None when the material axes are the global ones."""
    values = _three(principal_values, "principal_values", True)
    if orientation is None:
        return np.diag(values)
    r = _orientation(orientation)
    tensor = (r * values) @ r.T
    return tensor / 2 + tensor.T / 2
