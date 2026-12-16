# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0

"""Stress-optic (photoelastic) waveguide modes of a strained cross-section, in SI and exp(-i omega t).

``photoelastic_permittivity`` turns an element strain field into the anisotropic relative permittivity
of an isotropic photoelastic medium, and ``solve_stress_optic_modes`` solves the full-vector modes of
the cross-section with it (docs/packages/galerkin/stress_optic_modes.md).

Material law
------------
The impermeability B = eps_r^-1 of the unstrained medium is I / n^2 with n^2 = relative_permittivity.
Pockels' strain-optic law dB_ij = p_ijkl e_kl for an isotropic medium (contracted notation,
p44 = (p11 - p12) / 2) gives, with the tensor strain e and gamma_xy = 2 e_xy:

    dB_xx = p11 e_xx + p12 (e_yy + e_zz)      dB_xy = (p11 - p12) gamma_xy / 2
    dB_yy = p11 e_yy + p12 (e_xx + e_zz)      dB_xz = dB_yz = 0
    dB_zz = p11 e_zz + p12 (e_xx + e_yy)

and the permittivity is the exact inverse eps_r = (I / n^2 + dB)^-1, to first order
Delta n_i = -(1/2) n^3 dB_ii along a principal axis. The cross-section of a z-invariant guide carries
no e_xz, e_yz, so the tensor is block diagonal: its transverse 2x2 block weights the edge (E_t) mass
and eps_zz the nodal (E_z) mass of the mixed formulation.

Which strain: the photoelastic effect is that of the mechanical (elastic) strain. The index change of
free thermal expansion belongs to the measured thermo-optic coefficient dn/dT, so with a
``ThermoelasticResult`` pass ``strain=result.elastic_strain`` and
``strain_zz=result.strain_zz - result.thermal_strain[:, 0]`` (plane strain: -alpha Delta T).

Limitations of this stage: an isotropic photoelastic tensor (a cubic crystal such as Si has
p44 != (p11 - p12)/2: its shear response is approximated), the strain does not move the mesh
(no geometric change of the cross-section), NumPy values only, and no ``ModalPML``, ``Bend`` or
``motion``.
"""

from __future__ import annotations

import dataclasses

import numpy as np

from ._conventions import to_kernel, to_public
from ._public import refuse_text
from ._mode_inputs import material as _material, target as _target, wavenumber as _wavenumber
from ._waveguide_kernels import solve_modes_with_permittivity_tensor as _solve_tensor_modes
from .core.checks import contains_live
from .waveguide import WaveguideModes, solve_waveguide_modes

__all__ = ["photoelastic_permittivity", "solve_stress_optic_modes"]


def _real_per_triangle(value, name, count):
    """A finite real number or (count,) array as a float64 array broadcast to (count,)."""
    refuse_text(name, value)
    if contains_live(value):
        raise TypeError(f"{name}: a JAX or PyTorch value carries no derivative here; pass NumPy values")
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be a finite real number or one per triangle")
    a = np.asarray(value)
    if a.dtype.kind not in "iuf" or a.shape not in ((), (count,)) or not np.isfinite(a).all():
        raise ValueError(f"{name} must be a finite real number or an array of one value per triangle, "
                         f"shape ({count},)")
    return np.broadcast_to(a.astype(np.float64), (count,))


def _strain(value, count=None):
    """The element strain (T, 3) = (e_xx, e_yy, gamma_xy) as float64."""
    refuse_text("strain", value)
    if contains_live(value):
        raise TypeError("strain: a JAX or PyTorch value carries no derivative here; pass NumPy values")
    a = np.asarray(value)
    if a.dtype.kind not in "iuf" or a.ndim != 2 or a.shape[1] != 3 or (count is not None and a.shape[0] != count):
        expected = "(triangles, 3)" if count is None else f"({count}, 3)"
        raise ValueError(f"strain must be a real array of shape {expected}: (e_xx, e_yy, gamma_xy) per triangle")
    if not np.isfinite(a).all():
        raise ValueError("strain must be finite")
    return a.astype(np.float64)


def _impermeability_change(strain, strain_zz, p11, p12):
    """dB (T, 3, 3) of the isotropic strain-optic law (module docstring)."""
    exx, eyy, gxy = strain.T
    db = np.zeros((len(strain), 3, 3))
    db[:, 0, 0] = p11 * exx + p12 * (eyy + strain_zz)
    db[:, 1, 1] = p11 * eyy + p12 * (exx + strain_zz)
    db[:, 2, 2] = p11 * strain_zz + p12 * (exx + eyy)
    db[:, 0, 1] = db[:, 1, 0] = 0.5 * (p11 - p12) * gxy
    return db


def _permittivity(eps, db):
    """(I / eps + dB)^-1 per triangle: a 2x2 inverse of the transverse block and a scalar for zz."""
    b0 = 1.0 / eps
    bxx, byy, bxy = b0 + db[:, 0, 0], b0 + db[:, 1, 1], db[:, 0, 1]
    det = bxx * byy - bxy * bxy
    if not np.all(np.isfinite(det)) or np.any(det == 0) or np.any(b0 + db[:, 2, 2] == 0):
        raise ValueError("the strained impermeability is singular: the strain is far outside the linear "
                         "photoelastic range")
    tensor = np.zeros((len(db), 3, 3), dtype=np.result_type(eps, np.float64))
    tensor[:, 0, 0] = byy / det
    tensor[:, 1, 1] = bxx / det
    tensor[:, 0, 1] = tensor[:, 1, 0] = -bxy / det
    tensor[:, 2, 2] = 1.0 / (b0 + db[:, 2, 2])
    return tensor


def _permittivity_values(value, count):
    """relative_permittivity as a NumPy (count,) array (real or complex); live values are refused."""
    if contains_live(value):
        raise TypeError("relative_permittivity: a JAX or PyTorch value carries no derivative here; pass NumPy "
                        "values")
    eps = np.broadcast_to(np.asarray(_material(value, "relative_permittivity", count)), (count,))
    if np.any(eps == 0):
        raise ValueError("relative_permittivity must be nonzero")
    return eps


def photoelastic_permittivity(*, relative_permittivity, strain, photoelastic_p11, photoelastic_p12,
                              strain_zz=0.0):
    """The strained relative permittivity tensor of an isotropic photoelastic medium, (T, 3, 3).

    relative_permittivity: the unstrained, isotropic eps_r = n^2, a number or one per triangle, real or
        complex (exp(-i omega t): Im >= 0 is a loss).
    strain: (T, 3) element strain (e_xx, e_yy, gamma_xy), the layout of galerkin's planar mechanics
        results (gamma_xy is the engineering shear strain, 2 e_xy).
    photoelastic_p11, photoelastic_p12: the dimensionless strain-optic coefficients, a real number or one
        per triangle; p44 = (p11 - p12) / 2.
    strain_zz: the out-of-plane strain e_zz, a real number or one per triangle (0 in plane strain).

    Returns eps_r = (I / relative_permittivity + dB)^-1 (module docstring), block diagonal, symmetric;
    complex when relative_permittivity is. NumPy values only.
    """
    strain = _strain(strain)
    count = len(strain)
    eps = _permittivity_values(relative_permittivity, count)
    p11 = _real_per_triangle(photoelastic_p11, "photoelastic_p11", count)
    p12 = _real_per_triangle(photoelastic_p12, "photoelastic_p12", count)
    ezz = _real_per_triangle(strain_zz, "strain_zz", count)
    return _permittivity(eps, _impermeability_change(strain, ezz, p11, p12))


def solve_stress_optic_modes(mesh, *, relative_permittivity, strain, photoelastic_p11, photoelastic_p12,
                             strain_zz=0.0, vacuum_wavelength=None, vacuum_angular_wavenumber=None,
                             target_effective_index, search_mode_count, relative_permeability=1.0,
                             pec_nodes=None, pec_edges=None) -> WaveguideModes:
    """Full-vector guided modes of a strained cross-section, near ``target_effective_index``.

    mesh: a ``Mesh`` in metres; strain is per triangle of this mesh (the strain does not move it).
    relative_permittivity, strain, photoelastic_p11, photoelastic_p12, strain_zz: as in
        ``photoelastic_permittivity``.
    vacuum_wavelength (m) or vacuum_angular_wavenumber (rad/m), target_effective_index,
    search_mode_count, relative_permeability, pec_nodes, pec_edges: as in ``solve_waveguide_modes``.

    Returns a ``WaveguideModes`` whose ``relative_permittivity`` is the (T, 3, 3) strained tensor; the
    post-processing functions of ``galerkin.waveguide`` take it (``mode_confinement_factor`` weights
    the field with its real part). Where the strain-optic change dB is identically zero, the solve is
    exactly that of ``solve_waveguide_modes`` with the isotropic permittivity: the same modes and
    fields, bit for bit. NumPy values only; no PML, bend or motion in this stage.
    """
    count = mesh.num_triangles
    strain = _strain(strain, count)
    eps = _permittivity_values(relative_permittivity, count)
    p11 = _real_per_triangle(photoelastic_p11, "photoelastic_p11", count)
    p12 = _real_per_triangle(photoelastic_p12, "photoelastic_p12", count)
    ezz = _real_per_triangle(strain_zz, "strain_zz", count)
    if contains_live(relative_permeability):
        raise TypeError("relative_permeability: a JAX or PyTorch value carries no derivative here; pass NumPy "
                        "values")
    mu = _material(relative_permeability, "relative_permeability", count)
    k0 = _wavenumber(vacuum_wavelength, vacuum_angular_wavenumber)
    if contains_live(k0):
        raise TypeError("the vacuum wavenumber carries no derivative here; pass a number")
    target = _target(target_effective_index)
    refuse_text("search_mode_count", search_mode_count)
    if isinstance(search_mode_count, (bool, np.bool_)) or not isinstance(search_mode_count, (int, np.integer)) \
            or search_mode_count < 1:
        raise ValueError("search_mode_count must be a positive integer")
    db = _impermeability_change(strain, ezz, p11, p12)
    tensor = _permittivity(eps, db)
    if not np.any(db):
        modes = solve_waveguide_modes(mesh, relative_permittivity=relative_permittivity,
                                      vacuum_angular_wavenumber=k0, target_effective_index=target,
                                      search_mode_count=search_mode_count, relative_permeability=relative_permeability,
                                      pec_nodes=pec_nodes, pec_edges=pec_edges)
        return dataclasses.replace(modes, relative_permittivity=tensor)
    n_eff, space, et, ez = _solve_tensor_modes(mesh, to_kernel(tensor), k0, to_kernel(target), int(search_mode_count),
                                               to_kernel(mu), pec_nodes, pec_edges=pec_edges)
    return WaveguideModes(to_public(n_eff), to_public(et), to_public(1j * ez), space, k0, tensor, mu)
