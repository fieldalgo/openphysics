# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The part of an axisymmetric magnetic field's energy that its mesh makes up, and the warning of it.

The linear elements of A_phi do not hold the flux Phi of an iron core exactly: in the air around it A_phi = Phi/(2 pi r) has no field, and
its interpolant has one, whose energy grows as mu_r (h/r)^2 against that of the core. With the same nodal values, r A_phi interpolated
linearly in (r^2, z) holds a uniform field and a tube of flux exactly. The difference of the two energies over the first is the share: where
one shape of the field dominates it is the relative error of the inductance, on the low side.
"""
import warnings

import numpy as np

LIMIT = 0.02                                    # of the energy; registered with the criteria of the documentation page
_COLUMNS = 64                                   # at a time, to hold the memory
_FLAT = 1e-3                                    # of its box: a triangle that is a line in (r^2, z) is left out


class AxisymmetricFluxWarning(RuntimeWarning):
    """An axisymmetric magnetic field loses flux to the mesh: inductances, impedances and energies are too low.

    share: the estimated relative error (0 to 1); region: the name of the region where most of it lies, or None; refinement: how many times
    smaller the elements there must be for an estimated error of 2 %."""

    def __init__(self, share, region=None):
        self.share, self.region = float(share), region
        self.refinement = float(np.sqrt(self.share*(1 - LIMIT)/((1 - self.share)*LIMIT)))
        where = "" if region is None else f", most of it in region {region!r}"
        super().__init__(
            f"the axisymmetric mesh is too coarse for the magnetic flux beside material of a large permeability: it makes up {100*self.share:.2g} % of "
            f"the field energy{where}. Inductance, reactance and energy are too low, roughly by that share; make the elements there "
            f"{max(1.1, np.ceil(10*self.refinement)/10):.3g} times smaller")


def made_up(system, potentials, reluctivity=None):
    """(M, k) J: the energy of each triangle for each column of nodal A_phi, minus that of r A_phi interpolated in (r^2, z); and (k,) the
    whole energy. For linear elements; complex columns count both parts."""
    nodes, triangles = system.nodes, system.triangles
    nu = system.nu if reluctivity is None else reluctivity
    A = np.asarray(potentials).reshape(len(nodes), -1)
    if np.iscomplexobj(A):
        real, energy = made_up(system, A.real, nu)
        imaginary, more = made_up(system, A.imag, nu)
        return real + imaginary, energy + more
    r, z = nodes[triangles, 0], nodes[triangles, 1]
    gradients, inverse_radius = system.element_integrals()
    s, local = r*r, A[triangles]                                                          # (M, 3), (M, 3, k)
    g = np.einsum("tik,tid->tdk", local, gradients)
    area, mean = system.element_area[:, None], r.mean(axis=1)[:, None]
    mass = np.einsum("tik,tij,tjk->tk", local, inverse_radius, local)
    linear = area*mean*np.einsum("tdk,tdk->tk", g, g) + 2.0*area*g[:, 0]*local.mean(axis=1) + mass
    ds, dz, psi = s[:, 1:] - s[:, :1], z[:, 1:] - z[:, :1], r[:, :, None]*local
    d1, d2 = psi[:, 1] - psi[:, 0], psi[:, 2] - psi[:, 0]
    det = ds[:, 0]*dz[:, 1] - ds[:, 1]*dz[:, 0]
    held = np.abs(det) > _FLAT*np.ptp(s, axis=1)*np.ptp(z, axis=1)
    det = np.where(held, det, 1.0)[:, None]
    along_s = (d1*dz[:, 1:] - d2*dz[:, :1])/det                                          # B_z = 2 d(psi)/d(r^2), B_r = -(1/r) d(psi)/dz
    along_z = (d2*ds[:, :1] - d1*ds[:, 1:])/det
    # int 1/r: the sum of the mass entries; those of a vertex on the axis are not in it, and there the centroid serves
    axis = np.any(r == 0, axis=1)
    inverse = np.where(axis, system.element_area/r.mean(axis=1), inverse_radius.sum(axis=(1, 2)))[:, None]
    tube = 4.0*area*mean*along_s**2 + inverse*np.where((r == 0).sum(axis=1)[:, None] == 2, 0.0, along_z)**2
    weight = np.pi*nu[:, None]
    return weight*np.where(held[:, None], linear - tube, 0.0), np.sum(weight*linear, axis=0)


def warn_of_lost_flux(system, potentials, *, reluctivity=None, regions=None, names=None, floor=0.0, stacklevel=3):
    """AxisymmetricFluxWarning when the largest share among the columns of ``potentials`` is above LIMIT. ``floor``: columns with less than
    this part of the largest energy are left out (instants near a zero of the current)."""
    if not system.axisymmetric or system.space is not None or not np.size(potentials):
        return
    A = np.asarray(potentials).reshape(len(system.nodes), -1)
    lost, energy = np.zeros(A.shape[1]), np.zeros(A.shape[1])
    for k in range(0, A.shape[1], _COLUMNS):
        part, whole = made_up(system, A[:, k:k + _COLUMNS], reluctivity)
        lost[k:k + _COLUMNS], energy[k:k + _COLUMNS] = part.sum(axis=0), whole
    counted = (energy > 0) & (energy >= floor*energy.max())
    share = np.divide(lost, energy, out=np.zeros_like(lost), where=counted)
    worst = int(np.argmax(share))
    if not share[worst] > LIMIT:
        return
    region = None
    if regions is not None and names:
        part = made_up(system, A[:, worst], reluctivity)[0][:, 0]
        region = names[int(np.argmax(np.bincount(np.asarray(regions, dtype=int), part, len(names))))]
    warnings.warn(AxisymmetricFluxWarning(min(share[worst], 1 - 1e-9), region), stacklevel=stacklevel)
