# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The finite-strain J2 point update shared by ``finite_strain_plasticity3d`` and the explicit dynamics engine: the
backward exponential map in logarithmic strains, its tangent, and det F - 1 without cancellation."""
import numpy as np

from ._plasticity3d_common import State, return_map

_EYE = np.eye(3)
# below this relative eigenvalue gap the logarithm's divided difference uses its series
_SERIES_GAP = 1e-4


def _log_divided_difference(mu_a, mu_b):
    """(ln(1 + mu_a) - ln(1 + mu_b)) / (2 (mu_a - mu_b)), with the limit 1/(2 (1 + mu)) at mu_a = mu_b."""
    base = 1 + mu_b
    gap = (mu_a - mu_b) / base
    small = np.abs(gap) < _SERIES_GAP
    safe = np.where(small, 1.0, gap)
    exact = np.log1p(safe) / (2 * base * safe)
    series = (1 - gap / 2 + gap ** 2 / 3 - gap ** 3 / 4) / (2 * base)
    return np.where(small, series, exact)


def transposed(a):
    return np.swapaxes(a, -1, -2)


def point_update(h, deviation, equivalent, lame, shear, yield_stress, h_iso, *, tangent):
    """Backward exponential map at points (..., 3, 3): P, tau, be, new Cp^-1 - I, new ep, active and dP/dF.

    h = F - I and deviation = Cp^-1 - I (..., 3, 3), so that the logarithms of nearly unit stretches keep
    their relative accuracy; equivalent (...); material arrays broadcast against (...). The tangent is
    (dP/dF, dtau/dF), each (..., 3, 3, 3, 3) indexed [i, J, m, N] = d()_iJ / dF_mN; None without tangent.
    """
    lead = equivalent.shape
    hd = h @ deviation
    # be_tr - I = (I + h)(I + d)(I + h)^T - I
    excess = h + transposed(h) + deviation + hd + transposed(hd) + h @ transposed(h) + hd @ transposed(h)
    excess = (excess + transposed(excess)) / 2
    mu_b, vec = np.linalg.eigh(excess)
    if not np.all(mu_b > -1):
        raise ValueError("a trial elastic stretch is not positive definite")
    lam = 1 + mu_b
    e_trial = 0.5 * np.log1p(mu_b)                                        # principal trial log strains
    flat = int(np.prod(lead)) if lead else 1
    shear_b = np.broadcast_to(shear, lead).reshape(flat)
    bulk_b = np.broadcast_to(lame + 2 / 3 * shear, lead).reshape(flat)
    zero = np.zeros(flat)
    strain = np.zeros((flat, 1, 3, 3))
    strain[:, 0, [0, 1, 2], [0, 1, 2]] = e_trial.reshape(flat, 3)
    state = State(np.zeros((flat, 1, 3, 3)), np.zeros((flat, 1, 3, 3)), equivalent.reshape(flat, 1))
    stress, new, c, active = return_map(strain, state, bulk_b, shear_b,
                                         np.broadcast_to(yield_stress, lead).reshape(flat),
                                         np.broadcast_to(h_iso, lead).reshape(flat), zero, tangent=tangent)
    tau_p = np.diagonal(stress[:, 0], axis1=-2, axis2=-1).reshape(lead + (3,))
    plastic_p = np.diagonal(new.plastic_strain[:, 0], axis1=-2, axis2=-1).reshape(lead + (3,))
    e_elastic = e_trial - plastic_p
    tau = (tau_p[..., None, :] * vec) @ transposed(vec)
    b_excess = (np.expm1(2 * e_elastic)[..., None, :] * vec) @ transposed(vec)
    f = _EYE + h
    f_inv = np.linalg.inv(f)
    c_inv = f_inv @ transposed(f_inv)
    # Cp^-1 - I = F^-1 (be - I) F^-T + (C^-1 - I), with C^-1 - I = -C^-1 (C - I)
    deviation_new = f_inv @ b_excess @ transposed(f_inv) - c_inv @ (h + transposed(h) + transposed(h) @ h)
    deviation_new = (deviation_new + transposed(deviation_new)) / 2
    ep_new = new.equivalent.reshape(lead)
    piola = tau @ transposed(f_inv)
    active = active.reshape(lead)
    if not tangent:
        return piola, tau, _EYE + b_excess, deviation_new, ep_new, active, None
    c = c[:, 0].reshape(lead + (3, 3, 3, 3))
    modulus = np.einsum("...aabb->...ab", c)                              # d tau_a / d e_b
    two_mu_theta = 2 * c[..., 0, 1, 0, 1]                                 # tau_a - tau_b = 2 mu theta (e_a - e_b)
    # d tau / d be_tr (symmetric in its last pair): T_ijkl
    diag = modulus / (2 * lam[..., None, :])                              # d tau_a / d lambda_b
    axes = transposed(vec)
    outer = (axes[..., :, None] * axes[..., None, :]).reshape(lead + (3, 9))     # m_a = v_a v_a^T
    t = transposed(outer) @ diag @ outer                                  # [ij, kl]
    off = two_mu_theta[..., None, None] * _log_divided_difference(mu_b[..., :, None], mu_b[..., None, :])
    off = off * (1 - _EYE)
    pair = axes[..., :, None, :, None] * axes[..., None, :, None, :]      # v_a v_b^T
    pair_sym = (pair + np.swapaxes(pair, -3, -4)) / 2
    t = t + transposed(pair.reshape(lead + (9, 9))) @ (off.reshape(lead + (9, 1)) * pair_sym.reshape(lead + (9, 9)))
    fa = f @ (_EYE + deviation)
    dtau = 2 * (t.reshape(lead + (9, 3, 3)) @ fa[..., None, :, :])        # [ij, m, N]
    tangent_p = ((f_inv[..., None, :, :] @ dtau.reshape(lead + (3, 3, 9))).reshape(lead + (3, 3, 3, 3))
                 - piola[..., :, None, None, :] * f_inv[..., None, :, :, None])
    dtau = dtau.reshape(lead + (3, 3, 3, 3))
    return piola, tau, _EYE + b_excess, deviation_new, ep_new, active, (tangent_p, dtau)


def jacobian_excess(h):
    """det(I + h) - 1 without cancellation."""
    trace = np.trace(h, axis1=-2, axis2=-1)
    second = (trace ** 2 - np.einsum("...ij,...ji->...", h, h)) / 2
    return trace + second + np.linalg.det(h)
