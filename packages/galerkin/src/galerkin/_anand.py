# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain isotropic Anand viscoplasticity at a material point: backward Euler, SI units.

Private, beside ``_creep`` (Garofalo), with the same elastic part, radial return and error.

    plastic rate    dp/dt = A' [sinh(xi q / s)]^(1/m),   A' = A exp(-Q / (R T))
    flow            d eps_p/dt = (3/2) dp/dt dev(sigma) / q
    resistance      ds/dt = h0 |1 - s/s*|^a sign(1 - s/s*) dp/dt,   s* = s_hat (dp/dt / A')^N

A (1/s) > 0, Q (J/mol) >= 0, xi > 0, 0 < m <= 1, h0 (Pa) >= 0, a >= 1 (a < 1 makes the slope of the
resistance law infinite at s = s*), s_hat (Pa) > 0, N >= 0, initial resistance s0 (Pa) > 0.
With h0 = 0 the resistance stays s0 and the law is Garofalo's with alpha = xi / s0 and n = 1 / m.

Each step solves for (q, s) together by a damped 2x2 Newton, q in (0, q_trial], s > 0, started from
the Garofalo solve at the old resistance; the residuals are

    F1 = q + 3 G dt rate(q, s) - q_trial,   F2 = s - s_old - h0 dt rate(q, s) phi(1 - s / s*(q, s))

with s* written as s_hat [sinh(xi q / s)]^(N/m) (the rate eliminated). The consistent tangent has the
form of ``_creep``'s with h = dq/dq_trial from the 2x2 linearization.
"""
from dataclasses import dataclass

import numpy as np

from ._creep import GAS_CONSTANT, CreepConvergenceError, CreepSolid, GarofaloCreep
from ._creep import EPS as _EPS, ONE as _ONE, P_DEV as _P_DEV, array as _array, scalar as _scalar
from ._creep import solve_equivalent_stress as _solve_equivalent_stress

__all__ = []

_LN2 = np.log(2.0)


@dataclass(frozen=True)
class AnandLaw:
    """Anand constants in SI: coefficient A (1/s), activation_energy Q (J/mol), stress_multiplier xi,
    rate_sensitivity m, hardening_modulus h0 (Pa), hardening_exponent a, saturation_coefficient s_hat
    (Pa), saturation_exponent N."""

    coefficient: float
    activation_energy: float
    stress_multiplier: float
    rate_sensitivity: float
    hardening_modulus: float
    hardening_exponent: float
    saturation_coefficient: float
    saturation_exponent: float

    def __post_init__(self):
        put = lambda name, value: object.__setattr__(self, name, value)  # noqa: E731
        put("coefficient", _scalar(self.coefficient, "coefficient", positive=True))
        put("activation_energy", _scalar(self.activation_energy, "activation_energy", nonnegative=True))
        put("stress_multiplier", _scalar(self.stress_multiplier, "stress_multiplier", positive=True))
        m = _scalar(self.rate_sensitivity, "rate_sensitivity", positive=True)
        if m > 1.0:
            raise ValueError("rate_sensitivity must lie in (0, 1]")
        put("rate_sensitivity", m)
        put("hardening_modulus", _scalar(self.hardening_modulus, "hardening_modulus", nonnegative=True))
        a = _scalar(self.hardening_exponent, "hardening_exponent", positive=True)
        if a < 1.0:
            raise ValueError("hardening_exponent must be >= 1")
        put("hardening_exponent", a)
        put("saturation_coefficient", _scalar(self.saturation_coefficient, "saturation_coefficient", positive=True))
        put("saturation_exponent", _scalar(self.saturation_exponent, "saturation_exponent", nonnegative=True))

    def log_prefactor(self, temperature):
        """log A' = log A - Q / (R T)."""
        return np.log(self.coefficient) - self.activation_energy / (GAS_CONSTANT * temperature)

    def garofalo(self, resistance):
        """The Garofalo law of this one at a fixed resistance: alpha = xi / s, n = 1 / m."""
        return GarofaloCreep(self.coefficient, self.stress_multiplier / resistance, 1.0 / self.rate_sensitivity,
                             self.activation_energy)


def _phi(law, u):
    """(phi(u), phi'(u)) of |u|^a sign(u)."""
    a = law.hardening_exponent
    if a == 1.0:
        return u, 1.0
    mag = abs(u)
    return np.copysign(mag ** a, u), a * mag ** (a - 1.0)


def resistance_update(law, *, resistance, plastic_increment, time_step, temperature):
    """Backward Euler resistance for a prescribed equivalent plastic increment dp (> 0) over a step:
    s = s_old + h0 dp phi(1 - s / s*), s* = s_hat (dp / (dt A'))^N. Scalar Newton with a bracket."""
    s_old = _scalar(resistance, "resistance", positive=True)
    dp = _scalar(plastic_increment, "plastic_increment", positive=True)
    dt = _scalar(time_step, "time_step", positive=True)
    temperature = _scalar(temperature, "temperature", positive=True)
    s_star = law.saturation_coefficient * np.exp(
        law.saturation_exponent * (np.log(dp / dt) - law.log_prefactor(temperature)))
    k = law.hardening_modulus * dp
    lo, hi = min(s_old, s_star), max(s_old, s_star)
    s = s_old
    history = []
    for _ in range(200):
        phi, slope = _phi(law, 1.0 - s / s_star)
        f = s - s_old - k * phi
        history.append(f)
        if f == 0.0:
            return s
        if f > 0.0:
            hi = min(hi, s)
        else:
            lo = max(lo, s)
        candidate = s - f / (1.0 + k * slope / s_star)
        if not lo <= candidate <= hi:
            candidate = 0.5 * (lo + hi)
        if abs(candidate - s) <= 2.0 * _EPS * s or hi - lo <= 2.0 * _EPS * hi:
            return candidate
        s = candidate
    raise CreepConvergenceError("resistance: maximum iterations exceeded", history, resistance=s)


@dataclass(frozen=True)
class AnandPointState:
    """End-of-step state (Mandel 6-vectors): stress (Pa), plastic_strain, resistance s (Pa),
    equivalent_stress q (Pa), plastic_increment dp, dissipation_increment q dp (J/m^3), tangent (6, 6) Pa
    and iterations of the 2x2 Newton solve."""

    stress: np.ndarray
    plastic_strain: np.ndarray
    resistance: float
    equivalent_stress: float
    plastic_increment: float
    dissipation_increment: float
    tangent: np.ndarray
    iterations: int


def _residuals(law, q, s, q_trial, s_old, stiffness, time_step, log_prefactor):
    """F (2, P), Jacobian (2, 2, P) in (q, s) and the rate (P,), elementwise for q > 0 and s > 0."""
    xi, inv_m = law.stress_multiplier, 1.0 / law.rate_sensitivity
    x = xi * q / s
    log_sinh = x + np.log(-np.expm1(-2.0 * x)) - _LN2
    coth = 1.0 / np.tanh(x)
    rate = np.exp(log_prefactor + inv_m * log_sinh)
    rate_q = rate * inv_m * coth * xi / s
    rate_s = -rate * inv_m * coth * xi * q / (s * s)
    s_star = law.saturation_coefficient * np.exp(law.saturation_exponent * inv_m * log_sinh)
    star_q = s_star * law.saturation_exponent * inv_m * coth * xi / s
    star_s = -s_star * law.saturation_exponent * inv_m * coth * xi * q / (s * s)
    u = 1.0 - s / s_star
    u_q = s / (s_star * s_star) * star_q
    u_s = -1.0 / s_star + s / (s_star * s_star) * star_s
    phi, dphi = _phi(law, u)
    dphi = np.broadcast_to(dphi, np.shape(u))
    k = law.hardening_modulus * time_step
    f = np.array([q + stiffness * rate - q_trial, s - s_old - k * rate * phi])
    jac = np.array([[1.0 + stiffness * rate_q, stiffness * rate_s],
                    [-k * (rate_q * phi + rate * dphi * u_q), 1.0 - k * (rate_s * phi + rate * dphi * u_s)]])
    return f, jac, rate


def update_point(solid, law, strain, plastic_strain, resistance, temperature, time_step, *, max_iterations=50):
    """Backward Euler update: total strain and old plastic strain Mandel (6,), old resistance (Pa),
    end-of-step temperature (K), time_step (s). Returns an AnandPointState."""
    if not isinstance(solid, CreepSolid) or solid.creep is not None:
        raise TypeError("solid must be a CreepSolid without a creep law (the elastic part)")
    if not isinstance(law, AnandLaw):
        raise TypeError("law must be an AnandLaw")
    strain = _array(strain, "strain", (6,))
    plastic_strain = _array(plastic_strain, "plastic_strain", (6,))
    resistance = _scalar(resistance, "resistance", positive=True)
    temperature = _scalar(temperature, "temperature", positive=True)
    time_step = _scalar(time_step, "time_step", positive=True)
    if isinstance(max_iterations, (bool, np.bool_)) or not isinstance(max_iterations, (int, np.integer)) \
            or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer")
    return _update(solid, law, strain, plastic_strain, resistance, temperature, time_step, int(max_iterations))


def _update(solid, law, strain, plastic_strain, s_old, temperature, time_step, max_iterations=50):
    """One point through the elementwise path, so that one point and a batch agree."""
    b = _update_many(solid, law, strain[None, :], plastic_strain[None, :], np.array([s_old], dtype=float),
                     np.array([temperature], dtype=float), time_step, max_iterations)
    return AnandPointState(b.stress[0], b.plastic_strain[0], float(b.resistance[0]), float(b.equivalent_stress[0]),
                           float(b.plastic_increment[0]), float(b.dissipation_increment[0]), b.tangent[0],
                           int(b.iterations[0]))


@dataclass(frozen=True)
class AnandBatch:
    """Elementwise end-of-step state of many points: (P, 6) stress and plastic_strain, (P,) resistance,
    equivalent_stress, plastic_increment, dissipation_increment and iterations, (P, 6, 6) tangent."""

    stress: np.ndarray
    plastic_strain: np.ndarray
    resistance: np.ndarray
    equivalent_stress: np.ndarray
    plastic_increment: np.ndarray
    dissipation_increment: np.ndarray
    tangent: np.ndarray
    iterations: np.ndarray


def update_points(solid, law, strain, plastic_strain, resistance, temperature, time_step, *, max_iterations=50):
    """``update_point`` for (P, 6) strains and plastic strains and (P,) resistances and temperatures."""
    if not isinstance(solid, CreepSolid) or solid.creep is not None:
        raise TypeError("solid must be a CreepSolid without a creep law (the elastic part)")
    if not isinstance(law, AnandLaw):
        raise TypeError("law must be an AnandLaw")
    strain = _array(strain, "strain", None)
    if strain.ndim != 2 or strain.shape[1] != 6:
        raise ValueError("strain must have shape (P, 6)")
    plastic_strain = _array(plastic_strain, "plastic_strain", strain.shape)
    resistance = _array(resistance, "resistance", (len(strain),))
    temperature = _array(temperature, "temperature", (len(strain),))
    if not (np.all(resistance > 0.0) and np.all(temperature > 0.0)):
        raise ValueError("resistance and temperature must be > 0")
    time_step = _scalar(time_step, "time_step", positive=True)
    return _update_many(solid, law, strain, plastic_strain, resistance, temperature, time_step, int(max_iterations))


def _update_many(solid, law, strain, plastic_strain, s_old, temperature, time_step, max_iterations=50):
    lam, g2 = solid.lame_lambda, 2.0 * solid.shear_modulus
    count = len(strain)
    elastic = strain - plastic_strain - solid.linear_expansion_coefficient * (
        temperature - solid.stress_free_temperature)[:, None] * _ONE
    trial = lam * np.sum(elastic[:, :3], axis=1)[:, None] * _ONE + g2 * elastic
    deviator = trial - np.sum(trial[:, :3], axis=1)[:, None] / 3.0 * _ONE
    norm = np.sqrt(np.sum(deviator * deviator, axis=1))
    q_trial = np.sqrt(1.5) * norm
    stiffness = 1.5 * g2 * time_step
    log_prefactor = law.log_prefactor(temperature)
    bulk = solid.bulk_modulus
    flowing = q_trial > 0.0
    q = np.zeros(count)
    s = s_old.copy()
    rate = np.zeros(count)
    dq_dtrial = np.empty(count)
    iterations = np.zeros(count, dtype=int)
    # q_trial = 0: no flow; h is the rate slope at q = 0 (finite only for m = 1)
    still = ~flowing
    slope0 = np.exp(log_prefactor[still]) * law.stress_multiplier / s_old[still] \
        if law.rate_sensitivity == 1.0 else np.zeros(int(still.sum()))
    dq_dtrial[still] = 1.0 / (1.0 + stiffness * slope0)
    idx = np.flatnonzero(flowing)
    if idx.size:
        alpha = law.stress_multiplier / s_old[idx]
        unit = GarofaloCreep(law.coefficient, 1.0, 1.0 / law.rate_sensitivity, law.activation_energy)
        y, _ = _solve_equivalent_stress(unit, alpha * q_trial[idx], alpha * stiffness, log_prefactor[idx])
        qa, sa = y / alpha, s_old[idx].copy()
        ta, so, la = q_trial[idx], s_old[idx], log_prefactor[idx]
        active = np.ones(idx.size, dtype=bool)
        history = []
        for iteration in range(1, max_iterations + 1):
            a = np.flatnonzero(active)
            f, jac, _ = _residuals(law, qa[a], sa[a], ta[a], so[a], stiffness, time_step, la[a])
            history.append(float(np.max(np.maximum(np.abs(f[0]) / ta[a], np.abs(f[1]) / sa[a]))))
            iterations[idx[a]] = iteration
            det = jac[0, 0] * jac[1, 1] - jac[0, 1] * jac[1, 0]
            dq = (-f[0] * jac[1, 1] + f[1] * jac[0, 1]) / det
            ds = (-f[1] * jac[0, 0] + f[0] * jac[1, 0]) / det
            step = np.ones(a.size)
            bad = ~((qa[a] + dq > 0.0) & (qa[a] + dq <= ta[a]) & (sa[a] + ds > 0.0))
            while bad.any():
                step[bad] *= 0.5
                if np.any(step < 1e-30):
                    raise CreepConvergenceError("anand: no admissible Newton step", history,
                                                iterate=[qa[a][0], sa[a][0]])
                trial_q, trial_s = qa[a] + step * dq, sa[a] + step * ds
                bad = ~((trial_q > 0.0) & (trial_q <= ta[a]) & (trial_s > 0.0))
            qa[a] = qa[a] + step * dq
            sa[a] = sa[a] + step * ds
            done = (np.abs(step * dq) <= 4.0 * _EPS * ta[a]) & (np.abs(step * ds) <= 4.0 * _EPS * sa[a])
            active[a[done]] = False
            if not active.any():
                break
        else:
            first = np.flatnonzero(active)[0]
            raise CreepConvergenceError("anand: maximum iterations exceeded", history, iterate=[qa[first], sa[first]])
        f, jac, ra = _residuals(law, qa, sa, ta, so, stiffness, time_step, la)
        det = jac[0, 0] * jac[1, 1] - jac[0, 1] * jac[1, 0]
        q[idx], s[idx], rate[idx], dq_dtrial[idx] = qa, sa, ra, jac[1, 1] / det
    safe = np.where(flowing, q_trial, 1.0)
    ratio = np.where(flowing, q / safe, dq_dtrial)
    direction = np.where(flowing[:, None], deviator / np.where(flowing, norm, 1.0)[:, None], 0.0)
    dp = time_step * rate
    stress = trial - (1.0 - ratio)[:, None] * deviator
    stress[~flowing] = trial[~flowing]
    tangent = (bulk * np.outer(_ONE, _ONE) + (g2 * ratio)[:, None, None] * _P_DEV
               + (g2 * (dq_dtrial - ratio))[:, None, None] * direction[:, :, None] * direction[:, None, :])
    return AnandBatch(stress, plastic_strain + (np.sqrt(1.5) * dp)[:, None] * direction, s, q, dp, q * dp, tangent,
                      iterations)


@dataclass(frozen=True)
class AnandHistory:
    """(K, 6) Mandel strain, stress, plastic strain; (K,) resistance, equivalent plastic strain p and
    cumulative dissipation density (J/m^3); the first row the initial state."""

    time: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    plastic_strain: np.ndarray
    resistance: np.ndarray
    equivalent_plastic_strain: np.ndarray
    dissipation: np.ndarray


def integrate_history(solid, law, *, time, strain, stress, controlled, temperature, initial_resistance,
                      tolerance=1e-13):
    """Mixed-control history from a plastic-free start. ``controlled`` (6,) bool marks the Mandel
    components whose strain is prescribed (from ``strain`` (K, 6)); the others follow ``stress``
    (K, 6). Each step finds the free strains by Newton on the consistent tangent until the free stress
    residual is <= tolerance * max|stress|, or stops halving below 1e-9 E max|strain|."""
    mask = np.asarray(controlled)
    if mask.shape != (6,) or mask.dtype != bool:
        raise ValueError("controlled must be a (6,) boolean array")
    t = _array(time, "time", None)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.diff(t) > 0.0):
        raise ValueError("time must be a strictly increasing 1D array of at least two instants")
    eps_in = _array(strain, "strain", (len(t), 6))
    sig_in = _array(stress, "stress", (len(t), 6))
    temp = _array(temperature, "temperature", (len(t),))
    if not np.all(temp > 0.0):
        raise ValueError("temperature must be > 0 K")
    s0 = _scalar(initial_resistance, "initial_resistance", positive=True)
    free = ~mask
    k_count = len(t)
    out_eps = np.zeros((k_count, 6))
    out_sig = np.zeros((k_count, 6))
    out_pl = np.zeros((k_count, 6))
    out_s = np.full(k_count, s0)
    out_p = np.zeros(k_count)
    out_w = np.zeros(k_count)
    elastic = solid.elastic_tangent()

    def elastic_mixed(target_strain, target_stress, temperature_k):
        """Initial state: elastic, prescribed strain where controlled, prescribed stress elsewhere."""
        eps = np.where(mask, target_strain, 0.0)
        thermal = solid.thermal_strain(temperature_k)
        # sigma = C (eps - th); solve the free strains so that sigma[free] = target
        rhs = target_stress[free] - elastic[np.ix_(free, mask)] @ (eps[mask] - thermal[mask]) \
            + elastic[np.ix_(free, free)] @ thermal[free]
        if free.any():
            eps[free] = np.linalg.solve(elastic[np.ix_(free, free)], rhs)
        return eps, elastic @ (eps - thermal)

    out_eps[0], out_sig[0] = elastic_mixed(eps_in[0], sig_in[0], temp[0])
    for k in range(1, k_count):
        dt = t[k] - t[k - 1]
        eps = out_eps[k - 1].copy()
        eps[mask] = eps_in[k, mask]
        eps[free] += (solid.thermal_strain(temp[k]) - solid.thermal_strain(temp[k - 1]))[free]  # a guess
        goal = tolerance * max(float(np.max(np.abs(sig_in[k]))), 1.0)
        history = []
        for _ in range(60):
            state = _update(solid, law, eps, out_pl[k - 1], out_s[k - 1], temp[k], dt)
            if not free.any():
                break
            residual = state.stress[free] - sig_in[k, free]
            norm = float(np.max(np.abs(residual)))
            floor = 1e-9 * solid.youngs_modulus * float(np.max(np.abs(eps)))
            if norm <= goal or (norm <= floor and history and norm >= 0.5 * history[-1]):
                break
            history.append(norm)
            eps[free] -= np.linalg.solve(state.tangent[np.ix_(free, free)], residual)
        else:
            raise CreepConvergenceError("mixed control: maximum iterations exceeded", history, strain=eps)
        out_eps[k], out_sig[k], out_pl[k], out_s[k] = eps, state.stress, state.plastic_strain, state.resistance
        out_p[k] = out_p[k - 1] + state.plastic_increment
        out_w[k] = out_w[k - 1] + state.dissipation_increment
    return AnandHistory(t.copy(), out_eps, out_sig, out_pl, out_s, out_p, out_w)


# Package-private: the batch update _creep3d calls.
update_many = _update_many
