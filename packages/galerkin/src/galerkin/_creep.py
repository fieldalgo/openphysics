# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small-strain isotropic Garofalo creep: a backward Euler material-point update in SI units.

Private: the first step of material nonlinearity in galerkin. No public solver calls it yet (the
connection to the 3D elastic entry point is designed in ``docs/packages/galerkin/creep.md``), so it
is outside the public units scan and its names are not registry names.

Constitutive law, isotropic, small strain::

    total strain   eps = eps_el + eps_cr + eps_th,   eps_th = alpha_th (T - T_ref) I
    stress         sigma = lam tr(eps_el) I + 2 G eps_el
    creep rate     d eps_cr/dt = (3/2) rate(q, T) s / q,   q = sqrt(3/2 s:s),  s = dev(sigma)
    Garofalo       rate(q, T) = A [sinh(a q)]^n exp(-Q / (R T))

A in 1/s, a in 1/Pa, n dimensionless (n >= 1), Q in J/mol, T in K (> 0), stress in Pa. Creep is
deviatoric, so eps_cr stays traceless. The temperature history is prescribed: each step evaluates
the rate at the end-of-step temperature (backward Euler, first order in the step).

Radial return: the trial deviator ``s_tr = 2 G dev(eps - eps_cr_old - eps_th)`` keeps its direction,
and the equivalent stress q solves the scalar equation ``q + 3 G dt rate(q) = q_tr`` on ``[0, q_tr]``
(left side convex and increasing for n >= 1), by Newton from an upper bound with a bisection guard.
The consistent tangent is, in Mandel notation (orthonormal 6-vectors)::

    C = K 1(x)1 + 2 G [ r P_dev + (h - r) N(x)N ],  r = q / q_tr,  h = dq/dq_tr = 1 / (1 + 3 G dt rate'(q))

with N the unit trial deviator. Outputs are stresses, strains and the creep dissipation density
q * dp per step (dp the equivalent creep strain increment); no fatigue life is derived from them.
"""
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from ._public import refuse_text
from .core.checks import readonly_copy, refuse_live

__all__ = []

#: J/(mol K), exact since the 2019 SI redefinition (N_A k_B).
GAS_CONSTANT = 8.314462618

_SQ2 = np.sqrt(2.0)
_PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))
_WEIGHT = np.array([1.0, 1.0, 1.0, _SQ2, _SQ2, _SQ2])
_ONE = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
_P_DEV = np.eye(6) - np.outer(_ONE, _ONE) / 3.0
_EPS = np.finfo(float).eps
_LN2 = np.log(2.0)
_POINT_ITERATIONS = 200


class CreepConvergenceError(RuntimeError):
    """A Newton iteration stopped without converging; no result, the completed history is kept.

    Shaped like ``JouleConvergenceError``: ``reason`` is the message, ``history`` the residual norms
    (or scalar residuals) in order, and the state at which it stopped is a read-only copy named
    ``last_<name>`` after the keyword it was given (``displacement``, ``strain`` or
    ``equivalent_stress``).
    """

    def __init__(self, reason, history, **state):
        if len(state) != 1:
            raise TypeError("CreepConvergenceError takes exactly one keyword state")
        (name, value), = state.items()
        super().__init__(reason)
        self.reason = reason
        self.history = tuple(float(h) for h in history)
        setattr(self, f"last_{name}", readonly_copy(np.asarray(value, dtype=float)))


def _scalar(value, name, *, positive=False, nonnegative=False):
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a real number")
    x = float(value)
    if not np.isfinite(x):
        raise ValueError(f"{name} must be finite")
    if positive and not x > 0.0:
        raise ValueError(f"{name} must be > 0")
    if nonnegative and not x >= 0.0:
        raise ValueError(f"{name} must be >= 0")
    return x


def _array(value, name, shape):
    refuse_text(name, value)
    refuse_live(value, name)
    a = np.asarray(value)
    if a.dtype.kind == "b" or a.dtype.kind not in "iuf":
        raise TypeError(f"{name} must contain real numbers")
    a = np.array(a, dtype=float, copy=True)
    if shape is not None and a.shape != shape:
        raise ValueError(f"{name} must have shape {shape}, got {a.shape}")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be finite")
    return a


def to_mandel(tensor):
    """(..., 3, 3) symmetric tensor -> (..., 6) Mandel vector [xx, yy, zz, sqrt2 yz, sqrt2 xz, sqrt2 xy]."""
    t = np.asarray(tensor, dtype=float)
    return np.stack([t[..., i, j] for i, j in _PAIRS], axis=-1) * _WEIGHT


def from_mandel(vector):
    """(..., 6) Mandel vector -> (..., 3, 3) symmetric tensor."""
    v = np.asarray(vector, dtype=float) / _WEIGHT
    out = np.empty(v.shape[:-1] + (3, 3))
    for k, (i, j) in enumerate(_PAIRS):
        out[..., i, j] = v[..., k]
        out[..., j, i] = v[..., k]
    return out


@dataclass(frozen=True)
class GarofaloCreep:
    """rate(q, T) = coefficient * sinh(stress_scale * q)**exponent * exp(-activation_energy / (R T)).

    coefficient A in 1/s (> 0), stress_scale alpha in 1/Pa (> 0), exponent n (>= 1, so that the
    rate is convex in q and its derivative finite at q = 0), activation_energy Q in J/mol (>= 0).
    """

    coefficient: float
    stress_scale: float
    exponent: float
    activation_energy: float

    def __post_init__(self):
        object.__setattr__(self, "coefficient", _scalar(self.coefficient, "coefficient", positive=True))
        object.__setattr__(self, "stress_scale", _scalar(self.stress_scale, "stress_scale", positive=True))
        n = _scalar(self.exponent, "exponent", positive=True)
        if n < 1.0:
            raise ValueError("exponent must be >= 1")
        object.__setattr__(self, "exponent", n)
        object.__setattr__(self, "activation_energy",
                           _scalar(self.activation_energy, "activation_energy", nonnegative=True))

    def log_prefactor(self, temperature):
        """log(A) - Q / (R T): the logarithm of the rate at sinh(alpha q) = 1."""
        return np.log(self.coefficient) - self.activation_energy / (GAS_CONSTANT * temperature)

    def rate_and_slope(self, q, log_prefactor):
        """(rate, d rate / dq) at equivalent stress q >= 0 for a given log prefactor (scalar)."""
        rate, slope = self.rates_and_slopes(np.array([q], dtype=float), np.array([log_prefactor], dtype=float))
        return float(rate[0]), float(slope[0])

    def rates_and_slopes(self, q, log_prefactor):
        """Elementwise (rate, d rate / dq) for arrays q >= 0 and log prefactors of the same shape."""
        n, a = self.exponent, self.stress_scale
        x = a * q
        rate = np.zeros_like(x)
        slope = np.zeros_like(x)
        zero = x == 0.0
        if n == 1.0:
            slope[zero] = np.exp(log_prefactor[zero]) * a
        on = ~zero
        xo = x[on]
        log_sinh = xo + np.log(-np.expm1(-2.0 * xo)) - _LN2
        rate[on] = np.exp(log_prefactor[on] + n * log_sinh)
        slope[on] = rate[on] * n * a / np.tanh(xo)
        return rate, slope

    def rate(self, q, temperature):
        """Equivalent creep strain rate in 1/s at equivalent stress q (Pa) and temperature (K)."""
        q = _scalar(q, "q", nonnegative=True)
        temperature = _scalar(temperature, "temperature", positive=True)
        return self.rate_and_slope(q, self.log_prefactor(temperature))[0]

    def stress_at_rate(self, rate, log_prefactor):
        """Elementwise q >= 0 at which the rate equals ``rate`` (> 0); inf when it overflows."""
        y = (np.log(rate) - log_prefactor) / self.exponent      # log sinh(alpha q)
        small = y < 700.0
        x = np.where(small, np.arcsinh(np.exp(np.where(small, y, 0.0))), y + _LN2)
        return x / self.stress_scale


@dataclass(frozen=True)
class CreepSolid:
    """Isotropic elastic constants, free thermal expansion and an optional creep law.

    youngs_modulus E (Pa, > 0), poisson_ratio in (-1, 0.5), linear_expansion_coefficient (1/K),
    stress_free_temperature (K, > 0) and creep (a GarofaloCreep, or None for linear thermoelasticity).
    """

    youngs_modulus: float
    poisson_ratio: float
    linear_expansion_coefficient: float
    stress_free_temperature: float
    creep: GarofaloCreep | None = None

    def __post_init__(self):
        e = _scalar(self.youngs_modulus, "youngs_modulus", positive=True)
        nu = _scalar(self.poisson_ratio, "poisson_ratio")
        if not -1.0 < nu < 0.5:
            raise ValueError("poisson_ratio must lie in (-1, 0.5)")
        object.__setattr__(self, "youngs_modulus", e)
        object.__setattr__(self, "poisson_ratio", nu)
        object.__setattr__(self, "linear_expansion_coefficient",
                           _scalar(self.linear_expansion_coefficient, "linear_expansion_coefficient"))
        object.__setattr__(self, "stress_free_temperature",
                           _scalar(self.stress_free_temperature, "stress_free_temperature", positive=True))
        if self.creep is not None and not isinstance(self.creep, GarofaloCreep):
            raise TypeError("creep must be a GarofaloCreep or None")

    @property
    def shear_modulus(self):
        return self.youngs_modulus / (2.0 * (1.0 + self.poisson_ratio))

    @property
    def lame_lambda(self):
        e, nu = self.youngs_modulus, self.poisson_ratio
        return e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu))

    @property
    def bulk_modulus(self):
        return self.youngs_modulus / (3.0 * (1.0 - 2.0 * self.poisson_ratio))

    def elastic_tangent(self):
        """(6, 6) Mandel isotropic stiffness lam 1(x)1 + 2 G I."""
        return self.lame_lambda * np.outer(_ONE, _ONE) + 2.0 * self.shear_modulus * np.eye(6)

    def thermal_strain(self, temperature):
        """(6,) Mandel free thermal strain alpha_th (T - T_ref) I."""
        return self.linear_expansion_coefficient * (temperature - self.stress_free_temperature) * _ONE


@dataclass(frozen=True)
class CreepPointState:
    """End-of-step state of one material point (Mandel 6-vectors unless noted).

    stress (Pa), creep_strain (1, traceless), equivalent_stress q (Pa), creep_increment dp (1, the
    equivalent creep strain of the step), dissipation_increment q dp (J/m^3), tangent (6, 6) Pa
    (the consistent d stress / d total strain) and iterations of the scalar Newton solve.
    """

    stress: np.ndarray
    creep_strain: np.ndarray
    equivalent_stress: float
    creep_increment: float
    dissipation_increment: float
    tangent: np.ndarray
    iterations: int


def _solve_equivalent_stress(law, q_trial, stiffness, log_prefactor):
    """Elementwise q in [0, q_trial] (q_trial > 0) with q + stiffness * rate(q) = q_trial (stiffness 3 G dt,
    a scalar or one per element).

    Newton from the upper bound min(q_trial, rate^-1(q_trial / stiffness)) with a bisection guard; each
    element iterates on its own until converged. Returns (q, iterations per element).
    """
    q_trial = np.asarray(q_trial, dtype=float)
    log_prefactor = np.broadcast_to(np.asarray(log_prefactor, dtype=float), q_trial.shape)
    stiffness = np.broadcast_to(np.asarray(stiffness, dtype=float), q_trial.shape)
    lo = np.zeros_like(q_trial)
    hi = np.minimum(q_trial, law.stress_at_rate(q_trial / stiffness, log_prefactor))
    q = hi.copy()
    result = np.full_like(q_trial, np.nan)
    iterations = np.zeros(q_trial.shape, dtype=int)
    active = np.ones(q_trial.shape, dtype=bool)
    history = []
    for iteration in range(1, _POINT_ITERATIONS + 1):
        idx = np.flatnonzero(active)
        qa, ta, la, ka = q[idx], q_trial[idx], log_prefactor[idx], stiffness[idx]
        rate, slope = law.rates_and_slopes(qa, la)
        g = qa + ka * rate - ta
        history.append(float(np.max(np.abs(g) / ta)))
        iterations[idx] = iteration
        exact = g == 0.0
        hi[idx] = np.where(g > 0.0, np.minimum(hi[idx], qa), hi[idx])
        lo[idx] = np.where(g < 0.0, np.maximum(lo[idx], qa), lo[idx])
        candidate = qa - g / (1.0 + ka * slope)
        outside = ~((lo[idx] <= candidate) & (candidate <= hi[idx]))
        candidate = np.where(outside, 0.5 * (lo[idx] + hi[idx]), candidate)
        # 16 eps: g is evaluated to a few ulps of its terms, and a tighter stop can cycle between neighbours
        done = (np.abs(candidate - qa) <= 16.0 * _EPS * ta) | (hi[idx] - lo[idx] <= 16.0 * _EPS * ta)
        result[idx[exact]] = qa[exact]
        finish = done & ~exact
        result[idx[finish]] = candidate[finish]
        q[idx] = candidate
        active[idx[exact | done]] = False
        if not active.any():
            return result, iterations
    raise CreepConvergenceError("equivalent stress: maximum iterations exceeded", history,
                                equivalent_stress=q[active])


@dataclass(frozen=True)
class CreepBatch:
    """Elementwise end-of-step state of many points: (P, 6) stress and creep_strain, (P,)
    equivalent_stress, creep_increment, dissipation_increment and iterations, (P, 6, 6) tangent."""

    stress: np.ndarray
    creep_strain: np.ndarray
    equivalent_stress: np.ndarray
    creep_increment: np.ndarray
    dissipation_increment: np.ndarray
    tangent: np.ndarray
    iterations: np.ndarray


def update_points(solid, strain, creep_strain, temperature, time_step):
    """``update_point`` for (P, 6) strains and creep strains and (P,) temperatures at one time step."""
    if not isinstance(solid, CreepSolid):
        raise TypeError("solid must be a CreepSolid")
    strain = _array(strain, "strain", None)
    if strain.ndim != 2 or strain.shape[1] != 6:
        raise ValueError("strain must have shape (P, 6)")
    creep_strain = _array(creep_strain, "creep_strain", strain.shape)
    temperature = _array(temperature, "temperature", (len(strain),))
    if not np.all(temperature > 0.0):
        raise ValueError("temperature must be > 0 K")
    time_step = _scalar(time_step, "time_step", positive=True)
    return _update_many(solid, strain, creep_strain, temperature, time_step)


def _update_many(solid, strain, creep_strain, temperature, time_step):
    lam, g2 = solid.lame_lambda, 2.0 * solid.shear_modulus
    count = len(strain)
    elastic = strain - creep_strain - solid.linear_expansion_coefficient * (
        temperature - solid.stress_free_temperature)[:, None] * _ONE
    trial = lam * np.sum(elastic[:, :3], axis=1)[:, None] * _ONE + g2 * elastic
    law = solid.creep
    zeros = np.zeros(count)
    if law is None:
        tangent = np.broadcast_to(solid.elastic_tangent(), (count, 6, 6)).copy()
        dev = trial - np.sum(trial[:, :3], axis=1)[:, None] / 3.0 * _ONE
        return CreepBatch(trial, creep_strain.copy(), np.sqrt(1.5 * np.sum(dev * dev, axis=1)), zeros, zeros.copy(),
                          tangent, np.zeros(count, dtype=int))
    deviator = trial - np.sum(trial[:, :3], axis=1)[:, None] / 3.0 * _ONE
    norm = np.sqrt(np.sum(deviator * deviator, axis=1))
    q_trial = np.sqrt(1.5) * norm
    stiffness = 1.5 * g2 * time_step                      # 3 G dt
    log_prefactor = law.log_prefactor(temperature)
    bulk = solid.bulk_modulus
    flowing = q_trial > 0.0
    q = np.zeros(count)
    iterations = np.zeros(count, dtype=int)
    if flowing.any():
        q[flowing], iterations[flowing] = _solve_equivalent_stress(law, q_trial[flowing], stiffness,
                                                                   log_prefactor[flowing])
    rate, slope = law.rates_and_slopes(q, log_prefactor)
    h = 1.0 / (1.0 + stiffness * slope)
    safe = np.where(flowing, q_trial, 1.0)
    ratio = np.where(flowing, q / safe, h)
    direction = np.where(flowing[:, None], deviator / np.where(flowing, norm, 1.0)[:, None], 0.0)
    dp = time_step * rate                                # not (q_trial - q) / 3G: that difference cancels
    stress = trial - (1.0 - ratio)[:, None] * deviator
    stress[~flowing] = trial[~flowing]
    new_creep = creep_strain + (np.sqrt(1.5) * dp)[:, None] * direction
    tangent = (bulk * np.outer(_ONE, _ONE) + (g2 * ratio)[:, None, None] * _P_DEV
               + (g2 * (h - ratio))[:, None, None] * direction[:, :, None] * direction[:, None, :])
    return CreepBatch(stress, new_creep, q, dp, q * dp, tangent, iterations)


def update_point(solid, strain, creep_strain, temperature, time_step):
    """Backward Euler update of one point: total strain and old creep strain are Mandel (6,).

    temperature (K, > 0) is the end-of-step value; time_step (s, > 0). Returns a CreepPointState.
    """
    if not isinstance(solid, CreepSolid):
        raise TypeError("solid must be a CreepSolid")
    strain = _array(strain, "strain", (6,))
    creep_strain = _array(creep_strain, "creep_strain", (6,))
    temperature = _scalar(temperature, "temperature", positive=True)
    time_step = _scalar(time_step, "time_step", positive=True)
    return _update(solid, strain, creep_strain, temperature, time_step)


def _update(solid, strain, creep_strain, temperature, time_step):
    """One point through the elementwise path, so that one point and a batch agree."""
    b = _update_many(solid, strain[None, :], creep_strain[None, :], np.array([temperature], dtype=float), time_step)
    return CreepPointState(b.stress[0], b.creep_strain[0], float(b.equivalent_stress[0]), float(b.creep_increment[0]),
                           float(b.dissipation_increment[0]), b.tangent[0], int(b.iterations[0]))


def _equivalent(stress):
    s = stress - np.sum(stress[:3]) / 3.0 * _ONE
    return float(np.sqrt(1.5 * (s @ s)))


@dataclass(frozen=True)
class CreepHistory:
    """A material-point history: (K, 6) Mandel stress, strain and creep strain, (K,) equivalent creep
    strain p and cumulative dissipation density (J/m^3), the first row the initial state."""

    time: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    creep_strain: np.ndarray
    equivalent_creep_strain: np.ndarray
    dissipation: np.ndarray


def _history_inputs(solid, time, values, temperature, name):
    if not isinstance(solid, CreepSolid):
        raise TypeError("solid must be a CreepSolid")
    t = _array(time, "time", None)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.diff(t) > 0.0):
        raise ValueError("time must be a strictly increasing 1D array of at least two instants")
    v = _array(values, name, (len(t), 6))
    temp = _array(temperature, "temperature", (len(t),))
    if not np.all(temp > 0.0):
        raise ValueError("temperature must be > 0 K")
    return t, v, temp


def integrate_strain_history(solid, *, time, strain, temperature):
    """Strain-controlled history from a stress-free, creep-free start at ``time[0]``.

    time (K,) s; strain (K, 6) Mandel total strain; temperature (K,) K. Returns a CreepHistory.
    """
    t, eps, temp = _history_inputs(solid, time, strain, temperature, "strain")
    return _run(solid, t, eps, temp, lambda k, state: eps[k])


def integrate_stress_history(solid, *, time, stress, temperature, tolerance=1e-13):
    """Stress-controlled history: at each step the total strain is found by Newton on the consistent
    tangent until the largest stress residual is <= tolerance * max|target|, or, once it is below
    1e-9 E max|strain guess| (the size of the terms whose cancellation bounds it), stops halving."""
    t, sig, temp = _history_inputs(solid, time, stress, temperature, "stress")
    tolerance = _scalar(tolerance, "tolerance", positive=True)
    compliance = np.linalg.inv(solid.elastic_tangent())
    eps0 = compliance @ sig[0] + solid.thermal_strain(temp[0])

    def strain_for(k, previous):
        creep, eps_guess = previous
        target = sig[k]
        goal = tolerance * float(np.max(np.abs(target)))
        floor = 1e-9 * solid.youngs_modulus * float(np.max(np.abs(eps_guess)))
        eps = eps_guess.copy()
        history = []
        for _ in range(50):
            state = _update(solid, eps, creep, temp[k], t[k] - t[k - 1])
            residual = state.stress - target
            norm = float(np.max(np.abs(residual)))
            if norm <= goal or (norm <= floor and history and norm >= 0.5 * history[-1]):
                return eps
            history.append(norm)
            eps = eps - np.linalg.solve(state.tangent, residual)
        raise CreepConvergenceError("stress control: maximum iterations exceeded", history, strain=eps)

    return _run(solid, t, sig, temp, strain_for, initial_strain=eps0, mixed=True)


def _run(solid, t, values, temp, strain_for, initial_strain=None, mixed=False):
    k_count = len(t)
    strain = np.zeros((k_count, 6))
    stress = np.zeros((k_count, 6))
    creep = np.zeros((k_count, 6))
    p = np.zeros(k_count)
    w = np.zeros(k_count)
    lam, g2 = solid.lame_lambda, 2.0 * solid.shear_modulus
    strain[0] = initial_strain if mixed else values[0]
    e0 = strain[0] - solid.thermal_strain(temp[0])
    stress[0] = lam * np.sum(e0[:3]) * _ONE + g2 * e0
    for k in range(1, k_count):
        if mixed:
            eps = strain_for(k, (creep[k - 1], strain[k - 1] + np.linalg.solve(
                solid.elastic_tangent(), values[k] - values[k - 1])
                + solid.thermal_strain(temp[k]) - solid.thermal_strain(temp[k - 1])))
        else:
            eps = strain_for(k, None)
        state = _update(solid, eps, creep[k - 1], temp[k], t[k] - t[k - 1])
        strain[k], stress[k], creep[k] = eps, state.stress, state.creep_strain
        p[k] = p[k - 1] + state.creep_increment
        w[k] = w[k - 1] + state.dissipation_increment
    return CreepHistory(t.copy(), strain, stress, creep, p, w)


# --- one load step on linear tetrahedra (test-grade; no public solver uses it) -------------------

def _p1_operators(mesh):
    from .core.tets import tet_gradients
    grads, volume = tet_gradients(mesh)
    t = mesh.num_tets
    b = np.zeros((t, 6, 12))
    for a in range(4):
        gx, gy, gz = grads[:, a, 0], grads[:, a, 1], grads[:, a, 2]
        c = 3 * a
        b[:, 0, c] = gx
        b[:, 1, c + 1] = gy
        b[:, 2, c + 2] = gz
        b[:, 3, c + 1], b[:, 3, c + 2] = gz / _SQ2, gy / _SQ2
        b[:, 4, c], b[:, 4, c + 2] = gz / _SQ2, gx / _SQ2
        b[:, 5, c], b[:, 5, c + 1] = gy / _SQ2, gx / _SQ2
    dofs = (3 * mesh.tets[:, :, None] + np.arange(3)).reshape(t, 12)
    return b, volume, dofs


def solve_step_p1(mesh, solid, *, prescribed_displacement, temperature, creep_strain, time_step,
                  displacement=None, relative_tolerance=1e-10, max_iterations=30):
    """One backward Euler load step on linear tetrahedra by full Newton with the consistent tangent.

    prescribed_displacement {(node, component): m}; temperature (N,) end-of-step nodal K (each element
    takes the mean of its four nodes); creep_strain (T, 6) Mandel at the start of the step;
    displacement (N, 3) start guess (zeros by default). Converged when the free-dof residual norm is
    <= relative_tolerance times the norm of the internal force over all dofs. Returns
    (displacement (N, 3), states (list of CreepPointState), residual history); raises
    CreepConvergenceError with the history and the last displacement otherwise.
    """
    b, volume, dofs = _p1_operators(mesh)
    n_dof = 3 * mesh.num_nodes
    nodal_t = _array(temperature, "temperature", (mesh.num_nodes,))
    if not np.all(nodal_t > 0.0):
        raise ValueError("temperature must be > 0 K")
    cell_t = nodal_t[mesh.tets].mean(axis=1)
    creep_old = _array(creep_strain, "creep_strain", (mesh.num_tets, 6))
    time_step = _scalar(time_step, "time_step", positive=True)
    u = np.zeros(n_dof) if displacement is None else _array(displacement, "displacement", (mesh.num_nodes, 3)).ravel()
    fixed = np.array(sorted(3 * n + c for n, c in prescribed_displacement), dtype=int)
    u[fixed] = [prescribed_displacement[(i // 3, i % 3)] for i in fixed]
    free = np.setdiff1d(np.arange(n_dof), fixed)
    rows = np.repeat(dofs, 12, axis=1).ravel()
    cols = np.tile(dofs, (1, 12)).ravel()
    history = []
    for _ in range(max_iterations + 1):
        strain = np.einsum("tij,tj->ti", b, u[dofs])
        states = [_update(solid, strain[e], creep_old[e], cell_t[e], time_step) for e in range(mesh.num_tets)]
        stress = np.array([s.stress for s in states])
        f_el = np.einsum("tji,tj->ti", b, stress) * volume[:, None]
        force = np.zeros(n_dof)
        np.add.at(force, dofs, f_el)
        residual = force[free]
        norm = float(np.linalg.norm(residual))
        history.append(norm)
        if norm <= relative_tolerance * float(np.linalg.norm(force)) or norm == 0.0:
            return u.reshape(-1, 3), states, history
        if len(history) > max_iterations:
            break
        tangent = np.array([s.tangent for s in states])
        k_el = np.einsum("tki,tkl,tlj->tij", b, tangent, b) * volume[:, None, None]
        k = sparse.csr_matrix((k_el.ravel(), (rows, cols)), shape=(n_dof, n_dof))
        u[free] -= spsolve(k[free][:, free].tocsc(), residual)
    raise CreepConvergenceError("global Newton: maximum iterations exceeded", history, displacement=u.reshape(-1, 3))


# Package-private names _anand and _creep3d share (no module imports another's underscore names).
EPS, ONE, P_DEV = _EPS, _ONE, _P_DEV
update_many = _update_many
array, scalar, solve_equivalent_stress = _array, _scalar, _solve_equivalent_stress
