# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Independent references for a 2D Richards-equation engine (variably saturated flow), written without it.

SI units (m, s); ``z`` points up and gravity acts along ``-z``; ``h`` is the pressure head (m), negative where
the soil is unsaturated. NumPy and SciPy only; nothing here imports an engine. Their own checks are in
``test_richards_references.py``; the stored van Genuchten profile of the Celia et al. (1990) case is in
``reference_values/richards/celia1990_vg_1d.json``.

Contents and sources:

- Soil laws. van Genuchten (1980) retention with Mualem's (1976) conductivity, ``m = 1 - 1/n``; the exponential
  conductivity of Gardner (1958) with the moisture content linear in ``K``, the choice of Srivastava and Yeh (1991)
  and of Tracy (2006).
- Gardner steady states in 1D: free drainage (uniform ``h``), the water-table column (also the drained lysimeter
  with an active seepage face at its base) and a stack of layers, each by the exact integration of Darcy's law,
  and the stored water of the stack in closed form.
- A Srivastava-Yeh type homogeneous column (Srivastava and Yeh 1991): the surface flux steps from ``q_A`` to
  ``q_B`` at ``t = 0`` above a water table. The eigenfunction series is re-derived here from the linear equation
  that ``K/Ks`` satisfies; its coefficients are checked against a numerical projection and the series against a
  Crank-Nicolson solution. The notation and the example values of the 1991 paper were not consulted.
- Tracy (2006), the 2D specified-head case: the steady solution and the transient series in the form restated
  by Barua, Kees and Kuzmin (2026), with ``gamma_2 = ((2 pi/a)^2 + lambda_k^2 + alpha^2/4)/c``, the form that
  separation of variables gives and the only one that satisfies the equation. A variant without ``lambda_k^2``
  (a possible misprint in the restatement) is kept apart at the end of the module, for a fault injection only.
- The Gardner Kirchhoff potential and the free-surface discharge ``Ks (H1^2 - H2^2)/(2 L)`` of a rectangular
  dam (Charnyi's result); the latter has no capillary fringe and is a comparison, not an exact reference.
- The front depth of an infiltration profile (where ``theta`` crosses a given value), as used for the Celia case.

References:
    van Genuchten, M. Th. (1980), Soil Sci. Soc. Am. J. 44(5), 892-898, doi:10.2136/sssaj1980.03615995004400050002x
    Mualem, Y. (1976), Water Resour. Res. 12(3), 513-522, doi:10.1029/WR012i003p00513
    Gardner, W. R. (1958), Soil Science 85(4), 228-232, doi:10.1097/00010694-195804000-00006
    Celia, M. A., Bouloutas, E. T., Zarba, R. L. (1990), Water Resour. Res. 26(7), 1483-1496,
        doi:10.1029/WR026i007p01483
    Srivastava, R., Yeh, T.-C. J. (1991), Water Resour. Res. 27(5), 753-762, doi:10.1029/90WR02772
    Tracy, F. T. (2006), Water Resour. Res. 42(8), doi:10.1029/2005WR004638
    Barua, A., Kees, C. E., Kuzmin, D. (2026), arXiv:2604.14107
"""
from dataclasses import dataclass
from functools import lru_cache
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


# ------------------------------------------------------------------------------------------------ soil laws
@dataclass(frozen=True)
class VanGenuchtenMualemSoil:
    """van Genuchten (1980) retention and Mualem (1976) conductivity, m = 1 - 1/n; saturated for h >= 0.

    Se = [1 + (alpha |h|)^n]^(-m),  theta = theta_r + (theta_s - theta_r) Se,
    K = Ks Se^l [1 - (1 - Se^(1/m))^m]^2,
    C = d theta/dh = (theta_s - theta_r) m n alpha (alpha |h|)^(n - 1) [1 + (alpha |h|)^n]^(-m - 1)   (h < 0).
    """

    residual_water_content: float
    saturated_water_content: float
    alpha: float                     # 1/m
    n: float
    saturated_conductivity: float    # m/s
    pore_connectivity: float = 0.5

    @property
    def m(self):
        return 1.0 - 1.0 / self.n

    def effective_saturation(self, h):
        h = np.asarray(h, float)
        a = self.alpha * np.abs(np.minimum(h, 0.0))
        return np.where(h < 0, (1.0 + a ** self.n) ** (-self.m), 1.0)

    def water_content(self, h):
        tr, ts = self.residual_water_content, self.saturated_water_content
        return tr + (ts - tr) * self.effective_saturation(h)

    def conductivity(self, h):
        se = self.effective_saturation(h)
        m = self.m
        # 1 - (1 - x)^m written without the cancellation of the plain form when x = Se^(1/m) is small.
        x = np.where(se < 1.0, se, 0.0) ** (1.0 / m)
        bracket = np.where(se < 1.0, -np.expm1(m * np.log1p(-x)), 1.0)
        return self.saturated_conductivity * se ** self.pore_connectivity * bracket ** 2

    def capacity(self, h):
        h = np.asarray(h, float)
        tr, ts, al, n, m = (self.residual_water_content, self.saturated_water_content, self.alpha, self.n, self.m)
        a = al * np.abs(np.minimum(h, 0.0))
        c = (ts - tr) * m * n * al * a ** (n - 1.0) * (1.0 + a ** n) ** (-m - 1.0)
        return np.where(h < 0, c, 0.0)


@dataclass(frozen=True)
class GardnerSoil:
    """Exponential conductivity with the moisture content linear in K; saturated for h >= 0.

    K = Ks e^(alpha h),  theta = theta_r + (theta_s - theta_r) e^(alpha h),  C = alpha (theta_s - theta_r) e^(alpha h).
    """

    residual_water_content: float
    saturated_water_content: float
    alpha: float                     # 1/m
    saturated_conductivity: float    # m/s

    def relative_conductivity(self, h):
        return np.exp(self.alpha * np.minimum(np.asarray(h, float), 0.0))

    def water_content(self, h):
        tr, ts = self.residual_water_content, self.saturated_water_content
        return tr + (ts - tr) * self.relative_conductivity(h)

    def conductivity(self, h):
        return self.saturated_conductivity * self.relative_conductivity(h)

    def capacity(self, h):
        h = np.asarray(h, float)
        d = self.saturated_water_content - self.residual_water_content
        return np.where(h < 0, self.alpha * d * self.relative_conductivity(h), 0.0)

    def time_unit(self):
        """(theta_s - theta_r)/(alpha Ks), s: the time scale of the dimensionless Gardner equation."""
        return (self.saturated_water_content - self.residual_water_content) / (self.alpha * self.saturated_conductivity)

    def kirchhoff_potential(self, h):
        """Phi(h) = int_-inf^h K dh: (Ks/alpha) e^(alpha h) for h < 0, Ks/alpha + Ks h for h >= 0 (m^2/s)."""
        h = np.asarray(h, float)
        ks, al = self.saturated_conductivity, self.alpha
        return np.where(h < 0, ks / al * np.exp(al * np.minimum(h, 0.0)), ks / al + ks * h)


#: The van Genuchten soil of the Celia et al. (1990) infiltration case, as restated by later sources.
CELIA_SOIL = VanGenuchtenMualemSoil(0.102, 0.368, 3.35, 2.0, 9.22e-5, 0.5)


# ------------------------------------------------------------------------------------------------ Gardner steady states
def free_drainage_head(soil, flux):
    """Uniform head of a deep Gardner column draining freely under the downward flux ``flux`` < Ks (m/s)."""
    if not 0 < flux < soil.saturated_conductivity:
        raise ValueError("free drainage needs 0 < flux < Ks")
    return math.log(flux / soil.saturated_conductivity) / soil.alpha


def water_table_steady_head(soil, flux, z):
    """Steady head above a water table at z = 0 (h = 0) under the downward surface flux ``flux`` (m/s).

    Darcy's law with a constant downward flux q gives K (dh/dz + 1) = q, so K - q decays as e^(-alpha z):
    h(z) = ln(q/Ks + (1 - q/Ks) e^(-alpha z))/alpha. This is also the drained lysimeter whose base is an active
    seepage face (h = 0 there).
    """
    q = flux / soil.saturated_conductivity
    return np.log(q + (1.0 - q) * np.exp(-soil.alpha * np.asarray(z, float))) / soil.alpha


def layered_steady_head(layers, flux, z):
    """Steady head in a stack of Gardner layers above a water table at z = 0 (h = 0), downward flux ``flux``.

    ``layers`` is a bottom-up sequence of (top elevation in m, GardnerSoil). In each layer, from its base z_i,
    K = q + (K_i(h(z_i)) - q) e^(-alpha_i (z - z_i)) with that layer's soil; h is continuous at the interfaces.
    A point on an interface takes the head there (the same from both sides).
    """
    z = np.asarray(z, float)
    out = np.full(z.shape, np.nan)
    base, h_base = 0.0, 0.0
    for top, soil in layers:
        k_base = soil.saturated_conductivity * math.exp(soil.alpha * min(h_base, 0.0))
        inside = (z >= base) & (z <= top)
        k = flux + (k_base - flux) * np.exp(-soil.alpha * (z[inside] - base))
        out[inside] = np.log(k / soil.saturated_conductivity) / soil.alpha
        k_top = flux + (k_base - flux) * math.exp(-soil.alpha * (top - base))
        base, h_base = top, math.log(k_top / soil.saturated_conductivity) / soil.alpha
    if np.any(np.isnan(out)):
        raise ValueError("z outside the layers")
    return out


def layered_steady_water(layers, flux, method="closed"):
    """int theta(h(z)) dz over the stack of ``layered_steady_head`` (m^2 per m of width), each layer with its own soil.

    ``method="quadrature"`` integrates theta(h_exact(z)) by adaptive quadrature (scipy.integrate.quad) in each
    layer (the registered route for LAY-W); ``"closed"`` (the default) uses the closed form, and the two agree to
    rounding. With K = q + (K_i - q) e^(-alpha (z - z_i)) on a layer of thickness H and theta linear in K, the
    integral is
    theta_r H + (theta_s - theta_r)/Ks [q H + (K_i - q)(1 - e^(-alpha H))/alpha].
    """
    if method == "quadrature":
        bases = [0.0] + [top for top, _ in layers[:-1]]
        return sum(quad(lambda z, s=soil: float(s.water_content(layered_steady_head(layers, flux, np.array([z]))[0])),
                        base, top, epsabs=0, epsrel=1e-13, limit=200)[0]
                   for base, (top, soil) in zip(bases, layers))
    if method != "closed":
        raise ValueError("method is 'closed' or 'quadrature'")
    total, base, h_base = 0.0, 0.0, 0.0
    for top, soil in layers:
        ks, al, thick = soil.saturated_conductivity, soil.alpha, top - base
        k_base = ks * math.exp(al * min(h_base, 0.0))
        span = soil.saturated_water_content - soil.residual_water_content
        total += soil.residual_water_content * thick + span / ks * (
            flux * thick + (k_base - flux) * -math.expm1(-al * thick) / al)
        k_top = flux + (k_base - flux) * math.exp(-al * thick)
        base, h_base = top, math.log(k_top / ks) / al
    return total


def rectangular_dam_discharge(conductivity, length, upstream_head, downstream_head):
    """Ks (H1^2 - H2^2)/(2 L) per unit depth (m^2/s): the exact discharge of the free-surface problem without a
    capillary fringe (Charnyi's result, cited through Polubarinova-Kochina). Not exact for a Richards model."""
    return conductivity * (upstream_head ** 2 - downstream_head ** 2) / (2.0 * length)


# ------------------------------------------------------------------------------------------------ Srivastava-Yeh column
def _sy_root_function(lam, scaled_length):
    return math.sin(lam * scaled_length) + 2.0 * lam * math.cos(lam * scaled_length)


@lru_cache(maxsize=16)
def _sy_roots(scaled_length, terms):
    out = np.empty(terms)
    for k in range(1, terms + 1):
        lo, hi = (k - 0.5) * math.pi / scaled_length, k * math.pi / scaled_length
        out[k - 1] = brentq(_sy_root_function, lo + 1e-14, hi - 1e-14, args=(scaled_length,),
                            xtol=1e-15, rtol=1e-15, maxiter=200)
    out.flags.writeable = False
    return out


@dataclass(frozen=True)
class SrivastavaYehColumn:
    """Homogeneous Gardner column above a water table; the surface flux steps from q_A to q_B at t = 0.

    z = 0 is the water table (h = 0), z = L the surface. With Z = alpha z, T = alpha Ks t/(theta_s - theta_r),
    L* = alpha L, Kr = K/Ks and q* = q/Ks the equation is linear:

        dKr/dT = d2Kr/dZ2 + dKr/dZ,   Kr(0, T) = 1,   (dKr/dZ + Kr)(L*, T) = q_B*,
        Kr(Z, 0) = q_A* + (1 - q_A*) e^(-Z)                  (the steady state of q_A),

    and its solution is

        Kr = q_B* + (1 - q_B*) e^(-Z)
             - 4 (q_B* - q_A*) e^((L* - Z)/2) e^(-T/4)
               sum_k sin(l_k L*) sin(l_k Z) e^(-l_k^2 T)/(1 + L*/2 + 2 l_k^2 L*),

    with l_k the positive roots of tan(l L*) + 2 l = 0, one in each ((k - 1/2) pi, k pi)/L*. Fluxes are positive
    downward (into the column through its surface).
    """

    soil: GardnerSoil
    length: float            # m
    initial_flux: float      # q_A, m/s
    flux: float              # q_B, m/s

    @property
    def scaled_length(self):
        return self.soil.alpha * self.length

    def roots(self, terms=400):
        return _sy_roots(self.scaled_length, terms)

    def coefficients(self, terms=400):
        """b_k with Kr - Kr_ss(q_B) = e^(-Z/2) e^(-T/4) sum_k b_k sin(l_k Z) e^(-l_k^2 T)."""
        lam, ls = self.roots(terms), self.scaled_length
        qa, qb = self.initial_flux / self.soil.saturated_conductivity, self.flux / self.soil.saturated_conductivity
        return -4.0 * (qb - qa) * math.exp(ls / 2) * np.sin(lam * ls) / (1.0 + ls / 2 + 2.0 * lam ** 2 * ls)

    def scaled_time(self, t):
        return np.asarray(t, float) / self.soil.time_unit()

    def relative_conductivity(self, z, t, terms=400):
        """Kr at elevations z (m) and one time t >= 0 (s)."""
        zs = self.soil.alpha * np.asarray(z, float)
        tt = float(self.scaled_time(t))
        lam, b = self.roots(terms), self.coefficients(terms)
        qb = self.flux / self.soil.saturated_conductivity
        series = np.sin(np.multiply.outer(zs, lam)) @ (b * np.exp(-lam ** 2 * tt))
        return qb + (1.0 - qb) * np.exp(-zs) + np.exp(-zs / 2 - tt / 4) * series

    def pressure_head(self, z, t, terms=400):
        return np.log(self.relative_conductivity(z, t, terms)) / self.soil.alpha

    def initial_head(self, z):
        return water_table_steady_head(self.soil, self.initial_flux, z)

    def final_head(self, z):
        return water_table_steady_head(self.soil, self.flux, z)


#: The column of the registered SY checks (not the 1991 paper's example values).
SY_SOIL = GardnerSoil(0.06, 0.40, 1.0, 1.0e-5)
SY_COLUMN = SrivastavaYehColumn(SY_SOIL, 10.0, 0.1e-5, 0.9e-5)


# ------------------------------------------------------------------------------------------------ Tracy (2006), 2D
@dataclass(frozen=True)
class Tracy2D:
    """Tracy (2006), 2D specified-head case on [0, a] x [0, L], z up; Gardner soil, theta linear in K.

    With hbar = e^(alpha h) - e^(alpha h_r) and c = alpha (theta_s - theta_r)/Ks the equation is linear,
    div grad hbar + alpha d hbar/dz = c d hbar/dt. Data: h = h_r at z = 0 and initially; no flow at x = 0, a;
    at z = L, h = ln(e^(alpha h_r) + (h0/2)(1 - cos(2 pi x/a)))/alpha with h0 = 1 - e^(alpha h_r). Then

        hbar_ss = (h0/2) e^(alpha (L - z)/2) [sinh(alpha z/2)/sinh(alpha L/2) - cos(2 pi x/a) sinh(b1 z)/sinh(b1 L)],
        b1 = sqrt(alpha^2/4 + (2 pi/a)^2),
        hbar = hbar_ss + (h0/(L c)) e^(alpha (L - z)/2)
               sum_k (-1)^k l_k [e^(-g1 t)/g1 - cos(2 pi x/a) e^(-g2 t)/g2] sin(l_k z),
        l_k = k pi/L,  g1 = (l_k^2 + alpha^2/4)/c,  g2 = ((2 pi/a)^2 + l_k^2 + alpha^2/4)/c.

    The series converges at t = 0 only as O(1/N) (the initial state jumps at the top edge).
    """

    alpha: float               # 1/m
    reference_head: float      # h_r, m
    width: float               # a, m
    height: float              # L, m
    saturated_water_content: float
    residual_water_content: float
    saturated_conductivity: float

    @property
    def h0(self):
        return 1.0 - math.exp(self.alpha * self.reference_head)

    @property
    def beta1(self):
        return math.sqrt((self.alpha / 2) ** 2 + (2 * math.pi / self.width) ** 2)

    @property
    def c(self):
        return self.alpha * (self.saturated_water_content - self.residual_water_content) / self.saturated_conductivity

    @property
    def slowest_decay_time(self):
        """tau = 1/g1 for k = 1 = c/((pi/L)^2 + alpha^2/4), s."""
        return self.c / ((math.pi / self.height) ** 2 + self.alpha ** 2 / 4)

    def soil(self):
        return GardnerSoil(self.residual_water_content, self.saturated_water_content, self.alpha,
                           self.saturated_conductivity)

    def top_head(self, x):
        x = np.asarray(x, float)
        return np.log(math.exp(self.alpha * self.reference_head)
                      + 0.5 * self.h0 * (1.0 - np.cos(2 * math.pi * x / self.width))) / self.alpha

    def steady_hbar(self, x, z):
        al, L, a, b1 = self.alpha, self.height, self.width, self.beta1
        x, z = np.asarray(x, float), np.asarray(z, float)
        return (self.h0 / 2) * np.exp(al * (L - z) / 2) * (
            np.sinh(al * z / 2) / math.sinh(al * L / 2)
            - np.cos(2 * math.pi * x / a) * np.sinh(b1 * z) / math.sinh(b1 * L))

    def _gammas(self, lam):
        al, a, c = self.alpha, self.width, self.c
        return (lam ** 2 + al ** 2 / 4) / c, ((2 * math.pi / a) ** 2 + lam ** 2 + al ** 2 / 4) / c

    def transient_part(self, x, z, t, terms=400):
        al, L, a, c = self.alpha, self.height, self.width, self.c
        x, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(z, float))
        k = np.arange(1, terms + 1)
        lam = k * math.pi / L
        g1, g2 = self._gammas(lam)
        sign_lam = (-1.0) ** k * lam
        a1 = sign_lam * np.exp(-g1 * t) / g1
        a2 = sign_lam * np.exp(-g2 * t) / g2
        s = np.sin(np.multiply.outer(z, lam))
        series = s @ a1 - np.cos(2 * math.pi * x / a) * (s @ a2)
        return (self.h0 / (L * c)) * np.exp(al * (L - z) / 2) * series

    def hbar(self, x, z, t=None, terms=400):
        """hbar at (x, z) and time t (s); t=None is the steady state."""
        out = self.steady_hbar(x, z)
        return out if t is None else out + self.transient_part(x, z, t, terms)

    def pressure_head(self, x, z, t=None, terms=400):
        return np.log(math.exp(self.alpha * self.reference_head) + self.hbar(x, z, t, terms)) / self.alpha


def tracy_case(reference_head):
    """The registered Tracy cases: a = L = 10 m, alpha 0.5 1/m, theta 0.15-0.45, Ks 1e-5 m/s; h_r = -2 m (smooth)
    or -10 m (dry). These values are the registration's own, not Tracy's."""
    return Tracy2D(0.5, reference_head, 10.0, 10.0, 0.45, 0.15, 1.0e-5)


# ------------------------------------------------------------------------------------------------ profile measures
def front_depth(z, theta, crossing, top=None):
    """Depth below ``top`` (default max z) of the highest point where theta rises through ``crossing`` going up.

    Linear interpolation between the nodes of a 1D profile sorted by increasing z; None when there is no crossing.
    """
    z, theta = np.asarray(z, float), np.asarray(theta, float)
    top = z[-1] if top is None else top
    i = np.nonzero((theta[:-1] < crossing) & (theta[1:] >= crossing))[0]
    if len(i) == 0:
        return None
    i = i[-1]
    zf = z[i] + (crossing - theta[i]) / (theta[i + 1] - theta[i]) * (z[i + 1] - z[i])
    return float(top - zf)


# ------------------------------------------------------------------------------------------------ fault injection only
class TracyMisprintedGamma2(Tracy2D):
    """NOT A REFERENCE. Tracy's series with g2 = ((2 pi/a)^2 + alpha^2/4)/c, without l_k^2.

    That is how the restatement of Barua, Kees and Kuzmin (2026) reads through one transcription; whether the
    misprint is there or in Tracy (2006) is not known. It does not satisfy the equation (relative residual about 1)
    and does not return the initial state at t = 0. It exists only to be used, deliberately, as a wrong reference
    in a fault injection.
    """

    def _gammas(self, lam):
        al, a, c = self.alpha, self.width, self.c
        return (lam ** 2 + al ** 2 / 4) / c, np.full_like(lam, ((2 * math.pi / a) ** 2 + al ** 2 / 4) / c)
