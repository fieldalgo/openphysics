# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Phase change with several material regions (package-private; public through galerkin.phase_change).

One unknown per node, the lumped mixture enthalpy Hbar_i = sum_r w_i^r H_r(T_i) / w_i, where w_i^r is the
node's lumped weight from the triangles of region r. All regions meeting at a node share its temperature
T_i = Tbar_i(Hbar_i), the inverse of that monotone graph (flat on each isothermal plateau, kinked at every
solidus and liquidus). Each backward-Euler step solves

    storage + sum_r C_r(u_r(T)) + Hc T - B + G - F = 0,

with storage the lumped w (Hbar - Hbar_old)/dt (or, without phase change at an interface node, the
consistent per-region mass), u_r = integral of k_r dT the region's Kirchhoff function at the nodal
temperatures of its triangles, and C_r the edge form of region r's k = 1 P1 stiffness: one flux
K1^r_ij (u_r(T_j) - u_r(T_i)) per edge, added to row i and subtracted from row j. Normal-flux continuity at
an interface is the natural Galerkin condition (no contact resistance). See docs/packages/galerkin/phase_change.md.
"""
from collections.abc import Mapping
from numbers import Integral
from types import MappingProxyType

import numpy as np
from scipy.sparse import coo_array, diags_array
from scipy.sparse.linalg import splu

from ._heat_balance import balance_accepted, level_shift
from ._public import refuse_text
from ._rounding_floor import at_rounding, floored_ratio, rounding_stop, resolution
from .core import kernels

__all__ = ["NodeLaw", "RegionLaw", "advance", "balance_kept", "check_region_start", "dirichlet_map",
           "frozen_material", "real_value", "refuse_unresolved_drive", "sample_dirichlet", "solve"]

_TINY = np.finfo(float).tiny


class _Conductivity:
    """k(T) of one phase: a constant, or a table {"temperature": [...K], "value": [...W/(m K)]}, linear
    between its points; a temperature outside the table is refused (no extrapolation)."""

    def __init__(self, value, what):
        self.what = what
        if isinstance(value, Mapping):
            if set(value) != {"temperature", "value"}:
                raise ValueError(f"{what}: a table takes exactly 'temperature' and 'value'")
            T = np.array(value["temperature"], dtype=float)
            k = np.array(value["value"], dtype=float)
            if T.ndim != 1 or T.shape != k.shape or len(T) < 2:
                raise ValueError(f"{what}: 'temperature' and 'value' must be 1D of the same length >= 2")
            if not (np.all(np.isfinite(T)) and np.all(np.isfinite(k))):
                raise ValueError(f"{what}: table values must be finite")
            if np.any(np.diff(T) <= 0):
                raise ValueError(f"{what}: table temperatures must be strictly increasing")
            if np.any(k <= 0):
                raise ValueError(f"{what}: table conductivities must be > 0")
            self.T, self.k = T, k
            slope = np.diff(k) / np.diff(T)
            self.slope = slope
            self.cum = np.concatenate([[0.0], np.cumsum(np.diff(T) * (k[:-1] + 0.5 * slope * np.diff(T)))])
            self.lo, self.hi = float(T[0]), float(T[-1])
            self.max = float(k.max())
        else:
            k = float(value)
            if not np.isfinite(k) or k <= 0:
                raise ValueError(f"{what} must be a finite value > 0, got {value!r}")
            self.T = None
            self.k0 = k
            self.lo, self.hi = -np.inf, np.inf
            self.max = k

    def covers(self, T):
        T = np.asarray(T, dtype=float)
        return bool(np.all((T >= self.lo) & (T <= self.hi)))

    def value(self, T):
        T = np.asarray(T, dtype=float)
        if self.T is None:
            return np.full(T.shape, self.k0)
        j = np.clip(np.searchsorted(self.T, T, side="right") - 1, 0, len(self.T) - 2)
        return self.k[j] + self.slope[j] * (T - self.T[j])

    def integral(self, a, T):
        """integral of k from a to T (exact for the table)."""
        T = np.asarray(T, dtype=float)
        if self.T is None:
            return self.k0 * (T - a)
        return self._prim(T) - self._prim(np.asarray(a, dtype=float))

    def _prim(self, T):
        j = np.clip(np.searchsorted(self.T, T, side="right") - 1, 0, len(self.T) - 2)
        d = T - self.T[j]
        return self.cum[j] + d * (self.k[j] + 0.5 * self.slope[j] * d)


def _phases(spec, key, name, allow_phases):
    value = spec[key]
    if isinstance(value, Mapping) and set(value) == {"solid", "liquid"}:
        if not allow_phases:
            raise ValueError(f"regions[{name!r}]['{key}']: a region without solidus_temperature has one phase; "
                             "give one value")
        return value["solid"], value["liquid"]
    return value, value


def _number(value, what, positive=False, nonnegative=False):
    if isinstance(value, bool) or isinstance(value, (str, bytes)):
        raise ValueError(f"{what} must be a real number, got {value!r}")
    try:
        x = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{what} must be a real number, got {value!r}") from None
    if not np.isfinite(x) or (positive and x <= 0) or (nonnegative and x < 0):
        raise ValueError(f"{what} must be {'> 0' if positive else '>= 0' if nonnegative else 'finite'}, got {value!r}")
    return x


class RegionLaw:
    """One region's laws: H(T) (zero for the solid at the solidus, or c (T - T_ref) for an inert region),
    the Kirchhoff function u(T) = integral of k dT from the same reference, k(T) and the zone capacities."""

    KEYS = {"thermal_conductivity", "volumetric_heat_capacity", "volumetric_latent_heat",
            "solidus_temperature", "liquidus_temperature"}

    def __init__(self, name, spec, reference_temperature):
        if not isinstance(spec, Mapping):
            raise ValueError(f"regions[{name!r}] must be a mapping of material values")
        unknown = sorted(set(spec) - self.KEYS)
        if unknown:
            raise ValueError(f"regions[{name!r}]: unknown keys {unknown}; accepted {sorted(self.KEYS)}")
        for key in ("thermal_conductivity", "volumetric_heat_capacity"):
            if key not in spec:
                raise ValueError(f"regions[{name!r}] needs {key}")
        self.name = name
        has_s, has_l = "solidus_temperature" in spec, "liquidus_temperature" in spec
        if has_s != has_l:
            raise ValueError(f"regions[{name!r}]: give both solidus_temperature and liquidus_temperature, or neither")
        self.latent = _number(spec.get("volumetric_latent_heat", 0.0), f"regions[{name!r}] volumetric_latent_heat",
                              nonnegative=True)
        self.phase_change = has_s
        if not has_s and self.latent > 0:
            raise ValueError(f"regions[{name!r}]: a latent heat needs solidus_temperature and liquidus_temperature")
        k_s, k_l = _phases(spec, "thermal_conductivity", name, has_s)
        c_s, c_l = _phases(spec, "volumetric_heat_capacity", name, has_s)
        self.ks = _Conductivity(k_s, f"regions[{name!r}] thermal_conductivity" + ("['solid']" if has_s else ""))
        self.kl = _Conductivity(k_l, f"regions[{name!r}] thermal_conductivity['liquid']") if has_s else self.ks
        self.cs = _number(c_s, f"regions[{name!r}] volumetric_heat_capacity", positive=True)
        self.cl = _number(c_l, f"regions[{name!r}] volumetric_heat_capacity", positive=True)
        if has_s:
            self.Ts = _number(spec["solidus_temperature"], f"regions[{name!r}] solidus_temperature")
            self.Tl = _number(spec["liquidus_temperature"], f"regions[{name!r}] liquidus_temperature")
            if self.Ts > self.Tl:
                raise ValueError(f"regions[{name!r}]: solidus_temperature {self.Ts!r} exceeds liquidus_temperature "
                                 f"{self.Tl!r}")
            if self.ks.hi < self.Ts:
                raise ValueError(f"regions[{name!r}]: the solid conductivity table ends at {self.ks.hi!r} K, below "
                                 f"the solidus {self.Ts!r} K")
            if self.kl.lo > self.Tl:
                raise ValueError(f"regions[{name!r}]: the liquid conductivity table starts at {self.kl.lo!r} K, above "
                                 f"the liquidus {self.Tl!r} K")
            self.width = self.Tl - self.Ts
            self.cm = 0.5 * (self.cs + self.cl)
            self.Hl = self.cm * self.width + self.latent
            self.k_at_s = float(self.ks.value(self.Ts))
            self.k_at_l = float(self.kl.value(self.Tl))
            self.ul = 0.5 * (self.k_at_s + self.k_at_l) * self.width
            self.reference = self.Ts
        else:
            self.reference = float(reference_temperature)
            self.width = 0.0
        self.max_k = max(self.ks.max, self.kl.max)

    # breakpoints of H(T): (T_b, H below, H above)
    def breakpoints(self):
        if not self.phase_change:
            return []
        if self.width > 0:
            return [(self.Ts, 0.0, 0.0), (self.Tl, self.Hl, self.Hl)]
        return [(self.Ts, 0.0, self.latent)]

    def enthalpy(self, T):
        """H(T) off a plateau (at an isothermal melting temperature: the lower value)."""
        T = np.asarray(T, dtype=float)
        if not self.phase_change:
            return self.cs * (T - self.reference)
        H = np.where(T <= self.Ts, self.cs * (T - self.Ts), self.Hl + self.cl * (T - self.Tl))
        if self.width > 0:
            H = np.where((T > self.Ts) & (T < self.Tl), (self.cm + self.latent / self.width) * (T - self.Ts), H)
        return H

    def capacity(self, T):
        """dH/dT inside a segment (T not at a breakpoint)."""
        T = np.asarray(T, dtype=float)
        if not self.phase_change:
            return np.full(T.shape, self.cs)
        c = np.where(T < self.Ts, self.cs, self.cl)
        if self.width > 0:
            c = np.where((T > self.Ts) & (T < self.Tl), self.cm + self.latent / self.width, c)
        return c

    def covers(self, T):
        T = np.asarray(T, dtype=float)
        if not self.phase_change:
            return self.ks.covers(T)
        return self.ks.covers(T[T <= self.Ts]) and self.kl.covers(T[T >= self.Tl])

    def kirchhoff(self, T):
        """u(T) and k(T) (one value per temperature; the solid law at the solidus, the liquid at the liquidus)."""
        T = np.asarray(T, dtype=float)
        if not self.phase_change:
            return self.ks.integral(self.reference, T), self.ks.value(T)
        solid, liquid = T <= self.Ts, T >= self.Tl
        Tsol = np.where(solid, T, self.Ts)
        Tliq = np.where(liquid, T, self.Tl)
        u = np.where(solid, self.ks.integral(self.Ts, Tsol), self.ul + self.kl.integral(self.Tl, Tliq))
        k = np.where(solid, self.ks.value(Tsol), self.kl.value(Tliq))
        if self.width > 0:
            mushy = ~(solid | liquid)
            theta = T - self.Ts
            slope = (self.k_at_l - self.k_at_s) / self.width
            u = np.where(mushy, self.k_at_s * theta + 0.5 * slope * theta**2, u)
            k = np.where(mushy, self.k_at_s + slope * theta, k)
        return u, k

    def fraction(self, T):
        """liquid fraction off a plateau."""
        T = np.asarray(T, dtype=float)
        if not self.phase_change:
            return np.zeros(T.shape)
        if self.width > 0:
            return np.clip((T - self.Ts) / self.width, 0.0, 1.0)
        return np.where(T > self.Ts, 1.0, 0.0)


class NodeLaw:
    """The per-node mixture graph Hbar_i(T) and its inverse Tbar_i(Hbar), as padded breakpoint arrays."""

    def __init__(self, laws, node_weights):
        """laws: list of RegionLaw; node_weights: (R, N) lumped weights w_i^r."""
        R, N = node_weights.shape
        total = node_weights.sum(axis=0)
        if np.any(total <= 0):
            raise ValueError("every mesh node must belong to a triangle")
        a = node_weights / total                       # (R, N) shares
        self.share = a
        self.laws = laws
        lists = []
        for i in range(N):
            touching = [r for r in range(R) if a[r, i] > 0]
            pts = {}
            for r in touching:
                for Tb, lo, hi in laws[r].breakpoints():
                    pts.setdefault(Tb, []).append(r)
            if not pts:                              # an inert node: anchor at the first region's reference
                pts = {laws[touching[0]].reference: []}
            lists.append((touching, sorted(pts.items())))
        B = max(len(p) for _, p in lists)
        self.B = B
        Tb = np.full((N, B), np.inf)
        Hlo = np.full((N, B), np.inf)
        Hhi = np.full((N, B), np.inf)
        slope = np.zeros((N, B + 1))
        jump_regions = [[[] for _ in range(B)] for _ in range(N)]
        # per region with an isothermal jump: the node's enthalpy at the bottom and top of that jump (nan where the
        # region does not jump at the node), so that f is read from H off the plateau, not from the rounded T
        jump_bottom = np.full((R, N), np.nan)
        jump_top = np.full((R, N), np.nan)
        for i, (touching, pts) in enumerate(lists):
            temps = [t for t, _ in pts]
            for b, (t, regs) in enumerate(pts):
                Tb[i, b] = t
                lo = sum(a[r, i] * float(laws[r].enthalpy(t)) for r in touching)
                jump = sum(a[r, i] * laws[r].latent for r in regs if laws[r].width == 0)
                Hlo[i, b], Hhi[i, b] = lo, lo + jump
                jump_regions[i][b] = [r for r in regs if laws[r].width == 0 and laws[r].latent > 0]
                for r in jump_regions[i][b]:
                    jump_bottom[r, i], jump_top[r, i] = lo, lo + jump
            probes = [temps[0] - 1.0] + [0.5 * (temps[b] + temps[b + 1]) for b in range(len(temps) - 1)] + \
                [temps[-1] + 1.0]
            for b, tp in enumerate(probes):
                slope[i, b] = sum(a[r, i] * float(laws[r].capacity(tp)) for r in touching)
            slope[i, len(temps) + 1:] = slope[i, len(temps)]
        self.Tb, self.Hlo, self.Hhi, self.slope = Tb, Hlo, Hhi, slope
        self.jump_regions = jump_regions
        self.jump_bottom, self.jump_top = jump_bottom, jump_top
        self.count = np.array([len(p) for _, p in lists])
        self.min_slope = slope.min(axis=1)
        self.rows = np.arange(N)

    def enthalpy(self, T, refuse_plateau=None, rows=None):
        """Hbar(T) at ``rows`` (all nodes by default); at an isothermal plateau temperature the lower value, or
        refused naming ``refuse_plateau``."""
        rows = self.rows if rows is None else np.asarray(rows, dtype=int)
        T = np.asarray(T, dtype=float)
        if T.shape != rows.shape:
            raise ValueError("enthalpy takes one temperature per node")
        Tb, Hlo, Hhi, slope = self.Tb[rows], self.Hlo[rows], self.Hhi[rows], self.slope[rows]
        k = np.arange(len(rows))
        pos = np.sum(Tb < T[:, None], axis=1)
        p = np.minimum(pos, self.B - 1)
        at = (pos < self.B) & (Tb[k, p] == T)
        if refuse_plateau is not None:
            bad = at & (Hhi[k, p] > Hlo[k, p])
            if np.any(bad):
                raise ValueError(f"{refuse_plateau} equals an isothermal melting temperature at node "
                                 f"{int(rows[np.flatnonzero(bad)[0]])}: its enthalpy is not determined")
        below = Hlo[k, 0] - slope[k, 0] * (Tb[k, 0] - T)
        prev = np.maximum(pos - 1, 0)
        above = Hhi[k, prev] + slope[k, pos] * (T - Tb[k, prev])
        H = np.where(pos == 0, below, above)
        return np.where(at, Hlo[k, p], H)

    def temperature(self, H, side=None):
        """Tbar(H) and dTbar/dH; ``side`` > 0 takes the upper side at a kink, < 0 the lower; without it the
        lower side at the bottom of a plateau or at a plain kink, the upper side at the top of a plateau."""
        H = np.asarray(H, dtype=float)
        r = self.rows
        pos = np.sum(H[:, None] > self.Hhi, axis=1)               # breakpoints wholly below H
        p = np.minimum(pos, self.B - 1)
        on = (pos < self.B) & (H >= self.Hlo[r, p])                # on breakpoint p (plateau or plain kink)
        first = self.Tb[r, 0] - (self.Hlo[r, 0] - H) / self.slope[r, 0]
        prev = np.maximum(pos - 1, 0)
        after = self.Tb[r, prev] + (H - self.Hhi[r, prev]) / self.slope[r, pos]
        T = np.where(on, self.Tb[r, p], np.where(pos == 0, first, after))
        dT = 1.0 / self.slope[r, pos]
        lo, hi = self.Hlo[r, p], self.Hhi[r, p]
        plateau = hi > lo
        at_lo, at_hi = on & (H == lo), on & (H == hi)
        inside = on & plateau & ~at_lo & ~at_hi
        up = np.zeros(len(H)) if side is None else np.asarray(side, dtype=float)
        lower = 1.0 / self.slope[r, p]
        upper = 1.0 / self.slope[r, np.minimum(p + 1, self.B)]
        if side is None:
            d_lo, d_hi_plateau, d_plain = lower, upper, lower
        else:
            d_lo = np.where(up > 0, 0.0, lower)                   # bottom of a plateau: up enters it
            d_hi_plateau = np.where(up < 0, 0.0, upper)           # top of a plateau: down enters it
            d_plain = np.where(up > 0, upper, lower)
        dT = np.where(inside, 0.0, dT)
        dT = np.where(at_lo & plateau & ~at_hi, d_lo, dT)
        dT = np.where(at_hi & plateau, d_hi_plateau, dT)
        dT = np.where(on & ~plateau, d_plain, dT)
        return T, dT

    def at_kink(self, H):
        H = np.asarray(H, dtype=float)
        return np.any((H[:, None] == self.Hlo) | (H[:, None] == self.Hhi), axis=1)

    def fractions(self, H, T):
        """f_r,i per region (R, N): off a plateau f_r(T_i); on region r's plateau the node's share of the jump. For an
        isothermal region the side of its plateau is read from H: a node above the top is liquid (f = 1) and one
        below the bottom solid (f = 0), also where its temperature rounds to the melting temperature itself."""
        R = len(self.laws)
        f = np.array([self.laws[r].fraction(T) for r in range(R)])
        with np.errstate(invalid="ignore"):
            f = np.where(H > self.jump_top, 1.0, np.where(H < self.jump_bottom, 0.0, f))
        r_ = self.rows
        pos = np.sum(H[:, None] > self.Hhi, axis=1)
        p = np.minimum(pos, self.B - 1)
        on = (pos < self.B) & (H >= self.Hlo[r_, p]) & (self.Hhi[r_, p] > self.Hlo[r_, p])
        lo, hi = self.Hlo[r_, p], self.Hhi[r_, p]
        phi = np.zeros(len(H))
        phi[on] = (H[on] - lo[on]) / (hi[on] - lo[on])
        for i in np.flatnonzero(on):
            for rr in self.jump_regions[i][p[i]]:
                f[rr, i] = phi[i]
        return f

    def region_enthalpy(self, H, T):
        """H_r,i per region (R, N): the node's own Hbar where r is its only region; at a shared node H_r(T_i)
        off a plateau, plus L_r f_r,i on it; zero where r does not touch i. (Rebuilding H_r from T at every node
        would add a rounding of about eps |H| per node, which a step's change of stored heat can resolve.)"""
        f = self.fractions(H, T)
        out = np.zeros((len(self.laws), len(H)))
        for r, law in enumerate(self.laws):
            Hr = law.enthalpy(T)
            if law.phase_change and law.width == 0:
                Hr = np.where(T == law.Ts, law.latent * f[r], Hr)
            Hr = np.where(self.share[r] == 1.0, H, Hr)
            out[r] = np.where(self.share[r] > 0, Hr, 0.0)
        return out, f


def region_system(mesh, names, lumped):
    """Per-region k = 1 stiffness edges, lumped node weights (R, N), and per-region consistent masses."""
    n, tri = mesh.num_nodes, mesh.triangles
    reg = np.asarray(mesh.regions)
    local = np.asarray(kernels.p1_stiffness(mesh, 1.0))
    mass_local = np.asarray(kernels.p1_mass(mesh, 1.0))
    area = mesh.areas()
    edges, weights, masses, offsum, cells = [], [], [], [], []
    for r in range(len(names)):
        sel = reg == r
        t = tri[sel]
        cells.append(sel)
        rows = np.repeat(t, 3, axis=1).ravel()
        cols = np.tile(t, (1, 3)).ravel()
        K = coo_array((local[sel].ravel(), (rows, cols)), shape=(n, n)).tocsr().tocoo()
        off = K.row != K.col
        er, ec, ew = K.row[off], K.col[off], K.data[off]
        s = np.bincount(er, weights=ew, minlength=n)
        offsum.append(coo_array((ew, (er, ec)), shape=(n, n)) + diags_array(-s))
        upper = er < ec
        edges.append((er[upper], ec[upper], ew[upper]))
        w = np.zeros(n)
        np.add.at(w, t.ravel(), np.repeat(area[sel] / 3.0, 3))
        weights.append(w)
        if not lumped:
            masses.append(coo_array((mass_local[sel].ravel(), (rows, cols)), shape=(n, n)).tocsr())
    return edges, [k.tocsr() for k in offsum], np.array(weights), masses, cells


def edge_conduction_size(edge, u, n):
    """sum over a region's edges of |K1_ij| |u_j - u_i| per row: the conduction term's size from differences."""
    i, j, w = edge
    flux = np.abs(w * (u[j] - u[i]))
    return np.bincount(i, weights=flux, minlength=n) + np.bincount(j, weights=flux, minlength=n)


def edge_conduction(edge, u, n):
    i, j, w = edge
    f = w * (u[j] - u[i])
    return np.bincount(i, weights=f, minlength=n) - np.bincount(j, weights=f, minlength=n)


#: a problem whose temperatures differ by less than this share of their level, eps max|T| / (max T - min T), is
#: refused: its liquid fraction would then be wrong by about ten times that (measured at 300 K: 5.8e-7 at a drive
#: of 1e-6 K, 7.6e-6 at 1e-7 K); a melting range narrower than the drive is fine (its fraction follows H)
DRIVE_RESOLUTION = 1e-7
#: a step stalled below FLOOR stops only when its residual is within this many eps of its absolute terms, or is
#: below FLOOR of the terms as they drive the step: a slow descent in a step whose floor is far above its drive (a
#: drive of 1e-5 K at 300 K) is then no stall (measured: those sit at 8e4-1e6 eps and 1e-3-1e-2 of the drive)
STALL_ROUNDING = 1e4


def refuse_unresolved_drive(temperatures, where=""):
    """Refuse a problem whose temperature differences rounding at their level cannot resolve. ``temperatures`` are
    all temperatures the inputs give (initial, prescribed at every time, ambient, solidus and liquidus); a problem
    driven by a flux or a source as well is not judged here."""
    values = np.concatenate([np.ravel(np.asarray(t, dtype=float)) for t in temperatures])
    spread = float(np.ptp(values)) if values.size else 0.0
    if spread == 0.0:
        return
    level = float(np.max(np.abs(values)))
    worst = resolution(level, spread)
    if worst > DRIVE_RESOLUTION:
        raise ValueError(f"{where}the temperatures differ by {spread:.3g} K, below the rounding of temperatures near "
                         f"{level:.6g} K: eps T / dT = {worst:.1e} (above {DRIVE_RESOLUTION:g}), and the liquid "
                         "fraction would be wrong by about ten times that. Measure the temperatures from a nearby "
                         "reference (T - T_ref, the same physics) or drive the problem with a larger difference")


#: the stopping test, as for one material: the normalized free residual <= TARGET, or <= FLOOR and no longer halving
TARGET = 1e-12
FLOOR = 1e-8


class _Watched(list):
    """A residual history that calls ``notify()`` after each appended value (the 3D solve's monitor)."""

    def __init__(self, values, notify):
        super().__init__(values)
        self._notify = notify

    def append(self, value):
        super().append(value)
        self._notify()


def solve(mesh, regions, times, T0, dirichlet, sample, G, Hc, B, source, lumped, limits, error, by_region=None,
          ambient=()):
    """The region solve (NumPy, SI). ``limits`` = (MAX_ITERATIONS, ITERATIONS_PER_NODE, MAX_HALVINGS,
    RELAXATION_STEPS, BALANCE_TOLERANCE); ``error`` = PhaseChangeConvergenceError. ``by_region`` ({region name: K},
    or None for the nodal T0) sets each node's mixture enthalpy from every region's own initial temperature.
    ``ambient``: the convection ambient temperatures (for the drive's resolution check). Returns a dict of
    histories."""
    names = list(mesh.region_names)
    system = region_system(mesh, names, lumped)
    F = np.zeros(mesh.num_nodes)
    area = mesh.areas()
    np.add.at(F, mesh.triangles.ravel(), np.repeat(source * area / 3.0, 3))
    return advance(names, mesh.triangles, system, F, regions, times, T0, dirichlet, sample, G, Hc, B, lumped, limits,
                   error, by_region=by_region, ambient=ambient, driven=bool(np.any(G) or np.any(source)))


def advance(names, elements, system, F, regions, times, T0, dirichlet, sample, G, Hc, B, lumped, limits, error,
            by_region=None, ambient=(), driven=False, radiation=None, linear=None, monitor=None, record=None):
    """The backward-Euler steps of the region solve on an assembled system, in any dimension.

    ``elements`` (E, d+1) node ids and ``system`` = ``region_system``'s (edges, K1r, wr, Mr, cells) for those
    elements; ``F`` the nodal source load; ``driven`` whether a flux or a source drives the problem (else the drive's
    resolution is checked). The 2D solve passes none of the rest, which the 3D solve (galerkin.phase_change3d) uses:

    - ``radiation``: an object with ``outward(T)``, ``magnitude(T)``, ``drive(T)`` (the net rate's size per node),
      ``tangent(T)``, ``summands(T)`` (eps sigma (T^4 + T_amb^4) A), ``bound_matrix(T_max)`` (the consistent face
      matrix of 4 eps sigma T_max^3), ``nodes`` and ``levels`` (ambient temperatures): its outward rate joins the
      residual and the convection's place in the balance, its tangent the Jacobian, its summands the balance's
      convection-summand level; a trial with a radiating node at T <= 0 K is not admissible, and a relaxation step
      that takes one there raises; the relaxation adds bound_matrix(T_max) / (min capacity), T_max the largest of
      the iterate, the previous step, the ambients and the prescribed values;
    - ``linear(T, dT, ks, dt, R, jacobian)``: the Newton direction instead of the direct solve of
      ``jacobian()``'s free block;
    - ``monitor(i, iterations, r, H)``: called after every iteration of step i with its residual and iterate;
    - ``record``: an object whose ``begin(context)`` is called before the first step (``context``: node, laws,
      weights_by_region, H, T, d, lumped, masses) and ``step(i, H, T, storage, R, reaction, parts, d, iterations,
      norms, dt)`` after each accepted step instead of appending the nodal histories (``parts`` = (convective,
      radiative) outward rates, each None where absent); the residual histories are kept either way.
    """
    max_iterations, per_node, max_halvings, relaxation_steps, balance_tolerance, balance_kept = limits
    n = len(np.asarray(G))
    edges, K1r, wr, Mr, cells = system
    laws = []
    for r, name in enumerate(names):
        nodes = np.unique(elements[cells[r]])
        if by_region is not None:
            reference = by_region[name]
        else:
            reference = float(np.mean(T0[nodes])) if len(nodes) else 0.0
        laws.append(RegionLaw(name, regions[name], reference))
    if not driven:
        refuse_unresolved_drive([T0 if by_region is None else list(by_region.values()), *(sample(t, i) for i, t in enumerate(times)),
                                 list(ambient), *([law.Ts, law.Tl] for law in laws if law.latent > 0)])
    node = NodeLaw(laws, wr)
    weights = wr.sum(axis=0)
    interface = (wr > 0).sum(axis=0) > 1
    if not lumped:
        latent_here = np.zeros(n, dtype=bool)
        for r, law in enumerate(laws):
            if law.latent > 0:
                latent_here |= wr[r] > 0
        bad = interface & latent_here
        if np.any(bad):
            raise ValueError(f"lumped_mass=False is refused with regions when an interface node belongs to a region "
                             f"with latent heat (node {int(np.flatnonzero(bad)[0])}): its region enthalpy is not "
                             f"determined by T on a plateau")
    member = [wr[r] > 0 for r in range(len(laws))]
    fixed = np.array(list(dirichlet), dtype=int)
    free = np.setdiff1d(np.arange(n), fixed)

    def check_range(T, where):
        for r, law in enumerate(laws):
            if not law.covers(T[member[r]]):
                Tm = T[member[r]]
                raise ValueError(f"regions[{law.name!r}]: temperature [{float(Tm.min())!r}, {float(Tm.max())!r}] K "
                                 f"leaves its conductivity table {where}")

    if by_region is not None:
        # each node's mixture enthalpy from every region's own initial temperature (it keeps how much of a shared
        # node is melted, which a single temperature on a plateau cannot say)
        H = np.zeros(n)
        for r, law in enumerate(laws):
            T_r = by_region[law.name]
            if law.phase_change and law.width == 0 and law.latent > 0 and T_r == law.Ts:
                raise ValueError(f"initial_temperature[{law.name!r}] equals its isothermal melting temperature "
                                 f"{law.Ts!r} K: the melted share is not determined; start just below or above it")
            if not law.covers(np.array([T_r])):
                raise ValueError(f"regions[{law.name!r}]: initial temperature {T_r!r} K leaves its conductivity table")
            H = H + node.share[r] * float(law.enthalpy(T_r))
        T0 = node.temperature(H)[0]
        check_range(T0, "at time index 0")
    else:
        check_range(T0, "at time index 0")
        H = node.enthalpy(T0)
    d0 = sample(times[0], 0)

    def fixed_enthalpy(d, index):
        return node.enthalpy(d, refuse_plateau=f"a prescribed temperature at time index {index}", rows=fixed)

    if len(fixed):
        fixed_enthalpy(d0, 0)
    # convection takes a common temperature out first, or it would round at the size of the absolute temperature
    T_common = float(np.asarray(T0, dtype=float).ravel()[0])
    B0 = B - Hc @ np.full(n, T_common) if Hc is not None else None
    # each node's largest breakpoint temperature: its T is recovered from an H counted from those
    reference = np.max(np.where(np.isfinite(node.Tb), np.abs(node.Tb), 0.0), axis=1)

    def kirchhoff(T):
        us, ks = [], []
        for r, law in enumerate(laws):
            u = np.zeros(n)
            k = np.zeros(n)
            m = member[r]
            u[m], k[m] = law.kirchhoff(T[m])
            us.append(u)
            ks.append(k)
        return us, ks

    def storage_of(H, H_old, T, T_old, dt):
        if lumped:
            return weights * (H - H_old) / dt
        Hr, _ = node.region_enthalpy(H, T)
        Hr_old, _ = node.region_enthalpy(H_old, T_old)
        return sum(Mr[r] @ (Hr[r] - Hr_old[r]) for r in range(len(laws))) / dt

    def residual(H, H_old, T_old, dt, side=None):
        T, dT = node.temperature(H, side)
        us, ks = kirchhoff(T)
        storage = storage_of(H, H_old, T, T_old, dt)
        cond = sum(edge_conduction(edges[r], us[r], n) for r in range(len(laws)))
        R = storage + cond + G - F
        # the one-material scale: |M| |H - H_old| / dt + sum_r |K1^r| |u_r| + |G| + |F| (+ |Hc| |T| + |B|)
        scale = abs_M @ np.abs(H - H_old) / dt + sum(abs_K1r[r] @ np.abs(us[r]) for r in range(len(laws))) + \
            np.abs(G) + np.abs(F)
        # Newton's target is measured against the terms as they drive the step (conduction by differences of u,
        # convection from the common temperature); the absolute terms, with the enthalpies themselves, only set the
        # rounding floor (galerkin._rounding_floor), as in galerkin.phase_change
        target = abs_M @ np.abs(H - H_old) / dt + sum(edge_conduction_size(edges[r], us[r], n)
                                                      for r in range(len(laws))) + np.abs(G) + np.abs(F)
        conv = None
        if Hc is not None:
            conv = Hc @ (T - T_common) - B0
            R = R + conv
            scale = scale + abs_Hc @ np.abs(T) + np.abs(B)
            target = target + abs_Hc @ np.abs(T - T_common) + np.abs(B0)
        parts = (conv, None)
        if radiation is not None:
            # the outward radiation joins the convection's place: in the residual, its scales and the balance
            rad = radiation.outward(T)
            parts = (conv, rad)
            R = R + rad
            conv = rad if conv is None else conv + rad
            scale = scale + radiation.magnitude(T)
            target = target + radiation.drive(T)
        absolute = scale + abs_M @ (np.abs(H) + np.abs(H_old)) / dt
        return R, (scale, target, absolute), storage, conv, T, dT, ks, parts

    def normalized(R, scales):
        """max|R| over the free rows' driving scale, floored at the rounding of their absolute terms."""
        if len(free) == 0:
            return 0.0
        _scale, target, absolute = scales
        return floored_ratio(R[free], target[free], absolute[free], TARGET)

    def at_floor(R, scales):
        """Whether the free rows' residual is rounding of their absolute terms: only there may a step stop at FLOOR."""
        if len(free) == 0 or at_rounding(R[free], scales[2][free], STALL_ROUNDING):
            return True
        # or the residual is small against the terms as they drive the step (not only against the floor)
        return float(np.max(np.abs(R[free]))) <= FLOOR * max(float(np.max(scales[1][free])), float(np.finfo(float).tiny))

    abs_K1r = [abs(K) for K in K1r]
    abs_M = abs(diags_array(weights)) if lumped else abs(sum(Mr))
    abs_Hc = abs(Hc) if Hc is not None else None

    def jacobian(H, H_old, T_old, dt, side):
        T, dT = node.temperature(H, side)
        _, ks = kirchhoff(T)
        if lumped:
            J = diags_array(weights / dt)
        else:
            J = None
            for r, law in enumerate(laws):
                only = member[r] & ~interface
                dHr = np.where(only, 1.0, law.capacity(T) * dT)
                part = Mr[r] @ diags_array(dHr) / dt
                J = part if J is None else J + part
        for r in range(len(laws)):
            J = J + K1r[r] @ diags_array(ks[r] * dT)
        if Hc is not None:
            J = J + Hc @ diags_array(dT)
        if radiation is not None:
            J = J + radiation.tangent(T) @ diags_array(dT)
        return J

    def solve_free(J, rhs):
        delta = np.zeros(n)
        delta[free] = splu(J.tocsc()[free][:, free].tocsc()).solve(rhs[free])
        return delta

    def newton_direction(H, H_old, T_old, dt, R):
        side = -np.sign(R)
        for _ in range(3):
            if linear is None:
                delta = solve_free(jacobian(H, H_old, T_old, dt, side), -R)
            else:
                T, dT = node.temperature(H, side)
                delta = linear(T, dT, kirchhoff(T)[1], dt, R,
                               lambda side=side: jacobian(H, H_old, T_old, dt, side))
            kink = node.at_kink(H) & (delta != 0)
            wrong = kink & (np.sign(delta) != side)
            if not wrong.any():
                break
            side = np.where(wrong, np.sign(delta), side)
        return delta

    mu = max(law.max_k for law in laws) / max(float(node.min_slope.min()), _TINY)

    def admissible(T):
        if radiation is not None and not np.all(T[radiation.nodes] > 0):
            return False                       # radiation needs absolute temperatures
        return all(law.covers(T[member[r]]) for r, law in enumerate(laws))

    def balance(R, scale, storage, conv):
        """(imbalance, bound) of a step, as the check after each step computes them."""
        out_c = conv if conv is not None else np.zeros(n)
        reaction = R[fixed] if len(fixed) else np.zeros(0)
        imbalance = storage.sum() - (F.sum() + reaction.sum() - G.sum() - out_c.sum())
        bound = np.abs(storage).sum() + np.abs(F).sum() + np.abs(reaction).sum() + np.abs(G).sum() + \
            np.abs(out_c).sum()
        return float(imbalance), float(bound)

    def rounding(scale, H, H_old, dt):
        """Each node's rounding scale of the balance: the residual's scale, and the enthalpies themselves (they round,
        not their difference)."""
        return scale + abs_M @ (np.abs(H) + np.abs(H_old)) / dt

    def kept(imbalance, bound, scale, H, H_old, dt):
        """As the one-material solve (``balance_kept`` is its rule): the heat solves' rule, or an imbalance within a
        few eps of the convection term's own summands (h A |T| and the ambient load), uncapped; |T| counts each
        node's breakpoint temperatures too, from which its H is counted."""
        level = 0.0
        if Hc is not None:
            T = node.temperature(H)[0]
            level = float((abs_Hc @ (np.abs(T) + abs(T_common) + reference) + np.abs(B)).sum())
        if radiation is not None:
            # the radiation summands eps sigma (T^4 + T_amb^4) A: a body at its radiative ambient has net rates of
            # rounding size, as at its convective one
            level = level + float(radiation.summands(node.temperature(H)[0]).sum())
        return balance_kept(imbalance, bound, rounding(scale[0], H, H_old, dt).sum(), level, balance_tolerance)

    def balanced(R, scale, storage, conv, H, H_old, dt):
        imbalance, bound = balance(R, scale, storage, conv)
        return kept(imbalance, bound, scale, H, H_old, dt)

    def level_out(H, H_old, T_old, dt, R, scale, storage, conv):
        """The one-material solve's shift (galerkin._heat_balance.level_shift), within the regions' tables: the step
        shifted by one temperature on every free node so that its sum balances, kept only where the imbalance is the
        sum of the free rows and the shifted rows still round at their floor. The 2D region and the 3D solve share
        it here."""
        imbalance, _ = balance(R, scale, storage, conv)
        _, dT = node.temperature(H)
        unit = np.zeros(n)
        unit[free] = 1.0 / dT[free]                    # the enthalpy of 1 K

        def evaluate(trial):
            if not admissible(node.temperature(trial)[0]):
                return np.nan, None
            R_, scale_, storage_, conv_, *_ = residual(trial, H_old, T_old, dt)
            return balance(R_, scale_, storage_, conv_)[0], (R_, scale_, storage_, conv_)

        def accept(found):
            return normalized(found[0], found[1]) <= FLOOR and at_floor(found[0], found[1])
        done = level_shift(H, imbalance, R[free].sum(), unit, evaluate, accept)
        return None if done is None else (done[0], *done[1])

    def unbalanced(i, R, scale, storage, conv, r, norms):
        imbalance, bound = balance(R, scale, storage, conv)
        raise error(i, time=times[i], history=norms,
                    reason=f"the residual reached its rounding floor ({float(r):.3g}) but the step's heat balance "
                           f"{imbalance:.3g} is outside {balance_tolerance:g} of its bound {bound:.6g}")

    def step(i, H_old, T_old, d):
        dt = times[i] - times[i - 1]
        H = H_old.copy()
        if len(fixed):
            H[fixed] = fixed_enthalpy(d, i)
        R, scale, storage, conv, *_ = residual(H, H_old, T_old, dt)
        r = normalized(R, scale)
        norms, iterations, relaxing = [r], 0, 0
        if monitor is not None:
            norms = _Watched(norms, lambda: monitor(i, iterations, norms[-1], H))
        cap = max_iterations + per_node * len(free)
        # converged: the residual target AND the step's own heat balance (a step can meet the residual target with
        # its sum still outside the balance tolerance; it then iterates on). At least one iteration unless the
        # residual vanishes: a small source can be below the target at the start
        while len(free) and (r > TARGET or (iterations == 0 and r > 0) or not balanced(R, scale, storage, conv, H, H_old, dt)):
            if iterations >= cap:
                raise error(i, time=times[i], history=norms,
                            reason=f"{cap} iterations (normalized residual {float(r):.3g})")
            iterations += 1
            if relaxing:
                relaxing -= 1
                Jr = (diags_array(weights) if lumped else sum(Mr)) / dt + mu * sum(K1r)
                if Hc is not None:
                    Jr = Jr + Hc / max(float(node.min_slope.min()), _TINY)
                if radiation is not None:
                    # the radiative slope 4 eps sigma T^3 dT/dH, bounded with the largest temperature in sight
                    T_max = max(float(np.max(node.temperature(H)[0])), float(np.max(T_old)), *radiation.levels,
                                *(np.ravel(d) if len(fixed) else ()))
                    Jr = Jr + radiation.bound_matrix(T_max) / max(float(node.min_slope.min()), _TINY)
                trial = H + solve_free(Jr, -R)
                Tt, _ = node.temperature(trial)
                if radiation is not None and not np.all(Tt[radiation.nodes] > 0):
                    coldest = float(np.min(Tt[radiation.nodes]))
                    raise error(i, time=times[i], history=norms,
                                reason=f"a relaxation step took a radiating node to {coldest!r} K, not above 0 K")
                if not admissible(Tt):
                    left = [law.name for r_, law in enumerate(laws) if not law.covers(Tt[member[r_]])]
                    Tm = Tt[member[[law.name for law in laws].index(left[0])]]
                    raise error(i, time=times[i], history=norms,
                                reason=f"a relaxation step took regions[{left[0]!r}] to [{float(Tm.min())!r}, "
                                       f"{float(Tm.max())!r}] K, outside its conductivity table")
                H = trial
                R, scale, storage, conv, *_ = residual(H, H_old, T_old, dt)
                r = normalized(R, scale)
                norms.append(r)
                continue
            delta = newton_direction(H, H_old, T_old, dt, R)
            base = float(np.linalg.norm(R[free]))
            alpha, accepted = 1.0, False
            for _ in range(max_halvings + 1):
                trial = H + alpha * delta
                Tt, _ = node.temperature(trial)
                if admissible(Tt):
                    R_t, scale_t, storage_t, conv_t, *_ = residual(trial, H_old, T_old, dt)
                    if np.linalg.norm(R_t[free]) <= (1.0 - 1e-4 * alpha) * base:
                        accepted = True
                        break
                alpha *= 0.5
            if not accepted:
                if rounding_stop(norms, TARGET, r <= FLOOR and at_floor(R, scale), last=True) is not None:
                    if not balanced(R, scale, storage, conv, H, H_old, dt):
                        levelled = level_out(H, H_old, T_old, dt, R, scale, storage, conv)
                        if levelled is not None:
                            H, R, scale, storage, conv = levelled
                            r = normalized(R, scale)
                        if not balanced(R, scale, storage, conv, H, H_old, dt):
                            unbalanced(i, R, scale, storage, conv, r, norms)
                    break                      # at the rounding floor: no descent left
                relaxing = relaxation_steps
                iterations -= 1
                norms.append(r)
                continue
            r_new = normalized(R_t, scale_t)
            H, R, scale, storage, conv = trial, R_t, scale_t, storage_t, conv_t
            norms.append(r_new)
            # the floor accepts only a stalled iteration (galerkin._rounding_floor.rounding_stop): the residual at most
            # TARGET, or below FLOOR at rounding of its terms and no longer halving
            stop = rounding_stop(norms, TARGET, r_new <= FLOOR and at_floor(R_t, scale_t))
            r = r_new
            if stop is not None and balanced(R, scale, storage, conv, H, H_old, dt):
                break                          # stagnating at the rounding floor
        if r > FLOOR:
            raise error(i, time=times[i], history=norms, reason="residual above 1e-8")
        return H, iterations, list(norms)

    T = node.temperature(H)[0]
    hist = dict(T=[T], H=[H.copy()], d=[d0], its=[], res=[], storage=[], residual=[], reaction=[], C=[])
    if record is not None:
        record.begin(dict(node=node, laws=laws, weights_by_region=wr, H=H, T=T, d=d0, lumped=lumped, masses=Mr))
    for i in range(1, len(times)):
        dt = times[i] - times[i - 1]
        H_old, T_old = H.copy(), T.copy()
        d = sample(times[i], i)
        H, its, norms = step(i, H_old, T_old, d)
        R, scale, storage, conv, T, _, _, parts = residual(H, H_old, T_old, dt)
        check_range(T, f"at time index {i}")
        reaction = np.zeros(n)
        reaction[fixed] = R[fixed]
        out_c = conv if conv is not None else np.zeros(n)
        imbalance = storage.sum() - (F.sum() + reaction.sum() - G.sum() - out_c.sum())
        bound = np.abs(storage).sum() + np.abs(F).sum() + np.abs(reaction).sum() + np.abs(G).sum() + \
            np.abs(out_c).sum()
        if not kept(imbalance, bound, scale, H, H_old, dt):
            raise error(i, time=times[i], history=norms, reason=f"heat balance {float(imbalance):.3g} outside "
                                                                f"{balance_tolerance:g} of {float(bound):.6g}")
        if record is not None:
            record.step(i, H, T, storage, R, reaction, parts, d, its, norms, dt)
            hist["its"].append(its)
            hist["res"].append(tuple(norms))
            continue
        for key, v in (("T", T), ("H", H.copy()), ("d", d), ("storage", storage), ("residual", R),
                       ("reaction", reaction), ("C", out_c)):
            hist[key].append(v)
        hist["its"].append(its)
        hist["res"].append(tuple(norms))
    return dict(hist=hist, laws=laws, node=node, weights_by_region=wr, F=F, fixed=fixed, cells=cells, kirchhoff=kirchhoff,
                interface=interface, masses=Mr)


# ---- shared by the 2D and 3D public solves (galerkin.phase_change, galerkin.phase_change3d) ----------------

#: the convection term's own cancellation: its rate h (T - T_amb) is formed from terms of size h A |T|, which round at
#: about eps h A |T| however small the net rates are; a step's imbalance within this many eps of those terms is the
#: rounding of the convection term itself (a body at its ambient temperature), not a lost heat
CONVECTION_ROUNDING = 4


def balance_kept(imbalance, throughput, nodal_scale_sum, convective_level, tolerance, accepted=balance_accepted):
    """A step's heat balance holds: the heat solves' rule (``accepted``, by default
    ``_heat_balance.balance_accepted``: tolerance x the summed rates plus 4 eps x the nodal scale, at most 1e-6 of the
    rates), or |imbalance| <= CONVECTION_ROUNDING eps x ``convective_level`` (the convection term's own summands,
    h A |T| and its ambient load; 0 without convection). The second is not capped by the rates: a body at its ambient
    temperature has net rates of rounding size."""
    if accepted(imbalance, throughput, nodal_scale_sum, tolerance):
        return True
    return bool(abs(float(imbalance)) <= CONVECTION_ROUNDING * np.finfo(float).eps * float(convective_level))


def real_value(value, name):
    if isinstance(value, bool) or not isinstance(value, (Integral, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    value = float(value)
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return value


def dirichlet_map(prescribed_temperature, n):
    if not isinstance(prescribed_temperature, Mapping):
        raise ValueError("prescribed_temperature must map node indices to K values or callback(time)")
    out = {}
    for node, value in prescribed_temperature.items():
        if isinstance(node, bool) or not isinstance(node, (Integral, np.integer)) or not 0 <= int(node) < n:
            raise ValueError(f"prescribed_temperature: node index {node!r} is not an integer in [0, {n})")
        if not callable(value):
            value = real_value(value, f"prescribed_temperature[{node}]")
        out[int(node)] = value
    return dict(sorted(out.items()))


def sample_dirichlet(dirichlet, t):
    values = []
    for node, value in dirichlet.items():
        if callable(value):
            refuse_text(f"prescribed_temperature[{node}](time)", v := value(t))
            value = real_value(v, f"prescribed_temperature[{node}](time)")
        values.append(value)
    return np.array(values, dtype=float)


def check_region_start(regions, by_region, T0, dirichlet, times, fixed, touching):
    """The region solves' start against the prescribed temperatures at time[0]: the nodal T0, or with ``by_region``
    every region that touches a prescribed node (``touching(node) -> region names``) at the prescribed value."""
    if len(fixed):
        d0 = sample_dirichlet(dirichlet, times[0])
        # near 0 a temperature is compared to 1 K, or to the problem's largest temperature where that is smaller (as
        # solve_phase_change_heat compares it)
        melting = [abs(float(m[key])) for m in regions.values() if isinstance(m, Mapping)
                   for key in ("solidus_temperature", "liquidus_temperature") if key in m]
        starts_all = list(by_region.values()) if by_region is not None else list(np.abs(T0))
        floor = min(1.0, max([*melting, *(abs(float(v)) for v in starts_all),
                              *(float(np.max(np.abs(sample_dirichlet(dirichlet, t)))) for t in times)]))
        rounding = 32 * np.finfo(float).eps
        if by_region is None:
            gap, given = np.abs(T0[fixed] - d0), np.maximum(np.abs(T0[fixed]), np.abs(d0))
            if np.any(gap > rounding * np.maximum(given, floor)):
                raise ValueError("initial_temperature disagrees with the prescribed temperature at time[0]")
        else:
            # every region that touches a prescribed node must start at the prescribed value
            for node_id, value in zip(fixed, d0):
                starts = {name: by_region[name] for name in touching(node_id)}
                tol = rounding * max(floor, abs(value), *(abs(v) for v in starts.values()))
                if any(abs(v - value) > tol for v in starts.values()):
                    raise ValueError(f"initial_temperature disagrees with the prescribed temperature at time[0] at node "
                                     f"{int(node_id)}, shared by regions {starts}: give the prescribed value per time, "
                                     f"starting at the regions' common initial temperature")


def frozen_material(spec):
    def freeze(v):
        if isinstance(v, Mapping):
            return MappingProxyType({k: freeze(x) for k, x in v.items()})
        if isinstance(v, (list, tuple, np.ndarray)):
            return tuple(float(x) for x in v)
        return v
    return freeze(spec)
