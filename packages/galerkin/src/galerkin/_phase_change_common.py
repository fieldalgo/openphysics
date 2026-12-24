# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The enthalpy laws, the P1 operators in edge form, the boundary loads and the input checks of galerkin.phase_change.

Package-private: galerkin.phase_change and galerkin.melting_convection import these names so that neither reads the
other's private names. Moved unchanged from galerkin.phase_change (only the names lost their underscore);
``Material.liquid_fraction_slope`` is new, for the Darcy term's derivative in galerkin.melting_convection.
"""
from collections.abc import Mapping
from numbers import Integral

import numpy as np
from scipy.sparse import coo_array, diags_array

from ._heat_balance import balance_accepted
from ._public import refuse_text
from .core import kernels

PHASES = ("solid", "liquid")

#: the convection term's own cancellation: its rate h (T - T_amb) is formed from terms of size h A |T|, which round at
#: about eps h A |T| however small the net rates are; a step's imbalance within this many eps of those terms is the
#: rounding of the convection term itself (a body at its ambient temperature), not a lost heat
CONVECTION_ROUNDING = 4


def balance_kept(imbalance, throughput, nodal_scale_sum, convective_level, tolerance):
    """A step's heat balance holds: the heat solves' rule (``_heat_balance.balance_accepted``: tolerance x the summed
    rates plus 4 eps x the nodal scale, at most 1e-6 of the rates), or |imbalance| <= CONVECTION_ROUNDING eps x
    ``convective_level`` (the convection term's own summands, h A |T| and its ambient load; 0 without convection).
    The second is not capped by the rates: a body at its ambient temperature has net rates of rounding size."""
    if balance_accepted(imbalance, throughput, nodal_scale_sum, tolerance):
        return True
    return bool(abs(float(imbalance)) <= CONVECTION_ROUNDING * np.finfo(float).eps * float(convective_level))


def positive(value, name):
    if isinstance(value, bool) or not isinstance(value, (Integral, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    value = float(value)
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and > 0, got {value!r}")
    return value


def real(value, name):
    if isinstance(value, bool) or not isinstance(value, (Integral, float, np.floating, np.integer)):
        raise ValueError(f"{name} must be a finite real number, got {value!r}")
    value = float(value)
    if not np.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return value


def phases(value, name):
    """(solid, liquid) from a positive scalar or {"solid": x, "liquid": y}."""
    if isinstance(value, Mapping):
        keys = set(value)
        if keys != set(PHASES):
            raise ValueError(f"{name} as a mapping must have exactly the keys 'solid' and 'liquid', got {sorted(map(str, keys))}")
        return tuple(positive(value[p], f"{name}[{p!r}]") for p in PHASES)
    v = positive(value, name)
    return v, v


class Material:
    """The piecewise enthalpy, temperature, Kirchhoff and liquid-fraction laws."""

    def __init__(self, k, c, latent, solidus, liquidus):
        self.ks, self.kl = k
        self.cs, self.cl = c
        self.L = latent
        self.Ts, self.Tl = solidus, liquidus
        self.width = liquidus - solidus
        self.cm = 0.5 * (self.cs + self.cl)
        self.Hl = self.cm * self.width + latent          # enthalpy at the liquidus
        self.mushy_capacity = self.cm + (latent / self.width if self.width > 0 else np.inf)
        self.ul = 0.5 * (self.ks + self.kl) * self.width  # Kirchhoff value at the liquidus

    def enthalpy(self, T):
        T = np.asarray(T, dtype=float)
        H = np.where(T <= self.Ts, self.cs * (T - self.Ts), self.Hl + self.cl * (T - self.Tl))
        if self.width > 0:
            mushy = (T > self.Ts) & (T < self.Tl)
            H = np.where(mushy, self.mushy_capacity * (T - self.Ts), H)
        return H

    def _zones(self, H, side=None):
        """Solid, liquid and mushy masks; ``side`` > 0 puts a node exactly at a kink on its upper side."""
        if side is None:
            solid = H <= 0.0
            liquid = H >= self.Hl
        else:
            up = side > 0
            solid = (H < 0.0) | ((H == 0.0) & ~up)
            liquid = (H > self.Hl) | ((H == self.Hl) & up)
            if self.Hl == 0.0:       # no mushy interval: a kink node is solid or liquid by its side
                solid = (H < 0.0) | ((H == 0.0) & ~up)
                liquid = ~solid
        return solid, liquid, ~(solid | liquid)

    def temperature(self, H, side=None):
        """T(H) and dT/dH (without ``side``: the solid side at H = 0, the liquid side at H = Hl)."""
        solid, liquid, mushy = self._zones(H, side)
        T = np.where(solid, self.Ts + H / self.cs, self.Tl + (H - self.Hl) / self.cl)
        dT = np.where(solid, 1.0 / self.cs, 1.0 / self.cl)
        if self.width > 0:
            T = np.where(mushy, self.Ts + H / self.mushy_capacity, T)
            dT = np.where(mushy, 1.0 / self.mushy_capacity, dT)
        else:
            T = np.where(mushy, self.Ts, T)
            dT = np.where(mushy, 0.0, dT)
        return T, dT

    def kirchhoff(self, H, side=None):
        """u(H) = integral of k dT from the solidus and du/dH (one-sided at a kink, see ``_zones``)."""
        T, dT = self.temperature(H, side)
        solid, liquid, mushy = self._zones(H, side)
        u = np.where(solid, self.ks * (T - self.Ts), self.ul + self.kl * (T - self.Tl))
        k = np.where(solid, self.ks, self.kl)
        if self.width > 0:
            theta = T - self.Ts
            slope = (self.kl - self.ks) / self.width
            u = np.where(mushy, self.ks * theta + 0.5 * slope * theta**2, u)
            k = np.where(mushy, self.ks + slope * theta, k)
        return u, k * dT

    def at_kink(self, H):
        return (H == 0.0) | (H == self.Hl)

    @property
    def max_slope(self):
        """An upper bound of du/dH: max k / min capacity over the zones."""
        return max(self.ks, self.kl) / min(self.cs, self.cl, self.mushy_capacity)

    def liquid_fraction_slope(self, H, side=None):
        """df/dH of ``liquid_fraction`` (one-sided at a kink, see ``_zones``): 1/L on an isothermal plateau,
        1/(capacity x width) in a mushy range, 0 in the solid and the liquid (galerkin.melting_convection)."""
        _solid, _liquid, mushy = self._zones(H, side)
        if self.width > 0:
            slope = 1.0 / (self.mushy_capacity * self.width)
        else:
            slope = 1.0 / self.L if self.L > 0 else 0.0
        return np.where(mushy, slope, 0.0)

    def liquid_fraction(self, H):
        solid, liquid, mushy = self._zones(H)
        if self.width > 0:
            T, _ = self.temperature(H)
            f = (T - self.Ts) / self.width
        else:
            f = H / self.L if self.L > 0 else np.zeros_like(H)
        return np.clip(np.where(solid, 0.0, np.where(liquid, 1.0, f)), 0.0, 1.0)


def assemble(mesh, rows_cols_values, n):
    rows, cols, values = rows_cols_values
    return coo_array((values, (rows, cols)), shape=(n, n)).tocsr()


def element_system(mesh, lumped):
    """K1 (stiffness of k = 1) and M (density 1, lumped or consistent) as CSR, and the lumped weights."""
    n, tri = mesh.num_nodes, mesh.triangles
    rows = np.repeat(tri, 3, axis=1).ravel()
    cols = np.tile(tri, (1, 3)).ravel()
    K1 = assemble(mesh, (rows, cols, kernels.p1_stiffness(mesh, 1.0).ravel()), n)
    weights = np.zeros(n)
    np.add.at(weights, tri.ravel(), np.repeat(mesh.areas() / 3.0, 3))
    if lumped:
        M = diags_array(weights).tocsr()
    else:
        M = assemble(mesh, (rows, cols, kernels.p1_mass(mesh, 1.0).ravel()), n)
    return K1, M, weights


def edge_form(K1, n):
    """K1 with each diagonal set to minus its row's off-diagonal sum, and its upper edges (i, j, K1_ij).

    The conduction residual is then sum over edges of K1_ij (u_j - u_i), added to row i and subtracted
    from row j: the same as K1 u in exact arithmetic. Each pair of fluxes cancels exactly; only the
    additions into a row round, so the node sum is of the order of eps x sum |f_ij|, which depends on
    differences of u rather than u. With u near k x 10 K, K1 u lost about 1e-11 of a step's
    heat to rounding; the edge form keeps it near 1e-13.
    """
    c = K1.tocoo()
    off = c.row != c.col
    rows, cols, values = c.row[off], c.col[off], c.data[off]
    offsum = np.bincount(rows, weights=values, minlength=n)
    zero_sum = (coo_array((values, (rows, cols)), shape=(n, n)) + diags_array(-offsum)).tocsr()
    upper = rows < cols
    return zero_sum, (rows[upper], cols[upper], values[upper])


def edge_conduction_size(edges, u, n):
    """sum over edges of |K1_ij| |u_j - u_i| per row: the size of the conduction term from differences of u."""
    i, j, w = edges
    flux = np.abs(w * (u[j] - u[i]))
    return np.bincount(i, weights=flux, minlength=n) + np.bincount(j, weights=flux, minlength=n)


def edge_conduction(edges, u, n):
    """sum over edges of K1_ij (u_j - u_i), into row i with + and row j with -."""
    i, j, w = edges
    flux = w * (u[j] - u[i])
    return np.bincount(i, weights=flux, minlength=n) - np.bincount(j, weights=flux, minlength=n)


def tag_edges(mesh, tag, name):
    if not isinstance(tag, str) or tag not in mesh.boundary_edges:
        raise ValueError(f"{name}: unknown boundary_edges tag {tag!r}; this mesh carries {sorted(mesh.boundary_edges)}")
    edges = np.asarray(mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
    if len(edges) == 0:
        raise ValueError(f"{name}: tag {tag!r} holds no edges")
    length = np.linalg.norm(mesh.nodes[edges[:, 1]] - mesh.nodes[edges[:, 0]], axis=1)
    return edges, length


def boundary_terms(mesh, inward_heat_flux, convection):
    """Outward flux load G, convection edge mass Hc and ambient load B (exact for constant data)."""
    n = mesh.num_nodes
    G, B = np.zeros(n), np.zeros(n)
    rows, cols, values = [], [], []
    for name, data in (("inward_heat_flux", inward_heat_flux), ("convection", convection)):
        if data is not None and not isinstance(data, Mapping):
            raise ValueError(f"{name} must map boundary_edges tags to constant values")
    for tag, q_in in (inward_heat_flux or {}).items():
        edges, length = tag_edges(mesh, tag, "inward_heat_flux")
        g = 0.0 - real(q_in, f"inward_heat_flux[{tag!r}]")
        np.add.at(G, edges.ravel(), np.repeat(g * length / 2.0, 2))
    for tag, pair in (convection or {}).items():
        edges, length = tag_edges(mesh, tag, "convection")
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            raise ValueError(f"convection[{tag!r}] must be (h, ambient temperature)")
        h = real(pair[0], f"convection[{tag!r}] h")
        if h < 0:
            raise ValueError(f"convection[{tag!r}] h must be >= 0, got {h!r}")
        ambient = real(pair[1], f"convection[{tag!r}] ambient temperature")
        np.add.at(B, edges.ravel(), np.repeat(h * ambient * length / 2.0, 2))
        local = (h * length / 6.0)[:, None, None] * np.array([[2.0, 1.0], [1.0, 2.0]])
        rows.append(np.repeat(edges, 2, axis=1).ravel())
        cols.append(np.tile(edges, (1, 2)).ravel())
        values.append(local.ravel())
    Hc = None
    if values:
        Hc = coo_array((np.concatenate(values), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
    return G, Hc, B


def dirichlet(prescribed_temperature, n):
    if not isinstance(prescribed_temperature, Mapping):
        raise ValueError("prescribed_temperature must map node indices to K values or callback(time)")
    out = {}
    for node, value in prescribed_temperature.items():
        if isinstance(node, bool) or not isinstance(node, (Integral, np.integer)) or not 0 <= int(node) < n:
            raise ValueError(f"prescribed_temperature: node index {node!r} is not an integer in [0, {n})")
        if not callable(value):
            value = real(value, f"prescribed_temperature[{node}]")
        out[int(node)] = value
    return dict(sorted(out.items()))


def sample(dirichlet, t):
    values = []
    for node, value in dirichlet.items():
        if callable(value):
            refuse_text(f"prescribed_temperature[{node}](time)", v := value(t))
            value = real(v, f"prescribed_temperature[{node}](time)")
        values.append(value)
    return np.array(values, dtype=float)
