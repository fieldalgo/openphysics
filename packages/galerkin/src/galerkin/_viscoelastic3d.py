# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quasistatic linear viscoelasticity on linear tetrahedra: Prony series, time–temperature shift, SI units.

Private. Small strain, isotropic, thermorheologically simple. The deviatoric and volumetric parts relax
separately:

    s = 2 ∫ G(ξ(t) − ξ(t')) d(dev e)/dt' dt',   p = ∫ K(ξ(t) − ξ(t')) d(tr e)/dt' dt',   σ = s + p I
    G(ξ) = G∞ + Σ Gᵢ exp(−ξ/τᵢ),   K(ξ) = K∞ + Σ Kⱼ exp(−ξ/κⱼ),   e = ε − α (T − T_sf) I

with reduced time ξ = ∫ dt / a_T(T). Each Prony term keeps a hereditary strain per element, updated
with the mechanical strain taken linear in reduced time over the step:

    h ← exp(−Δξ/τ) h + γ Δe,   γ = τ (1 − exp(−Δξ/τ)) / Δξ

which is exact for strain piecewise linear in reduced time and unconditionally stable (both factors lie
in (0, 1]). The reduced-time step is Δξ = Δt (b₁ − b₀) / ln(b₁/b₀) with b = 1/a_T at the two instants
(Δt b when they are equal): exact when ln a_T is linear in time. The instant time[0] is the
instantaneous (glassy) response, with each hereditary strain equal to the strain there. Each element
takes the mean of its four nodal temperatures, as in ``_creep3d``, whose constraints and loads this
solver takes. The law is linear in the displacement: each step is one sparse direct solve with the step
tangent, and the factorisation is reused while every element's Δξ is unchanged.
"""
import warnings
from dataclasses import dataclass

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from ._creep import array as _array
from ._creep import scalar as _scalar
from ._elasticity3d import applied_load, element_geometry
from ._history3d import Constraints, stiff_layer, strain_operator
from .mesh3d import Mesh3D

__all__ = []

GAS_CONSTANT = 8.314462618                              # J/(mol K)
_ONE = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
_VOL = np.outer(_ONE, _ONE)                             # tr e = _ONE . e; volumetric projector times 3
_DEV = np.eye(6) - _VOL / 3.0


class ViscoelasticLayerWarning(UserWarning):
    """A thin layer that bends has too few linear tetrahedra through its thickness and is far too stiff."""


@dataclass(frozen=True)
class WLFShift:
    """log10 a_T = −c1 (T − T_r) / (c2 + T − T_r); refused where c2 + T − T_r ≤ 0."""

    c1: float
    c2: float
    reference_temperature: float

    def __post_init__(self):
        object.__setattr__(self, "c1", _scalar(self.c1, "c1", positive=True))
        object.__setattr__(self, "c2", _scalar(self.c2, "c2", positive=True))
        object.__setattr__(self, "reference_temperature",
                           _scalar(self.reference_temperature, "reference_temperature", positive=True))

    def log_factor(self, temperature):
        """ln a_T at temperature (K), any shape."""
        d = np.asarray(temperature, dtype=float) - self.reference_temperature
        if np.any(self.c2 + d <= 0.0):
            raise ValueError("WLF shift: c2 + T - T_r must stay > 0 over the temperature history")
        return -np.log(10.0) * self.c1 * d / (self.c2 + d)


@dataclass(frozen=True)
class ArrheniusShift:
    """ln a_T = (Q/R)(1/T − 1/T_r)."""

    activation_energy: float
    reference_temperature: float

    def __post_init__(self):
        object.__setattr__(self, "activation_energy", _scalar(self.activation_energy, "activation_energy"))
        if self.activation_energy < 0.0:
            raise ValueError("activation_energy must be >= 0")
        object.__setattr__(self, "reference_temperature",
                           _scalar(self.reference_temperature, "reference_temperature", positive=True))

    def log_factor(self, temperature):
        """ln a_T at temperature (K), any shape."""
        t = np.asarray(temperature, dtype=float)
        return self.activation_energy / GAS_CONSTANT * (1.0 / t - 1.0 / self.reference_temperature)


def _terms(value, name):
    out = []
    for term in value:
        if not isinstance(term, (tuple, list)) or len(term) != 2:
            raise ValueError(f"{name} must be a sequence of (modulus, relaxation time) pairs")
        out.append((_scalar(term[0], f"{name} modulus", positive=True),
                    _scalar(term[1], f"{name} relaxation time", positive=True)))
    return tuple(out)


@dataclass(frozen=True)
class ViscoelasticMaterial:
    """Isotropic linear viscoelastic solid.

    shear_modulus G∞ (Pa, > 0) and bulk_modulus K∞ (Pa, > 0) are the long-term moduli; shear_terms and
    bulk_terms are (modulus Pa > 0, relaxation time s > 0) Prony pairs, empty for an elastic part;
    linear_expansion_coefficient α (1/K) and stress_free_temperature (K, > 0) define the thermal strain;
    shift is a WLFShift, an ArrheniusShift or None (a_T = 1)."""

    shear_modulus: float
    bulk_modulus: float
    shear_terms: tuple = ()
    bulk_terms: tuple = ()
    linear_expansion_coefficient: float = 0.0
    stress_free_temperature: float = 293.15
    shift: WLFShift | ArrheniusShift | None = None

    def __post_init__(self):
        object.__setattr__(self, "shear_modulus", _scalar(self.shear_modulus, "shear_modulus", positive=True))
        object.__setattr__(self, "bulk_modulus", _scalar(self.bulk_modulus, "bulk_modulus", positive=True))
        object.__setattr__(self, "shear_terms", _terms(self.shear_terms, "shear_terms"))
        object.__setattr__(self, "bulk_terms", _terms(self.bulk_terms, "bulk_terms"))
        object.__setattr__(self, "linear_expansion_coefficient",
                           _scalar(self.linear_expansion_coefficient, "linear_expansion_coefficient"))
        object.__setattr__(self, "stress_free_temperature",
                           _scalar(self.stress_free_temperature, "stress_free_temperature", positive=True))
        if self.shift is not None and not isinstance(self.shift, (WLFShift, ArrheniusShift)):
            raise TypeError("shift must be a WLFShift, an ArrheniusShift or None")

    @property
    def instantaneous_shear_modulus(self):
        return self.shear_modulus + sum(g for g, _ in self.shear_terms)

    @property
    def instantaneous_bulk_modulus(self):
        return self.bulk_modulus + sum(k for k, _ in self.bulk_terms)

    def log_shift(self, temperature):
        """ln a_T (0 without a shift)."""
        if self.shift is None:
            return np.zeros(np.shape(temperature))
        return self.shift.log_factor(temperature)


@dataclass(frozen=True)
class ViscoelasticHistory:
    """Per time instant k: displacement (K, N, 3) m; element strain and stress (K, T, 6) Mandel; reduced
    time (K, T) s per element; reaction force (K, N, 3) N on the constrained components (prescribed and
    tied); residual histories, one (before, after) pair of free-residual norms per step."""

    time: np.ndarray
    displacement: np.ndarray
    strain: np.ndarray
    stress: np.ndarray
    reduced_time: np.ndarray
    reaction_force: np.ndarray
    residual_history: tuple


def reduced_time_step(time_step, log_shift_before, log_shift_after):
    """Δξ = Δt (b₁ − b₀) / ln(b₁/b₀), b = 1/a_T = exp(−ln a_T); Δt b when the two are equal."""
    lb0, lb1 = -np.asarray(log_shift_before, dtype=float), -np.asarray(log_shift_after, dtype=float)
    d = lb1 - lb0
    small = np.abs(d) < 1e-8
    ratio = np.where(small, 1.0 + d / 2.0 + d * d / 6.0, np.expm1(d) / np.where(small, 1.0, d))
    return time_step * np.exp(lb0) * ratio


class _Group:
    """The elements of one material and their hereditary strains."""

    def __init__(self, material, elements):
        self.material = material
        self.elements = elements
        n = elements.size
        self.g_mod = np.array([g for g, _ in material.shear_terms])
        self.g_tau = np.array([t for _, t in material.shear_terms])
        self.k_mod = np.array([k for k, _ in material.bulk_terms])
        self.k_tau = np.array([t for _, t in material.bulk_terms])
        self.h_dev = np.zeros((n, self.g_mod.size, 6))
        self.h_vol = np.zeros((n, self.k_mod.size))
        self.e_dev = np.zeros((n, 6))
        self.e_vol = np.zeros(n)

    @staticmethod
    def _factors(dxi, tau):
        """(n, terms) decay exp(−Δξ/τ) and γ = τ(1 − exp(−Δξ/τ))/Δξ; dxi None is the glassy instant."""
        if dxi is None:
            return np.ones((1, tau.size)), np.ones((1, tau.size))
        x = dxi[:, None] / tau[None, :]
        return np.exp(-x), -np.expm1(-x) / x

    def step(self, dxi):
        """Effective moduli (n,) and history stress (n, 6) of the step: σ = 2G_eff dev e + K_eff tr e I + σ_h."""
        m = self.material
        dg, gg = self._factors(dxi, self.g_tau)
        dk, gk = self._factors(dxi, self.k_tau)
        n = self.elements.size
        g_eff = m.shear_modulus + np.broadcast_to(gg * self.g_mod, (n, self.g_mod.size)).sum(axis=1)
        k_eff = m.bulk_modulus + np.broadcast_to(gk * self.k_mod, (n, self.k_mod.size)).sum(axis=1)
        hist_dev = np.einsum("ni,nic->nc", np.broadcast_to(dg * self.g_mod, (n, self.g_mod.size)), self.h_dev) \
            - np.broadcast_to(gg * self.g_mod, (n, self.g_mod.size)).sum(axis=1)[:, None] * self.e_dev
        hist_vol = (np.broadcast_to(dk * self.k_mod, (n, self.k_mod.size)) * self.h_vol).sum(axis=1) \
            - np.broadcast_to(gk * self.k_mod, (n, self.k_mod.size)).sum(axis=1) * self.e_vol
        sigma_h = 2.0 * hist_dev + hist_vol[:, None] * _ONE
        return g_eff, k_eff, sigma_h, (dg, gg, dk, gk)

    def commit(self, mech, factors):
        """Advance the hereditary strains to the step's mechanical strain mech (n, 6)."""
        dg, gg, dk, gk = factors
        new_dev = mech @ _DEV
        new_vol = mech @ _ONE
        self.h_dev = dg[:, :, None] * self.h_dev + gg[:, :, None] * (new_dev - self.e_dev)[:, None, :]
        self.h_vol = dk * self.h_vol + gk * (new_vol - self.e_vol)[:, None]
        self.e_dev, self.e_vol = new_dev, new_vol


def _materials(material, element_material, num_tets):
    if isinstance(material, ViscoelasticMaterial):
        if element_material is not None:
            raise ValueError("element_material goes with a sequence of materials")
        return (material,), np.zeros(num_tets, dtype=int)
    materials = tuple(material)
    if not materials or not all(isinstance(m, ViscoelasticMaterial) for m in materials):
        raise TypeError("material must be a ViscoelasticMaterial or a sequence of them")
    if element_material is None:
        raise ValueError("a sequence of materials needs element_material, one index per element")
    index = np.asarray(element_material)
    if index.shape != (num_tets,) or not np.issubdtype(index.dtype, np.integer) \
            or index.min() < 0 or index.max() >= len(materials):
        raise ValueError("element_material must hold one valid material index per element")
    return materials, index.astype(int)


def solve_viscoelastic_history_3d(mesh, *, time, temperature, material, prescribed_displacement,
                                  element_material=None, tied=None, body_force_density=None, traction=None,
                                  load_factor=None):
    """Quasistatic linear viscoelastic history on a ``Mesh3D`` of linear tetrahedra from a relaxed, unstrained state.

    time (K,) s strictly increasing; temperature (K, N) nodal K; material a ViscoelasticMaterial, or a
    sequence of them with element_material (T,) indices; prescribed_displacement {(node, component):
    scalar or (K,) m}; tied [(nodes, component)]; body_force_density (3,) N/m^3 and traction {tag: (3,) Pa}
    scaled by load_factor (K,) (1 when omitted). The state at time[0] is the instantaneous (glassy) elastic
    response to the loads and temperatures there. Each step is one linear solve; the free-residual norms
    before and after it are reported, not iterated on. Issues one ViscoelasticLayerWarning when a body or
    the stiffest layer of a stack bends on cells too large for linear tetrahedra.
    """
    if not isinstance(mesh, Mesh3D):
        raise TypeError("3D viscoelasticity takes a galerkin.Mesh3D")
    if getattr(mesh, "order", 1) != 1:
        raise ValueError("3D viscoelasticity takes linear tetrahedra")
    t = _array(time, "time", None)
    if t.ndim != 1 or len(t) < 2 or not np.all(np.diff(t) > 0.0):
        raise ValueError("time must be a strictly increasing 1D array of at least two instants")
    count = len(t)
    temp = _array(temperature, "temperature", (count, mesh.num_nodes))
    if not np.all(temp > 0.0):
        raise ValueError("temperature must be > 0 K")
    materials, index = _materials(material, element_material, mesh.num_tets)
    constraints = Constraints(mesh, prescribed_displacement, tied, count)
    factor = np.ones(count) if load_factor is None else _array(load_factor, "load_factor", (count,))

    gradients, volumes = element_geometry(mesh)
    b = strain_operator(gradients)
    dofs = (3 * mesh.tets[:, :, None] + np.arange(3)).reshape(-1, 12)
    n_dof, n_t = 3 * mesh.num_nodes, mesh.num_tets
    rows, cols = np.repeat(dofs, 12, axis=1).ravel(), np.tile(dofs, (1, 12)).ravel()
    p = constraints.p
    unit_load = applied_load(mesh, volumes, body_force_density, traction).ravel()
    cell_temp = temp[:, mesh.tets].mean(axis=2)                                    # (K, T)
    groups = [_Group(m, np.flatnonzero(index == i)) for i, m in enumerate(materials)]
    groups = [g for g in groups if g.elements.size]
    log_shift = np.zeros((count, n_t))
    alpha, t_sf = np.zeros(n_t), np.zeros(n_t)
    for g in groups:
        log_shift[:, g.elements] = g.material.log_shift(cell_temp[:, g.elements])
        alpha[g.elements] = g.material.linear_expansion_coefficient
        t_sf[g.elements] = g.material.stress_free_temperature

    def internal_force(stress):
        force = np.zeros(n_dof)
        np.add.at(force, dofs, np.einsum("tji,tj->ti", b, stress) * volumes[:, None])
        return force

    disp = np.zeros((count, n_dof))
    strain = np.zeros((count, n_t, 6))
    stress = np.zeros((count, n_t, 6))
    xi = np.zeros((count, n_t))
    reaction = np.zeros((count, n_dof))
    histories = []
    u = np.zeros(n_dof)
    solver, solver_key = None, None
    for k in range(count):
        dxi = None if k == 0 else reduced_time_step(t[k] - t[k - 1], log_shift[k - 1], log_shift[k])
        if k:
            xi[k] = xi[k - 1] + dxi
        g_eff, k_eff = np.zeros(n_t), np.zeros(n_t)
        sigma_h = np.zeros((n_t, 6))
        factors = []
        for g in groups:
            ge, ke, sh, f = g.step(None if dxi is None else dxi[g.elements])
            g_eff[g.elements], k_eff[g.elements], sigma_h[g.elements] = ge, ke, sh
            factors.append(f)
        tangent = 2.0 * g_eff[:, None, None] * _DEV + k_eff[:, None, None] * _VOL     # (T, 6, 6)
        thermal = (alpha * (cell_temp[k] - t_sf))[:, None] * _ONE
        external = factor[k] * unit_load
        u[constraints.fixed] = constraints.fixed_values[k]

        def stress_of(u_):
            eps_ = np.einsum("tij,tj->ti", b, u_[dofs])
            return eps_, np.einsum("tij,tj->ti", tangent, eps_ - thermal) + sigma_h

        eps, sig = stress_of(u)
        internal = internal_force(sig)
        residual = p.T @ (internal - external)
        before = float(np.linalg.norm(residual))
        if constraints.unknowns:
            key = None if dxi is None else dxi.tobytes()
            if solver is None or key is None or key != solver_key:
                k_el = np.einsum("tki,tkl,tlj->tij", b, tangent, b) * volumes[:, None, None]
                kt = sparse.csr_matrix((k_el.ravel(), (rows, cols)), shape=(n_dof, n_dof))
                solver, solver_key = splu((p.T @ kt @ p).tocsc()), key
            u = u - p @ solver.solve(residual)
            eps, sig = stress_of(u)
            internal = internal_force(sig)
            residual = p.T @ (internal - external)
        histories.append((before, float(np.linalg.norm(residual))))
        mech = eps - thermal
        for g, f in zip(groups, factors):
            g.commit(mech[g.elements], f)
        disp[k], strain[k], stress[k] = u, eps, sig
        r = internal - external
        reaction[k, constraints.constrained] = r[constraints.constrained]
    disp = disp.reshape(count, -1, 3)
    young = np.array([9*m.instantaneous_bulk_modulus*m.instantaneous_shear_modulus
                      / (3*m.instantaneous_bulk_modulus + m.instantaneous_shear_modulus) for m in materials])
    found = stiff_layer(mesh, disp, strain, young[index] if len(materials) > 1 else None)
    if found:
        warnings.warn(found, ViscoelasticLayerWarning, stacklevel=2)
    return ViscoelasticHistory(t.copy(), disp, strain, stress, xi,
                               reaction.reshape(count, -1, 3), tuple(histories))
