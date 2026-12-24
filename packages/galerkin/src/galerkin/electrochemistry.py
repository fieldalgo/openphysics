# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Electrochemical current distributions in dilute electrolytes on 2D P1 meshes, in SI.

Explicit submodule only (``from galerkin import electrochemistry``). See
docs/packages/galerkin/electrochemistry.md.

- Primary and secondary distributions: ``solve_secondary_current_distribution``. The electrolyte is an Ohmic
  conductor of constant conductivity; electrodes carry Butler-Volmer or linearised kinetics, or a prescribed
  electrolyte potential (infinitely fast kinetics, the primary distribution).
- Tertiary distributions: ``solve_tertiary_current_distribution``. Dilute species transport by Nernst-Planck with
  electroneutrality (the last species is eliminated by sum z_i c_i = 0), or, with
  ``transport="supporting-electrolyte"``, diffusion of every species with an Ohmic potential. Steady, or backward
  Euler over given times.

- Porous electrodes (``porous_regions``): a mesh region with a PorousElectrode carries a solid phase of potential
  phi_1 on its nodes and a volumetric reaction a i_n with eta = phi_1 - phi - U; a PorousMedium region only scales
  transport (porosity in the storage term, the effective-transport factor on every diffusivity).

Every unknown is P1. One Newton solve with the exact Jacobian and a backtracking line search on the residual norm
(the step halves, at most 30 times; a trial outside the finite kinetics is halved without being assembled) runs per
state; there is no continuation in the applied potential.

- The steady start is the zero-overpotential start: each porous solid at its collector's potential (or U plus the
  electrolyte's start), and, where no electrolyte potential is given, the electrolyte at the mean over the held
  electrodes of collector potential minus U (``_solid_start``).
- A transient run starts from the initial state with each porous solid at 0 V. If its first step stops, that step is
  solved once more from the zero-overpotential start (``first_step_restarted``). The potentials are algebraic, so
  where the step has a single solution the start does not choose it; a restarted first step that reaches a clearly
  negative concentration is refused, and an ordinary step that does warns (take smaller steps).
  A judged step is also taken as two half steps: the first step always, a later step where it is more than twice
  the last judged step, a species fell by more than half of its start of step, or the last judged step was doubtful
  (an estimate above half of STEP_ERROR_THRESHOLD, a disagreement or a warning). An electrode's current is compared
  (above a floor of its own scale; a porous electrode whose current is set, by its mean solid potential). A
  disagreement (opposite signs or a factor of two) refuses a restarted first step and warns otherwise: the step does
  not resolve the current (``halved_steps``; the run keeps its own states). Otherwise the step-doubling estimate
  2 |I - I_half| / |I_half| of each compared current (``step_error_estimates``) warns above STEP_ERROR_THRESHOLD.
- The scale of the two current rows is at least the rounding floor of their terms at the absolute level, so that a
  potential far from 0 V converges; the floor's excess over the rows' own scale is reported per row and per porous
  electrode, warned above 1e6, and refused above 1e10 (``ROUNDING_REFUSAL``) at an accepted state of a document
  that drives a current (``_drives``).
Boundary currents and species fluxes are read from the residual (a consistent flux), not from element gradients.
Planar meshes only: currents are per metre of depth (A/m), fluxes in mol/(m s).

Sign conventions: an electrode's current density i_n is anodic, positive when the current leaves the electrode into
the electrolyte; boundary currents and species fluxes are positive when they enter the electrolyte.
"""
from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from collections.abc import Mapping
from types import MappingProxyType
import math

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import splu

from .mesh import Mesh
from ._shared_edges import edge_keys, refuse_dropped, refuse_shared_edges
from ._public import ResultSurface, refuse_text

__all__ = ["FARADAY_CONSTANT", "MOLAR_GAS_CONSTANT", "Species", "ElectrodeReaction", "ElectrolyteBulk",
           "PorousElectrode", "PorousMedium",
           "CurrentDistributionResult", "TransientCurrentDistributionResult", "ElectrochemistryConvergenceError",
           "NegativeConcentrationStepWarning", "StepHalvesWarning", "StepErrorEstimateWarning",
           "solve_secondary_current_distribution", "solve_tertiary_current_distribution"]

#: exact under the 2019 SI (e, k and N_A are defined): F = N_A e, R = N_A k
FARADAY_CONSTANT = 96485.33212
MOLAR_GAS_CONSTANT = 8.314462618

#: a solve is accepted at a relative residual of NEWTON_TOLERANCE; it iterates on to NEWTON_TARGET while the
#: residual still falls, so that the boundary currents balance to well below the acceptance level
NEWTON_TOLERANCE = 1e-10
NEWTON_TARGET = 1e-13
NEWTON_MAX_ITERATIONS = 50
LINE_SEARCH_HALVINGS = 30
#: the balances of a part are dependent, and set nothing, at an equilibrated singular value this small
DEPENDENT = 1e-13

_G = np.array([0.5 - math.sqrt(0.15), 0.5, 0.5 + math.sqrt(0.15)])  # 3-point Gauss on [0, 1]
_GW = np.array([5.0, 8.0, 5.0]) / 18.0
# edge-midpoint rule on a triangle (degree 2): basis values at the three midpoints, weight area/3 each
_MID = np.array([[0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]])


class NegativeConcentrationStepWarning(UserWarning):
    """An accepted time step reached a clearly negative concentration: the step may have several solutions."""


class StepHalvesWarning(UserWarning):
    """A time step and the same interval in two half steps disagree: the step does not resolve the current."""


class StepErrorEstimateWarning(UserWarning):
    """A judged time step's step-doubling estimate of a current's error is above STEP_ERROR_THRESHOLD."""


class ElectrochemistryConvergenceError(RuntimeError):
    """Newton did not reach the relative residual NEWTON_TOLERANCE within NEWTON_MAX_ITERATIONS iterations, or the
    line search found no decrease. ``history`` holds the relative residual of each iteration."""

    def __init__(self, message, history):
        super().__init__(message)
        self.history = tuple(history)


@dataclass(frozen=True, kw_only=True)
class Species:
    """A dissolved species: name, charge number z (an int) and diffusion coefficient D in m^2/s."""
    name: str
    charge_number: int
    diffusion_coefficient: float

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name:
            raise TypeError("Species.name must be a non-empty str")
        refuse_text("charge_number", self.charge_number)
        refuse_text("diffusion_coefficient", self.diffusion_coefficient)
        if isinstance(self.charge_number, bool) or not isinstance(self.charge_number, (int, np.integer)):
            raise TypeError(f"charge_number of {self.name} must be an int")
        _positive(self.diffusion_coefficient, f"diffusion_coefficient of {self.name}")


@dataclass(frozen=True, kw_only=True)
class ElectrodeReaction:
    """One electrode reaction, on an exterior edge tag or in a porous electrode.

    i_n = i_0 [prod_j (c_j/c_j,ref)^p_j exp(alpha_a f eta) - prod_j (c_j/c_j,ref)^q_j exp(-alpha_c f eta)],
    eta = electrode_potential - phi - equilibrium_potential (in a porous electrode the solid potential phi_1 takes
    the place of electrode_potential), f = F/(R T); with ``kinetics="linear"``,
    i_n = i_0 (alpha_a + alpha_c) f eta. i_n is anodic (positive leaving the electrode into the electrolyte).

    electrode_potential: the applied electrode potential V_e in V; required on an edge tag, None in a porous
    electrode. exchange_current_density: i_0 in A/m^2 at the
    reference concentrations. equilibrium_potential: U in V (None: 0 V). electrons: n. stoichiometry: species name
    -> nu_j, the moles of j produced per n electrons of anodic reaction (negative when consumed); the flux of j into
    the electrolyte is nu_j i_n/(n F), and sum z_j nu_j must equal n. anodic_orders / cathodic_orders: species name
    -> p_j / q_j. reference_concentration: species name -> c_j,ref in mol/m^3, required for every species with an
    order (None: none).

    With order 1 on the reacting species, the zero-current potential is f eta = ln(c/c_ref)/(alpha_a + alpha_c); it
    agrees with the Nernst equation for an n-electron step only if alpha_a + alpha_c = n.
    """
    exchange_current_density: float
    electrode_potential: float | None = None
    anodic_transfer_coefficient: float = 0.5
    cathodic_transfer_coefficient: float = 0.5
    equilibrium_potential: float | None = None
    electrons: int = 1
    stoichiometry: Mapping = field(default_factory=dict)
    anodic_orders: Mapping = field(default_factory=dict)
    cathodic_orders: Mapping = field(default_factory=dict)
    reference_concentration: Mapping | None = None
    kinetics: str = "butler-volmer"

    def __post_init__(self):
        for nm in ("electrode_potential", "exchange_current_density", "anodic_transfer_coefficient",
                   "cathodic_transfer_coefficient", "equilibrium_potential", "reference_concentration"):
            refuse_text(nm, getattr(self, nm))
        if self.electrode_potential is not None:
            _real(self.electrode_potential, "electrode_potential")
        if self.equilibrium_potential is not None:
            _real(self.equilibrium_potential, "equilibrium_potential")
        _positive(self.exchange_current_density, "exchange_current_density")
        _positive(self.anodic_transfer_coefficient, "anodic_transfer_coefficient")
        _positive(self.cathodic_transfer_coefficient, "cathodic_transfer_coefficient")
        if self.reference_concentration is None:
            object.__setattr__(self, "reference_concentration", {})
        for nm in ("stoichiometry", "anodic_orders", "cathodic_orders", "reference_concentration"):
            if not isinstance(getattr(self, nm), Mapping):
                raise TypeError(f"{nm} must be a mapping of species names")
            object.__setattr__(self, nm, MappingProxyType(dict(getattr(self, nm))))
        for v in self.reference_concentration.values():
            refuse_text("reference_concentration", v)
            _positive(v, "reference_concentration")



@dataclass(frozen=True, kw_only=True)
class ElectrolyteBulk:
    """A bulk boundary: prescribed concentrations (species name -> mol/m^3) and, if given, the electrolyte
    potential in V. Each value is a number or a callback(points (k, 2) in m) -> (k,) evaluated at the tag's
    nodes."""
    concentration: Mapping
    electric_potential: object = None

    def __post_init__(self):
        refuse_text("concentration", self.concentration)
        refuse_text("electric_potential", self.electric_potential)
        if not isinstance(self.concentration, Mapping):
            raise TypeError("ElectrolyteBulk.concentration must be a mapping of species names")
        for v in self.concentration.values():
            refuse_text("concentration", v)
        object.__setattr__(self, "concentration", MappingProxyType(dict(self.concentration)))


def _fraction(value, name):
    v = _real(value, name)
    if not 0.0 < v <= 1.0:
        raise ValueError(f"{name} must lie in (0, 1], got {value!r}")
    return v


@dataclass(frozen=True, kw_only=True)
class PorousMedium:
    """An inert porous region (a separator matrix): the porosity eps multiplies the storage term and the
    effective-transport factor eps/tau (a number in (0, 1], so that no Bruggeman exponent is built in) multiplies
    every species' diffusivity there. Transport only: give a porous region's effective electrolyte conductivity
    in ``electrical_conductivity``."""
    porosity: float = 1.0
    effective_transport_factor: float = 1.0

    def __post_init__(self):
        for nm in ("porosity", "effective_transport_factor"):
            refuse_text(nm, getattr(self, nm))
            _fraction(getattr(self, nm), nm)


@dataclass(frozen=True, kw_only=True)
class PorousElectrode:
    """A porous electrode region: an electronically conducting solid phase interpenetrating the electrolyte.

    specific_interfacial_area: a in 1/m (interface area per volume). electrical_conductivity: the solid's effective
    conductivity sigma in S/m. reaction: an ElectrodeReaction with electrode_potential None; the overpotential is
    eta = phi_1 - phi - U with phi_1 the solid potential, and a i_n is the current per volume passing from the solid
    into the electrolyte. porosity, effective_transport_factor: as in PorousMedium.
    """
    specific_interfacial_area: float
    electrical_conductivity: float
    reaction: ElectrodeReaction
    porosity: float = 1.0
    effective_transport_factor: float = 1.0

    def __post_init__(self):
        for nm in ("specific_interfacial_area", "electrical_conductivity", "porosity", "effective_transport_factor"):
            refuse_text(nm, getattr(self, nm))
        _positive(self.specific_interfacial_area, "specific_interfacial_area")
        _positive(self.electrical_conductivity, "electrical_conductivity")
        _fraction(self.porosity, "porosity")
        _fraction(self.effective_transport_factor, "effective_transport_factor")
        if not isinstance(self.reaction, ElectrodeReaction):
            raise TypeError("PorousElectrode.reaction must be an ElectrodeReaction")
        if self.reaction.electrode_potential is not None:
            raise ValueError("a porous electrode's reaction takes no electrode_potential: the solid potential "
                             "takes its place")


def _ro(a, dtype=float):
    a = np.array(a, dtype=dtype)
    a.setflags(write=False)
    return a


@dataclass(frozen=True, eq=False)
class CurrentDistributionResult(ResultSurface):
    """A steady (or one time level's) solution, per metre of depth.

    electric_potential: (N,) electrolyte potential in V. electrode_potential: (N,) solid potential phi_1 of the
    porous electrodes in V, NaN at nodes outside them (None without porous electrodes). concentration: species name
    -> (N,) mol/m^3 (the eliminated species included). inward_current_per_depth: edge tag -> the current entering
    the domain through it, A/m: into the electrolyte, plus into a porous electrode's solid on a tag where the solid
    potential is prescribed (a current collector); on an inward_current_density tag, the prescribed total.
    inward_species_rate_per_depth: edge tag -> {species name -> mol/(m s) entering the electrolyte}. At a node
    shared by constrained tags, each row's residual goes only to the tags that prescribe that row: the current to the
    potential tags (a bulk or concentration tag without a potential reports 0), each species' rate to the tags that
    prescribe it (0 for the others; with Nernst-Planck the eliminated species also to the potential tags).
    inward_current_density: edge tag -> (node ids, A/m^2 entering the domain): i_n at the nodes of a kinetic
    electrode, the residual over the lumped edge measure on a prescribed-potential tag. faradaic_current_per_depth:
    porous electrode region -> the integral of a i_n, A/m, the current passing from the solid into the electrolyte
    (anodic positive). maximum_cell_peclet_number: max over triangles of |u_K| h_K/(2 D_min) with a given advection
    velocity (h_K the longest edge, |u_K| the largest nodal speed, D_min the smallest effective diffusivity), else
    None. volumetric_flow_rate_per_depth: the discrete int div(u) dA of the P1 velocity, m^2/s (the net outflow; 0
    for a divergence-free field), else None. iteration_count, relative_residual: the Newton solve's. Arrays are
    read-only.
    """
    electric_potential: np.ndarray
    electrode_potential: np.ndarray | None
    concentration: Mapping
    inward_current_per_depth: Mapping
    inward_species_rate_per_depth: Mapping
    inward_current_density: Mapping
    faradaic_current_per_depth: Mapping
    maximum_cell_peclet_number: float | None
    volumetric_flow_rate_per_depth: float | None
    iteration_count: int
    relative_residual: float
    #: row -> the rounding floor of the current rows over their own scale at the solution ("electric_potential", the
    #: electrolyte's rows; "electrode_potential", the porous solids'): above 1 the floor set the row's scale
    rounding_floor_excess: Mapping = MappingProxyType({})
    #: the engine's warnings (a floor above _rounding_floor.WARN_EXCESS: "rounding limits the resolution: ...")
    warnings: tuple = ()

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "currents and species rates"
    UNITS = MappingProxyType({"electric_potential": "V", "electrode_potential": "V", "concentration": "mol/m^3",
                              "inward_current_per_depth": "A/m", "inward_species_rate_per_depth": "mol/(m s)",
                              "inward_current_density": "A/m^2", "faradaic_current_per_depth": "A/m",
                              "maximum_cell_peclet_number": "1", "volumetric_flow_rate_per_depth": "m^2/s",
                              "iteration_count": "1", "relative_residual": "1", "rounding_floor_excess": "1"})


@dataclass(frozen=True, eq=False)
class TransientCurrentDistributionResult(ResultSurface):
    """Backward-Euler history, per metre of depth: time (K,) s and one CurrentDistributionResult per time (index 0
    is the initial state, with no currents). first_step_restarted: the first step stopped from the start at the
    initial state (each porous solid at 0 V) and was solved from the zero-overpotential start (the steady start: each
    porous solid at its collector's potential, or else U plus the electrolyte's start). The potentials are algebraic,
    so where the step has a single solution the start does not choose it; a restart that reaches clearly negative
    concentrations (below -NEGATIVE_STEP times the largest initial concentration) is refused, and an ordinary step
    that does warns (a UserWarning: take smaller steps)."""
    time: np.ndarray
    states: tuple
    first_step_restarted: bool = False
    #: why the first attempt of a restarted first step stopped (the engine's words), else ""
    first_attempt: str = ""
    #: whether the first step was also taken as two half steps to judge it (always, for a run of at least one step):
    #: the halves only judge, the states are the full steps'
    first_step_halved: bool = False
    #: the indices of the steps taken again as two half steps (the first step; a later step k that is longer
    #: than HALVING_GROWTH times the last judged step, or where a species fell by more than HALVING_FALL of its start
    #: of step): the halves only judge
    halved_steps: tuple = ()
    #: step index -> {electrode: the step-doubling estimate of the relative error of its current over that judged
    #: step, 2 |I_full - I_half| / |I_half| (backward Euler, order 1)}; electrodes inside the dead band or the floor,
    #: and porous electrodes whose current is set, are not estimated
    step_error_estimates: Mapping = MappingProxyType({})

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "currents and species rates"
    UNITS = MappingProxyType({"time": "s"})


class _Geometry:
    def __init__(self, mesh: Mesh):
        if not isinstance(mesh, Mesh):
            raise TypeError("mesh must be a galerkin.Mesh (planar P1 triangles)")
        x = mesh.nodes
        t = mesh.triangles
        if x.ndim != 2 or x.shape[1] != 2 or t.ndim != 2 or t.shape[1] != 3:
            raise ValueError("a 2D triangle mesh is required")
        self.nodes, self.tris = x, t
        p0, p1, p2 = x[t[:, 0]], x[t[:, 1]], x[t[:, 2]]
        det = (p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) - (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1])
        if np.any(det == 0.0):
            raise ValueError("degenerate triangle")
        self.area = 0.5 * np.abs(det)
        # gradients of the barycentric basis: grad lambda_k = rot90(p_{k+2} - p_{k+1}) / det
        g = np.empty((len(t), 3, 2))
        for k, (a, b) in enumerate(((p1, p2), (p2, p0), (p0, p1))):
            g[:, k, 0] = (a[:, 1] - b[:, 1]) / det
            g[:, k, 1] = (b[:, 0] - a[:, 0]) / det
        self.grad = g
        self.kk = np.einsum("tad,tbd->tab", g, g) * self.area[:, None, None]  # stiffness, unit coefficient
        # the same with rows summing to exactly zero, applied to differences: K phi without the rounding of a
        # potential offset (identical in exact arithmetic)
        k0 = self.kk.copy()
        k0[:, [0, 1, 2], [0, 1, 2]] = 0.0
        k0[:, [0, 1, 2], [0, 1, 2]] = -k0.sum(2)
        self.kk0 = k0
        self.mass = self.area[:, None, None] / 12.0 * (np.ones((3, 3)) + np.eye(3))
        self.rows = np.repeat(t, 3, axis=1)
        self.cols = np.tile(t, (1, 3))
        self.mesh = mesh
        self._edges = {}

    def edges(self, tag):
        """(E,2) node pairs, lengths, outward unit normals of an exterior edge tag."""
        if tag in self._edges:
            return self._edges[tag]
        if tag not in self.mesh.boundary_edges:
            raise ValueError(f"unknown edge tag {tag!r}; the mesh has {sorted(self.mesh.boundary_edges)}")
        e = np.asarray(self.mesh.boundary_edges[tag], dtype=int).reshape(-1, 2)
        if not hasattr(self, "_third"):
            third = {}
            for k, tri in enumerate(self.tris):
                for i in range(3):
                    a, b, c = tri[i], tri[(i + 1) % 3], tri[(i + 2) % 3]
                    third[(min(a, b), max(a, b))] = c
            self._third = third
        x = self.nodes
        a, b = x[e[:, 0]], x[e[:, 1]]
        d = b - a
        length = np.hypot(d[:, 0], d[:, 1])
        n = np.stack([d[:, 1], -d[:, 0]], axis=1) / length[:, None]
        c = np.array([self._third[(min(i, j), max(i, j))] for i, j in e])
        flip = np.einsum("ed,ed->e", n, x[c] - a) > 0.0
        n[flip] *= -1.0
        self._edges[tag] = (e, length, n)
        return self._edges[tag]


def _stiff(k0, v):
    """K v for element matrices with exactly zero row sums, evaluated on differences from the first vertex."""
    return np.einsum("tab,tb->ta", k0, v - v[:, :1])


def _stiff_size(k0, v):
    """The term sizes of _stiff before cancellation."""
    return np.einsum("tab,tb->ta", np.abs(k0), np.abs(v - v[:, :1]))


def _volume_load(geo, g):
    """Nodal load of a callback(points) -> per-volume density, by the edge-midpoint rule (degree 2)."""
    x = geo.nodes[geo.tris]
    q = np.einsum("qk,tkd->tqd", _MID, x)
    vals = np.asarray(g(q.reshape(-1, 2)), dtype=float).reshape(-1, 3)
    load = np.einsum("tq,qa->ta", vals, _MID) * geo.area[:, None] / 3
    v = np.zeros(len(geo.nodes))
    np.add.at(v, geo.tris, load)
    return v


def _edge_load(geo, tag, g):
    """Nodal load of a number or callback(points, outward_normals) -> per-area density on an edge tag (3-point
    Gauss)."""
    e, length, n = geo.edges(tag)
    xa, xb = geo.nodes[e[:, 0]], geo.nodes[e[:, 1]]
    pts = xa[:, None, :] + _G[None, :, None] * (xb - xa)[:, None, :]
    if callable(g):
        vals = np.asarray(g(pts.reshape(-1, 2), np.repeat(n, 3, axis=0)), dtype=float).reshape(-1, 3)
    else:
        vals = np.full((len(e), 3), float(g))
    v = np.zeros(len(geo.nodes))
    np.add.at(v, e[:, 0], length * (vals * _GW * (1 - _G)).sum(1))
    np.add.at(v, e[:, 1], length * (vals * _GW * _G).sum(1))
    return v


class _Assembler:
    """Residual, Jacobian and scales of the coupled system."""

    def __init__(self, geo, species, mode, kappa, temperature, electrodes, sources, fluxes, porous=None,
                 current_sources=None, current_fluxes=None, velocity=None, outflow=()):
        self.geo = geo
        self.N = len(geo.nodes)
        T = len(geo.tris)
        self.species = list(species)
        self.mode = mode  # "ohmic", "nernst-planck" or "supporting-electrolyte"
        # per-triangle electrolyte conductivity (Ohmic modes), porosity and effective-transport factor
        self.kappa = None if kappa is None else np.broadcast_to(np.asarray(kappa, dtype=float), (T,))
        self.porosity = np.ones(T)
        self.transport_factor = np.ones(T)
        self.porous = []  # (region name, triangle ids, PorousElectrode)
        for name, (tris, medium) in (porous or {}).items():
            self.porosity[tris] = medium.porosity
            self.transport_factor[tris] = medium.effective_transport_factor
            if isinstance(medium, PorousElectrode):
                self.porous.append((name, tris, medium))
        self.f = FARADAY_CONSTANT / (MOLAR_GAS_CONSTANT * temperature)
        self.electrodes = electrodes
        edges = lambda tag: geo.edges(tag)[0]
        refuse_shared_edges(edges, "electrodes", tuple(electrodes))
        refuse_shared_edges(edges, "inward_current_density", tuple(current_fluxes or {}))
        refuse_shared_edges(edges, "outflow_boundaries", tuple(dict.fromkeys(outflow)))
        for name in sorted({name for per in (fluxes or {}).values() for name in per}):
            refuse_shared_edges(edges, f"inward_species_flux of {name!r}", tuple(tag for tag, per in fluxes.items() if name in per))
        names = [s.name for s in self.species]
        self.index = {n: i for i, n in enumerate(names)}
        S = len(self.species)
        if mode == "nernst-planck":
            self.unknown_species = S - 1
            zS = self.species[-1].charge_number
            self.weights = np.array([-s.charge_number / zS for s in self.species[:-1]])  # c_S = sum w_i c_i
        else:
            self.unknown_species = S
            self.weights = None
        self.fields = self.unknown_species + 1  # + potential
        self.phi = self.unknown_species  # field index of the potential
        self.solid = None  # field index of the solid potential phi_1, defined on the porous electrodes' nodes
        self.solid_nodes = np.zeros(0, dtype=int)
        if self.porous:
            self.solid = self.fields
            self.fields += 1
            self.solid_nodes = np.unique(geo.tris[np.concatenate([tr for _, tr, _ in self.porous])])
        self.current_sources = {}  # "electrolyte" / "electrode" -> nodal load of a volumetric current source
        for phase, g in (current_sources or {}).items():
            self.current_sources[phase] = _volume_load(geo, g)
        # nodal load of a prescribed inward electrolyte current density, per tag and in total
        self.current_flux_loads = {tag: _edge_load(geo, tag, g) for tag, g in (current_fluxes or {}).items()}
        self.current_fluxes = sum(self.current_flux_loads.values(), np.zeros(self.N))
        # convection by a given P1 velocity (N, 2): conservative element matrix C_ab = -int c u . grad(lambda_a) per
        # unit nodal c_b, and the outflow edge matrices int (u . n) psi_a psi_b
        self.velocity = velocity
        self.advection = None
        self.outflow = {}
        if velocity is not None:
            uk = velocity[geo.tris]  # (T, 3, 2)
            # int lambda_b u = area/12 (sum_c u_c + u_b) for the P1 interpolant u
            w = geo.area[:, None, None] / 12.0 * (uk.sum(1, keepdims=True) + uk)
            self.advection = -np.einsum("tad,tbd->tab", geo.grad, w)
            psi = np.stack([1 - _G, _G], axis=1)  # (q, 2)
            for tag in outflow:
                e, length, n = geo.edges(tag)
                un = np.einsum("eqd,ed->eq", np.einsum("qa,ead->eqd", psi, velocity[e]), n)
                B = np.einsum("e,q,eq,qa,qb->eab", length, _GW, un, psi, psi)
                self.outflow[tag] = (e, B)
        self.sources = {self.index[name]: _volume_load(geo, g) for name, g in (sources or {}).items()}
        self.fluxes = {}  # species index -> nodal load of a prescribed inward flux
        for tag, per in (fluxes or {}).items():
            for name, g in per.items():
                i = self.index[name]
                self.fluxes[i] = self.fluxes.get(i, 0.0) + _edge_load(geo, tag, g)

    # -- fields ---------------------------------------------------------------------------------------------
    def split(self, u):
        N = self.N
        c = [u[i * N:(i + 1) * N] for i in range(self.unknown_species)]
        if self.mode == "nernst-planck":
            c.append(sum(w * ci for w, ci in zip(self.weights, c)) if c else np.zeros(N))
        return c, u[self.phi * N:(self.phi + 1) * N]

    def dspecies(self, s):
        """d c_s / d (unknown field j) as {j: factor}."""
        if s < self.unknown_species:
            return {s: 1.0}
        return {j: w for j, w in enumerate(self.weights)}

    # -- assembly -------------------------------------------------------------------------------------------
    def assemble(self, u, u_prev=None, dt=None):
        """Species residuals R_s (every species, eliminated one included), the potential/charge residual, the
        Jacobian triplets, and absolute contribution sizes for the scales."""
        geo, N, f = self.geo, self.N, self.f
        t = geo.tris
        c, phi = self.split(u)
        S = len(self.species)
        Rs = [np.zeros(N) for _ in range(S)]
        As = [np.zeros(N) for _ in range(S)]
        Rp = np.zeros(N)
        Ap = np.zeros(N)
        trip = {}  # (row block, col field) -> list of (rows, cols, vals)

        def add(rb, cf, rows, cols, vals):
            trip.setdefault((rb, cf), []).append((rows.ravel(), cols.ravel(), vals.ravel()))

        ph = phi[t]
        gp = np.einsum("tk,tkd->td", ph, geo.grad)
        mass = self.porosity[:, None, None] * geo.mass
        for s, sp in enumerate(self.species):
            cs = c[s][t]
            D = sp.diffusion_coefficient * self.transport_factor  # (T,) effective diffusivity
            D2, D3 = D[:, None], D[:, None, None]
            gc = np.einsum("tk,tkd->td", cs, geo.grad)
            gv = geo.grad
            absk = np.abs(geo.kk)
            if self.mode == "nernst-planck":
                cbar = cs.mean(1)
                drift = sp.charge_number * f * cbar[:, None] * gp
                flux_term = D2 * geo.area[:, None] * np.einsum("td,tad->ta", gc + drift, gv)
                # term sizes before cancellation: |K| |c| and |z f cbar grad(phi).grad(v)|
                size = D2 * (np.einsum("tab,tb->ta", absk, np.abs(cs))
                             + geo.area[:, None] * np.abs(np.einsum("td,tad->ta", drift, gv)))
                jc = D3 * (geo.kk + sp.charge_number * f / 3.0 * geo.area[:, None, None]
                           * np.einsum("td,tad->ta", gp, gv)[:, :, None])
                jp = D3 * sp.charge_number * f * cbar[:, None, None] * geo.kk
            else:
                flux_term = D2 * np.einsum("tab,tb->ta", geo.kk, cs)
                size = D2 * np.einsum("tab,tb->ta", absk, np.abs(cs))
                jc = D3 * geo.kk
                jp = None
            elem = flux_term
            absel = size
            if self.advection is not None:
                elem = elem + np.einsum("tab,tb->ta", self.advection, cs)
                absel = absel + np.einsum("tab,tb->ta", np.abs(self.advection), np.abs(cs))
                jc = jc + self.advection
            if dt is not None:
                cp = u_prev[s][t]
                mterm = np.einsum("tab,tb->ta", mass, cs - cp) / dt
                elem = elem + mterm
                absel = absel + np.einsum("tab,tb->ta", mass, np.abs(cs) + np.abs(cp)) / dt
                jc = jc + mass / dt
            np.add.at(Rs[s], t, elem)
            np.add.at(As[s], t, absel)
            for j, w in self.dspecies(s).items():
                add(("s", s), j, geo.rows, geo.cols, w * jc)
            if jp is not None:
                add(("s", s), self.phi, geo.rows, geo.cols, jp)
            for tag, (e, B) in self.outflow.items():
                ce = c[s][e]
                np.add.at(Rs[s], e, np.einsum("eab,eb->ea", B, ce))
                np.add.at(As[s], e, np.einsum("eab,eb->ea", np.abs(B), np.abs(ce)))
                rows, cols = np.repeat(e, 2, axis=1), np.tile(e, (1, 2))
                for j, w in self.dspecies(s).items():
                    add(("s", s), j, rows, cols, w * B)
            if s in self.sources:
                Rs[s] -= self.sources[s]
                As[s] += np.abs(self.sources[s])
            if s in self.fluxes:
                Rs[s] -= self.fluxes[s]
                As[s] += np.abs(self.fluxes[s])
        if self.mode != "nernst-planck":
            k2, k3 = self.kappa[:, None], self.kappa[:, None, None]
            term = k2 * _stiff(geo.kk0, ph)
            np.add.at(Rp, t, term)
            np.add.at(Ap, t, k2 * _stiff_size(geo.kk0, ph))
            add("p", self.phi, geo.rows, geo.cols, k3 * geo.kk)
            for load in (self.current_sources.get("electrolyte"), self.current_fluxes):
                if load is not None:
                    Rp -= load
                    Ap += np.abs(load)
        R1, A1 = self._porous(u, c, phi, Rs, As, Rp, Ap, add)
        # electrodes
        self.electrode_nodal = {}
        for tag, rx in self.electrodes.items():
            e, length, _ = geo.edges(tag)
            psi = np.stack([1 - _G, _G], axis=1)  # (q, 2)
            phq = phi[e] @ psi.T  # (E, q)
            cq = {nm: c[self.index[nm]][e] @ psi.T for nm in self.kinetic_species(rx)}
            i_n, di_dphi, di_dc = self.kinetics(rx, phq, cq)
            w = length[:, None] * _GW[None, :]  # (E, q)
            load = np.einsum("eq,eq,qa->ea", w, i_n, psi)  # ∫ i_n psi_a
            # Jacobian blocks: d/du_b ∫ i_n psi_a = sum_q w psi_a psi_b di/du
            jphi = np.einsum("eq,eq,qa,qb->eab", w, di_dphi, psi, psi)
            rows = np.repeat(e, 2, axis=1)
            cols = np.tile(e, (1, 2))
            nodal_i, _, _ = self.kinetics(rx, phi[e], {nm: c[self.index[nm]][e] for nm in cq})
            self.electrode_nodal[tag] = (e, nodal_i)
            n_el = rx.electrons
            # species: residual gets -nu i_n/(nF) (flux into the electrolyte is a load)
            for nm, nu in rx.stoichiometry.items():
                s = self.index[nm]
                coef = nu / (n_el * FARADAY_CONSTANT)
                np.add.at(Rs[s], e, -coef * load)
                np.add.at(As[s], e, np.abs(coef * load))
                for j, wj in self._fields_of_potential().items():
                    add(("s", s), j, rows, cols, -coef * wj * jphi)
                for nm2, dic in di_dc.items():
                    jcm = np.einsum("eq,eq,qa,qb->eab", w, dic, psi, psi)
                    for j, wj in self.dspecies(self.index[nm2]).items():
                        add(("s", s), j, rows, cols, -coef * wj * jcm)
            # charge (NP: F sum z_i R_i gets -i_n through the balanced stoichiometry) or potential (Ohmic)
            if self.mode != "nernst-planck":
                np.add.at(Rp, e, -load)
                np.add.at(Ap, e, np.abs(load))
                add("p", self.phi, rows, cols, -jphi)
                for nm2, dic in di_dc.items():
                    jcm = np.einsum("eq,eq,qa,qb->eab", w, dic, psi, psi)
                    for j, wj in self.dspecies(self.index[nm2]).items():
                        add("p", j, rows, cols, -wj * jcm)
        return Rs, As, Rp, Ap, trip, (R1, A1)

    def convection_summary(self):
        """(max cell Peclet number |u_K| h_K/(2 D_min), h_K the longest edge, |u_K| the largest nodal speed;
        the discrete int div(u) dA) or (None, None) without a velocity."""
        if self.velocity is None:
            return None, None
        geo = self.geo
        x = geo.nodes[geo.tris]
        h = np.max(np.stack([np.hypot(*(x[:, (k + 1) % 3] - x[:, k]).T) for k in range(3)], 1), 1)
        speed = np.hypot(*self.velocity.T)[geo.tris].max(1)
        dmin = min(sp.diffusion_coefficient for sp in self.species) * self.transport_factor
        pe = float(np.max(speed * h / (2.0 * dmin)))
        div = float((geo.area * np.einsum("tkd,tkd->t", self.velocity[geo.tris], geo.grad)).sum())
        return pe, div

    def solid_potential(self, u):
        return None if self.solid is None else u[self.solid * self.N:(self.solid + 1) * self.N]

    def out_of_range(self, u):
        """None, or why the porous kinetics are not finite at ``u``: the overpotential at which exp(alpha f eta)
        overflows (the exponentials are evaluated under np.errstate in ``kinetics``, so this is the engine's own check
        and no non-finite residual is assembled)."""
        if not self.porous:
            return None
        c, phi = self.split(u)
        p1 = self.solid_potential(u)
        for name, (t, rx, i_n, di_dphi, _di_dc, _w) in self.faradaic(u).items():
            if np.all(np.isfinite(i_n)) and np.all(np.isfinite(di_dphi)):
                continue
            eta = (p1[t] - phi[t]) @ _MID.T - _equilibrium(rx)
            worst = float(eta.flat[int(np.argmax(np.abs(np.where(np.isfinite(eta), eta, 0.0))))])
            power = self.f * max(rx.anodic_transfer_coefficient, rx.cathodic_transfer_coefficient) * abs(worst)
            low = sorted(nm for nm in self.kinetic_species(rx) if float(np.min(c[self.index[nm]][t])) < 0)
            below = f"the concentration of {', '.join(low)} below zero" if low else ""
            if power > _LARGEST_EXPONENT:
                return (f"took the overpotential of porous electrode {name!r} to {worst:.4g} V, where the Butler-Volmer "
                        f"exponent alpha f eta = {power:.4g} overflows (above {_LARGEST_EXPONENT:.4g})"
                        + (f", and {below}" if below else ""))
            if below:
                return f"took {below} in porous electrode {name!r}, where its reaction order makes the current non-finite"
            return f"made the reaction current of porous electrode {name!r} non-finite"
        return None

    def faradaic(self, u):
        """Region -> (per-triangle midpoint values of a i_n, its derivatives, the quadrature weights)."""
        geo = self.geo
        c, phi = self.split(u)
        p1 = self.solid_potential(u)
        out = {}
        for name, tris, pe in self.porous:
            t = geo.tris[tris]
            rx = pe.reaction
            phq = phi[t] @ _MID.T  # (T, q)
            sq = p1[t] @ _MID.T
            cq = {nm: c[self.index[nm]][t] @ _MID.T for nm in self.kinetic_species(rx)}
            i_n, di_dphi, di_dc = self.kinetics(rx, phq, cq, solid=sq)
            w = pe.specific_interfacial_area * geo.area[tris][:, None] / 3.0 * np.ones((1, 3))
            out[name] = (t, rx, i_n, di_dphi, di_dc, w)
        return out

    def _porous(self, u, c, phi, Rs, As, Rp, Ap, add):
        """Solid conduction and the volumetric reaction of the porous electrodes; returns the solid residual and
        its contribution sizes."""
        N, geo = self.N, self.geo
        R1, A1 = np.zeros(N), np.zeros(N)
        if self.solid is None:
            return R1, A1
        p1 = self.solid_potential(u)
        for (name, tris, pe), (t, rx, i_n, di_dphi, di_dc, w) in zip(self.porous, self.faradaic(u).values()):
            sig = pe.electrical_conductivity
            kk = geo.kk[tris]
            ps = p1[t]
            np.add.at(R1, t, sig * _stiff(geo.kk0[tris], ps))
            np.add.at(A1, t, sig * _stiff_size(geo.kk0[tris], ps))
            rows, cols = geo.rows[tris], geo.cols[tris]
            add("q", self.solid, rows, cols, sig * kk)
            load = np.einsum("tq,tq,qa->ta", w, i_n, _MID)  # ∫ a i_n psi_a
            jphi = np.einsum("tq,tq,qa,qb->tab", w, di_dphi, _MID, _MID)  # d/d phi (electrolyte); d/d phi_1 = -
            jcs = {nm: np.einsum("tq,tq,qa,qb->tab", w, d, _MID, _MID) for nm, d in di_dc.items()}
            # solid: + ∫ a i_n v (the reaction takes current out of the solid)
            np.add.at(R1, t, load)
            np.add.at(A1, t, np.abs(load))
            add("q", self.phi, rows, cols, jphi)
            add("q", self.solid, rows, cols, -jphi)
            for nm, jcm in jcs.items():
                for j, wj in self.dspecies(self.index[nm]).items():
                    add("q", j, rows, cols, wj * jcm)
            # electrolyte: species sources nu a i_n/(nF), or - ∫ a i_n v in the Ohmic potential equation
            targets = [(("s", self.index[nm]), Rs[self.index[nm]], As[self.index[nm]],
                        nu / (rx.electrons * FARADAY_CONSTANT)) for nm, nu in rx.stoichiometry.items()]
            if self.mode != "nernst-planck":
                targets.append(("p", Rp, Ap, 1.0))
            for rb, R, A, coef in targets:
                np.add.at(R, t, -coef * load)
                np.add.at(A, t, np.abs(coef * load))
                add(rb, self.phi, rows, cols, -coef * jphi)
                add(rb, self.solid, rows, cols, coef * jphi)
                for nm, jcm in jcs.items():
                    for j, wj in self.dspecies(self.index[nm]).items():
                        add(rb, j, rows, cols, -coef * wj * jcm)
        load = self.current_sources.get("electrode")
        if load is not None:
            R1 -= load
            A1 += np.abs(load)
        return R1, A1

    def _fields_of_potential(self):
        return {self.phi: 1.0}

    @staticmethod
    def kinetic_species(rx):
        """The species with a reaction order, in sorted order: the order in which their derivative terms enter the
        Newton matrix sets its round-off, so it must not follow the process's string hashing (a set did)."""
        return sorted(set(rx.anodic_orders) | set(rx.cathodic_orders))

    def kinetics(self, rx, phi, conc, solid=None):
        """i_n, d i_n/d phi (electrolyte; d/d phi_1 is its negative) and d i_n/d c_j at given values."""
        f = self.f
        i0, aa, ac = rx.exchange_current_density, rx.anodic_transfer_coefficient, rx.cathodic_transfer_coefficient
        eta = (rx.electrode_potential if solid is None else solid) - phi - _equilibrium(rx)
        if rx.kinetics == "linear":
            return i0 * (aa + ac) * f * eta, np.full_like(eta, -i0 * (aa + ac) * f), {}
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            ea, ec = np.exp(aa * f * eta), np.exp(-ac * f * eta)
            fa = _orders_product(conc, rx, rx.anodic_orders) * np.ones_like(eta)
            fc = _orders_product(conc, rx, rx.cathodic_orders) * np.ones_like(eta)
            i_n = i0 * _rate_difference(fa, aa * f * eta, fc, -ac * f * eta)
            di_dphi = -i0 * f * (aa * fa * ea + ac * fc * ec)
            di_dc = {}
            for nm in _Assembler.kinetic_species(rx):
                cr = rx.reference_concentration[nm]
                x = conc[nm] / cr
                d = np.zeros_like(eta)
                for orders, e_, sign in ((rx.anodic_orders, ea, 1.0), (rx.cathodic_orders, ec, -1.0)):
                    if nm not in orders:
                        continue
                    p = orders[nm]
                    rest = _orders_product(conc, rx, orders, skip=nm)
                    dfac = p * np.power(x, p - 1.0) / cr if p != 1 else np.full_like(x, 1.0 / cr)
                    d = d + sign * rest * dfac * e_
                di_dc[nm] = i0 * d
        return i_n, di_dphi, di_dc


class _Solver:
    def __init__(self, asm, dirichlet):
        self.asm = asm
        N = asm.N
        self.fixed = np.zeros(asm.fields * N, dtype=bool)
        self.values = np.zeros(asm.fields * N)
        for (fidx, nodes), value in dirichlet.items():
            idx = fidx * N + np.asarray(nodes, dtype=int)
            self.fixed[idx] = True
            self.values[idx] = value

    def system(self, u, prev, dt, terms=False):
        """(species residuals, residual, its scale, Jacobian); terms: only the (rows, columns, values) that make the Jacobian."""
        asm, N = self.asm, self.asm.N
        Rs, As, Rp, Ap, trip, (R1, A1) = asm.assemble(u, prev, dt)
        # rows: species blocks for the unknown species, then the potential/charge block
        R = np.zeros(asm.fields * N)
        A = np.zeros(asm.fields * N)
        for s in range(asm.unknown_species):
            R[s * N:(s + 1) * N] = Rs[s]
            A[s * N:(s + 1) * N] = As[s]
        if asm.mode == "nernst-planck":
            Rq = FARADAY_CONSTANT * sum(sp.charge_number * r for sp, r in zip(asm.species, Rs))
            Aq = FARADAY_CONSTANT * sum(abs(sp.charge_number) * a for sp, a in zip(asm.species, As))
        else:
            Rq, Aq = Rp, Ap
        R[asm.phi * N:(asm.phi + 1) * N] = Rq
        A[asm.phi * N:(asm.phi + 1) * N] = Aq
        if asm.solid is not None:
            R[asm.solid * N:] = R1
            A[asm.solid * N:] = A1
        rows, cols, vals = [], [], []
        for key, parts in trip.items():
            rb, cf = key
            if rb == "p":
                blocks = [(asm.phi, 1.0)]
            elif rb == "q":
                blocks = [(asm.solid, 1.0)]
            else:
                s = rb[1]
                blocks = []
                if s < asm.unknown_species:
                    blocks.append((s, 1.0))
                if asm.mode == "nernst-planck":
                    blocks.append((asm.phi, FARADAY_CONSTANT * asm.species[s].charge_number))
            for r, c_, v in parts:
                for b, scale in blocks:
                    rows.append(r + b * N)
                    cols.append(c_ + cf * N)
                    vals.append(v * scale)
        n = asm.fields * N
        if terms:
            return np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
        J = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n)).tocsr()
        return Rs, R, A, J

    def scales(self, A, J=None, u=None, per_electrode=False):
        """The scale of each block's rows. With ``per_electrode`` (at an accepted state, for the report only) the
        floor's excess is also measured for each porous electrode's solid rows on their own; it does not change a
        scale."""
        N = self.asm.N
        out = []
        for b in range(self.asm.fields):
            blk = A[b * N:(b + 1) * N][~self.fixed[b * N:(b + 1) * N]]
            out.append(float(blk.max()) if blk.size else 0.0)
        if J is not None:
            self._floor_current_rows(out, J, u, A if per_electrode else None)
        # the solid and the electrolyte charge rows are both current balances (A/m): while one has no terms yet
        # (the solid at a zero start), it takes the other's scale
        sol, phi = self.asm.solid, self.asm.phi
        if sol is not None:
            if out[sol] == 0.0:
                out[sol] = out[phi]
            elif out[phi] == 0.0:
                out[phi] = out[sol]
        return out

    def _floor_current_rows(self, out, J, u, A=None):
        """The two current rows (electrolyte and solid potential) take their scale from differences within each
        element, so an offset of the potential does not hide their residual. A potential far from 0 V (a solid near
        its U of a few volts) is itself held only to eps |phi|, and the stiff conduction turns that into a residual
        of about eps |K| |phi| that no iterate can go below: with both electrodes set by currents and U = 1 or 3.9 V
        that floor was 8e-10 and 3e-9 of the difference scale, above NEWTON_TOLERANCE. Their scale is therefore at
        least _rounding_floor's floor of the same terms at the absolute level, |K| |phi| (the block's own Jacobian
        rows times |phi|), so that rounding alone reads at most NEWTON_TOLERANCE / FACTOR.

        Given ``A``, the excess of each porous electrode's solid rows over their own largest term is also recorded
        (key ``"electrode_potential:<region>"``); the floor itself stays one for the block."""
        from scipy.sparse import csr_matrix
        from . import _rounding_floor as rounding
        N, J = self.asm.N, csr_matrix(J)
        self.floor_excess = {}
        for name, b in (("electric_potential", self.asm.phi), ("electrode_potential", self.asm.solid)):
            if b is None or out[b] <= 0.0:
                continue
            rows = slice(b * N, (b + 1) * N)
            free = ~self.fixed[rows]
            if not free.any():
                continue
            terms = abs(J[rows, rows]) @ np.abs(u[rows])
            excess = rounding.floor_excess([out[b]], terms[free], NEWTON_TOLERANCE)
            self.floor_excess[name] = excess
            if A is not None and b == self.asm.solid:
                own = A[rows]
                for region, tris, _pe in self.asm.porous:
                    mask = np.zeros(N, dtype=bool)
                    mask[np.unique(self.asm.geo.tris[tris])] = True
                    mask &= free
                    if mask.any():
                        self.floor_excess[f"{name}:{region}"] = rounding.floor_excess(
                            [float(own[mask].max())], terms[mask], NEWTON_TOLERANCE)
            out[b] *= max(1.0, excess)

    def measure(self, R, sc):
        N = self.asm.N
        rel, merit = 0.0, 0.0
        for b, s in enumerate(sc):
            r = R[b * N:(b + 1) * N][~self.fixed[b * N:(b + 1) * N]]
            if not r.size:
                continue
            if not np.all(np.isfinite(r)):
                return math.inf, math.inf
            m = float(np.abs(r).max())
            if s > 0:
                rel = max(rel, m / s)
                with np.errstate(over="ignore"):  # a rejected line-search trial may overflow to inf
                    # s * s is zero for a concentration that vanishes from iteration to iteration
                    merit += float(r @ r) / (s * s) if s * s > 0 else float((r / s) @ (r / s))
            elif m > 0:
                return math.inf, math.inf
        return rel, merit

    def refuse_undetermined_parts(self, u0, prev=None, dt=None):
        """Refuse a separate part of the mesh in which nothing sets a concentration or a potential.

        The rows of one unknown field add up to its balance over the part: diffusion and migration cancel, and what is
        left is how the balance depends on the unknowns (prescribed values, reactions, outflow, storage). If these sums are
        linearly dependent, the Jacobian is singular whatever the state is. It is singular too if constants added to the
        unknown fields of a part change no equation: that finds a species whose concentration no reaction depends on, although
        its balance depends on the other unknowns. A derivative can vanish at one state by chance (a
        reaction order above 1 at zero concentration), so a part is refused only if a second state agrees."""
        asm, N = self.asm, self.asm.N
        x = asm.geo.nodes
        other = u0.copy()
        for b in range(asm.fields):
            field = other[b * N:(b + 1) * N]
            if b < asm.unknown_species:
                field += 0.3 * np.abs(field) + 0.1 * (np.max(np.abs(field)) or 1.0)
            else:
                field += 1e-3 * (x[:, 0] - x[:, 0].min()) / (np.ptp(x[:, 0]) or 1.0) * (1 + b - asm.unknown_species)
        first = self._undetermined(u0, prev, dt)
        both = {part: names for part, names in self._undetermined(other, prev, dt).items() if part in first} if first else {}
        if both:
            part, names = min(both.items())
            middle = 0.5 * (x[self.part == part].min(axis=0) + x[self.part == part].max(axis=0))
            more = f" (and in {len(both) - 1} more)" if len(both) > 1 else ""
            raise ValueError(f"nothing sets {' and '.join(names)} in the separate part of the electrolyte about x = {middle[0]:.6g} m, "
                             f"y = {middle[1]:.6g} m{more}: the answer there would be the start value. Prescribe it on a boundary of "
                             "every separate part, or give the part an electrode whose reaction depends on it (a reaction so slow that "
                             "rounding errors hide it does not count)")

    def _undetermined(self, u, prev, dt):
        """{separate part: names of the unknowns in it whose balances are linearly dependent, or to which constants can be
        added}."""
        asm, N = self.asm, self.asm.N
        tris = asm.geo.tris
        u = np.where(self.fixed, self.values, u)
        row, column, value_of = self.system(u, prev, dt, terms=True)

        def label(triangles):                                          # -1: a node of none of them
            graph = coo_matrix((np.ones(2 * len(triangles)), (np.repeat(triangles[:, 0], 2), triangles[:, 1:].ravel())),
                               shape=(N, N))
            out = np.full(N, -1)
            nodes = np.unique(triangles)
            out[nodes] = np.unique(connected_components(graph, directed=False)[1][nodes], return_inverse=True)[1].ravel()
            return out

        self.part = label(tris)
        balances, owner, names = [], [], []                            # one balance for each field and part
        for b in range(asm.fields):
            where = self.part
            if b == asm.solid:
                where = label(tris[np.concatenate([t for _, t, _ in asm.porous])])
            name = (f"the concentration of {asm.species[b].name}" if b < asm.unknown_species else
                    "the electric potential" if b == asm.phi else "the electrode potential")
            free = np.where(self.fixed[b * N:(b + 1) * N], -1, where)
            for number in np.unique(free[free >= 0]).tolist():
                nodes = np.flatnonzero(free == number)
                balances.append(b * N + nodes)
                owner.append(int(self.part[nodes[0]]))
                names.append(name)
        if not balances:
            return {}
        balance = np.full(asm.fields * N, -1)
        for k, nodes in enumerate(balances):
            balance[nodes] = k
        inside = np.where(self.fixed, -1, np.tile(self.part, asm.fields))
        free = (inside[row] >= 0) & (inside[column] >= 0)
        row, column, value_of = row[free], column[free], value_of[free]
        # unknowns that depend on each other form a group. Where a group appears in no other equation, or its equations hold
        # no other unknown, the Jacobian is block triangular and singular with the block of the group: only that one counts,
        # or a species that nothing sets hides behind the dependence of its balance on the others
        kinds = len(owner)
        coupled = coo_matrix((np.ones(np.count_nonzero(value_of)), (balance[row[value_of != 0]], balance[column[value_of != 0]])),
                             shape=(kinds, kinds)).tocsr()
        group = connected_components(coupled, directed=True, connection="strong")[1]
        within = group[balance[row]] == group[balance[column]]
        row, column, value_of = row[within], column[within], value_of[within]
        # an unknown to which a constant can be added is named itself; dependent balances name all that take part
        found = self._dependent(balance, owner, names, inside, row, column, value_of)
        for part, lost in self._dependent(balance, owner, names, inside, column, row, value_of).items():
            found.setdefault(part, lost)
        return found

    def _dependent(self, balance, owner, names, inside, summed, kept, value_of):
        """{separate part: names} where the sums of the Jacobian's terms over the indices ``summed`` of each field and
        part (``balance``) are linearly dependent."""
        # every index lies in one separate part: one entry for each field and kept index, whatever the number of parts
        count, n = max(sum(1 for o in owner if o == part) for part in set(owner)), len(balance)
        rank = np.zeros(len(owner), dtype=int)                         # of a field among those of its part
        seen = {}
        for k, o in enumerate(owner):
            rank[k] = seen[o] = seen.get(o, -1) + 1
        slot = rank[balance[summed]] * n + kept
        # the sizes of the terms before they cancel: the stored charge of an electroneutral salt does
        sums = np.bincount(slot, value_of, count * n).reshape(count, n)
        terms = np.bincount(slot, np.abs(value_of), count * n).reshape(count, n)
        order = np.argsort(inside, kind="stable") if self.part.max() > 0 else np.concatenate(
            [np.flatnonzero(inside < 0), np.flatnonzero(inside >= 0)])
        ends = np.cumsum(np.bincount(inside + 1, minlength=self.part.max() + 2))
        found = {}
        for part in sorted(set(owner)):
            mine = [k for k, o in enumerate(owner) if o == part]
            columns = order[ends[part]:ends[part + 1]]
            size, value = terms[:len(mine), columns], sums[:len(mine), columns]
            used = size.max(axis=0) > 0
            size, value = size[:, used], value[:, used]
            for _ in range(5 if len(mine) > 1 else 1):                  # the fields have different units
                across = np.sqrt(size.max(axis=1, keepdims=True, initial=1e-300))
                size, value = size / across, value / across
                down = np.sqrt(size.max(axis=0, keepdims=True, initial=1e-300))
                size, value = size / down, value / down
            value = np.hstack((value[:, np.abs(value).max(axis=0) > 1e-3 * DEPENDENT / np.sqrt(value.shape[1] + 1)],
                               np.zeros((len(mine), len(mine)))))               # at least as many columns as rows
            left, singular, _right = np.linalg.svd(value, full_matrices=False)
            lost = np.flatnonzero(singular <= DEPENDENT)
            if len(lost):
                weight = np.linalg.norm(left[:, lost], axis=1)
                found[part] = tuple(dict.fromkeys(names[k] for k, w in zip(mine, weight) if w > 1e-6))
        return found

    def vanishing(self, u, u0):
        """Words on the species whose concentration fell to a rounding error of its start; "" without one."""
        N = self.asm.N
        names = [self.asm.species[b].name for b in range(self.asm.unknown_species)
                 if np.max(np.abs(u[b * N:(b + 1) * N])) < 1e-9 * np.max(np.abs(u0[b * N:(b + 1) * N]))]
        if not names:
            return ""
        return (f"; the concentration of {' and '.join(names)} falls to zero, where only rounding errors are left of its balance: "
                "nothing brings it in, and the flow or a reaction takes it away. Prescribe it where the flow enters, or start it "
                "from zero (initial_concentration) if zero is meant")

    def solve(self, u0, prev=None, dt=None):
        u = u0.copy()
        u[self.fixed] = self.values[self.fixed]
        free = ~self.fixed
        history = []
        best = None
        outside = None          # the reason of the last trial whose porous kinetics were not finite
        for it in range(NEWTON_MAX_ITERATIONS + 1):
            Rs, R, A, J = self.system(u, prev, dt)
            sc = self.scales(A, J, u)
            rel, merit = self.measure(R, sc)
            history.append(rel)
            if rel <= NEWTON_TOLERANCE and (best is None or rel < best[2]):
                best = (u.copy(), it, rel)
            if rel <= NEWTON_TARGET:
                return u, it, rel
            # past the acceptance level, stop once an iteration no longer gains a factor of 10
            if best is not None and len(history) >= 2 and history[-2] <= NEWTON_TOLERANCE and rel > history[-2] / 10:
                return best
            if it == NEWTON_MAX_ITERATIONS:
                break
            Jf = J[free][:, free].tocsc()
            du = np.zeros_like(u)
            du[free] = -splu(Jf).solve(R[free])
            step = 1.0
            last_outside = False
            for _ in range(LINE_SEARCH_HALVINGS + 1):
                trial = u + step * du
                # a trial whose porous kinetics are not finite is rejected without assembling it: its residual would
                # be non-finite (an infinite merit, so halved as before), and summing it is what printed numpy's
                # "invalid value" warnings
                reason = self.asm.out_of_range(trial)
                if reason is not None:
                    outside, last_outside = f"at iteration {it + 1} {reason}", True
                    step /= 2
                    continue
                last_outside = False
                _, Rt, At, _ = self.system(trial, prev, dt)
                _, mt = self.measure(Rt, sc)
                if mt < merit:
                    u = trial
                    break
                step /= 2
            else:
                if best is not None:
                    return best
                raise ElectrochemistryConvergenceError(
                    f"line search found no decrease of the residual (iteration {it}, relative residual {rel:.3e})"
                    + self.vanishing(u, u0)
                    + (f"; the last trial {outside}: the step left the physical range" if last_outside else ""),
                    history)
        if best is not None:
            return best
        raise ElectrochemistryConvergenceError(
            f"Newton did not reach {NEWTON_TOLERANCE:g} in {NEWTON_MAX_ITERATIONS} iterations "
            f"(relative residual {history[-1]:.3e})" + self.vanishing(u, u0)
            + (f"; a trial {outside}: the step left the physical range" if outside else ""), history)


# -- kinetics with reaction orders (exact derivatives, finite at c = 0 for order-1 species) ----------------
def _equilibrium(rx):
    return 0.0 if rx.equilibrium_potential is None else float(rx.equilibrium_potential)


def _rate_difference(forward, a, backward, b):
    """forward exp(a) - backward exp(b) without avoidable cancellation.

    Where both exponents are at most 1 in size the ones are taken out of the exponentials, which keeps a small
    overpotential. Beyond that the difference is formed as written: with one factor near 0 and the other exponential
    tiny, taking the ones out would lose the result."""
    small = np.maximum(np.abs(a), np.abs(b)) <= 1.0
    return np.where(small, forward * np.expm1(a) - backward * np.expm1(b) + (forward - backward),
                    forward * np.exp(a) - backward * np.exp(b))


def _orders_product(conc, rx, orders, skip=None):
    out = None
    for nm, p in orders.items():
        if nm == skip:
            continue
        term = np.power(conc[nm] / rx.reference_concentration[nm], p)
        out = term if out is None else out * term
    return 1.0 if out is None else out




# -- public entry points ------------------------------------------------------------------------------------
def _real(value, name):
    if isinstance(value, (str, bytes, bool)) or not np.isscalar(value):
        raise TypeError(f"{name} must be a real number")
    v = float(value)
    if not math.isfinite(v):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return v


def _positive(value, name):
    v = _real(value, name)
    if not v > 0.0:
        raise ValueError(f"{name} must be positive, got {value!r}")
    return v


def _mapping(value, name):
    refuse_text(name, value)
    if value is None:
        return {}
    if not isinstance(value, Mapping):
        raise TypeError(f"{name} must be a mapping")
    for v in value.values():
        refuse_text(name, v)
        if isinstance(v, Mapping):
            for w in v.values():
                refuse_text(name, w)
    return dict(value)


def _check_reaction(tag, rx, names, species, mode, porous=False):
    if not isinstance(rx, ElectrodeReaction):
        raise TypeError(f"electrode {tag!r} must be an ElectrodeReaction")
    if not porous and rx.electrode_potential is None:
        raise ValueError(f"electrodes[{tag!r}] needs an electrode_potential")
    if rx.kinetics not in ("butler-volmer", "linear"):
        raise ValueError(f"electrodes[{tag!r}].kinetics must be 'butler-volmer' or 'linear'")
    if rx.kinetics == "linear" and (rx.anodic_orders or rx.cathodic_orders):
        raise ValueError(f"electrodes[{tag!r}]: linear kinetics take no reaction orders")
    if isinstance(rx.electrons, bool) or not isinstance(rx.electrons, int) or rx.electrons < 1:
        raise ValueError(f"electrodes[{tag!r}].electrons must be a positive int")
    for group in (rx.stoichiometry, rx.anodic_orders, rx.cathodic_orders):
        for nm in group:
            if nm not in names:
                raise ValueError(f"electrodes[{tag!r}] names unknown species {nm!r}")
    for nm in sorted(set(rx.anodic_orders) | set(rx.cathodic_orders)):
        if nm not in rx.reference_concentration:
            raise ValueError(f"electrodes[{tag!r}]: no reference_concentration for {nm!r}")
    if mode == "nernst-planck":
        z = {s.name: s.charge_number for s in species}
        balance = sum(z[nm] * nu for nm, nu in rx.stoichiometry.items())
        if abs(balance - rx.electrons) > 1e-12 * max(1, rx.electrons):
            raise ValueError(f"electrodes[{tag!r}]: sum z_j nu_j = {balance} must equal electrons = {rx.electrons}")


def _result(asm, solver, u, it, rel, prev=None, dt=None, potential_tags=(), bulk_tags=(), conc_tags=None,
            solid_tags=()):
    """potential_tags: the tags that prescribe the electrolyte potential (prescribed potentials and bulk tags that
    give one); bulk_tags: every bulk tag (it prescribes every species); conc_tags: tag -> the species names it
    prescribes; solid_tags: the tags that prescribe the solid potential. Each row's residual at a node is shared
    only among the tags that prescribe that row, by their lumped edge measure there."""
    N = asm.N
    conc_tags = dict(conc_tags or {})
    Rs, R, A, J = solver.system(u, prev, dt)
    c, phi = asm.split(u)
    conc = {sp.name: _ro(c[i]) for i, sp in enumerate(asm.species)}
    geo = asm.geo
    current, sflux, density = {}, {}, {}
    if asm.mode == "nernst-planck":
        Rq = FARADAY_CONSTANT * sum(sp.charge_number * r for sp, r in zip(asm.species, Rs))
    else:
        Rq = R[asm.phi * N:(asm.phi + 1) * N]
    R1 = None if asm.solid is None else R[asm.solid * N:]
    # lumped edge measure per node and tag, to share a node between Dirichlet tags of one field
    def shares(tags):
        lumped = {}
        for tag in tags:
            e, length, _ = geo.edges(tag)
            m = np.zeros(N)
            np.add.at(m, e[:, 0], length / 2)
            np.add.at(m, e[:, 1], length / 2)
            lumped[tag] = m
        total = sum(lumped.values()) if lumped else np.zeros(N)
        out = {}
        for tag in tags:
            nodes = _nodes_of(geo, tag)
            out[tag] = (nodes, lumped[tag][nodes] / total[nodes], lumped[tag][nodes])
        return out

    # the charge (potential) row: shared among the tags that prescribe the potential
    for tag, (nodes, share, lump) in shares(sorted(set(potential_tags))).items():
        current[tag] = float((Rq[nodes] * share).sum())
        density[tag] = Rq[nodes] * share / lump
    # a bulk or concentration tag that does not prescribe the potential passes no current (its natural condition)
    for tag in set(bulk_tags) | set(conc_tags):
        current.setdefault(tag, 0.0)
    # each species row: shared among the tags that prescribe that species; the others report 0 for it
    reporting = set(potential_tags) | set(bulk_tags) | set(conc_tags)
    rates = {tag: {} for tag in reporting}
    for i, sp in enumerate(asm.species):
        tags = set(bulk_tags) | {t for t, names in conc_tags.items() if sp.name in names}
        if i >= asm.unknown_species:
            # the eliminated species has no row: its residual is (charge row - sum z_j R_j)/z_S, constrained wherever
            # the potential is, and it carries the current through a prescribed-potential tag
            tags |= set(potential_tags)
        tags = sorted(tags)
        for tag, (nodes, share, _) in shares(tags).items():
            rates[tag][sp.name] = float((Rs[i][nodes] * share).sum())
        for tag in reporting:
            rates[tag].setdefault(sp.name, 0.0)
    for tag, per in rates.items():
        sflux[tag] = MappingProxyType(per)
    for tag, (nodes, share, lump) in shares(sorted(solid_tags)).items():
        current[tag] = current.get(tag, 0.0) + float((R1[nodes] * share).sum())
        density[tag] = density.get(tag, 0.0) + R1[nodes] * share / lump
    for tag in list(density):
        density[tag] = (_ro(_nodes_of(geo, tag), int), _ro(density[tag]))
    for tag, load in asm.current_flux_loads.items():
        current[tag] = current.get(tag, 0.0) + float(load.sum())
    for tag, rx in asm.electrodes.items():
        e, length, _ = geo.edges(tag)
        psi = np.stack([1 - _G, _G], axis=1)
        phq = phi[e] @ psi.T
        cq = {nm: c[asm.index[nm]][e] @ psi.T for nm in asm.kinetic_species(rx)}
        i_n, _, _ = asm.kinetics(rx, phq, cq)
        I = float((length[:, None] * _GW[None, :] * i_n).sum())
        current[tag] = I
        sflux[tag] = MappingProxyType({sp.name: rx.stoichiometry.get(sp.name, 0.0) * I
                                       / (rx.electrons * FARADAY_CONSTANT) for sp in asm.species})
        nodes = np.unique(e)
        ni, _, _ = asm.kinetics(rx, phi[nodes], {nm: c[asm.index[nm]][nodes] for nm in cq})
        density[tag] = (_ro(nodes, int), _ro(ni))
    for tag, (e, B) in asm.outflow.items():
        rates = {sp.name: -float(np.einsum("eab,eb->", B, c[i][e])) for i, sp in enumerate(asm.species)}
        sflux[tag] = MappingProxyType(rates)
        if asm.mode == "nernst-planck":
            current[tag] = FARADAY_CONSTANT * sum(sp.charge_number * rates[sp.name] for sp in asm.species)
    faradaic = {name: float((w * i_n).sum()) for name, (_, _, i_n, _, _, w) in asm.faradaic(u).items()}
    peclet, divergence = asm.convection_summary()
    solid = None
    if asm.solid is not None:
        solid = np.full(N, np.nan)
        solid[asm.solid_nodes] = asm.solid_potential(u)[asm.solid_nodes]
        solid = _ro(solid)
    solver.scales(A, J, u, per_electrode=True)  # the floor of the current rows at the solution (solver.floor_excess)
    excess = dict(getattr(solver, "floor_excess", {}))
    _refuse_rounding(excess, rel, getattr(solver, "driven", True))
    return CurrentDistributionResult(electric_potential=_ro(phi), electrode_potential=solid,
                                     concentration=MappingProxyType(conc),
                                     inward_current_per_depth=MappingProxyType(current),
                                     inward_species_rate_per_depth=MappingProxyType(sflux),
                                     inward_current_density=MappingProxyType(density),
                                     faradaic_current_per_depth=MappingProxyType(faradaic),
                                     maximum_cell_peclet_number=peclet, volumetric_flow_rate_per_depth=divergence,
                                     iteration_count=int(it), relative_residual=float(rel),
                                     rounding_floor_excess=MappingProxyType(excess),
                                     warnings=tuple(_rounding_warnings(asm, excess, phi, solid)))


#: the potential each current row resolves, in the words of a warning
_ROW_WORDS = {"electric_potential": "electrolyte potential", "electrode_potential": "solid (electrode) potential"}

#: an accepted state whose porous electrode's solid rows have a rounding floor above ROUNDING_REFUSAL times their own
#: scale is refused: its current is carried by potential differences below the rounding of the potentials (an asked
#: 1e-9 A/m at U = 3.9 V was accepted at zero current, at 1.5e10)
ROUNDING_REFUSAL = 1e10

def _E(value):
    """1e10, not 1e+10."""
    return f"{value:.0e}".replace("e+", "e")


#: what the review measured between the warning (1e6) and the refusal: the error of the currents against the same
#: cell measured from a nearby level
_MEASURED = ("the review measured current errors of 1e-4 at an excess of 5.6e7 and up to 1 % at 1.3e10, just above "
             f"the refusal level of {_E(ROUNDING_REFUSAL)}")


def _electrodes(excess):
    """region -> the excess of that porous electrode's solid rows (keys "electrode_potential:<region>")."""
    return {key.split(":", 1)[1]: value for key, value in excess.items() if key.startswith("electrode_potential:")}


#: offsets that differ by no more than DRIVE_ROUNDING eps times the largest potential of the document are equal
DRIVE_ROUNDING = 64.0


def _drives(asm, dirichlet):
    """Whether the document drives a current: a nonzero prescribed current density, current source, species flux or
    species source (by its nodal load), or offsets that differ by more than rounding. The offsets are each held porous
    electrode's collector values minus its U, each kinetic boundary electrode's V_e - U_e and every given electrolyte
    potential; rounding is DRIVE_ROUNDING eps times the largest of those potentials. A cell driven only by
    concentration differences is not counted."""
    loads = [*asm.current_flux_loads.values(), *asm.current_sources.values(), *asm.sources.values(),
             *asm.fluxes.values()]
    if any(np.any(np.asarray(load) != 0.0) for load in loads):
        return True
    offsets, sizes = [], [0.0]
    for (field, nodes), value in dirichlet.items():
        value = np.broadcast_to(np.asarray(value, dtype=float), (len(nodes),))
        if field == asm.phi:
            offsets.append(value)
            sizes.append(float(np.max(np.abs(value))))
        elif asm.solid is not None and field == asm.solid:
            nodes = np.asarray(nodes)
            for _name, tris, pe in asm.porous:
                inside = np.isin(nodes, asm.geo.tris[tris])
                if inside.any():
                    U = _equilibrium(pe.reaction)
                    offsets.append(value[inside] - U)
                    sizes += [float(np.max(np.abs(value[inside]))), abs(U)]
    for rx in asm.electrodes.values():
        if rx.electrode_potential is not None:
            V, U = float(rx.electrode_potential), _equilibrium(rx)
            offsets.append(np.array([V - U]))
            sizes += [abs(V), abs(U)]
    if not offsets:
        return False
    every = np.concatenate([np.ravel(o) for o in offsets])
    return bool(np.ptp(every) > DRIVE_ROUNDING * np.finfo(float).eps * max(sizes))


def _refuse_rounding(excess, rel, driven=True):
    """Raise ElectrochemistryConvergenceError when a porous electrode's solid rows have a floor above
    ROUNDING_REFUSAL times their own scale at an accepted state of a document that drives a current
    (``reason = "rounding"``); a cell with no drive is accepted at its zero current."""
    per = {k: v for k, v in _electrodes(excess).items() if v > ROUNDING_REFUSAL}
    if not per or not driven:
        return
    region = max(per, key=per.get)
    exc = ElectrochemistryConvergenceError(
        f"the rounding floor of {region!r}'s current rows is {per[region]:.2g} times their own scale (above "
        f"{_E(ROUNDING_REFUSAL)}): the potential differences that carry its current are below the rounding of the "
        "potentials, so its currents may be wrong or zero", (rel,))
    exc.reason = "rounding"
    raise exc


def _rounding_warnings(asm, excess, phi, solid):
    """A warning for each current row whose rounding floor is above _rounding_floor.WARN_EXCESS times its own scale:
    a potential difference there is resolved only to about eps |phi| / dphi (the buoyant engines' rule and words).
    For the solid rows the electrode named is the one whose own rows have the largest excess, and its potential
    difference is taken within it (the solids are not one conductor). The resolution is given only when it is
    finite."""
    from ._rounding_floor import WARN_EXCESS
    out = []
    per = _electrodes(excess)
    for name in ("electric_potential", "electrode_potential"):
        value = excess.get(name)
        if value is None or not value > WARN_EXCESS:
            continue
        if name == "electric_potential":
            where, field = "", np.asarray(phi, dtype=float)
        else:
            nodes = {region: np.unique(asm.geo.tris[tris]) for region, tris, _pe in asm.porous}
            region = max(per, key=per.get) if per else next(iter(nodes))
            value = per.get(region, value)
            where, field = f" in {region!r}", np.asarray(solid, dtype=float)[nodes[region]]
        level, spread = float(np.max(np.abs(field))), float(np.ptp(field))
        resolved = np.finfo(float).eps * level / spread if spread > 0 else math.inf
        figure = (f"; a difference is resolved to about eps |phi| / dphi = {resolved:.1e}"
                  if math.isfinite(resolved) else "")
        out.append(f"rounding limits the resolution: {_ROW_WORDS[name]} differences of {spread:.2g} V{where} at a level "
                   f"of {level:.6g} V are below the rounding of its current rows (their floor is {value:.2g} times their "
                   f"own scale){figure}; the currents through it may be wrong or zero ({_MEASURED}). Solve with "
                   "potentials measured from a nearby level where the inputs allow it (an equilibrium potential and "
                   "its collector lowered together)")
    return out


def _at(value, points, name):
    """A number or a callback(points) -> (k,) as a finite (k,) array."""
    if callable(value):
        v = np.asarray(value(points), dtype=float).reshape(-1)
        if v.shape != (len(points),):
            raise ValueError(f"{name}: the callback must return one value per point")
    else:
        v = np.full(len(points), _real(value, name))
    if not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be finite")
    return v


def _nodes_of(geo, tag):
    e, _, _ = geo.edges(tag)
    return np.unique(e)


def _conductivity(geo, value):
    """A positive scalar, or region name -> positive S/m, as a per-triangle array."""
    refuse_text("electrical_conductivity", value)
    if isinstance(value, Mapping):
        for nm, v in value.items():
            refuse_text("electrical_conductivity", v)
            _positive(v, f"electrical_conductivity[{nm!r}]")
        try:
            return np.asarray(geo.mesh.by_region(dict(value)), dtype=float)
        except KeyError as exc:
            raise ValueError(f"electrical_conductivity: {exc.args[0]}") from None
    return _positive(value, "electrical_conductivity")


def _porous_regions(geo, porous_regions, names, species, mode):
    """region name -> (triangle ids, PorousElectrode or PorousMedium)."""
    regions = _mapping(porous_regions, "porous_regions")
    if not regions:
        return {}
    mesh = geo.mesh
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("porous_regions needs a mesh with named regions")
    out = {}
    for name, medium in regions.items():
        if name not in mesh.region_names:
            raise ValueError(f"porous_regions names unknown region {name!r}; the mesh has {mesh.region_names}")
        if isinstance(medium, PorousElectrode):
            _check_reaction(name, medium.reaction, names, species, mode, porous=True)
        elif not isinstance(medium, PorousMedium):
            raise TypeError(f"porous_regions[{name!r}] must be a PorousElectrode or a PorousMedium")
        elif mode == "ohmic":
            raise ValueError(f"porous_regions[{name!r}]: a PorousMedium only scales species transport; in the "
                             "secondary distribution give the region's conductivity in electrical_conductivity")
        out[name] = (np.flatnonzero(mesh.regions == mesh.region_names.index(name)), medium)
    return out


def _refuse_on_fixed_values(geo, potential, bulk, electrodes, current_flux, species_flux, solid_potential):
    """Electrode kinetics and a current on an edge of prescribed electrolyte potential would be dropped, a species flux on a bulk edge too; two
    prescribed potentials on one edge would split its current between two names."""
    edges = lambda tag: geo.edges(tag)[0]
    fixing = tuple(tag for tag, b in bulk.items() if b.electric_potential is not None)
    refuse_shared_edges(edges, "prescribed_electric_potential", tuple(potential), why="its current would be split between them")
    refuse_shared_edges(edges, "prescribed_electrode_potential", tuple(solid_potential), why="its current would be split between them")
    refuse_shared_edges(edges, "bulk", tuple(bulk), why="only one of them would hold there")
    for other_name, others in (("prescribed_electric_potential", tuple(potential)), ("bulk with an electric_potential", fixing)):
        refuse_dropped(edges, "electrodes", tuple(electrodes), other_name, others)
        refuse_dropped(edges, "inward_current_density", tuple(current_flux), other_name, others)
    refuse_dropped(edges, "bulk electric_potential", fixing, "prescribed_electric_potential", tuple(potential))
    refuse_dropped(edges, "inward_species_flux", tuple(species_flux), "bulk", tuple(bulk))


def _refuse_on_fixed_concentrations(geo, prescribed, bulk_values, species_flux):
    """A species flux on an edge where ``prescribed_concentration`` holds that species would be dropped; of two different concentrations of a
    species on one edge, from two tags or from a tag and a bulk, one would be. A single shared node, a corner, is left to the order of the tags."""
    edges = lambda tag: geo.edges(tag)[0]
    keys = {tag: edge_keys(edges(tag)) for tag in {*prescribed, *bulk_values}}
    held = [(f"bulk[{tag!r}]", tag, nm, dict(zip(nodes.tolist(), np.broadcast_to(vals[nm], nodes.shape).tolist())))
            for tag, (nodes, vals, _pot) in bulk_values.items() for nm in vals]
    for tag, per in prescribed.items():
        for nm, value in per.items():
            refuse_dropped(edges, f"inward_species_flux of {nm!r}", tuple(t for t, fluxes in species_flux.items() if nm in fluxes),
                           "prescribed_concentration", (tag,))
            value, where = _real(value, f"prescribed_concentration[{tag!r}][{nm!r}]"), f"prescribed_concentration[{tag!r}]"
            for other, other_tag, other_name, at in held:
                shared = sorted(keys[tag] & keys[other_tag]) if other_name == nm else ()
                if any(at[node] != value for edge in shared for node in edge):
                    raise ValueError(f"{where} and {other} share {len(shared)} mesh edge{'s' * (len(shared) > 1)}, such as the one of nodes "
                                     f"{shared[0]}, and give them different concentrations of {nm!r}. Give each edge one concentration")
            held.append((where, tag, nm, dict.fromkeys(_nodes_of(geo, tag).tolist(), value)))


def _solid_dirichlet(asm, geo, prescribed):
    """Dirichlet entries of the solid potential: the prescribed tags, and 0 off the porous electrodes."""
    out = {}
    if asm.solid is None:
        if prescribed:
            raise ValueError("prescribed_electrode_potential needs a porous electrode")
        return out
    off = np.setdiff1d(np.arange(asm.N), asm.solid_nodes)
    if off.size:
        out[(asm.solid, tuple(off))] = 0.0
    for tag, v in prescribed.items():
        nodes = _nodes_of(geo, tag)
        if not np.all(np.isin(nodes, asm.solid_nodes)):
            raise ValueError(f"prescribed_electrode_potential[{tag!r}]: the tag must lie on a porous electrode")
        out[(asm.solid, tuple(nodes))] = _at(v, geo.nodes[nodes], f"prescribed_electrode_potential[{tag!r}]")
    return out


#: the largest argument of exp in double precision (log of the largest float)
_LARGEST_EXPONENT = float(np.log(np.finfo(float).max))

#: how a steady solve starts each porous electrode's solid potential: "collector" (its collector's prescribed potential,
#: else U plus the electrolyte's start potential, so that it starts at zero overpotential) or "zero" (0 V, the start
#: before 2026-12-23, kept for the tests that compare the two)
_SOLID_START = "collector"


def _solid_start(asm, geo, u0, dirichlet):
    """Set the potentials of the zero-overpotential start in the Newton start ``u0`` (in place).

    A porous electrode whose nodes carry a prescribed solid potential (a current collector) starts at the mean V_k
    of those values. Where no electrolyte potential is given (no prescribed electric potential, no bulk potential),
    the electrolyte starts at the mean over those held electrodes of V_k - U_k, so that one held electrode starts at
    zero overpotential and a common shift of every potential does not move the start away from the solution;
    where one is given, the electrolyte keeps its start. A porous electrode without a collector (its solid set by a
    current, or floating) starts at U plus the mean start potential of the electrolyte over it, so that its start
    overpotential eta = phi_1 - phi - U is zero. A start at 0 V puts an electrode with U far from 0 V far from its
    solution (U = 3.9 V: a singular factorisation)."""
    if _SOLID_START != "zero":
        _zero_overpotential(asm, geo, u0, dirichlet)


def _zero_overpotential(asm, geo, u0, dirichlet):
    """``_solid_start`` whatever the start of the run is; returns u0. What sets an unknown is judged here: far from it one
    huge reaction rate hides every other term in rounding errors."""
    if asm.solid is None:
        return u0
    N = asm.N
    held = [(np.asarray(nodes), np.broadcast_to(np.asarray(value, dtype=float), (len(nodes),)))
            for (field, nodes), value in dirichlet.items() if field == asm.solid]
    regions = []
    for _name, tris, pe in asm.porous:
        nodes = np.unique(geo.tris[tris])
        given = [values[np.isin(at, nodes)] for at, values in held if np.isin(at, nodes).any()]
        regions.append((nodes, _equilibrium(pe.reaction), float(np.mean(np.concatenate(given))) if given else None))
    offsets = [v - U for _nodes, U, v in regions if v is not None]
    if offsets and not any(field == asm.phi for field, _nodes in dirichlet):
        u0[asm.phi * N:(asm.phi + 1) * N] = float(np.mean(offsets))
    phi0 = u0[asm.phi * N:(asm.phi + 1) * N]
    for nodes, U, v in regions:
        u0[asm.solid * N + nodes] = v if v is not None else U + float(np.mean(phi0[nodes]))
    return u0


def _velocity(geo, value, outflow):
    """The nodal P1 velocity (N, 2) or None, and the outflow tags."""
    refuse_text("advection_velocity", value)
    if isinstance(outflow, (str, bytes)):
        raise TypeError("outflow_boundaries must be a sequence of edge tags")
    outflow = tuple(outflow or ())
    for tag in outflow:
        geo.edges(tag)
    if value is None:
        if outflow:
            raise ValueError("outflow_boundaries needs an advection_velocity")
        return None, ()
    N = len(geo.nodes)
    if callable(value):
        u = np.asarray(value(geo.nodes), dtype=float)
    else:
        u = np.array(value, dtype=float)
        if u.shape != (N, 2):
            raise ValueError(f"advection_velocity: nodal values must have shape ({N}, 2), got {u.shape}")
    if u.shape != (N, 2):
        raise ValueError("advection_velocity: the callback must return one (u_x, u_y) per point")
    if not np.all(np.isfinite(u)):
        raise ValueError("advection_velocity must be finite")
    return u, outflow


def _current_sources(value):
    sources = _mapping(value, "current_source_density")
    for phase, g in sources.items():
        if phase not in ("electrolyte", "electrode"):
            raise ValueError("current_source_density keys are 'electrolyte' and 'electrode'")
        if not callable(g):
            raise TypeError(f"current_source_density[{phase!r}] must be a callback(points) -> A/m^3")
    return sources


def solve_secondary_current_distribution(mesh, *, electrical_conductivity, temperature, electrodes=None,
                                         prescribed_electric_potential=None, porous_regions=None,
                                         prescribed_electrode_potential=None, inward_current_density=None,
                                         current_source_density=None):
    """Primary or secondary current distribution in an Ohmic electrolyte, per metre of depth.

    electrical_conductivity: the electrolyte's kappa in S/m, a positive scalar or region name -> S/m (in a porous
    region, the effective conductivity). temperature: T in K (enters f = F/(R T)). electrodes: edge tag ->
    ElectrodeReaction (no reaction orders or stoichiometry: the concentrations are uniform).
    prescribed_electric_potential: edge tag -> the electrolyte potential in V there, a number or callback(points)
    (a primary-distribution electrode, or a reference). porous_regions: region name -> PorousElectrode.
    prescribed_electrode_potential: edge tag -> the solid potential in V on a porous electrode's current collector
    (a number or callback(points)); the solid is insulated elsewhere. inward_current_density: edge tag -> the
    current density entering the electrolyte in A/m^2, a number or callback(points, outward_normals).
    current_source_density: {"electrolyte" or "electrode": callback(points) -> A/m^3}, a volumetric current source
    (div i = s) in the electrolyte or a porous electrode's solid. Other exterior edges are insulated. Returns a
    CurrentDistributionResult. A str for a quantity raises TypeError.
    """
    refuse_text("temperature", temperature)
    potential = _mapping(prescribed_electric_potential, "prescribed_electric_potential")
    solid_potential = _mapping(prescribed_electrode_potential, "prescribed_electrode_potential")
    current_flux = _mapping(inward_current_density, "inward_current_density")
    sources = _current_sources(current_source_density)
    electrodes = dict(electrodes or {})
    geo = _Geometry(mesh)
    kappa = _conductivity(geo, electrical_conductivity)
    T = _positive(temperature, "temperature")
    for tag, rx in electrodes.items():
        _check_reaction(tag, rx, set(), (), "ohmic")
    porous = _porous_regions(geo, porous_regions, set(), (), "ohmic")
    if not potential and not electrodes and not solid_potential:
        raise ValueError("give at least one electrode, prescribed electric potential or prescribed electrode "
                         "potential")
    _refuse_on_fixed_values(geo, potential, {}, electrodes, current_flux, {}, solid_potential)
    asm = _Assembler(geo, (), "ohmic", kappa, T, electrodes, None, None, porous, sources, current_flux)
    dirichlet = {}
    for tag, v in potential.items():
        nodes = _nodes_of(geo, tag)
        dirichlet[(asm.phi, tuple(nodes))] = _at(v, geo.nodes[nodes], f"prescribed_electric_potential[{tag!r}]")
    dirichlet.update(_solid_dirichlet(asm, geo, solid_potential))
    solver = _Solver(asm, dirichlet)
    solver.driven = _drives(asm, dirichlet)
    u0 = np.zeros(asm.fields * asm.N)
    _solid_start(asm, geo, u0, dirichlet)
    solver.refuse_undetermined_parts(_zero_overpotential(asm, geo, u0.copy(), dirichlet))
    u, it, rel = solver.solve(u0)
    return _result(asm, solver, u, it, rel, potential_tags=tuple(potential), solid_tags=tuple(solid_potential))


def solve_tertiary_current_distribution(mesh, *, species, temperature, bulk, electrodes=None,
                                        transport="nernst-planck", electrical_conductivity=None,
                                        prescribed_concentration=None, prescribed_electric_potential=None,
                                        inward_species_flux=None, species_source_density=None,
                                        initial_concentration=None, time=None, porous_regions=None,
                                        prescribed_electrode_potential=None, inward_current_density=None,
                                        current_source_density=None, advection_velocity=None,
                                        outflow_boundaries=None):
    """Tertiary current distribution with dilute species transport, per metre of depth.

    species: sequence of Species (with ``transport="nernst-planck"`` the last one is eliminated by
    electroneutrality, so its charge number must be nonzero). temperature: T in K. bulk: edge tag ->
    ElectrolyteBulk (every species' concentration; with Nernst-Planck the values must be electroneutral to 1e-12;
    the potential is prescribed where given). electrodes: edge tag -> ElectrodeReaction. transport:
    "nernst-planck" (migration and electroneutrality) or "supporting-electrolyte" (diffusion only, with an Ohmic
    potential of conductivity ``electrical_conductivity``, S/m). prescribed_concentration: edge tag -> {species
    name -> mol/m^3} (supporting-electrolyte only). prescribed_electric_potential: edge tag -> V.
    inward_species_flux: edge tag -> {species name -> mol/(m^2 s) entering the electrolyte, a number or
    callback(points, outward_normals)}. species_source_density: species name -> callback(points) -> mol/(m^3 s).
    initial_concentration: species name -> a scalar or (N,) array, the initial state and the Newton start
    (default: the first bulk tag's values). time: None for steady state, or increasing times in s for backward
    Euler from time[0]. porous_regions: region name -> PorousElectrode or PorousMedium (porosity in the storage
    term, the effective-transport factor on every diffusivity; in the supporting-electrolyte mode the region's
    effective conductivity comes from ``electrical_conductivity``, a scalar or region name -> S/m).
    prescribed_electrode_potential, current_source_density: as in solve_secondary_current_distribution (the
    "electrolyte" source and inward_current_density only in the supporting-electrolyte mode).
    advection_velocity: a given velocity u in m/s that carries every species (N_i gains c_i u), a callback(points
    (k, 2)) -> (k, 2) evaluated at the nodes or nodal values (N, 2); either way the P1 interpolant is used, with no
    stabilisation (accuracy is claimed for cell Peclet numbers <= 1; the result reports the largest).
    outflow_boundaries: edge tags where the diffusive and migration flux is zero and the advective flux c u.n
    leaves.

    Returns a CurrentDistributionResult (steady) or a TransientCurrentDistributionResult. A str for a quantity
    raises TypeError.
    """
    for name, value in (("temperature", temperature), ("electrical_conductivity", electrical_conductivity),
                        ("time", time)):
        refuse_text(name, value)
    prescribed_concentration = _mapping(prescribed_concentration, "prescribed_concentration")
    potential = _mapping(prescribed_electric_potential, "prescribed_electric_potential")
    inward_species_flux = _mapping(inward_species_flux, "inward_species_flux")
    species_source_density = _mapping(species_source_density, "species_source_density")
    initial_concentration = _mapping(initial_concentration, "initial_concentration")
    solid_potential = _mapping(prescribed_electrode_potential, "prescribed_electrode_potential")
    current_flux = _mapping(inward_current_density, "inward_current_density")
    sources = _current_sources(current_source_density)
    geo = _Geometry(mesh)
    T = _positive(temperature, "temperature")
    velocity, outflow = _velocity(geo, advection_velocity, outflow_boundaries)
    species = tuple(species)
    if not species or not all(isinstance(s, Species) for s in species):
        raise TypeError("species must be a non-empty sequence of Species")
    names = [s.name for s in species]
    if len(set(names)) != len(names):
        raise ValueError("species names must be unique")
    if transport not in ("nernst-planck", "supporting-electrolyte"):
        raise ValueError("transport must be 'nernst-planck' or 'supporting-electrolyte'")
    if transport == "nernst-planck":
        if species[-1].charge_number == 0:
            raise ValueError("the last species is eliminated by electroneutrality: its charge number must be nonzero")
        if electrical_conductivity is not None:
            raise ValueError("with Nernst-Planck transport the conductivity follows from the concentrations")
        if prescribed_concentration:
            raise ValueError("prescribed_concentration is for the supporting-electrolyte mode; use bulk")
        if current_flux or "electrolyte" in sources:
            raise ValueError("with Nernst-Planck transport the electrolyte current is carried by the species: give "
                             "inward_species_flux or species_source_density")
        kappa = None
    else:
        kappa = _conductivity(geo, electrical_conductivity)
    electrodes = dict(electrodes or {})
    for tag, rx in electrodes.items():
        _check_reaction(tag, rx, set(names), species, transport)
    porous = _porous_regions(geo, porous_regions, set(names), species, transport)
    for group, label in ((inward_species_flux, "inward_species_flux"),):
        for tag, per in group.items():
            for nm in per:
                if nm not in names:
                    raise ValueError(f"{label}[{tag!r}] names unknown species {nm!r}")
    for nm in list(species_source_density) + list(initial_concentration):
        if nm not in names:
            raise ValueError(f"unknown species {nm!r}")
    bulk = dict(bulk or {})
    bulk_values = {}
    for tag, b in bulk.items():
        if not isinstance(b, ElectrolyteBulk):
            raise TypeError(f"bulk[{tag!r}] must be an ElectrolyteBulk")
        if set(b.concentration) != set(names):
            raise ValueError(f"bulk[{tag!r}] must give every species' concentration")
        nodes = _nodes_of(geo, tag)
        vals = {nm: _at(v, geo.nodes[nodes], f"bulk[{tag!r}] {nm}") for nm, v in b.concentration.items()}
        pot = None if b.electric_potential is None else _at(b.electric_potential, geo.nodes[nodes],
                                                            f"bulk[{tag!r}] electric_potential")
        if transport == "nernst-planck":
            q = sum(s.charge_number * vals[s.name] for s in species)
            ref = sum(abs(s.charge_number) * np.abs(vals[s.name]) for s in species)
            if np.any(np.abs(q) > 1e-12 * np.maximum(ref, 1e-300)):
                raise ValueError(f"bulk[{tag!r}] is not electroneutral (max |sum z c| = {np.abs(q).max()})")
        bulk_values[tag] = (nodes, vals, pot)
    _refuse_on_fixed_values(geo, potential, bulk, electrodes, current_flux, inward_species_flux, solid_potential)
    _refuse_on_fixed_concentrations(geo, prescribed_concentration, bulk_values, inward_species_flux)
    asm = _Assembler(geo, species, transport, kappa, T, electrodes, species_source_density, inward_species_flux,
                     porous, sources, current_flux, velocity, outflow)
    N = asm.N
    dirichlet = {}
    for tag, (nodes, vals, pot) in bulk_values.items():
        nodes = tuple(nodes)
        for i in range(asm.unknown_species):
            dirichlet[(i, nodes)] = vals[species[i].name]
        if pot is not None:
            dirichlet[(asm.phi, nodes)] = pot
    for tag, per in prescribed_concentration.items():
        nodes = tuple(_nodes_of(geo, tag))
        for nm, v in per.items():
            if nm not in names:
                raise ValueError(f"prescribed_concentration[{tag!r}] names unknown species {nm!r}")
            dirichlet[(asm.index[nm], nodes)] = _real(v, f"prescribed_concentration[{tag!r}][{nm!r}]")
    for tag, v in potential.items():
        nodes = _nodes_of(geo, tag)
        dirichlet[(asm.phi, tuple(nodes))] = _at(v, geo.nodes[nodes], f"prescribed_electric_potential[{tag!r}]")
    dirichlet.update(_solid_dirichlet(asm, geo, solid_potential))
    solver = _Solver(asm, dirichlet)
    solver.driven = _drives(asm, dirichlet)
    first = next(iter(bulk.values()), None)
    u0 = np.zeros(asm.fields * N)
    for i in range(asm.unknown_species):
        nm = species[i].name
        if nm in initial_concentration:
            u0[i * N:(i + 1) * N] = np.broadcast_to(np.asarray(initial_concentration[nm], dtype=float), (N,))
        elif first is not None:
            u0[i * N:(i + 1) * N] = _at(first.concentration[nm], geo.nodes, f"bulk {nm}")
        else:
            raise ValueError(f"no initial or bulk concentration for {nm}")
    if first is not None and first.electric_potential is not None:
        u0[asm.phi * N:(asm.phi + 1) * N] = _at(first.electric_potential, geo.nodes, "bulk electric_potential")
    ptags = tuple(potential) + tuple(t for t, b in bulk.items() if b.electric_potential is not None)
    btags = tuple(bulk)
    ctags = {tag: tuple(per) for tag, per in prescribed_concentration.items()}
    stags = tuple(solid_potential)
    if time is None:
        _solid_start(asm, geo, u0, dirichlet)
        solver.refuse_undetermined_parts(_zero_overpotential(asm, geo, u0.copy(), dirichlet))
        u, it, rel = solver.solve(u0)
        return _result(asm, solver, u, it, rel, potential_tags=ptags, bulk_tags=btags, conc_tags=ctags,
                       solid_tags=stags)
    times = np.asarray(time, dtype=float)
    if times.ndim != 1 or len(times) < 2 or not np.all(np.diff(times) > 0):
        raise ValueError("time must be an increasing sequence of at least two values")
    # state 0 records the initial concentrations and the start potential (the potential is algebraic)
    c0, p0 = asm.split(u0)
    pe0, div0 = asm.convection_summary()
    s0 = None
    if asm.solid is not None:
        s0 = np.full(N, np.nan)
        s0[asm.solid_nodes] = asm.solid_potential(u0)[asm.solid_nodes]
        s0 = _ro(s0)
    states = [CurrentDistributionResult(
        electric_potential=_ro(p0), electrode_potential=s0,
        concentration=MappingProxyType({sp.name: _ro(c0[i]) for i, sp in enumerate(species)}),
        inward_current_per_depth=MappingProxyType({}), inward_species_rate_per_depth=MappingProxyType({}),
        inward_current_density=MappingProxyType({}), faradaic_current_per_depth=MappingProxyType({}),
        maximum_cell_peclet_number=pe0, volumetric_flow_rate_per_depth=div0, iteration_count=0,
        relative_residual=0.0)]
    u, restarted, first = u0, False, ""
    largest = max(float(np.max(np.abs(c))) for c in c0)
    halved, estimates = [], {}
    reference = times[1] - times[0]  # dt_ref: the first step, then each later judged step (HALVING_GROWTH)
    tags = (ptags, btags, ctags, stags)
    doubtful = False   # the last judged step was doubtful (CONTINUE_ABOVE): the next step is judged too
    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]
        start = u
        prev, _ = asm.split(u)
        prev = [p.copy() for p in prev]
        if k == 1:
            solver.refuse_undetermined_parts(_zero_overpotential(asm, geo, u.copy(), dirichlet), prev, dt)
            (u, it, rel), restarted, first = _first_step(asm, geo, solver, dirichlet, u0, prev, dt)
        else:
            u, it, rel = solver.solve(u, prev, dt)
        _judge_step(asm, u, largest, times[k], restarted and k == 1, first)
        state = _result(asm, solver, u, it, rel, prev, dt, *tags)
        if k == 1:
            judged = True   # the first step always: after a jump at t0 it is the step least likely to be resolved
        else:
            judged = doubtful or dt > HALVING_GROWTH * reference or _fell(asm, solver, prev, u)
        if judged:
            halved.append(k)
            if k > 1:
                reference = dt
            found = {}
            words = _judge_halves(asm, geo, solver, dirichlet, start, prev, dt, state, restarted and k == 1, first,
                                  tags, times[k], k == 1, estimates=found)
            if found:
                estimates[k] = MappingProxyType(dict(found))
            doubtful = bool(words) or max(found.values(), default=0.0) > CONTINUE_ABOVE * STEP_ERROR_THRESHOLD
            if words:
                state = dataclasses.replace(state, warnings=tuple(state.warnings) + (words,))
        states.append(state)
    return TransientCurrentDistributionResult(time=_ro(times), states=tuple(states), first_step_restarted=restarted,
                                              first_attempt=first, first_step_halved=1 in halved,
                                              halved_steps=tuple(halved),
                                              step_error_estimates=MappingProxyType(estimates))


#: an accepted transient step whose smallest concentration is below -NEGATIVE_STEP times the largest initial
#: concentration is clearly negative: the backward-Euler step may have more than one solution, and Newton may have
#: found one that is not physical (a product that speeds up its own reaction: a wrong sign of current)
NEGATIVE_STEP = 1e-3


def _judge_step(asm, u, largest, t, restarted, first):
    """A clearly negative concentration at an accepted step: a NegativeConcentrationStepWarning on an ordinary step, a stop
    (raised, with
    ``first_step_restarted = True`` and ``reason = "negative-concentration"``) on a restarted first step."""
    c, _ = asm.split(u)
    low = [(float(np.min(ci)), sp.name) for ci, sp in zip(c, asm.species)]
    value, name = min(low)
    if not value < -NEGATIVE_STEP * largest:
        return
    if restarted:
        exc = ElectrochemistryConvergenceError(
            f"the restarted first step reached a negative concentration of {name} ({value:.4g} mol/m^3): the "
            "backward-Euler step may have more than one solution, and the restart may have found another one", ())
        exc.first_step_restarted, exc.first_attempt, exc.reason = True, first, "negative-concentration"
        raise exc
    import warnings
    warnings.warn(f"the step to t = {t:.6g} s reached a negative concentration of {name} ({value:.4g} mol/m^3, below "
                  f"-{NEGATIVE_STEP:g} times the largest initial concentration): the step may have several solutions; "
                  "take smaller steps; or a stoichiometric number has the opposite sign, so that a reaction consumes "
                  "a species it should produce: check its sign", NegativeConcentrationStepWarning, stacklevel=3)


#: a later step is also judged against two half steps where a species fell below its start of step by more than
#: HALVING_FALL of it at a free node (the first step is always judged)
HALVING_FALL = 0.5
#: a later step is also judged where it is longer than HALVING_GROWTH times the reference step: the first step, then
#: each later judged step (a judged step vouches for steps down to half its length; a longer one is unchecked)
HALVING_GROWTH = 2.0
#: the full step and its halves disagree where an electrode's currents differ in sign, or by more than this share of
#: the larger (backward Euler's own error over one step is of order dt; the halves differ by about half of it)
HALVING_TOLERANCE = 0.5
#: the registered limit on the true relative error of an electrode's current over a step
STEP_ERROR_LIMIT = 0.05
#: a judged step whose step-doubling estimate of an electrode's current error, 2 |I_full - I_half| / |I_half| (the
#: Richardson estimate of backward Euler, order 1), exceeds STEP_ERROR_THRESHOLD warns: the step does not resolve the
#: current to STEP_ERROR_LIMIT. The threshold was registered to be chosen on development cases (limiting-current and
#: mixed-control steps): 2 %, because the estimate is local and a later judged step also carries error from earlier,
#: unjudged ones (there it was 0.3 to 0.7 times the true error)
STEP_ERROR_THRESHOLD = 0.02
#: a judged step that disagrees, warns, or whose largest estimate is above CONTINUE_ABOVE times STEP_ERROR_THRESHOLD
#: makes the next step judged too, until a judged step is at most that (an error carried from a doubtful step is
#: judged where it is, not only where the growth or the fall rule happens to fire)
CONTINUE_ABOVE = 0.5
#: an electrode whose currents are within HALVING_DEAD_BAND of the largest electrode current is not compared
HALVING_DEAD_BAND = 1e-9
#: nor one whose currents are within HALVING_FLOOR of its own scale: the larger of its exchange current (i0 a times
#: its area, or i0 times its edge length) and the step's storage current (n F / dt times the largest integral of
#: porosity |c_j(t1) - c_j(t0)| over |nu_j|), so that the round-off of a current that is zero is not compared
HALVING_FLOOR = 1e-9


def _fell(asm, solver, c0, u):
    """Whether some species fell below ``c0`` by more than HALVING_FALL of its own largest |c0| at a free node (a node
    where that concentration is not prescribed; the eliminated species is free where no species is prescribed)."""
    N = asm.N
    c1, _ = asm.split(u)
    fixed = [solver.fixed[i * N:(i + 1) * N] for i in range(asm.unknown_species)]
    any_fixed = np.logical_or.reduce(fixed) if fixed else np.zeros(N, dtype=bool)
    for i, (a, b) in enumerate(zip(c0, c1)):
        start = float(np.max(np.abs(a)))
        free = ~fixed[i] if i < asm.unknown_species else ~any_fixed
        if start > 0 and free.any() and float(np.max((a - b)[free])) > HALVING_FALL * start:
            return True
    return False


def _set_current(asm, solver):
    """The porous electrodes none of whose solid nodes has a prescribed solid potential (floating, or a current set
    by a source): their faradaic current is fixed by the problem, so their mean solid potential is compared."""
    N = asm.N
    out = set()
    for name, tris, _pe in asm.porous:
        nodes = np.unique(asm.geo.tris[tris])
        if not solver.fixed[asm.solid * N + nodes].any():
            out.add(name)
    return out


def _mean_solid(asm, state, tris):
    """The area-mean solid potential of a porous electrode at a state."""
    geo = asm.geo
    phi1 = np.asarray(state.electrode_potential, dtype=float)
    area = geo.area[tris]
    return float((area * phi1[geo.tris[tris]].mean(axis=1)).sum() / area.sum())


def _halving_scales(asm, prev, state, dt):
    """Electrode -> max(exchange current, storage current of the step) in A/m (HALVING_FLOOR)."""
    geo = asm.geo
    c1 = {sp.name: np.asarray(state.concentration[sp.name], dtype=float) for sp in asm.species}

    def storage(rx):
        best = 0.0
        for nm, nu in rx.stoichiometry.items():
            if not nu or nm not in asm.index:
                continue
            change = np.abs(c1[nm] - np.asarray(prev[asm.index[nm]], dtype=float))
            moles = float((geo.area * asm.porosity * change[geo.tris].mean(axis=1)).sum())
            best = max(best, rx.electrons * FARADAY_CONSTANT * moles / (abs(nu) * dt))
        return best
    out = {}
    for name, tris, pe in asm.porous:
        exchange = pe.reaction.exchange_current_density * pe.specific_interfacial_area * float(geo.area[tris].sum())
        out[name] = max(exchange, storage(pe.reaction))
    for tag, rx in asm.electrodes.items():
        out[tag] = max(rx.exchange_current_density * float(geo.edges(tag)[1].sum()), storage(rx))
    return out


def _electrode_currents(asm, state):
    """Electrode -> current at a state: porous electrodes' faradaic current, kinetic boundary electrodes' inward
    current."""
    out = {name: float(v) for name, v in state.faradaic_current_per_depth.items()}
    out.update({tag: float(state.inward_current_per_depth[tag]) for tag in asm.electrodes
                if tag in state.inward_current_per_depth})
    return out


def _compare_halves(asm, solver, prev, dt, state, half, estimates=None):
    """The words of the first electrode at which the full step and its halves disagree, else None; ``estimates``
    (a dict, when given) receives each compared electrode's step-doubling estimate (``_estimate``). A porous electrode
    whose current is set is compared by its mean solid potential (more than ln 2/(max alpha f) apart, the C2 factor
    of two in Tafel terms); every other electrode by its current (opposite signs, or apart by more than
    HALVING_TOLERANCE of the larger), outside the relative dead band and the floor of its own scale."""
    full_i, half_i = _electrode_currents(asm, state), _electrode_currents(asm, half)
    floating = _set_current(asm, solver) if asm.porous else set()
    for name, tris, pe in asm.porous:
        if name not in floating:
            continue
        a, b = _mean_solid(asm, state, tris), _mean_solid(asm, half, tris)
        rx = pe.reaction
        tolerance = math.log(2.0) / (max(rx.anodic_transfer_coefficient, rx.cathodic_transfer_coefficient) * asm.f)
        if abs(a - b) > tolerance:
            return f"disagree at {name!r} (mean solid potential {a:.4g} against {b:.4g} V)"
    compared = {name: a for name, a in full_i.items() if name not in floating}
    largest = max([abs(v) for v in (*full_i.values(), *half_i.values())], default=0.0)
    scales = _halving_scales(asm, prev, state, dt)
    words = None
    for name, a in compared.items():
        b = half_i.get(name, 0.0)
        e = _estimate(a, b, largest, scales.get(name, 0.0))
        if estimates is not None and e is not None:
            estimates[name] = e
        if words is None and _currents_disagree(a, b, largest, scales.get(name, 0.0)):
            words = f"disagree at {name!r} ({a:.4g} against {b:.4g} A/m)"
    return words


def _estimate(a, b, largest, scale):
    """The step-doubling estimate of the relative error of a full step's current ``a``, from the current ``b`` of
    the same interval in two half steps: 2 |a - b| / |b| (backward Euler is of order p = 1, so the error of the full
    step is 2^p / (2^p - 1) times the difference), or None inside the dead band or the floor of
    ``_currents_disagree`` (an electrode at rest, or a current that is round-off), or for b = 0."""
    big = max(abs(a), abs(b))
    if big <= max(HALVING_DEAD_BAND * largest, HALVING_FLOOR * scale) or b == 0:
        return None
    return 2.0 * abs(a - b) / abs(b)


def _currents_disagree(a, b, largest, scale):
    """Whether an electrode's full-step current ``a`` and half-step current ``b`` disagree: opposite signs, or apart
    by more than HALVING_TOLERANCE of the larger, unless the larger is within HALVING_DEAD_BAND of ``largest`` (the
    largest |I| of any electrode in either state) or within HALVING_FLOOR of the electrode's own ``scale``."""
    big = max(abs(a), abs(b))
    if big <= max(HALVING_DEAD_BAND * largest, HALVING_FLOOR * scale):
        return False
    return a * b < 0 or abs(a - b) > HALVING_TOLERANCE * big


def _judge_halves(asm, geo, solver, dirichlet, start, prev, dt, state, restarted, first, tags, t, is_first,
                  estimates=None):
    """A step's interval taken again as two half steps from the same start: the first step's first half as the first
    step is solved (with its restart rule), a later step's by plain Newton from the accepted state before it. A
    disagreement (``_compare_halves``), or halves that stop, is a stop on a restarted first step (``reason =
    "step-halving"``) and a UserWarning otherwise; returns the warning's words or ""."""
    import warnings
    try:
        if is_first:
            (u1, _it1, _rel1), _r, _f = _first_step(asm, geo, solver, dirichlet, start, prev, dt / 2)
        else:
            u1, _it1, _rel1 = solver.solve(start, prev, dt / 2)
        mid, _ = asm.split(u1)
        mid = [m.copy() for m in mid]
        u2, it2, rel2 = solver.solve(u1, mid, dt / 2)
        half = _result(asm, solver, u2, it2, rel2, mid, dt / 2, *tags)
        found = _compare_halves(asm, solver, prev, dt, state, half, estimates)
    except (ElectrochemistryConvergenceError, RuntimeError) as exc:
        if not _stopped_step(exc):
            raise
        named = [name for name, _tris, _pe in asm.porous] + list(asm.electrodes)
        found = ("disagree" + (f" at {named[0]!r}" if len(named) == 1 else "")
                 + ": the half steps did not converge")
    if found is None:
        return _estimate_words(estimates, t, is_first)
    if restarted:
        exc = ElectrochemistryConvergenceError(
            f"the restarted first step and the same interval in two half steps {found}: the step does not resolve "
            "the current; it may be too coarse, or have more than one solution", ())
        exc.first_step_restarted, exc.first_attempt, exc.reason = True, first, "step-halving"
        raise exc
    words = (f"the step to t = {t:.6g} s and the same interval in two half steps {found}: the step does not resolve "
             "the current; it may be too coarse, or have more than one solution; take smaller steps throughout, or "
             "refine the steps where the current changes")
    warnings.warn(words, StepHalvesWarning, stacklevel=3)
    return words


def _estimate_words(estimates, t, is_first):
    """The warning of a judged step whose halves agree under the disagreement rule but whose step-doubling estimate
    exceeds STEP_ERROR_LIMIT at some electrode (a UserWarning, and the words returned), else ""."""
    import warnings
    over = {name: e for name, e in (estimates or {}).items() if e > STEP_ERROR_THRESHOLD}
    if not over:
        return ""
    name, e = max(over.items(), key=lambda item: item[1])
    words = (f"the step to t = {t:.6g} s: the step-doubling estimate of the error of the current at {name!r} is "
             f"{100 * e:.3g} % (2 |I - I_half| / |I_half| against the same interval in two half steps; above "
             f"{100 * STEP_ERROR_THRESHOLD:g} %): the step does not resolve the current")
    if is_first:
        words += ("; a first step after a jump (a potential or concentration step at the start) is always wrong by "
                  "about this much, and later steps carry the error until it decays: grade the times, steps growing "
                  "by at most a factor of 1.2 (on a limiting-current cell a factor of 2 left about 13 % and 1.2 about "
                  "3 %), and do not read the first steps' currents; the cells at the electrode must be smaller than "
                  "sqrt(D dt) of the first step, so the first step is no shorter than h^2/D for cells of size h")
    else:
        words += "; take smaller steps here, and later steps carry the error until it decays"
    warnings.warn(words, StepErrorEstimateWarning, stacklevel=3)
    return words


def _stopped_step(exc):
    """Whether ``exc`` is a step that stopped: Newton's own error, or scipy's singular factorisation."""
    return isinstance(exc, ElectrochemistryConvergenceError) or (
        isinstance(exc, RuntimeError) and str(exc) == "Factor is exactly singular")


def _first_step(asm, geo, solver, dirichlet, u0, prev, dt):
    """``((u, iterations, residual), restarted, why the first attempt stopped)`` of the first time step. It is solved
    from ``u0`` (each porous solid at 0 V) as always; only if that stops is it solved once more from ``u0`` with the
    potentials started as a steady solve starts them (``_solid_start``: zero overpotential), the concentrations at
    their initial state. The potentials are algebraic (no double-layer capacitance), so where the step has a single
    solution the start decides only whether Newton reaches it; a restart that reaches clearly negative
    concentrations is refused (``_judge_step``). A second stop is raised as it is, with ``first_step_restarted =
    True`` on the error."""
    try:
        return solver.solve(u0, prev, dt), False, ""
    except (ElectrochemistryConvergenceError, RuntimeError) as first:
        if not _stopped_step(first) or asm.solid is None or _SOLID_START == "zero":
            raise
        start = u0.copy()
        _solid_start(asm, geo, start, dirichlet)
        try:
            return solver.solve(start, prev, dt), True, str(first)
        except (ElectrochemistryConvergenceError, RuntimeError) as second:
            if _stopped_step(second):
                second.first_step_restarted = True
                second.first_attempt = str(first)
            raise
