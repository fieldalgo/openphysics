# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A lithium-ion cell in the porous-electrode (P2D, Doyle-Fuller-Newman) model, at constant current, in SI.

Explicit submodule only (``from galerkin import lithium_ion``). See docs/packages/galerkin/lithium_ion.md.

One cell sandwich in x (negative electrode, separator, positive electrode), per unit electrode area, isothermal, with
one spherical particle per macroscopic node of each electrode:

- solid charge ``d i_s/dx = -a j``, ``i_s = -sigma d phi_s/dx`` (sigma the given effective conductivity);
- electrolyte charge ``d i_e/dx = a j`` (0 in the separator),
  ``i_e = -eps^b kappa(c) d phi_e/dx + (2RT/F) eps^b kappa(c) (1 - t+) chi(c) d ln c/dx``;
- electrolyte mass ``eps dc/dt = d/dx(eps^b D_e(c) dc/dx) + (1 - t+) a j / F``;
- particles ``dc_s/dt = (1/r^2) d/dr(r^2 D_s dc_s/dr)``, ``-D_s dc_s/dr = j/F`` at r = R;
- symmetric Butler-Volmer ``j = 2 j0 sinh(F eta/(2RT))``, ``j0 = k c^1/2 c_ss^1/2 (c_max - c_ss)^1/2``,
  ``eta = phi_s - phi_e - U(c_ss/c_max)``; ``a = 3 eps_s/R``.

x: P1 elements, the flux terms by 3-point Gauss with the laws at the points, consistent electrolyte mass; the
reaction is lumped at the nodes (an interface node takes only its electrode side), so that the charge and lithium
balances hold exactly. r: P1 elements in each particle with the weight r^2 and consistent mass. Time: backward Euler;
the potentials are algebraic, and state 0 holds the potentials solved from the initial concentrations at the applied
current (the consistent start, V(0+)). One monolithic Newton per step with the exact Jacobian and a sparse LU.

Constant-current discharge (I >= 0) and rest only. A lower voltage cut-off ends the run at the located time.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
import math
import warnings as _warnings

import numpy as np
from scipy.sparse import coo_matrix, csc_matrix
from scipy.sparse.linalg import splu

from ._public import ResultSurface, refuse_text
from . import _rounding_floor as _rounding

__all__ = ["FARADAY_CONSTANT", "MOLAR_GAS_CONSTANT", "DEFAULT_RADIAL_ELEMENTS", "ConcentrationLaw", "Electrode",
           "Separator", "Electrolyte", "Cell", "LithiumIonDischargeResult", "LithiumIonConvergenceError",
           "RadialMeshWarning",
           "LithiumIonInputWarning", "VoltageStepWarning", "solve_constant_current_discharge"]

#: exact under the 2019 SI, the values of galerkin.electrochemistry
FARADAY_CONSTANT = 96485.33212
MOLAR_GAS_CONSTANT = 8.314462618

#: radial P1 elements per particle when none are given: the smallest n_r of the radial study whose voltage error is
#: at most 1e-4 V at 60, 600 and 1800 s of the reference discharge (docs, "Radial mesh")
DEFAULT_RADIAL_ELEMENTS = 10

NEWTON_TOLERANCE = 1e-10
NEWTON_TARGET = 1e-13
NEWTON_MAX_ITERATIONS = 50
LINE_SEARCH_HALVINGS = 30

#: a judged step warns when its step-doubling estimate 2 |V_full - V_half| exceeds this (V)
STEP_ESTIMATE_LIMIT = 1e-3
#: the radial voltage estimate above which RadialMeshWarning is given, V (the step estimate's limit)
RADIAL_VOLTAGE_LIMIT = 1e-3
#: a later step is judged when it is longer than this many times the last judged step
JUDGED_GROWTH = 2.0
#: the cut-off search: at most this many secant (Illinois) iterations, ended at |V - V_min| <= CUT_OFF_TOLERANCE
CUT_OFF_ITERATIONS = 20
CUT_OFF_TOLERANCE = 1e-9

#: plausibility bands of the input check (LithiumIonInputWarning); outside, the value is warned, not refused
RADIUS_BAND = (1e-8, 1e-3)
THICKNESS_BAND = (1e-7, 1e-2)
SOLID_DIFFUSIVITY_BAND = (1e-20, 1e-8)
MAXIMUM_CONCENTRATION_BAND = (1e3, 1e5)
ELECTROLYTE_CONCENTRATION_BAND = (10.0, 1e4)
EXCHANGE_RATIO_BAND = (1e-3, 1e3)
C_RATE_BAND = (1e-3, 20.0)

_G = np.array([0.5 - math.sqrt(0.15), 0.5, 0.5 + math.sqrt(0.15)])  # 3-point Gauss on [0, 1]
_GW = np.array([5.0, 8.0, 5.0]) / 18.0
_DISCHARGE_ONLY = "constant-current discharge only (I >= 0) in this version"


class LithiumIonInputWarning(UserWarning):
    """An input outside its plausibility band (a unit slip is likely), a C-rate outside [1e-3, 20], an exchange
    current far from the reaction current, or a requested time beyond what the stoichiometries allow."""


class VoltageStepWarning(UserWarning):
    """A judged time step's step-doubling estimate of its voltage error exceeds STEP_ESTIMATE_LIMIT."""


class RadialMeshWarning(UserWarning):
    """The radial mesh's estimated error of the cell voltage exceeds RADIAL_VOLTAGE_LIMIT."""


class LithiumIonConvergenceError(RuntimeError):
    """A state did not converge. ``reason``: "surface-saturation" (a particle surface reached stoichiometry 0 or 1),
    "electrolyte-depletion" (c_e reached 0), "law" (a law left its range or was not finite) or "newton";
    ``time`` the time of the state; ``history`` the relative residuals."""

    def __init__(self, message, reason, history=()):
        super().__init__(message)
        self.reason = reason
        self.history = tuple(history)
        self.time = None


def _error(message, reason, t, history=()):
    exc = LithiumIonConvergenceError(message, reason, history)
    exc.time = t
    return exc


def _real(value, name):
    refuse_text(name, value)
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a real number")
    v = float(value)
    if not math.isfinite(v):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return v


@dataclass(frozen=True)
class ConcentrationLaw:
    """A property versus electrolyte concentration: a vector callback with its inclusive range in mol/m^3 and an
    optional derivative.

    ``evaluate`` takes a read-only one-dimensional array of concentrations and returns the property (> 0) at each;
    ``derivative`` (optional) returns d property / dc on the same array; without it the derivative is the central
    difference of ``evaluate`` with the step eps^(1/3) max(1 mol/m^3, |c|), one-sided at the ends of the range.
    ``concentration_range`` (min, max), 0 <= min < max. A trial state outside the range is rejected by the line
    search; the initial concentration must lie inside it.
    """
    evaluate: object
    concentration_range: tuple
    derivative: object = None

    def __post_init__(self):
        if not callable(self.evaluate):
            raise ValueError("evaluate must be a deterministic vector callback")
        if self.derivative is not None and not callable(self.derivative):
            raise ValueError("derivative must be None or a deterministic vector callback")
        refuse_text("concentration_range", self.concentration_range)
        try:
            lo, hi = (float(v) for v in self.concentration_range)
        except (TypeError, ValueError):
            raise ValueError("concentration_range must be (min, max) in mol/m^3") from None
        if not (math.isfinite(lo) and math.isfinite(hi) and 0.0 <= lo < hi):
            raise ValueError(f"concentration_range must satisfy 0 <= min < max, got {self.concentration_range!r}")
        object.__setattr__(self, "concentration_range", (lo, hi))


class _Law:
    """A constant or a ConcentrationLaw, evaluated with its derivative."""

    def __init__(self, value, name):
        refuse_text(name, value)
        self.name = name
        if isinstance(value, ConcentrationLaw):
            self.law, self.constant = value, None
        else:
            v = _real(value, name)
            if not v > 0.0:
                raise ValueError(f"{name} must be > 0, got {value!r}")
            self.law, self.constant = None, v

    def outside(self, c):
        if self.law is None:
            return False
        lo, hi = self.law.concentration_range
        return bool(np.any(c < lo) or np.any(c > hi))

    def __call__(self, c):
        """(value, derivative) at the array c; raises _Outside for a non-finite or non-positive value."""
        if self.law is None:
            return np.full(c.shape, self.constant), np.zeros(c.shape)
        flat = np.ascontiguousarray(c, dtype=float).ravel()
        flat.setflags(write=False)
        v = np.asarray(self.law.evaluate(flat), dtype=float)
        if v.shape != flat.shape:
            raise _Outside(f"{self.name} returned shape {v.shape} for {flat.shape} concentrations")
        if not np.all(np.isfinite(v)) or not np.all(v > 0.0):
            raise _Outside(f"{self.name} is not finite and positive at c = {flat[~(np.isfinite(v) & (v > 0))][0]:.6g}")
        if self.law.derivative is not None:
            d = np.asarray(self.law.derivative(flat), dtype=float)
            if d.shape != flat.shape:
                raise _Outside(f"the derivative of {self.name} returned shape {d.shape} for {flat.shape}")
        else:
            lo, hi = self.law.concentration_range
            step = np.finfo(float).eps ** (1.0 / 3.0) * np.maximum(1.0, np.abs(flat))
            up = np.minimum(flat + step, hi)
            down = np.maximum(flat - step, lo)
            up.setflags(write=False)
            down.setflags(write=False)
            d = (np.asarray(self.law.evaluate(up), float) - np.asarray(self.law.evaluate(down), float)) / (up - down)
        if not np.all(np.isfinite(d)):
            raise _Outside(f"the derivative of {self.name} is not finite")
        return v.reshape(c.shape), d.reshape(c.shape)


class _Outside(Exception):
    pass


class _Ocp:
    def __init__(self, value, name):
        if isinstance(value, tuple) and len(value) == 2 and all(callable(v) for v in value):
            self.f, self.df = value
        elif callable(value):
            self.f, self.df = value, None
        else:
            raise TypeError(f"{name} must be a callable U(stoichiometry) -> V, or (U, dU/dstoichiometry)")
        self.name = name

    def __call__(self, th):
        th = np.ascontiguousarray(th, dtype=float)
        ro = th.copy()
        ro.setflags(write=False)
        u = np.asarray(self.f(ro), dtype=float)
        if u.shape != th.shape or not np.all(np.isfinite(u)):
            raise _Outside(f"{self.name} is not finite at the surface stoichiometry")
        if self.df is not None:
            d = np.asarray(self.df(ro), dtype=float)
        else:
            step = np.finfo(float).eps ** (1.0 / 3.0) * np.minimum(th, 1.0 - th)
            up, down = th + step, th - step
            up.setflags(write=False)
            down.setflags(write=False)
            d = (np.asarray(self.f(up), float) - np.asarray(self.f(down), float)) / (2.0 * step)
        if d.shape != th.shape or not np.all(np.isfinite(d)):
            raise _Outside(f"the derivative of {self.name} is not finite at the surface stoichiometry")
        return u, d


@dataclass(frozen=True, kw_only=True)
class Electrode:
    """One porous electrode: thickness (m); particle_radius R (m, a = 3 eps_s / R); porosity eps (the electrolyte
    volume fraction); active_material_volume_fraction eps_s; bruggeman_exponent b (kappa_eff = eps^b kappa,
    D_eff = eps^b D_e); electrical_conductivity, the solid's effective conductivity (S/m, no Bruggeman factor);
    maximum_concentration c_max (mol/m^3); diffusion_coefficient D_s of lithium in the particles (m^2/s);
    intercalation_rate_constant k in (A/m^2)(m^3/mol)^(3/2) (j0 = k c^1/2 c_ss^1/2 (c_max - c_ss)^1/2; a constant in
    m^2.5 mol^-0.5 s^-1 is smaller by F); initial_electrode_stoichiometry theta0 = c_s/c_max at the start;
    open_circuit_potential U(theta) in V, a vector callable on (0, 1), or (U, dU/dtheta)."""
    thickness: float
    particle_radius: float
    porosity: float
    active_material_volume_fraction: float
    bruggeman_exponent: float
    electrical_conductivity: float
    maximum_concentration: float
    diffusion_coefficient: float
    intercalation_rate_constant: float
    initial_electrode_stoichiometry: float
    open_circuit_potential: object

    def __post_init__(self):
        for nm in ("thickness", "particle_radius", "porosity", "active_material_volume_fraction",
                   "bruggeman_exponent", "electrical_conductivity", "maximum_concentration", "diffusion_coefficient",
                   "intercalation_rate_constant", "initial_electrode_stoichiometry"):
            object.__setattr__(self, nm, _real(getattr(self, nm), nm))
        refuse_text("open_circuit_potential", self.open_circuit_potential)


@dataclass(frozen=True, kw_only=True)
class Separator:
    """The separator: thickness (m), porosity and bruggeman_exponent of its electrolyte."""
    thickness: float
    porosity: float
    bruggeman_exponent: float

    def __post_init__(self):
        for nm in ("thickness", "porosity", "bruggeman_exponent"):
            object.__setattr__(self, nm, _real(getattr(self, nm), nm))


@dataclass(frozen=True, kw_only=True)
class Electrolyte:
    """A binary electrolyte in the concentrated-solution form: initial_concentration c_e,0 (mol/m^3, uniform);
    transference_number t+ of the cation (a constant in [0, 1)); diffusion_coefficient D_e (m^2/s),
    electrical_conductivity kappa (S/m) and thermodynamic_factor chi = 1 + d ln f/d ln c, each a positive constant or
    a ConcentrationLaw."""
    initial_concentration: float
    transference_number: float
    diffusion_coefficient: object
    electrical_conductivity: object
    thermodynamic_factor: object

    def __post_init__(self):
        for nm in ("initial_concentration", "transference_number"):
            object.__setattr__(self, nm, _real(getattr(self, nm), nm))
        for nm in ("diffusion_coefficient", "electrical_conductivity", "thermodynamic_factor"):
            refuse_text(nm, getattr(self, nm))


def _check_electrode(e, role):
    def bad(arg, why):
        raise ValueError(f"{role} electrode: {arg} {why}")
    if not 0.0 < e.porosity < 1.0:
        bad("porosity", f"must lie in (0, 1), got {e.porosity!r}")
    if not 0.0 < e.active_material_volume_fraction < 1.0:
        bad("active_material_volume_fraction", f"must lie in (0, 1), got {e.active_material_volume_fraction!r}")
    if e.porosity + e.active_material_volume_fraction > 1.0:
        bad("porosity + active_material_volume_fraction", "must be at most 1")
    for nm in ("thickness", "particle_radius", "electrical_conductivity", "maximum_concentration",
               "diffusion_coefficient", "intercalation_rate_constant"):
        if not getattr(e, nm) > 0.0:
            bad(nm, f"must be > 0, got {getattr(e, nm)!r}")
    if not e.bruggeman_exponent >= 0.0:
        bad("bruggeman_exponent", f"must be >= 0, got {e.bruggeman_exponent!r}")
    if not 0.0 < e.initial_electrode_stoichiometry < 1.0:
        bad("initial_electrode_stoichiometry", f"must lie in (0, 1), got {e.initial_electrode_stoichiometry!r}")


@dataclass(frozen=True, kw_only=True)
class Cell:
    """The cell sandwich: negative_electrode, separator, positive_electrode, electrolyte and the temperature (K)."""
    negative_electrode: Electrode
    separator: Separator
    positive_electrode: Electrode
    electrolyte: Electrolyte
    temperature: float

    def __post_init__(self):
        object.__setattr__(self, "temperature", _real(self.temperature, "temperature"))
        for nm, cls in (("negative_electrode", Electrode), ("positive_electrode", Electrode),
                        ("separator", Separator), ("electrolyte", Electrolyte)):
            if not isinstance(getattr(self, nm), cls):
                raise TypeError(f"{nm} must be a {cls.__name__}")
        _check_electrode(self.negative_electrode, "negative")
        _check_electrode(self.positive_electrode, "positive")
        s = self.separator
        if not 0.0 < s.porosity < 1.0:
            raise ValueError(f"separator: porosity must lie in (0, 1), got {s.porosity!r}")
        if not s.thickness > 0.0:
            raise ValueError(f"separator: thickness must be > 0, got {s.thickness!r}")
        if not s.bruggeman_exponent >= 0.0:
            raise ValueError(f"separator: bruggeman_exponent must be >= 0, got {s.bruggeman_exponent!r}")
        el = self.electrolyte
        if not el.initial_concentration > 0.0:
            raise ValueError(f"electrolyte: initial_concentration must be > 0, got {el.initial_concentration!r}")
        if not 0.0 <= el.transference_number < 1.0:
            raise ValueError(f"electrolyte: transference_number must lie in [0, 1), got {el.transference_number!r}")
        if not self.temperature > 0.0:
            raise ValueError(f"temperature must be > 0, got {self.temperature!r}")


def _ro(a):
    a = np.array(a, dtype=float)
    a.setflags(write=False)
    return a


@dataclass(frozen=True, eq=False)
class LithiumIonDischargeResult(ResultSurface):
    """A constant-current run, per unit electrode area; index 0 of every per-state array is the consistent start.

    time (K,) s; cell_voltage (K,) V = phi_s(L) - phi_s(0); discharged_capacity (K,) C/m^2 = I t;
    termination: "final time", "voltage cut-off", "voltage cut-off at start" or "voltage cut-off within step";
    termination_detail: words on how it ended. node_coordinates (N,) m. Per state (K, N), NaN where a field does not
    exist (the separator for the solid): concentration and electric_potential of the electrolyte; electrode_potential
    phi_s; particle_surface_concentration c_ss; interfacial_current_density j (anodic positive);
    exchange_current_density j0; overpotential eta; open_circuit_potential U(c_ss/c_max). particle_concentration:
    {"negative", "positive"} -> (K, nodes, n_r + 1) mol/m^3 on the radial nodes (index 0 the centre).
    lithium_amount_per_area: {"negative", "positive", "electrolyte", "total"} -> (K,) mol/m^2.
    relative_charge_balance (K,): the largest of |sum_n w a j - I|, |sum_p w a j + I| and |collector current - I|,
    over I (absolute at I = 0). relative_species_balance (K,): the largest change of a lithium inventory minus its
    expected change (the negative solid -I dt/F, the positive +I dt/F, the electrolyte and the total 0), over
    I dt/F, computed from the changes of the unknowns.
    iteration_count and relative_residual (K,) of each state's Newton solve; rounding_floor_excess: row block ->
    the largest excess of the current rows' rounding floor over their own scale. judged_step_index: the indices of
    the states whose steps were also solved as two half steps; voltage_step_error_estimate: their estimates
    2 |V_full - V_half| (V); maximum_voltage_step_error_estimate (0 when none). c_rate: 3600 I / usable_capacity;
    usable_capacity (C/m^2): the charge at which the negative electrode's mean stoichiometry reaches 0 or the
    positive's reaches 1 from the start; limiting_electrode: which. elements, radial_elements, unknown_count.
    radial_concentration_error_estimate: {"negative", "positive"} -> {"surface", "interior"} -> the largest estimated
    |error| of c_s from the radial mesh over the electrode's nodes and the steps (mol/m^3);
    radial_voltage_error_estimate: the largest estimated |error| of the cell voltage from it (V); both None when
    radial_error_estimate is False. warnings: the words of every warning given. Arrays are read-only."""
    time: np.ndarray
    cell_voltage: np.ndarray
    discharged_capacity: np.ndarray
    termination: str
    termination_detail: str
    node_coordinates: np.ndarray
    concentration: np.ndarray
    electric_potential: np.ndarray
    electrode_potential: np.ndarray
    particle_surface_concentration: np.ndarray
    interfacial_current_density: np.ndarray
    exchange_current_density: np.ndarray
    overpotential: np.ndarray
    open_circuit_potential: np.ndarray
    particle_concentration: Mapping
    lithium_amount_per_area: Mapping
    relative_charge_balance: np.ndarray
    relative_species_balance: np.ndarray
    iteration_count: np.ndarray
    relative_residual: np.ndarray
    rounding_floor_excess: Mapping
    judged_step_index: tuple
    voltage_step_error_estimate: np.ndarray
    maximum_voltage_step_error_estimate: float
    c_rate: float
    usable_capacity: float
    limiting_electrode: str
    elements: tuple
    radial_elements: tuple
    unknown_count: int
    radial_concentration_error_estimate: Mapping = None
    radial_voltage_error_estimate: float = None
    warnings: tuple = ()

    BASIS = "3d"
    UNITS = MappingProxyType({
        "time": "s", "cell_voltage": "V", "discharged_capacity": "C/m^2", "node_coordinates": "m",
        "concentration": "mol/m^3", "electric_potential": "V", "electrode_potential": "V",
        "particle_surface_concentration": "mol/m^3", "interfacial_current_density": "A/m^2",
        "exchange_current_density": "A/m^2", "overpotential": "V", "open_circuit_potential": "V",
        "particle_concentration": "mol/m^3", "lithium_amount_per_area": "mol/m^2", "relative_charge_balance": "1",
        "relative_species_balance": "1", "iteration_count": "1", "relative_residual": "1",
        "rounding_floor_excess": "1", "voltage_step_error_estimate": "V",
        "maximum_voltage_step_error_estimate": "V", "c_rate": "1", "usable_capacity": "C/m^2",
        "radial_concentration_error_estimate": "mol/m^3", "radial_voltage_error_estimate": "V"})

    def _region_nodes(self, which):
        nn, ns, _ = self.elements
        return np.arange(nn + 1) if which == "negative" else np.arange(nn + ns, self.node_coordinates.size)

    def summary(self):
        """The run in words: termination, C-rate, usable capacity, the start's j0, uniform j and overpotentials per
        electrode, and the largest step estimate."""
        lines = [f"termination: {self.termination} at t = {self.time[-1]:.6g} s, V = {self.cell_voltage[-1]:.6f} V"
                 + (f" ({self.termination_detail})" if self.termination_detail else ""),
                 f"V(0+) = {self.cell_voltage[0]:.7f} V; C-rate {self.c_rate:.4g} (usable capacity "
                 f"{self.usable_capacity:.6g} C/m^2 = {self.usable_capacity / 3600.0:.6g} Ah/m^2, limited by the "
                 f"{self.limiting_electrode} electrode)"]
        for which in ("negative", "positive"):
            n = self._region_nodes(which)
            j0 = self.exchange_current_density[0, n]
            eta = self.overpotential[0, n]
            lines.append(f"{which} at t = 0: j0 = {j0.min():.4g} to {j0.max():.4g} A/m^2, eta = {eta.min() * 1e3:.4g} "
                         f"to {eta.max() * 1e3:.4g} mV (mean {eta.mean() * 1e3:.4g} mV)")
        lines.append(f"largest step estimate: {self.maximum_voltage_step_error_estimate * 1e3:.3g} mV over "
                     f"{len(self.judged_step_index)} judged steps")
        if self.radial_voltage_error_estimate is not None:
            c = self.radial_concentration_error_estimate
            lines.append(f"radial estimate (radial_elements {self.radial_elements}): voltage "
                         f"{self.radial_voltage_error_estimate * 1e3:.3g} mV; particle concentration, surface and "
                         f"inside: negative {c['negative']['surface']:.3g} and {c['negative']['interior']:.3g}, "
                         f"positive {c['positive']['surface']:.3g} and {c['positive']['interior']:.3g} mol/m^3")
        return "\n".join(lines)


# -- the discrete cell -----------------------------------------------------------------------------------------------
# Small private functions hold the model's factors, so that a test can change one of them (a fault injection) and
# see which check catches it.

def _bruggeman(eps, b):
    """The effective-transport factor eps^b of the electrolyte."""
    return eps ** b


def _solid_conductivity(electrode, eps, b):
    """The solid's conductivity: given as effective, no Bruggeman factor."""
    return electrode.electrical_conductivity


def _specific_area(electrode):
    """a = 3 eps_s / R (1/m)."""
    return 3.0 * electrode.active_material_volume_fraction / electrode.particle_radius


def _mesh_radius(radius):
    """The particle radius of the radial mesh."""
    return radius


def _mass_source_factor(tplus):
    """The share of the reaction that enters the electrolyte's mass balance: 1 - t+."""
    return 1.0 - tplus


def _diffusion_potential_factor(rt_over_f, tplus):
    """(2RT/F)(1 - t+) of the diffusion potential."""
    return 2.0 * rt_over_f * (1.0 - tplus)


def _storage_porosity(eps):
    """The factor of the electrolyte's storage term."""
    return eps


def _initial_electrolyte_deviation(x):
    """c_e(x, 0) - c_e,0 (zero: the uniform rest state; the relaxation check sets a cosine mode here)."""
    return np.zeros_like(x)


#: eta = phi_s - phi_e + _OCP_SIGN U
_OCP_SIGN = -1.0
#: the thermodynamic factor enters the diffusion potential
_ACTIVITY = True
#: the diffusion potential is driven by d ln c/dx (False: dc/dx)
_LOG_GRADIENT = True
#: the radial weight r^_SPHERE of the particle equation (2: spheres)
_SPHERE = 2
#: the particle flux is the node's own j (False: j at the midpoint of the node's right element, left at the end)
_NODAL_PARTICLE_FLUX = True
#: the radial estimate: the auxiliary particle's elements for n_r elements (2 n_r; fewer: the coarse form)
def _radial_auxiliary_elements(nr):
    return 2 * nr


#: the factor of the order-2 Richardson form (c_n - c_2n) for the error of c_n
_RADIAL_RICHARDSON = 4.0 / 3.0
#: the sign of the flux that drives the auxiliary particle
_RADIAL_FLUX_SIGN = 1.0
#: the auxiliary particle's estimate is tracked at every step (False: only at the first judged step)
_RADIAL_EVERY_STEP = True
#: the voltage share is also evaluated at the step nearest t* = (0.2 R/n_r)^2 / D_s of each electrode
_RADIAL_SHARE_AT_T_STAR = True
#: the auxiliary particle's concentrations replace the solution's (a fault: the estimate must not feed back)
_RADIAL_FEEDBACK = False


def _radial_ocp_slope(disc, p, theta):
    """dU/dtheta of electrode ``p`` at theta, as used in the radial voltage share."""
    return p["ocp"](theta)[1]


def _particle_matrices(n):
    """Mass and stiffness on rho in [0, 1] with weight rho^2, n uniform P1 elements (3-point Gauss: exact)."""
    nodes = np.linspace(0.0, 1.0, n + 1)
    M = np.zeros((n + 1, n + 1))
    K = np.zeros((n + 1, n + 1))
    for m in range(n):
        a, b = nodes[m], nodes[m + 1]
        h = b - a
        rho = a + h * _G
        phi = np.vstack([1.0 - _G, _G])
        w = _GW * h * rho ** _SPHERE
        M[m:m + 2, m:m + 2] += (phi * w) @ phi.T
        k = float(np.sum(w)) / h ** 2
        K[m:m + 2, m:m + 2] += k * np.array([[1.0, -1.0], [-1.0, 1.0]])
    return nodes, M, K


_DEFAULT_OCP_SLOPE = _radial_ocp_slope


def _interpolation(src, dst):
    """The matrix of piecewise-linear interpolation from nodes ``src`` to points ``dst`` (both increasing in [0, 1])."""
    P = np.zeros((dst.size, src.size))
    for i, r in enumerate(dst):
        k = min(max(int(np.searchsorted(src, r, side="right")) - 1, 0), src.size - 2)
        w = (r - src[k]) / (src[k + 1] - src[k])
        P[i, k], P[i, k + 1] = 1.0 - w, w
    return P


def _auxiliary_particle_matrices(n):
    """The auxiliary particle's matrices (the solution's own scheme)."""
    return _particle_matrices(n)


def _particle_steps(radial_elements, radius, diffusivity, initial_concentration, flux, times):
    """One particle alone with a constant surface flux q = j/F (mol/(m^2 s)), by the engine's radial matrices and
    rows (3 [M dc/dt + (D/R^2) K c] + 3 q/R e_surface) and backward Euler: (surface (K,), volume mean (K,),
    profiles (K, n + 1))."""
    _, M, K = _particle_matrices(radial_elements)
    radius = _mesh_radius(radius)
    M3, K3 = 3.0 * M, 3.0 * diffusivity / radius ** 2 * K
    c = np.full(radial_elements + 1, float(initial_concentration))
    load = np.zeros(radial_elements + 1)
    load[-1] = 3.0 * flux / radius
    out = [c.copy()]
    times = np.asarray(times, float)
    for dt in np.diff(times):
        c = np.linalg.solve(M3 / dt + K3, M3 @ c / dt - load)
        out.append(c.copy())
    prof = np.array(out)
    return prof[:, -1], prof @ (3.0 * M.sum(axis=0)), prof


class _Discrete:
    def __init__(self, cell, elements, radial):
        self.cell = cell
        neg, sep, pos, el = cell.negative_electrode, cell.separator, cell.positive_electrode, cell.electrolyte
        nn, ns, nps = elements
        self.elements = (nn, ns, nps)
        xs = [np.linspace(0.0, neg.thickness, nn + 1),
              neg.thickness + np.linspace(0.0, sep.thickness, ns + 1)[1:],
              neg.thickness + sep.thickness + np.linspace(0.0, pos.thickness, nps + 1)[1:]]
        self.x = np.concatenate(xs)
        self.Nx = N = self.x.size
        self.ea = np.arange(N - 1)
        self.eb = self.ea + 1
        self.h = np.diff(self.x)
        region = np.concatenate([np.zeros(nn, int), np.ones(ns, int), np.full(nps, 2)])
        eps = np.array([neg.porosity, sep.porosity, pos.porosity])
        brug = np.array([neg.bruggeman_exponent, sep.bruggeman_exponent, pos.bruggeman_exponent])
        self.eps = _storage_porosity(eps)[region]
        self.epsb = _bruggeman(eps, brug)[region]
        self.F, self.T = FARADAY_CONSTANT, cell.temperature
        self.f = FARADAY_CONSTANT / (MOLAR_GAS_CONSTANT * cell.temperature)
        self.tplus = el.transference_number
        self.beta = _diffusion_potential_factor(MOLAR_GAS_CONSTANT * cell.temperature / FARADAY_CONSTANT,
                                                el.transference_number)
        self.source = _mass_source_factor(el.transference_number)
        self.ocp_sign, self.activity, self.log_gradient = _OCP_SIGN, _ACTIVITY, _LOG_GRADIENT
        self.nodal_flux = _NODAL_PARTICLE_FLUX
        self.D = _Law(el.diffusion_coefficient, "electrolyte diffusion_coefficient")
        self.kappa = _Law(el.electrical_conductivity, "electrolyte electrical_conductivity")
        self.chi = _Law(el.thermodynamic_factor, "electrolyte thermodynamic_factor")
        self.ce0 = el.initial_concentration
        # electrodes: node sets, trapezoid weights of their own elements, per-node parameters
        self.parts = []
        gnodes = [np.arange(0, nn + 1), np.arange(nn + ns, N)]
        Ne = 0
        for which, e, g, nel, nr, ie in (("negative", neg, gnodes[0], nn, radial[0], 0),
                                         ("positive", pos, gnodes[1], nps, radial[1], 2)):
            hh = e.thickness / nel
            w = np.full(g.size, hh)
            w[0] = w[-1] = 0.5 * hh
            rho, M, K = _particle_matrices(nr)
            rm = _mesh_radius(e.particle_radius)
            part = dict(name=which, e=e, g=g, w=w, h=hh, nel=nel, nr=nr, a=_specific_area(e),
                        cmax=e.maximum_concentration, k=e.intercalation_rate_constant, R=rm,
                        sigma=_solid_conductivity(e, eps[ie], brug[ie]), epss=e.active_material_volume_fraction,
                        ocp=_Ocp(e.open_circuit_potential, f"{which} electrode open_circuit_potential"),
                        M3=3.0 * M, K3=3.0 * e.diffusion_coefficient / rm ** 2 * K,
                        Mvol=3.0 * M.sum(axis=0), e0=Ne)
            P = np.zeros((g.size, g.size))
            for m in range(g.size):            # j at the midpoint of the node's right element (left at the end)
                e0 = min(m, g.size - 2)
                P[m, e0:e0 + 2] = 0.5
            part["midpoint"] = P
            Ne += g.size
            self.parts.append(part)
        self.Ne = Ne
        self.offset = (self.parts[1]["ocp"](np.array([pos.initial_electrode_stoichiometry]))[0][0]
                       - self.parts[0]["ocp"](np.array([neg.initial_electrode_stoichiometry]))[0][0])
        base = 2 * N + Ne
        for p in self.parts:
            p["ps"] = 2 * N + p["e0"] + np.arange(p["g"].size)
            p["off"] = 0.0 if p["name"] == "negative" else self.offset
            p["cs0"] = base
            base += p["g"].size * (p["nr"] + 1)
            p["cs"] = np.arange(p["cs0"], base).reshape(p["g"].size, p["nr"] + 1)
        self.n = base
        self.blocks = {"electrolyte concentration": np.arange(N), "electrolyte potential": np.arange(N, 2 * N),
                       "solid potential": np.arange(2 * N, 2 * N + Ne)}
        for p in self.parts:
            self.blocks[f"{p['name']} particles"] = p["cs"].ravel()
        # the concentration unknowns are deviations from the initial state, so that a small step's change is not
        # lost in the rounding of the absolute concentration (the lithium balances of 1 ms steps)
        self.base = np.zeros(self.n)
        self.base[:N] = self.ce0
        for p in self.parts:
            p["c0"] = p["e"].initial_electrode_stoichiometry * p["cmax"]
            self.base[p["cs"]] = p["c0"]
        self._particle_pattern()
        self.cache = {}
        self._entries = {}

    def _particle_pattern(self):
        for p in self.parts:
            m = p["nr"] + 1
            ii, jj = np.nonzero(np.abs(p["M3"]) + np.abs(p["K3"]) > 0)
            rows = (p["cs"][:, ii]).ravel()
            cols = (p["cs"][:, jj]).ravel()
            p["pat"] = (rows, cols, ii, jj)

    def initial(self):
        """The start's unknowns (concentrations as deviations, 0) with the zero-overpotential potentials."""
        u = np.zeros(self.n)
        neg = self.parts[0]
        un = neg["ocp"](np.array([neg["e"].initial_electrode_stoichiometry]))[0][0]
        u[self.Nx:2 * self.Nx] = -un
        return u

    def voltage(self, u):
        return float(u[self.parts[1]["ps"][-1]] + self.offset - u[self.parts[0]["ps"][0]])

    # -- validity of a trial state --------------------------------------------------------------------------------
    def outside(self, u):
        """None, or (reason, words) for a trial outside the physical range (rejected without assembly)."""
        c = u[:self.Nx] + self.ce0
        if not np.all(np.isfinite(u)):
            return "newton", "a non-finite iterate"
        if np.any(c <= 0.0):
            i = int(np.argmin(c))
            return "electrolyte-depletion", f"the electrolyte concentration reached 0 at x = {self.x[i]:.6g} m"
        for p in self.parts:
            cs = u[p["cs"][:, -1]] + p["c0"]
            th = cs / p["cmax"]
            if np.any(th <= 0.0) or np.any(th >= 1.0):
                i = int(np.argmin(np.minimum(th, 1.0 - th)))
                end = "0 (the electrode is empty there)" if th[i] <= 0.5 else "1 (the electrode is full there)"
                return ("surface-saturation", f"the {p['name']} electrode's particle surface stoichiometry reached "
                        f"{end} at x = {self.x[p['g'][i]]:.6g} m")
        cg = c[self.ea, None] * (1.0 - _G) + c[self.eb, None] * _G
        for law in (self.D, self.kappa, self.chi):
            if law.outside(cg) or law.outside(c):
                return "law", f"the {law.name} left its concentration range"
        return None

    # -- residual and Jacobian ------------------------------------------------------------------------------------
    def reaction(self, u, p):
        """Per electrode node: j, j0, eta, U and the derivatives of j by (c_e, phi_e, phi_s, c_ss)."""
        g = p["g"]
        ce = u[g] + self.ce0
        pe = u[self.Nx + g]
        ps = u[p["ps"]] + p["off"]
        cs = u[p["cs"][:, -1]] + p["c0"]
        th = cs / p["cmax"]
        U, dU = p["ocp"](th)
        eta = ps - pe + self.ocp_sign * U
        # a line-search trial far from the solution may overflow: its residual is then not finite and it is halved
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            s = np.sqrt(ce * cs * (p["cmax"] - cs))
            j0 = p["k"] * s
            x = 0.5 * self.f * eta
            sh, chh = np.sinh(x), np.cosh(x)
            j = 2.0 * j0 * sh
            deta = j0 * self.f * chh
            dce = sh * j0 / ce
            dcs = sh * j0 * (1.0 / cs - 1.0 / (p["cmax"] - cs)) + self.ocp_sign * deta * dU / p["cmax"]
        return j, j0, eta, U, (dce, -deta, deta, dcs)

    def assemble(self, u, prev, dt, current, jacobian=True):
        N = self.Nx
        R = np.zeros(self.n)
        A = np.zeros(self.n)
        B = np.zeros(self.n)   # the same terms at the absolute level of the unknowns: their rounding floor
        rows, cols, vals = [], [], []
        # the Jacobian's entries come in the same order every time: their rows and columns are kept from the first
        # assembly of each kind (with or without storage) and only the values are gathered after it
        known = self._entries.get(dt is None) if jacobian else None

        def add(r, c, v):
            if known is None:
                rows.append(np.asarray(r).ravel())
                cols.append(np.asarray(c).ravel())
            vals.append(np.ravel(v))

        cd, phi = u[:N], u[N:2 * N]          # cd: the deviation from the initial concentration
        c = cd + self.ce0
        ea, eb, h = self.ea, self.eb, self.h
        ca, cb = c[ea], c[eb]
        cg = ca[:, None] * (1.0 - _G) + cb[:, None] * _G
        dc = (cd[eb] - cd[ea]) / h
        D, dD = self.D(cg)
        kap, dkap = self.kappa(cg)
        chi, dchi = self.chi(cg)
        if not self.activity:
            chi, dchi = np.ones_like(chi), np.zeros_like(dchi)
        # diffusion
        epsb = self.epsb
        sD = D @ _GW
        Q = epsb * dc * sD
        dQa = epsb * (((dD * (1.0 - _G)) @ _GW) * dc - sD / h)
        dQb = epsb * (((dD * _G) @ _GW) * dc + sD / h)
        R[ea] -= Q
        R[eb] += Q
        A[ea] += np.abs(Q)
        A[eb] += np.abs(Q)
        bq = epsb * sD * (np.abs(cd[ea]) + np.abs(cd[eb])) / h
        B[ea] += bq
        B[eb] += bq
        if jacobian:
            add(ea, ea, -dQa); add(ea, eb, -dQb); add(eb, ea, dQa); add(eb, eb, dQb)
        # storage (consistent mass)
        if dt is not None:
            m = self.eps * h / 6.0 / dt
            d = cd - prev[:N]
            ra = m * (2.0 * d[ea] + d[eb])
            rb = m * (d[ea] + 2.0 * d[eb])
            R[ea] += ra
            R[eb] += rb
            A[ea] += np.abs(ra)
            A[eb] += np.abs(rb)
            bm = 3.0 * m * (np.abs(cd[ea]) + np.abs(cd[eb]) + np.abs(prev[ea]) + np.abs(prev[eb]))
            B[ea] += bm
            B[eb] += bm
            if jacobian:
                add(ea, ea, 2.0 * m); add(ea, eb, m); add(eb, ea, m); add(eb, eb, 2.0 * m)
        # electrolyte current
        dphi = (phi[eb] - phi[ea]) / h
        if self.log_gradient:
            G = kap * chi / cg
            dG = (dkap * chi + kap * dchi) / cg - kap * chi / cg ** 2
        else:
            G = kap * chi
            dG = dkap * chi + kap * dchi
        ohm = -epsb * (kap @ _GW) * dphi
        dif = self.beta * epsb * (G @ _GW) * dc
        Ie = ohm + dif
        pa, pb = N + ea, N + eb
        R[pa] -= Ie
        R[pb] += Ie
        t = np.abs(ohm) + np.abs(dif)
        A[pa] += t
        A[pb] += t
        bp = epsb * ((kap @ _GW) * (np.abs(phi[ea]) + np.abs(phi[eb]))
                     + self.beta * (G @ _GW) * (np.abs(cd[ea]) + np.abs(cd[eb]))) / h
        B[pa] += bp
        B[pb] += bp
        if jacobian:
            dpa = epsb * (kap @ _GW) / h
            dca = (-epsb * ((dkap * (1.0 - _G)) @ _GW) * dphi
                   + self.beta * epsb * (((dG * (1.0 - _G)) @ _GW) * dc - (G @ _GW) / h))
            dcb = (-epsb * ((dkap * _G) @ _GW) * dphi
                   + self.beta * epsb * (((dG * _G) @ _GW) * dc + (G @ _GW) / h))
            add(pa, pa, -dpa); add(pa, pb, dpa); add(pb, pa, dpa); add(pb, pb, -dpa)
            add(pa, ea, -dca); add(pa, eb, -dcb); add(pb, ea, dca); add(pb, eb, dcb)
        # solids, reactions, particles
        for p in self.parts:
            ps = p["ps"]
            psi = u[ps]
            k = p["sigma"] / p["h"]
            Is = k * (psi[1:] - psi[:-1])
            a_, b_ = ps[:-1], ps[1:]
            R[a_] -= Is
            R[b_] += Is
            A[a_] += np.abs(Is)
            A[b_] += np.abs(Is)
            bs = k * (np.abs(psi[1:]) + np.abs(psi[:-1]))
            B[a_] += bs
            B[b_] += bs
            if jacobian:
                add(a_, a_, np.full(Is.size, k)); add(a_, b_, np.full(Is.size, -k))
                add(b_, a_, np.full(Is.size, -k)); add(b_, b_, np.full(Is.size, k))
            if p["name"] == "positive":
                R[ps[-1]] += current
                A[ps[-1]] += abs(current)
            j, _j0, _eta, Uo, dj = self.reaction(u, p)
            aw = p["a"] * p["w"]
            g = p["g"]
            surf = p["cs"][:, -1]
            weights = ((g, -self.source * aw / self.F), (N + g, aw), (ps, aw))
            # the rounding of eta (potentials at their absolute level, U of a few volts) times dj/deta
            level = np.abs(dj[2]) * (np.abs(u[ps] + p["off"]) + np.abs(u[N + g]) + np.abs(Uo))
            for r, wgt in weights:
                R[r] += wgt * j
                A[r] += np.abs(wgt * j)
                B[r] += np.abs(wgt) * (np.abs(j) + level)
            if jacobian:
                cols_ = (g, N + g, ps, surf)
                for r, wgt in weights:
                    for cc, d in zip(cols_, dj):
                        add(r, cc, wgt * d)
            # the particles' surface flux -D dc/dr = j/F, in the rows 3 [M dc/dt + (D/R^2) K c] + 3 j/(F R)
            fs = 3.0 / (self.F * p["R"])
            if self.nodal_flux:
                R[surf] += fs * j
                A[surf] += np.abs(fs * j)
                B[surf] += fs * (np.abs(j) + level)
                if jacobian:
                    for cc, d in zip(cols_, dj):
                        add(surf, cc, fs * d)
            else:
                P = p["midpoint"]
                R[surf] += fs * (P @ j)
                A[surf] += np.abs(fs * (P @ j))
                B[surf] += fs * (P @ (np.abs(j) + level))
                if jacobian:
                    ri, ci = np.nonzero(P)
                    for cc, d in zip(cols_, dj):
                        add(surf[ri], cc[ci], fs * P[ri, ci] * d[ci])
            C = u[p["cs"]]
            Kc = C @ p["K3"].T
            R[p["cs"]] += Kc
            # term sizes of the radial stiffness element by element
            nr = p["nr"]
            kel = -p["K3"][np.arange(nr), np.arange(1, nr + 1)]
            q = np.abs(kel * (C[:, 1:] - C[:, :-1]))
            Ak = np.zeros_like(C)
            Ak[:, :-1] += q
            Ak[:, 1:] += q
            A[p["cs"]] += Ak
            B[p["cs"]] += np.abs(C) @ np.abs(p["K3"]).T
            rr, cc, ii, jj = p["pat"]
            if dt is not None:
                dC = C - prev[p["cs"]]
                Mc = dC @ p["M3"].T / dt
                R[p["cs"]] += Mc
                A[p["cs"]] += np.abs(dC) @ np.abs(p["M3"]).T / dt
                B[p["cs"]] += (np.abs(C) + np.abs(prev[p["cs"]])) @ np.abs(p["M3"]).T / dt
                if jacobian:
                    add(rr, cc, np.tile(p["M3"][ii, jj] / dt + p["K3"][ii, jj], g.size))
            elif jacobian:
                add(rr, cc, np.tile(p["K3"][ii, jj], g.size))
        if not jacobian:
            return R, A, B, None
        v = np.concatenate(vals).astype(float, copy=False)
        if known is None:
            known = self._entries[dt is None] = (np.concatenate(rows), np.concatenate(cols))
        return R, A, B, (known[0], known[1], v)


class _Pattern:
    """The Jacobian's fixed sparsity (the assembly emits its entries in the same order every time) in CSC form, with
    every diagonal entry present, so that a matrix is one bincount; a fixed unknown's row becomes the identity row."""

    def __init__(self, r, c, n):
        diag = np.arange(n)
        keys = np.concatenate([c, diag]) * n + np.concatenate([r, diag])
        uniq, inv = np.unique(keys, return_inverse=True)
        self.n, self.size, self.count = n, uniq.size, r.size
        self.inv = inv[:r.size]
        self.rows = uniq % n
        cols = uniq // n
        self.indptr = np.concatenate([[0], np.cumsum(np.bincount(cols, minlength=n))])
        self.diagonal = inv[r.size:]

    def matrix(self, v, fixed):
        data = np.bincount(self.inv, weights=v, minlength=self.size)
        data[fixed[self.rows]] = 0.0
        data[self.diagonal[fixed]] = 1.0
        return csc_matrix((data, self.rows, self.indptr), shape=(self.n, self.n))


def _matrix(trip, fixed, n, cache=None):
    r, c, v = trip
    if cache is not None:
        p = cache.get("pattern")
        if p is None or p.count != r.size:
            p = cache["pattern"] = _Pattern(r, c, n)
        return p.matrix(v, fixed)
    keep = ~fixed[r]
    fx = np.flatnonzero(fixed)
    r = np.concatenate([r[keep], fx])
    c = np.concatenate([c[keep], fx])
    v = np.concatenate([v[keep], np.ones(fx.size)])
    return coo_matrix((v, (r, c)), shape=(n, n)).tocsc()


class _Newton:
    """Monolithic Newton with the exact Jacobian, a halving line search and acceptance per row block."""

    CURRENT_BLOCKS = ("electrolyte potential", "solid potential")

    def __init__(self, disc):
        self.d = disc
        self.excess = {}
        self._free = {}

    def scales(self, A, B, fixed):
        """Each block's scale: its largest term at the state, at least the rounding floor of the same terms at the
        absolute level of the unknowns (_rounding_floor), so that rounding alone reads at most NEWTON_TOLERANCE /
        FACTOR. The floor's excess over the own scale is recorded for the current rows."""
        out, excess = {}, {}
        for name, free in self.free(fixed).items():
            own = float(A[free].max()) if free.size else 0.0
            if free.size:
                ex = _rounding.floor_excess([own], B[free], NEWTON_TOLERANCE) if own > 0.0 else math.inf
                floor = _rounding.FACTOR * np.finfo(float).eps / NEWTON_TOLERANCE * float(B[free].max())
                out[name] = max(own, floor)
                if name in self.CURRENT_BLOCKS and math.isfinite(ex):
                    excess[name] = ex
            else:
                out[name] = 0.0
        self.last_excess = excess
        return out

    def free(self, fixed):
        """block name -> the indices of its unknowns that are not fixed (kept per fixed mask)."""
        key = fixed.tobytes()
        got = self._free.get(key)
        if got is None:
            got = self._free[key] = {name: idx[~fixed[idx]] for name, idx in self.d.blocks.items()}
        return got

    def measure(self, R, fixed, sc):
        rel, merit = 0.0, 0.0
        for name, free in self.free(fixed).items():
            r = R[free]
            if not r.size:
                continue
            if not np.all(np.isfinite(r)):
                return math.inf, math.inf
            m = float(np.abs(r).max())
            s = sc[name]
            if s > 0.0:
                rel = max(rel, m / s)
                with np.errstate(over="ignore"):
                    merit += float(r @ r) / (s * s)
            elif m > 0.0:
                return math.inf, math.inf
        return rel, merit

    def solve(self, u0, prev, dt, current, fixed, t):
        d = self.d
        u = u0.copy()
        history = []
        best = None
        outside = None
        pending = None          # the accepted trial's assembly, reused as the next iteration's
        for it in range(NEWTON_MAX_ITERATIONS + 1):
            if pending is not None:
                R, A, B, trip = pending
            else:
                try:
                    R, A, B, trip = d.assemble(u, prev, dt, current)
                except _Outside as exc:
                    raise _error(f"at t = {t:.6g} s: {exc}", "law", t, history) from None
            sc = self.scales(A, B, fixed)
            self.excess = self.last_excess
            rel, merit = self.measure(R, fixed, sc)
            history.append(rel)
            if rel <= NEWTON_TOLERANCE and (best is None or rel < best[2]):
                best = (u.copy(), it, rel)
            self.history = history
            if rel <= NEWTON_TARGET:
                return u, it, rel
            if best is not None and len(history) >= 2 and history[-2] <= NEWTON_TOLERANCE and rel > history[-2] / 10:
                return best
            if it == NEWTON_MAX_ITERATIONS:
                break
            # rows scaled by their block's scale: the blocks' units differ by many orders of magnitude
            rs = np.ones(d.n)
            for name, idx in d.blocks.items():
                if sc[name] > 0.0:
                    rs[idx] = 1.0 / sc[name]
            rs[fixed] = 1.0
            r_, c_, v_ = trip
            J = _matrix((r_, c_, v_ * rs[r_]), fixed, d.n, d.cache.setdefault(dt is None, {}))
            rhs = np.where(fixed, 0.0, R * rs)
            try:
                du = -splu(J).solve(rhs)
            except RuntimeError as exc:
                raise _error(f"at t = {t:.6g} s: singular Jacobian ({exc})", "newton", t,
                                                 history) from None
            step = 1.0
            for _ in range(LINE_SEARCH_HALVINGS + 1):
                trial = u + step * du
                why = d.outside(trial)
                if why is not None:
                    outside = why
                    step /= 2.0
                    continue
                try:
                    assembled = d.assemble(trial, prev, dt, current)
                except _Outside as exc:
                    outside = ("law", str(exc))
                    step /= 2.0
                    continue
                _, mt = self.measure(assembled[0], fixed, sc)
                if mt < merit:
                    u, pending = trial, assembled
                    break
                step /= 2.0
            else:
                if best is not None:
                    return best
                self._fail(t, history, outside, f"the line search found no decrease (iteration {it})")
        if best is not None:
            return best
        self._fail(t, history, outside, f"Newton did not reach {NEWTON_TOLERANCE:g} in {NEWTON_MAX_ITERATIONS} "
                   "iterations")

    def _fail(self, t, history, outside, words):
        if outside is None:
            raise _error(f"at t = {t:.6g} s: {words}", "newton", t, history)
        reason, what = outside
        advice = {"surface-saturation": "; take a lower current, or set lower_voltage_cut_off",
                  "electrolyte-depletion": "; the current exceeds what the electrolyte can carry: take a lower "
                                           "current, or set lower_voltage_cut_off",
                  "law": "", "newton": ""}[reason]
        if getattr(self, "cut_off_given", False) and reason != "law":
            advice = ""                 # the run adds the cut-off's words (_Run.march)
        raise _error(f"at t = {t:.6g} s: no state converged: {what}{advice} ({words})", reason,
                                         t, history)


# -- the run ---------------------------------------------------------------------------------------------------------

def _counts(value, name, n):
    refuse_text(name, value)
    if isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_)):
        value = (value,) * n
    try:
        out = tuple(value)
    except TypeError:
        raise TypeError(f"{name} must be an int or a sequence of {n} ints") from None
    if len(out) != n or any(isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, np.integer)) or v < 1
                            for v in out):
        raise ValueError(f"{name} must be {n} positive ints, got {value!r}")
    return tuple(int(v) for v in out)


def _input_warnings(cell, disc, current, t_end):
    words = []
    for role, e in (("negative", cell.negative_electrode), ("positive", cell.positive_electrode)):
        for nm, band, hint in (("particle_radius", RADIUS_BAND, "was it given in um?"),
                               ("thickness", THICKNESS_BAND, "was it given in um or mm?"),
                               ("diffusion_coefficient", SOLID_DIFFUSIVITY_BAND, "was it given in cm^2/s?"),
                               ("maximum_concentration", MAXIMUM_CONCENTRATION_BAND, "was it given in mol/L?")):
            v = getattr(e, nm)
            if not band[0] <= v <= band[1]:
                words.append(f"unit check: the {role} electrode's {nm} {v:g} is outside [{band[0]:g}, {band[1]:g}] "
                             f"in SI; {hint}")
    if not THICKNESS_BAND[0] <= cell.separator.thickness <= THICKNESS_BAND[1]:
        words.append(f"unit check: the separator's thickness {cell.separator.thickness:g} m is outside "
                     f"[{THICKNESS_BAND[0]:g}, {THICKNESS_BAND[1]:g}] m; was it given in um?")
    c0 = cell.electrolyte.initial_concentration
    band = ELECTROLYTE_CONCENTRATION_BAND
    if not band[0] <= c0 <= band[1]:
        words.append(f"unit check: the electrolyte's initial_concentration {c0:g} mol/m^3 is outside "
                     f"[{band[0]:g}, {band[1]:g}] mol/m^3; was it given in mol/L?")
    q, lim = _capacity(cell)
    if current > 0.0:
        rate = 3600.0 * current / q
        if rate > C_RATE_BAND[1]:
            words.append(f"C-rate check: I = {current:g} A/m^2 is {rate:.3g} C (usable capacity {q:.6g} C/m^2): was "
                         "a current in mA/cm^2 read as A/m^2 (a factor 10), or a cell current in A given as A/m^2?")
        elif rate < C_RATE_BAND[0]:
            words.append(f"C-rate check: I = {current:g} A/m^2 is only {rate:.3g} C (usable capacity {q:.6g} "
                         "C/m^2): was the current given in mA/m^2, or as A/cm^2 read as A/m^2?")
        for p in disc.parts:
            e = p["e"]
            th = e.initial_electrode_stoichiometry
            j0 = p["k"] * math.sqrt(c0 * th * p["cmax"] * (1.0 - th) * p["cmax"])
            jbar = current / (p["a"] * e.thickness)
            ratio = j0 / jbar
            if not EXCHANGE_RATIO_BAND[0] <= ratio <= EXCHANGE_RATIO_BAND[1]:
                words.append(f"rate-constant check: the {p['name']} electrode's exchange current density at the start "
                             f"is {j0:.4g} A/m^2, {ratio:.3g} times its uniform reaction current density {jbar:.4g} "
                             "A/m^2 (outside [1e-3, 1e3]): intercalation_rate_constant is in (A/m^2)(m^3/mol)^(3/2); "
                             "one in m^2.5 mol^-0.5 s^-1 must be multiplied by F = 96485.33212 C/mol")
        t_q = q / current
        if t_end > t_q:
            state = "empty" if lim == "negative" else "full"
            words.append(f"time check: the last requested time {t_end:.6g} s exceeds {t_q:.6g} s, at which the "
                         f"{lim} electrode is {state} on average at this current; the run stops before that (by "
                         "surface saturation, or at the voltage cut-off)")
    return words


def _capacity(cell):
    n, p = cell.negative_electrode, cell.positive_electrode
    qn = (FARADAY_CONSTANT * n.active_material_volume_fraction * n.thickness * n.maximum_concentration
          * n.initial_electrode_stoichiometry)
    qp = (FARADAY_CONSTANT * p.active_material_volume_fraction * p.thickness * p.maximum_concentration
          * (1.0 - p.initial_electrode_stoichiometry))
    return (qn, "negative") if qn <= qp else (qp, "positive")


def _check_laws(disc):
    c = np.array([disc.ce0])
    for law in (disc.D, disc.kappa, disc.chi):
        if law.outside(c):
            raise ValueError(f"the {law.name} law's range does not contain the initial concentration {disc.ce0:g}")
        try:
            law(c)
        except _Outside as exc:
            raise ValueError(f"at the initial state: {exc}") from None
    for p in disc.parts:
        try:
            p["ocp"](np.array([p["e"].initial_electrode_stoichiometry]))
        except _Outside as exc:
            raise ValueError(f"at the initial state: {exc}") from None


def solve_constant_current_discharge(cell, *, current_density, time, elements, radial_elements=None,
                                     lower_voltage_cut_off=None, radial_error_estimate=True):
    """Discharge ``cell`` at the constant current density I (A/m^2, >= 0; 0 is rest) over the given times (s,
    increasing; time[0] is the start) by backward Euler, and return a LithiumIonDischargeResult.

    elements: (n_negative, n_separator, n_positive) uniform P1 elements in x. radial_elements: P1 elements per
    particle, an int or (n_negative, n_positive) (None: DEFAULT_RADIAL_ELEMENTS). lower_voltage_cut_off (V, or None):
    the run ends at the first step whose voltage falls below it, re-solved to the located crossing time; if V(0+) is
    already below it the run ends at t = 0; if a judged step's half-step state is below it while its end is not, the
    run ends at the step's start. Judged steps (the first, any longer than twice the last judged one, and the last)
    are also solved as two half steps; an estimate 2 |V_full - V_half| above STEP_ESTIMATE_LIMIT warns
    (VoltageStepWarning). radial_error_estimate (bool): estimate the radial mesh's error by an auxiliary particle on
    2 n_r elements at every electrode node, driven by the accepted states' surface flux (it never changes the
    solution); a voltage estimate above RADIAL_VOLTAGE_LIMIT warns (RadialMeshWarning); the particle concentration's
    estimate, at the surface and inside, is reported. Inputs outside their plausibility bands warn
    (LithiumIonInputWarning).
    """
    if not isinstance(radial_error_estimate, (bool, np.bool_)):
        raise TypeError("radial_error_estimate must be True or False")
    if not isinstance(cell, Cell):
        raise TypeError("cell must be a galerkin.lithium_ion.Cell")
    refuse_text("current_density", current_density)
    refuse_text("time", time)
    refuse_text("lower_voltage_cut_off", lower_voltage_cut_off)
    if callable(current_density) or np.ndim(current_density) != 0:
        raise ValueError(f"{_DISCHARGE_ONLY}: current_density must be one number, not an array or a callable")
    current = _real(current_density, "current_density")
    if current < 0.0:
        raise ValueError(f"{_DISCHARGE_ONLY}: got current_density {current!r}")
    times = np.asarray(time, dtype=float)
    if times.ndim != 1 or times.size < 1 or not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0.0):
        raise ValueError("time must be a 1D array of increasing finite times in s")
    vmin = None if lower_voltage_cut_off is None else _real(lower_voltage_cut_off, "lower_voltage_cut_off")
    elements = _counts(elements, "elements", 3)
    radial = _counts(DEFAULT_RADIAL_ELEMENTS if radial_elements is None else radial_elements, "radial_elements", 2)
    try:
        disc = _Discrete(cell, elements, radial)
    except _Outside as exc:
        raise ValueError(f"at the initial state: {exc}") from None
    _check_laws(disc)
    words = _input_warnings(cell, disc, current, float(times[-1] - times[0]))
    for w in words:
        _warnings.warn(w, LithiumIonInputWarning, stacklevel=2)
    run = _Run(disc, current, vmin)
    run.start(times[0])
    termination, detail = run.march(times)
    estimates = np.array([e for _, e in run.estimates])
    if estimates.size and estimates.max() > STEP_ESTIMATE_LIMIT:
        k = int(np.argmax(estimates > STEP_ESTIMATE_LIMIT))
        idx, est = run.estimates[k]
        first = idx == 1
        text = (f"step estimate: the judged step ending at t = {run.times[idx]:.6g} s has a step-doubling estimate "
                f"2 |V_full - V_half| = {est * 1e3:.3g} mV of its voltage error, above {STEP_ESTIMATE_LIMIT * 1e3:g} "
                f"mV ({int(np.sum(estimates > STEP_ESTIMATE_LIMIT))} of {estimates.size} judged steps); "
                + ("the first step after the current is switched on has the largest error, and later steps carry it "
                   "until it decays: take graded times (a small first step, growing steps)" if first else
                   "take shorter steps there")
                + "; the estimate is local to the judged steps, error carried into the other steps is not estimated")
        words.append(text)
        _warnings.warn(text, VoltageStepWarning, stacklevel=2)
    radial = None
    if radial_error_estimate:
        radial = run.radial_estimate()
        for text in _radial_words(disc, radial):
            words.append(text)
            _warnings.warn(text, RadialMeshWarning, stacklevel=2)
    for name, ex in run.excess.items():
        if ex > _rounding.WARN_EXCESS:
            text = (f"rounding limits the resolution: the {name} rows' rounding floor is {ex:.2g} times their own "
                    "scale; potential differences there are resolved only to about eps |phi| / dphi")
            words.append(text)
            _warnings.warn(text, UserWarning, stacklevel=2)
    return run.result(termination, detail, words, estimates, radial)


def _radial_words(disc, radial):
    """The RadialMeshWarning texts for an estimate (none when it is within its limits)."""
    conc, (dv, tv), parts = radial
    nr = tuple(p["nr"] for p in disc.parts)
    finer = tuple(2 * n for n in nr)
    texts = []
    tail = (f"radial_elements = {nr} (negative, positive); {finer} would take the error to about half (early in the "
            "run) to a quarter (later); the estimate is of the radial error only, with the computed surface flux "
            "taken as exact")
    if dv > RADIAL_VOLTAGE_LIMIT:
        which = max(parts, key=parts.get) if parts else "negative"
        texts.append(f"radial estimate: the cell voltage's error from the particles' radial mesh is estimated at "
                     f"{dv * 1e3:.3g} mV at t = {tv:.6g} s, above {RADIAL_VOLTAGE_LIMIT * 1e3:g} mV, mostly from the "
                     f"{which} electrode ({parts.get(which, dv) * 1e3:.3g} mV alone); {tail}")
    return texts


class _Run:
    def __init__(self, disc, current, vmin):
        self.d = disc
        self.I = current
        self.vmin = vmin
        self.newton = _Newton(disc)
        self.newton.cut_off_given = vmin is not None
        self.states, self.times, self.iters, self.res = [], [], [], []
        self.estimates = []
        self.judged = []
        self.excess = {}
        n = disc.n
        self.fixed_step = np.zeros(n, dtype=bool)
        self.fixed_step[disc.parts[0]["ps"][0]] = True
        self.fixed_start = self.fixed_step.copy()
        self.fixed_start[:disc.Nx] = True
        for p in disc.parts:
            self.fixed_start[p["cs"]] = True

    def _keep_excess(self):
        for k, v in self.newton.excess.items():
            self.excess[k] = max(self.excess.get(k, 0.0), v)

    def start(self, t0):
        u0 = self.d.initial()
        u0[:self.d.Nx] += _initial_electrolyte_deviation(self.d.x)
        u, it, rel = self.newton.solve(u0, None, None, self.I, self.fixed_start, t0)
        self._keep_excess()
        self.states.append(u)
        self.times.append(float(t0))
        self.iters.append(it)
        self.res.append(rel)

    def step(self, prev, dt, t):
        u, it, rel = self.newton.solve(prev, prev, dt, self.I, self.fixed_step, t)
        self._keep_excess()
        return u, it, rel

    def _append(self, u, t, it, rel):
        self.states.append(u)
        self.times.append(float(t))
        self.iters.append(it)
        self.res.append(rel)

    def _halves(self, prev, dt, t0):
        mid, _, _ = self.step(prev, 0.5 * dt, t0 + 0.5 * dt)
        end, _, _ = self.step(mid, 0.5 * dt, t0 + dt)
        return mid, end

    def march(self, times):
        d, vmin = self.d, self.vmin
        if vmin is not None and d.voltage(self.states[0]) < vmin:
            return "voltage cut-off at start", (f"V(0+) = {d.voltage(self.states[0]):.6f} V is below the cut-off "
                                                f"{vmin:g} V; no step was taken")
        last_judged = None
        for k in range(1, times.size):
            t0, t1 = float(times[k - 1]), float(times[k])
            dt = t1 - t0
            prev = self.states[-1]
            try:
                u, it, rel = self.step(prev, dt, t1)
            except LithiumIonConvergenceError as exc:
                raise self._past_cut_off(exc, prev, t0, t1) from None
            V = d.voltage(u)
            if vmin is not None and V < vmin:
                return self._cut_off(prev, t0, dt, u, V)
            judged = last_judged is None or dt > JUDGED_GROWTH * last_judged or k == times.size - 1
            if judged:
                try:
                    mid, end = self._halves(prev, dt, t0)
                except LithiumIonConvergenceError as exc:
                    raise self._past_cut_off(exc, prev, t0, t1) from None
                if vmin is not None and d.voltage(mid) < vmin:
                    return "voltage cut-off within step", (
                        f"the half-step state at t = {t0 + 0.5 * dt:.6g} s has V = {d.voltage(mid):.6f} V below the "
                        f"cut-off {vmin:g} V while the step to {t1:.6g} s ends above it; the run ends at the step's "
                        f"start; the cut-off lies in ({t0:.6g}, {t0 + 0.5 * dt:.6g}) s")
                last_judged = dt
            self._append(u, t1, it, rel)
            if judged:
                self.judged.append(len(self.states) - 1)
                self.estimates.append((len(self.states) - 1, 2.0 * abs(V - d.voltage(end))))
        return "final time", ""

    # -- the radial estimate ------------------------------------------------------------------------------------
    def radial_estimate(self):
        """The radial mesh's error estimate from an auxiliary particle on _radial_auxiliary_elements(n_r) elements
        at every electrode node, driven by the accepted states' surface flux and never fed back (unless
        _RADIAL_FEEDBACK): per electrode the largest |error| of c_s at the surface and inside, and the voltage share
        from the potential and reaction rows at the evaluated steps."""
        d = self.d
        dev = [np.asarray(u) for u in self.states]
        t = np.array(self.times)
        K = len(dev)
        first_judged = self.judged[0] if self.judged else None
        out = {}
        dcs = {p["name"]: np.zeros((K, p["g"].size)) for p in d.parts}
        feed = {}
        for p in d.parts:
            nr = p["nr"]
            na = int(_radial_auxiliary_elements(nr))
            _, Ma, Ka = _auxiliary_particle_matrices(na)
            M3a = 3.0 * Ma
            K3a = 3.0 * p["e"].diffusion_coefficient / p["R"] ** 2 * Ka
            rn, ra = np.linspace(0.0, 1.0, nr + 1), np.linspace(0.0, 1.0, na + 1)
            to_n = _interpolation(ra, rn)      # values on the auxiliary radii -> at the n_r radii
            to_a = _interpolation(rn, ra)
            lu = {}
            fs = 3.0 / (d.F * p["R"]) * _RADIAL_FLUX_SIGN
            Ca = np.zeros((p["g"].size, na + 1))
            best = {"surface": (0.0, 0.0, 0.0), "interior": (0.0, 0.0, 0.0)}   # (|error|, x, t)
            aux = [Ca.copy()]
            for s_ in range(1, K):
                dt = t[s_] - t[s_ - 1]
                j = d.reaction(dev[s_], p)[0]
                flux = j if d.nodal_flux else p["midpoint"] @ j
                rhs = Ca @ M3a.T / dt
                rhs[:, -1] -= fs * flux
                key = round(dt, 12)
                if key not in lu:
                    lu[key] = np.linalg.inv(M3a / dt + K3a)
                Ca = rhs @ lu[key].T
                aux.append(Ca.copy())
                Cn = dev[s_][p["cs"]]
                if na >= nr:      # the finer mesh holds the n_r radii: the Richardson form at those radii
                    err = _RADIAL_RICHARDSON * (Cn - Ca @ to_n.T)
                else:             # the coarse form at the coarser mesh's radii
                    err = (Ca - Cn @ to_a.T) / 3.0
                dcs[p["name"]][s_] = -err[:, -1]
                if not _RADIAL_EVERY_STEP and s_ != first_judged:
                    continue
                for key, block in (("surface", err[:, -1:]), ("interior", err[:, :-1])):
                    k = np.unravel_index(int(np.argmax(np.abs(block))), block.shape)
                    v = float(abs(block[k]))
                    if v > best[key][0]:
                        best[key] = (v, float(d.x[p["g"][k[0]]]), float(t[s_]))
            out[p["name"]] = best
            if _RADIAL_FEEDBACK:
                feed[p["name"]] = [A_ @ to_n.T for A_ in aux]
        if feed:
            for p in d.parts:
                for s_ in range(K):
                    self.states[s_] = np.array(self.states[s_])
                    self.states[s_][p["cs"]] = feed[p["name"]][s_]
        # the voltage share: at the judged steps, the last state and the step nearest t* of each electrode
        steps = set(self.judged) | {K - 1}
        if _RADIAL_SHARE_AT_T_STAR:
            for p in d.parts:
                tstar = (0.2 * p["R"] / p["nr"]) ** 2 / p["e"].diffusion_coefficient
                steps.add(int(1 + np.argmin(np.abs(t[1:] - t[0] - tstar))) if K > 1 else 0)
        if not _RADIAL_EVERY_STEP:
            steps = {first_judged} if first_judged is not None else set()
        steps.discard(0)
        share = (0.0, 0.0, None)
        for s_ in sorted(steps):
            v = abs(self._voltage_share(dev[s_], {k: v[s_] for k, v in dcs.items()}))
            if v > share[0]:
                share = (v, float(t[s_]), s_)
        parts = {}
        if share[2] is not None:      # each electrode's own share at that step, for the warning's words
            for p in d.parts:
                one = {q["name"]: (dcs[q["name"]][share[2]] if q is p else 0.0 * dcs[q["name"]][share[2]])
                       for q in d.parts}
                parts[p["name"]] = abs(self._voltage_share(dev[share[2]], one))
        return out, share[:2], parts

    def _voltage_share(self, u, dcs):
        """dV of the change dcs of the surface concentrations, from the potential and reaction rows with the
        electrolyte concentration and the particle interiors held (one sparse solve)."""
        d = self.d
        N = d.Nx
        _, _, _, (r, c, v) = d.assemble(u, None, None, self.I)
        J = coo_matrix((v, (r, c)), shape=(d.n, d.n)).tocsr()
        fixed = d.parts[0]["ps"][0]
        phi = np.setdiff1d(np.arange(N, 2 * N + d.Ne), [fixed])
        surf, delta = [], []
        for p in d.parts:
            ratio = 1.0
            if _radial_ocp_slope is not _DEFAULT_OCP_SLOPE:     # a fault injection: the slope's share changed
                cs = u[p["cs"][:, -1]] + p["c0"]
                j, j0, eta, U, (_, _, deta, dcs_true) = d.reaction(u, p)
                th = cs / p["cmax"]
                x = 0.5 * d.f * eta
                kin = np.sinh(x) * j0 * (1.0 / cs - 1.0 / (p["cmax"] - cs))
                used = kin + d.ocp_sign * deta * _radial_ocp_slope(d, p, th) / p["cmax"]
                ratio = np.where(dcs_true != 0.0, used / np.where(dcs_true != 0.0, dcs_true, 1.0), 1.0)
            surf.append(p["cs"][:, -1])
            delta.append(dcs[p["name"]] * ratio)
        surf, delta = np.concatenate(surf), np.concatenate(delta)
        rhs = -(J[phi][:, surf] @ delta)
        dphi = splu(csc_matrix(J[phi][:, phi])).solve(rhs)
        full = np.zeros(d.n)
        full[phi] = dphi
        return float(full[d.parts[1]["ps"][-1]] - full[d.parts[0]["ps"][0]])

    def _past_cut_off(self, exc, prev, t0, t1):
        """With a cut-off given, a step that does not converge has most likely run past it: say so."""
        if self.vmin is None or exc.reason == "law":
            return exc
        words = (f"{exc}; lower_voltage_cut_off = {self.vmin:g} V is set and the last converged state, at "
                 f"t = {t0:.6g} s, has V = {self.d.voltage(prev):.6f} V: the voltage probably crossed the cut-off "
                 f"inside the step from {t0:.6g} s to {t1:.6g} s; give shorter steps from "
                 f"{t0:.6g} s")
        return _error(words, exc.reason, exc.time, exc.history)

    def _cut_off(self, prev, t0, dt, u_hi, V_hi):
        d, vmin = self.d, self.vmin
        lo, f_lo = 0.0, d.voltage(prev) - vmin
        hi, f_hi = dt, V_hi - vmin
        best = (hi, u_hi, f_hi, 0, 0.0)
        side = 0
        for _ in range(CUT_OFF_ITERATIONS):
            tau = hi - f_hi * (hi - lo) / (f_hi - f_lo)
            if not lo < tau < hi:
                tau = 0.5 * (lo + hi)
            u, it, rel = self.step(prev, tau, t0 + tau)
            f = d.voltage(u) - vmin
            if abs(f) < abs(best[2]):
                best = (tau, u, f, it, rel)
            if abs(f) <= CUT_OFF_TOLERANCE:
                break
            if f > 0.0:
                lo, f_lo = tau, f
                if side == 1:
                    f_hi *= 0.5
                side = 1
            else:
                hi, f_hi = tau, f
                if side == -1:
                    f_lo *= 0.5
                side = -1
        tau, u, f, it, rel = best
        _, end = self._halves(prev, tau, t0)
        self._append(u, t0 + tau, it, rel)
        self.judged.append(len(self.states) - 1)
        self.estimates.append((len(self.states) - 1, 2.0 * abs(d.voltage(u) - d.voltage(end))))
        detail = f"located at {t0 + tau:.9g} s, |V - V_min| = {abs(f):.2g} V"
        return "voltage cut-off", detail

    def result(self, termination, detail, words, estimates, radial=None):
        d = self.d
        N, K = d.Nx, len(self.states)
        dev = np.array(self.states)
        U = dev + d.base
        nan = np.full((K, N), np.nan)
        fields = {nm: nan.copy() for nm in ("electrode_potential", "particle_surface_concentration",
                                            "interfacial_current_density", "exchange_current_density",
                                            "overpotential", "open_circuit_potential")}
        particle, inv, initial = {}, {}, {}   # inv: the inventories' changes from the start (exact sums)
        sums = {}
        collector = np.zeros(K)
        for p in d.parts:
            g = p["g"]
            for s, u in enumerate(dev):
                j, j0, eta, Uo, _ = d.reaction(u, p)
                fields["interfacial_current_density"][s, g] = j
                fields["exchange_current_density"][s, g] = j0
                fields["overpotential"][s, g] = eta
                fields["open_circuit_potential"][s, g] = Uo
                fields["electrode_potential"][s, g] = u[p["ps"]] + p["off"]
                fields["particle_surface_concentration"][s, g] = u[p["cs"][:, -1]] + p["c0"]
                sums.setdefault(p["name"], np.zeros(K))[s] = float(np.sum(p["a"] * p["w"] * j))
                if p["name"] == "negative":
                    psi = u[p["ps"]]
                    collector[s] = -p["sigma"] / p["h"] * (psi[1] - psi[0]) + p["a"] * p["w"][0] * j[0]
            particle[p["name"]] = _ro(U[:, p["cs"]])
            C = dev[:, p["cs"]]
            inv[p["name"]] = np.einsum("skr,r,k->s", C, p["Mvol"], p["w"]) * p["epss"]
            initial[p["name"]] = p["c0"] * float(np.sum(p["w"])) * p["epss"]
        cE = U[:, :N]
        cD = dev[:, :N]
        inv["electrolyte"] = np.sum(d.eps * d.h * 0.5 * (cD[:, d.ea] + cD[:, d.eb]), axis=1)
        initial["electrolyte"] = d.ce0 * float(np.sum(d.eps * d.h))
        inv["total"] = inv["negative"] + inv["positive"] + inv["electrolyte"]
        initial["total"] = initial["negative"] + initial["positive"] + initial["electrolyte"]
        scale = self.I if self.I > 0.0 else 1.0
        charge = np.max(np.abs(np.vstack([sums["negative"] - self.I, sums["positive"] + self.I,
                                          collector - self.I])), axis=0) / scale
        t = np.array(self.times)
        species = np.zeros(K)
        if K > 1:
            dt = np.diff(t)
            q = self.I * dt / FARADAY_CONSTANT
            ref = np.where(q > 0.0, q, 1.0)
            dev = np.vstack([np.diff(inv["negative"]) + q, np.diff(inv["positive"]) - q,
                             np.diff(inv["electrolyte"]), np.diff(inv["total"])])
            species[1:] = np.max(np.abs(dev), axis=0) / ref
        qcap, lim = _capacity(d.cell)
        return LithiumIonDischargeResult(
            time=_ro(t), cell_voltage=_ro([d.voltage(u) for u in U]), discharged_capacity=_ro(self.I * (t - t[0])),
            termination=termination, termination_detail=detail, node_coordinates=_ro(d.x),
            concentration=_ro(cE), electric_potential=_ro(U[:, N:2 * N]),
            **{k: _ro(v) for k, v in fields.items()},
            particle_concentration=MappingProxyType(particle),
            lithium_amount_per_area=MappingProxyType({k: _ro(initial[k] + v) for k, v in inv.items()}),
            relative_charge_balance=_ro(charge), relative_species_balance=_ro(species),
            iteration_count=_ro(self.iters), relative_residual=_ro(self.res),
            rounding_floor_excess=MappingProxyType(dict(self.excess)), judged_step_index=tuple(self.judged),
            voltage_step_error_estimate=_ro(estimates),
            maximum_voltage_step_error_estimate=float(estimates.max()) if estimates.size else 0.0,
            c_rate=3600.0 * self.I / qcap, usable_capacity=qcap, limiting_electrode=lim,
            elements=d.elements, radial_elements=(d.parts[0]["nr"], d.parts[1]["nr"]), unknown_count=d.n,
            radial_concentration_error_estimate=None if radial is None else MappingProxyType({
                name: MappingProxyType({key: v[0] for key, v in best.items()}) for name, best in radial[0].items()}),
            radial_voltage_error_estimate=None if radial is None else float(radial[1][0]),
            warnings=tuple(words))
