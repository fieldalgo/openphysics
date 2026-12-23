# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D steady semiconductor drift–diffusion: Poisson with the electron and hole continuity equations.

Solves, per metre of depth on conforming P1 triangles in metres (see docs/packages/galerkin/semiconductor.md):

    -div(eps0 eps_r grad psi) = e (p - n + N_D - N_A),
    div J_n = e R,   J_n = e mu_n (n E + V_T grad n),
    div J_p = -e R,  J_p = e mu_p (p E - V_T grad p),   E = -grad psi,   V_T = k T / e,

with Boltzmann statistics, full ionisation, constant mobility per region and
``R = (n p - ni^2) / (tau_p (n + ni) + tau_n (p + ni)) + (C_n n + C_p p) (n p - ni^2)`` (SRH with the trap at
the intrinsic level, and Auger). The box method (Voronoi control volumes) on a Delaunay mesh with
Scharfetter–Gummel edge fluxes keeps the discrete carrier densities positive; a mesh that is not Delaunay for
the box method is refused. Insulator regions carry Poisson only. Ohmic contacts hold charge neutrality and
equilibrium (``n p = ni^2``); a gate on an insulator holds ``psi = V_g - phi_ms``; every other boundary is
insulated. Boltzmann statistics are not valid in degenerate material (near and above about 1e25 m^-3 in
silicon); with no density-of-states input this solver cannot check it.

The solve starts at equilibrium (every contact at 0 V), then ramps all contacts together to each requested
bias point with full Newton (default) or Gummel iteration. Contact currents come from the assembled carrier
residuals at the contact nodes, so their sum vanishes to rounding. NumPy only: a JAX or PyTorch value raises
TypeError, and so does a str.
"""
import dataclasses
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.constants import e as _ELEMENTARY_CHARGE, epsilon_0 as _EPSILON_0
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from . import _drift_diffusion as _dd
from . import _small_signal as _ss
from ._drift_diffusion import DriftDiffusionConvergenceError, DriftDiffusionIterationLimitError
from ._public import ResultSurface, refuse_text
from .core.checks import finite_scalar, refuse_live
from .mesh import Mesh, refuse_untagged

__all__ = ["DriftDiffusionResult", "DriftDiffusionSweep", "SmallSignalResult", "DriftDiffusionConvergenceError",
           "DriftDiffusionIterationLimitError", "solve_drift_diffusion"]

_DEFAULT_BIAS_STEP = 0.05


@dataclass(frozen=True)
class DriftDiffusionResult(ResultSurface):
    """One converged bias point. Node arrays are read-only; n, p, the quasi-Fermi potentials and the
    recombination rate are NaN at insulator nodes (``semiconductor_nodes`` False).

    Contact currents are per metre of depth, positive when conventional current enters the device from
    the external circuit through that contact; a gate carries none. ``solver`` holds the iteration count,
    the final scaled update norms, the rounding scale of each contact current and its two parts, the
    recombination current ``e * integral(R)``, and ``equal_ohmic_voltages``.

    The rounding scale of a contact current is the sum of two parts, both kept in ``solver``:
    ``current_flux_rounding_per_depth``, ``64 eps`` times the rounding magnitude of the contact's flux terms
    (the relative errors of the density, the Bernoulli function and the products, and the absolute error of the
    quasi-Fermi difference from its operands), and ``current_residual_share_per_depth``, the contact's share of the
    residual the solve left (the free nodes' |F_n| + |F_p| weighted by the contact's harmonic weight).
    ``equal_ohmic_voltages`` is True when every ohmic contact is held at the same applied voltage: the exact
    terminal currents are then zero and any computed current is error, whatever its size.
    ``weighted_current_per_depth`` is the weighted-residual estimate of each contact current, a cross-check of
    the contact residual, with ``weighted_current_rounding_scale_per_depth``.
    """
    electrode_potential: Mapping
    electric_potential: np.ndarray
    electron_concentration: np.ndarray
    hole_concentration: np.ndarray
    electron_quasi_fermi_potential: np.ndarray
    hole_quasi_fermi_potential: np.ndarray
    recombination_rate: np.ndarray
    semiconductor_nodes: np.ndarray
    inward_electron_current_per_depth: Mapping
    inward_hole_current_per_depth: Mapping
    inward_current_per_depth: Mapping
    current_imbalance_per_depth: float
    solver: Mapping
    small_signal: "SmallSignalResult | None" = None

    UNITS = MappingProxyType({
        "electrode_potential": "V", "electric_potential": "V", "electron_concentration": "1/m^3",
        "hole_concentration": "1/m^3", "electron_quasi_fermi_potential": "V", "hole_quasi_fermi_potential": "V",
        "recombination_rate": "1/(m^3 s)", "inward_electron_current_per_depth": "A/m",
        "inward_hole_current_per_depth": "A/m", "inward_current_per_depth": "A/m",
        "current_imbalance_per_depth": "A/m"})
    PER_DEPTH_KIND = "currents"


@dataclass(frozen=True)
class SmallSignalResult(ResultSurface):
    """The small-signal admittance of one bias point, in ``exp(-i omega t)``: ``Y = G - i omega C``.

    ``admittance_per_depth[f, i, j]`` is the inward current of contact ``contacts[i]`` per volt of a small-signal
    voltage on ``driven_contacts[j]`` (the others held), at ``frequency[f]``; a capacitance is positive when
    ``Im Y_jj < 0``. ``small_signal_conductance_per_depth`` is ``Re Y`` and ``capacitance_per_depth`` is ``-Im Y / omega``.
    ``admittance_rounding_scale_per_depth`` holds the rounding scale of ``Re Y`` in its real part and of ``Im Y`` in
    its imaginary part. ``weighted_admittance_per_depth`` is the weighted-residual estimate of each entry (harmonic
    weights for the carriers, eps-weighted Laplace weights for the displacement current), a cross-check read
    directly at every entry, with its own rounding scale (one number for both parts). ``quasi_static_conductance_per_depth`` and ``quasi_static_capacitance_per_depth`` are the
    omega -> 0 limit from two real solves.

    With ``find_corner_frequency``, ``corner_frequencies[j]`` lists every frequency in [1 Hz, 1e13 Hz] where
    ``-Im Y_jj = Re Y_jj`` for ``driven_contacts[j]`` (a logarithmic grid of 20 points per decade, each crossing
    refined by bisection to a relative 1e-9; crossings closer than one grid step can be missed),
    ``corner_frequency[j]`` is the lowest or None, and ``corner_count[j]`` their number. Without it all three are
    empty."""
    frequency: tuple
    angular_frequency: tuple
    contacts: tuple
    driven_contacts: tuple
    admittance_per_depth: np.ndarray
    admittance_rounding_scale_per_depth: np.ndarray
    weighted_admittance_per_depth: np.ndarray
    weighted_admittance_rounding_scale_per_depth: np.ndarray
    small_signal_conductance_per_depth: np.ndarray
    capacitance_per_depth: np.ndarray
    quasi_static_conductance_per_depth: np.ndarray
    quasi_static_capacitance_per_depth: np.ndarray
    corner_frequency: tuple = ()
    corner_frequencies: tuple = ()
    corner_count: tuple = ()

    UNITS = MappingProxyType({
        "frequency": "Hz", "angular_frequency": "rad/s", "admittance_per_depth": "S/m",
        "admittance_rounding_scale_per_depth": "S/m", "weighted_admittance_per_depth": "S/m",
        "weighted_admittance_rounding_scale_per_depth": "S/m",
        "small_signal_conductance_per_depth": "S/m",
        "capacitance_per_depth": "F/m", "quasi_static_conductance_per_depth": "S/m",
        "quasi_static_capacitance_per_depth": "F/m", "corner_frequency": "Hz", "corner_frequencies": "Hz"})
    PER_DEPTH_KIND = "admittances"


def _small_signal(problem, state, frequencies, driven, corners=False):
    lin = _ss.Linearisation(problem, state, driven)
    Y, sr, si, W, WS = [], [], [], [], []
    for f in frequencies:
        y, a, b = lin.admittance(f)
        W.append(lin.last_weighted[0])
        WS.append(lin.last_weighted[1])
        Y.append(y)
        sr.append(a)
        si.append(b)
    Y = np.array(Y)
    omega = 2.0 * np.pi * np.asarray(frequencies)
    G0, C0 = lin.quasi_static()
    _warn_below_scale(lin, frequencies, Y, np.array(sr), driven)
    searched = [lin.corners(name) for name in driven] if corners else []
    found = tuple(f for f, _ in searched)
    for name, (_, undecided) in zip(driven, searched):
        if undecided:
            warnings.warn(
                f"corner search for contact {name!r}: {undecided} sign change(s) of -Im Y / Re Y - 1 lie where a part "
                "of Y is below its rounding scale and are not taken as corner frequencies", RuntimeWarning,
                stacklevel=4)
    return SmallSignalResult(
        corner_frequency=tuple(f[0] if f else None for f in found), corner_frequencies=found,
        corner_count=tuple(len(f) for f in found),
        frequency=tuple(frequencies), angular_frequency=tuple(float(w) for w in omega),
        contacts=tuple(lin.contacts), driven_contacts=tuple(driven), admittance_per_depth=_readonly(Y),
        admittance_rounding_scale_per_depth=_readonly(np.array(sr) + 1j * np.array(si)),
        weighted_admittance_per_depth=_readonly(np.array(W)),
        weighted_admittance_rounding_scale_per_depth=_readonly(np.array(WS)),
        small_signal_conductance_per_depth=_readonly(Y.real.copy()),
        capacitance_per_depth=_readonly(-Y.imag / omega[:, None, None]),
        quasi_static_conductance_per_depth=_readonly(G0), quasi_static_capacitance_per_depth=_readonly(C0))


def _warn_below_scale(lin, frequencies, Y, scale_re, driven):
    """A RuntimeWarning per driven contact whose ``Re Y_kk`` is below its rounding scale at some frequency: there the
    conductance (and its sign) is rounding, not physics."""
    contacts = list(lin.contacts)
    for j, name in enumerate(driven):
        k = contacts.index(name)
        below = [f for f, y, s in zip(frequencies, Y[:, k, j], scale_re[:, k, j]) if not abs(y.real) > s]
        if below:
            warnings.warn(
                f"small-signal contact {name!r}: Re Y is below its rounding scale at {len(below)} of "
                f"{len(frequencies)} frequencies (from {min(below):.3g} Hz); there the conductance, its sign "
                "included, is rounding", RuntimeWarning, stacklevel=4)


@dataclass(frozen=True)
class DriftDiffusionSweep:
    """The equilibrium and one result per requested bias point (``len``, indexing and iteration over
    the requested points)."""
    equilibrium: DriftDiffusionResult
    results: tuple

    def __len__(self):
        return len(self.results)

    def __getitem__(self, index):
        return self.results[index]

    def __iter__(self):
        return iter(self.results)


# ---- input checks ---------------------------------------------------------------------------------------

def _element_table(name, value, mesh, needed, *, positive, allow_missing=False):
    """Per-element float values from a scalar or a region-name table (``needed``: elements that must have one).

    Elements outside ``needed``, or missing from a table with ``allow_missing``, get NaN.
    """
    refuse_text(name, value)
    out = np.full(len(mesh.triangles), np.nan)
    if isinstance(value, Mapping):
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError(f"{name}: a region table needs a mesh with named regions")
        unknown = sorted(set(value) - set(mesh.region_names))
        if unknown:
            raise ValueError(f"{name}: unknown region(s) {unknown}; the mesh has {list(mesh.region_names)}")
        for k, region in enumerate(mesh.region_names):
            if region in value:
                out[mesh.regions == k] = finite_scalar(value[region], f"{name}[{region!r}]")
        missing = needed & np.isnan(out)
        if np.any(missing) and not allow_missing:
            refuse_untagged(mesh.regions)
            names = sorted({mesh.region_names[r] for r in np.unique(mesh.regions[missing])})
            raise ValueError(f"{name}: no value for region(s) {names}")
    else:
        out[:] = finite_scalar(value, name)
    used = out[needed & ~np.isnan(out)]
    if positive and np.any(used <= 0):
        raise ValueError(f"{name} must be positive")
    if not positive and np.any(used < 0):
        raise ValueError(f"{name} must be nonnegative")
    out[~needed] = np.nan
    return out


def _doping(name, value, mesh, semi):
    """Doping at each vertex of each element (E, 3), zero off the semiconductor."""
    pieces = np.zeros(mesh.triangles.shape)
    if value is None:
        return pieces
    refuse_text(name, value)
    if callable(value) and not isinstance(value, Mapping):
        raw = value(mesh.nodes[:, 0].copy(), mesh.nodes[:, 1].copy())
        refuse_live(raw, name)
        nodal = np.asarray(raw, dtype=float)
        if nodal.shape == ():
            nodal = np.full(len(mesh.nodes), float(nodal))
        if nodal.shape != (len(mesh.nodes),):
            raise ValueError(f"{name}: the callable must return one value per node, shape ({len(mesh.nodes)},)")
        used = nodal[np.unique(mesh.triangles[semi])]
        if not np.all(np.isfinite(used)) or np.any(used < 0):
            raise ValueError(f"{name} must be finite and nonnegative")
        pieces[semi] = nodal[mesh.triangles[semi]]
        return pieces
    per_element = _element_table(name, value, mesh, semi, positive=False)
    pieces[semi] = per_element[semi][:, None]
    return pieces


def _voltages(name, value):
    refuse_text(name, value)
    refuse_live(value, name)
    if isinstance(value, (Sequence, np.ndarray)) and not isinstance(value, (str, bytes)):
        arr = np.asarray(value)
        if arr.ndim != 1 or len(arr) == 0:
            raise ValueError(f"{name} must be a voltage or a nonempty sequence of voltages")
        return [finite_scalar(v, name) for v in arr.tolist()]
    return [finite_scalar(value, name)]


def _frequencies(value):
    """The small-signal frequency (Hz): a positive finite number or a nonempty 1D sequence of them."""
    refuse_text("frequency", value)
    refuse_live(value, "frequency")
    arr = np.asarray(value, dtype=object)
    if arr.ndim > 1 or (arr.ndim == 1 and len(arr) == 0):
        raise ValueError("frequency must be a frequency (Hz) or a nonempty 1D sequence of frequencies")
    out = [finite_scalar(v, "frequency") for v in np.atleast_1d(arr).tolist()]
    bad = [f for f in out if not f > 0]
    if bad:
        raise ValueError(f"frequency must be positive (Hz); got {bad[0]!r}. The quasi-static limit is reported "
                         f"as the zero-frequency capacitance without asking for frequency 0")
    return tuple(out)


def _small_signal_contacts(value, names):
    """The contacts the small-signal voltage is applied to, one column of the admittance each (default: all)."""
    if value is None:
        return tuple(names)
    if isinstance(value, (str, bytes)) or not isinstance(value, (Sequence, np.ndarray)) or len(value) == 0:
        raise ValueError("small_signal_contacts must be a nonempty sequence of contact tags")
    picked = list(value)
    unknown = [c for c in picked if c not in names]
    if unknown:
        raise ValueError(f"small_signal_contacts: {unknown!r} are not contacts; the contacts are {list(names)}")
    if len(set(picked)) != len(picked):
        raise ValueError("small_signal_contacts: a contact is listed twice")
    return tuple(picked)


def _contact_nodes(mesh, tag, label):
    if not isinstance(tag, str) or tag not in mesh.boundary:
        raise ValueError(f"{label}: {tag!r} is not a boundary node tag of the mesh "
                         f"(it has {sorted(mesh.boundary)})")
    return np.unique(np.asarray(mesh.boundary[tag], dtype=int))


def solve_drift_diffusion(mesh, *, relative_permittivity, temperature, intrinsic_carrier_concentration,
                          electron_mobility, hole_mobility, ohmic_contacts, donor_concentration=None,
                          acceptor_concentration=None, electron_lifetime=None, hole_lifetime=None,
                          electron_auger_coefficient=None, hole_auger_coefficient=None, insulator_regions=(),
                          gate_contacts=None, work_function_difference=None, method="newton", bias_step=None,
                          frequency=None, small_signal_contacts=None, find_corner_frequency=False,
                          impact_ionisation=None, iteration_limit=None):
    """Steady drift–diffusion on a 2D Delaunay P1 mesh in metres, in SI, per metre of depth.

    relative_permittivity: eps_r, a positive scalar or a table over every region.
    temperature: lattice temperature T (K), a positive scalar; V_T = k T / e.
    intrinsic_carrier_concentration: ni (m^-3), positive; scalar or a table over the semiconductor regions
        (regions that share a node must have the same ni: heterojunctions are not covered).
    electron_mobility, hole_mobility: mu_n, mu_p (m^2/(V s)), positive; scalar or semiconductor table.
    donor_concentration, acceptor_concentration: N_D, N_A (m^-3), nonnegative; scalar, semiconductor table or
        a callable ``(x, y) -> values`` evaluated at the nodes; None is 0.
    electron_lifetime, hole_lifetime: tau_n, tau_p (s) of SRH, positive; both None (no SRH), or both scalars
        or tables. A table may omit a semiconductor region, which then has no SRH (both must omit the same).
    electron_auger_coefficient, hole_auger_coefficient: C_n, C_p (m^6/s), nonnegative; None is 0.
    insulator_regions: names of the mesh regions solved for Poisson only (no carriers).
    ohmic_contacts: ``{boundary node tag: volts}``; each value is one voltage or a sequence, one per bias point.
    gate_contacts: the same for gates, whose nodes must touch insulator elements only.
    work_function_difference: ``{gate tag: phi (V)}``, the gate's work function minus the semiconductor's
        intrinsic level, over q; None is 0 (a midgap gate). The gate holds ``psi = V_g - phi`` with psi measured from
        the intrinsic level, so the flat band is at ``V_g = phi + psi_bulk``, ``psi_bulk = (kT/q)
        asinh((N_D - N_A) / (2 ni))``. From a textbook ``phi_ms`` (flat band at ``V_g = phi_ms``):
        ``phi = phi_ms - psi_bulk``.
    method: "newton" (full Newton on psi and the quasi-Fermi potentials) or "gummel".
    bias_step: the largest change of any contact voltage per continuation step (V); None is 0.05 V. A step
        that does not converge is halved, at most 8 times, before DriftDiffusionConvergenceError.

    frequency: small-signal frequencies f (Hz), one positive value or a sequence; None (the default) runs no
        small-signal analysis. With it every result carries ``small_signal``, a SmallSignalResult: the admittance
        per depth in exp(-i omega t), ``Y = G - i omega C``, of a small-signal voltage (volts) on each contact.
    small_signal_contacts: the contact tags whose small-signal voltage gives the admittance's columns; None is
        every contact.
    find_corner_frequency: True also searches each such contact's corner frequency in [1 Hz, 1e13 Hz].
    impact_ionisation: None (off), or {"electron_a", "electron_b", "hole_a", "hole_b"}: Chynoweth's
        ``alpha = a exp(-b / E)`` per carrier, ``a`` in 1/m (0 for none) and ``b`` in V/m (positive), each a scalar
        or a semiconductor table; no defaults. Each result's ``solver`` then also holds
        ``avalanche_current_per_depth``, ``multiplication_estimate`` and ``ionisation_phase_iterations``, and a
        sweep with a point whose estimate exceeds BREAKDOWN_MULTIPLICATION warns once (past avalanche breakdown).
        Refused with gate_contacts (IONISATION_GATE_LIMIT says why).
    iteration_limit: with impact_ionisation, the most Newton iterations of one bias point (None:
        IONISATION_ITERATION_LIMIT); past it DriftDiffusionIterationLimitError, whose ``points`` holds the results
        solved so far.

    Returns a DriftDiffusionSweep: the equilibrium (all contacts at 0 V) and one DriftDiffusionResult per
    requested bias point. All contacts move together, linearly in one parameter, from one point to the next.
    """
    if not isinstance(mesh, Mesh):
        raise TypeError("mesh must be a galerkin.mesh.Mesh")
    if method not in ("newton", "gummel"):
        raise ValueError(f"method must be 'newton' or 'gummel', got {method!r}")
    E = len(mesh.triangles)
    insulators = tuple(insulator_regions) if not isinstance(insulator_regions, str) else (insulator_regions,)
    if insulators:
        if mesh.regions is None or mesh.region_names is None:
            raise ValueError("insulator_regions needs a mesh with named regions")
        unknown = sorted(set(insulators) - set(mesh.region_names))
        if unknown:
            raise ValueError(f"insulator_regions: unknown region(s) {unknown}; the mesh has {list(mesh.region_names)}")
        refuse_untagged(mesh.regions)                          # else they would be semiconductor
        codes = [mesh.region_names.index(r) for r in insulators]
        semi = ~np.isin(mesh.regions, codes)
    else:
        semi = np.ones(E, dtype=bool)
    if not np.any(semi):
        raise ValueError("every region is an insulator: there is no semiconductor")
    everywhere = np.ones(E, dtype=bool)

    eps_r = _element_table("relative_permittivity", relative_permittivity, mesh, everywhere, positive=True)
    refuse_text("temperature", temperature)
    temperature = finite_scalar(temperature, "temperature")
    if temperature <= 0:
        raise ValueError("temperature must be positive (K)")
    ni = _element_table("intrinsic_carrier_concentration", intrinsic_carrier_concentration, mesh, semi,
                        positive=True)
    mu_n = _element_table("electron_mobility", electron_mobility, mesh, semi, positive=True)
    mu_p = _element_table("hole_mobility", hole_mobility, mesh, semi, positive=True)
    doping = (_doping("donor_concentration", donor_concentration, mesh, semi)
              - _doping("acceptor_concentration", acceptor_concentration, mesh, semi))
    if (electron_lifetime is None) != (hole_lifetime is None):
        raise ValueError("electron_lifetime and hole_lifetime go together: give both or neither")
    if electron_lifetime is None:
        tau_n = np.full(E, np.inf)
        tau_p = np.full(E, np.inf)
    else:
        tau_n = _element_table("electron_lifetime", electron_lifetime, mesh, semi, positive=True, allow_missing=True)
        tau_p = _element_table("hole_lifetime", hole_lifetime, mesh, semi, positive=True, allow_missing=True)
        if np.any(np.isnan(tau_n[semi]) != np.isnan(tau_p[semi])):
            raise ValueError("electron_lifetime and hole_lifetime must cover the same regions")
        tau_n = np.where(np.isnan(tau_n), np.inf, tau_n)
        tau_p = np.where(np.isnan(tau_p), np.inf, tau_p)
    c_n = np.nan_to_num(_element_table("electron_auger_coefficient", 0.0 if electron_auger_coefficient is None
                                       else electron_auger_coefficient, mesh, semi, positive=False))
    c_p = np.nan_to_num(_element_table("hole_auger_coefficient", 0.0 if hole_auger_coefficient is None
                                       else hole_auger_coefficient, mesh, semi, positive=False))
    refuse_text("bias_step", bias_step)
    step = _DEFAULT_BIAS_STEP if bias_step is None else finite_scalar(bias_step, "bias_step")
    if step <= 0:
        raise ValueError("bias_step must be positive (V)")

    # contacts
    refuse_text("ohmic_contacts", ohmic_contacts)
    if not isinstance(ohmic_contacts, Mapping) or not ohmic_contacts:
        raise ValueError("ohmic_contacts must map at least one boundary node tag to its voltage(s)")
    gates = {} if gate_contacts is None else gate_contacts
    if not isinstance(gates, Mapping):
        raise ValueError("gate_contacts must map boundary node tags to voltage(s)")
    if gates and not insulators:
        raise ValueError("a gate contact needs an insulator region (insulator_regions)")
    phi = {} if work_function_difference is None else work_function_difference
    refuse_text("work_function_difference", phi)
    if not isinstance(phi, Mapping):
        raise ValueError("work_function_difference must map gate tags to volts")
    extra = sorted(set(phi) - set(gates))
    if extra:
        raise ValueError(f"work_function_difference: {extra} are not gate contacts")
    if impact_ionisation is not None and gates:
        raise ValueError(f"impact_ionisation with gate_contacts {sorted(gates)}: {IONISATION_GATE_LIMIT}")
    semi_node = np.zeros(len(mesh.nodes), dtype=bool)
    semi_node[mesh.triangles[semi]] = True
    contacts, biases, owner = [], {}, {}
    for kind, table in (("ohmic", ohmic_contacts), ("gate", gates)):
        for tag, value in table.items():
            nodes = _contact_nodes(mesh, tag, f"{kind}_contacts")
            if tag in biases:
                raise ValueError(f"{tag!r} is both an ohmic and a gate contact")
            if kind == "ohmic" and not np.all(semi_node[nodes]):
                raise ValueError(f"ohmic contact {tag!r} has {int(np.sum(~semi_node[nodes]))} node(s) on no "
                                 f"semiconductor element; an ohmic contact must lie on the semiconductor")
            if kind == "gate" and np.any(semi_node[nodes]):
                raise ValueError(f"gate contact {tag!r} touches the semiconductor at {int(np.sum(semi_node[nodes]))} "
                                 f"node(s); a gate must lie on an insulator")
            for node in nodes:
                if int(node) in owner:
                    raise ValueError(f"contacts {owner[int(node)]!r} and {tag!r} share node {int(node)}")
                owner[int(node)] = tag
            ms = 0.0 if kind == "ohmic" else finite_scalar(phi.get(tag, 0.0), f"work_function_difference[{tag!r}]")
            contacts.append((tag, nodes, kind, ms))
            biases[tag] = _voltages(f"{kind}_contacts[{tag!r}]", value)
    _refuse_loose_insulators(mesh, semi_node, np.concatenate([nodes for _tag, nodes, _kind, _ms in contacts]))
    lengths = {len(v) for v in biases.values() if len(v) > 1}
    if len(lengths) > 1:
        raise ValueError(f"the contacts' bias sequences have different lengths {sorted(lengths)}")
    count = lengths.pop() if lengths else 1
    biases = {k: (v * count if len(v) == 1 else v) for k, v in biases.items()}
    frequencies = frequency
    if frequencies is None and small_signal_contacts is not None:
        raise ValueError("small_signal_contacts needs frequency")
    if not isinstance(find_corner_frequency, bool):
        raise TypeError("find_corner_frequency must be True or False")
    if find_corner_frequency and frequencies is None:
        raise ValueError("find_corner_frequency needs frequency")
    if frequencies is not None:
        frequencies = _frequencies(frequencies)
        small_signal_contacts = _small_signal_contacts(small_signal_contacts, [c[0] for c in contacts])

    device = _dd.build_device(
        mesh.nodes, mesh.triangles, semi_elements=semi, eps_r=eps_r, mu_n=np.nan_to_num(mu_n),
        mu_p=np.nan_to_num(mu_p), tau_n=tau_n, tau_p=tau_p, c_n=c_n, c_p=c_p, doping_pieces=doping,
        ni_elements=ni, temperature=temperature, contacts=contacts)
    problem = _dd.Problem(device)
    problem.debye_geometry = _debye_geometry(mesh, semi, eps_r, problem)
    if impact_ionisation is not None:
        problem.set_impact_ionisation(*_ionisation_elements(impact_ionisation, mesh, semi))
    limit = problem.iteration_limit = _iteration_limit(iteration_limit, impact_ionisation)
    zero = {tag: 0.0 for tag in biases}
    state = problem.neutral_guess(zero)
    problem.fallbacks = 0
    ok, iterations, norms = problem.solve(state, method)
    if not ok:
        raise DriftDiffusionConvergenceError(
            f"the equilibrium (all contacts at 0 V) did not converge with {method} after {iterations} iterations; "
            f"last scaled updates (psi, delta_n, delta_p; V_T) = {_fmt(norms)}{_worst(problem)}")
    equilibrium = _with_small_signal(_result(problem, state, zero, iterations, norms), problem, state,
                                     frequencies, small_signal_contacts, find_corner_frequency)

    def sweep(predictor):
        current, results, previous = state.copy(), [], zero
        for k in range(count):
            target = {tag: biases[tag][k] for tag in biases}
            problem.fallbacks = 0
            problem.phase_iterations = [0, 0]
            try:
                its, last = _ramp(problem, current, previous, target, method, step, k, count, predictor)
            except _LimitReached as stop:
                error = DriftDiffusionIterationLimitError(
                    f"bias point {k + 1} of {count} ({target} V) used more than {limit} Newton iterations with impact "
                    f"ionisation (iteration_limit); the last converged state, at {stop.here} V, has a multiplication "
                    f"estimate of {stop.estimate:.4g}. " + (
                        "Past avalanche breakdown the current is limited by the series resistance and space charge, "
                        "and Newton needs very many iterations there" if stop.estimate > BREAKDOWN_MULTIPLICATION else
                        f"That is below {BREAKDOWN_MULTIPLICATION:g}, so the cause is not avalanche breakdown")
                    + ". The results solved so far are in the error's points")
                error.points = (equilibrium,) + tuple(results)
                raise error from None
            results.append(_with_small_signal(_result(problem, current, target, its, last), problem, current,
                                              frequencies, small_signal_contacts, find_corner_frequency))
            previous = target
        return tuple(results)

    # The secant predictor of _ramp changes the path of every later point. Near a turning point, predicted steps
    # can creep up to it and use up the halvings where plain steps jump past it, and which side a point lands on
    # can depend on rounding. So a sweep that fails with the predictor is run again from the equilibrium without
    # it, and only that run's failure is raised: it repeats the plain sweep operation for operation, so nothing
    # that converges without the predictor stops converging.
    try:
        results = sweep(True)
    except DriftDiffusionIterationLimitError:
        raise
    except DriftDiffusionConvergenceError as first:
        try:
            results = sweep(False)
        except DriftDiffusionIterationLimitError as rerun:
            # post hoc (prediction P4): the rerun without the predictor can reach the iteration limit earlier on the
            # ramp than the first run failed; the first run's error says more (it got further)
            first.add_note(f"The rerun without the predictor stopped at iteration_limit: {rerun}")
            raise first from None
    _warn_debye(equilibrium, results, mesh)
    _warn_breakdown(results)
    _warn_ionisation_resolution(results)
    return DriftDiffusionSweep(equilibrium, results)


#: why impact ionisation is refused with gates: the generation takes alpha at the whole field strength
IONISATION_GATE_LIMIT = (
    "impact ionisation is not available with gates. The generation takes alpha at the whole field strength |E|, "
    "and under a gate that field is mostly the one across the oxide, perpendicular to the channel current: the "
    "channel would be ionised by a field its carriers do not cross (a 50 mV drain gives generation of the order "
    "of the drain current). Use it for junctions without gates")

#: the impact-ionisation piece (post hoc, registered before it ran): a bias point whose multiplication estimate exceeds
#: this is past avalanche breakdown, and the sweep warns once
BREAKDOWN_MULTIPLICATION = 1e3
#: amendment 2 (the review's items 3 and 4, registered before code): the largest alpha h left out next to an ohmic
#: contact above which the sweep warns (reach-through), and the fewest cells across the ionisation length 1 / alpha
#: at the peak below which it warns (the mesh does not resolve the multiplication)
CONTACT_IONISATION_LIMIT = 1e-2
IONISATION_CELLS_LIMIT = 5.0
#: the default ``iteration_limit`` with impact ionisation: ten times 1,068, the largest count of one bias point
#: measured below breakdown (the validation strip, three meshes)
IONISATION_ITERATION_LIMIT = 11_000


class _LimitReached(Exception):
    def __init__(self, here, estimate):
        super().__init__()
        self.here, self.estimate = here, estimate


#: amendment 2 of the solved-density mesh check (post hoc, from the G10 table): a layer node is coarse when its cell
#: width along the potential gradient exceeds this fraction of the local Debye length
DEBYE_CELL_LIMIT = 0.25


IONISATION_KEYS = ("electron_a", "electron_b", "hole_a", "hole_b")


def _iteration_limit(value, impact_ionisation):
    """The Newton iteration limit of one bias point: None without impact ionisation, else ``value`` or the default."""
    if value is None:
        return None if impact_ionisation is None else IONISATION_ITERATION_LIMIT
    if isinstance(value, bool) or not isinstance(value, (int, np.integer)):
        raise TypeError("iteration_limit must be a positive integer")
    if value < 1:
        raise ValueError("iteration_limit must be a positive integer")
    if impact_ionisation is None:
        raise ValueError("iteration_limit applies with impact_ionisation only")
    return int(value)


def _ionisation_elements(table, mesh, semi):
    """Chynoweth's coefficients per semiconductor element: each key a scalar or a semiconductor-region table
    (``electron_a``, ``hole_a`` in 1/m, 0 for none; ``electron_b``, ``hole_b`` in V/m, positive). No defaults: every
    key is required. Returns per key an array over the semiconductor elements."""
    if not isinstance(table, Mapping):
        raise TypeError("impact_ionisation must map electron_a, electron_b, hole_a and hole_b to values")
    unknown = sorted(set(table) - set(IONISATION_KEYS))
    missing = [k for k in IONISATION_KEYS if k not in table]
    if unknown or missing:
        raise ValueError(f"impact_ionisation needs exactly {', '.join(IONISATION_KEYS)} (no defaults); "
                         f"missing {missing}, unknown {unknown}")
    return [_element_table(f"impact_ionisation.{key}", table[key], mesh, semi, positive=key.endswith("_b"))[semi]
            for key in IONISATION_KEYS]


def _ionisation_info(problem, state, total, scale):
    """With impact ionisation: the avalanche current ``e int G``, the multiplication estimate
    ``1 / (1 - e int G / I)`` with ``I`` the largest terminal current (inf from ``e int G >= I``, NaN when no
    terminal current is above its rounding scale; post hoc, registered before it ran), and the Newton iterations of the point without and with ionisation (``newton``'s two phases)."""
    if problem.ii is None:
        return {}
    avalanche = problem.avalanche_current(state)
    contact, cells = problem.ionisation_checks(state)
    return {"avalanche_current_per_depth": avalanche, "contact_ionisation": contact, "ionisation_cells": cells,
            "multiplication_estimate": _multiplication_estimate(avalanche, total, scale),
            "ionisation_phase_iterations": tuple(int(v) for v in problem.phase_iterations)}


def _debye_geometry(mesh, semi, eps_r, problem):
    """The fixed parts of the resolution check: the semiconductor elements (their nodes, edge vectors and P1 shape
    gradients), the largest eps_r of those elements at each node, and whether a node is a semiconductor node off the
    ohmic contacts (where the densities are free)."""
    nodes, tri = mesh.nodes, mesh.triangles[semi]
    n = len(nodes)
    p = nodes[tri]                                                   # (E, 3, 2)
    edges = np.stack([p[:, 1] - p[:, 0], p[:, 2] - p[:, 1], p[:, 0] - p[:, 2]], axis=1)
    area2 = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1])
    # grad of the P1 shape function of vertex k: the opposite edge turned by 90 degrees, over twice the area
    opposite = np.stack([p[:, 2] - p[:, 1], p[:, 0] - p[:, 2], p[:, 1] - p[:, 0]], axis=1)
    shape = np.stack([opposite[..., 1], -opposite[..., 0]], axis=-1) / area2[:, None, None]
    eps = np.zeros(n)
    for k in range(3):
        np.maximum.at(eps, tri[:, k], np.asarray(eps_r)[semi])
    free = eps > 0
    free[problem.carrier_fixed] = False
    net = problem.d.net_doping
    doping = np.abs(net() if callable(net) else net)
    return tri, edges, shape, eps, free, doping


def _debye_info(problem, psi, n, p):
    """The local Debye length L_i = sqrt(eps_i k T / (q^2 (n_i + p_i))) from the solved densities against the cell
    size h_i at the free semiconductor nodes where the bias has made a layer, n + p > 2 |N_D - N_A| (the doping's own
    Debye length is simcase's W-DEBYE-MESH): (max h_i / L_i, its node, the smallest L_i where the ratio exceeds
    DEBYE_CELL_LIMIT, or None).

    h_i is the largest width, along the potential gradient, of the semiconductor elements at the node (an element
    with no gradient takes its longest edge): a layer is resolved by the cells across it, not along it
    (amendment 1, post hoc)."""
    tri, edges, shape, eps, free, doping = problem.debye_geometry
    layer = free & (n + p > 2.0 * doping)
    if not np.any(layer):
        return 0.0, None, None
    grad = np.einsum("ek,ekd->ed", psi[tri], shape)
    size = np.linalg.norm(grad, axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        direction = grad / size[:, None]
    along = np.abs(np.einsum("ekd,ed->ek", edges, np.nan_to_num(direction))).max(axis=1)
    width = np.where(size > 0, along, np.linalg.norm(edges, axis=2).max(axis=1))
    h = np.zeros(len(eps))
    for k in range(3):
        np.maximum.at(h, tri[:, k], width)
    with np.errstate(divide="ignore", invalid="ignore"):
        length = np.sqrt(_EPSILON_0 * eps * problem.vt / (_ELEMENTARY_CHARGE * (n + p)))
        ratio = np.where(layer, h / length, 0.0)
    k = int(np.argmax(ratio))
    coarse = layer & (ratio > DEBYE_CELL_LIMIT)
    return float(ratio[k]), k, (float(np.min(length[coarse])) if np.any(coarse) else None)


def _warn_debye(equilibrium, results, mesh):
    """One RuntimeWarning per sweep when a point's cells are coarser than the local Debye length of the solved
    carrier densities (an inversion or accumulation layer that the doping does not show)."""
    points = [("the equilibrium", equilibrium)] + [(f"bias point {k + 1} of {len(results)}", r)
                                                   for k, r in enumerate(results)]
    warned = [(name, r) for name, r in points if r.solver["debye_cell_ratio"] > DEBYE_CELL_LIMIT]
    if not warned:
        return
    name, first = warned[0]
    node = first.solver["debye_cell_node"]
    smallest = min(r.solver["debye_length_min"] for _, r in warned)
    x, y = mesh.nodes[node]
    warnings.warn(
        f"the cells across an inversion or accumulation layer are wider than {DEBYE_CELL_LIMIT:g} of the local Debye "
        f"length of the solved carrier density at {len(warned)} of {len(points)} points, first at {name} "
        f"({first.solver['debye_cell_ratio']:.3g} of it at the node at ({x:.4g}, {y:.4g}) m), so the layer is not "
        f"resolved there. Cells of at most {DEBYE_CELL_LIMIT * smallest:.3g} m across it would do",
        RuntimeWarning, stacklevel=3)


def _warn_breakdown(results):
    """One RuntimeWarning per sweep when a bias point's multiplication estimate exceeds BREAKDOWN_MULTIPLICATION."""
    estimates = [r.solver.get("multiplication_estimate", np.nan) for r in results]
    past = [k for k, m in enumerate(estimates) if m > BREAKDOWN_MULTIPLICATION]
    if not past:
        return
    first = past[0]
    below = [k for k in range(first) if estimates[k] <= BREAKDOWN_MULTIPLICATION]
    before = (f"the last point below it is bias point {below[-1] + 1} ({_volts(results[below[-1]])} V, estimate "
              f"{estimates[below[-1]]:.4g})" if below else "no bias point before it is below it")
    warnings.warn(
        f"bias point {first + 1} of {len(results)} ({_volts(results[first])} V) is past avalanche breakdown: its "
        f"multiplication estimate is {estimates[first]:.4g}, above {BREAKDOWN_MULTIPLICATION:g} ({len(past)} point(s) "
        f"in all); {before}. There the current is limited by the series resistance and space charge, and "
        f"Chynoweth's local model is outside its range", RuntimeWarning, stacklevel=3)


def _warn_ionisation_resolution(results):
    """One RuntimeWarning per sweep for each of the element form's two checks (``ionisation_checks``)."""
    for key, bad, words in (
            ("contact_ionisation", lambda v: v > CONTACT_IONISATION_LIMIT,
             lambda v: f"impact ionisation is left out in the elements next to an ohmic contact, and there alpha h is "
                       f"{v:.3g} (above {CONTACT_IONISATION_LIMIT:g}): the depleted region reaches the contact "
                       f"(reach-through), and the multiplication there is not counted"),
            ("ionisation_cells", lambda v: v < IONISATION_CELLS_LIMIT,
             lambda v: f"the mesh has {v:.3g} cells across the ionisation length 1 / alpha at the peak field (fewer "
                       f"than {IONISATION_CELLS_LIMIT:g}): the multiplication is not resolved; refine the cells "
                       f"across the high-field region")):
        values = [r.solver.get(key) for r in results if r.solver.get(key) is not None]
        flagged = [k for k, r in enumerate(results) if r.solver.get(key) is not None and bad(r.solver[key])]
        if flagged:
            first = results[flagged[0]]
            warnings.warn(f"bias point {flagged[0] + 1} of {len(results)} ({_volts(first)} V): "
                          + words(first.solver[key]), RuntimeWarning, stacklevel=3)


def _volts(result):
    return dict(result.electrode_potential)


def _estimate(problem, state):
    """The multiplication estimate of ``state`` (``_ionisation_info``)."""
    currents, _, _ = problem.contact_currents(state)
    total = {k: v[0] + v[1] for k, v in currents.items()}
    scale = max((64 * np.finfo(float).eps * v[2] + v[5] for v in currents.values()), default=0.0)
    return _multiplication_estimate(problem.avalanche_current(state), total, scale)


def _multiplication_estimate(avalanche, total, scale):
    terminal = max((abs(v) for v in total.values()), default=0.0)
    if terminal <= scale:
        return np.nan                                    # no current above its rounding (the equilibrium)
    share = avalanche / terminal
    return float(1.0 / (1.0 - share)) if share < 1 else np.inf


def _refuse_loose_insulators(mesh, semi_node, contact_nodes):
    """The carriers set the potential of a semiconductor; an insulator needs a contact, or a node on the semiconductor."""
    triangles = np.asarray(mesh.triangles)
    graph = coo_matrix((np.ones(2 * len(triangles)), (np.repeat(triangles[:, 0], 2), triangles[:, 1:].ravel())),
                       shape=(len(mesh.nodes),) * 2)
    part = connected_components(graph, directed=False)[1]
    loose = np.setdiff1d(part[triangles[:, 0]], np.concatenate([part[semi_node], part[contact_nodes]]))
    if len(loose):
        corners = mesh.nodes[np.unique(triangles[part[triangles[:, 0]] == loose[0]])]
        x, y = 0.5 * (corners.min(axis=0) + corners.max(axis=0))
        more = f" (and of {len(loose) - 1} more)" if len(loose) > 1 else ""
        raise ValueError(f"nothing sets the electric potential of the separate insulator about x = {x:.6g} m, y = {y:.6g} m{more}: put a "
                         "gate contact on it, join it to the semiconductor, or leave it out")


def _fmt(norms):
    return "(" + ", ".join(f"{v:.3g}" for v in norms) + ")"


def _worst(problem):
    info = getattr(problem, "last_info", None)
    if not info:
        return ""
    return (f"; largest residual {info['residual_ratio']:.3g} eps (of the {info['residual_equation']} equation at "
            f"node {info['residual_node']})")


def _ramp(problem, state, start, target, method, step, index, count, predictor=True):
    """Move every contact linearly in one parameter t from ``start`` to ``target``; halve failed steps.

    With ``predictor``, each step from the third of a ramp on starts from a secant predictor: psi at the free
    nodes and the quasi-Fermi potentials ``phi = ref + delta`` extrapolated linearly in t from the last two
    converged points (``phi`` is the quantity a change of reference leaves alone). In reverse bias a minority
    carrier's delta grows by about dV / V_T per step, which Newton in delta otherwise covers at about 1 V_T per
    iteration. A predicted step that does not converge is tried again from the last converged state before the
    step is halved. A sweep that still fails is run again without the predictor (``solve_drift_diffusion``)."""
    limit = getattr(problem, "iteration_limit", None)
    span = max(abs(target[tag] - start[tag]) for tag in target)
    full = 1.0 if span <= step else step / span
    t, dt, iterations = 0.0, full, 0
    history = [_snapshot(state, 0.0)]
    while True:
        t_new = 1.0 if 1.0 - (t + dt) < 1e-12 else t + dt
        volts = {tag: start[tag] + t_new * (target[tag] - start[tag]) for tag in target}
        saved = state.copy()
        ok = False
        for predicted in ((True, False) if predictor and len(history) == 2 else (False,)):
            problem.set_bias(state, volts)
            if predicted:
                _predict(problem, state, history, t_new, volts)
            ok, its, norms = problem.solve(state, method)
            iterations += its
            if ok:
                break
            state.assign(saved)
            _check_limit(problem, state, start, target, t, iterations, limit)
        if ok:
            _check_limit(problem, state, start, target, t_new, iterations, limit)
        last = dt <= full / 2 ** _dd.HALVINGS * (1 + 1e-12)
        if not ok and last and method == "newton":
            # amendment 1 of the elimination-order piece (post hoc): before the ramp gives up, the step is tried
            # once with today's solve (a Newton call that used its whole budget with the symmetric order is not
            # rerun in every halving, but one that would converge with the default order must not stop the ramp)
            problem.set_bias(state, volts)
            problem.fallbacks = getattr(problem, "fallbacks", 0) + 1
            ok, its, norms = problem.newton_with_default_order(state)
            iterations += its
            if not ok:
                state.assign(saved)
        if ok:
            t = t_new
            history = (history + [_snapshot(state, t)])[-2:]
            if t == 1.0:
                return iterations, norms
            dt = min(full, 2.0 * dt)
            continue
        if last:
            here = {tag: start[tag] + t * (target[tag] - start[tag]) for tag in target}
            raise DriftDiffusionConvergenceError(
                f"bias step to point {index + 1} of {count} did not converge with {method}: from {here} V "
                f"towards {target} V, after {_dd.HALVINGS} halvings (smallest contact step {dt * span:.3g} V); "
                f"last scaled updates (psi, delta_n, delta_p; V_T) = {_fmt(norms)}{_worst(problem)}"
                + _breakdown_note(problem, state))
        dt /= 2.0


def _check_limit(problem, state, start, target, t, iterations, limit):
    """Past ``limit`` Newton iterations of this point (impact ionisation only), stop; ``state`` is the last converged
    state, at ``t`` along the ramp."""
    if limit is None or iterations <= limit:
        return
    here = {tag: start[tag] + t * (target[tag] - start[tag]) for tag in target}
    raise _LimitReached(here, _estimate(problem, state))


def _breakdown_note(problem, state):
    if problem.ii is None:
        return ""
    estimate = _estimate(problem, state)
    return (f". Impact ionisation is on: the last converged state has a multiplication estimate of {estimate:.4g}; "
            + ("past avalanche breakdown the ramp may not converge" if estimate > BREAKDOWN_MULTIPLICATION else
               f"that is below {BREAKDOWN_MULTIPLICATION:g}, so the cause is not avalanche breakdown"))


def _snapshot(state, t):
    return t, state.psi.copy(), state.ref + state.delta_n, state.ref + state.delta_p


def _predict(problem, state, history, t_new, volts):
    """The secant predictor of ``_ramp``: extrapolate psi (free nodes) and phi from the last two converged points,
    then set the Dirichlet values again."""
    (t0, psi0, n0, p0), (t1, psi1, n1, p1) = history
    w = (t_new - t1) / (t1 - t0)
    free = np.ones(problem.N, dtype=bool)
    free[problem.psi_fixed] = False
    state.psi[free] = psi1[free] + w * (psi1[free] - psi0[free])
    s = problem.s
    state.delta_n[s] = (n1 + w * (n1 - n0))[s] - state.ref[s]
    state.delta_p[s] = (p1 + w * (p1 - p0))[s] - state.ref[s]
    problem.apply_dirichlet(state, problem.dirichlet(volts, state.ref))


def _readonly(a):
    a = np.array(a, copy=True)
    a.setflags(write=False)
    return a


def _with_small_signal(result, problem, state, frequencies, driven, corners):
    """``result`` with its small-signal analysis attached when ``frequencies`` is given."""
    if frequencies is None:
        return result
    return dataclasses.replace(result, small_signal=_small_signal(problem, state, frequencies, driven, corners))


def _result(problem, state, volts, iterations, norms):
    d = problem.d
    vt, c0 = problem.vt, problem.c0
    psi = state.psi * vt
    semi = d.semi_index >= 0
    n_hat, p_hat = problem.densities(state)
    n = np.where(semi, n_hat * c0, np.nan)
    p = np.where(semi, p_hat * c0, np.nan)
    phin = np.where(semi, vt * (state.ref + state.delta_n), np.nan)
    phip = np.where(semi, vt * (state.ref + state.delta_p), np.nan)
    r, _, _, _ = problem.recombination(state, n_hat, p_hat)
    rv = np.bincount(d.pieces["node"], d.pieces["volume"] * r, minlength=len(d.nodes))
    with np.errstate(invalid="ignore", divide="ignore"):
        rate = np.where(semi, rv / d.volume, np.nan)
    currents, recombination, recombination_magnitude = problem.contact_currents(state)
    debye = (_debye_info(problem, psi, n_hat * c0, p_hat * c0) if hasattr(problem, "debye_geometry")
             else (0.0, None, None))
    eps = np.finfo(float).eps
    electron = {k: v[0] for k, v in currents.items()}
    hole = {k: v[1] for k, v in currents.items()}
    total = {k: v[0] + v[1] for k, v in currents.items()}
    info = problem.last_info or {}
    solver = MappingProxyType({
        "iterations": int(iterations), "update_norms": tuple(float(v) for v in norms),
        "elimination_fallbacks": int(getattr(problem, "fallbacks", 0)),
        "debye_cell_ratio": debye[0], "debye_cell_node": debye[1], "debye_length_min": debye[2],
        "rounding_floor": bool(info.get("rounding_floor", False)),
        "residual_ratio": float(info.get("residual_ratio", np.nan)),
        "residual_equation": info.get("residual_equation"), "residual_node": info.get("residual_node"),
        "current_rounding_scale_per_depth": MappingProxyType({k: 64 * eps * v[2] + v[5] for k, v in currents.items()}),
        "current_flux_rounding_per_depth": MappingProxyType({k: 64 * eps * v[2] for k, v in currents.items()}),
        "current_residual_share_per_depth": MappingProxyType({k: v[5] for k, v in currents.items()}),
        "equal_ohmic_voltages": len({float(volts[c[0]]) for c in d.contacts if c[2] == "ohmic"}) == 1,
        "weighted_current_per_depth": MappingProxyType({k: v[3] for k, v in currents.items()}),
        "weighted_current_rounding_scale_per_depth": MappingProxyType({k: 64 * eps * v[4]
                                                                       for k, v in currents.items()}),
        "recombination_current_per_depth": recombination,
        "recombination_rounding_scale_per_depth": 64 * eps * recombination_magnitude,
        **_ionisation_info(problem, state, total, max((64 * eps * v[2] + v[5] for v in currents.values()),
                                                      default=0.0)),
    })
    return DriftDiffusionResult(
        electrode_potential=MappingProxyType(dict(volts)), electric_potential=_readonly(psi),
        electron_concentration=_readonly(n), hole_concentration=_readonly(p),
        electron_quasi_fermi_potential=_readonly(phin), hole_quasi_fermi_potential=_readonly(phip),
        recombination_rate=_readonly(rate), semiconductor_nodes=_readonly(semi),
        inward_electron_current_per_depth=MappingProxyType(electron),
        inward_hole_current_per_depth=MappingProxyType(hole), inward_current_per_depth=MappingProxyType(total),
        current_imbalance_per_depth=float(sum(total.values())), solver=solver)

