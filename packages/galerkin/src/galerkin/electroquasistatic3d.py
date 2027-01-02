# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D electroquasistatics: conduction and polarization together, at one frequency or in time, SI units.

The counterpart of galerkin.electroquasistatic on P1 tetrahedra (galerkin.Mesh3D, metres), with totals in place of
values per metre of depth:

    div(sigma grad V + d/dt(eps0 eps_r grad V)) = 0,    E = -grad V.

Conductors are node sets held at a potential; the rest of the boundary carries no current. Magnetic induction is
neglected: no wave propagation, no skin effect. Complex values follow exp(-i omega t). See
docs/packages/galerkin/electroquasistatic.md for the contract, limits and evidence. NumPy and SciPy only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _electroquasistatic_common as common
from ._public import ResultSurface, refuse_text
from .core.checks import readonly_copy
from .core.tets import refuse_subnormal_volumes as _refuse_subnormal_volumes
from .core.tets import tet_gradients as _tet_gradients
from .mesh3d import Mesh3D

__all__ = ["HarmonicElectroquasistatic3DResult", "TransientElectroquasistatic3DResult",
           "solve_harmonic_electroquasistatic_3d", "admittance_matrix_3d", "solve_transient_electroquasistatic_3d"]


@dataclass(frozen=True, eq=False)
class HarmonicElectroquasistatic3DResult(ResultSurface):
    """A 3D solve at one frequency; complex peak phasors in exp(-i omega t), rates over the whole body.

    electric_potential (N,) V; electric_field (T, 3) V/m, the (x, y, z) components per cell; current_density
    (T, 3) A/m^2, conduction plus displacement, ``(sigma - i omega eps0 eps_r) E``; current {conductor: A},
    the total current each conductor feeds into the body ("ground" included when given; they sum to zero);
    joule_power, the time-averaged loss ``1/2 int (sigma + omega eps0 Im eps_r) |E|^2`` in W. Arrays are
    read-only. ``.units`` maps every quantity field to its SI unit.
    """

    electric_potential: np.ndarray
    electric_field: np.ndarray
    current_density: np.ndarray
    current: dict
    joule_power: float

    BASIS = "3d"
    PER_DEPTH_KIND = "charges, currents, powers and energies"
    UNITS = MappingProxyType({
        "electric_potential": "V", "electric_field": "V/m", "current_density": "A/m^2", "current": "A",
        "joule_power": "W"})


@dataclass(frozen=True, eq=False)
class TransientElectroquasistatic3DResult(ResultSurface):
    """A 3D solve in time; index 0 is the state just after the potentials take their values at time[0].

    time (S,) s; electric_potential (S, N) V; electric_field (S, T, 3) V/m, the (x, y, z) components per cell;
    free_charge (S, N) C, the free charge gathered at each node (zero at conductor nodes): its sum over the
    nodes of an interface is the interface charge; charge {conductor: (S,) C}, the charge delivered by each
    conductor since before time[0], the jump at time[0] included; current {conductor: (S,) A}, the conduction
    current from each conductor into the body at each instant (the displacement current is not in it);
    joule_power (S,) W, ``int sigma |E|^2``; stored_energy (S,) J, ``1/2 int eps0 eps_r |E|^2``.
    Rates are over the whole body. Arrays are read-only. ``.units`` maps every quantity field to its SI unit.

    Metal has not settled at the first instants: do not use joule_power at index 0 when the model holds metal,
    nor current at indices 0 and 1 for a conductor that touches it. Take the total current from the
    differences of charge and sum the loss from index 1.
    """

    time: np.ndarray
    electric_potential: np.ndarray
    electric_field: np.ndarray
    free_charge: np.ndarray
    charge: dict
    current: dict
    joule_power: np.ndarray
    stored_energy: np.ndarray

    BASIS = "3d"
    PER_DEPTH_KIND = "charges, currents, powers and energies"
    UNITS = MappingProxyType({
        "time": "s", "electric_potential": "V", "electric_field": "V/m", "free_charge": "C",
        "charge": "C", "current": "A", "joule_power": "W", "stored_energy": "J"})


def _cells(mesh):
    if not isinstance(mesh, Mesh3D):
        raise TypeError("the 3D electroquasistatic solve takes a galerkin.Mesh3D (use from_mesher)")
    mesh.check()
    try:
        gradients, volumes = _tet_gradients(mesh)
    except np.linalg.LinAlgError as exc:
        raise ValueError("electroquasistatic mesh has a singular tetrahedron") from exc
    _refuse_subnormal_volumes(volumes)
    return common.cells(mesh.tets, gradients, volumes, mesh.num_nodes)


def _frozen(histories):
    return MappingProxyType({name: readonly_copy(values) for name, values in histories.items()})


def _refuse_text(**values):
    for name, value in values.items():
        refuse_text(name, value)


def solve_harmonic_electroquasistatic_3d(mesh: Mesh3D, *, frequency, relative_permittivity, electrical_conductivity,
                                         conductors, ground=None):
    """Solve ``div((sigma - i omega eps0 eps_r) grad V) = 0`` at one ``frequency`` (Hz, > 0) with P1 cells.

    conductors: ``{name: (node ids, volts)}``; volts is a scalar or one value per listed node, real or complex.
    ground: node ids at 0 V. relative_permittivity and electrical_conductivity (S/m, >= 0): a scalar, a
    ``{region name: value}`` table or one value per tetrahedron, the permittivity real or complex with Im >= 0
    (``eps' (1 + i tan d)``). The boundary away from the conductors carries no current. Every connected part of
    the mesh needs a conductor."""
    _refuse_text(frequency=frequency, relative_permittivity=relative_permittivity,
                 electrical_conductivity=electrical_conductivity, conductors=conductors, ground=ground)
    omega = common.angular_frequency(frequency)
    cells = _cells(mesh)
    eps_r = common.permittivity(mesh, mesh.num_tets, relative_permittivity, real=False)
    sigma = common.conductivity(mesh, mesh.num_tets, electrical_conductivity)
    terminals = common.electrodes(conductors, ground, cells, kind="complex")
    V, E, J, current, loss = common.harmonic(cells, omega, eps_r, sigma, terminals, [terminals.values()])[0]
    return HarmonicElectroquasistatic3DResult(readonly_copy(V), readonly_copy(E), readonly_copy(J),
                                              MappingProxyType(current), loss)


def admittance_matrix_3d(mesh: Mesh3D, *, frequency, relative_permittivity, electrical_conductivity, conductors,
                         ground):
    """Admittance matrix ``Y = G - i omega C`` (S) of the named conductors against ``ground``.

    conductors: ``{name: node ids}`` in matrix order; ground: node ids at 0 V (required). Entry (i, j) is the
    total current conductor i feeds into the body with conductor j at 1 V and the others at 0 V. The complex
    capacitance is ``Y / (-i omega)``, with ``Im >= 0`` its loss. One factorization serves every column. The matrix
    must be symmetric to 1e-10 of its largest entry (ValueError otherwise) and is returned symmetrised. The other
    arguments are those of ``solve_harmonic_electroquasistatic_3d``.
    """
    _refuse_text(frequency=frequency, relative_permittivity=relative_permittivity,
                 electrical_conductivity=electrical_conductivity, conductors=conductors, ground=ground)
    if ground is None:
        raise ValueError("admittance_matrix_3d needs ground node ids")
    if not isinstance(conductors, Mapping) or not conductors:
        raise ValueError("conductors must map at least one conductor name to its node ids")
    omega = common.angular_frequency(frequency)
    cells = _cells(mesh)
    eps_r = common.permittivity(mesh, mesh.num_tets, relative_permittivity, real=False)
    sigma = common.conductivity(mesh, mesh.num_tets, electrical_conductivity)
    terminals = common.electrodes({name: (ids, 0.0) for name, ids in conductors.items()}, ground, cells, kind="real")
    names = list(conductors)
    owner = np.concatenate([np.full(len(nodes), i) for i, nodes in enumerate(terminals.sets.values())])
    solved = common.harmonic(cells, omega, eps_r, sigma, terminals, [(owner == j) * 1.0 for j in range(len(names))])
    Y = np.array([[column[3][name] for column in solved] for name in names])
    if np.max(np.abs(Y - Y.T)) > 1e-10 * np.max(np.abs(Y)):
        raise ValueError("admittance matrix is not symmetric to 1e-10 of its largest entry")
    return 0.5 * (Y + Y.T)


def solve_transient_electroquasistatic_3d(mesh: Mesh3D, *, time, relative_permittivity, electrical_conductivity,
                                          conductors, ground=None, initial_electric_potential=None,
                                          initial_free_charge_density=None, time_integration="sdirk2", on_step=None):
    """Solve ``div(sigma grad V + d/dt(eps0 eps_r grad V)) = 0`` at the instants ``time`` (s, increasing).

    conductors: ``{name: (node ids, volts)}``; volts is a scalar or one value per listed node, or a function of
    time returning either. ground: node ids at 0 V. relative_permittivity and electrical_conductivity (S/m, >=
    0): a scalar, a ``{region name: value}`` table or one value per tetrahedron; the permittivity is real. The
    boundary away from the conductors carries no current. Every connected part of the mesh needs a conductor.

    initial_electric_potential: (N,) V just before time[0] (default 0 V everywhere); initial_free_charge_density:
    C/m^3 added to its charge, as a scalar, a region table or one value per tetrahedron. The potentials of the
    conductors take their values at time[0] at once: free charge keeps its place and only the polarization
    follows, which is the state at index 0. For a later jump, end the run there and start another from the last
    potential. time_integration: "sdirk2" (two stages, second order, L-stable) or "backward_euler"; the step
    may vary, and each run of equal steps is factorized once. "sdirk2" can reverse the sign of a relaxing charge when
    the step is longer than 2.4 relaxation times eps/sigma; a RuntimeWarning says so when a material is affected.
    on_step: None or a function called as ``on_step(k, step, density)`` after each instant ``k`` with the mean density of the
    conduction and displacement current together since the one before, one row per cell (A/m^2), and the ``step`` in s; at the
    first instant ``step`` is None and the rows are the displaced charge per area (C/m^2). What it returns is ignored.
    """
    _refuse_text(time=time, relative_permittivity=relative_permittivity,
                 electrical_conductivity=electrical_conductivity, conductors=conductors, ground=ground,
                 initial_electric_potential=initial_electric_potential,
                 initial_free_charge_density=initial_free_charge_density)
    instants = common.times(time)
    cells = _cells(mesh)
    eps_r = common.permittivity(mesh, mesh.num_tets, relative_permittivity, real=True)
    sigma = common.conductivity(mesh, mesh.num_tets, electrical_conductivity)
    density = common.charge_density(mesh, mesh.num_tets, initial_free_charge_density)
    terminals = common.electrodes(conductors, ground, cells, kind="time")
    load = np.zeros(mesh.num_nodes)
    np.add.at(load, mesh.tets, (density * cells.weights / 4.0)[:, None])
    raw = common.transient(cells, instants, eps_r, sigma, terminals, initial_electric_potential, load,
                           time_integration, on_step)
    V, E, free, charge, current, power, energy = raw
    return TransientElectroquasistatic3DResult(
        *(readonly_copy(v) for v in (instants, V, E, free)), _frozen(charge), _frozen(current),
        readonly_copy(power), readonly_copy(energy))
