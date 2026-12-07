# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Axisymmetric time-harmonic eddy currents: the impedance of coils over conducting bodies.

Solves the magnetoquasistatic diffusion equation for the hoop vector potential A_phi(r, z)
over the full revolution of an (r, z) mesh, on P1 triangles:

    curl((1/mu) curl(A_phi e_phi)) + i omega sigma A_phi e_phi = J_s e_phi

The conducting bodies (plates, cylinders, rings) are solid bodies of revolution without a cut,
so their hoop electric field is ``E_phi = -i omega A_phi`` and they carry induced currents only.
The sources are stranded coils: named regions with N turns carrying a current I spread
uniformly over their cross-section S (J_s = N I / S), with no eddy currents of their own.
Displacement current is absent; mu_r and sigma are real, linear and constant per region.
The weak form, the exact ``A/r`` integration and ``A_phi = 0`` on the axis are those of
galerkin.magnetostatics (axisymmetric), whose helpers this module reuses. See
docs/packages/galerkin/eddy_current_axisymmetric.md.

The coil impedance is ``V_k = i omega int_k (N_k / S_k) A_phi 2 pi r dS`` per unit current: the
induced voltage only; the winding wire's own resistance is not modelled. Complex values follow
exp(-i omega t): the public impedance is ``Z = R - i omega L``. The solve computes in
exp(+i omega t) and converts once on entry and once on exit (galerkin._conventions). NumPy only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
from scipy.constants import mu_0
from scipy.sparse.linalg import splu

from . import magnetostatics as _magnetostatics
from .core import kernels as _kernels
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.materials import region_property
from .mesh import Mesh
from ._conventions import to_kernel, to_public
from ._public import ResultSurface, refuse_text

__all__ = ["AxisymmetricEddyCurrentResult", "CoilImpedanceMatrix", "solve_axisymmetric_eddy_current",
           "coil_impedance_matrix"]


@dataclass(frozen=True)
class AxisymmetricEddyCurrentResult(ResultSurface):
    """An axisymmetric eddy-current solve for given coil currents at one frequency.

    Fields: frequency (Hz); magnetic_vector_potential (N,) A_phi in Wb/m at the nodes (0 on
    the axis); magnetic_flux_density (M,2) per element, (B_r, B_z) = (-dA/dz, dA/dr + A/r) in T;
    current_density (M,) the element mean of the hoop J in A/m^2: the coils' N I / S plus the
    induced -i omega sigma A_phi; current, {coil: A}; joule_power, the time-averaged loss
    ``1/2 int sigma |omega A|^2 dV`` in W (induced currents only); magnetic_energy, the
    time-averaged ``1/4 int (1/mu) |curl A|^2 dV`` in J; relative_permeability and
    electrical_conductivity (M,). Complex fields are in exp(-i omega t). Arrays are read-only.
    """
    mesh: Mesh
    frequency: float
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    current_density: np.ndarray
    current: dict
    joule_power: float
    magnetic_energy: float
    relative_permeability: np.ndarray
    electrical_conductivity: np.ndarray

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    PER_DEPTH_KIND = "powers and energies"
    UNITS = MappingProxyType({
        "frequency": "Hz", "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T",
        "current_density": "A/m^2", "current": "A", "joule_power": "W", "magnetic_energy": "J",
        "relative_permeability": "1", "electrical_conductivity": "S/m"})


@dataclass(frozen=True)
class CoilImpedanceMatrix(ResultSurface):
    """Impedance of the coils at each frequency (the induced part; no winding resistance).

    Fields: coils, the coil names in matrix order; frequency (F,) in Hz; impedance (F,n,n)
    complex ``Z = R - i omega L`` in Ohm (exp(-i omega t)); resistance (F,n,n) ``R`` in Ohm (the
    eddy-current loss) and inductance (F,n,n) ``L`` in H, real. Entry (i, j) is the voltage of
    coil i for 1 A in coil j. At 0 Hz R = 0 and L is the magnetostatic inductance of the windings.
    Arrays are read-only snapshots.
    """
    coils: tuple
    frequency: np.ndarray
    impedance: np.ndarray
    resistance: np.ndarray
    inductance: np.ndarray

    coordinate_system = "axisymmetric"
    BASIS = "axisymmetric"
    UNITS = MappingProxyType({"frequency": "Hz", "impedance": "Ohm", "resistance": "Ohm", "inductance": "H"})


def _frequencies(value, *, scalar):
    if isinstance(value, (bool, np.bool_)) or is_live(value):
        raise ValueError("frequency must be a finite real number >= 0 in Hz (NumPy)")
    array = np.asarray(value)
    if array.dtype.kind not in "iuf" or (scalar and array.ndim != 0) or array.ndim > 1:
        raise ValueError("frequency must be a finite real number >= 0 in Hz" + ("" if scalar else ", or a 1-D array"))
    array = np.atleast_1d(array.astype(float))
    if not array.size or not np.all(np.isfinite(array)) or np.any(array < 0) \
            or np.any(2 * np.pi * array > np.finfo(float).max):
        raise ValueError("frequency must be finite and >= 0 Hz")
    return array


class _Problem:
    """Checked materials and coils and the assembled stiffness, mass and coil loads."""

    def __init__(self, mesh, conductivity, permeability, coils, walls):
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        for name, value in (("electrical_conductivity", conductivity), ("relative_permeability", permeability)):
            if is_live(value) or (isinstance(value, Mapping) and any(is_live(v) for v in value.values())):
                raise TypeError(f"{name}: galerkin.eddy_current_axisymmetric takes NumPy values only")
        mu_r = _magnetostatics._relative_permeability(mesh, permeability)
        held = _magnetostatics._prescribed(mesh, walls, True)
        if any(v != 0 for v in held.values()):
            raise ValueError("prescribed_magnetic_vector_potential takes flux walls only: every value must be 0")
        system = _magnetostatics._System(mesh, mu_r, True, held, {}, require_anchor_only=True)
        self.mesh, self.system, self.mu_r = mesh, system, mu_r
        nodes, t = system.nodes, system.triangles
        n_tri = len(t)

        if not isinstance(coils, Mapping) or not coils:
            raise ValueError("coils must map coil names to (region names or element ids, turns)")
        selections, self.turns = {}, []
        for name, spec in coils.items():
            if not isinstance(spec, tuple) or len(spec) != 2:
                raise ValueError(f"coil {name!r} must be (region names or element ids, turns)")
            selection, turns = spec
            refuse_text(f"turns of coil {name!r}", turns)
            if isinstance(turns, (bool, np.bool_)) or np.ndim(turns) != 0 or not np.isreal(turns) \
                    or not np.isfinite(turns) or turns <= 0:
                raise ValueError(f"turns of coil {name!r} must be a finite number > 0")
            selections[name] = selection
            self.turns.append(float(turns))
        sets = _magnetostatics._conductor_sets(mesh, selections, with_current=False)
        self.names = list(sets)
        coil_mask = np.zeros(n_tri, dtype=bool)
        _, area = _magnetostatics._gradients(nodes, t)
        loads = []
        for k, (ids, _unit) in enumerate(sets.values()):
            coil_mask[ids] = True
            density = np.zeros(n_tri)
            density[ids] = self.turns[k] / area[ids].sum()
            loads.append(_magnetostatics._load(nodes, t, density, True))
        self.loads = np.stack(loads, axis=1)                # (N, n) = int (N_k/S_k) chi_k phi_i 2 pi r
        self.coil_density = np.zeros((n_tri, len(sets)))
        for k, (ids, _unit) in enumerate(sets.values()):
            self.coil_density[ids, k] = self.turns[k] / area[ids].sum()

        if not isinstance(conductivity, Mapping):
            raise ValueError("electrical_conductivity must be a region table {region name: S/m} "
                             "(0 in air and in the coils)")
        sigma = np.asarray(region_property(mesh, conductivity, "electrical_conductivity"), dtype=float)
        sigma = np.broadcast_to(sigma, (n_tri,)).copy()
        if np.any(sigma < 0):
            raise ValueError("electrical_conductivity must be >= 0")
        if np.any(sigma[coil_mask] != 0):
            raise ValueError("electrical_conductivity must be 0 in the coils (stranded windings carry no "
                             "eddy currents)")
        self.sigma = sigma
        local = np.asarray(_kernels.p1_mass_axisymmetric(mesh, sigma))
        self.mass = _magnetostatics._assemble(nodes, t, local)
        self.free = np.setdiff1d(np.arange(len(nodes)), system.fixed)
        if not np.all(np.isfinite(self.mass.data)):
            raise ValueError("assembled eddy-current mass exceeds floating-point range")

    def unit_potentials(self, omega):
        """(N, n) nodal A of 1 A in each coil, exp(+i omega t); real at 0 Hz."""
        k, free = self.system.K, self.free
        out = np.zeros((k.shape[0], len(self.names)), dtype=float if omega == 0 else complex)
        operator = k if omega == 0 else k + 1j * omega * self.mass
        block = operator[free][:, free].tocsc()
        if not np.all(np.isfinite(block.data)):
            raise ValueError("eddy-current operator exceeds floating-point range")
        rhs = self.loads[free] if omega == 0 else self.loads[free].astype(complex)
        out[free] = splu(block).solve(np.ascontiguousarray(rhs))
        return out

    def impedance(self, omega):
        x = self.unit_potentials(omega)
        flux = self.loads.T @ x                             # flux linkage per unit current, exp(+i omega t)
        if omega == 0:
            return np.zeros_like(flux) + 0j, np.zeros_like(flux), flux
        z = 1j * omega * flux
        return z, z.real.copy(), z.imag / omega


def _coil_problem(mesh, frequency, electrical_conductivity, coils, relative_permeability,
                  prescribed_magnetic_vector_potential, current=None):
    for name, value in (("frequency", frequency), ("electrical_conductivity", electrical_conductivity),
                        ("relative_permeability", relative_permeability), ("current", current),
                        ("prescribed_magnetic_vector_potential", prescribed_magnetic_vector_potential)):
        refuse_text(name, value)
    return _Problem(mesh, electrical_conductivity, relative_permeability, coils, prescribed_magnetic_vector_potential)


def coil_impedance_matrix(mesh, *, frequency, electrical_conductivity, coils, relative_permeability=1.0,
                          prescribed_magnetic_vector_potential=None):
    """Impedance of axisymmetric coils over conducting bodies at each frequency, in SI.

    mesh: a conforming P1 triangle mesh of the meridian plane, coordinates (r, z) in metres,
        r >= 0, with regions; A_phi = 0 is enforced on the axis r = 0.
    frequency: f >= 0 in Hz, a number or a 1-D array.
    electrical_conductivity: a region table {region name: sigma in S/m} with every region:
        > 0 in the conducting bodies (induced currents only), 0 in air and in the coils.
    coils: {name: (selection, turns)}: a region name, a list of region names or 1-D element
        ids, and the number of turns N > 0; the current is spread uniformly over the
        cross-section. Coils must not share elements.
    relative_permeability: mu_r > 0, real: a scalar or a region table.
    prescribed_magnetic_vector_potential: flux walls {tag: 0.0}; every other exterior edge is
        natural (zero tangential H). Every part of the mesh must touch the axis or a wall.

    Returns a CoilImpedanceMatrix: ``Z = R - i omega L`` in Ohm (exp(-i omega t)) with the real
    R (Ohm) and L (H). Resolve the skin depth of the conducting bodies and refine.
    """
    f = _frequencies(frequency, scalar=False)
    problem = _coil_problem(mesh, frequency, electrical_conductivity, coils, relative_permeability,
                            prescribed_magnetic_vector_potential)
    zs, rs, ls = [], [], []
    for value in f:
        z, r, l = problem.impedance(2 * np.pi * value)
        zs.append(to_public(z))
        rs.append(r)
        ls.append(l)
    return CoilImpedanceMatrix(tuple(problem.names), readonly_copy(f), readonly_copy(np.array(zs)),
                               readonly_copy(np.array(rs)), readonly_copy(np.array(ls)))


def solve_axisymmetric_eddy_current(mesh, *, frequency, electrical_conductivity, coils, current,
                                    relative_permeability=1.0, prescribed_magnetic_vector_potential=None):
    """The fields, loss and energy of given coil currents at one frequency, in SI.

    The arguments are those of ``coil_impedance_matrix`` (``frequency`` a single number) and
    current: {coil name: phasor in A} (exp(-i omega t)); a coil not named carries 0 A.

    Returns an AxisymmetricEddyCurrentResult.
    """
    f = float(_frequencies(frequency, scalar=True)[0])
    problem = _coil_problem(mesh, frequency, electrical_conductivity, coils, relative_permeability,
                            prescribed_magnetic_vector_potential, current)
    if not isinstance(current, Mapping):
        raise ValueError("current must map coil names to phasors in A")
    unknown = [name for name in current if name not in problem.names]
    if unknown:
        raise ValueError(f"current names unknown coils {unknown}")
    phasors = np.zeros(len(problem.names), dtype=complex)
    for name, value in current.items():
        if isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0 or is_live(value) \
                or np.asarray(value).dtype.kind not in "iufc" or not np.isfinite(value):
            raise ValueError(f"current[{name!r}] must be a finite number (A)")
        phasors[problem.names.index(name)] = to_kernel(complex(value))
    omega = 2 * np.pi * f
    a = problem.unit_potentials(omega) @ phasors
    system, t = problem.system, problem.system.triangles
    b = (problem.system.fields(a.real, problem.mu_r)[0]
         + 1j * problem.system.fields(a.imag, problem.mu_r)[0])
    j = problem.coil_density @ phasors - 1j * omega * problem.sigma * a[t].mean(axis=1)
    k, m = system.K, problem.mass
    energy = 0.25 * float(a.real @ (k @ a.real) + a.imag @ (k @ a.imag))
    loss = 0.5 * omega ** 2 * float(a.real @ (m @ a.real) + a.imag @ (m @ a.imag))
    return AxisymmetricEddyCurrentResult(
        _magnetostatics._snapshot(mesh), f, readonly_copy(to_public(a)), readonly_copy(to_public(b)),
        readonly_copy(to_public(j)), {name: to_public(complex(phasors[i])) for i, name in enumerate(problem.names)},
        loss, energy, readonly_copy(problem.mu_r), readonly_copy(problem.sigma))
