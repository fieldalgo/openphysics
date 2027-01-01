# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D planar time-harmonic eddy currents: series impedance per length of long conductors.

Solves the magnetoquasistatic diffusion equation for the longitudinal vector potential
``A_z(x, y)`` per metre of depth on conforming P1 triangles,

    -div((1/mu) grad A_z) + i omega sigma A_z = sigma E_k       in conductor k,
    -div((1/mu) grad A_z)                     = 0               outside the conductors,

with one unknown longitudinal electric field ``E_k`` (the voltage drop per metre) in each
conductor and its net current ``I_k = int_k sigma (E_k - i omega A_z) dS`` prescribed.
Displacement current and radiation are absent; ``mu_r`` and ``sigma`` are real, linear and
constant per region. See docs/packages/galerkin/eddy_current.md for the SI contract.

The return path is given once: flux walls, ``prescribed_magnetic_vector_potential={tag: 0.0}``
as in galerkin.magnetostatics (A_z = 0, the surface of an ideal, perfectly conducting return;
every conductor is then a signal), or ``ground``, the name of the conductor that carries the
return current (no node is held, every exterior boundary is natural, zero tangential H, and
the loop impedances are taken against that conductor). Conductors are selected as in
galerkin.magnetostatics (region names or element ids) and must not touch one another.

Complex values follow exp(-i omega t): the public impedance is ``Z' = R' - i omega L'`` and
current phasors are read and returned in that convention. The solve itself computes in
exp(+i omega t), and complex values change convention only through galerkin._conventions,
once on entry and once on exit. NumPy only.
"""
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.sparse as sp
from scipy.constants import mu_0
from .core.solve import splu

from . import _applied_field as _applied
from . import _electrostatics_p2 as _p2
from . import _magnetostatics_common as _common
from . import assembly as _assembly
from .core.backend import is_live
from .core.checks import readonly_copy
from .core.factor_reuse import KeptFactor
from .core.materials import region_property
from .core.quadrature import triangle_product_rule
from .core.triangles import triangle_geometry
from .mesh import Mesh
from ._conventions import to_kernel, to_public
from ._public import ResultSurface, refuse_text

__all__ = ["EddyCurrentResult", "ImpedanceMatrix", "solve_eddy_current", "impedance_matrix"]


@dataclass(frozen=True)
class EddyCurrentResult(ResultSurface):
    """A planar eddy-current solve for given conductor currents at one frequency.

    Fields: frequency (Hz); magnetic_vector_potential (N,) A_z in Wb/m at the nodes;
    magnetic_flux_density (M,2) in T per element, ``(dA/dy, -dA/dx)``; current_density (M,)
    the element mean of J_z = sigma (E_k - i omega A_z) in A/m^2 (zero outside the
    conductors); electric_field, {conductor: E_z in V/m}, the longitudinal field of each
    conductor (the voltage drop per metre; the return conductor's is 0, the reference);
    current, {conductor: A}, the net current recovered from the field; joule_power_per_depth,
    the time-averaged loss ``1/2 int |J|^2 / sigma`` in W/m; magnetic_energy_per_depth, the
    time-averaged magnetic energy ``1/4 int (1/mu) |grad A|^2`` in J/m; relative_permeability
    and electrical_conductivity (M,) per element. Complex fields are in exp(-i omega t).
    Arrays are read-only snapshots. ``.units`` maps every quantity field to its SI unit.
    """
    mesh: Mesh
    frequency: float
    magnetic_vector_potential: np.ndarray
    magnetic_flux_density: np.ndarray
    current_density: np.ndarray
    electric_field: dict
    current: dict
    joule_power_per_depth: float
    magnetic_energy_per_depth: float
    relative_permeability: np.ndarray
    electrical_conductivity: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    PER_DEPTH_KIND = "powers and energies"
    UNITS = MappingProxyType({
        "frequency": "Hz", "magnetic_vector_potential": "Wb/m", "magnetic_flux_density": "T",
        "current_density": "A/m^2", "electric_field": "V/m", "current": "A", "joule_power_per_depth": "W/m",
        "magnetic_energy_per_depth": "J/m", "relative_permeability": "1", "electrical_conductivity": "S/m"})


@dataclass(frozen=True)
class ImpedanceMatrix(ResultSurface):
    """Series impedance per metre of the signal conductors at each frequency.

    Fields: conductors, the signal names in matrix order (every conductor with flux walls;
    all but the return conductor ``ground`` otherwise); frequency (F,) in Hz;
    impedance_per_length (F,n,n) complex ``Z' = R' - i omega L'`` in Ohm/m (exp(-i omega t));
    resistance_per_length (F,n,n) ``R'`` in Ohm/m and inductance_per_length (F,n,n) ``L'`` in
    H/m, real and convention-free. Entry (i, j) is the voltage drop per metre of signal i
    for 1 A in signal j, returning through the walls or the return conductor. At 0 Hz ``R'`` is the direct-current
    resistance and ``L'`` the magnetostatic inductance of uniform current. Arrays are
    read-only snapshots.
    """
    conductors: tuple
    frequency: np.ndarray
    impedance_per_length: np.ndarray
    resistance_per_length: np.ndarray
    inductance_per_length: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "planar"
    UNITS = MappingProxyType({
        "frequency": "Hz", "impedance_per_length": "Ohm/m", "resistance_per_length": "Ohm/m",
        "inductance_per_length": "H/m"})


# -- inputs ------------------------------------------------------------------------------

def _refuse_live(**values):
    for name, value in values.items():
        items = value.values() if isinstance(value, Mapping) else (value,)
        if any(is_live(v) for v in items):
            raise TypeError(f"{name}: galerkin.eddy_current takes NumPy values only")


def _frequencies(value, *, scalar):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError("frequency must be a finite real number >= 0 in Hz")
    array = np.asarray(value)
    if array.dtype.kind not in "iuf" or (scalar and array.ndim != 0) or array.ndim > 1:
        raise ValueError("frequency must be a finite real number >= 0 in Hz"
                         + ("" if scalar else ", or a 1-D array of them"))
    array = np.atleast_1d(array.astype(float))
    if not array.size or not np.all(np.isfinite(array)) or np.any(array < 0):
        raise ValueError("frequency must be finite and >= 0 Hz")
    if np.any(2 * np.pi * array > np.finfo(float).max):
        raise ValueError("frequency is outside the representable range")
    return array


#: from this many free nodes on, the factor takes the minimum-degree order of A + A^T: with quadratic elements it has half the
#: entries of SciPy's default order at 12,000 unknowns, and is made in 0.5 s instead of 1.7 s at 48,000. Pivoting is as before.
#: It is made in SuperLU's symmetric mode (the operator is complex symmetric): the same fill, in 0.1 s instead of 30 s and
#: 225 MB instead of 1,010 MB for the two bars of 21,026 unknowns, with a backward error of 4e-17 to 6e-16 as before
#: (copper, a relative permeability of 1000, 200 kHz to 1 MHz, 0.01 Hz, a conductivity contrast of 1e6)
_SYMMETRIC_ORDER = 10_000


def _factor(operator):
    if operator.shape[0] < _SYMMETRIC_ORDER:
        return splu(operator, permc_spec="COLAMD")
    return splu(operator, permc_spec="MMD_AT_PLUS_A", options={"SymmetricMode": True})


def field_energy(problem, a):
    """``1/2 int nu |grad a|^2`` per metre of real nodal values ``a`` (..., nodes), summed element by element.

    A constant has no field, but ``a^T K a`` leaves its rounding: with a return conductor at a low frequency, a flux
    wall at a large value or an applied field far from the origin the constant is much the largest part of ``a``.
    So each element takes the differences to its first node, and no term is negative."""
    nu = 1.0/(mu_0*problem.mu_r)
    if problem.space is None:
        p = problem.mesh.nodes[problem.t]
        u, v = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
        rise = a[..., problem.t[:, 1:]] - a[..., problem.t[:, :1]]
        along = rise[..., 0]*v[:, 1] - rise[..., 1]*u[:, 1]                       # 2 area d/dx, then - 2 area d/dy
        across = rise[..., 0]*v[:, 0] - rise[..., 1]*u[:, 0]
        return np.sum(nu/(8*problem.area)*(along**2 + across**2), axis=-1)
    cells = problem.space.cells
    rise = a[..., cells[:, 1:]] - a[..., cells[:, :1]]
    slope = np.einsum("...ti,tqid->...tqd", rise, problem.basis_gradients[:, :, 1:])
    return 0.5*np.einsum("t,tq,...tqd,...tqd->...", nu, problem.weights, slope, slope)


class Problem:
    """The checked geometry, materials, conductors and assembled matrices of one setup."""

    def __init__(self, mesh, conductivity, permeability, conductors, walls, ground, element_order=1,
                 curved_edges=None):
        self._dc_factor = KeptFactor(splu)        # the 0 Hz block's factor, for one public call
        if not isinstance(mesh, Mesh):
            raise ValueError("mesh must be a galerkin.mesh.Mesh")
        space = _common.field_space(mesh, element_order, curved_edges)
        p, t, area, _boundary, components, node_component = triangle_geometry(mesh)
        self.mesh, self.t, self.area, self.space = mesh, t, area, space
        n_nodes, n_tri = len(p), len(t)
        if not isinstance(conductors, Mapping) or not conductors:
            raise ValueError("conductors must map conductor names to region names or element ids")
        sets = _common.conductor_sets(mesh, conductors, with_current=False)
        self.names = list(sets)
        n_c = len(self.names)
        labels = np.full(n_tri, -1)
        owner = np.full(n_nodes, -1)
        for k, (ids, _unit) in enumerate(sets.values()):
            labels[ids] = k
            nodes = np.unique(t[ids])
            if np.any((owner[nodes] != -1) & (owner[nodes] != k)):
                raise ValueError("distinct conductors must not share nodes (touching conductors are one conductor)")
            owner[nodes] = k
        self.labels = labels

        self.mu_r = _common.relative_permeability(mesh, permeability)
        metal = labels >= 0
        if isinstance(conductivity, Mapping):
            sigma = np.asarray(region_property(mesh, conductivity, "electrical_conductivity"), dtype=float)
            sigma = np.broadcast_to(sigma, (n_tri,)).copy()
            if np.any(sigma[metal] <= 0):
                raise ValueError("electrical_conductivity must be > 0 in every conductor")
            if np.any(sigma[~metal] != 0):
                raise ValueError("electrical_conductivity must be 0 outside the conductors "
                                 "(a conducting region must belong to a conductor)")
        else:
            if isinstance(conductivity, np.ndarray) and conductivity.ndim > 0:
                raise ValueError("electrical_conductivity must be a scalar or a region-name table")
            value = region_property(mesh, conductivity, "electrical_conductivity", positive=True)
            sigma = np.where(metal, float(value), 0.0)
        self.sigma = sigma

        held = _common.prescribed_potential(mesh, walls, False, space)
        if any(v != 0 for v in held.values()):
            raise ValueError("prescribed_magnetic_vector_potential takes flux walls only: every value must be 0")
        if held and ground is not None:
            raise ValueError("give the return path once: flux walls (prescribed_magnetic_vector_potential) or "
                             "a return conductor (ground), not both")
        if ground is not None:
            if not isinstance(ground, str) or ground not in self.names:
                raise ValueError(f"ground {ground!r} must name one of the conductors")
            if n_c < 2:
                raise ValueError("a return conductor (ground) needs at least one other conductor")
            if components != 1:
                raise ValueError("with a return conductor (ground) and no flux wall the mesh must be connected")
            self.reference = self.names.index(ground)
            self.fixed = np.zeros(0, dtype=int)
            if space is not None:
                node_component = _p2.labels(space, node_component)
        else:
            if not held:
                raise ValueError("a return path is required: flux walls (prescribed_magnetic_vector_potential, "
                                 "{tag: 0.0}) or the name of the return conductor (ground)")
            self.reference = None
            self.fixed = np.array(sorted(held), dtype=int)
            if space is not None:
                node_component = _p2.labels(space, node_component)
            if len(np.unique(node_component[self.fixed])) != components:
                raise ValueError("every connected part of the mesh needs a flux wall node")
        self.signals = [k for k in range(n_c) if k != self.reference]

        if space is not None:
            self._p2_matrices(space, labels, sigma, n_c)
            return
        free = np.ones(n_nodes, dtype=bool)
        free[self.fixed] = False
        self.free = np.flatnonzero(free)
        self.stiffness = _assembly.assemble_stiffness(mesh, 1.0 / (mu_0 * self.mu_r)).tocsr()
        self.mass = _assembly.assemble_mass(mesh, sigma).tocsr()
        # q[:, k] = int sigma chi_k phi_i (exact for P1: sigma is constant per element);
        # d[k] = int sigma chi_k, so that q[:, k].sum() == d[k] and q = M_sigma restricted.
        self.load = np.column_stack([_assembly.assemble_load(mesh, np.where(labels == k, sigma, 0.0))
                                     for k in range(n_c)])
        self.conductance = np.array([np.sum(sigma[labels == k] * area[labels == k]) for k in range(n_c)])
        if not (np.all(np.isfinite(self.stiffness.data)) and np.all(np.isfinite(self.mass.data))
                and np.all(np.isfinite(self.conductance)) and np.all(self.conductance > 0)):
            raise ValueError("assembled eddy-current matrices exceed floating-point range")

    def _p2_matrices(self, space, labels, sigma, n_c):
        """The P2 matrices: every term integrated with the same product rule on the (isoparametric when
        curved) element map, so the conductor column, row and conductance share one measure."""
        mesh, n = self.mesh, space.size
        free = np.ones(n, dtype=bool)
        free[self.fixed] = False
        self.free = np.flatnonzero(free)
        bary, weights = triangle_product_rule()
        phi = _p2.basis(bary)                                                        # (Q, 6)
        if space.geometry is None:
            grad, area, _, _, _ = _p2.affine_geometry(mesh)
            g = _p2.basis_gradients(grad, bary)                                      # (T, Q, 6, 2)
            w = weights[None, :]*area[:, None]
        else:
            _, g, det = _p2.iso_geometry(space.geometry, bary)
            w = weights[None, :]*det/2
        self.weights, self.basis, self.basis_gradients = w, phi, g
        cells = space.cells
        rows, cols = np.repeat(cells, 6, axis=1).ravel(), np.tile(cells, (1, 6)).ravel()
        nu = 1.0/(mu_0*self.mu_r)
        stiff = nu[:, None, None]*np.einsum("tq,tqid,tqjd->tij", w, g, g)
        mass = sigma[:, None, None]*np.einsum("tq,qi,qj->tij", w, phi, phi)
        self.stiffness = sp.csr_array((stiff.ravel(), (rows, cols)), shape=(n, n))
        self.mass = sp.csr_array((mass.ravel(), (rows, cols)), shape=(n, n))
        unit = np.einsum("tq,qi->ti", w, phi)                                         # int phi_i
        self.load = np.zeros((n, n_c))
        for k in range(n_c):
            local = np.where(labels == k, sigma, 0.0)[:, None]*unit
            self.load[:, k] = np.bincount(cells.ravel(), weights=local.ravel(), minlength=n)
        self.measure = w.sum(axis=1)                                                  # element areas
        self.conductance = np.array([np.sum(sigma[labels == k]*self.measure[labels == k]) for k in range(n_c)])
        if not (np.all(np.isfinite(self.stiffness.data)) and np.all(np.isfinite(self.mass.data))
                and np.all(np.isfinite(self.conductance)) and np.all(self.conductance > 0)):
            raise ValueError("assembled eddy-current matrices exceed floating-point range")

    # -- the solve, kernel convention exp(+i omega t) ----------------------------------

    def _operator(self, omega):
        operator = (self.stiffness + 1j * omega * self.mass)[self.free][:, self.free].tocsc()
        if not np.all(np.isfinite(operator.data)):
            raise ValueError("eddy-current operator exceeds floating-point range")
        return operator

    def _dc_potential(self, e):
        """Nodal A for longitudinal fields ``e`` (n_c, m) at 0 Hz: ``K A = Q e`` with the gauge."""
        k = self.stiffness
        n = k.shape[0]
        if len(self.fixed):
            keep = self.free
        else:   # natural boundary only: hold one node of the return conductor at 0 (the gauge)
            keep = np.setdiff1d(np.arange(n), [self._gauge_node()])
        rhs = self.load @ e
        out = np.zeros((n, e.shape[1]))
        # a 0 Hz solve factors this block up to three times (the impedance, then the real and imaginary
        # field); the kept factor is reused only for a bitwise-identical block and released before an AC factor
        out[keep] = np.asarray(self._dc_factor(k[keep][:, keep].tocsc()).solve(np.ascontiguousarray(rhs[keep])))
        return out

    def impedance(self, omega):
        """Loop impedance (n_s, n_s) in exp(+i omega t), its R and L, and (omega > 0) the free-node
        potentials of a unit longitudinal field in each conductor, (free, n_c)."""
        s = self.signals
        if omega == 0:
            n_c = len(self.names)
            incidence = np.zeros((n_c, len(s)))       # loop currents -> conductor currents
            incidence[s, np.arange(len(s))] = 1.0
            if self.reference is not None:
                incidence[self.reference] = -1.0
            e = incidence / self.conductance[:, None]
            a = self._dc_potential(e)
            resistance = incidence.T @ e
            inductance = a.T @ (self.stiffness @ a)
            return resistance + 0j, resistance, inductance, None
        free = self.free
        self._dc_factor.release()
        operator = self._operator(omega)
        if self.reference is not None:
            field, inside = self._loops(omega, operator)
            z = inside[s] - inside[self.reference]
            inductance = field.real.T @ (self.stiffness @ field.real) + field.imag.T @ (self.stiffness @ field.imag)
            inductance = (inductance + inductance.T)/2
            return z.real + 1j*omega*inductance, z.real.copy(), inductance, None
        q = self.load[free]
        x = _factor(operator).solve(np.ascontiguousarray(q.astype(complex)))
        admittance = np.diag(self.conductance).astype(complex) - 1j * omega * (q.T @ x)
        z = np.linalg.inv(admittance[np.ix_(s, s)])
        return z, z.real.copy(), z.imag / omega, x

    def _gauge_node(self):
        """The node held at 0 where every exterior boundary is natural: one of the return conductor."""
        return self.t[self.labels == self.reference][0, 0]

    def _loops(self, omega, operator):
        """Unit loop currents through the return conductor: (A' (nodes, n_s), e' (n_c, n_s)).

        A constant c in A has no field and moves the ``e_k`` of every conductor by ``i omega c``. With e = 0 in the return conductor c is
        its ``R I/(i omega)``, at a low frequency so large that the rounding of A hides the field. So A' is solved with 0 at one node, whose
        equation holds once the currents sum to 0, and A = A' + c, e = e' + i omega c."""
        keep = np.setdiff1d(np.arange(operator.shape[0]), [self._gauge_node()])
        response = np.zeros(self.load.shape, dtype=complex)                                   # A' of a unit e' per conductor
        response[keep] = _factor(operator[keep][:, keep].tocsc()).solve(np.ascontiguousarray(self.load[keep].astype(complex)))
        incidence = np.zeros((len(self.names), len(self.signals)))
        incidence[self.signals, np.arange(len(self.signals))] = 1.0
        incidence[self.reference] = -1.0
        inside = np.linalg.solve(np.diag(self.conductance) - 1j*omega*(self.load.T @ response), incidence.astype(complex))
        return response @ inside, inside

    def fields(self, omega, loop_current):
        """Nodal A, conductor fields E and recovered currents for loop currents (exp(+i omega t)). With a return conductor above 0 Hz
        these are the A' and e' of ``_loops``, which give the same B, J, loss and energy; ``with_constant`` makes A and E of them."""
        s = self.signals
        n_c, n = len(self.names), self.stiffness.shape[0]
        if omega > 0 and self.reference is not None:
            self._dc_factor.release()
            field, inside = self._loops(omega, self._operator(omega))
            a, e = field @ loop_current, inside @ loop_current
            return a, e, self.conductance*e - 1j*omega*(self.load.T @ a)
        z, _r, _l, unit = self.impedance(omega)
        e = np.zeros(n_c, dtype=complex)
        e[s] = z @ loop_current
        if omega == 0:
            current = np.zeros(n_c, dtype=complex)
            current[s] = loop_current
            if self.reference is not None:
                current[self.reference] = -np.sum(loop_current)
            e = current / self.conductance
            a = (self._dc_potential(e.real[:, None]) + 1j * self._dc_potential(e.imag[:, None]))[:, 0]
        else:
            a = np.zeros(n, dtype=complex)
            a[self.free] = unit @ e
        recovered = self.conductance * e - 1j * omega * (self.load.T @ a)
        return a, e, recovered

    def with_constant(self, omega, a, e):
        """The A and E of ``fields`` with 0 for E in the return conductor."""
        if omega == 0 or self.reference is None:
            return a, e
        e, own = e - e[self.reference], e[self.reference]
        return a + 1j*own/omega, e

    def post(self, omega, a, e):
        """Element B, element-mean J, time-averaged loss and magnetic energy (exp(+i omega t))."""
        if self.space is not None:
            return self._p2_post(omega, a, e)
        p, t = self.mesh.nodes, self.t
        x, y = p[t, 0], p[t, 1]
        twice = 2 * self.area
        dx = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1) / twice[:, None]
        dy = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1) / twice[:, None]
        at = a[t]
        b = np.stack([np.sum(dy * at, axis=1), -np.sum(dx * at, axis=1)], axis=1)
        metal = self.labels >= 0
        local = np.zeros(t.shape, dtype=complex)            # E_k - i omega A at the vertices
        local[metal] = e[self.labels[metal], None] - 1j * omega * at[metal]
        j = self.sigma * local.mean(axis=1)
        # int sigma |e|^2 over a P1 triangle = sigma area/12 (sum |e_i|^2 + |sum e_i|^2)
        squares = np.sum(local.real ** 2 + local.imag ** 2, axis=1)
        sums = local.sum(axis=1)
        loss = 0.5 * np.sum(self.sigma * self.area / 12 * (squares + sums.real ** 2 + sums.imag ** 2))
        energy = 0.5*(field_energy(self, a.real) + field_energy(self, a.imag))
        return b, j, float(loss), float(energy)

    def _p2_post(self, omega, a, e):
        """P2: B at the element centroid, the element mean of J, and the loss and energy by the element rule."""
        space, w, phi = self.space, self.weights, self.basis
        gradient = _p2.gradient_of(self.mesh, space, a.real) + 1j*_p2.gradient_of(self.mesh, space, a.imag)
        b = np.stack([gradient[:, 1], -gradient[:, 0]], axis=1)
        at = a[space.cells]
        metal = self.labels >= 0
        values = np.zeros(w.shape, dtype=complex)                                         # E_k - i omega A at the points
        values[metal] = e[self.labels[metal], None] - 1j*omega*(at[metal] @ phi.T)
        j = self.sigma*np.sum(w*values, axis=1)/self.measure
        loss = 0.5*np.sum(self.sigma*np.sum(w*(values.real**2 + values.imag**2), axis=1))
        energy = 0.5*(field_energy(self, a.real) + field_energy(self, a.imag))
        return b, j, float(loss), float(energy)


def _check_text(**values):
    for name, value in values.items():
        refuse_text(name, value)


def _snapshot(mesh):
    copy = Mesh(mesh.nodes.copy(), mesh.triangles.copy(),
                {k: v.copy() for k, v in mesh.boundary.items()},
                {k: v.copy() for k, v in mesh.boundary_edges.items()},
                None if mesh.regions is None else mesh.regions.copy(), mesh.region_names)
    for array in [copy.nodes, copy.triangles, copy.regions, *copy.boundary.values(),
                  *copy.boundary_edges.values()]:
        if array is not None:
            array.flags.writeable = False
    return copy


# -- public functions ------------------------------------------------------------------------

def impedance_matrix(mesh, *, frequency, electrical_conductivity, conductors, relative_permeability=1.0,
                     prescribed_magnetic_vector_potential=None, ground=None, element_order=1, curved_edges=None):
    """Series impedance per metre of long conductors at each frequency, in SI.

    mesh: a conforming P1 triangle mesh in metres with regions and region names; the
        conductor cross-sections are regions, the rest is a non-conducting medium.
    frequency: f >= 0 in Hz, a number or a 1-D array. 0 gives the direct-current
        resistance and the magnetostatic inductance of uniform current.
    electrical_conductivity: sigma in S/m: a scalar (> 0, every conductor region) or a
        region table with every region (> 0 in conductors, exactly 0 elsewhere).
    conductors: {name: region name, sequence of region names or 1-D element ids}, in
        matrix order. Distinct conductors must not share nodes.
    relative_permeability: mu_r > 0, real: a scalar or a region table.
    prescribed_magnetic_vector_potential: flux walls ``{tag: 0.0}`` (tags of
        mesh.boundary_edges or mesh.boundary), A_z = 0 there: the surface of a perfectly
        conducting return. Every connected part of the mesh needs one. Other values refused.
    ground: instead of walls, the name of the conductor that carries the return current;
        every exterior boundary is then natural (zero tangential H) and the mesh connected.
    Exactly one of the two is given.
    element_order: 1 (linear P1, the default) or 2 (quadratic P2). curved_edges
        (element_order=2): {tag of mesh.boundary_edges: (center, radius)} circular arcs whose
        edges become isoparametric quadratic curves, as in galerkin.magnetostatics.

    Returns an ImpedanceMatrix: ``Z' = R' - i omega L'`` (exp(-i omega t)) in Ohm/m and the
    real ``R'`` (Ohm/m) and ``L'`` (H/m) of the signal conductors. Resolve the skin depth
    ``sqrt(2 / (omega mu sigma))`` with the conductor mesh and refine to check convergence;
    the solver does not certify accuracy.
    """
    _check_text(frequency=frequency, electrical_conductivity=electrical_conductivity,
                relative_permeability=relative_permeability,
                prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    _refuse_live(frequency=frequency, electrical_conductivity=electrical_conductivity,
                 relative_permeability=relative_permeability)
    f = _frequencies(frequency, scalar=False)
    problem = Problem(mesh, electrical_conductivity, relative_permeability, conductors,
                       prescribed_magnetic_vector_potential, ground, element_order, curved_edges)
    zs, rs, ls = [], [], []
    for value in f:
        z, r, l, _unit = problem.impedance(2 * np.pi * value)
        zs.append(to_public(z))
        rs.append(r)
        ls.append(l)
    return ImpedanceMatrix(tuple(problem.names[k] for k in problem.signals), readonly_copy(f),
                           readonly_copy(np.array(zs)), readonly_copy(np.array(rs)), readonly_copy(np.array(ls)))


def solve_eddy_current(mesh, *, frequency, electrical_conductivity, conductors, current, relative_permeability=1.0,
                       prescribed_magnetic_vector_potential=None, ground=None, element_order=1, curved_edges=None,
                       applied_magnetic_flux_density=None):
    """The fields, loss and energy of given conductor currents at one frequency, in SI.

    The arguments are those of ``impedance_matrix`` (``frequency`` a single number) and
    current: {conductor name: phasor in A} (exp(-i omega t)); a signal not named carries
    0 A. With a return conductor its current may be omitted; if given it must equal minus
    the sum of the others (to 1e-12 of their largest magnitude). With element_order=2 the
    vector potential is returned at the mesh nodes and B, J at the element centroid / as
    the element mean.
    applied_magnetic_flux_density: None, or a uniform applied field (B_x, B_y) in T, real or
        complex (exp(-i omega t)): the field there would be in the whole mesh if it were
        vacuum without currents. The flux walls then carry its potential
        ``A_z = B_x y - B_y x`` instead of 0: they are the far boundary, which must lie well
        outside the conductors and any magnetic material and touch neither. A return conductor (ground) is refused, and so
        is a natural exterior edge that is not normal to the field. A conductor not named in
        ``current`` carries no net current, as a long conductor isolated from the others does.
        The fields and the energy are totals, applied field included.

    Returns an EddyCurrentResult.
    """
    _check_text(frequency=frequency, electrical_conductivity=electrical_conductivity,
                relative_permeability=relative_permeability, current=current,
                prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    _refuse_live(frequency=frequency, electrical_conductivity=electrical_conductivity,
                 relative_permeability=relative_permeability, current=current)
    f = float(_frequencies(frequency, scalar=True)[0])
    applied = None
    if applied_magnetic_flux_density is not None:
        applied = _applied.components(applied_magnetic_flux_density, False)
        if ground is not None or not prescribed_magnetic_vector_potential:
            raise ValueError("applied_magnetic_flux_density needs flux walls (prescribed_magnetic_vector_potential, "
                             "{tag: 0.0}) that carry it, not a return conductor (ground)")
    problem = Problem(mesh, electrical_conductivity, relative_permeability, conductors,
                       prescribed_magnetic_vector_potential, ground, element_order, curved_edges)
    if not isinstance(current, Mapping):
        raise ValueError("current must map conductor names to phasors in A")
    unknown = [name for name in current if name not in problem.names]
    if unknown:
        raise ValueError(f"current names unknown conductors {unknown}")
    values = {}
    for name, value in current.items():
        if isinstance(value, (bool, np.bool_)) or np.asarray(value).ndim != 0 \
                or np.asarray(value).dtype.kind not in "iufc" or not np.isfinite(value):
            raise ValueError(f"current[{name!r}] must be a finite number (A)")
        values[name] = to_kernel(complex(value))
    loop = np.array([values.get(problem.names[k], 0j) for k in problem.signals], dtype=complex)
    if problem.reference is not None and problem.names[problem.reference] in values:
        given = values[problem.names[problem.reference]]
        scale = max(np.max(np.abs(loop), initial=0.0), abs(given))
        if abs(given + np.sum(loop)) > 1e-12 * scale:
            raise ValueError("the return conductor's current must equal minus the sum of the others")
    omega = 2 * np.pi * f
    if applied is None:
        a, e, recovered = problem.fields(omega, loop)
    else:
        a, e, recovered = _applied.solve_planar(problem, omega, loop, applied)
    b, j, loss, energy = problem.post(omega, a, e)
    a, e = problem.with_constant(omega, a, e)
    frozen = lambda value: readonly_copy(to_public(value))   # noqa: E731
    return EddyCurrentResult(
        _snapshot(mesh), f, frozen(a[:len(mesh.nodes)]), frozen(b), frozen(j),
        {name: to_public(complex(e[k])) for k, name in enumerate(problem.names)},
        {name: to_public(complex(recovered[k])) for k, name in enumerate(problem.names)},
        loss, energy, readonly_copy(problem.mu_r), readonly_copy(problem.sigma))
