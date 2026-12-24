# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""2D rotating machines: planar magnetics with a turning rotor, on P1 triangles, SI units.

A rotor mesh (a disk or an annulus) and a stator mesh (an annulus) meet on a sliding circle in the air gap. Each
mesh has exactly N nodes on that circle, at the angles ``2 pi j / N`` of its own frame (``disk_mesh`` and
``layered_annulus_mesh`` with the same ``n_theta`` give this). The rotor angle is an integer multiple k of the
pitch ``2 pi / N``; rotor node j on the circle is then stator node ``(j + k) mod N``, so the coupled mesh is
conforming at every allowed angle (a locked step: no interpolation across the circle). The rotor's conductors,
magnets and windings move with its own frame, so A_z needs no v x B term.

In each frame, per metre of depth, the machine solves

    -div((1/mu) grad A) + sigma dA/dt = sigma e_k + sum_w (turns_r / S_r) I_w + curl(nu B_r)

with solid conductors (each conducting region, J = sigma (e_k - dA/dt), a prescribed longitudinal field e_k with a
default of 0: shorted ends), stranded windings (``{name: {region: signed turns}}``, current density
``turns I / area``, flux linkage ``lambda = L sum turns/area int A dS``) driven by a current I_w(t) or by a terminal
voltage ``V = R I + d lambda / dt``, and linear permanent magnets ``B = mu0 mu_rec H + B_r``. Time stepping is as in
galerkin.transient_eddy_current: backward Euler or BDF2 after one backward-Euler step, on a uniform grid.

Each side's interior is factorized once per step coefficient and reduced to the N circle unknowns (a dense Schur
complement); every step then solves ``S_stator + P_k^T S_rotor P_k`` with the cyclic permutation P_k.

The torque on the rotor is Arkkio's band formula over the air elements between two node rings of the gap,
``T = L / (mu0 (r_out - r_in)) int r B_r B_theta dS`` (counter-clockwise positive). See
docs/packages/galerkin/rotating_machine.md. NumPy and SciPy only.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.constants import mu_0
from scipy.sparse.linalg import splu

from . import _magnetostatics_common as _common
from . import _magnetostatics_force as _force
from . import magnetostatics as _magnetostatics
from .core.backend import is_live
from .core.checks import readonly_copy, uniform_step
from .mesh import Mesh, refuse_untagged
from ._public import ResultSurface, refuse_text

__all__ = ["RotatingMachineResult", "RotatingMachineStaticResult", "RotorStepWarning", "solve_rotating_machine",
           "solve_rotating_machine_static"]

_ON_CIRCLE = 1e-9          # relative radius tolerance of the sliding-circle nodes
_ON_PITCH = 1e-8           # angle tolerance, in pitches
_SCHEMES = ("bdf2", "backward_euler")
STARTS = ("rest", "magnetostatic")

#: test hooks for the registered injection checks (never set outside tests)
INJECT = {"rotation_sign": 1, "shift_offset": 0, "arkkio_gap": True, "magnet_sign": 1.0, "bdf2": 1.5}


class RotorStepWarning(UserWarning):
    """A step of the rotor differs from both steps beside it: the induced voltages follow the jump, not the speed."""


@dataclass(frozen=True, eq=False)
class RotatingMachineResult(ResultSurface):
    """A transient rotating-machine solve over the axial length L.

    time (S+1,) s; rotor_angle (S+1,) rad; rotor_magnetic_vector_potential (S+1, N_rotor) and
    stator_magnetic_vector_potential (S+1, N_stator) A_z in Wb/m at each mesh's nodes; rotor_magnetic_flux_density
    (S+1, M_rotor, 2) in the rotor's own frame and stator_magnetic_flux_density (S+1, M_stator, 2), (dA/dy, -dA/dx)
    in T per element; torque (S+1,) N m on the rotor, counter-clockwise positive (Arkkio); per winding
    flux_linkage {w: (S+1,) Wb}, current {w: (S+1,) A}, electric_potential {w: (S+1,) V} the terminal voltage
    R I + d lambda/dt (d lambda/dt alone without a resistance) and induced_voltage {w: (S+1,) V} d lambda/dt by the
    scheme's own difference; joule_power (S+1,) W in the solid conductors; magnetic_energy (S+1,) J,
    ``L int nu/2 |B - B_r|^2``. Index 0 is the state at time[0]. Arrays are read-only.
    """

    time: np.ndarray
    rotor_angle: np.ndarray
    rotor_magnetic_vector_potential: np.ndarray
    stator_magnetic_vector_potential: np.ndarray
    rotor_magnetic_flux_density: np.ndarray
    stator_magnetic_flux_density: np.ndarray
    torque: np.ndarray
    flux_linkage: dict
    current: dict
    electric_potential: dict
    induced_voltage: dict
    joule_power: np.ndarray
    magnetic_energy: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "3d"
    PER_DEPTH_KIND = "torques, powers and energies"
    UNITS = MappingProxyType({
        "time": "s", "rotor_angle": "rad", "rotor_magnetic_vector_potential": "Wb/m",
        "stator_magnetic_vector_potential": "Wb/m", "rotor_magnetic_flux_density": "T",
        "stator_magnetic_flux_density": "T", "torque": "N m", "flux_linkage": "Wb", "current": "A",
        "electric_potential": "V", "induced_voltage": "V", "joule_power": "W", "magnetic_energy": "J"})


@dataclass(frozen=True, eq=False)
class RotatingMachineStaticResult(ResultSurface):
    """A magnetostatic sweep over rotor angles over the axial length L (cogging torque when no current flows).

    rotor_angle (K,) rad; rotor_magnetic_vector_potential (K, N_rotor), stator_magnetic_vector_potential
    (K, N_stator) Wb/m; rotor_magnetic_flux_density (K, M_rotor, 2) (rotor frame), stator_magnetic_flux_density
    (K, M_stator, 2) T; torque (K,) N m on the rotor, counter-clockwise positive (Arkkio); flux_linkage
    {w: (K,) Wb}; magnetic_energy (K,) J, ``L int nu/2 |B - B_r|^2``; magnetic_coenergy (K,) J, ``L f.A / 2`` plus
    ``L int nu |B_r|^2 / 2`` with f the load of the magnets and winding currents, the discrete co-energy whose
    derivative in the rotor angle is the virtual-work torque. Arrays are read-only.
    """

    rotor_angle: np.ndarray
    rotor_magnetic_vector_potential: np.ndarray
    stator_magnetic_vector_potential: np.ndarray
    rotor_magnetic_flux_density: np.ndarray
    stator_magnetic_flux_density: np.ndarray
    torque: np.ndarray
    flux_linkage: dict
    magnetic_energy: np.ndarray
    magnetic_coenergy: np.ndarray

    coordinate_system = "cartesian"
    BASIS = "3d"
    PER_DEPTH_KIND = "torques and energies"
    UNITS = MappingProxyType({
        "rotor_angle": "rad", "rotor_magnetic_vector_potential": "Wb/m", "stator_magnetic_vector_potential": "Wb/m",
        "rotor_magnetic_flux_density": "T", "stator_magnetic_flux_density": "T", "torque": "N m",
        "flux_linkage": "Wb", "magnetic_energy": "J", "magnetic_coenergy": "J"})


# -- scalar inputs -------------------------------------------------------------------------------------------------

def refuse_live_values(**values):
    for name, value in values.items():
        items = value.values() if isinstance(value, Mapping) else (value,)
        if any(is_live(v) for v in items):
            raise TypeError(f"{name}: galerkin.rotating_machine takes NumPy values only")


def refuse_text_values(**values):
    for name, value in values.items():
        if value is not None and not callable(value) and not isinstance(value, Mapping):
            refuse_text(name, value)
        if isinstance(value, Mapping):
            for key, item in value.items():
                if not callable(item) and not isinstance(item, (Mapping, tuple)):
                    refuse_text(f"{name}[{key!r}]", item)


def _number(value, name, positive=False, nonzero=False):
    refuse_text(name, value)
    if is_live(value) or isinstance(value, (bool, np.bool_)) or np.ndim(value) != 0 \
            or np.asarray(value).dtype.kind not in "iuf" or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite real number")
    value = float(value)
    if positive and not value > 0:
        raise ValueError(f"{name} must be a finite number > 0")
    if nonzero and value == 0:
        raise ValueError(f"{name} must not be 0")
    return value


def _times(time):
    t = np.array(time, dtype=float) if not isinstance(time, (str, bytes)) and not is_live(time) else None
    if t is None or t.ndim != 1 or len(t) < 2 or not np.all(np.isfinite(t)):
        raise ValueError("time must be a finite 1D array of at least two instants (s)")
    if np.any(np.diff(t) <= 0):
        raise ValueError("time must be strictly increasing")
    return t, uniform_step(t)


def _warn_jumps(shifts, pitch):
    """Warn once if one step turns the rotor by more, or by less, than both steps beside it, by at least half of the
    largest step: a rotor held for some steps and then turned, or a speed rounded to whole pitches. A speed that rises,
    falls, stops for two steps or more, or reverses does not do that."""
    turned = np.diff(shifts).astype(float)
    if len(turned) < 3:
        return
    before, after = turned[1:-1] - turned[:-2], turned[1:-1] - turned[2:]
    jump = np.where(before*after > 0, np.minimum(np.abs(before), np.abs(after)), 0.0)
    found = np.flatnonzero((jump > 0) & (jump >= 0.5*np.max(np.abs(turned))))
    if len(found):
        k = found[0]
        warnings.warn(
            f"rotor_angle turns the rotor by {turned[k]:g}, {turned[k + 1]:g} and {turned[k + 2]:g} pitches in steps "
            f"{k + 1} to {k + 3} (one pitch is {pitch:.6g} rad; {len(found)} such jumps in all): the change of flux "
            "falls into the steps that turn more, and induced voltages and currents can be wrong by the size of their "
            "peak or by multiples of it. Turn by the same number of pitches in every step: use more nodes on the "
            "sliding circle or longer steps", RotorStepWarning, stacklevel=3)


def _signal(value, name):
    """A source of time: a finite real number (constant) or a callback t -> number."""
    if callable(value):
        def at(t):
            out = value(t)
            if is_live(out) or isinstance(out, (str, bytes, bool, np.bool_)) or np.ndim(out) != 0 \
                    or np.asarray(out).dtype.kind not in "iuf" or not np.isfinite(out):
                raise ValueError(f"{name} must return a finite real number at t = {t:.6g} s")
            return float(out)
        return at
    constant = _number(value, name)
    return lambda t: constant


def rotor_angles(value, t, name):
    """(K,) angles in rad from an array or (with times t) a callback t -> rad."""
    if callable(value):
        if t is None:
            raise ValueError(f"{name} must be an array of angles (rad)")
        return np.array([_signal(value, name)(ti) for ti in t])
    refuse_text(name, value)
    if is_live(value):
        raise TypeError(f"{name}: galerkin.rotating_machine takes NumPy values only")
    a = np.array(value, dtype=float) if np.asarray(value).dtype.kind in "iuf" else None
    if a is None or a.ndim != 1 or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must be a finite 1D array of angles (rad)")
    if t is not None and len(a) != len(t):
        raise ValueError(f"{name} must have one angle per instant of time ({len(t)})")
    if t is None and not len(a):
        raise ValueError(f"{name} must hold at least one angle")
    return a


# -- one side: a mesh in its own frame --------------------------------------------------------------------------

def _p1(mesh):
    p = mesh.nodes[mesh.triangles]
    x, y = p[..., 0], p[..., 1]
    det = (x[:, 1] - x[:, 0])*(y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0])*(y[:, 1] - y[:, 0])
    dx = np.stack([y[:, 1] - y[:, 2], y[:, 2] - y[:, 0], y[:, 0] - y[:, 1]], axis=1)/det[:, None]
    dy = np.stack([x[:, 2] - x[:, 1], x[:, 0] - x[:, 2], x[:, 1] - x[:, 0]], axis=1)/det[:, None]
    return dx, dy, 0.5*np.abs(det)


def _assemble(mesh, local):
    t = mesh.triangles
    rows = np.repeat(t, 3, axis=1).ravel()
    cols = np.tile(t, (1, 3)).ravel()
    n = len(mesh.nodes)
    return sp.csr_matrix((local.reshape(-1), (rows, cols)), shape=(n, n))


class _MagnetSystem:
    """What the shared magnet-load routine reads of a P1 planar system."""

    def __init__(self, mesh):
        self.nodes, self.triangles = mesh.nodes, mesh.triangles
        self.space, self.axisymmetric, self.size = None, False, len(mesh.nodes)
        self.operator, self.volume = _magnetostatics.element_operator(mesh.nodes, mesh.triangles, False)


class _Side:
    """One mesh in its own frame: matrices, loads, the circle nodes and the torque band."""

    def __init__(self, mesh, label, *, mu_r, sigma, remanence, windings, circle):
        self.mesh, self.label = mesh, label
        self.regions, self.names = _common.region_ids(mesh)
        dx, dy, area = _p1(mesh)
        self.dx, self.dy, self.area = dx, dy, area
        nu = 1.0/(mu_0*mu_r)
        self.nu, self.mu_r, self.sigma, self.remanence = nu, mu_r, sigma, remanence
        local = nu[:, None, None]*area[:, None, None]*(dx[:, :, None]*dx[:, None, :] + dy[:, :, None]*dy[:, None, :])
        self.stiffness = _assemble(mesh, local)
        mass = (sigma*area/12)[:, None, None]*(np.ones((3, 3)) + np.eye(3))[None]
        self.mass = _assemble(mesh, mass)
        self.magnet = INJECT["magnet_sign"]*_force.magnet_load(_MagnetSystem(mesh), remanence, nu)
        self.remanent_energy_density = 0.5*nu*np.einsum("td,td->t", remanence, remanence)
        n = len(mesh.nodes)
        # solid conductors: each conducting region, Q_k = int sigma phi
        self.conductors = [name for k, name in enumerate(self.names) if np.any(sigma[self.regions == k] > 0)]
        self.conductor_load = np.zeros((n, len(self.conductors)))
        self.conductor_of = np.full(len(mesh.triangles), -1)
        for c, name in enumerate(self.conductors):
            cells = self.regions == self.names.index(name)
            self.conductor_of[cells] = c
            np.add.at(self.conductor_load[:, c], mesh.triangles[cells],
                      np.repeat((sigma[cells]*area[cells]/3)[:, None], 3, axis=1))
        # windings: W_w = sum turns/area int phi over each region
        self.windings = list(windings)
        self.winding_load = np.zeros((n, len(self.windings)))
        self.winding_of = np.zeros(len(mesh.triangles), dtype=bool)
        for w, name in enumerate(self.windings):
            for region, turns in windings[name].items():
                cells = self.regions == self.names.index(region)
                self.winding_of |= cells
                density = turns/float(np.sum(area[cells]))
                np.add.at(self.winding_load[:, w], mesh.triangles[cells],
                          np.repeat((density*area[cells]/3)[:, None], 3, axis=1))
        self.circle = circle                                   # (N,) node ids in angle order
        touching = np.flatnonzero(np.isin(mesh.triangles, circle).any(axis=1))
        bad = touching[(sigma[touching] > 0) | np.any(remanence[touching] != 0, axis=1) | (mu_r[touching] != 1.0)
                       | self.winding_of[touching]]
        if len(bad):
            raise ValueError(f"{label} elements next to the sliding circle must be air (mu_r = 1, no conductor, "
                             f"magnet or winding); region {self.names[self.regions[bad[0]]]!r} is not")
        self.walls = np.zeros(0, dtype=int)
        self.band = np.zeros(0, dtype=int)

    def interior(self):
        n = len(self.mesh.nodes)
        mask = np.ones(n, dtype=bool)
        mask[self.circle] = False
        mask[self.walls] = False
        return np.flatnonzero(mask)

    def flux_density(self, a):
        """(K, M, 2) (dA/dy, -dA/dx) of (K, n) nodal values."""
        at = a[:, self.mesh.triangles]
        return np.stack([np.sum(self.dy*at, axis=2), -np.sum(self.dx*at, axis=2)], axis=2)


def _circle(mesh, label, outermost):
    r = np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1])
    edge = r.max() if outermost else r.min()
    ids = np.flatnonzero(np.abs(r - edge) <= _ON_CIRCLE*edge)
    n = len(ids)
    if n < 8:
        raise ValueError(f"the {label} mesh has {n} nodes on its sliding circle; at least 8 are needed")
    pitch = 2*np.pi/n
    phi = np.mod(np.arctan2(mesh.nodes[ids, 1], mesh.nodes[ids, 0]), 2*np.pi)
    j = np.rint(phi/pitch).astype(int) % n
    off = np.abs(np.angle(np.exp(1j*(phi - j*pitch))))/pitch
    if np.any(off > _ON_PITCH) or len(np.unique(j)) != n:
        raise ValueError(f"the {label} mesh's {n} sliding-circle nodes (radius {edge:.6g} m) must sit at the angles "
                         "2 pi j / N of its own frame, one node per angle")
    order = np.empty(n, dtype=int)
    order[j] = ids
    return order, float(edge)


def _materials(rotor_mesh, stator_mesh, relative_permeability, permanent_magnet, electrical_conductivity):
    """Per side: (mu_r (M,), sigma (M,), remanence (M, 2)); and {region name: side}."""
    names = {}
    for side, mesh in (("rotor", rotor_mesh), ("stator", stator_mesh)):
        if not isinstance(mesh, Mesh):
            raise ValueError(f"{side}_mesh must be a galerkin Mesh")
        _, region_names = _common.region_ids(mesh)
        for name in region_names:
            if name in names:
                raise ValueError(f"region name {name!r} is used by both meshes (or twice); names must be unique")
            names[name] = side
    magnets = {} if permanent_magnet is None else permanent_magnet
    if not isinstance(magnets, Mapping):
        raise ValueError("permanent_magnet must map region names to (remanent_flux_density, "
                         "recoil_relative_permeability)")
    conductivity = {} if electrical_conductivity is None else electrical_conductivity
    if not isinstance(conductivity, Mapping):
        raise ValueError("electrical_conductivity must map region names to S/m")
    for label, table in (("permanent_magnet", magnets), ("electrical_conductivity", conductivity)):
        unknown = [k for k in table if k not in names]
        if unknown:
            raise ValueError(f"{label} names regions {unknown} that are in neither mesh")
    if isinstance(relative_permeability, Mapping):
        unknown = [k for k in relative_permeability if k not in names]
        both = [k for k in relative_permeability if k in magnets]
        missing = [k for k in names if k not in relative_permeability and k not in magnets]
        if unknown or missing or both:
            raise ValueError("relative_permeability must name every region except the magnets, exactly; "
                             f"missing {missing}, unknown {unknown}, also a magnet {both}")
    out = {}
    for side, mesh in (("rotor", rotor_mesh), ("stator", stator_mesh)):
        regions, region_names = _common.region_ids(mesh)
        refuse_untagged(regions)
        m = len(mesh.triangles)
        mu = np.ones(m)
        sigma = np.zeros(m)
        remanence = np.zeros((m, 2))
        centroid = mesh.nodes[mesh.triangles].mean(axis=1)
        for k, name in enumerate(region_names):
            cells = regions == k
            if name in magnets:
                spec = magnets[name]
                if not isinstance(spec, tuple) or len(spec) != 2:
                    raise ValueError(f"permanent_magnet[{name!r}] must be (remanent_flux_density (2,) or a callback "
                                     "(x, y) -> (M, 2), recoil_relative_permeability)")
                br, recoil = spec
                if callable(br):
                    value = br(centroid[cells, 0], centroid[cells, 1])
                    if is_live(value):
                        raise TypeError(f"permanent_magnet[{name!r}]: galerkin.rotating_machine takes NumPy values "
                                        "only")
                    value = np.asarray(value)
                    if value.dtype.kind not in "iuf" or value.shape != (int(cells.sum()), 2) \
                            or not np.all(np.isfinite(value)):
                        raise ValueError(f"permanent_magnet[{name!r}] callback must return finite real (M, 2) "
                                         "values at the element centroids")
                    remanence[cells] = value
                else:
                    refuse_text(f"permanent_magnet[{name!r}] remanent_flux_density", br)
                    if is_live(br):
                        raise TypeError(f"permanent_magnet[{name!r}]: galerkin.rotating_machine takes NumPy values "
                                        "only")
                    value = np.asarray(br)
                    if value.dtype.kind not in "iuf" or value.shape != (2,) or not np.all(np.isfinite(value)):
                        raise ValueError(f"permanent_magnet[{name!r}] remanent_flux_density must be two finite real "
                                         "components (T)")
                    remanence[cells] = value.astype(float)
                mu[cells] = _number(recoil, f"permanent_magnet[{name!r}] recoil_relative_permeability", positive=True)
            elif isinstance(relative_permeability, Mapping):
                mu[cells] = _number(relative_permeability[name], f"relative_permeability[{name!r}]", positive=True)
            else:
                mu[cells] = _number(relative_permeability, "relative_permeability", positive=True)
            if name in conductivity:
                sigma[cells] = _number(conductivity[name], f"electrical_conductivity[{name!r}]", positive=True)
        out[side] = (mu, sigma, remanence)
    return out, names


def _windings(windings, names):
    """{side: {winding: {region: turns}}} with every winding on one side."""
    out = {"rotor": {}, "stator": {}}
    if windings is None:
        return out, []
    if not isinstance(windings, Mapping):
        raise ValueError("windings must map winding names to {region name: signed turns}")
    owner = {}
    for name, spec in windings.items():
        if not isinstance(name, str):
            raise ValueError("windings must be keyed by name")
        if not isinstance(spec, Mapping) or not spec:
            raise ValueError(f"windings[{name!r}] must map region names to signed turns")
        sides = set()
        turns = {}
        for region, count in spec.items():
            if region not in names:
                raise ValueError(f"windings[{name!r}] names region {region!r} that is in neither mesh")
            if region in owner:
                raise ValueError(f"region {region!r} is in windings {owner[region]!r} and {name!r}")
            owner[region] = name
            turns[region] = _number(count, f"windings[{name!r}][{region!r}]", nonzero=True)
            sides.add(names[region])
        if len(sides) != 1:
            raise ValueError(f"windings[{name!r}] spans both meshes; a winding must lie on one side")
        out[sides.pop()][name] = turns
    return out, list(windings)


def _band(sides, radii):
    if isinstance(radii, (str, bytes)) or is_live(radii):
        refuse_text("integration_annulus_radii", radii)
        raise TypeError("integration_annulus_radii: galerkin.rotating_machine takes NumPy values only")
    r = np.asarray(radii)
    if r.dtype.kind not in "iuf" or r.shape != (2,) or not np.all(np.isfinite(r)) or not 0 < r[0] < r[1]:
        raise ValueError("integration_annulus_radii must be (r_in, r_out) in m with 0 < r_in < r_out")
    r_in, r_out = float(r[0]), float(r[1])
    area = 0.0
    rings = [False, False]
    for side in sides:
        rad = np.hypot(side.mesh.nodes[:, 0], side.mesh.nodes[:, 1])
        tol = _ON_CIRCLE*r_out
        for i, edge in enumerate((r_in, r_out)):
            rings[i] |= bool(np.count_nonzero(np.abs(rad - edge) <= tol) >= 3)
        inside = np.all((rad[side.mesh.triangles] >= r_in - tol) & (rad[side.mesh.triangles] <= r_out + tol), axis=1)
        band = np.flatnonzero(inside)
        bad = band[(side.sigma[band] > 0) | np.any(side.remanence[band] != 0, axis=1) | (side.mu_r[band] != 1.0)
                   | side.winding_of[band]]
        if len(bad):
            raise ValueError("the torque band (integration_annulus_radii) must hold air only; region "
                             f"{side.names[side.regions[bad[0]]]!r} is not")
        side.band = band
        area += float(np.sum(side.area[band]))
    exact = np.pi*(r_out**2 - r_in**2)
    chord = 2*np.pi/len(sides[0].circle)                      # polygons of N sides fall short of the circles
    if not all(rings) or abs(area - exact) > max(2e-2, 2*(1 - np.sin(chord)/chord))*exact:
        raise ValueError("integration_annulus_radii must be two node rings of the gap that enclose a full ring of "
                         f"elements (band area {area:.6g} m^2 against {exact:.6g} m^2)")
    return r_in, r_out


def machine_torque(sides, values, band, length):
    """(K,) Arkkio torque from (K, n) nodal values per side."""
    r_in, r_out = band
    width = (r_out - r_in) if INJECT["arkkio_gap"] else r_out
    total = 0.0
    for side, a in zip(sides, values):
        cells = side.band
        if not len(cells):
            continue
        tri = side.mesh.triangles[cells]
        at = a[:, tri]
        bx = np.sum(side.dy[cells]*at, axis=2)
        by = -np.sum(side.dx[cells]*at, axis=2)
        c = side.mesh.nodes[tri].mean(axis=1)
        r = np.hypot(c[:, 0], c[:, 1])
        br = (bx*c[:, 0] + by*c[:, 1])/r
        bt = (-bx*c[:, 1] + by*c[:, 0])/r
        total = total + np.sum(side.area[cells]*r*br*bt, axis=1)
    return length/(mu_0*width)*total


def side_energy(side, b, length):
    d = b - side.remanence[None]
    return length*np.sum(0.5*side.nu*side.area*np.einsum("kmd,kmd->km", d, d), axis=1)


# -- the coupled step --------------------------------------------------------------------------------------------

class SideStep:
    """One side's interior system for one coefficient c, factorized, and its dense Schur complement on the circle.

    Interior unknowns: A on the free non-circle nodes, then the current of each voltage-driven winding, rows
    ``(K + cM) A - W I = ...`` and ``-c L W^T A - R I = ...``."""

    def __init__(self, side, c, voltage, resistance, length):
        self.side, self.c = side, c
        kc = (side.stiffness + c*side.mass).tocsr()
        self.kc = kc
        self.inner = side.interior()
        self.voltage = voltage                                 # winding indices (on this side) with an unknown I
        ii = kc[self.inner][:, self.inner]
        if voltage:
            w = sp.csr_matrix(side.winding_load[self.inner][:, voltage])
            ii = sp.bmat([[ii, -w], [-c*length*w.T, sp.diags(-np.asarray(resistance))]], format="csc")
        else:
            ii = ii.tocsc()
        if not np.all(np.isfinite(ii.data)):
            raise ValueError("rotating-machine step matrix exceeds floating-point range")
        self.lu = splu(ii)
        nx = ii.shape[0]
        ib = kc[self.inner][:, side.circle].tocsc()
        self.xb = sp.vstack([ib, sp.csr_matrix((len(voltage), len(side.circle)))]).tocsc() if voltage else ib
        self.bx = self.xb.T.tocsr()                            # K is symmetric; the winding rows do not touch b
        self.bb = kc[side.circle][:, side.circle].toarray()
        schur = self.bb.copy()
        for start in range(0, len(side.circle), 64):
            cols = self.xb[:, start:start + 64].toarray()
            schur[:, start:start + 64] -= self.bx @ self.lu.solve(cols)
        self.schur = schur
        self.size = nx


def _side_rhs(step, side, history, held, extra_load, volts_rows):
    """(interior rhs, circle rhs) with the wall values moved over."""
    kc = step.kc
    rhs = side.mass @ history + extra_load - kc[:, side.walls] @ held
    x = rhs[step.inner]
    if step.voltage:
        x = np.concatenate([x, volts_rows])
    return x, rhs[side.circle]


def _coupled(steps, rhs, shift):
    """Solve the circle system and back-substitute; (interior solutions, circle values in stator order)."""
    (st, rt), ((xs, bs), (xr, br)) = steps, rhs
    n = len(bs)
    idx = (np.arange(n) + shift) % n                            # rotor circle node j is stator circle node idx[j]
    ys, yr = st.lu.solve(xs), rt.lu.solve(xr)
    gs = bs - st.bx @ ys
    gr = br - rt.bx @ yr
    total = st.schur.copy()
    total[np.ix_(idx, idx)] += rt.schur
    g = gs.copy()
    np.add.at(g, idx, gr)
    b = la.solve(total, g)
    sol_s = st.lu.solve(xs - st.xb @ b)
    sol_r = rt.lu.solve(xr - rt.xb @ b[idx])
    return sol_s, sol_r, b, b[idx]


def band_shift(angle, n):
    pitch = 2*np.pi/n
    k = np.rint(angle/pitch)
    if np.any(np.abs(angle - k*pitch) > _ON_PITCH*pitch):
        bad = float(angle[np.argmax(np.abs(angle - k*pitch))])
        raise ValueError(f"rotor_angle {bad:.9g} rad is not a multiple of the sliding-circle pitch 2 pi / {n}; this "
                         "stage turns the rotor in whole pitches")
    return [int(INJECT["rotation_sign"]*kk + INJECT["shift_offset"]) for kk in k]


def machine_setup(rotor_mesh, stator_mesh, relative_permeability, permanent_magnet, electrical_conductivity, windings,
           walls, radii):
    mats, names = _materials(rotor_mesh, stator_mesh, relative_permeability, permanent_magnet,
                             electrical_conductivity)
    per_side, order = _windings(windings, names)
    rotor_circle, r_rotor = _circle(rotor_mesh, "rotor", True)
    stator_circle, r_stator = _circle(stator_mesh, "stator", False)
    if len(rotor_circle) != len(stator_circle) or abs(r_rotor - r_stator) > _ON_CIRCLE*r_stator:
        raise ValueError(f"the sliding circles do not match: rotor {len(rotor_circle)} nodes at r = {r_rotor:.9g} m, "
                         f"stator {len(stator_circle)} nodes at r = {r_stator:.9g} m")
    sides = []
    for label, mesh, circle in (("rotor", rotor_mesh, rotor_circle), ("stator", stator_mesh, stator_circle)):
        mu, sigma, remanence = mats[label]
        sides.append(_Side(mesh, label, mu_r=mu, sigma=sigma, remanence=remanence,
                           windings=per_side[label], circle=circle))
    rotor, stator = sides
    if walls is None or not isinstance(walls, Mapping) or not walls:
        raise ValueError("prescribed_magnetic_vector_potential must give at least one flux wall of the stator mesh "
                         "(a tag of stator_mesh.boundary_edges or .boundary)")
    for tag, value in walls.items():
        if not callable(value):
            refuse_text(f"prescribed_magnetic_vector_potential[{tag!r}]", value)
    zero = _common.prescribed_potential(stator_mesh, {tag: 0.0 for tag in walls}, False)
    stator.walls = np.array(sorted(zero), dtype=int)
    if np.any(np.isin(stator.walls, stator.circle)):
        raise ValueError("a flux wall touches the sliding circle")
    band = _band(sides, radii)
    return rotor, stator, order, band


def wall_values_at(stator, walls, t):
    data = {tag: (lambda x, y, f=value: f(x, y, t)) if callable(value) else value for tag, value in walls.items()}
    held = _common.prescribed_potential(stator.mesh, data, False)
    return np.array([held[int(i)] for i in stator.walls])


def checked_length(length):
    return _number(length, "length", positive=True)


# -- public solves -------------------------------------------------------------------------------------------------

def solve_rotating_machine_static(rotor_mesh, stator_mesh, *, rotor_angle, relative_permeability, length,
                                  integration_annulus_radii, permanent_magnet=None, windings=None, current=None,
                                  prescribed_magnetic_vector_potential=None) -> RotatingMachineStaticResult:
    """Magnetostatic sweep of a 2D machine over rotor angles, in SI; returns a RotatingMachineStaticResult.

    rotor_mesh, stator_mesh: galerkin Meshes with regions, meeting on a sliding circle (see the module docstring);
        region names must be unique across the two.
    rotor_angle: (K,) rad, each an integer multiple of the pitch 2 pi / N.
    relative_permeability: a number or {region: mu_r} for every region but the magnets (linear).
    length: axial length L in m (torques, flux linkages and energies are over L).
    integration_annulus_radii: (r_in, r_out) in m, two node rings of the air gap; the Arkkio torque band.
    permanent_magnet: {region: (remanent_flux_density, recoil_relative_permeability)}, the flux density (2,) in T or
        a callback (x, y) -> (M, 2) at the element centroids, in the frame of the mesh holding the region.
    windings: {name: {region: signed turns}}, each winding on one side; current: {winding: A} (constant).
    prescribed_magnetic_vector_potential: flux walls of the stator {tag: Wb/m or callback (x, y) -> Wb/m}.

    With no current the torque is the cogging torque.
    """
    refuse_text_values(relative_permeability=relative_permeability, length=length, current=current,
                prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    refuse_live_values(relative_permeability=relative_permeability, length=length, current=current)
    length = checked_length(length)
    angles = rotor_angles(rotor_angle, None, "rotor_angle")
    walls = None if prescribed_magnetic_vector_potential is None else {
        tag: (lambda x, y, t, f=v: f(x, y)) if callable(v) else v
        for tag, v in prescribed_magnetic_vector_potential.items()} \
        if isinstance(prescribed_magnetic_vector_potential, Mapping) else prescribed_magnetic_vector_potential
    rotor, stator, order, band = machine_setup(rotor_mesh, stator_mesh, relative_permeability, permanent_magnet, None,
                                        windings, walls, integration_annulus_radii)
    sides = (rotor, stator)
    currents = {} if current is None else current
    if not isinstance(currents, Mapping):
        raise ValueError("current must map winding names to A")
    unknown = [k for k in currents if k not in order]
    if unknown:
        raise ValueError(f"current names unknown windings {unknown}")
    amps = {w: _number(currents.get(w, 0.0), f"current[{w!r}]") for w in order}
    shifts = band_shift(angles, len(stator.circle))
    steps = (SideStep(stator, 0.0, [], [], length), SideStep(rotor, 0.0, [], [], length))
    loads = []
    for side in (stator, rotor):
        f = side.magnet.copy()
        for w, name in enumerate(side.windings):
            f += side.winding_load[:, w]*amps[name]
        loads.append(f)
    held = wall_values_at(stator, walls, 0.0)
    rhs = [_side_rhs(steps[0], stator, np.zeros(len(stator.mesh.nodes)), held, loads[0], None),
           _side_rhs(steps[1], rotor, np.zeros(len(rotor.mesh.nodes)), np.zeros(0), loads[1], None)]
    a_s = np.zeros((len(angles), len(stator.mesh.nodes)))
    a_r = np.zeros((len(angles), len(rotor.mesh.nodes)))
    for i, shift in enumerate(shifts):
        sol_s, sol_r, b_s, b_r = _coupled(steps, rhs, shift)
        a_s[i, steps[0].inner], a_s[i, stator.circle], a_s[i, stator.walls] = sol_s, b_s, held
        a_r[i, steps[1].inner], a_r[i, rotor.circle] = sol_r, b_r
    if not (np.all(np.isfinite(a_s)) and np.all(np.isfinite(a_r))):
        raise ValueError("the static system is singular or the solution is not finite")
    b_r, b_s = rotor.flux_density(a_r), stator.flux_density(a_s)
    torque = machine_torque(sides, (a_r, a_s), band, length)
    linkage = {}
    for side, a in ((rotor, a_r), (stator, a_s)):
        for w, name in enumerate(side.windings):
            linkage[name] = length*(a @ side.winding_load[:, w])
    energy = side_energy(rotor, b_r, length) + side_energy(stator, b_s, length)
    constant = length*sum(float(np.sum(s.remanent_energy_density*s.area)) for s in sides)
    coenergy = 0.5*length*(a_s @ loads[0] + a_r @ loads[1]) + constant
    frozen = readonly_copy
    return RotatingMachineStaticResult(
        frozen(angles), frozen(a_r), frozen(a_s), frozen(b_r), frozen(b_s), frozen(torque),
        MappingProxyType({name: frozen(linkage[name]) for name in order}), frozen(energy), frozen(coenergy))


def solve_rotating_machine(rotor_mesh, stator_mesh, *, time, rotor_angle, relative_permeability, length,
                           integration_annulus_radii, permanent_magnet=None, windings=None, current=None,
                           electric_potential=None, resistance=None, electrical_conductivity=None, electric_field=None,
                           prescribed_magnetic_vector_potential=None, initial_state="rest",
                           time_integration="bdf2") -> RotatingMachineResult:
    """Transient 2D machine with a turning rotor, in SI; returns a RotatingMachineResult.

    time: (S+1,) instants in s, strictly increasing and uniformly spaced (to rounding), S >= 1.
    rotor_angle: (S+1,) rad or a callback t -> rad, each an integer multiple of the pitch 2 pi / N. A rotor held for
        some steps and then turned gives wrong induced voltages and currents: RotorStepWarning.
    rotor_mesh, stator_mesh, relative_permeability, length, integration_annulus_radii, permanent_magnet, windings:
        as in solve_rotating_machine_static.
    current: {winding: A, a number or a callback t -> A}; electric_potential: {winding: V, a number or a callback},
        the terminal voltage of a voltage-driven winding, which needs resistance {winding: Ohm > 0}; a winding in
        neither carries 0 A; none may be in both. A current-driven winding may have a resistance (it adds R I to its
        terminal voltage).
    electrical_conductivity: {region: S/m} of the solid conductors (each conducting region is one conductor);
        electric_field: {region: V/m, a number or a callback}, its longitudinal field e (default 0: shorted ends).
    prescribed_magnetic_vector_potential: flux walls of the stator {tag: Wb/m or callback (x, y, t) -> Wb/m}.
    initial_state: "rest" (A = 0 at time[0]) or "magnetostatic" (the static solution with the sources at time[0]:
        a voltage-driven winding then carries V/R and a conductor sigma e).
    time_integration: "bdf2" (one backward-Euler step, then BDF2; the default) or "backward_euler".
    """
    refuse_text_values(time=time, relative_permeability=relative_permeability, length=length, current=current,
                electric_potential=electric_potential, resistance=resistance,
                electrical_conductivity=electrical_conductivity, electric_field=electric_field,
                prescribed_magnetic_vector_potential=prescribed_magnetic_vector_potential)
    refuse_live_values(relative_permeability=relative_permeability, length=length,
                 electrical_conductivity=electrical_conductivity, resistance=resistance)
    length = checked_length(length)
    t, dt = _times(time)
    if not isinstance(time_integration, str) or time_integration not in _SCHEMES:
        raise ValueError(f"time_integration must be one of {_SCHEMES}, not {time_integration!r}")
    if not isinstance(initial_state, str) or initial_state not in STARTS:
        raise ValueError(f"initial_state must be one of {STARTS}, not {initial_state!r}")
    angles = rotor_angles(rotor_angle, t, "rotor_angle")
    walls = prescribed_magnetic_vector_potential
    rotor, stator, order, band = machine_setup(rotor_mesh, stator_mesh, relative_permeability, permanent_magnet,
                                        electrical_conductivity, windings, walls, integration_annulus_radii)
    sides = (rotor, stator)
    shifts = band_shift(angles, len(stator.circle))
    if order or rotor.conductors or stator.conductors:
        _warn_jumps(shifts, 2*np.pi/len(stator.circle))
    # sources
    for label, data in (("current", current), ("electric_potential", electric_potential),
                        ("resistance", resistance)):
        if data is not None and not isinstance(data, Mapping):
            raise ValueError(f"{label} must map winding names to values")
        unknown = [k for k in (data or {}) if k not in order]
        if unknown:
            raise ValueError(f"{label} names unknown windings {unknown}")
    both = set(current or {}) & set(electric_potential or {})
    if both:
        raise ValueError(f"windings {sorted(both)} are given both a current and electric_potential")
    ohms = {w: _number(v, f"resistance[{w!r}]", positive=True) for w, v in (resistance or {}).items()}
    driven_by_voltage = [w for w in order if w in (electric_potential or {})]
    missing = [w for w in driven_by_voltage if w not in ohms]
    if missing:
        raise ValueError(f"voltage-driven windings {missing} need a resistance > 0")
    signals = {w: _signal((electric_potential or {})[w], f"electric_potential[{w!r}]") if w in driven_by_voltage
               else _signal((current or {}).get(w, 0.0), f"current[{w!r}]") for w in order}
    conductors = rotor.conductors + stator.conductors
    if electric_field is not None and not isinstance(electric_field, Mapping):
        raise ValueError("electric_field must map conductor region names to V/m")
    unknown = [k for k in (electric_field or {}) if k not in conductors]
    if unknown:
        raise ValueError(f"electric_field names {unknown}, which are not conducting regions")
    fields_at = {k: _signal((electric_field or {}).get(k, 0.0), f"electric_field[{k!r}]") for k in conductors}

    def voltage_set(side):
        return [i for i, w in enumerate(side.windings) if w in driven_by_voltage]

    def loads(side, time_now, static):
        f = side.magnet.copy()
        for i, w in enumerate(side.windings):
            if w in driven_by_voltage:
                if static:
                    f += side.winding_load[:, i]*signals[w](time_now)/ohms[w]
            else:
                f += side.winding_load[:, i]*signals[w](time_now)
        for i, k in enumerate(side.conductors):
            f += side.conductor_load[:, i]*fields_at[k](time_now)
        return f

    n_t = len(t)
    a = {s.label: np.zeros((n_t, len(s.mesh.nodes))) for s in sides}
    rate = {s.label: np.zeros((n_t, len(s.mesh.nodes))) for s in sides}
    amps = {w: np.zeros(n_t) for w in order}
    for w in order:
        if w not in driven_by_voltage:
            amps[w][0] = signals[w](t[0]) if initial_state == "magnetostatic" else 0.0
    cache = {}

    def stepper(c):
        if c not in cache:
            cache[c] = tuple(SideStep(s, c, voltage_set(s) if c else [],
                                       [ohms[s.windings[i]] for i in voltage_set(s)] if c else [], length)
                             for s in (stator, rotor))
        return cache[c]

    def solve(c, k, time_now, history, static):
        st, rt = stepper(c)
        held = wall_values_at(stator, walls, time_now)
        rows = {}
        for step, side in ((st, stator), (rt, rotor)):
            volts = [i for i in step.voltage]
            hist = history[side.label]
            wall_values = held if side is stator else np.zeros(0)
            vrows = np.array([-signals[side.windings[i]](time_now) - length*side.winding_load[:, i] @ hist
                              + c*length*side.winding_load[side.walls, i] @ wall_values for i in volts]) \
                if volts else None
            rows[side.label] = _side_rhs(step, side, hist, held if side is stator else np.zeros(0),
                                         loads(side, time_now, static), vrows)
        sol_s, sol_r, b_s, b_r = _coupled((st, rt), (rows["stator"], rows["rotor"]), k)
        out = {}
        for step, side, sol, b in ((st, stator, sol_s, b_s), (rt, rotor, sol_r, b_r)):
            values = np.zeros(len(side.mesh.nodes))
            values[step.inner] = sol[:len(step.inner)]
            values[side.circle] = b
            if side is stator:
                values[side.walls] = held
            out[side.label] = (values, sol[len(step.inner):])
        return out

    zero_history = {s.label: np.zeros(len(s.mesh.nodes)) for s in sides}
    if initial_state == "magnetostatic":
        out = solve(0.0, shifts[0], t[0], zero_history, True)
        for s in sides:
            a[s.label][0] = out[s.label][0]
        for w in driven_by_voltage:
            amps[w][0] = signals[w](t[0])/ohms[w]
    for step in range(1, n_t):
        if time_integration == "backward_euler" or step == 1:
            c, w1, w2 = 1.0/dt, 1.0/dt, 0.0
        else:
            c, w1, w2 = INJECT["bdf2"]/dt, 2.0/dt, -0.5/dt
        history = {s.label: w1*a[s.label][step - 1] + (w2*a[s.label][step - 2] if step >= 2 else 0.0)
                   for s in sides}
        out = solve(c, shifts[step], t[step], history, False)
        for s in sides:
            values, currents = out[s.label]
            if not np.all(np.isfinite(values)):
                raise ValueError(f"time step {step}: the step system is singular or the solution is not finite")
            a[s.label][step] = values
            rate[s.label][step] = c*values - history[s.label]
            for i, j in enumerate(voltage_set(s)):
                amps[s.windings[j]][step] = currents[i]
        for w in order:
            if w not in driven_by_voltage:
                amps[w][step] = signals[w](t[step])
    # outputs
    flux = {s.label: s.flux_density(a[s.label]) for s in sides}
    torque = machine_torque(sides, (a["rotor"], a["stator"]), band, length)
    linkage, induced, terminal = {}, {}, {}
    for s in sides:
        for i, w in enumerate(s.windings):
            linkage[w] = length*(a[s.label] @ s.winding_load[:, i])
            induced[w] = length*(rate[s.label] @ s.winding_load[:, i])
    for w in order:
        volts = induced[w] + (ohms[w]*amps[w] if w in ohms else 0.0)
        if w in driven_by_voltage:
            volts = np.array([signals[w](ti) for ti in t])
            if initial_state == "rest":
                volts[0] = 0.0
        terminal[w] = volts
    loss = np.zeros(n_t)
    for s in sides:
        if not s.conductors:
            continue
        cells = np.flatnonzero(s.conductor_of >= 0)
        e = np.array([[fields_at[s.conductors[c]](ti) for c in range(len(s.conductors))] for ti in t])
        local = e[:, s.conductor_of[cells], None] - rate[s.label][:, s.mesh.triangles[cells]]
        if initial_state == "rest":
            local[0] = 0.0
        loss += length*np.sum(s.sigma[cells]*s.area[cells]/12*(np.sum(local**2, axis=2) + local.sum(axis=2)**2),
                              axis=1)
    energy = side_energy(rotor, flux["rotor"], length) + side_energy(stator, flux["stator"], length)
    frozen = readonly_copy

    def table(data):
        return MappingProxyType({w: frozen(data[w]) for w in order})
    return RotatingMachineResult(
        frozen(t), frozen(angles), frozen(a["rotor"]), frozen(a["stator"]), frozen(flux["rotor"]),
        frozen(flux["stator"]), frozen(torque), table(linkage), table(amps), table(terminal), table(induced),
        frozen(loss), frozen(energy))
