# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Average-acceleration Newmark dynamics of linear elastic P1 tetrahedra."""
from collections import OrderedDict
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from . import _elasticity3d
from ._public import ResultSurface, refuse_text
from ._rigid_motion3d import RigidCoordinates
from ._solid_section3d import measure_section
from ._solid_section_field3d import snapshot_geometry
from .elasticity3d import SectionResultant3D
from ._tetra_materials import region_property
from .core.checks import optional_nonnegative_scalar, real_array, sample_indices as _sample_indices

__all__ = ["StructuralTransient3DResult", "solve_structural_transient_3d"]


@dataclass(frozen=True, eq=False)
class StructuralTransient3DResult(ResultSurface):
    """Selected endpoint fields and energies accumulated from the first input time.

    rounding_correction is () when the path needed no correction against the element stresses. Otherwise it is the largest
    size of what one step left uncorrected, relative to the velocity and to its strain rate.
    """

    time: np.ndarray
    sample_indices: tuple[int, ...]
    displacement: np.ndarray
    velocity: np.ndarray
    acceleration: np.ndarray
    stress: np.ndarray
    applied_force: np.ndarray
    reaction_force: np.ndarray
    kinetic_energy: np.ndarray
    strain_energy: np.ndarray
    dissipated_energy: np.ndarray
    external_work: np.ndarray
    rounding_correction: tuple = ()
    _section_mesh: object | None = field(default=None, repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "displacement": "m", "velocity": "m/s", "acceleration": "m/s^2",
                              "stress": "Pa", "applied_force": "N", "reaction_force": "N", "kinetic_energy": "J",
                              "strain_energy": "J", "dissipated_energy": "J", "external_work": "J",
                              "rounding_correction": "1"})


    def section_resultant(self, *, sample_index, position, outward_normal, moment_origin=None, regions=None):
        """Integrate the elastic stress at a saved input time index on an oriented plane.

        Position and moment origin are in metres. The returned tractions are from
        the physical elastic Cauchy stress of this P1 solid.
        """
        if self._section_mesh is None:
            raise ValueError("section_resultant requires a solved three-dimensional solid")
        if isinstance(sample_index, (bool, np.bool_)) or not isinstance(sample_index, (int, np.integer)):
            raise ValueError("sample_index must be an integer from the saved time indices")
        try:
            row = self.sample_indices.index(sample_index)
        except ValueError:
            raise ValueError("sample_index must be one of the saved time indices") from None

        def stress_at(elements, barycentric):
            return self.stress[row, elements]

        values = measure_section(self._section_mesh, stress_at, position=position, outward_normal=outward_normal,
                                 moment_origin=moment_origin, regions=regions)
        return SectionResultant3D(**values)


class _Loads:
    def __init__(self, mesh, volumes, steps, body, traction):
        self.constant = np.zeros((mesh.num_nodes, 3))
        self.varying = []
        if body is not None:
            self._add(mesh.tets, volumes, steps, body, "body_force_density")
        if traction is not None:
            if not isinstance(traction, Mapping):
                raise ValueError("traction must map exterior face tags to Cartesian loads")
            for tag, value in traction.items():
                faces, areas = _elasticity3d.traction_geometry(mesh, tag)
                self._add(faces, areas, steps, value, f"traction[{tag!r}]")

    def _add(self, cells, measure, steps, value, name):
        nodes, inverse = np.unique(cells, return_inverse=True)
        size = cells.shape[1]
        weights = np.bincount(inverse.ravel(), weights=np.repeat(measure / size, size))[:, None]
        if not callable(value):
            value = real_array(value, name)
            if value.shape == (3,):
                self.constant[nodes] += weights * value
                return
            if value.shape != (steps, 3):
                raise ValueError(f"{name} must have shape (3,) or ({steps}, 3), or be a function of time")
        self.varying.append((nodes, weights, value, name))

    def at(self, index, time):
        force = self.constant.copy()
        for nodes, weights, value, name in self.varying:
            if callable(value):
                vector = value(float(time))
                refuse_text(name, vector)
                vector = real_array(vector, name)
                if vector.shape != (3,):
                    raise ValueError(f"{name} callback must return a Cartesian vector of three components")
            else:
                vector = value[index]
            force[nodes] += weights * vector
        if not np.all(np.isfinite(force)):
            raise ValueError("assembled transient structural load exceeds floating-point range")
        return force.ravel()


def _factor(matrix):
    diagonal = matrix.diagonal()
    if not np.all(np.isfinite(matrix.data)) or not np.all(diagonal > 0.):
        raise ValueError("structural time integration needs finite operators with positive diagonal")
    scale = 1. / np.sqrt(diagonal)
    scaling = sparse.diags(scale)
    try:
        lu = splu((scaling @ matrix @ scaling).tocsc())
    except RuntimeError as exc:
        raise ValueError("structural time integration operator is numerically singular") from exc

    def solve(rhs):
        x = scale * lu.solve(scale * rhs)
        if not np.all(np.isfinite(x)):
            raise ValueError("structural time integration exceeds floating-point range")
        return x

    return solve


def _initial(value, name, mesh, fixed, free):
    if value is None:
        return np.zeros(free.size)
    array = real_array(value, name)
    if array.shape != (mesh.num_nodes, 3):
        raise ValueError(f"{name} must have shape ({mesh.num_nodes}, 3)")
    if np.any(array.ravel()[fixed] != 0.):
        raise ValueError(f"{name} must vanish on every prescribed component")
    return array.ravel()[free]


def _uniform_interval(times, intervals):
    if intervals.size < 2:
        return None
    with np.errstate(over="ignore", invalid="ignore"):
        span = times[-1] - times[0]
        nominal = span / intervals.size
        affine = np.linspace(times[0], times[-1], times.size)
        rounding = 4 * np.abs(np.spacing(np.maximum(np.abs(times), np.abs(affine))))
    if (np.isfinite(nominal) and np.all(np.abs(times - affine) <= rounding)
            and np.max(np.abs(intervals - nominal)) <= 1e-10 * nominal):
        return float(nominal)
    return None


class _Unresolved(ValueError):
    """A step or an endpoint whose forces do not balance to the tolerance."""


class _Dynamics:
    #: whether every elastic force is that of the element stresses and every step is corrected against it
    corrected = False

    def __init__(self, mesh, young, poisson, density, prescribed, alpha, beta, nominal):
        self.mesh = mesh
        self.gradients, self.volumes = _elasticity3d.element_geometry(mesh)
        young, poisson, self.shear, self.lame = _elasticity3d.elastic_moduli(mesh, young, poisson)
        self.bulk = young / (3 * (1 - 2 * poisson))
        density = region_property(mesh, density, "mass_density", positive=True)
        self.fixed, self.free = _elasticity3d.supported_dofs(mesh, prescribed, allow_rigid_modes=True)
        self.k = _elasticity3d.stiffness_matrix(mesh, self.gradients, self.volumes, self.shear, self.lame)[:, self.free]
        self.m = _elasticity3d.mass_matrix(mesh, density)[:, self.free]
        self.nodal_mass = self.m
        self.coordinates = RigidCoordinates(mesh, self.free)
        self.kf, self.mf = self.k[self.free], self.m[self.free]
        # Endpoint equilibrium already supplies physical nodal forces. Its
        # mass solve is best conditioned in the original nodal coordinates.
        self.mass_solve = _factor(self.mf) if self.free.size else None
        transform = self.coordinates.transform
        if transform is not None:
            # Prescribed displacements are zero. Test physical mass forces on
            # all coordinates, but assemble stiffness on deformations alone.
            self.m = (self.m @ transform).tocsr()
            self.mf = (transform.T @ self.m[self.free]).tocsr()
            self.k = self.k.multiply(self.coordinates.elastic).tocsr()
            self.k.eliminate_zeros()
            self.kf = self.k[self.free].multiply(self.coordinates.elastic[:, None]).tocsr()
            self.kf.eliminate_zeros()
        self.alpha, self.beta = alpha, beta
        self.factors = OrderedDict()
        self.nominal = nominal
        self.left = np.zeros(2)

    def correct_every_step(self):
        """Take the elastic forces from the element stresses, without the rounding of the assembled stiffness."""
        self.corrected, self.acceleration, self.unbalanced = True, None, 0.
        bodies = _elasticity3d.solid_components(self.mesh)[1][self.mesh.tets[:, 0]]
        self.similar = _elasticity3d.similar_elements(self.volumes, self.mesh.regions, bodies)
        self.magnitudes = abs(self.kf), abs(self.mf)

    def _rounding(self, stiffness, mass):
        """The largest force that the last digits of the coordinates explain, for the weighted sizes [(weight, coordinates)]
        that the stiffness and the mass act on."""
        sizes = [matrix @ sum(weight * np.abs(x) for weight, x in terms)
                 for matrix, terms in zip(self.magnitudes, (stiffness, mass))]
        return _elasticity3d.ROUNDING_RESIDUAL * np.max(sizes[0] + sizes[1], initial=0.)

    def _elastic_forces(self, x):
        """(3N,) forces of the element stresses at the coordinates ``x``."""
        return _elasticity3d.stress_forces(self.mesh, self.nodal(x, elastic=True), self.gradients, self.volumes, self.shear,
                                           self.lame).ravel()

    def _stiffness(self, x):
        """The elastic forces that load the coordinates; no strain, hence no force, goes with a rigid one."""
        return self._elastic_forces(x)[self.free] * self.coordinates.elastic if self.corrected else self.kf @ x

    def _correct(self, solve, solution, v, mw, kw, rhs):
        """``solution`` of the step corrected until it settles; what is left goes to ``left``."""
        solution = solution.copy()

        def correction():
            step = solve(mw * (self.mf @ solution) + kw * self._stiffness(solution) - rhs)
            # A velocity change near zero is not judged by itself: the motion is the larger of it and the velocity.
            motions = [(np.max(np.abs(self.nodal(x)), initial=0.), x) for x in (solution, v)]
            scale, motion = max(motions, key=lambda found: found[0])
            sizes = _elasticity3d.correction_sizes(
                self.nodal(step, elastic=True), self.nodal(motion, elastic=True), scale, self.mesh.tets, self.similar,
                _elasticity3d.vertex_slopes(self.gradients))
            moved = np.max(np.abs(self.nodal(step)), initial=0.)
            return step, np.array([moved / scale if moved else 0., sizes[1]])

        def apply(step):
            np.subtract(solution, step, out=solution)

        sizes = _elasticity3d.refine(*correction(), apply, correction)
        self.left = np.maximum(self.left, _elasticity3d.accepted_rounding(
            sizes, "structural time step", ("velocity", "strain rate")))
        return solution

    def _weights(self, dt):
        half = dt / 2
        # The midpoint operator is M + h C + h² K with h = dt/2.
        # For large h divide the entire equation by h² before assembly.
        if half > 1.:
            q = 1. / half
            unit, square = q * q, 1.
        else:
            q = half
            unit, square = 1., q * q
        mass_weight = unit + q * self.alpha
        stiffness_weight = square + q * self.beta
        if not np.all(np.isfinite([mass_weight, stiffness_weight])) or unit == 0. or square == 0.:
            raise ValueError("structural time step or damping exceeds the resolvable range")
        return unit, q, mass_weight, stiffness_weight

    def _step_factor(self, dt):
        if dt in self.factors:
            self.factors.move_to_end(dt)
            return self.factors[dt]
        unit, q, mw, kw = self._weights(dt)
        # For small steps solve directly for the velocity change. For large
        # steps solve for the midpoint velocity, which can be close to zero.
        small = q * self.alpha <= unit and np.all(kw * self.kf.diagonal() <= unit * self.mf.diagonal())
        if len(self.factors) == 2:
            self.factors.popitem(last=False)
        entry = _factor(mw * self.mf + kw * self.kf), mw, kw, small
        self.factors[dt] = entry
        return entry

    def step(self, dt, u, v, mean_force):
        if not self.free.size:
            return u, v, v
        unit, q, mw, kw = self._weights(dt)
        solve, reference_m, reference_k, small = self._step_factor(self.nominal or float(dt))
        driving = q * (mean_force - self._stiffness(u))
        if small:
            rhs = driving - (q * self.alpha) * (self.mf @ v) - kw * self._stiffness(v)
        else:
            # The inherited rigid velocity has an exact midpoint contribution
            # (unit/mw) * v_rigid because K annihilates it. Solve only for
            # the remainder. Passing the full rigid velocity through the LU
            # can leak roundoff into stiff elastic modes and their damping.
            rhs = driving + unit * (self.mf @ (v * self.coordinates.elastic))
        solution = solve(rhs)
        if mw != reference_m or kw != reference_k:
            # A representationally uniform grid reuses the nominal factor.
            # Correct for the true interval's coefficients; its relative
            # matrix perturbation is O(1e-10) or less on this path.
            correction = (reference_m - mw) * (self.mf @ solution) + (reference_k - kw) * (self.kf @ solution)
            solution += solve(correction)
        if self.corrected:
            solution = self._correct(solve, solution, v, mw, kw, rhs)
        inertia = mw * (self.mf @ solution)
        elastic = kw * self._stiffness(solution)
        scale = np.max(np.abs(inertia) + np.abs(elastic) + np.abs(rhs))
        limit = 1e-8 * scale
        if self.corrected:
            rounding = self._rounding([(kw, solution), (q, u), (kw, v)], [(mw, solution), (unit, v)])
            limit = max(limit, rounding)
            # what a step may leave is twice that, per unit of force, in the balance of its end; steps add up at random
            self.unbalanced = np.hypot(self.unbalanced, 2 * rounding / q)
        if not np.isfinite(scale) or np.max(np.abs(inertia + elastic - rhs)) > limit:
            raise _Unresolved("transient structural step equilibrium is unresolved at this time step and material contrast")
        if not small and self.coordinates.transform is not None:
            rigid = ~self.coordinates.elastic
            solution[rigid] += (unit / mw) * v[rigid]
        midpoint = v + solution if small else solution
        next_v = v + 2 * solution if small else 2 * solution - v
        if self.corrected:
            # The mean of the accelerations at both ends is the change of the velocity over the step.
            self.acceleration = 4 * (solution if small else solution - v) / dt - self.acceleration
        return u + dt * midpoint, next_v, midpoint

    def nodal(self, x, *, elastic=False):
        vector = np.zeros(3 * self.mesh.num_nodes)
        vector[self.free] = x * self.coordinates.elastic if elastic else self.coordinates.physical(x)
        if not np.all(np.isfinite(vector)):
            raise ValueError("structural nodal field exceeds floating-point range")
        return vector.reshape(-1, 3)

    def elasticity(self, x, *, stress=False):
        values = self.nodal(x, elastic=True)[self.mesh.tets]
        differences = values[:, 1:] - values[:, :1]
        gradient = np.einsum("tai,taj->tij", differences, self.gradients[:, 1:])
        strain = (gradient + gradient.swapaxes(1, 2)) * .5
        trace = np.trace(strain, axis1=1, axis2=2)
        deviator = strain - (trace / 3)[:, None, None] * np.eye(3)
        density = self.shear * np.einsum("tij,tij->t", deviator, deviator) + .5 * self.bulk * trace**2
        energy = float(self.volumes @ density)
        if stress:
            sigma = 2 * self.shear[:, None, None] * deviator + (self.bulk * trace)[:, None, None] * np.eye(3)
            return energy, sigma
        return energy

    def equilibrium(self, u, v, force):
        stiffness = self._elastic_forces if self.corrected else self.k.dot
        elastic = stiffness(u)
        damping = self.alpha * (self.m @ v) + self.beta * stiffness(v)
        rhs = force - elastic - damping
        acceleration = np.zeros_like(force)
        if self.corrected and self.acceleration is not None:
            # Solving for it would amplify the last digits of the displacement by the highest frequencies of the mesh.
            acceleration[self.free] = self.coordinates.physical(self.acceleration)
        elif self.free.size:
            acceleration[self.free] = self.mass_solve(rhs[self.free])
        if self.corrected and self.acceleration is None:
            self.acceleration = self.coordinates.encode(acceleration[self.free])
        inertia = self.nodal_mass @ acceleration[self.free]
        residual = inertia - rhs
        scale = np.abs(inertia) + np.abs(force) + np.abs(elastic) + np.abs(damping)
        limit = 1e-9 * np.max(scale[self.free], initial=0.)
        if self.corrected and self.free.size:
            limit = max(limit, self.unbalanced + self._rounding([(1., u), (self.beta, v)],
                                                                [(1., self.acceleration), (self.alpha, v)]))
        if (not np.all(np.isfinite(residual)) or not np.all(np.isfinite(scale))
                or np.max(np.abs(residual[self.free]), initial=0.) > limit):
            raise _Unresolved("transient structural free force equilibrium is unresolved")
        reaction = np.zeros_like(force)
        reaction[self.fixed] = residual[self.fixed]
        return acceleration.reshape(-1, 3), reaction.reshape(-1, 3)


def _integrate(system, loads, times, intervals, indices, u, v):
    """The saved fields and energies of the path from the coordinates ``u`` and ``v`` at the first time."""
    mesh, alpha, beta = system.mesh, system.alpha, system.beta
    count = len(indices)
    outputs = {name: np.empty((count, mesh.num_nodes, 3))
               for name in ("displacement", "velocity", "acceleration", "applied_force", "reaction_force")}
    outputs["stress"] = np.empty((count, mesh.num_tets, 3, 3))
    for name in ("kinetic_energy", "strain_energy", "dissipated_energy", "external_work"):
        outputs[name] = np.empty(count)
    selected = {step: row for row, step in enumerate(indices)}
    total = np.zeros(2)
    compensation = np.zeros(2)
    absolute_work = 0.
    initial_energy = system.elasticity(u) + .5 * (v @ (system.mf @ v))
    if not np.isfinite(initial_energy):
        raise ValueError("initial structural energy exceeds floating-point range")
    previous_force = None
    for i, t in enumerate(times):
        force = loads.at(i, t)
        free_force = system.coordinates.load(force[system.free])
        if i:
            dt = intervals[i - 1]
            mean = .5 * previous_force + .5 * free_force
            u, v, midpoint = system.step(dt, u, v, mean)
            loss = alpha * (midpoint @ (system.mf @ midpoint)) if alpha else 0.
            if beta:
                loss += 2 * beta * system.elasticity(midpoint)
            work = dt * (midpoint @ mean)
            absolute_work += abs(work)
            increments = np.array([dt * loss, work]) - compensation
            updated = total + increments
            compensation = (updated - total) - increments
            total = updated
            if not all(np.all(np.isfinite(x)) for x in (u, v, total, absolute_work)):
                raise ValueError(f"transient structural solution exceeds floating-point range at {t:g} s")
        previous_force = free_force
        if i == 0 or i in selected:
            acceleration, reaction = system.equilibrium(u, v, force)
        if i in selected:
            row = selected[i]
            energy, stress = system.elasticity(u, stress=True)
            kinetic = .5 * (v @ (system.mf @ v))
            if not np.all(np.isfinite(stress)) or not np.all(np.isfinite([energy, kinetic])):
                raise ValueError(f"transient structural stress or energy exceeds floating-point range at {t:g} s")
            budget = kinetic + energy + total[0] - initial_energy - total[1]
            scale = max(kinetic, energy, total[0], initial_energy, absolute_work)
            if not np.isfinite(budget) or abs(budget) > 1e-7 * scale:
                raise _Unresolved(f"transient structural energy balance is unresolved at {t:g} s")
            outputs["displacement"][row], outputs["velocity"][row] = system.nodal(u), system.nodal(v)
            outputs["acceleration"][row], outputs["reaction_force"][row] = acceleration, reaction
            outputs["applied_force"][row], outputs["stress"][row] = force.reshape(-1, 3), stress
            outputs["kinetic_energy"][row], outputs["strain_energy"][row] = kinetic, energy
            outputs["dissipated_energy"][row], outputs["external_work"][row] = total
    return outputs


def solve_structural_transient_3d(
    mesh, *, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement, time, initial_displacement=None,
    initial_velocity=None, body_force_density=None, traction=None, mass_proportional_damping_coefficient=None,
    stiffness_proportional_damping_coefficient=None, sample_indices=None,
):
    """Integrate M a + C v + K u = f with average-acceleration Newmark on P1 tetrahedra.

    Supply finite, strictly increasing times in s. At each endpoint a body load
    in N/m³ and each exterior tag's traction in Pa can be a constant (3,) vector,
    a (len(time), 3) array, or callback(time_in_seconds) returning a vector.
    Mass density (kg/m³), Young's modulus (Pa) and Poisson's ratio can vary by
    region. Initial displacement (m) and velocity (m/s) have shape (N, 3) and
    default to zero. Prescribed components remain fixed at zero and the empty
    mapping permits free-body motion. Rayleigh damping is alpha M + beta K with
    nonnegative coefficients in 1/s and s, respectively. None means zero.

    Optional strictly increasing sample_indices select stored endpoint rows.
    Forces, motions and elastic stresses have leading sample axes. External
    work and dissipated energy (J) accumulate from the first input time using
    every interval's mean endpoint load and midpoint velocity.

    A path that the rounding of the assembled stiffness unbalances, as in a slender body, is taken again from the start
    with every step corrected against the element stresses; load callbacks are then evaluated twice.
    """
    for name, value in (("time", time), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("mass_density", mass_density), ("prescribed_displacement", prescribed_displacement),
                        ("initial_displacement", initial_displacement), ("initial_velocity", initial_velocity),
                        ("body_force_density", body_force_density), ("traction", traction),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient)):
        refuse_text(name, value)
    times = real_array(time, "time")
    with np.errstate(over="ignore"):
        intervals = np.diff(times) if times.ndim == 1 else np.empty(0)
    if times.ndim != 1 or not times.size or not np.all(np.isfinite(intervals) & (intervals > 0)):
        raise ValueError("time must be a nonempty, strictly increasing one-dimensional sequence of finite seconds")
    indices = _sample_indices(sample_indices, len(times))
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient")
    beta = optional_nonnegative_scalar(stiffness_proportional_damping_coefficient, "stiffness_proportional_damping_coefficient")
    nominal = _uniform_interval(times, intervals)
    system = _Dynamics(mesh, youngs_modulus, poisson_ratio, mass_density, prescribed_displacement, alpha, beta, nominal)
    loads = _Loads(mesh, system.volumes, len(times), body_force_density, traction)
    u = _initial(initial_displacement, "initial_displacement", mesh, system.fixed, system.free)
    v = _initial(initial_velocity, "initial_velocity", mesh, system.fixed, system.free)
    u, v = system.coordinates.encode(u), system.coordinates.encode(v)
    def path():
        return _integrate(system, loads, times, intervals, indices, u, v)
    try:
        outputs = path()
    except _Unresolved as exc:
        # In a slender body the rounding of the assembled stiffness alone unbalances a step. Take the whole path again, so
        # that no error of its earlier steps stays.
        system.correct_every_step()
        try:
            outputs = path()
        except ValueError as again:
            raise ValueError(f"{exc}; with every step corrected against the element stresses: {again}") from again
        outputs["rounding_correction"] = tuple(float(v) for v in system.left)
    outputs["time"] = times[list(indices)]
    for array in outputs.values():
        if isinstance(array, np.ndarray):
            array.flags.writeable = False
    return StructuralTransient3DResult(sample_indices=indices, _section_mesh=snapshot_geometry(mesh), **outputs)
