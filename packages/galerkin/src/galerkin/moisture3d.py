# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Moisture absorbed by a 3D solid (Fick's law) and the stresses of its swelling.

The concentration C (kg/m^3) jumps where two materials meet. The unknown is w = C / C_sat, with C_sat the
concentration a material holds at 100 % relative humidity: Henry's law makes w, a relative humidity, continuous.
With constant coefficients in each material

    C_sat dw/dt = div(D C_sat grad w),

which is heat conduction with conductivity D C_sat and heat capacity C_sat, and it is solved by those solvers.
Metals and dies take up no moisture: name them in ``impermeable_regions`` and they are left out of the diffusion
and of the swelling. The swelling strain is beta (C - C_ref), one way: stress does not move moisture.
"""
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components

from . import _anisotropic3d, _elasticity3d, _solid_elasticity3d
from ._public import ResultSurface, refuse_tagged_text, refuse_text
from ._tetra_materials import has_tensor, positive_tensor, refuse_live_3d, region_property
from .core.checks import finite_scalar, real_array
from .elasticity3d import Elasticity3DResult
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .thermal3d import solve_steady_heat_3d
from .transient_heat3d import solve_transient_heat_3d

__all__ = ["SteadyMoisture3DResult", "TransientMoisture3DResult", "solve_hygrothermal_elasticity_3d",
           "solve_steady_moisture_3d", "solve_transient_moisture_3d"]


@dataclass(frozen=True, eq=False)
class SteadyMoisture3DResult(ResultSurface):
    """relative_humidity (N,), 0 at nodes of impermeable regions alone; moisture_mass, the absorbed kg; and
    inward_moisture_mass_rate (N,) kg/s, positive into the body, zero off the prescribed nodes."""

    relative_humidity: np.ndarray
    moisture_mass: float
    inward_moisture_mass_rate: np.ndarray
    _elements: tuple = field(repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"relative_humidity": "1", "moisture_mass": "kg", "inward_moisture_mass_rate": "kg/s"})

    def moisture_concentration(self):
        """(T, 4) kg/m^3 at the vertices of every tetrahedron: it jumps between materials."""
        return _concentration(self._elements, self.relative_humidity)


@dataclass(frozen=True, eq=False)
class TransientMoisture3DResult(ResultSurface):
    """Read-only histories: time (S,) s, relative_humidity (S, N) and moisture_mass (S,) kg.

    Sample 0 is the initial state as given. inward_moisture_mass_rate (S-1, N) kg/s has one row per interval,
    positive into the body and zero off the prescribed nodes. exposure_mass (kg) is what the mesh stores at once
    when the prescribed humidity replaces the initial one at its nodes; it is zero when they agree and vanishes
    with the mesh size. At every sample

        moisture_mass[k] - moisture_mass[0] = exposure_mass + sum over intervals of dt * sum of the inward rates.
    """

    time: np.ndarray
    relative_humidity: np.ndarray
    moisture_mass: np.ndarray
    exposure_mass: float
    inward_moisture_mass_rate: np.ndarray
    _elements: tuple = field(repr=False, kw_only=True)

    BASIS = "3d"
    UNITS = MappingProxyType({"time": "s", "relative_humidity": "1", "moisture_mass": "kg", "exposure_mass": "kg",
                              "inward_moisture_mass_rate": "kg/s"})

    def moisture_concentration(self, sample_index):
        """(T, 4) kg/m^3 at the vertices of every tetrahedron at one sample: it jumps between materials."""
        return _concentration(self._elements, self.relative_humidity[sample_index])


def _concentration(elements, humidity):
    tets, saturated = elements
    return saturated[:, None] * humidity[tets]


def _impermeable(mesh, regions):
    """The ids of the named regions."""
    if regions is None:
        return []
    names = (regions,) if isinstance(regions, str) else tuple(regions)
    if mesh.regions is None or mesh.region_names is None:
        raise ValueError("impermeable_regions needs mesh.regions and mesh.region_names")
    known = list(mesh.region_names)
    unknown = [n for n in names if n not in known]
    if unknown or len(set(names)) != len(names):
        raise ValueError(f"impermeable_regions must be distinct names of mesh.region_names; unknown {unknown}")
    return [known.index(n) for n in names]


class _Permeable:
    """The permeable tetrahedra as a mesh of their own, and D and C_sat on it."""

    def __init__(self, mesh, impermeable_regions, diffusion_coefficient, saturated_moisture_concentration):
        if not isinstance(mesh, Mesh3D):
            raise TypeError("moisture diffusion takes a galerkin.Mesh3D")
        mesh.check()
        self.mesh = mesh
        sealed = _impermeable(mesh, impermeable_regions)
        self.keep = ~np.isin(mesh.regions, sealed) if sealed else np.ones(mesh.num_tets, dtype=bool)
        if not self.keep.any():
            raise ValueError("impermeable_regions leaves no permeable tetrahedron")
        self.nodes, tets = np.unique(mesh.tets[self.keep], return_inverse=True)
        self.index = np.full(mesh.num_nodes, -1)
        self.index[self.nodes] = np.arange(len(self.nodes))
        regions = names = None
        if mesh.regions is not None and mesh.region_names is not None:
            # every other name of the mesh needs its coefficients, a region without tetrahedra too, as in the heat solves
            used = [i for i in range(len(mesh.region_names)) if i not in sealed]
            names = [mesh.region_names[i] for i in used]
            table = np.zeros(len(mesh.region_names), dtype=int)
            table[used] = np.arange(len(used))
            regions = table[mesh.regions[self.keep]]
        self.part = Mesh3D(mesh.nodes[self.nodes], tets.reshape(-1, 4), regions=regions, region_names=names)
        tensors = has_tensor(diffusion_coefficient)
        diffusion = (self._tensors(diffusion_coefficient, "diffusion_coefficient") if tensors else
                     self._coefficient(diffusion_coefficient, "diffusion_coefficient"))
        self.saturated = self._coefficient(saturated_moisture_concentration, "saturated_moisture_concentration")
        # the solvers take one value or a table by region
        if isinstance(diffusion, Mapping) or isinstance(self.saturated, Mapping):
            of = lambda value, name: value[name] if isinstance(value, Mapping) else value
            self.conductivity = {n: of(diffusion, n) * of(self.saturated, n) for n in self.part.region_names}
        else:
            self.conductivity = diffusion * self.saturated
        self.element_saturated = np.zeros(mesh.num_tets)
        self.element_saturated[self.keep] = region_property(self.part, self.saturated,
                                                            "saturated_moisture_concentration", positive=True)
        self.element_saturated.flags.writeable = False

    def _coefficient(self, value, label):
        refuse_text(label, value)
        refuse_live_3d(value, label)
        entries = value.items() if isinstance(value, Mapping) else [(None, value)]
        for name, entry in entries:
            where = label if name is None else f"{label}[{name!r}]"
            if finite_scalar(entry, where) <= 0:
                raise ValueError(f"{where} must be > 0, got {float(entry):.6g}; name a region that takes up no moisture "
                                 "in impermeable_regions")
        region_property(self.part, value, label, positive=True)      # the names, against the permeable regions
        return ({k: float(v) for k, v in value.items()} if isinstance(value, Mapping) else float(value))

    def _tensors(self, value, label):
        """A diffusion coefficient with a (3, 3) tensor in it: checked entries, a region table's scalars kept."""
        refuse_text(label, value)
        refuse_live_3d(value, label)
        if not isinstance(value, Mapping):
            return positive_tensor(value, label, "m^2/s")
        region_property(self.part, dict.fromkeys(value, 1.0), label, positive=True)      # the names
        scalars = {k: v for k, v in value.items() if not has_tensor(v)}
        for k, v in scalars.items():
            if finite_scalar(v, f"{label}[{k!r}]") <= 0:
                raise ValueError(f"{label}[{k!r}] must be > 0, got {float(v):.6g}; name a region that takes up no "
                                 "moisture in impermeable_regions")
        return {k: float(v) if k in scalars else positive_tensor(v, f"{label}[{k!r}]", "m^2/s") for k, v in value.items()}

    def prescribed(self, values):
        """{node of the part: w} from {node of the mesh: w}."""
        label = "prescribed_relative_humidity"
        refuse_text(label, values)
        refuse_live_3d(values, label)
        if not isinstance(values, Mapping):
            raise ValueError(f"{label} must map exterior node indices to relative humidities")
        exterior = np.zeros(self.mesh.num_nodes, dtype=bool)
        exterior[np.unique(self.mesh.boundary_faces())] = True
        out = {}
        for node, value in values.items():
            if isinstance(node, (bool, np.bool_)) or not isinstance(node, (int, np.integer)):
                raise ValueError(f"{label} keys must be integer node indices")
            if not 0 <= node < self.mesh.num_nodes or not exterior[node]:
                raise ValueError(f"{label} node {node} must lie on the exterior mesh boundary")
            if self.index[node] < 0:
                raise ValueError(f"{label} node {node} belongs to impermeable regions only")
            out[int(self.index[node])] = _fraction(value, f"{label}[{int(node)}]")
        return out

    def spread(self, values):
        """Values on the nodes of the part, (..., n), on all nodes of the mesh; 0 elsewhere."""
        out = np.zeros(values.shape[:-1] + (self.mesh.num_nodes,))
        out[..., self.nodes] = values
        out.flags.writeable = False
        return out

    def mass(self, humidity):
        """The integral of C_sat w over the part."""
        saturated = self.element_saturated[self.keep]
        return float((saturated * self.part.volumes()) @ humidity[self.part.tets].mean(axis=1))

    @property
    def elements(self):
        return np.asarray(self.mesh.tets), self.element_saturated


def _fraction(value, name):
    number = finite_scalar(value, name)
    if not 0 <= number <= 1:
        raise ValueError(f"{name} must lie in [0, 1], got {number:.6g}")
    return number


def solve_steady_moisture_3d(mesh, *, diffusion_coefficient, saturated_moisture_concentration,
                             prescribed_relative_humidity, impermeable_regions=None):
    """Steady relative humidity on a Mesh3D in metres (linear tetrahedra).

    diffusion_coefficient (m^2/s) and saturated_moisture_concentration (kg/m^3, at 100 % relative humidity) are
    positive scalars or mappings over the permeable region names (every name of the mesh that is not in
    impermeable_regions). A diffusion coefficient may be a symmetric positive definite (3, 3) tensor on the global axes,
    alone or in the mapping beside scalars (``galerkin.anisotropic_material.principal_tensor`` makes one from the
    values along the material axes). prescribed_relative_humidity maps exterior
    nodes to values in [0, 1]; every other boundary is sealed. Each connected permeable body needs a prescribed
    node. impermeable_regions names the regions that take up no moisture."""
    part = _Permeable(mesh, impermeable_regions, diffusion_coefficient, saturated_moisture_concentration)
    prescribed = part.prescribed(prescribed_relative_humidity)
    tets = part.part.tets
    edges = tets[:, [[0, 1], [0, 2], [0, 3]]].reshape(-1, 2)
    count, body = connected_components(sparse.coo_matrix((np.ones(len(edges)), edges.T), shape=(len(part.nodes),) * 2),
                                       directed=False)
    loose = np.setdiff1d(np.arange(count), body[list(prescribed)])
    if len(loose):
        cells = body[tets[:, 0]] == loose[0]
        where = "" if part.part.regions is None else (
            " in regions " + repr([part.part.region_names[i] for i in np.unique(part.part.regions[cells])]))
        raise ValueError(f"a permeable body{where} ({int(cells.sum())} tetrahedra) has no prescribed relative humidity, "
                         "so its steady state is not unique")
    heat = solve_steady_heat_3d(part.part, thermal_conductivity=part.conductivity, prescribed_temperature=prescribed)
    return SteadyMoisture3DResult(part.spread(heat.temperature), part.mass(heat.temperature),
                                  part.spread(heat.reaction_heat_rate), _elements=part.elements)


def solve_transient_moisture_3d(mesh, *, diffusion_coefficient, saturated_moisture_concentration, time,
                                initial_relative_humidity, prescribed_relative_humidity=None,
                                impermeable_regions=None):
    """Relative humidity in time on a Mesh3D in metres: backward Euler, linear tetrahedra, consistent storage.

    Coefficients, prescribed values and impermeable_regions as for ``solve_steady_moisture_3d``; the prescribed
    values hold from time[0] on, and without them the body is sealed. time is a strictly increasing sequence of
    at least two seconds. initial_relative_humidity is a scalar or (N,), in [0, 1] (its values at nodes of
    impermeable regions alone are ignored). Where a prescribed value differs from the initial one the exposure
    is sudden: the node takes the prescribed value at once (``exposure_mass`` of the result).

    With intervals shorter than about h^2 / (6 D), h the element size, the values next to a sudden exposure can
    leave [0, 1] by some hundredths (consistent storage matrix); they are returned as they are."""
    part = _Permeable(mesh, impermeable_regions, diffusion_coefficient, saturated_moisture_concentration)
    label = "initial_relative_humidity"
    refuse_text(label, initial_relative_humidity)
    refuse_live_3d(initial_relative_humidity, label)
    refuse_text("time", time)
    given = real_array(initial_relative_humidity, label)
    if given.shape == ():
        given = np.full(mesh.num_nodes, float(given))
    if given.shape != (mesh.num_nodes,):
        raise ValueError(f"{label} must be a scalar or have shape ({mesh.num_nodes},), got {given.shape}")
    given = given[part.nodes]
    outside = ~((given >= 0) & (given <= 1))
    if outside.any():
        node = int(np.argmax(outside))
        raise ValueError(f"{label} must lie in [0, 1], got {given[node]:.6g} at node {part.nodes[node]}")
    prescribed = part.prescribed({} if prescribed_relative_humidity is None else prescribed_relative_humidity)
    start = given.copy()
    start[list(prescribed)] = list(prescribed.values())
    heat = solve_transient_heat_3d(part.part, thermal_conductivity=part.conductivity,
                                   volumetric_heat_capacity=part.saturated, time=time, initial_temperature=start,
                                   prescribed_temperature=prescribed)
    humidity = np.array(heat.temperature)
    humidity[0] = given
    mass = np.array(heat.stored_heat)
    before = part.mass(given)
    exposure = float(mass[0] - before) if np.any(start != given) else 0.0
    mass[0] = before if exposure else mass[0]
    mass.flags.writeable = False
    return TransientMoisture3DResult(heat.time, part.spread(humidity), mass, exposure,
                                     part.spread(heat.reaction_heat_rate), _elements=part.elements)


def _swelling_table(linear, coefficient, saturated, impermeable_regions, anisotropic):
    """beta C_sat per tetrahedron, (T,) or (T, 6): exactly zero in impermeable regions."""
    label = "hygroscopic_expansion_coefficient"
    refuse_live_3d(coefficient, label)
    part = _Permeable(linear, impermeable_regions, 1.0, saturated)
    if anisotropic:
        values = _anisotropic3d.expansion_table(part.part, coefficient, label)
        table = np.zeros((linear.num_tets, 6))
        table[part.keep] = values * part.element_saturated[part.keep, None]
    else:
        if _anisotropic3d.is_directional(coefficient):
            raise ValueError(f"{label} by component needs elasticity_tensor: for an isotropic stiffness pass "
                             "galerkin.anisotropic_material.isotropic_elasticity_tensor(...) instead of "
                             "youngs_modulus and poisson_ratio")
        table = np.zeros(linear.num_tets)
        table[part.keep] = (region_property(part.part, coefficient, label, positive=False)
                            * part.element_saturated[part.keep])
    table.flags.writeable = False
    return table


def solve_hygrothermal_elasticity_3d(
        mesh, *, relative_humidity, saturated_moisture_concentration, hygroscopic_expansion_coefficient,
        impermeable_regions=None, stress_free_relative_humidity=0.0, temperature=None, stress_free_temperature=None,
        linear_expansion_coefficient=None, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None,
        prescribed_displacement, body_force_density=None, traction=None, bonded_interfaces=None,
        interface_normal_stiffness=None, interface_tangential_stiffness=None, preconditioner="diagonal",
        direct_fallback=True):
    """Stresses of a solid that swells with moisture and, optionally, expands with temperature.

    The free strain is beta C_sat (w - w_ref) + alpha (T - T_ref). relative_humidity w is one state of a moisture
    solve: finite values in mesh node order (the original vertices, or all nodes of a QuadraticMesh3D), not held
    to [0, 1] because a diffusion solve with short intervals can leave it. saturated_moisture_concentration
    (kg/m^3) and hygroscopic_expansion_coefficient beta (m^3/kg) are scalars or mappings over the permeable
    region names; with elasticity_tensor, beta may have six components as linear_expansion_coefficient may.
    impermeable_regions do not swell, whatever the humidity at the nodes they share.
    stress_free_relative_humidity is a scalar. Give temperature, stress_free_temperature and
    linear_expansion_coefficient together or not at all. The mechanical arguments and the result are those of
    ``solve_thermoelasticity_3d``."""
    _elasticity3d.preconditioner_option(preconditioner)
    for name, value in (
            ("relative_humidity", relative_humidity),
            ("saturated_moisture_concentration", saturated_moisture_concentration),
            ("hygroscopic_expansion_coefficient", hygroscopic_expansion_coefficient),
            ("stress_free_relative_humidity", stress_free_relative_humidity), ("temperature", temperature),
            ("stress_free_temperature", stress_free_temperature),
            ("linear_expansion_coefficient", linear_expansion_coefficient), ("youngs_modulus", youngs_modulus),
            ("poisson_ratio", poisson_ratio), ("elasticity_tensor", elasticity_tensor),
            ("prescribed_displacement", prescribed_displacement), ("body_force_density", body_force_density)):
        refuse_text(name, value)
    refuse_tagged_text("traction", traction)
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("hygrothermal elasticity takes a Mesh3D or QuadraticMesh3D")
    heat = {"temperature": temperature, "stress_free_temperature": stress_free_temperature,
            "linear_expansion_coefficient": linear_expansion_coefficient}
    missing = [name for name, value in heat.items() if value is None]
    if 0 < len(missing) < 3:
        raise ValueError(f"give temperature, stress_free_temperature and linear_expansion_coefficient together: "
                         f"{' and '.join(missing)} missing")
    quadratic = isinstance(mesh, QuadraticMesh3D)
    linear = mesh.linear_mesh if quadratic else mesh
    anisotropic = elasticity_tensor is not None
    refuse_live_3d(relative_humidity, "relative_humidity")
    humidity = real_array(relative_humidity, "relative_humidity")
    if humidity.shape not in ((linear.num_nodes,), (mesh.num_nodes,)):
        raise ValueError(f"relative_humidity must have shape ({linear.num_nodes},)"
                         + (f" or ({mesh.num_nodes},)" if quadratic else "")
                         + f" in mesh node order, got {humidity.shape}")
    change = humidity - finite_scalar(stress_free_relative_humidity, "stress_free_relative_humidity")
    change.flags.writeable = False
    swelling = _swelling_table(linear, hygroscopic_expansion_coefficient, saturated_moisture_concentration,
                               impermeable_regions, anisotropic)
    delta = alpha = None
    if not missing:
        nodal = _solid_elasticity3d.temperature_field(mesh, temperature)
        reference, alpha, _ = _solid_elasticity3d.thermal_inputs(mesh, stress_free_temperature,
                                                                  linear_expansion_coefficient, None, anisotropic)
        delta = nodal - reference
        delta.flags.writeable = False
    system = _solid_elasticity3d.equilibrium(
        mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, elasticity_tensor=elasticity_tensor,
        prescribed_displacement=prescribed_displacement, body_force_density=body_force_density, traction=traction,
        bonded_interfaces=bonded_interfaces, interface_normal_stiffness=interface_normal_stiffness,
        interface_tangential_stiffness=interface_tangential_stiffness, preconditioner=preconditioner,
        direct_fallback=direct_fallback)
    strain = _solid_elasticity3d.free_strain(system, mesh, change, swelling)
    if delta is not None:
        strain = strain + _solid_elasticity3d.free_strain(system, mesh, delta, alpha)
    return Elasticity3DResult(**system.fields(strain, temperature_delta=delta, expansion=alpha,
                                              swelling=(change, swelling)))
