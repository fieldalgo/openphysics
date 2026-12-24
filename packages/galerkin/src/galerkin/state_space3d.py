# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small state-space models of linear 3D problems, with named inputs that vary in time and named outputs.

Heat: the semidiscrete problem E T' + A T = B u + f is projected from both sides on a rational block Krylov space, the
solutions at s = 0 and at real points 1/t over the stated time range. A and E are symmetric and positive definite and stay so,
hence no state of the model can grow, and the steady response to every input is that of the full mesh. In modal form

    x' = -decay_rate x + input_matrix u,    y = output_matrix x + output_offset.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse
from scipy.sparse.linalg import splu

from . import _thermal3d
from ._public import ResultSurface, refuse_text
from ._tetra_materials import region_property
from .assembly3d import assemble_mass_3d as _assemble_mass_3d
from .assembly3d import assemble_stiffness_3d as _assemble_stiffness_3d
from .core.checks import finite_scalar, real_array
from .coupling.transfer3d import SourceIndex
from .mesh3d import Mesh3D

__all__ = ["AmbientTemperatureInput", "HeatFluxInput", "HeatRateInput", "HeatSourceInput", "MeanTemperatureOutput",
           "PointTemperatureOutput", "StateSpaceModel", "StateSpaceRangeWarning", "StateSpaceSimulation", "reduce_heat_3d"]

#: a vector is dropped when less than this fraction of it is new
DEPENDENT = 1e-10
#: frequencies per model at which the full problem is solved for the error estimate
CHECKS = 9
#: a start counts as steady when its distance from the steady state is below this part of both
STEADY = 1e-6
#: an output that a start field moves by less than this part of what its size allows is not moved: rounding
NO_RESPONSE = 1e-9
#: numbers of nonzero expansion points tried in turn; each set holds the one before it
POINTS = (2, 3, 5, 9, 17, 33)


class StateSpaceRangeWarning(RuntimeWarning):
    """A state-space model is used faster than the time range it was built for."""


def _tag(value):
    if not isinstance(value, str):
        raise ValueError("faces must be an exterior face tag")
    return value


def _one_place(faces, region):
    if (faces is None) == (region is None):
        raise ValueError("give either faces (an exterior face tag) or region (a region name)")
    for value in (faces, region):
        if value is not None and not isinstance(value, str):
            raise ValueError("faces and region are names")


@dataclass(frozen=True)
class HeatRateInput:
    """A total heat rate in W, positive into the body, spread evenly over the ``faces`` of a tag or the volume of a ``region``."""

    faces: str | None = None
    region: str | None = None
    unit = "W"

    def __post_init__(self):
        _one_place(self.faces, self.region)


@dataclass(frozen=True)
class HeatFluxInput:
    """A heat flux in W/m^2, positive into the body, on the ``faces`` of a tag."""

    faces: str
    unit = "W/m^2"

    def __post_init__(self):
        _tag(self.faces)


@dataclass(frozen=True)
class HeatSourceInput:
    """A heat source density in W/m^3 in a ``region``, or in the whole body."""

    region: str | None = None
    unit = "W/m^3"

    def __post_init__(self):
        if self.region is not None and not isinstance(self.region, str):
            raise ValueError("region is a region name")


@dataclass(frozen=True)
class AmbientTemperatureInput:
    """The ambient temperature in K of convection with ``heat_transfer_coefficient`` (W/(m^2 K), constant) on ``faces``."""

    faces: str
    heat_transfer_coefficient: float = field(kw_only=True)
    unit = "K"

    def __post_init__(self):
        _tag(self.faces)
        refuse_text("heat_transfer_coefficient", self.heat_transfer_coefficient)
        value = finite_scalar(self.heat_transfer_coefficient, "heat_transfer_coefficient")
        if value <= 0:
            raise ValueError("heat_transfer_coefficient must be positive")
        object.__setattr__(self, "heat_transfer_coefficient", value)


@dataclass(frozen=True, eq=False)
class PointTemperatureOutput:
    """The temperature in K at ``position`` (m), interpolated in the tetrahedron that holds it."""

    position: np.ndarray = field(kw_only=True)
    unit = "K"

    def __post_init__(self):
        refuse_text("position", self.position)
        value = real_array(self.position, "position")
        if value.shape != (3,):
            raise ValueError("position must be a Cartesian vector of three components")
        object.__setattr__(self, "position", value)


@dataclass(frozen=True)
class MeanTemperatureOutput:
    """The mean temperature in K over the ``faces`` of a tag, or over the volume of a ``region``."""

    faces: str | None = None
    region: str | None = None
    unit = "K"

    def __post_init__(self):
        _one_place(self.faces, self.region)


@dataclass(frozen=True, eq=False)
class StateSpaceSimulation(ResultSurface):
    """``output`` (time, output) in the units and order of the model, and the states (time, state) for ``rebuild``."""

    time: np.ndarray
    output: np.ndarray
    state: np.ndarray

    BASIS = "reduced"
    UNITS = MappingProxyType({"time": "s"})


@dataclass(frozen=True, eq=False)
class StateSpaceModel(ResultSurface):
    """x' = -decay_rate x + input_matrix u, y = output_matrix x + output_offset, x(0) = initial_state.

    Rows and columns follow ``input_names`` and ``output_names``; u and y are in ``input_units`` and ``output_units``. The model was built
    for responses between the two times of ``time_range`` (s) after a change of an input. ``estimated_relative_error``
    (output, input) is the largest difference from the full mesh in the frequency response at ``checked_frequency`` (Hz), relative to
    the largest response of that pair. ``estimated_relative_error_of_start`` (output,) is the same for the decay of the initial temperature, whose
    transform is multiplied by the angular frequency. Both are measured there and are not bounds.
    """

    decay_rate: np.ndarray
    input_matrix: np.ndarray
    output_matrix: np.ndarray
    output_offset: np.ndarray
    initial_state: np.ndarray
    input_names: tuple
    input_units: tuple
    output_names: tuple
    output_units: tuple
    time_range: tuple
    checked_frequency: np.ndarray
    estimated_relative_error: np.ndarray
    estimated_relative_error_of_start: np.ndarray
    _shapes: np.ndarray | None = field(default=None, repr=False, kw_only=True)
    _offset: np.ndarray | None = field(default=None, repr=False, kw_only=True)

    BASIS = "reduced"
    UNITS = MappingProxyType({"decay_rate": "1/s", "time_range": "s", "checked_frequency": "Hz", "estimated_relative_error": "1",
                              "estimated_relative_error_of_start": "1"})

    @property
    def order(self):
        """Number of states."""
        return len(self.decay_rate)

    def _warn_fast(self, what):
        warnings.warn(f"{what}; the model was built for responses {self.time_range[0]:.3g} s to {self.time_range[1]:.3g} s after a change of "
                      "an input and is less accurate before", StateSpaceRangeWarning, stacklevel=3)

    def frequency_response(self, *, frequency):
        """(output, input, frequency) complex amplitudes per unit input at ``frequency`` (Hz), for the time factor exp(-i omega t)."""
        refuse_text("frequency", frequency)
        omega = 2 * np.pi * np.atleast_1d(real_array(frequency, "frequency"))
        if omega.ndim != 1 or np.any(omega < 0):
            raise ValueError("frequency must be a sequence of nonnegative numbers")
        if np.any(omega * self.time_range[0] > 1 + 1e-9):
            self._warn_fast(f"the highest frequency, {omega.max() / (2 * np.pi):.3g} Hz, is above {1 / (2 * np.pi * self.time_range[0]):.3g} Hz")
        return np.einsum("pn,nf,nm->pmf", self.output_matrix, 1 / (self.decay_rate[:, None] - 1j * omega), self.input_matrix)

    def _input_table(self, time, inputs):
        if not isinstance(inputs, Mapping) or set(inputs) != set(self.input_names):
            raise ValueError(f"inputs must give exactly the inputs {list(self.input_names)}")
        table = np.empty((len(time), len(self.input_names)))
        for column, name in enumerate(self.input_names):
            refuse_text(f"inputs[{name!r}]", inputs[name])
            values = real_array(inputs[name], f"inputs[{name!r}]")
            if values.shape not in ((), (len(time),)):
                raise ValueError(f"inputs[{name!r}] must be one number or one per time, ({len(time)},)")
            table[:, column] = values
        return table

    def simulate(self, *, time, inputs, hold=False):
        """Outputs at the increasing ``time`` (s) for ``inputs`` {name: value or one per time}.

        The state equation is solved exactly for inputs that vary linearly between the times, or with ``hold`` stay at the value
        of the earlier time. The first time carries ``initial_state``. Outputs less than the shortest time of ``time_range`` after a jump
        of an input, or after a start that the first inputs do not hold steady, are less accurate; both warn.
        """
        refuse_text("time", time)
        t = real_array(time, "time")
        if t.ndim != 1 or len(t) < 2 or np.any(np.diff(t) <= 0):
            raise ValueError("time must be a sequence of at least two increasing numbers")
        table = self._input_table(t, inputs)
        # An input that jumps between two close times leaves outputs that are not resolved yet.
        change = np.abs(np.diff(table, axis=0))
        jumps = np.any((change > 0.5 * np.ptp(table, axis=0)) & (change > 0)
                       & (np.diff(t)[:, None] < self.time_range[0] * (1 - 1e-9)), axis=0)
        if np.any(jumps):
            names = ", ".join(repr(name) for name, jump in zip(self.input_names, jumps) if jump)
            self._warn_fast(f"the input(s) {names} jump within {np.diff(t).min():.3g} s")
        forcing = table @ self.input_matrix.T
        early = t[1:][t[1:] - t[0] < self.time_range[0] * (1 - 1e-9)]
        steady = forcing[0] / self.decay_rate
        size = np.abs(self.output_matrix)
        if len(early) and np.any(size @ np.abs(self.initial_state - steady) > STEADY * (size @ (np.abs(self.initial_state) + np.abs(steady)))):
            self._warn_fast(f"{len(early)} output time(s) lie less than {self.time_range[0]:.3g} s after the start, and the first inputs do not hold "
                            "the initial temperature steady")
        state = np.empty((len(t), self.order))
        state[0] = self.initial_state
        for i, step in enumerate(np.diff(t)):
            z = self.decay_rate * step
            first = -np.expm1(-z) / np.where(z > 0, z, 1.0)                            # (1 - e^-z) / z
            # (z - 1 + e^-z) / z^2 loses digits for small z: its series there.
            second = np.where(z > 1e-3, (1 - first) / np.where(z > 0, z, 1.0), 0.5 - z / 6 + z * z / 24)
            slope = 0.0 if hold else forcing[i + 1] - forcing[i]
            state[i + 1] = np.exp(-z) * state[i] + step * (first * forcing[i] + second * slope)
        return StateSpaceSimulation(t, state @ self.output_matrix.T + self.output_offset, state)

    def rebuild(self, state):
        """(..., node) temperature in K of the mesh for states (..., state), such as those of ``simulate``.

        The largest temperature of a body is not a linear output; take the maximum of this field.
        """
        if self._shapes is None:
            raise ValueError("this model was loaded without its mesh shapes")
        state = np.asarray(state, dtype=float)
        if state.shape[-1:] != (self.order,):
            raise ValueError(f"state must have {self.order} columns")
        return state @ self._shapes.T + self._offset


def _named(value, what, kinds):
    if not isinstance(value, Mapping) or not value:
        raise ValueError(f"{what} must map names to {what[:-1]} records")
    for name, record in value.items():
        if not isinstance(name, str) or not name:
            raise ValueError(f"{what} names must be text")
        if not isinstance(record, kinds):
            raise TypeError(f"{what}[{name!r}] must be one of {', '.join(k.__name__ for k in kinds)}; "
                            + ("a largest or smallest temperature is not a linear output: rebuild the field and take its maximum"
                               if what == "outputs" else
                               "a prescribed temperature that varies is not an input here: use AmbientTemperatureInput with a large "
                               "heat_transfer_coefficient"))


class _Heat:
    """The full matrices of one body and its vectors on the nodes."""

    def __init__(self, mesh):
        self.mesh = mesh
        self.volumes = mesh.volumes()

    def faces(self, tag, label):
        if tag not in self.mesh.tagged_faces or not len(self.mesh.tagged_faces[tag]):
            raise ValueError(f"{label}: {tag!r} is not a nonempty exterior face tag of the mesh")
        faces = self.mesh.tagged_faces[tag]
        p = self.mesh.nodes[faces]
        return faces, np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2

    def over_faces(self, tag, label):
        """(integral of each shape function over the faces, area)."""
        faces, area = self.faces(tag, label)
        load = np.zeros(self.mesh.num_nodes)
        np.add.at(load, faces, area[:, None] / 3)
        return load, float(area.sum())

    def over_region(self, region, label):
        weight = self.volumes
        if region is not None:
            names = self.mesh.region_names
            if names is None or self.mesh.regions is None or region not in names:
                raise ValueError(f"{label}: {region!r} is not a region of the mesh")
            weight = np.where(self.mesh.regions == list(names).index(region), self.volumes, 0.0)
        load = np.zeros(self.mesh.num_nodes)
        np.add.at(load, self.mesh.tets, weight[:, None] / 4)
        return load, float(weight.sum())

    def exchange(self, tag, coefficient, label):
        """(matrix, load per kelvin of ambient) of convection."""
        faces, area = self.faces(tag, label)
        blocks = (coefficient * area / 12)[:, None, None] * (1 + np.eye(3))
        matrix = sparse.coo_matrix((blocks.ravel(), (np.repeat(faces, 3, axis=1).ravel(), np.tile(faces, (1, 3)).ravel())),
                                   shape=(self.mesh.num_nodes,) * 2).tocsr()
        return matrix, coefficient * self.over_faces(tag, label)[0]


def _factor(matrix):
    """LU of a matrix whose symmetric real part is positive definite: diagonal pivots are safe and keep the fill low."""
    return splu(matrix.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options={"SymmetricMode": True})


def _extend(basis, block, capacity):
    """``basis`` and the new directions of ``block``, orthonormal in the capacity. Earlier vectors are never dropped or mixed."""
    for column in block.T:
        start = np.sqrt(column @ (capacity @ column))
        if not start > 0:
            continue
        v = column / start
        for _ in range(2):
            if basis.shape[1]:
                v = v - basis @ (basis.T @ (capacity @ v))
        left = np.sqrt(v @ (capacity @ v))
        if left > DEPENDENT:
            basis = np.column_stack([basis, v / left])
    return basis


def reduce_heat_3d(mesh, *, thermal_conductivity, volumetric_heat_capacity, inputs, outputs, time_range, initial_temperature,
                   prescribed_temperature=None, heat_source_density=None, inward_heat_flux=None, convection=None,
                   relative_tolerance=1e-2):
    """A state-space model of transient heat conduction in a ``Mesh3D`` with constant properties.

    Materials, ``prescribed_temperature``, ``heat_source_density``, ``inward_heat_flux`` and ``convection`` are those of ``solve_transient_heat_3d``
    with constant values, and may be left out. ``inputs`` {name: HeatRateInput, HeatFluxInput, HeatSourceInput or AmbientTemperatureInput}
    vary in time and act in addition. ``outputs`` {name: PointTemperatureOutput or MeanTemperatureOutput}.
    ``initial_temperature`` (K) is one number or one per node.

    ``time_range`` (s) holds the shortest and longest time after a change of an input at which the response matters. States are added
    until the estimated relative error of the inputs and of the decay of the initial temperature is at most ``relative_tolerance``: the
    frequency response against full solves at nine frequencies from 1/longest to 1/shortest (rad/s), relative to the largest response
    of each pair of input and output, not to the output at a given time. The steady response is that of the full mesh.
    """
    for name, value in (("thermal_conductivity", thermal_conductivity), ("volumetric_heat_capacity", volumetric_heat_capacity),
                        ("time_range", time_range), ("initial_temperature", initial_temperature),
                        ("prescribed_temperature", prescribed_temperature), ("heat_source_density", heat_source_density),
                        ("inward_heat_flux", inward_heat_flux), ("convection", convection), ("relative_tolerance", relative_tolerance)):
        refuse_text(name, value)
    if not isinstance(mesh, Mesh3D):
        raise TypeError("reduce_heat_3d takes a galerkin.Mesh3D")
    mesh.check()
    _named(inputs, "inputs", (HeatRateInput, HeatFluxInput, HeatSourceInput, AmbientTemperatureInput))
    _named(outputs, "outputs", (PointTemperatureOutput, MeanTemperatureOutput))
    span = real_array(time_range, "time_range")
    if span.shape != (2,) or not 0 < span[0] < span[1]:
        raise ValueError("time_range must hold a shortest and a longer positive time in seconds")
    tolerance = finite_scalar(relative_tolerance, "relative_tolerance")
    if not 0 < tolerance < 1:
        raise ValueError("relative_tolerance must lie between 0 and 1")

    heat, nodes = _Heat(mesh), mesh.num_nodes
    stiffness = _assemble_stiffness_3d(mesh, region_property(mesh, thermal_conductivity, "thermal_conductivity", positive=True)).tocsr()
    capacity = _assemble_mass_3d(mesh, region_property(mesh, volumetric_heat_capacity, "volumetric_heat_capacity",
                                                       positive=True)).tocsr()
    exterior = mesh.boundary_faces()
    fixed = _thermal3d.prescribed_nodes(mesh, exterior, {} if prescribed_temperature is None else prescribed_temperature)
    constant = np.zeros(nodes)
    if heat_source_density is not None:
        source = _thermal3d.element_source(mesh, heat_source_density)
        np.add.at(constant, mesh.tets, (source * heat.volumes / 4)[:, None])
    anchored = np.zeros(nodes, dtype=bool)
    anchored[list(fixed)] = True
    for kind, faces, area, value in _thermal3d.natural_faces(mesh, exterior, fixed, inward_heat_flux, convection):
        if kind == "inward_heat_flux":
            np.add.at(constant, faces, (value * area / 3)[:, None])
    for tag, (coefficient, ambient) in (convection or {}).items():
        if coefficient > 0:
            matrix, per_kelvin = heat.exchange(tag, float(coefficient), "convection")
            stiffness, constant = stiffness + matrix, constant + float(ambient) * per_kelvin
            anchored[mesh.tagged_faces[tag]] = True

    columns = []
    for name, record in inputs.items():
        label = f"inputs[{name!r}]"
        if isinstance(record, AmbientTemperatureInput):
            matrix, load = heat.exchange(record.faces, record.heat_transfer_coefficient, label)
            stiffness = stiffness + matrix
            anchored[mesh.tagged_faces[record.faces]] = True
        elif isinstance(record, HeatFluxInput):
            load = heat.over_faces(record.faces, label)[0]
        elif isinstance(record, HeatSourceInput):
            load = heat.over_region(record.region, label)[0]
        else:
            load, size = heat.over_faces(record.faces, label) if record.region is None else heat.over_region(record.region, label)
            load = load / size
        columns.append(load)
    rows = []
    for name, record in outputs.items():
        label = f"outputs[{name!r}]"
        if isinstance(record, PointTemperatureOutput):
            place = SourceIndex(Mesh3D(mesh.nodes, mesh.tets.copy())).locate(record.position[None])
            if place.tet[0] < 0:
                raise ValueError(f"{label}: the point {record.position.tolist()} m is outside the mesh")
            row = np.zeros(nodes)
            row[mesh.tets[place.tet[0]]] = place.bary[0]
        else:
            row, size = heat.over_faces(record.faces, label) if record.region is None else heat.over_region(record.region, label)
            row = row / size
        rows.append(row)

    links = sparse.coo_matrix((np.ones(3 * mesh.num_tets), (np.repeat(mesh.tets[:, 0], 3), mesh.tets[:, 1:].ravel())), shape=(nodes,) * 2)
    parts, label = sparse.csgraph.connected_components(links, directed=False)
    loose = np.setdiff1d(np.arange(parts), label[anchored])
    if len(loose):
        raise ValueError(f"{len(loose)} connected part(s) of the mesh have neither a prescribed temperature nor convection (constant or as an "
                         "input): their steady temperature is not determined")

    free = np.setdiff1d(np.arange(nodes), np.fromiter(fixed, dtype=int, count=len(fixed)))
    if not len(free):
        raise ValueError("every node has a prescribed temperature")
    held = np.zeros(nodes)
    held[list(fixed)] = list(fixed.values())
    load, reading = np.array(columns).T[free], np.array(rows)
    a, e = stiffness[free][:, free].tocsc(), capacity[free][:, free].tocsc()
    steady = _factor(a)

    # Constant data alone: the state is the difference from their steady field.
    offset = held.copy()
    offset[free] = steady.solve(constant[free] - (stiffness @ held)[free])
    start = real_array(initial_temperature, "initial_temperature")
    if start.shape not in ((), (nodes,)):
        raise ValueError(f"initial_temperature must be one number or one per node, ({nodes},)")
    departure = np.broadcast_to(start, (nodes,))[free] - offset[free]
    response = steady.solve(load)
    # The steady responses enter first and are never dropped: they keep the static answer of the full mesh.
    static = _extend(np.empty((len(free), 0)), response, e)
    decay = np.column_stack([load, e @ departure])

    omega = np.geomspace(1 / span[1], 1 / span[0], CHECKS)
    sense = reading[:, free]
    # The inputs, and the initial departure from the steady field as one more. Its decay y(t) has the transform Y; omega Y is, like the
    # response to a step of an input, of the size of the output at the time 1 / omega.
    weight = np.ones((CHECKS, load.shape[1] + 1))
    weight[:, -1] = omega
    fields = [_factor(a - 1j * w * e).solve(decay * v + 0j) for w, v in zip(omega, weight)]
    full = np.array([sense @ x for x in fields])
    largest = np.abs(full).max(axis=0)
    largest[:, :-1] = np.maximum(largest[:, :-1], np.abs(sense @ response))
    unmoved = largest[:, -1] <= NO_RESPONSE * np.max([np.abs(sense) @ np.abs(x[:, -1]) for x in fields], axis=0)
    basis = _extend(static, departure[:, None], e)
    for level, count in enumerate(POINTS):
        points = np.geomspace(1 / span[1], 1 / span[0], count)
        for s in points if level == 0 else points[1::2]:
            basis = _extend(basis, _factor(a + s * e).solve(decay), e)
        projected = basis.T @ (a @ basis)
        rate, turn = linalg.eigh((projected + projected.T) / 2)
        shapes = basis @ turn
        gain, read = shapes.T @ decay, sense @ shapes
        reduced = np.einsum("pn,nf,nm,fm->fpm", read, 1 / (rate[:, None] - 1j * omega), gain, weight, optimize=True)
        with np.errstate(divide="ignore", invalid="ignore"):
            error = np.where(largest > 0, np.abs(reduced - full).max(axis=0) / largest, 0.0)
        error[unmoved, -1] = 0.0
        if error.max() <= tolerance or basis.shape[1] == len(free):
            break
    else:
        raise ValueError(f"the estimated relative error is still {error.max():.2g} with {basis.shape[1]} states; ask for a larger "
                         "relative_tolerance or a shorter time_range")
    if not rate[0] > 0:
        raise ValueError("the reduced heat model is not stable; check the conductivities and the mesh")
    everywhere = np.zeros((nodes, len(rate)))
    everywhere[free] = shapes
    return StateSpaceModel(
        rate, gain[:, :-1], read, reading @ offset, gain[:, -1], tuple(inputs), tuple(r.unit for r in inputs.values()),
        tuple(outputs), tuple(r.unit for r in outputs.values()), (float(span[0]), float(span[1])), omega / (2 * np.pi), error[:, :-1], error[:, -1],
        _shapes=everywhere, _offset=offset)
