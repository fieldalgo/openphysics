# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Small state-space models of vibrating 3D parts with named forces and motions, and joining them.

M x'' + C x' + K x = B u is projected on the rigid motions, the static shapes of unit interface motions and of every named load, their
first correction for inertia, and the lowest modes with the interfaces held (Craig and Bampton, with rigid interfaces). In modal form

    q'' + damping_rate q' + (2 pi natural_frequency)^2 q = input_matrix u,    y = output_matrix q.
"""
import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field
from types import MappingProxyType

import numpy as np
from scipy import linalg, sparse

from . import _elasticity3d, _pencil3d, _state_space3d, _structural_eigen
from ._public import ResultSurface, refuse_text
from ._quadratic_bulk3d import tet10_basis
from .buckling3d import elastic_stiffness
from .core.checks import finite_scalar, optional_nonnegative_scalar, positive_integer, real_array
from .coupling.transfer3d import SourceIndex
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D
from .state_space3d import NO_EFFECT, NoEffectWarning, StateSpaceRangeWarning, StateSpaceSimulation

__all__ = ["BodyForceInput", "PointDisplacementOutput", "RigidInterface", "StructuralStateSpaceModel", "TractionInput", "join_state_space",
           "reduce_structure_3d"]

#: frequencies per model at which the full problem is solved for the error estimate
CHECKS = 5
#: the model is offered up to this fraction of the lowest natural frequency that it leaves out
USABLE = 1 / 3
#: a model whose estimated error is above this is refused: neither it nor the full solve can be trusted
REFUSED_ERROR = 10.0
#: a model without damping has no finite response at its resonances: its error is estimated with this ratio for every mode
TRIAL_DAMPING_RATIO = 0.02
#: relative size of a singular value that counts as zero, and of damping between two modes that counts as none
RANK, UNCOUPLED = 1e-9, 1e-8
#: most corrections of a full solve, and the relative error left after one that is enough
CORRECTIONS, CORRECTED = 8, 1e-12
#: a loaded history shorter than this many periods of the frequency limit warns
SHORT = 0.2
_AXES = "xyz"
FORCES = tuple(f"{kind}_{axis}" for kind in ("force", "moment") for axis in _AXES)
MOTIONS = tuple(f"{kind}_{axis}" for kind in ("displacement", "rotation") for axis in _AXES)


def _unit_vector(value):
    refuse_text("direction", value)
    vector = real_array(value, "direction")
    if vector.shape != (3,) or not np.linalg.norm(vector) > 0:
        raise ValueError("direction must be a nonzero Cartesian vector of three components")
    return vector / np.linalg.norm(vector)


@dataclass(frozen=True, eq=False)
class RigidInterface:
    """The ``faces`` of a tag that move as one rigid body with the reference point ``position`` (m; default: their centroid)."""

    faces: str
    position: np.ndarray | None = field(default=None, kw_only=True)

    def __post_init__(self):
        _state_space3d.face_tag(self.faces)
        if self.position is not None:
            refuse_text("position", self.position)
            value = real_array(self.position, "position")
            if value.shape != (3,):
                raise ValueError("position must be a Cartesian vector of three components")
            object.__setattr__(self, "position", value)


@dataclass(frozen=True, eq=False)
class TractionInput:
    """A uniform traction in Pa along ``direction`` (its length does not count) on the ``faces`` of a tag."""

    faces: str
    direction: np.ndarray = field(kw_only=True)
    unit = "Pa"

    def __post_init__(self):
        _state_space3d.face_tag(self.faces)
        object.__setattr__(self, "direction", _unit_vector(self.direction))


@dataclass(frozen=True, eq=False)
class BodyForceInput:
    """A body force density in N/m^3 along ``direction`` in a ``region``, or in the whole body."""

    direction: np.ndarray = field(kw_only=True)
    region: str | None = field(default=None, kw_only=True)
    unit = "N/m^3"

    def __post_init__(self):
        if self.region is not None and not isinstance(self.region, str):
            raise ValueError("region is a region name")
        object.__setattr__(self, "direction", _unit_vector(self.direction))


@dataclass(frozen=True, eq=False)
class PointDisplacementOutput:
    """The displacement in m along ``direction`` at ``position`` (m)."""

    position: np.ndarray = field(kw_only=True)
    direction: np.ndarray = field(kw_only=True)
    unit = "m"

    def __post_init__(self):
        refuse_text("position", self.position)
        value = real_array(self.position, "position")
        if value.shape != (3,):
            raise ValueError("position must be a Cartesian vector of three components")
        object.__setattr__(self, "position", value)
        object.__setattr__(self, "direction", _unit_vector(self.direction))


@dataclass(frozen=True, eq=False)
class StructuralStateSpaceModel(ResultSurface):
    """q'' + damping_rate q' + (2 pi natural_frequency)^2 q = input_matrix u, y = output_matrix q, from rest.

    Every interface ``name`` of ``interface_position`` gives the inputs ``name.force_x`` ... ``name.moment_z`` (N, N m, about its reference
    point) and the outputs ``name.displacement_x`` ... ``name.rotation_z`` (m, rad); the named inputs and outputs follow. The first ``rigid_mode_count``
    frequencies are rigid motions and exactly 0.

    ``frequency_limit`` (Hz) is a third of the lowest natural frequency left out. ``estimated_relative_error`` (output, input) is the largest
    difference from the full mesh in the frequency response at ``checked_frequency`` (Hz) with the damping of the model, relative to the geometric
    mean of how strongly that input and that output respond to themselves. The checked frequencies are those natural
    ones whose error matters most; a model without damping is checked with a damping ratio of 2 % in every mode. What a ratio per mode means for modes that are left out is not contained. It is measured there and is not a bound, and nan for joined models.
    ``extent`` (m) is the largest dimension of the body. ``mode_shapes`` {body: (3 nodes, mode)} serve ``rebuild``; the only body of a model that is not joined is called None.
    ``notes`` are texts, such as warnings, that travel with the model into its files; set them with ``dataclasses.replace``.
    """

    natural_frequency: np.ndarray
    damping_rate: np.ndarray
    input_matrix: np.ndarray
    output_matrix: np.ndarray
    rigid_mode_count: int
    input_names: tuple
    input_units: tuple
    output_names: tuple
    output_units: tuple
    interface_position: Mapping
    frequency_limit: float
    extent: float
    checked_frequency: np.ndarray
    estimated_relative_error: np.ndarray
    mode_shapes: Mapping | None = field(default=None, repr=False, kw_only=True)
    notes: tuple = field(default=(), kw_only=True)

    BASIS = "reduced"
    UNITS = MappingProxyType({"natural_frequency": "Hz", "damping_rate": "1/s", "frequency_limit": "Hz", "extent": "m", "checked_frequency": "Hz",
                              "estimated_relative_error": "1"})

    @property
    def order(self):
        """Number of states: a displacement and a velocity for every mode."""
        return 2 * len(self.natural_frequency)

    def _warn_fast(self, what):
        warnings.warn(f"{what}; the model was built for frequencies up to {self.frequency_limit:.3g} Hz and is less accurate above",
                      StateSpaceRangeWarning, stacklevel=3)

    def frequency_response(self, *, frequency):
        """(output, input, frequency) complex amplitudes per unit input at ``frequency`` (Hz), for the time factor exp(-i omega t)."""
        omega = _state_space3d.angular(frequency)
        if omega.max(initial=0.0) > 2 * np.pi * self.frequency_limit * (1 + 1e-9):
            self._warn_fast(f"the highest frequency is {omega.max() / (2 * np.pi):.3g} Hz")
        stiffness = (2 * np.pi * self.natural_frequency[:, None]) ** 2 - omega ** 2 - 1j * omega * self.damping_rate[:, None]
        if np.any(stiffness == 0):
            raise ValueError("the response is infinite at a natural frequency without damping; a body that can move freely has one at 0 Hz")
        return np.einsum("pn,nf,nm->pmf", self.output_matrix, 1 / stiffness, self.input_matrix)

    def simulate(self, *, time, inputs, hold=False):
        """Outputs at the increasing ``time`` (s) for ``inputs`` {name: value or one per time}, from rest.

        The equations are solved exactly for inputs that vary linearly between the times, or with ``hold`` stay at the value of the
        earlier time. An input that jumps faster than the model can follow warns, and so does one with more than a tenth of its root mean
        square above ``frequency_limit``, and a history shorter than a fifth of a period of it. This does not bound the error: a small part of an
        input that meets a lightly damped resonance left out of the model can dominate the true response.
        """
        t, table = _state_space3d.history(self.input_names, time, inputs)
        names = _state_space3d.jumping(self.input_names, t, table, 1 / (2 * np.pi * self.frequency_limit))
        if names:
            self._warn_fast(f"the input(s) {names} change by more than half their range within {1 / (2 * np.pi * self.frequency_limit):.3g} s")
        elif table.any() and t[-1] - t[0] < SHORT / self.frequency_limit:
            self._warn_fast(f"the history lasts {t[-1] - t[0]:.3g} s, less than {SHORT:g} periods of the limit, and starts from rest: the modes left "
                            "out are still under way")
        else:
            fast = _state_space3d.fast_parts(self.input_names, t, table, self.frequency_limit)
            if fast:
                self._warn_fast(f"part of the root mean square of the input(s) {fast} oscillates above the limit")
        forcing = table @ self.input_matrix.T
        modes = len(self.natural_frequency)
        # Columns: displacement, velocity, forcing, and the change of the forcing over the step.
        system = np.zeros((modes, 4, 4))
        system[:, 0, 1] = 1
        system[:, 1, 0], system[:, 1, 1], system[:, 1, 2] = -(2 * np.pi * self.natural_frequency) ** 2, -self.damping_rate, 1
        state, known = np.zeros((len(t), 2, modes)), {}
        for i, step in enumerate(np.diff(t)):
            if step not in known:
                scaled = system * step
                scaled[:, 2, 3] = 1
                known = {**(known if len(known) < 64 else {}), step: linalg.expm(scaled)[:, :2]}
            slope = np.zeros(modes) if hold else forcing[i + 1] - forcing[i]
            state[i + 1] = np.einsum("nab,nb->an", known[step], np.column_stack([*state[i], forcing[i], slope]))
        return StateSpaceSimulation(t, state[:, 0] @ self.output_matrix.T, state.reshape(len(t), 2 * modes))

    def rebuild(self, state, *, body=None):
        """(..., node, 3) displacement in m of the mesh for states (..., state). A joined model needs the name of the ``body``."""
        if self.mode_shapes is None:
            raise ValueError("this model was loaded without its mesh shapes")
        if body not in self.mode_shapes:
            raise ValueError(f"body must be one of {list(self.mode_shapes)}")
        state = np.asarray(state, dtype=float)
        if state.shape[-1:] != (self.order,):
            raise ValueError(f"state must have {self.order} columns")
        moved = state[..., :self.order // 2] @ self.mode_shapes[body].T
        return moved.reshape(*moved.shape[:-1], -1, 3)


def _cross(arm):
    """(n, 3, 3) displacement per unit rotation at ``arm`` from the reference point."""
    return np.cross(np.eye(3)[None], arm[:, None]).swapaxes(1, 2)


def _null(rows, size):
    """Orthonormal null space and its complement (columns) of rows (m, size)."""
    if not len(rows):
        return np.eye(size), np.empty((size, 0))
    _, singular, vh = np.linalg.svd(rows, full_matrices=True)
    rank = int(np.sum(singular > RANK * max(singular[0], np.finfo(float).tiny)))
    return vh[rank:].T, vh[:rank].T


def _damping(eigenvalues, alpha, beta, ratio):
    if ratio is not None:
        if alpha or beta:
            raise ValueError("give either modal_damping_ratio or the two proportional damping coefficients")
        ratio = finite_scalar(ratio, "modal_damping_ratio")
        if not 0 <= ratio < 1:
            raise ValueError("modal_damping_ratio must be at least 0 and below 1")
        return 2 * ratio * np.sqrt(eigenvalues)
    return alpha + beta * eigenvalues


class _Structure:
    """The mesh, supports and rigid interfaces of one body. Vectors hold the 3 components of each node, then 6 per interface."""

    def __init__(self, mesh, interfaces, prescribed):
        self.mesh, self.linear = mesh, mesh if isinstance(mesh, Mesh3D) else mesh.linear_mesh
        self.size = 3 * mesh.num_nodes
        self.centers, self.nodes = {}, {}
        owner = np.full(mesh.num_nodes, -1)
        for number, (name, record) in enumerate(interfaces.items()):
            faces, area = self.faces(record.faces, f"rigid_interfaces[{name!r}]")
            nodes = np.unique(faces)
            if np.any(owner[nodes] >= 0):
                raise ValueError(f"interfaces {list(interfaces)[owner[nodes].max()]!r} and {name!r} share nodes; leave elastic faces between them")
            owner[nodes] = number
            middle = mesh.nodes[faces[:, :3]].mean(axis=1)
            self.centers[name] = area @ middle / area.sum() if record.position is None else record.position
            self.nodes[name] = nodes
        held, _ = _elasticity3d.supported_dofs(mesh, prescribed, allow_rigid_modes=True)
        clash = np.flatnonzero(owner[held // 3] >= 0)
        if len(clash):
            raise ValueError(f"prescribed_displacement at node {held[clash[0]] // 3}, which belongs to the rigid interface "
                             f"{list(interfaces)[owner[held[clash[0]] // 3]]!r}")
        self.held = held
        tied = np.flatnonzero(owner >= 0)
        every = {**{(int(d) // 3, int(d) % 3): 0.0 for d in held}, **{(int(n), c): 0.0 for n in tied for c in range(3)}}
        try:
            _elasticity3d.constrained_dofs(mesh, every)
        except ValueError as exc:
            raise ValueError(f"each connected part needs an interface or enough supports: {exc}") from None
        self.free = np.setdiff1d(np.arange(self.size), np.concatenate([held, (3 * tied[:, None] + np.arange(3)).ravel()]))
        self.count = 6 * len(interfaces)
        rows, cols, data = [], [], []
        for number, name in enumerate(interfaces):
            nodes = self.nodes[name]
            block = np.concatenate([np.broadcast_to(np.eye(3), (len(nodes), 3, 3)), _cross(mesh.nodes[nodes] - self.centers[name])], axis=2)
            rows.append(np.repeat(3 * nodes[:, None] + np.arange(3), 6, axis=1).ravel())
            cols.append(np.tile(6 * number + np.arange(6), 3 * len(nodes)))
            data.append(block.ravel())
        #: (3 nodes, 6 interfaces) displacement of the interface nodes per unit interface motion
        self.arms = sparse.csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))), shape=(self.size, self.count)) \
            if data else sparse.csr_matrix((self.size, 0))

    def faces(self, tag, label):
        if tag not in self.mesh.tagged_faces or not len(self.mesh.tagged_faces[tag]):
            raise ValueError(f"{label}: {tag!r} is not a nonempty exterior face tag of the mesh")
        faces = np.asarray(self.mesh.tagged_faces[tag])
        p = self.mesh.nodes[faces[:, :3]]
        return faces, np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1) / 2

    def rigid(self):
        """(3 nodes + 6 interfaces, r) rigid motions that the supports leave, and an orthonormal basis of the other interface motions."""
        parts, label = _elasticity3d.solid_components(self.mesh)
        span = np.ptp(self.mesh.nodes, axis=0).max()
        middle = self.mesh.nodes.mean(axis=0)
        local = np.concatenate([np.broadcast_to(np.eye(3), (self.mesh.num_nodes, 3, 3)), _cross((self.mesh.nodes - middle) / span)], axis=2)

        def motion(nodes):
            block = np.zeros((len(nodes), 3, 6 * parts + self.count))
            np.put_along_axis(block, (6 * label[nodes][:, None] + np.arange(6))[:, None, :], local[nodes], axis=2)
            return block

        rows = [motion(self.held // 3)[np.arange(len(self.held)), self.held % 3]]
        for number, name in enumerate(self.nodes):
            nodes = self.nodes[name]
            block = motion(nodes)
            block[:, :, 6 * parts + 6 * number + np.arange(6)] -= np.concatenate(
                [np.broadcast_to(np.eye(3), (len(nodes), 3, 3)), _cross((self.mesh.nodes[nodes] - self.centers[name]) / span)], axis=2)
            rows.append(block.reshape(-1, block.shape[2]))
        rows = np.concatenate(rows)
        rows = np.linalg.qr(rows, mode="r") if len(rows) > rows.shape[1] else rows
        amplitudes = _null(rows, 6 * parts + self.count)[0]
        scale = np.tile(np.repeat([1.0, 1 / span], 3), self.count // 6)
        nodal = (motion(np.arange(self.mesh.num_nodes)) @ amplitudes).reshape(self.size, amplitudes.shape[1])
        others = _null(amplitudes[6 * parts:].T, self.count)[0]
        return np.vstack([nodal, scale[:, None] * amplitudes[6 * parts:]]), scale[:, None] * others

    def load(self, record, label):
        """Nodal forces (3 nodes + 6 interfaces,) per unit of a named load."""
        shape = np.zeros(self.mesh.num_nodes)
        if isinstance(record, TractionInput):
            faces, area = self.faces(record.faces, label)
            # A quadratic triangle carries a uniform load at its three edge midpoints only.
            np.add.at(shape, faces[:, -3:], area[:, None] / 3)
        else:
            weight = self.linear.volumes()
            if record.region is not None:
                names = self.linear.region_names
                if names is None or self.linear.regions is None or record.region not in names:
                    raise ValueError(f"{label}: {record.region!r} is not a region of the mesh")
                weight = np.where(self.linear.regions == list(names).index(record.region), weight, 0.0)
            share = np.full(4, 1 / 4) if self.mesh is self.linear else np.array([-1 / 20] * 4 + [1 / 5] * 6)
            np.add.at(shape, self.mesh.tets, weight[:, None] * share)
        return np.concatenate([np.outer(shape, record.direction).ravel(), np.zeros(self.count)])

    def reading(self, record, label):
        """Row (3 nodes + 6 interfaces,) of a named output."""
        place = SourceIndex(Mesh3D(self.linear.nodes, self.linear.tets.copy())).locate(record.position[None])
        if place.tet[0] < 0:
            raise ValueError(f"{label}: the point {record.position.tolist()} m is outside the mesh")
        weight = place.bary[0] if self.mesh is self.linear else tet10_basis(place.bary[:1])[0][0]
        row = np.zeros((self.mesh.num_nodes, 3))
        row[self.mesh.tets[place.tet[0]]] = weight[:, None] * record.direction
        return np.concatenate([row.ravel(), np.zeros(self.count)])


def _effective(body, vectors, group, names, what):
    """The loads or readings ``vectors`` with exact zeros where only rounding reaches a free component, and a warning for each."""
    out = []
    for name, vector in zip(names, vectors):
        moving = body.arms.T @ vector[:body.size]
        if max(np.abs(vector[body.free]).max(initial=0.0), np.abs(moving).max(initial=0.0)) <= NO_EFFECT * np.abs(vector).max():
            warnings.warn(f"{group}[{name!r}]: {what}", NoEffectWarning, stacklevel=3)
            vector = np.zeros_like(vector)
        out.append(vector)
    return out


class _Differences:
    """The stiffness acting on the differences between nodes: the force at node i is the sum over j of K_ij (v_j - v_i).

    A translation gives exactly no force, so in a slender body rounding acts on the small differences and not on the large motion.
    """

    def __init__(self, stiffness):
        blocks = stiffness.tobsr((3, 3))
        row, col = np.repeat(np.arange(len(blocks.indptr) - 1), np.diff(blocks.indptr)), blocks.indices
        apart = row != col
        row, col, values = row[apart], col[apart], blocks.data[apart]
        axis, pair = np.arange(3), np.arange(len(row))[:, None]
        ends = 3 * np.stack([row, col], axis=1)[:, None, :] + axis[:, None]
        self.difference = sparse.csr_matrix((np.tile([-1.0, 1.0], 3 * len(row)), ends.ravel(), np.arange(0, 6 * len(row) + 1, 2)),
                                            shape=(3 * len(row), stiffness.shape[1]))
        self.force = sparse.csr_matrix((values.ravel(), (np.repeat(ends[:, :, 0], 3, axis=1).ravel(), np.tile(3 * pair + axis, 3).ravel())),
                                       shape=(stiffness.shape[0], 3 * len(row)))

    def __matmul__(self, motion):
        return self.force @ (self.difference @ motion)


def _corrected(factors, product, load):
    """The solution of ``product`` (x) = ``load`` by ``factors`` of nearly the same matrix, corrected until it settles."""
    x, last = factors.solve(load), 1.0
    for _ in range(CORRECTIONS):
        change = factors.solve(load - product(x))
        size = np.linalg.norm(change) / np.linalg.norm(x)
        if not size < last:
            break
        x = x + change
        # Each correction shrinks the error by about the same factor, size / last.
        if size * size / last <= CORRECTED:
            break
        last = size
    return x


def _relative_errors(reduced, full, inputs):
    """(output, input) largest difference over the frequencies, relative to the geometric mean of the largest responses of the input and of the
    output to themselves. Rows and columns of both arrays are all inputs, then all outputs, taken as loads and as readings. An input without
    effect and an output that cannot move have the error 0 where the model also gives 0."""
    own = np.sqrt(np.abs(np.einsum("aaf->af", full)).max(axis=1))
    difference, scale = np.abs(reduced - full).max(axis=2), np.outer(own, own)
    errors = np.divide(difference, scale, out=np.where(difference == 0, 0.0, np.inf), where=scale != 0)[inputs:, :inputs]
    if not np.all(np.isfinite(errors)):
        raise ValueError("the error of the reduction cannot be estimated: a response of the full problem or of the model is not a finite number")
    return errors


def reduce_structure_3d(mesh, *, youngs_modulus, poisson_ratio, mass_density, rigid_interfaces, mode_count, inputs=None, outputs=None,
                        prescribed_displacement=None, mass_proportional_damping_coefficient=None,
                        stiffness_proportional_damping_coefficient=None, modal_damping_ratio=None):
    """A state-space model of the small vibrations of a solid with rigid interfaces.

    ``mesh`` is a ``Mesh3D`` or a straight-sided ``QuadraticMesh3D`` in metres. E (Pa), Poisson's ratio and the density (kg/m^3) are scalars
    or region mappings. ``rigid_interfaces`` {name: RigidInterface} may be empty; each makes its faces rigid, which stiffens the body, and gives six
    inputs and six outputs. ``inputs`` {name: TractionInput or BodyForceInput} and ``outputs`` {name: PointDisplacementOutput} are further ones.
    ``prescribed_displacement`` {(node, component): 0} holds the body; each connected part needs supports or an interface.

    The ``mode_count`` lowest modes with all interfaces held are kept beside the static shapes and their first correction for inertia, so
    the static response is that of the full mesh. The model serves up to ``frequency_limit``, a third of the next such mode. Damping: the coefficients alpha (1/s) and beta (s)
    of C = alpha M + beta K, or one ratio for every mode of the model.
    """
    for name, value in (("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio), ("mass_density", mass_density),
                        ("mode_count", mode_count), ("prescribed_displacement", prescribed_displacement),
                        ("mass_proportional_damping_coefficient", mass_proportional_damping_coefficient),
                        ("stiffness_proportional_damping_coefficient", stiffness_proportional_damping_coefficient),
                        ("modal_damping_ratio", modal_damping_ratio)):
        refuse_text(name, value)
    if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
        raise TypeError("reduce_structure_3d takes a galerkin.Mesh3D or a QuadraticMesh3D")
    count = positive_integer(mode_count, "mode_count")
    alpha = optional_nonnegative_scalar(mass_proportional_damping_coefficient, "mass_proportional_damping_coefficient")
    beta = optional_nonnegative_scalar(stiffness_proportional_damping_coefficient, "stiffness_proportional_damping_coefficient")
    _damping(np.zeros(1), alpha, beta, modal_damping_ratio)
    interfaces, inputs, outputs = ({} if value is None else value for value in (rigid_interfaces, inputs, outputs))
    for value, what, kinds in ((interfaces, "rigid_interfaces", RigidInterface), (inputs, "inputs", (TractionInput, BodyForceInput)),
                               (outputs, "outputs", PointDisplacementOutput)):
        if not isinstance(value, Mapping) or len(value):
            _state_space3d.check_records(value, what, kinds if isinstance(kinds, tuple) else (kinds,))
        if any("." in name for name in value):
            raise ValueError(f"{what} names must not contain a point: it separates an interface from its component")
    if not interfaces and (not inputs or not outputs):
        raise ValueError("without interfaces the model needs inputs and outputs")

    body = _Structure(mesh, interfaces, {} if prescribed_displacement is None else prescribed_displacement)
    if count >= len(body.free):
        raise ValueError(f"mode_count must be below the number of free displacement components ({len(body.free)})")
    stiffness = elastic_stiffness(mesh, youngs_modulus, poisson_ratio).tocsr()
    mass = _pencil3d.vector_mass(_pencil3d.scalar_mass(mesh, mass_density)).tocsr()
    loads = [body.load(record, f"inputs[{name!r}]") for name, record in inputs.items()]
    rows = [body.reading(record, f"outputs[{name!r}]") for name, record in outputs.items()]
    loads = _effective(body, loads, "inputs", inputs, "it moves nothing, because supports hold every node it acts on in its direction")
    rows = _effective(body, rows, "outputs", outputs, "it is always 0, because supports hold this point in its direction")
    ports = np.vstack([np.zeros((body.size, body.count)), np.eye(body.count)])
    load = np.column_stack([ports, *loads])
    sense = np.vstack([ports.T, *rows])

    free = body.free
    k, m = stiffness[free][:, free], mass[free][:, free]
    dilatation = (mesh.nodes - mesh.nodes.mean(axis=0)).ravel()[free]
    try:
        values, vectors, _, rounding = _structural_eigen.judged_modes(
            (k,), m, count + 1, lambda: _structural_eigen.lowest_modes(k, m, count + 1), dilatation)
    except _structural_eigen.Inseparable as exc:
        raise ValueError(f"with the interfaces held, {exc}: {_structural_eigen.CAUSES}") from None
    _structural_eigen.warn_rounding(rounding)
    limit = USABLE * np.sqrt(values[count]) / (2 * np.pi)

    def everywhere(part, motion):
        """Vectors from their free components and interface motions."""
        nodal = body.arms @ motion
        nodal[free] = part
        return np.vstack([nodal, motion])

    held, forces = _state_space3d.factor(k), _Differences(stiffness)
    rigid, motions = body.rigid()
    empty = sparse.csr_matrix((body.count, body.count))
    m_all = sparse.block_diag((mass, empty), format="csr")
    basis = _state_space3d.extend(np.empty((body.size + body.count, 0)), rigid, m_all)
    shapes = [everywhere(-held.solve(stiffness[free] @ (body.arms @ motions)), motions)]
    if loads:
        shapes.append(everywhere(held.solve(np.column_stack(loads)[free]), np.zeros((body.count, len(loads)))))
    # The first correction of the static shapes for inertia, with the interfaces held.
    static = np.column_stack([rigid, *shapes])
    shapes.append(everywhere(held.solve((mass @ static[:body.size])[free]), np.zeros((body.count, static.shape[1]))))
    shapes.append(everywhere(vectors[:, :count], np.zeros((body.count, count))))
    basis = _state_space3d.extend(basis, np.column_stack(shapes), m_all)
    zeros = rigid.shape[1]
    elastic = basis[:, zeros:]
    projected = elastic[:body.size].T @ (forces @ elastic[:body.size])
    squares, turn = linalg.eigh((projected + projected.T) / 2)
    if not squares[0] > 0:
        raise ValueError(f"the reduced stiffness is not positive: {_structural_eigen.CAUSES}")
    basis = np.column_stack([basis[:, :zeros], elastic @ turn])
    squares = np.concatenate([np.zeros(zeros), squares])
    gain, read = basis.T @ load, sense @ basis

    # The full problem on the free components and the interface motions.
    tie = sparse.vstack([sparse.hstack([sparse.identity(body.size, format="csc")[:, free], body.arms]),
                         sparse.hstack([sparse.csr_matrix((body.count, len(free))), sparse.identity(body.count)])]).tocsr()
    nodal = tie[:body.size]
    k_tied, m_tied = ((nodal.T @ matrix @ nodal).tocsc() for matrix in (stiffness, mass))
    omega = 2 * np.pi * limit * np.arange(1, CHECKS + 1) / CHECKS
    natural = np.sqrt(squares[zeros:])
    trial = TRIAL_DAMPING_RATIO if not (alpha or beta or modal_damping_ratio) else None
    checked_ratio = modal_damping_ratio if trial is None else trial
    damping, usable = _damping(squares, alpha, beta, checked_ratio)[zeros:], natural <= omega[-1]
    if np.any(usable):
        # The frequency error of a mode follows from its residual with the interfaces held. The resonances that it disturbs most are checked.
        shapes = basis[:body.size, zeros:][:, usable]
        residual = (forces @ shapes - (mass @ shapes) * squares[zeros:][usable])[free]
        shift = np.sum(residual * held.solve(residual), axis=0) / natural[usable] / damping[usable]
        worst = natural[usable][np.argsort(shift)[::-1][:CHECKS]]
        # Rounding acts on the stiffness, so its relative effect is largest at the lowest one, which that residual need not show.
        omega = np.unique(np.concatenate([worst, omega[len(worst):], natural[:1]]))
    # (K + dynamic M) times 1 / scale. A ratio per mode is taken at the frequency itself, which is right at a resonance.
    scale = 1 - 1j * omega * beta
    dynamic = -(omega ** 2 * (1 + 2j * (checked_ratio or 0.0)) + 1j * omega * alpha) / scale
    both, small = tie.T @ np.column_stack([load, sense.T]), np.column_stack([gain, read.T])
    full = np.stack([both.T @ _corrected(_state_space3d.factor(k_tied + w * m_tied), lambda x, w=w: nodal.T @ (forces @ (nodal @ x)) + w * (m_tied @ x),
                                         both.astype(complex)) for w in dynamic], axis=2) / scale
    reduced = np.einsum("na,nf,nb->abf", small, 1 / (squares[:, None] + dynamic) / scale, small)
    errors = _relative_errors(reduced, full, load.shape[1])
    names = (tuple(f"{name}.{part}" for name in interfaces for part in FORCES) + tuple(inputs),
             tuple(f"{name}.{part}" for name in interfaces for part in MOTIONS) + tuple(outputs))
    if errors.max() > REFUSED_ERROR:
        i, j = np.unravel_index(np.argmax(errors), errors.shape)
        at = omega[np.argmax(np.abs(reduced - full)[load.shape[1] + i, j])] / (2 * np.pi)
        raise ValueError(f"the model and the full solve differ by {errors[i, j]:.3g} times the largest responses ({names[1][i]} for {names[0][j]} at "
                         f"{at:.4g} Hz{'' if trial is None else f', with a trial damping ratio of {trial:.0%} because the model has none'}), "
                         "so neither can be trusted. Rounding does this when a stiff body stands on a very soft support or is extremely "
                         "slender: use a stiffer support, hold the body in more places, or model the soft part by hand as a spring")
    # What the model answers with: its modes in the range, and the elastic part of the static response to each input.
    static = basis[:, zeros:] @ (gain[zeros:] / squares[zeros:, None])
    static = static[:, np.linalg.norm(gain[zeros:], axis=0) > RANK * np.linalg.norm(gain, axis=0)]
    for shapes, loads in ((basis[:, zeros:][:, usable if np.any(usable) else [0]], False), (static, True)):
        _structural_eigen.warn_locking(mesh, shapes[:body.size].T.reshape(-1, mesh.num_nodes, 3), youngs_modulus, poisson_ratio, loads=loads)
    return StructuralStateSpaceModel(
        np.sqrt(squares) / (2 * np.pi), _damping(squares, alpha, beta, modal_damping_ratio), gain, read, zeros,
        names[0],
        (*(("N",) * 3 + ("N*m",) * 3) * len(interfaces), *(r.unit for r in inputs.values())),
        names[1],
        (*(("m",) * 3 + ("rad",) * 3) * len(interfaces), *(r.unit for r in outputs.values())),
        MappingProxyType(dict(body.centers)), float(limit), float(np.ptp(mesh.nodes, axis=0).max()), omega / (2 * np.pi), errors,
        mode_shapes=MappingProxyType({None: basis[:body.size]}))


def join_state_space(models, *, connections, modal_damping_ratio=None):
    """One model of several bodies ``models`` {name: StructuralStateSpaceModel}, joined rigidly at pairs of interfaces.

    ``connections`` is a sequence of pairs ("body.interface", "body.interface") whose reference points coincide. Inputs, outputs and
    interfaces of the result are called ``body.name``; both names of a joined pair stay in use and mean the same motion. The result serves up to
    the lowest ``frequency_limit`` of the bodies. The damping of the bodies is kept when all have the same proportional coefficients;
    otherwise give ``modal_damping_ratio`` for the modes of the result.
    """
    refuse_text("modal_damping_ratio", modal_damping_ratio)
    if not isinstance(models, Mapping) or not models:
        raise ValueError("models must map names of bodies to StructuralStateSpaceModel")
    for name, model in models.items():
        if not isinstance(name, str) or not name or "." in name:
            raise ValueError("names of bodies must be text without a point")
        if not isinstance(model, StructuralStateSpaceModel):
            raise TypeError(f"models[{name!r}] must be a StructuralStateSpaceModel")
    start = dict(zip(models, np.cumsum([0, *(len(m.natural_frequency) for m in models.values())])))
    size = sum(len(m.natural_frequency) for m in models.values())
    squares = np.concatenate([(2 * np.pi * m.natural_frequency) ** 2 for m in models.values()])
    rate = np.concatenate([m.damping_rate for m in models.values()])
    loose = np.concatenate([np.arange(len(m.natural_frequency)) < m.rigid_mode_count for m in models.values()])
    centers = {f"{name}.{key}": value for name, model in models.items() for key, value in model.interface_position.items()}

    def motion(interface):
        name, _, key = interface.partition(".")
        model, rows = models[name], np.zeros((6, size))
        first = model.output_names.index(f"{key}.{MOTIONS[0]}")
        rows[:, start[name]:start[name] + len(model.natural_frequency)] = model.output_matrix[first:first + 6]
        return rows

    if isinstance(connections, str) or not isinstance(connections, (tuple, list)) or not connections:
        raise ValueError('connections must be a sequence of pairs ("body.interface", "body.interface")')
    rows, used = [], set()
    for pair in connections:
        if not isinstance(pair, (tuple, list)) or len(pair) != 2:
            raise ValueError('connections must be a sequence of pairs ("body.interface", "body.interface")')
        for interface in pair:
            if interface not in centers:
                raise ValueError(f"{interface!r} is not an interface; there are {list(centers)}")
        if pair[0] == pair[1] or frozenset(pair) in used:
            raise ValueError(f"the pair {tuple(pair)} joins an interface to itself or is given twice")
        used.add(frozenset(pair))
        distance = float(np.linalg.norm(centers[pair[0]] - centers[pair[1]]))
        if distance > 1e-6 * max(models[interface.partition(".")[0]].extent for interface in pair):
            raise ValueError(f"the reference points of {pair[0]!r} and {pair[1]!r} are {distance:.3g} m apart; give both interfaces the same position")
        rows.append(motion(pair[0]) - motion(pair[1]))
    rows = np.concatenate(rows)

    def unit_rows(matrix):
        return matrix / np.maximum(np.linalg.norm(matrix, axis=1, keepdims=True), np.finfo(float).tiny)

    # Rigid motions of the whole, from those of the bodies, so that they stay exactly free of strain.
    still = np.zeros((size, 0))
    if loose.any():
        amplitudes = _null(unit_rows(rows)[:, loose], int(loose.sum()))[0]
        still = np.zeros((size, amplitudes.shape[1]))
        still[loose] = amplitudes
    # With q = p / omega the strain energy is |p|^2 / 2, and the stiffness of a body with very high frequencies cannot drown that of a soft one.
    # The low modes are then the largest values of the mass against the stiffness.
    if loose.all():
        raise ValueError("no body has an elastic mode")
    elastic = np.sqrt(squares[~loose])
    omega = np.where(loose, elastic.min(), np.sqrt(squares))
    allowed = _null(unit_rows(np.vstack([rows / omega, still.T / omega])), size)[0]
    strain, moved = allowed * ~loose[:, None], allowed / omega[:, None]
    flexible, turn = linalg.eigh(moved.T @ moved, strain.T @ strain)
    flexible, turn = flexible[::-1], turn[:, ::-1]
    if len(flexible) and not flexible[-1] > 0:
        raise ValueError("the joined mass is not positive: rounding hides the mass of some part, because the natural "
                         "frequencies of the parts are too far apart (more than about 1e8 times); leave out the part that does not matter")
    values = np.concatenate([np.zeros(still.shape[1]), 1 / flexible])
    basis = np.column_stack([still, moved @ turn / np.sqrt(flexible)])
    if modal_damping_ratio is None:
        damping = basis.T @ (rate[:, None] * basis)
        level = np.sqrt(np.outer(np.diag(damping), np.diag(damping)))
        if np.any(np.abs(damping - np.diag(np.diag(damping))) > UNCOUPLED * level.max(initial=0.0)):
            raise ValueError("the bodies have different damping, or a ratio per mode, which couples the modes of the joined model; give "
                             "modal_damping_ratio, or build all with the same proportional damping coefficients")
        rate = np.diag(damping).copy()
    else:
        rate = _damping(values, 0.0, 0.0, modal_damping_ratio)
    parts = {name: basis[start[name]:start[name] + len(m.natural_frequency)] for name, m in models.items()}
    gain = np.column_stack([parts[name].T @ m.input_matrix for name, m in models.items()])
    read = np.vstack([m.output_matrix @ parts[name] for name, m in models.items()])
    shapes = {name if key is None else f"{name}.{key}": value @ parts[name]
              for name, m in models.items() if m.mode_shapes is not None for key, value in m.mode_shapes.items()}
    return StructuralStateSpaceModel(
        np.sqrt(values) / (2 * np.pi), rate, gain, read, still.shape[1],
        tuple(f"{name}.{key}" for name, m in models.items() for key in m.input_names), tuple(u for m in models.values() for u in m.input_units),
        tuple(f"{name}.{key}" for name, m in models.items() for key in m.output_names), tuple(u for m in models.values() for u in m.output_units),
        MappingProxyType(centers), min(m.frequency_limit for m in models.values()),
        max(m.extent for m in models.values()), np.empty(0), np.full((len(read), gain.shape[1]), np.nan),
        mode_shapes=MappingProxyType(shapes) if shapes else None,
        notes=tuple(f"{name}: {note}" for name, m in models.items() for note in m.notes))
