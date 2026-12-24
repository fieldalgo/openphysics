# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The moving frame of a porous absorber on ten-node tetrahedra: ``_moving_frame2d`` with three displacements, for ``acoustics3d``.

The weak form there, int S(u):eps(v) - omega^2 r u.v - g (grad p.v + u.grad q) + grad p.grad q / (omega^2 rho) - p q / K, is
multiplied by omega^2 here, as ``acoustics3d`` writes the pressure. exp(-i omega t). A wall may face any way: the displacement of a
node on one is taken along its normal and across it, and only the first is held where the frame slides. Package-private."""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from ._acoustics3d_common import P2_UNIT_MASS, face_areas
from ._interior_interfaces3d import FACE_NODES
from ._mhd_ordering import elimination_order
from ._pivot_check import pivots_accepted
from ._thermal3d_p2 import FACE_MASS, basis, basis_gradients
from ._thermoviscous2d import energy, work
from .buckling3d import RULE14
from .core.tets import tet_gradients
from .mesh3d import OUTWARD_FACES, face_owners

#: directions whose sine is below this are one: the walls of a mesh are flat to about 1e-12
SAME_DIRECTION = 1e-6
#: the largest backward error (max norms) of a solution that is returned; measured below 1e-15
LARGEST_BACKWARD_ERROR = 1e-10
#: cosine of the least angle between two flat parts of one sliding wall
LEAST_BEND = np.cos(np.radians(30))

#: (Q, 10, 4) d phi_i / d lambda_a, three of the four at a time
_REF = np.concatenate([basis_gradients(np.eye(4)[None, :, part], RULE14[0])[0] for part in (slice(0, 3), slice(1, 4))], axis=2)[..., [0, 1, 2, 5]]
_STIFF = np.einsum("q,qia,qjb->iajb", RULE14[1], _REF, _REF)                      # int over a tetrahedron, per unit volume
_SLOPE = np.einsum("q,qi,qja->ija", RULE14[1], basis(RULE14[0]), _REF)


#: the four-point rule, exact for the quadratic products of two strains
_FOUR = np.full((4, 4), (5 - np.sqrt(5)) / 20) + np.eye(4) * np.sqrt(5) / 5


class Strains:
    """The products of int S(u):eps(v) from the strains of the elements, themselves from the differences to an element's first node, as
    ``acoustics3d._Gradients`` does for the pressure. Lame's constants ``lam`` and ``n`` per tetrahedron; u (3 count,)."""

    def __init__(self, grad, volume, cells, lam, n, count):
        self.basis = basis_gradients(grad, _FOUR)
        self.weight, self.cells, self.lam, self.n, self.count = volume / 4, cells, lam, n, count

    def _parts(self, u):
        """The differences of u (T,10,3), the strains and the stresses (T,Q,3,3)."""
        local = u.reshape(3, -1).T[self.cells]
        local = local - local[:, :1]
        slope = np.einsum("tqid,tic->tqcd", self.basis, local, optimize=True)
        strain = (slope + np.swapaxes(slope, 2, 3)) / 2
        trace = np.trace(strain, axis1=2, axis2=3)
        return local, strain, 2 * self.n[:, None, None, None] * strain + (self.lam[:, None] * trace)[..., None, None] * np.eye(3)

    def __call__(self, u):
        stress = self._parts(u)[2] * self.weight[:, None, None, None]
        local = np.einsum("tqid,tqcd->tci", self.basis, stress, optimize=True)
        at = (np.arange(3)[:, None] * self.count + self.cells[:, None, :]).ravel()
        return np.bincount(at, local.real.ravel(), 3 * self.count) + 1j * np.bincount(at, local.imag.ravel(), 3 * self.count)

    def cancellation(self, u):
        """How many times the rounding of the terms of the strains exceeds that of the energy they add up to."""
        local, strain, stress = self._parts(u)
        stress = np.abs(stress) * self.weight[:, None, None, None]
        energy = np.sum(stress * np.abs(strain))
        terms = np.einsum("tqid,tic->tqcd", np.abs(self.basis), np.abs(local), optimize=True)
        return 2 * np.sum(stress * terms) / energy if energy > 0 else 1.0


def _assemble(rows, cols, local, shape):
    n, m = rows.shape[1], cols.shape[1]
    return sp.coo_matrix((local.ravel(), (np.repeat(rows, m, axis=1).ravel(), np.tile(cols, (1, n)).ravel())), shape=shape).tocsr()


class Walls:
    """What holds the frame's nodes: up to three orthonormal directions per node, and the displacement along each."""

    def __init__(self, count):
        self.rank, self.value = np.zeros(count, dtype=int), np.zeros((count, 3), dtype=complex)
        self.axes, self.size = np.tile(np.eye(3), (count, 1, 1)), 0.0

    def hold(self, nodes, direction, value):
        """The displacement of ``nodes``, each given once, along the unit vector ``direction`` is ``value``."""
        self.size = max(self.size, abs(value))
        known = np.arange(3) < self.rank[nodes][:, None]
        along = np.where(known, self.axes[nodes] @ direction, 0.0)
        rest = direction - np.einsum("nk,nkd->nd", along, self.axes[nodes])
        length, expected = np.linalg.norm(rest, axis=1), np.sum(along * self.value[nodes], axis=1)
        old = length < SAME_DIRECTION
        if np.any(np.abs(expected[old] - value) > 1e-9 * self.size):
            raise ValueError("two walls that hold a moving frame ask for different displacements where they meet: a wall that vibrates "
                             "beside one that does not (put the second in sliding_walls), or a curved wall with outward_normal_velocity")
        new, at = nodes[~old], self.rank[nodes[~old]]
        self.axes[new, at] = rest[~old] / length[~old, None]
        self.value[new, at] = (value - expected[~old]) / length[~old]
        self.rank[new] += 1

    def finish(self):
        """((3 N, 3 N) rotation R of u = R y, component by component, held (3 N,), value (3 N,)), the free directions filled in."""
        for rank in (1, 2):
            at = np.flatnonzero(self.rank == rank)
            q = self.axes[at]
            if rank == 1:                                                # the coordinate axis farthest from the normal
                other = np.eye(3)[np.argmin(np.abs(q[:, 0]), axis=1)]
                other = other - np.sum(other * q[:, 0], axis=1)[:, None] * q[:, 0]
                self.axes[at, 1] = q[:, 1] = other / np.linalg.norm(other, axis=1)[:, None]
            self.axes[at, 2] = np.cross(q[:, 0], q[:, 1])
        turn = sp.bmat([[sp.diags(self.axes[:, k, d]) for k in range(3)] for d in range(3)], format="csr")
        held = np.arange(3) < self.rank[:, None]
        turn.eliminate_zeros()
        return turn, held.T.ravel(), np.where(held, self.value, 0.0).T.ravel()


class Frames:
    """The frames of a mesh: their unknowns (three displacements at each of ``dofs``), matrices and mounting.

    ``cells`` (T, 10) in the numbering of the pressures, ``linear`` their straight mesh; ``materials`` [(cells, r, g, lambda, N)];
    ``sheets`` [(faces on the frame, the same on the gas, kg/m^2)], the first wound out of the frame; ``walls`` [(faces, normals, normal
    displacement, slides)]. Two frames that touch share their displacement there."""

    def __init__(self, linear, cells, size, omega, materials, sheets, walls):
        t = np.concatenate([m[0] for m in materials])
        r, g, lam, n = (np.concatenate([np.full(len(m[0]), m[k], dtype=complex) for m in materials]) for k in (1, 2, 3, 4))
        self.dofs, local = np.unique(cells[t], return_inverse=True)
        self.number = np.full(size, -1)
        self.number[self.dofs] = np.arange(len(self.dofs))
        self.count = m = len(self.dofs)
        self.w2, self.nodes = omega ** 2, size
        local = local.reshape(-1, 10)
        grad, volume = tet_gradients(linear)
        grad, volume = grad[t], volume[t]
        full = np.einsum("t,iajb,tac,tbd->tcdij", volume, _STIFF, grad, grad, optimize=True)            # int d_c phi_i d_d phi_j
        trace = full[:, 0, 0] + full[:, 1, 1] + full[:, 2, 2]
        slope = np.einsum("t,ija,tad->tdij", volume, _SLOPE, grad, optimize=True)                       # int phi_i d_d phi_j

        def stress(lam, n):
            """int S(u):eps(v) with Lame's constants per tetrahedron."""
            lam, n = lam[:, None, None], n[:, None, None]
            return sp.bmat([[_assemble(local, local, n * (np.swapaxes(full[:, c, d], 1, 2) + (trace if c == d else 0.0)) + lam * full[:, c, d],
                                       (m, m)) for d in range(3)] for c in range(3)], format="csr")

        def moved(value):
            """int value u.v."""
            return sp.block_diag([_assemble(local, local, (value * volume)[:, None, None] * P2_UNIT_MASS, (m, m))] * 3, format="csr")

        def coupled(value):
            """int value grad p.v, (3 m, size)."""
            return sp.vstack([_assemble(local, cells[t], value[:, None, None] * slope[:, d], (m, size)) for d in range(3)], format="csr")

        self.lost_stress, self.lost_mass, self.lost_coupling = stress(lam.imag, n.imag), moved(r.imag), coupled(g.imag)
        elastic, inert = stress(lam, n), moved(r)
        self.strains, self.inert = Strains(grad, volume, local, lam, n, m), self.w2 * inert
        self.own, self.coupling = elastic - self.inert, -coupled(g)
        self.stiffness = abs(elastic).diagonal() + self.w2 * abs(inert).diagonal()
        for frame, gas, density in sheets:
            skin, pull = self._sheet(linear.nodes, frame, gas)
            self.own, self.coupling = self.own - self.w2 * density * skin, self.coupling - pull
            self.inert = self.inert + self.w2 * density * skin
            self.stiffness += self.w2 * density * skin.diagonal()
        hold = Walls(m)
        for faces, normals, shift, slides in walls:
            self._mount(hold, faces, normals, shift, slides)
        self.turn, self.held, self.value = hold.finish()

    def _sheet(self, nodes, frame, gas):
        """(int u.v, int (p_frame - p_gas) n.v) over a sheet, n out of the frame. The sheet closes the pores: gas, frame and pore
        air share its normal displacement, and the frame carries the pressure difference and the sheet's inertia."""
        corner = nodes[frame[:, :3]]
        half = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]) / 2                    # n times the area
        own, shape = self.number[frame], (self.count, self.nodes)
        mass = _assemble(own, own, face_areas(nodes, frame)[:, None, None] * FACE_MASS, (self.count, self.count))
        pull = [_assemble(own, frame, side[:, None, None] * FACE_MASS, shape) - _assemble(own, gas, side[:, None, None] * FACE_MASS, shape)
                for side in half.T]
        return sp.block_diag([mass] * 3, format="csr"), sp.vstack(pull, format="csr")

    def _mount(self, hold, faces, normals, shift, slides):
        at = self.number[faces]
        if slides:                                                       # flat: one normal
            hold.hold(np.unique(at), normals[0], shift)
            return
        moved = np.zeros((self.count, 3), dtype=complex)
        moved[at] = shift * normals[:, None, :]                          # a node of two faces keeps the last, and the next line compares
        if np.any(np.abs(moved[at] - shift * normals[:, None, :]) > 1e-9 * abs(shift)):
            raise ValueError("a curved wall in bonded_walls has an outward_normal_velocity, which moves its faces different ways: a frame "
                             "that is glued to it cannot follow. Give each flat part a tag of its own")
        nodes = np.unique(at)
        for value in np.unique(moved[nodes], axis=0):
            same = nodes[np.all(moved[nodes] == value, axis=1)]
            for axis in range(3):
                hold.hold(same, np.eye(3)[axis], value[axis])

    def solve(self, system, load, pressure, fixed, scale, spread, origin, points, corrected):
        """(y, u): the unknowns y of the pressure and the displacement (3 m,), of the pressures' ``system`` y = ``load`` where ``fixed``
        ones keep ``pressure``. ``spread`` is T of p = T y or None, ``scale`` the size of each y; ``origin`` the node behind each
        pressure and ``points`` the nodes, for the order of elimination. ``corrected(values, solve, held, free, elastic, others, load, moves)``
        gives the free unknowns with the rounding of both stiffnesses taken off: ``elastic(x)`` are the frame's elastic forces, ``others(x)``
        what the coupling and the frame's mass add to the products of ``system``, and ``moves(x)`` is the displacement."""
        size = self.nodes
        coupling = self.turn.T @ self.coupling
        coupling = coupling if spread is None else coupling @ spread
        own = self.w2 * (self.turn.T @ self.own @ self.turn)
        whole = sp.bmat([[system, self.w2 * coupling.T], [self.w2 * coupling, own]], format="csr")
        stiffness = np.tile(np.mean(self.stiffness.reshape(3, -1), axis=0), 3)
        typical = np.mean(np.abs(scale ** 2 * system.diagonal()))
        scale = np.concatenate([scale, np.sqrt(typical / (self.w2 * stiffness))])
        x, held = np.concatenate([pressure, self.value]), np.concatenate([fixed, self.held])
        known, forces = x.copy(), np.concatenate([load, np.zeros(3 * self.count)])
        load = scale * (forces - whole @ x)

        def moves(x):
            return self.turn @ x[size:]

        def elastic(x):
            return self.w2 * (self.turn.T @ self.strains(moves(x)))

        def others(x):
            return np.concatenate([self.w2 * (coupling.T @ x[size:]),
                                   self.w2 * (coupling @ x[:size] - self.turn.T @ (self.inert @ moves(x)))])
        whole = sp.diags(scale) @ whole @ sp.diags(scale)
        behind = np.concatenate([origin, np.tile(origin[self.dofs], 3)])
        free = np.flatnonzero(~held)
        found, solve = factored(whole.tocsr()[free][:, free].tocsc(), load[free], points[behind[free]], behind[free])
        x[free] = corrected(scale[free] * found, lambda v: scale[free] * solve(scale[free] * v), known, free, elastic, others,
                            forces, moves)
        return x[:size], moves(x)

    def powers(self, p, u, omega):
        """(lost in the frame, what its motion adds to the loss in the pores), W."""
        return (-0.5 * omega * energy(u, self.lost_stress),              # the moduli are E (1 - i eta)
                0.5 * omega * (omega ** 2 * energy(u, self.lost_mass) + 2 * work(u, self.lost_coupling @ p)))

    def displacement(self, u):
        """(N, 3), nan off the frames."""
        out = np.full((self.nodes, 3), complex(np.nan, np.nan))
        out[self.dofs] = u.reshape(3, -1).T
        return out


def cost(unknowns):
    """How much a direct solve of ``unknowns`` takes on one core, in words, scaled from the measured 6.6 GB and 214 s of 91,390 on an
    unstructured mesh; a regular one takes about 0.6 of the memory and 0.35 of the time, one with shifted nodes 1.3 and 1.9."""
    share = unknowns / 91_390
    return f"about {6.6 * share ** 1.35:.2g} GB of memory and {max(1, round(214 * share ** 2 / 60))} minutes per frequency on one core"


HELPS = "use a coarser mesh or a part of the model between sliding walls (a panel with two planes of symmetry needs a quarter)"


def elimination(matrix, points, nodes):
    """The order in which to eliminate the unknowns of ``matrix``: nested dissection of the ``nodes`` they belong to, each counted once. With
    a frame's node counted four times, a mesh of gas and foam is not cut along the face between them, and the factor doubles."""
    _, first, node = np.unique(nodes, return_index=True, return_inverse=True)
    entries, shape = matrix.tocoo(), (len(first), len(first))
    graph = sp.csr_matrix((np.ones(entries.nnz), (node[entries.row], node[entries.col])), shape=shape)
    rank = np.empty(len(first), dtype=int)
    rank[elimination_order(graph, points[first], np.zeros(len(first), dtype=bool))] = np.arange(len(first))
    return np.argsort(rank[node], kind="stable")


def factored(matrix, load, points, nodes):
    """The solution of the symmetric ``matrix`` and a function that solves for other loads. The unknowns sit at ``points`` and belong to
    ``nodes``; factored in the order of ``elimination`` with diagonal pivots, or, where that solution is not good, with partial pivoting in the same order. Without a
    solution whose backward error is at rounding level there is none. ``lu.U`` is not read: SciPy
    copies the whole factor for it, nearly doubling the memory."""
    singular, error = "singular acoustic system: the frequency is a resonance of the cavity or of the frame in it", None
    try:
        order = elimination(matrix, points, nodes)
        matrix, load = matrix[order][:, order].tocsc(), load[order]
        norm = float(abs(matrix).sum(axis=1).max())
        for options in (dict(diag_pivot_thresh=0.01, options={"SymmetricMode": True}), {}):
            lu = None                                                              # the first factor makes room for the second
            try:
                lu = splu(matrix, permc_spec="NATURAL", **options)
            except RuntimeError:
                continue
            if not pivots_accepted(matrix, lu):
                continue
            x = lu.solve(load)
            x = x + lu.solve(load - matrix @ x)
            if not np.all(np.isfinite(x)):
                continue
            size = norm * float(np.abs(x).max()) + float(np.abs(load).max())
            error = float(np.abs(matrix @ x - load).max()) / size if size else 0.0
            if error <= LARGEST_BACKWARD_ERROR:
                def solve(load, lu=lu):
                    out = np.empty_like(x)
                    out[order] = lu.solve(load[order])
                    return out
                out = np.empty_like(x)
                out[order] = x
                return out, solve
    except MemoryError as exc:
        raise MemoryError(f"the direct solve of {matrix.shape[0]:,} unknowns with a moving frame did not fit in memory; it takes "
                          f"{cost(matrix.shape[0])}: {HELPS}") from exc
    if error is None:
        raise ValueError(singular)
    raise ValueError(f"the solve with a moving frame is not accurate: its backward error is {error:.1e}, above {LARGEST_BACKWARD_ERROR:.0e}, after "
                     "partial pivoting too; no field is returned. Check the materials' values and the shape of the elements")


def _flat_parts(faces, normals, tag):
    """The flat parts of a sliding wall, [the numbers of the faces that look one way]; a curved wall, whose neighbours differ little, is
    refused: its nodes would be held along every one of their normals."""
    left, parts = np.arange(len(faces)), []
    while len(left):
        same = np.linalg.norm(normals[left] - normals[left[0]], axis=1) < SAME_DIRECTION
        parts.append(left[same])
        left = left[~same]
    part = np.empty(len(faces), dtype=int)
    for i, own in enumerate(parts):
        part[own] = i
    order = np.argsort(faces[:, 3:].ravel(), kind="stable")                       # a midpoint stands for its edge
    edge, face = faces[:, 3:].ravel()[order], order // 3
    one, two = (part[side[edge[1:] == edge[:-1]]] for side in (face[:-1], face[1:]))
    looks = normals[[own[0] for own in parts]]
    if np.any((one != two) & (np.sum(looks[one] * looks[two], axis=1) > LEAST_BEND)):
        raise ValueError(f"sliding_walls: {tag!r} is curved (faces that meet differ by less than 30 degrees); a frame slides on flat walls alone")
    return parts


def mounting(mesh, cells, moving, bonded, sliding, shift, free):
    """The ``walls`` of ``Frames`` for the tags ``bonded`` and ``sliding`` of ``mesh`` (before any cut) beside the tetrahedra ``moving``: every
    wall that touches a frame needs one. ``cells`` are the tetrahedra (T, 10) in the solve's numbering, ``shift`` {tag: normal
    displacement} and ``free`` the tags with a pressure or an impedance."""
    mounts = {**dict.fromkeys(bonded, False), **dict.fromkeys(sliding, True)}
    if len(mounts) < len(bonded) + len(sliding):
        raise ValueError("a tag is given twice in bonded_walls and sliding_walls")
    outer = mesh.boundary_faces()
    owner = face_owners(mesh.tets, mesh.num_nodes, outer)[0][:, 0]
    outer = owner[np.isin(owner // 4, moving)]                                    # slots 4 t + k beside a frame
    slots = {tag: face_owners(mesh.tets, mesh.num_nodes, faces)[0][:, 0] for tag, faces in mesh.tagged_faces.items() if len(faces)}
    open_ = np.concatenate([np.zeros(0, dtype=np.int64), *(slots[tag] for tag in free)])
    left, out = np.setdiff1d(outer, open_), []
    for tag, slides in mounts.items():
        name = "sliding_walls" if slides else "bonded_walls"
        if tag not in slots:
            raise ValueError(f"{name}: unknown or empty exterior face tag {tag!r}")
        own = np.intersect1d(slots[tag], outer)
        if not len(own):
            raise ValueError(f"{name}: no face of {tag!r} is a wall beside a moving frame")
        if np.isin(own, open_).any():
            raise ValueError(f"{name}: {tag!r} has a pressure or an impedance beside the moving frame, where the frame is free")
        if not np.isin(own, left).all():
            raise ValueError(f"{name}: {tag!r} shares a face with another tag of bonded_walls or sliding_walls")
        left = np.setdiff1d(left, own)
        corner = mesh.nodes[mesh.tets[own // 4][np.arange(len(own))[:, None], OUTWARD_FACES[own % 4]]]
        normals = np.cross(corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0])
        normals = normals / np.linalg.norm(normals, axis=1)[:, None]
        faces = cells[own // 4][np.arange(len(own))[:, None], FACE_NODES[own % 4]]
        for part in _flat_parts(faces, normals, tag) if slides else (np.arange(len(own)),):
            out.append((faces[part], normals[part], shift.get(tag, 0.0), slides))
    if len(left):
        where = [repr(tag) for tag, own in slots.items() if np.isin(own, left).any()]
        x, y, z = mesh.nodes[mesh.tets[left[0] // 4][OUTWARD_FACES[left[0] % 4]]].mean(axis=0)
        raise ValueError(f"a wall touches a moving frame near ({x:.4g}, {y:.4g}, {z:.4g}) m" + (f" (tag {', '.join(sorted(where))})" if where else "")
                         + " and is in neither bonded_walls nor sliding_walls: say whether the frame is glued to it")
    return out
