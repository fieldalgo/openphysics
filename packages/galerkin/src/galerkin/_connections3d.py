# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Internal module, consistent units: links, springs, bonds and pretension sections of a 3D solid by elimination.

Three vectors are used. ``e`` holds the nodal displacements (3 per node) and six numbers per rigid link: the
translation of its faces' centroid and its rotation times the face size. ``raw`` is ``e`` followed by one overlap per
pretension section. ``y`` holds the independent unknowns. ``e = tie @ raw`` and ``raw = lift @ y + raw_known``, so the
operator ``T^T K T`` with ``T = tie @ lift`` stays symmetric positive definite. The motion of a distributing point is a
linear function of the nodal displacements and is no unknown.
"""
import numpy as np
from scipy import sparse

from . import _elasticity3d, _pencil3d, _spd_solve, _structural_eigen
from ._bond_resultant3d import bond_sides
from ._matched_faces3d import matched_surface_pairs
from ._quadratic_bulk3d import QuadraticBulk, tet10_basis
from ._solid_section_field3d import SectionField, SectionSpace
from ._tetra_materials import region_property
from .core.quadrature import triangle_symmetric_rule
from .mesh3d import Mesh3D
from .quadratic_mesh3d import QuadraticMesh3D

_RANK_TOLERANCE = 1e-9
_PLANE_TOLERANCE = 1e-8
#: a solve whose last correction changes an unknown or a stress by more than this part of the largest one is refused
_ANSWER_LIMIT = 1e-9
COMPONENTS = ("ux", "uy", "uz", "rx", "ry", "rz")


def cross_matrix(a):
    """C with ``C @ t = t x a``: the displacement at offset ``a`` of a rotation ``t``."""
    return np.array([[0., a[2], -a[1]], [-a[2], 0., a[0]], [a[1], -a[0], 0.]])


def _rigid_rows(offsets):
    """(3n, 6) displacements at ``offsets`` (n, 3) of the six unit motions."""
    rows = np.zeros((len(offsets), 3, 6))
    rows[:, np.arange(3), np.arange(3)] = 1.
    x, y, z = offsets.T
    rows[:, 0, 4], rows[:, 0, 5] = z, -y
    rows[:, 1, 3], rows[:, 1, 5] = -z, x
    rows[:, 2, 3], rows[:, 2, 4] = y, -x
    return rows.reshape(-1, 6)


class Point:
    """The faces of one link, with their centroid, size and the caller's reference position."""

    def __init__(self, mesh, name, link, distributing):
        self.name, self.distributing = name, distributing
        chosen = []
        for tag in link.faces:
            if tag not in mesh.tagged_faces or not len(mesh.tagged_faces[tag]):
                raise ValueError(f"link {name!r} needs a nonempty face tag, got {tag!r}")
            chosen.append(mesh.tagged_faces[tag])
        faces = np.concatenate(chosen)
        _, first = np.unique(np.sort(faces[:, :3], axis=1), axis=0, return_index=True)
        faces = faces[np.sort(first)]
        self.nodes, local = np.unique(faces, return_inverse=True)
        local = local.reshape(faces.shape)
        corners = mesh.nodes[faces[:, :3]]
        origin = corners[0, 0]
        size = np.max(np.ptp(mesh.nodes[self.nodes], axis=0))
        # A binary scale keeps the relative coordinates exact.
        self.size = float(np.ldexp(1., int(np.frexp(size)[1])))
        corners = (corners - origin) / self.size
        area = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1) / 2
        centre = area @ corners.mean(axis=1) / area.sum()
        self.centroid = origin + self.size * centre
        self.offsets = (mesh.nodes[self.nodes] - origin) / self.size - centre
        self.position = link.position
        self.arm = (link.position - origin) / self.size - centre
        if not np.all(np.isfinite(self.arm)):
            raise ValueError(f"link {name!r}: position is too far from the faces")
        if distributing:
            self._average(corners - centre, area / area.sum(), local)

    def _average(self, corners, weight, local):
        """``mean`` (6, 3n): the surface least-squares rigid motion (translation, size x rotation) of the faces."""
        bary, rule = triangle_symmetric_rule(4)
        shape = bary
        if local.shape[1] == 6:
            shape = np.hstack((bary * (2 * bary - 1), 4 * bary[:, [0, 1, 2]] * bary[:, [1, 2, 0]]))
        points = np.einsum("qa,fad->fqd", bary, corners)
        measure = weight[:, None] * rule
        second = np.einsum("fq,fqi,fqj->ij", measure, points, points)
        inertia = np.trace(second) * np.eye(3) - second
        value = np.zeros(len(self.nodes))
        first = np.zeros((len(self.nodes), 3))
        np.add.at(value, local, np.einsum("fq,qi->fi", measure, shape))
        np.add.at(first, local, np.einsum("fq,qi,fqd->fid", measure, shape, points))
        rows = _rigid_rows(first)          # its rotation columns are r x of the first moments
        rows[:, :3] *= np.repeat(value, 3)[:, None]
        rows[:, 3:] = np.linalg.solve(inertia, rows[:, 3:].T).T
        self.mean = rows.T

    def to_internal(self, position=None):
        """(6, 6): the motion (displacement, size x rotation) at ``position`` from the internal motion."""
        arm = self.arm if position is None else self.arm + (position - self.position) / self.size
        out = np.eye(6)
        out[:3, 3:] = cross_matrix(arm)
        return out


class Section:
    """One pretension section: matching nodes of its two sides and the outward normal of the first."""

    def __init__(self, mesh, name, first, second):
        self.name, self.first_faces = name, first
        self.a, at = np.unique(first, return_index=True)
        self.b = second.ravel()[at]
        points = mesh.nodes[first[:, :3]]
        normals = _elasticity3d.outward_normals(mesh.nodes, np.asarray(mesh.tets)[:, :4], first[:, :3])
        area = np.linalg.norm(np.cross(points[:, 1] - points[:, 0], points[:, 2] - points[:, 0]), axis=1)
        normal = (area / area.sum()) @ normals
        length = np.linalg.norm(normal)
        flat = length > 0.5
        if flat:
            normal = normal / length
            normal[np.abs(normal) < 1e-14] = 0.
            normal /= np.linalg.norm(normal)
            offset = mesh.nodes[self.a] - mesh.nodes[self.a[0]]
            flat = (np.max(np.abs(offset @ normal)) <= _PLANE_TOLERANCE * np.max(np.abs(offset))
                    and np.min(normals @ normal) > 1 - _PLANE_TOLERANCE)
        if not flat:
            raise ValueError(f"pretension section {name!r} must be planar")
        self.normal = normal


class Connected:
    """Assembled operator of a solid with its connections; ``solve`` gives ``raw``."""

    def __init__(self, mesh, *, youngs_modulus, poisson_ratio, prescribed, links, prescribed_points, springs, sections,
                 bonds, body_force_density=None, traction=None):
        if not isinstance(mesh, (Mesh3D, QuadraticMesh3D)):
            raise TypeError("connected 3D elasticity requires a Mesh3D or QuadraticMesh3D")
        self.mesh = mesh
        if isinstance(mesh, QuadraticMesh3D):
            self.bulk = QuadraticBulk(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio,
                                      body_force_density=body_force_density, traction=traction)
            self.stiffness, self.applied = self.bulk.stiffness, self.bulk.applied
            self.space = SectionSpace(mesh, self.bulk.gradients, self.bulk.shear, self.bulk.lame, tet10_basis)
        else:
            self.bulk = None
            self.gradients, self.volumes = _elasticity3d.element_geometry(mesh)
            _, _, self.shear, self.lame = _elasticity3d.elastic_moduli(mesh, youngs_modulus, poisson_ratio)
            self.applied = _elasticity3d.applied_load(mesh, self.volumes, body_force_density, traction)
            self.stiffness = _elasticity3d.stiffness_matrix(mesh, self.gradients, self.volumes, self.shear, self.lame)
            self.space = SectionSpace(mesh, self.gradients, self.shear, self.lame)
        if not np.all(np.isfinite(self.stiffness.data)):
            raise ValueError("elastic stiffness exceeds floating-point range")
        self.points = [Point(mesh, name, link, distributing) for name, link, distributing in links]
        self.index = {point.name: i for i, point in enumerate(self.points)}
        self.rigid = [p for p in self.points if not p.distributing]
        self.nodal = 3 * mesh.num_nodes
        for i, point in enumerate(self.rigid):
            point.start = self.nodal + 6 * i
        self.size = self.nodal + 6 * len(self.rigid)
        self._match(bonds, sections, traction)
        self._tie()
        self._lift(prescribed, prescribed_points)
        self.spring_records = list(springs)
        self.springs = [self._spring(name, spring) for name, spring in springs]
        self._check_held()
        operator = sparse.block_diag((self.stiffness, sparse.csr_matrix((6 * len(self.rigid),) * 2)), format="csr")
        for motion, stiffness, _ in self.springs:
            operator = operator + motion.T @ sparse.diags(stiffness) @ motion
        self.operator = operator.tocsr()

    def elastic(self, e):
        """Strain, stress and internal nodal forces from displacement differences within each element.

        The product of the assembled stiffness with ``e`` loses digits when a body on soft springs moves much further
        than it deforms; the differences do not."""
        displacement = e[:self.nodal].reshape(-1, 3)
        if self.bulk is not None:
            return self.bulk.fields(displacement)
        strain, stress = _elasticity3d.strain_stress(self.mesh, displacement, self.gradients, self.shear, self.lame)
        internal = np.zeros_like(displacement)
        np.add.at(internal, self.mesh.tets, np.einsum("tij,taj,t->tai", stress, self.gradients, self.volumes))
        return strain, stress, internal

    def spring_forces(self, e):
        """The springs' part of ``operator @ e``."""
        force = np.zeros(self.size)
        for motion, stiffness, _ in self.springs:
            force += motion.T @ (stiffness * (motion @ e))
        return force

    # ------------------------------------------------------------------------------------------ constraints

    def _match(self, bonds, sections, traction):
        mesh = self.mesh
        geometry = mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh
        pairs = [*bonds, *(section.faces for _, section in sections)]
        loaded = [geometry.tagged_faces[tag] for tag in traction or ()]
        matched = list(matched_surface_pairs(geometry, pairs, loaded,
                                             "bonded interfaces and pretension sections")) if pairs else []
        lifted = [(a, b) if geometry is mesh else (mesh.lift_faces(a), mesh.lift_faces(b)) for _, a, b in matched]
        self.bond_pairs = [tuple(pair) for pair in bonds]
        self.bonded = lifted[:len(bonds)]
        self.sections = [Section(mesh, name, *pair) for (name, _), pair in zip(sections, lifted[len(bonds):])]
        self.adjustments = [section.adjustment for _, section in sections]
        self.axial_forces = [section.axial_force for _, section in sections]

    def _tie(self):
        """``tie``: every nodal and rigid-point component from the masters and the section overlaps."""
        count = self.mesh.num_nodes
        owner = np.full(count, -1)              # which tie a node belongs to; a node may be in one only
        names = []

        def claim(nodes, label):
            taken = nodes[owner[nodes] >= 0]
            if len(taken):
                raise ValueError(f"node {int(taken[0])} belongs to both {names[owner[taken[0]]]} and {label}; "
                                 "a node can be tied once")
            owner[nodes] = len(names)
            names.append(label)

        self.groups = np.arange(count)
        if self.bonded:
            edges = np.concatenate([np.column_stack((a.ravel(), b.ravel())) for a, b in self.bonded])
            graph = sparse.csr_matrix((np.ones(len(edges), dtype=bool), edges.T), shape=(count, count))
            label = sparse.csgraph.connected_components(graph, directed=False)[1]
            _, first = np.unique(label, return_index=True)
            self.groups = first[label]
            claim(np.unique(edges), "a bonded interface")
        self.bonded_nodes = owner >= 0
        master = (3 * self.groups[:, None] + np.arange(3)).ravel()
        own = np.ones(self.nodal, dtype=bool)
        rows, columns, values = [], [], []
        for i, section in enumerate(self.sections):
            claim(np.concatenate((section.a, section.b)), f"pretension section {section.name!r}")
            a, b = ((3 * nodes[:, None] + np.arange(3)).ravel() for nodes in (section.a, section.b))
            master[a] = b
            rows.append(a)
            columns.append(np.full(len(a), self.size + i))
            values.append(np.tile(section.normal, len(section.a)))
        for point in self.rigid:
            claim(point.nodes, f"rigid link {point.name!r}")
            dofs = (3 * point.nodes[:, None] + np.arange(3)).ravel()
            own[dofs] = False
            rows.append(np.repeat(dofs, 6))
            columns.append(np.tile(point.start + np.arange(6), len(dofs)))
            values.append(_rigid_rows(point.offsets).ravel())
        self.master, self.own = master, own
        kept = np.flatnonzero(own)
        extra = np.arange(self.nodal, self.size)
        rows += [kept, extra]
        columns += [master[kept], extra]
        values += [np.ones(len(kept)), np.ones(len(extra))]
        self.tie = sparse.coo_matrix((np.concatenate(values), (np.concatenate(rows), np.concatenate(columns))),
                                     shape=(self.size, self.size + len(self.sections))).tocsr()
        self.tie.eliminate_zeros()

    def _lift(self, prescribed, prescribed_points):
        known = np.zeros(self.size + len(self.sections))
        fixed = _elasticity3d.constrained_dofs(self.mesh, prescribed, allow_rigid_modes=True)
        support = {}
        for dof, value in fixed.items():
            if not self.own[dof]:
                raise ValueError(f"prescribed_displacement on node {dof // 3}, which a rigid link moves; prescribe the "
                                 "link's point instead")
            if self.tie.indptr[dof + 1] - self.tie.indptr[dof] != 1:
                raise ValueError(f"prescribed_displacement on node {dof // 3} along the normal of a pretension section; "
                                 "prescribe the matching node of the second face")
            if self.master[dof] in support:
                raise ValueError("prescribe each tied displacement component on only one of its nodes")
            support[int(self.master[dof])] = dof
            known[self.master[dof]] = value
        self.supports = support
        free = np.zeros(len(known), dtype=bool)
        free[self.master[self.own]] = True
        free[list(support)] = False
        for i, value in enumerate(self.adjustments):
            free[self.size + i] = value is None
            known[self.size + i] = 0. if value is None else value
        entries = [np.ones(int(free.sum()))]
        rows, columns = [np.flatnonzero(free)], [np.arange(int(free.sum()))]
        width = len(columns[0])
        self.held_points = {}
        for point in self.rigid:
            held = prescribed_points.get(point.name, {})
            basis = np.eye(6)
            if held:
                chosen = sorted(held)
                self.held_points[point.name] = chosen
                conditions = point.to_internal()[chosen]
                values = np.array([held[c] * (point.size if c > 2 else 1.) for c in chosen])
                left, singular, right = np.linalg.svd(conditions)
                known[point.start:point.start + 6] = right[:len(chosen)].T @ ((left.T @ values) / singular)
                basis = right[len(chosen):].T
            rows.append(np.repeat(point.start + np.arange(6), basis.shape[1]))
            columns.append(np.tile(width + np.arange(basis.shape[1]), 6))
            entries.append(basis.ravel())
            width += basis.shape[1]
        self.known = known
        self.lift = sparse.coo_matrix((np.concatenate(entries), (np.concatenate(rows), np.concatenate(columns))),
                                      shape=(len(known), width)).tocsr()
        self.lift.eliminate_zeros()
        self.transform = (self.tie @ self.lift).tocsr()

    def _places(self):
        """Where the independent unknowns stand, for the order of elimination: ``(nodes, unknowns)`` with the unknowns numbered three
        to a place. Those of a rigid link stand at its centroid, as two places more behind the mesh nodes."""
        nodes = np.vstack((self.mesh.nodes, *([point.centroid] * 2 for point in self.rigid)))
        columns = self.lift.tocsc()
        return nodes, columns.indices[columns.indptr[:-1]]         # the first component of each: its own, or one of its link's

    def motion(self, point):
        """Sparse (6, len(e)) map to the internal motion of a point."""
        if point.distributing:
            columns = (3 * point.nodes[:, None] + np.arange(3)).ravel()
            return sparse.csr_matrix((point.mean.ravel(), (np.repeat(np.arange(6), len(columns)),
                                                           np.tile(columns, 6))), shape=(6, self.size))
        return sparse.csr_matrix((np.ones(6), (np.arange(6), point.start + np.arange(6))), shape=(6, self.size))

    def _spring(self, name, spring):
        for end in (spring.first, spring.second):
            if end is not None and end not in self.index:
                raise ValueError(f"spring {name!r} names {end!r}, which is not a link")
        first = self.points[self.index[spring.first]]
        turn = sparse.csr_matrix(np.kron(np.eye(2), spring.axes))
        scale = lambda point: sparse.diags(np.repeat([1., 1 / point.size], 3))
        ends = [(first, 1.)] + ([] if spring.second is None else [(self.points[self.index[spring.second]], -1.)])
        position = self.spring_position(spring)
        relative = sum(sign * scale(p) @ sparse.csr_matrix(p.to_internal(position)) @ self.motion(p) for p, sign in ends)
        motion = (turn @ relative).tocsr()
        stiffness = np.concatenate((spring.translational_spring_stiffness, spring.rotational_spring_stiffness))
        return motion, stiffness, turn

    # -------------------------------------------------------------------------------------- free motions

    def _check_held(self):
        """Refuse a model in which something moves without strain or spring energy (counted from the geometry)."""
        mesh = self.mesh
        nodes = np.asarray(mesh.nodes)
        merged = self.groups if self.bonded else None
        count, part = _elasticity3d.rigid_parts(mesh, merged)
        tets = np.asarray(mesh.tets)
        pairs = np.unique(np.column_stack((tets.ravel(), np.repeat(part, tets.shape[1]))), axis=0)
        low, high = np.full((count, 3), np.inf), np.full((count, 3), -np.inf)
        np.minimum.at(low, pairs[:, 1], nodes[pairs[:, 0]])
        np.maximum.at(high, pairs[:, 1], nodes[pairs[:, 0]])
        centre, extent = low + (high - low) / 2, np.max(high - low, axis=1)
        used, first = np.unique(pairs[:, 0], return_index=True)
        if len(used) != mesh.num_nodes:
            raise ValueError("every mesh node must belong to a tetrahedron")
        of_node = pairs[first, 1]
        total = 6 * count + 6 * len(self.rigid) + len(self.sections)

        def at(node, which):
            """(3n, total) displacement of ``node`` moving with solid ``which``."""
            local = _rigid_rows((nodes[node] - centre[which]) / extent[which, None])
            rows = np.zeros((len(local), total))
            np.put_along_axis(rows, np.repeat(6 * which, 3)[:, None] + np.arange(6), local, axis=1)
            return rows

        def reduce(rows):
            """At most ``total`` rows with the same null space."""
            return np.linalg.qr(rows, mode="r") if len(rows) > total else rows

        blocks = []
        # solids that share a node, or nodes of one bond: equal displacement there
        identity = self.groups[pairs[:, 0]]
        order = np.argsort(identity, kind="stable")
        same = np.flatnonzero(identity[order][1:] == identity[order][:-1])
        one, two = pairs[order[same]], pairs[order[same + 1]]
        differ = one[:, 1] != two[:, 1]
        if np.any(differ):
            blocks.append(reduce(at(*one[differ].T) - at(*two[differ].T)))
        held = np.fromiter(self.supports.values(), dtype=int)
        if len(held):
            blocks.append(reduce(at(held // 3, of_node[held // 3])[3 * np.arange(len(held)) + held % 3]))
        points = 6 * count
        for i, point in enumerate(self.rigid):
            rows = at(point.nodes, of_node[point.nodes])
            rows[:, points + 6 * i:points + 6 * i + 6] -= _rigid_rows(point.offsets)
            blocks.append(reduce(rows))
            if point.name in self.held_points:
                rows = np.zeros((len(self.held_points[point.name]), total))
                rows[:, points + 6 * i:points + 6 * i + 6] = point.to_internal()[self.held_points[point.name]]
                blocks.append(rows / np.linalg.norm(rows, axis=1)[:, None])
        for i, section in enumerate(self.sections):
            rows = at(section.a, of_node[section.a]) - at(section.b, of_node[section.b])
            if self.adjustments[i] is None:
                rows[:, points + 6 * len(self.rigid) + i] = -np.tile(section.normal, len(section.a))
            blocks.append(reduce(rows))
            if self.adjustments[i] is not None:
                rows = np.zeros((1, total))
                rows[0, points + 6 * len(self.rigid) + i] = 1.
                blocks.append(rows)
        for motion, stiffness, _ in self.springs:
            columns = np.unique(motion.indices[motion.data != 0])
            nodal = np.unique(columns[columns < self.nodal] // 3)
            rows = np.zeros((6, total))
            rows[:, points:points + 6 * len(self.rigid)] = motion[:, self.nodal:].toarray()
            if len(nodal):
                dofs = (3 * nodal[:, None] + np.arange(3)).ravel()
                rows += motion[:, dofs].toarray() @ at(nodal, of_node[nodal])
            rows = rows[stiffness > 0]
            length = np.linalg.norm(rows, axis=1)
            blocks.append(rows[length > 0] / length[length > 0, None])
        rows = np.vstack(blocks) if blocks else np.zeros((1, total))
        singular = np.linalg.svd(reduce(rows), compute_uv=False)
        rank = int(np.count_nonzero(singular > _RANK_TOLERANCE * max(singular[0], np.finfo(float).tiny)))
        if rank < total:
            free = total - rank
            raise ValueError(f"the connected model has unconstrained rigid-body modes: {free} free "
                             f"motion{'' if free == 1 else 's'} of the solids, links and pretension sections; add "
                             "supports, springs or links")

    def ties(self, most=None, springs=None):
        """(n, 2) node pairs that join solids stiffly: bonds, pretension sections and the nodes of each rigid link that holds
        at most ``most`` solids (default: any number), those that bonds and sections join counting as one. With
        ``springs`` (a number), also the solids whose joint of springs has a ``spring_joints`` ratio of at least it.
        For the reading of ``slender_solids`` only: the solve does not use them."""
        pairs = [np.column_stack((a.ravel(), b.ravel())) for a, b in self.bonded]
        pairs += [np.column_stack((section.a, section.b)) for section in self.sections]
        if springs is not None:
            pairs += [np.array([[one, two]]) for one, two, ratio in self.spring_joints() if ratio >= springs]
        if most is None or (most > 0 and self.rigid):
            part = None if most is None else self._solids(np.concatenate(pairs) if pairs else None)
            pairs += [np.column_stack((np.full(len(point.nodes), point.nodes[0]), point.nodes)) for point in self.rigid
                      if part is None or len(np.unique(part[point.nodes])) <= most]
        return np.concatenate(pairs) if pairs else np.zeros((0, 2), dtype=int)

    def spring_joints(self):
        """``[(node, node, ratio)]``, one a pair of solids that springs between two links join (the solids of bonds and
        sections counting as one): a node of each, and how stiff the joint is against the more compliant of them in
        bending, for the reading of ``slender_solids``.

        The springs of the pair are summed into one 6 x 6 stiffness at the mean of their positions, each carried there
        rigidly (so that pinned springs apart resist rotation). The pair's axis is the global axis along which the centres of
        the two solids' boxes lie furthest apart. For each of the two other axes j, with m the third one: the stiffness
        along j over E A / t and the stiffness about m over E A t / 12: those of a piece of the solid one thickness long,
        where t and b are the solid's extents along j and m, A = b t and E the volume mean of its Young's modulus. Twist
        about the pair's axis and stiffness along it count only through their arms. The smaller of the two; the ratio is the
        largest over the two directions and the two solids, so the more compliant solid decides. Empty for a material given
        as a tensor."""
        if getattr(self, "_spring_joints", None) is not None:
            return self._spring_joints
        self._spring_joints, self._spring_ratio = [], {}
        found = self._spring_joints
        shear, lame = (self.shear, self.lame) if self.bulk is None else (self.bulk.shear, self.bulk.lame)
        two = [(name, spring, self.points[self.index[spring.first]], self.points[self.index[spring.second]])
               for name, spring in self.spring_records if spring.second is not None]
        if shear is None or not two:
            return found
        mesh = self.mesh
        geometry = mesh.linear_mesh if isinstance(mesh, QuadraticMesh3D) else mesh
        pairs = [np.column_stack((a.ravel(), b.ravel())) for a, b in self.bonded]
        pairs += [np.column_stack((section.a, section.b)) for section in self.sections]
        part = self._solids(np.concatenate(pairs) if pairs else None)
        tets, nodes = np.asarray(mesh.tets), np.asarray(mesh.nodes)
        shear, lame = np.broadcast_to(shear, len(tets)), np.broadcast_to(lame, len(tets))
        young = shear * (3 * lame + 2 * shear) / (lame + shear)
        volumes = np.asarray(geometry.volumes(), dtype=float)
        cell_part = part[tets[:, 0]]
        count = part.max() + 1
        modulus = np.bincount(cell_part, young * volumes, count) / np.maximum(np.bincount(cell_part, volumes, count), 1e-300)
        low, high = np.full((count, 3), np.inf), np.full((count, 3), -np.inf)
        np.minimum.at(low, part, nodes)
        np.maximum.at(high, part, nodes)
        joints = {}
        for name, spring, first, second in two:
            ends = (int(part[first.nodes[0]]), int(part[second.nodes[0]]))
            if ends[0] != ends[1]:
                joints.setdefault(tuple(sorted(ends)), []).append((name, first.nodes[0], second.nodes[0], spring))
        for (a, b), springs in joints.items():
            positions = np.array([self.spring_position(spring) for *_, spring in springs], dtype=float)
            centre = positions.mean(axis=0)
            total = np.zeros((6, 6))
            for (*_, spring), position in zip(springs, positions):
                axes = np.asarray(spring.axes, dtype=float)
                local = np.zeros((6, 6))
                local[:3, :3] = axes.T @ np.diag(spring.translational_spring_stiffness) @ axes
                local[3:, 3:] = axes.T @ np.diag(spring.rotational_spring_stiffness) @ axes
                arm = position - centre
                carry = np.eye(6)
                carry[:3, 3:] = -np.array([[0, -arm[2], arm[1]], [arm[2], 0, -arm[0]], [-arm[1], arm[0], 0]])
                total += carry.T @ local @ carry
            along = int(np.argmax(np.abs((low[b] + high[b]) - (low[a] + high[a]))))
            best = 0.
            for j in (k for k in range(3) if k != along):
                m = 3 - along - j
                for solid in (a, b):                              # the more compliant solid gives the larger ratio
                    t, width, e = high[solid, j] - low[solid, j], high[solid, m] - low[solid, m], modulus[solid]
                    best = max(best, min(total[j, j] / (e * width), total[3 + m, 3 + m] / (e * width * t ** 2 / 12)))
            found.append((int(springs[0][1]), int(springs[0][2]), float(best)))
            self._spring_ratio.update({name: float(best) for name, *_ in springs})
        return found

    def _spring_ratios(self):
        """The ``spring_joints`` ratio of each spring between two solids, by name."""
        self.spring_joints()
        return self._spring_ratio

    def _solids(self, ties=None):
        """The solid of each node: tetrahedra joined by shared nodes and by the node pairs ``ties``."""
        count, tets = self.mesh.num_nodes, np.asarray(self.mesh.tets)
        ends = np.column_stack((np.repeat(tets[:, 0], tets.shape[1] - 1), tets[:, 1:].ravel()))
        if ties is not None:
            ends = np.concatenate((ends, ties))
        return sparse.csgraph.connected_components(
            sparse.coo_matrix((np.ones(len(ends), dtype=bool), ends.T), shape=(count, count)), directed=False)[1]

    def holders(self, ties=None, springs=None):
        """``{(node, component): 0.}`` of the nodes that hold each solid, as supports for the rule of ``slender_solids``.

        Supports and held link points hold a solid; along an axis where none does, its springs to ground; where it has none
        either, what joins it to a solid that is held: a rigid link on both, a spring, a bond or a section. With ``ties``
        the solids those pairs join are one solid. With ``springs`` (a number), a spring between two solids holds only
        when their joint's ``spring_joints`` ratio is at least it: a solid that hangs on a softer one moves with it."""
        limit, ratio = springs, {} if springs is None else self._spring_ratios()
        count, part = self.mesh.num_nodes, self._solids(ties)
        held, springs = np.zeros((2, count, 3), dtype=bool)
        supports = np.fromiter(self.supports.values(), dtype=int)
        held[supports // 3, supports % 3] = True
        for name, chosen in self.held_points.items():
            for component in chosen:
                if component < 3:
                    held[self.points[self.index[name]].nodes, component] = True
        everywhere = np.ones(3, dtype=bool)
        joints = [(point.nodes, point.nodes, everywhere) for point in self.rigid]
        joints += [(np.unique(a), np.unique(b), everywhere) for a, b in self.bonded]
        joints += [(section.a, section.b, everywhere) for section in self.sections]
        for name, spring in self.spring_records:
            if limit is not None and spring.second is not None and ratio.get(name, np.inf) < limit:
                continue
            along = spring.translational_spring_stiffness @ spring.axes ** 2
            along = along > 1e-12 * np.max(along)
            first = self.points[self.index[spring.first]].nodes
            if spring.second is None:
                springs[first] |= along
            else:
                joints.append((first, self.points[self.index[spring.second]].nodes, along))
        for axis in range(3):
            solids = np.zeros(part.max() + 1, dtype=bool)
            solids[part[held[:, axis]]] = True
            grounded = np.flatnonzero(springs[:, axis] & ~solids[part])
            held[grounded, axis] = True
            solids[part[grounded]] = True
            while True:
                found = [nodes[~solids[part[nodes]]] for one, two, along in joints if along[axis]
                         for nodes, other in ((one, two), (two, one)) if np.any(solids[part[other]])]
                found = np.concatenate(found) if found else np.zeros(0, dtype=int)
                if not len(found):
                    break
                held[found, axis] = True
                solids[part[found]] = True
        return {(int(node), int(axis)): 0. for node, axis in np.argwhere(held)}

    # --------------------------------------------------------------------------------------------- solve

    def load(self, forces, moments):
        """The load on ``e`` (nodal loads, forces and moments on the points) and on ``raw``."""
        force = np.zeros(self.size)
        force[:self.nodal] = self.applied.ravel()
        self.point_load = {}
        for point in self.points:
            given = np.concatenate((forces.get(point.name, np.zeros(3)), moments.get(point.name, np.zeros(3))))
            self.point_load[point.name] = given
            if np.any(given):
                force += self.motion(point).T @ self.point_forces(point, given)
        return force

    @staticmethod
    def point_forces(point, given):
        """The forces conjugate to the internal motion of a force and moment on the caller's point."""
        return np.concatenate((given[:3], given[3:] / point.size + np.cross(point.arm, given[:3])))

    def solve(self, force):
        """``raw`` in equilibrium with ``force`` on ``e`` and the axial forces of the sections."""
        transform = self.transform
        if transform.shape[1] == 0:
            return self.known
        tension = np.array([0. if value is None else value for value in self.axial_forces])
        raw_force = np.concatenate((np.zeros(self.size), tension))
        start = self.tie @ self.known
        matrix = (transform.T @ self.operator @ transform).tocsr()
        diagonal = matrix.diagonal()
        if not np.all(np.isfinite(diagonal) & (diagonal > 0)):
            raise ValueError("the connected stiffness exceeds floating-point range")
        # powers of two: exact scaling
        scale = np.ldexp(1., -np.frexp(np.sqrt(diagonal))[1])
        matrix = (sparse.diags(scale) @ matrix @ sparse.diags(scale)).tocsr()

        loaded = np.any(force) or np.any(tension)
        stiffest = np.max(np.abs(self.stiffness.diagonal()))

        def right_side(e):
            stress, internal = self.elastic(e)[1:]
            # An unloaded rigid motion has no stress: what is left is the rounding of the displacements.
            if not loaded and np.max(np.abs(internal)) <= (1e3 * np.finfo(float).eps * stiffest
                                                           * np.max(np.abs(e[:self.nodal]))):
                stress = np.zeros_like(stress)
            balance = force - self.spring_forces(e)
            balance[:self.nodal] -= internal.ravel()
            return scale * (transform.T @ balance + self.lift.T @ raw_force), stress

        def factor():
            return _elasticity3d.factor_operator(matrix.tocsc())
        size = matrix.shape[0]
        if size > _spd_solve.ITERATIVE_ABOVE:
            self.solver = _spd_solve.RepeatedSolve(matrix, factor, correction_limit=_elasticity3d.CORRECTION_LIMIT,
                                                   stop_early=True)
        else:
            self.solver = factor()
        y = np.zeros(size)
        residual, stress = right_side(start)
        change = np.inf
        for _ in range(6):
            if not np.any(residual):
                change = 0.
                break
            step = self.solver.solve(residual)
            y = y + step
            before = stress
            residual, stress = right_side(start + transform @ (scale * y))
            tiny = np.finfo(float).tiny
            change = max(np.max(np.abs(step)) / max(np.max(np.abs(y)), tiny),
                         np.max(np.abs(stress - before)) / max(np.max(np.abs(stress)), tiny))
            if not np.isfinite(change) or change <= 1e-3 * _ANSWER_LIMIT:
                break
        if not change <= _ANSWER_LIMIT:
            hint = "stiffness ratios of springs and materials" if self.springs else "stiffness ratios of materials"
            raise ValueError("the connected system is too ill-conditioned: its solution still changes by "
                             f"{change:.1e} of itself on refinement; check for very long, thin solids (thousands of "
                             f"thicknesses) and extreme {hint}")
        return self.known + self.lift @ (scale * y)

    # --------------------------------------------------------------------------------------------- modes

    def modes(self, density, masses, count):
        """The lowest ``count`` (eigenvalue, nodal shape, residual, rounding estimate) of a supported model with zero supports.

        masses: (point name, mass, rotational inertia about the point) of the point masses."""
        if self.bulk is None:
            solid = _elasticity3d.mass_matrix(self.mesh, region_property(self.mesh, density, "mass_density", positive=True))
        else:
            solid = _pencil3d.vector_mass(_pencil3d.scalar_mass(self.mesh, density))
        inertia = sparse.block_diag((solid, sparse.csr_matrix((6 * len(self.rigid),) * 2)), format="csr")
        for name, mass, rotational in masses:
            point = self.points[self.index[name]]
            motion = sparse.csr_matrix(point.to_internal()) @ self.motion(point)
            block = np.zeros((6, 6))
            block[:3, :3] = mass * np.eye(3)
            block[3:, 3:] = rotational / point.size ** 2
            inertia = inertia + motion.T @ sparse.csr_matrix(block) @ motion
        transform = self.transform
        size = transform.shape[1]
        if count > size:
            raise ValueError(f"mode_count must not exceed the number of independent displacement components ({size})")
        stiffness = (transform.T @ self.operator @ transform).tocsr()
        mass = (transform.T @ inertia @ transform).tocsr()
        diagonal = stiffness.diagonal()
        if not np.all(np.isfinite(diagonal) & (diagonal > 0)) or not np.all(np.isfinite(mass.data)):
            raise ValueError("the connected stiffness or mass exceeds floating-point range")
        # Unit stiffness diagonal and unit mean mass: Lanczos stops on an absolute floor, which a part of a few
        # micrometres in SI units would otherwise fall below.
        scale = sparse.diags(np.ldexp(1., -np.frexp(np.sqrt(diagonal))[1]))
        stiffness = (scale @ stiffness @ scale).tocsc()
        mass = (scale @ mass @ scale).tocsc()
        unit = 1 / mass.diagonal().mean()
        mass = mass * unit
        # Linear tetrahedra keep SuperLU's own order, and their answers to the bit.
        nodes, free = (None, None) if self.bulk is None else self._places()
        values, vectors = _structural_eigen.lowest_modes(stiffness, mass, count, nodes=nodes, free=free)
        if not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError("expected finite positive eigenvalues for a supported model")
        elastic, inertial = stiffness @ vectors, (mass @ vectors) * values
        residual = np.linalg.norm(elastic - inertial, axis=0) / (
            np.linalg.norm(elastic, axis=0) + np.linalg.norm(inertial, axis=0))
        if not np.all(np.isfinite(residual) & (residual <= 1e-6)):
            raise ValueError("structural eigenpair residual exceeds 1e-6; check supports, springs and mesh conditioning")
        _, estimate = _structural_eigen.rounding((stiffness,), mass, values, vectors)
        if not np.all(estimate <= _structural_eigen.ROUNDING_LIMIT):
            raise ValueError(f"rounding could move a frequency by more than {100 * _structural_eigen.ROUNDING_LIMIT:g} %: "
                             f"{_structural_eigen.CAUSES}")
        shapes = (transform @ (scale @ (np.sqrt(unit) * vectors)))[:self.nodal]
        return values * unit, shapes.T.reshape(count, -1, 3), residual, estimate

    # ------------------------------------------------------------------------------------------ recovery

    def fields(self, raw, force):
        """Nodal and point quantities of a solution."""
        mesh = self.mesh
        e = self.tie @ raw
        displacement = e[:self.nodal].reshape(-1, 3)
        strain, stress, internal = self.elastic(e)
        residual = internal.ravel() - self.applied.ravel()
        tied = self.spring_forces(e) - force     # forces of supports, ties and rigid links on e
        tied[:self.nodal] += internal.ravel()
        held = self.tie.T @ tied
        reaction = np.zeros(self.nodal)
        for master, dof in self.supports.items():
            reaction[dof] = held[master]
        section_field = SectionField(self.space, displacement.copy(), None, None)
        section_field.displacement.flags.writeable = False
        out = {"displacement": displacement, "strain": strain, "stress": stress, "applied_force": self.applied.copy(),
               "reaction_force": reaction.reshape(-1, 3), "residual_force": residual.reshape(-1, 3),
               "bond_force": (residual - reaction).reshape(-1, 3), "_section_field": section_field,
               "_perfect_bond_force": np.where(self.bonded_nodes[:, None],
                                               (tied[:self.nodal] - reaction).reshape(-1, 3), 0.),
               "_bond_sides": bond_sides(mesh, self.bond_pairs, self._bond_labels()) if self.bonded else None}
        points, springs = {}, {}
        spring_load = {point.name: np.zeros(6) for point in self.points}
        for (name, spring), (motion, stiffness, turn) in zip(self.spring_records, self.springs):
            given = -(turn.T @ (stiffness * (motion @ e)))
            springs[name] = {"force": given[:3], "moment": given[3:]}
            position = self.spring_position(spring)
            for end, sign in ((spring.first, 1.), (spring.second, -1.)):
                if end is not None:
                    point = self.points[self.index[end]]
                    spring_load[end] += sign * np.concatenate(
                        (given[:3], given[3:] + np.cross(position - point.position, given[:3])))
        for point in self.points:
            motion = point.to_internal() @ (self.motion(point) @ e)
            applied = self.point_load[point.name]
            support = np.zeros(6)
            if point.distributing:
                carried = applied + spring_load[point.name]
            else:
                nodal = tied[:self.nodal].reshape(-1, 3)[point.nodes]
                arms = (point.offsets - point.arm) * point.size
                carried = np.concatenate((nodal.sum(axis=0), np.cross(arms, nodal).sum(axis=0)))
                if point.name in self.held_points:
                    chosen = self.held_points[point.name]
                    dual_force = held[point.start:point.start + 6]
                    total = np.concatenate((dual_force[:3], point.size * (dual_force[3:]
                                                                           - np.cross(point.arm, dual_force[:3]))))
                    support[chosen] = total[chosen]
            points[point.name] = {
                "displacement": motion[:3], "rotation": motion[3:] / point.size,
                "applied_force": applied[:3].copy(), "applied_moment": applied[3:].copy(),
                "reaction_force": support[:3], "reaction_moment": support[3:],
                "force": carried[:3], "moment": carried[3:]}
        sections = {section.name: {"adjustment": float(raw[self.size + i]), "axial_force": float(held[self.size + i])}
                    for i, section in enumerate(self.sections)}
        for values in (out["displacement"], out["stress"], out["residual_force"]):
            if not np.all(np.isfinite(values)):
                raise ValueError("connected elasticity solve produced nonfinite results")
        return out, points, springs, sections

    def _bond_labels(self):
        return np.unique(self.groups, return_inverse=True)[1].ravel()

    def spring_position(self, spring):
        if spring.position is not None:
            return spring.position
        first = self.points[self.index[spring.first]].position
        return first if spring.second is None else (first + self.points[self.index[spring.second]].position) / 2
