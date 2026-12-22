# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Compare reduced parts and assembled modes with scikit-fem matrices and a separate reduction."""
import functools

import numpy as np
import pytest
from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh, spsolve

from crosscheck import require_tool
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.substructuring3d import reduce_substructure_3d, solve_assembled_modes_3d

ALUMINIUM = dict(youngs_modulus=70e9, poisson_ratio=.33, mass_density=2700.)
STEEL = dict(youngs_modulus=200e9, poisson_ratio=.29, mass_density=7850.)
QUARTER = np.array([[0., -1, 0], [1, 0, 0], [0, 0, 1]])
JOINT = [((0, "joint"), (1, "joint"))]


def clamp(nodes):
    return {(int(node), axis): 0. for node in nodes for axis in range(3)}


def dofs(nodes):
    return (3*np.asarray(nodes)[:, None] + np.arange(3)).ravel()


def matrices(mesh, *, youngs_modulus, poisson_ratio, mass_density):
    """scikit-fem stiffness and consistent mass in node-major xyz order."""
    sk = require_tool("scikit-fem")
    from skfem.helpers import dot
    from skfem.models.elasticity import linear_elasticity
    basis = sk.Basis(sk.MeshTet(mesh.nodes.T.copy(), mesh.tets.T.copy(), sort_t=False),
                     sk.ElementVector(sk.ElementTetP1()))
    lam = youngs_modulus*poisson_ratio/((1 + poisson_ratio)*(1 - 2*poisson_ratio))
    order = basis.nodal_dofs.T.ravel()
    k = linear_elasticity(lam, youngs_modulus/(2*(1 + poisson_ratio))).assemble(basis).tocsr()
    m = (mass_density*sk.BilinearForm(lambda u, v, w: dot(u, v)).assemble(basis)).tocsr()
    return k[order][:, order], m[order][:, order]


def identified(points):
    """Merged node numbers of several parts, by coordinates."""
    everything = np.vstack(points)
    _, index = np.unique(np.round(everything*1e7).astype(int), axis=0, return_inverse=True)
    return np.split(index.ravel(), np.cumsum([len(p) for p in points])[:-1]), index.max() + 1


def full_model(meshes, mats, clamped, count=None):
    """Lowest frequencies and modes of the parts joined by identifying nodes; every one without ``count``."""
    maps, n = identified([mesh.nodes for mesh in meshes])
    k = m = sparse.csr_matrix((3*n, 3*n))
    for nodes, (ke, me) in zip(maps, mats):
        put = sparse.csr_matrix((np.ones(3*len(nodes)), (np.arange(3*len(nodes)), dofs(nodes))), (3*len(nodes), 3*n))
        k, m = k + put.T @ ke @ put, m + put.T @ me @ put
    held = dofs(maps[0][meshes[0].boundary["x0"]]) if clamped else []
    free = np.setdiff1d(np.arange(3*n), held)
    kf, mf = k[free][:, free].tocsc(), m[free][:, free].tocsc()
    if count is None:
        w, v = eigh(kf.toarray(), mf.toarray())
    else:
        shift = 0. if clamped else -1e-6*kf.diagonal().max()/mf.diagonal().max()
        w, v = eigsh(kf, k=count, M=mf, sigma=shift, v0=np.random.default_rng(1).standard_normal(free.size))
        w, v = np.sort(w), v[:, np.argsort(w)]
    shapes = np.zeros((3*n, v.shape[1]))
    shapes[free] = v
    return np.sqrt(np.abs(w))/(2*np.pi), shapes, maps


def textbook(k, m, interface, held, count):
    """Dense Craig-Bampton: interface dofs, then ``count`` modes."""
    k, m = k.toarray(), m.toarray()
    inner = np.setdiff1d(np.arange(len(k)), np.r_[interface, held].astype(int))
    w, phi = eigh(k[np.ix_(inner, inner)], m[np.ix_(inner, inner)])
    t = np.zeros((len(k), interface.size + count))
    t[interface, np.arange(interface.size)] = 1
    t[inner, :interface.size] = -np.linalg.solve(k[np.ix_(inner, inner)], k[np.ix_(inner, interface)])
    t[inner, interface.size:] = phi[:, :count]
    return t.T @ k @ t, t.T @ m @ t, np.sqrt(w[:count])/(2*np.pi), t


@functools.cache
def two_blocks(n):
    a, b = box_mesh(.10, .04, .02, 5*n, 2*n, n), box_mesh(.06, .04, .02, 3*n, 2*n, n)
    b = Mesh3D(b.nodes + [.10, 0, 0], b.tets, tagged_faces=b.tagged_faces)
    return (a, b), (matrices(a, **ALUMINIUM), matrices(b, **STEEL))


def reduced_pair(n, count, clamped):
    (a, b), _ = two_blocks(n)
    return (reduce_substructure_3d(a, **ALUMINIUM, interface_nodes={"joint": a.boundary["x1"]}, mode_count=count,
                                   prescribed_displacement=clamp(a.boundary["x0"]) if clamped else None),
            reduce_substructure_3d(b, **STEEL, interface_nodes={"joint": b.boundary["x0"]}, mode_count=count))


def test_reduced_blocks_against_a_separate_reduction():
    (a, b), mats = two_blocks(2)
    for part, mesh, face, (k, m) in zip(reduced_pair(2, 10, False), (a, b), ("x1", "x0"), mats):
        interface = dofs(mesh.boundary[face])
        assert np.array_equal(3*part.interface_component[:, 0] + part.interface_component[:, 1], interface)
        kr, mr, f, t = textbook(k, m, interface, [], 10)
        nb = interface.size
        sign = np.sign(np.sum(t[:, nb:]*part.fixed_interface_modes.reshape(-1, 10), axis=0))
        for ours, reference in ((part.interface_stiffness, kr[:nb, :nb]), (part.interface_mass, mr[:nb, :nb]),
                                (part.modal_coupling*sign, mr[:nb, nb:])):
            assert np.max(np.abs(ours - reference)) <= 1e-9*np.max(np.abs(reference))
        np.testing.assert_allclose(part.fixed_interface_frequency, f, rtol=1e-9)


@pytest.mark.parametrize("clamped", [False, True])
@pytest.mark.parametrize("count", [0, 5, 10, 20])
def test_assembled_frequencies_against_a_separate_reduction(clamped, count):
    (a, b), mats = two_blocks(2)
    interfaces = dofs(a.boundary["x1"]), dofs(b.boundary["x0"])
    held = dofs(a.boundary["x0"]) if clamped else []
    ka, ma, *_ = textbook(*mats[0], interfaces[0], held, count)
    kb, mb, *_ = textbook(*mats[1], interfaces[1], [], count)
    nb = interfaces[0].size
    k, m = np.zeros((nb + 2*count,)*2), np.zeros((nb + 2*count,)*2)
    # Both faces list their nodes in the same grid order.
    np.testing.assert_allclose(a.nodes[a.boundary["x1"]], b.nodes[b.boundary["x0"]], atol=1e-12)
    for own, kr, mr in ((np.r_[:nb, nb:nb + count], ka, ma), (np.r_[:nb, nb + count:nb + 2*count], kb, mb)):
        k[np.ix_(own, own)] += kr
        m[np.ix_(own, own)] += mr
    rigid = 0 if clamped else 6
    reference = np.sqrt(np.abs(eigh(k, m, eigvals_only=True)))[rigid:rigid + 12]/(2*np.pi)
    ours = solve_assembled_modes_3d(reduced_pair(2, count, clamped), connections=JOINT, mode_count=12)
    assert ours.rigid_mode_count == rigid
    np.testing.assert_allclose(ours.frequency[rigid:], reference, rtol=1e-9)


def test_complete_basis_equals_the_full_model():
    (a, b), mats = two_blocks(1)
    parts = [reduce_substructure_3d(mesh, **material, interface_nodes={"joint": mesh.boundary[face]},
                                    mode_count=3*(mesh.num_nodes - 6))
             for mesh, material, face in ((a, ALUMINIUM, "x1"), (b, STEEL, "x0"))]
    reference, _, _ = full_model((a, b), mats, False)
    ours = solve_assembled_modes_3d(parts, connections=JOINT, mode_count=reference.size - 6)
    np.testing.assert_allclose(ours.frequency[6:], reference[6:], rtol=1e-9)


@pytest.mark.parametrize("clamped", [False, True])
def test_kept_modes_converge_to_the_full_model_from_above(clamped):
    meshes, mats = two_blocks(4)
    rigid = 0 if clamped else 6
    reference = full_model(meshes, mats, clamped, rigid + 12)[0][rigid:]
    errors = {}
    for count in (5, 10, 20, 40, 80):
        modes = solve_assembled_modes_3d(reduced_pair(4, count, clamped), connections=JOINT, mode_count=12)
        errors[count] = modes.frequency[rigid:]/reference - 1
        assert np.all(errors[count] >= -1e-9)
        assert np.all(errors[count][reference <= modes.retained_frequency_limit/3] <= 1e-2)
    assert np.all(np.diff(list(errors.values()), axis=0) < 0), errors
    assert np.max(errors[20][:6]) <= 1e-3 and np.max(errors[80][:6]) <= 1e-4, errors


def test_frame_below_a_third_of_the_retained_limit():
    base, arm = box_mesh(.06, .06, .02, 6, 6, 2), box_mesh(.09, .02, .02, 9, 2, 2)
    places = [(np.eye(3), np.array([.06, .02, 0])), (QUARTER, np.array([.04, .06, 0]))]
    arms = [Mesh3D(arm.nodes @ r.T + t, arm.tets) for r, t in places]
    reference = full_model((base, *arms), [matrices(base, **STEEL)] + [matrices(x, **ALUMINIUM) for x in arms],
                           False, 18)[0][6:]
    root = arm.boundary["x0"]
    sides = {name: np.array([np.argmin(np.linalg.norm(base.nodes - p, axis=1)) for p in x.nodes[root]])
             for name, x in zip(("east", "north"), arms)}
    for count in (5, 10, 20, 40, 80):
        parts = [reduce_substructure_3d(base, **STEEL, interface_nodes=sides, mode_count=count)]
        parts += 2*[reduce_substructure_3d(arm, **ALUMINIUM, interface_nodes={"root": root}, mode_count=count)]
        modes = solve_assembled_modes_3d(parts, placements=[None, *places], mode_count=12,
                                         connections=[((0, "east"), (1, "root")), ((0, "north"), (2, "root"))])
        below = reference <= modes.retained_frequency_limit/3
        assert np.any(below)
        assert np.all(np.abs(modes.frequency[6:]/reference - 1)[below] <= 1e-2)


def test_static_condensation_is_exact_for_interface_loads():
    (a, _), (mats, _) = two_blocks(2)
    part = reduced_pair(2, 0, True)[0]
    rng = np.random.default_rng(3)
    load = rng.standard_normal(3*a.boundary["x1"].size)
    force = np.zeros(3*a.num_nodes)
    force[dofs(a.boundary["x1"])] = load
    free = np.setdiff1d(np.arange(force.size), dofs(a.boundary["x0"]))
    reference = np.zeros_like(force)
    reference[free] = spsolve(mats[0][free][:, free].tocsc(), force[free])
    interface = np.linalg.solve(part.interface_stiffness, load)
    top = np.max(np.abs(reference))
    assert np.max(np.abs(interface - reference[dofs(a.boundary["x1"])])) <= 1e-9*top
    assert np.max(np.abs((part.constraint_modes @ interface).ravel() - reference)) <= 1e-9*top


def test_rigid_motions_carry_no_force_and_the_whole_inertia():
    (_, b), (_, (_, m)) = two_blocks(2)
    part = reduced_pair(2, 4, False)[1]
    motion = np.concatenate([np.tile(np.eye(3), (b.num_nodes, 1)),
                             np.cross(np.eye(3)[None], b.nodes[:, None]).transpose(0, 2, 1).reshape(-1, 3)], axis=1)
    at = motion[dofs(b.boundary["x0"])]
    force = np.abs(part.interface_stiffness @ at)
    assert np.all(force <= 1e-9*np.max(np.abs(part.interface_stiffness))*np.max(np.abs(at), axis=0))
    inertia = motion.T @ (m @ motion)
    assert np.max(np.abs(at.T @ part.interface_mass @ at - inertia)) <= 1e-9*np.max(np.abs(inertia))
    np.testing.assert_allclose((part.constraint_modes @ at).reshape(-1, 6), motion, atol=1e-10)


def test_mode_shapes_and_orthonormality():
    meshes, mats = two_blocks(4)
    reference_hz, reference, maps = full_model(meshes, mats, True, 6)
    modes = solve_assembled_modes_3d(reduced_pair(4, 40, True), connections=JOINT, mode_count=6)
    fields = [field.reshape(6, -1).T for field in modes.mass_normalized_displacement]
    np.testing.assert_allclose(sum(u.T @ (m @ u) for u, (_, m) in zip(fields, mats)), np.eye(6), atol=1e-9)
    assert np.min(np.diff(reference_hz)/reference_hz[1:]) > .01
    pieces = [reference[dofs(nodes)] for nodes in maps]
    overlap = sum(r.T @ (m @ u) for r, u, (_, m) in zip(pieces, fields, mats))
    assert np.all(np.diag(overlap)**2 >= 1 - 1e-5), 1 - np.diag(overlap)**2
    left, right = (field[:, mesh.boundary[face]] for field, mesh, face in
                   zip(modes.mass_normalized_displacement, meshes, ("x1", "x0")))
    assert np.max(np.abs(left - right)) <= 1e-12*np.max(np.abs(left))
    # The zero-energy modes of the free assembly are orthonormal to the elastic ones as well.
    free = solve_assembled_modes_3d(reduced_pair(4, 5, False), connections=JOINT, mode_count=6)
    fields = [field.reshape(12, -1).T for field in free.mass_normalized_displacement]
    np.testing.assert_allclose(sum(u.T @ (m @ u) for u, (_, m) in zip(fields, mats)), np.eye(12), atol=1e-9)


def test_a_part_with_a_hinge_inside_equals_the_full_model():
    """Two solids of one mesh that share an edge, held as interfaces at both ends, every mode kept."""
    one = box_mesh(.04, .02, .02, 2, 1, 1)
    points = np.vstack([one.nodes, one.nodes + [.04, 0, .02]])
    _, first, index = np.unique(np.round(points*1e9).astype(int), axis=0, return_index=True, return_inverse=True)
    mesh = Mesh3D(points[first], index.ravel()[np.vstack([one.tets, one.tets + one.num_nodes])])
    ends = {name: np.flatnonzero(np.abs(mesh.nodes[:, 0] - x) < 1e-9) for name, x in (("left", 0.), ("right", .08))}
    interior = 3*(mesh.num_nodes - sum(map(len, ends.values())))
    part = reduce_substructure_3d(mesh, **ALUMINIUM, interface_nodes=ends, mode_count=interior)
    reference = full_model([mesh], [matrices(mesh, **ALUMINIUM)], False)[0]
    ours = solve_assembled_modes_3d([part], connections=[], mode_count=reference.size - 7)
    assert ours.rigid_mode_count == 7 and reference[6] < 1. < 100. < reference[7]
    np.testing.assert_allclose(ours.frequency[7:], reference[7:], rtol=1e-9)
