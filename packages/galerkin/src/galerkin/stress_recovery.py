# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How much too stiff a solution on linear triangles or tetrahedra is, from its own stress.

The stress of a linear cell is constant. ``linear_cell_stiffness`` averages it to the nodes, within each material, and
compares the linear field between them with the constant one (Zienkiewicz and Zhu, 1987). Under given loads the energy of
a solution falls short of the true one by the energy of its error, so the difference tells how much too small the
deflections are, in bending on few cells as in a nearly incompressible material. See docs/packages/galerkin/stress_recovery.md.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_array, csr_array
from scipy.sparse.csgraph import connected_components

from ._mechanics_kernels import PLANES
from ._public import refuse_text
from .core.checks import one_of

__all__ = ["LinearCellStiffness", "design_stiffness", "linear_cell_stiffness", "recovered_cell_expansion", "recovered_cell_tensor"]

#: a stress below this part of the largest one, or of E times displacement/size, is rounding
ROUNDING = 1e-9
#: cells taken at once: arrays of every cell's components would be the largest of a big solve
BLOCK = 65536


@dataclass(frozen=True)
class LinearCellStiffness:
    """One connected body. ``deflection_ratio`` estimates the computed over the true deflection under given loads, 1 for a stress
    that linear cells hold; ``cells`` are its cell indices; ``stress`` is the root mean square of its stress (Pa);
    ``largest_poisson_ratio`` that of its materials, NaN with an ``elasticity_tensor``. ``held_share`` is the part of its elastic
    energy in cells with every node in ``held_nodes``, 1 when all its cells are: the ratio leaves them out and says nothing of
    them. ``uneven_ratio`` is the ratio of the body with the energy of each region's mean stress left out: it falls far below
    ``deflection_ratio`` where most of the energy strains one layer evenly and hides the error of the rest."""

    deflection_ratio: float
    cells: np.ndarray
    stress: float
    largest_poisson_ratio: float
    held_share: float = 0.0
    uneven_ratio: float = 1.0


def _per_cell(mesh, value, name, count):
    if not isinstance(value, dict):
        return np.full(count, float(value))
    regions, names = np.asarray(mesh.regions), list(mesh.region_names)
    missing = sorted(set(np.unique(regions)) - {k for k, region in enumerate(names) if region in value})
    if missing:
        raise ValueError(f"{name}: no value for the region {names[missing[0]]!r}")
    return np.array([float(value.get(region, np.nan)) for region in names])[regions]


def _per_cell_tensor(mesh, value, count):
    """``(largest diagonal entry, material number, tensor number)`` per cell of a (6, 6) stiffness or {region name: stiffness}, and
    the compliance of each tensor."""
    if isinstance(value, dict):
        numbers = _per_cell(mesh, {name: k for k, name in enumerate(value)}, "elasticity_tensor", count).astype(np.int64)
        tensors = np.array([np.asarray(v, dtype=float) for v in value.values()])
    else:
        numbers, tensors = np.zeros(count, dtype=np.int64), np.asarray(value, dtype=float)[None]
    if tensors.shape[1:] != (6, 6) or not np.isfinite(tensors).all():
        raise ValueError("elasticity_tensor must be a finite (6, 6) matrix or {region name: matrix}")
    if np.abs(tensors - np.swapaxes(tensors, 1, 2)).max() > 1e-9*np.abs(tensors).max() or not (np.linalg.eigvalsh(tensors) > 0).all():
        raise ValueError("elasticity_tensor must be symmetric and positive definite")
    _, same = np.unique(tensors.reshape(len(tensors), 36), axis=0, return_inverse=True)
    largest = np.array([np.diag(t).max() for t in tensors])
    return largest[numbers], same.reshape(-1)[numbers], numbers, np.linalg.inv(tensors)


def _sums(at, values, count):
    """The sum of the ``values`` at each of ``count`` places, added as SciPy sums the rows of a sparse matrix (``np.add.reduceat``):
    another order moves the last bit."""
    order = np.argsort(at, kind="stable")
    at = at[order]
    first = np.flatnonzero(np.diff(at, prepend=-1))
    out = np.zeros(count)
    out[at[first]] = np.add.reduceat(values[order], first)
    return out


def linear_cell_stiffness(mesh, *, stress, youngs_modulus=None, poisson_ratio=None, elasticity_tensor=None, plane=None, displacement=None,
                          held_nodes=None):
    """The ``LinearCellStiffness`` of every connected body of a linear mesh, the stiffest first.

    mesh: a ``Mesh`` (triangles; plane 'stress' or 'strain') or a ``Mesh3D`` (plane None). stress: the solver's, one per cell:
    (T, 3) Pa in the order xx, yy, xy (further columns are ignored), or (T, 3, 3). youngs_modulus (Pa) and poisson_ratio:
    scalars or {region name: value}, isotropic. elasticity_tensor (Pa), in their place on a Mesh3D: a symmetric positive definite
    (6, 6) matrix on the strains xx, yy, zz, yz, xz, xy with engineering shear, or {region name: matrix}. displacement (m, a row per node; further rows are ignored): with it a body that
    moves without strain gets ratio 1 instead of one from the rounding of its stress. A body whose stress is below 1e-9 of the
    largest body's gets 1 as well. held_nodes: a boolean per node, True where every displacement component is prescribed. The strain
    of a cell with only such nodes is given and not solved for, and its stress can be uniform however wrong it is, so those cells
    are left out of the ratio; ``held_share`` says how much of the body they are. Without held_nodes every cell counts.

    The ratio is 1 - e/U, not below 0, with U the elastic energy of the stress and e that of its difference from the averaged
    one. It has no fitted constant. Under prescribed displacements the reactions are 1/ratio times too large,
    and in a thermal stress problem the elastic energy of the stress is. It is right to
    about 0.03 above 0.8 and to 0.2 below, but far too mild when a nearly incompressible body bends.
    """
    for name, value in (("stress", stress), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("elasticity_tensor", elasticity_tensor), ("displacement", displacement), ("held_nodes", held_nodes)):
        refuse_text(name, value)
    solid = hasattr(mesh, "tets")
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=np.int64)
    if solid and plane is not None:
        raise ValueError("plane is for triangles; a Mesh3D takes none")
    if not solid:
        one_of(plane, PLANES, "plane")
    if elasticity_tensor is None:
        if youngs_modulus is None or poisson_ratio is None:
            raise ValueError("give youngs_modulus and poisson_ratio, or an elasticity_tensor")
    elif youngs_modulus is not None or poisson_ratio is not None:
        raise ValueError("elasticity_tensor takes the place of youngs_modulus and poisson_ratio")
    elif not solid:
        raise ValueError("elasticity_tensor is for tetrahedra")
    x, stress = np.asarray(mesh.nodes, dtype=float), np.asarray(stress, dtype=float)
    if solid and stress.shape != (len(cells), 3, 3) or not solid and (stress.ndim != 2 or stress.shape[0] != len(cells)
                                                                      or stress.shape[1] < 3):
        raise ValueError("stress must hold one value per cell of the mesh: (T, 3, 3) on tetrahedra, (T, 3) on triangles")
    if held_nodes is not None:
        held_nodes = np.asarray(held_nodes)
        if held_nodes.dtype != bool or held_nodes.shape != (len(x),):
            raise ValueError("held_nodes must be one boolean per node of the mesh")
    if elasticity_tensor is None:
        young = _per_cell(mesh, youngs_modulus, "youngs_modulus", len(cells))
        poisson = _per_cell(mesh, poisson_ratio, "poisson_ratio", len(cells))
    else:
        young, material, tensor, compliance = _per_cell_tensor(mesh, elasticity_tensor, len(cells))
        poisson = np.full(len(cells), np.nan)
    normal, corners = (3, 4) if solid else (2, 3)
    stiff, ratio = (young/(1 - poisson**2), poisson/(1 - poisson)) if plane == "strain" else (young, poisson)
    if elasticity_tensor is None:
        kind = young + 1j*poisson
        _, material = np.unique(kind, return_inverse=True) if np.any(kind != kind[:1]) else (None, np.zeros(len(cells), dtype=np.int64))
        del kind
    rows = (int(material.max(initial=0)) + 1)*len(x)                                      # averages stay within a material
    blocks = [slice(start, start + BLOCK) for start in range(0, len(cells), BLOCK)]

    def components(block):
        return stress[block][:, (0, 1, 2, 1, 0, 0), (0, 1, 2, 2, 2, 1)] if solid else stress[block, :3]

    size, averaged = np.empty(len(cells)), np.zeros((rows, 6 if solid else 3))
    for block in blocks:
        here = cells[block]
        side = [x[here[:, k]] - x[here[:, 0]] for k in range(1, corners)]
        size[block] = np.abs(np.einsum("ti,ti->t", np.cross(side[0], side[1]), side[2]) if solid     # to a common factor
                             else side[0][:, 0]*side[1][:, 1] - side[0][:, 1]*side[1][:, 0])
        node, share = (here + material[block, None]*len(x)).ravel(), np.repeat(size[block], corners)
        for k, one in enumerate(components(block).T):
            np.add.at(averaged[:, k], node, share*np.repeat(one, corners))
    weight = _sums((cells + material[:, None]*len(x)).ravel(), np.repeat(size, corners), rows)
    averaged /= np.maximum(weight, np.finfo(float).tiny)[:, None]

    def energy(s, block):
        """Twice the energy density times ``stiff`` of the (T, components) of a block's cells."""
        if elasticity_tensor is not None:
            return stiff[block]*np.einsum("ti,tij,tj->t", s, compliance[tensor[block]], s, optimize=True)
        trace = s[:, :normal].sum(axis=1)
        return (1 + ratio[block])*(np.einsum("ti,ti->t", s, s) + np.einsum("ti,ti->t", s[:, normal:], s[:, normal:])) - ratio[block]*trace**2

    # int phi_i phi_j = volume (1 + delta_ij)/((d + 1)(d + 2))
    size = size/size.max()
    error, held, square = (np.empty(len(cells)) for _ in range(3))
    for block in blocks:
        s, node = components(block), cells[block] + material[block, None]*len(x)
        jumps, total = 0.0, 0.0
        for k in range(corners):
            jump = averaged[node[:, k]] - s
            jumps = jumps + energy(jump, block)
            total = total + jump
        error[block] = size[block]/stiff[block]*(jumps + energy(total, block))/(corners*(corners + 1))
        held[block] = size[block]/stiff[block]*energy(s, block)
        square[block] = np.sum(s[:, :normal]**2, axis=1) + 2*np.sum(s[:, normal:]**2, axis=1)

    def uneven(mine, whole):
        """``uneven_ratio`` of a body's cells. By region and not by material: two layers of one stiffness poled against each other are strained
        evenly, each its own way."""
        rest = whole
        for number in np.unique(layer[mine]):
            here = mine[layer[mine] == number]
            share = size[here]
            total = sum(share[k:k + BLOCK] @ components(here[k:k + BLOCK]) for k in range(0, len(here), BLOCK))
            rest -= float(energy(total[None]/share.sum(), here[:1])[0])*share.sum()/stiff[here[0]]
        return float(max(0.0, 1 - error[mine].sum()/rest)) if rest > ROUNDING*whole else 1.0

    regions = getattr(mesh, "regions", None)
    layer = material if regions is None else np.asarray(regions)
    links = coo_array((np.ones(cells[:, 1:].size, dtype=np.int8), (np.repeat(cells[:, 0], corners - 1), cells[:, 1:].ravel())),
                      shape=(len(x),)*2)
    body = connected_components(links, directed=False)[1][cells[:, 0]]
    parts = [np.flatnonzero(body == number) for number in np.unique(body)]
    level = [float(np.sqrt(np.average(square[mine], weights=size[mine]))) for mine in parts]
    found = []
    for mine, rms in zip(parts, level):
        whole, least = held[mine].sum(), max(level)
        solved, share = mine, 0.0                                                          # the cells whose strain was solved for
        if held_nodes is not None and (given := held_nodes[cells[mine]].all(axis=1)).any():
            solved = mine[~given]
            share = 1.0 if given.all() else float(held[mine[given]].sum()/whole) if whole > 0 else 0.0
            whole = held[solved].sum()
        if displacement is not None:
            nodes = np.unique(cells[mine])
            least = max(least, young[mine].max()*np.linalg.norm(np.asarray(displacement, dtype=float)[nodes], axis=1).max()
                        / np.linalg.norm(np.ptp(x[nodes], axis=0)))
        judged = whole > 0 and rms > ROUNDING*least
        deflection = float(max(0.0, 1 - error[solved].sum()/whole)) if judged else 1.0
        found.append(LinearCellStiffness(deflection, mine, rms, float(poisson[mine].max()), share, uneven(solved, whole) if judged else 1.0))
    return sorted(found, key=lambda one: one.deflection_ratio)


def design_stiffness(mesh, *, displacement, youngs_modulus, poisson_ratio, plane=None):
    """The computed over the true compliance, estimated, of a design of varying stiffness on linear cells; 1 without an error.

    mesh: a ``Mesh`` (triangles; plane 'stress' or 'strain') or a ``Mesh3D`` (plane None). displacement (N, d) m: the solver's under
    given loads. youngs_modulus (T,) Pa: that of every cell, for a density r, the penalization p and the solid's E
    E (minimum + r**p (1 - minimum)); a common factor does not matter. poisson_ratio: that of the solid.

    It is 1 - e/U, not below 0, with U the elastic energy and e that of the difference of the strains from their averages at the nodes,
    which are weighted with the stiffness. (The stress jumps with the density, the strain hardly.) No constant is fitted; the
    true error is up to about twice as large.
    """
    for name, value in (("displacement", displacement), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio)):
        refuse_text(name, value)
    solid = hasattr(mesh, "tets")
    if solid and plane is not None:
        raise ValueError("plane is for triangles; a Mesh3D takes none")
    if not solid:
        one_of(plane, PLANES, "plane")
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=np.int64)
    x, u, scale = (np.asarray(value, dtype=float) for value in (mesh.nodes, displacement, youngs_modulus))
    dim = x.shape[1]
    if u.shape != x.shape or scale.shape != (len(cells),):
        raise ValueError("displacement must hold a row per node and youngs_modulus a value per cell")
    edges = x[cells[:, 1:]] - x[cells[:, :1]]
    slope = np.linalg.solve(edges, u[cells[:, 1:]] - u[cells[:, :1]])
    strain = (slope + slope.swapaxes(1, 2))/2
    weight = np.abs(np.linalg.det(edges))*scale
    nu = float(poisson_ratio)
    lame = 2*nu/(1 - nu) if plane == "stress" else 2*nu/(1 - 2*nu)                    # over the shear modulus

    def energy(e):
        return 2*np.einsum("tij,tij->t", e, e) + lame*np.trace(e, axis1=1, axis2=2)**2

    gather = csr_array((np.repeat(weight, dim + 1), (cells.ravel(), np.repeat(np.arange(len(cells)), dim + 1))), shape=(len(x), len(cells)))
    averaged = gather @ strain.reshape(len(cells), -1)/np.maximum(gather.sum(axis=1), np.finfo(float).tiny)[:, None]
    jumps = averaged[cells].reshape(len(cells), dim + 1, dim, dim) - strain[:, None]
    error = sum(energy(jumps[:, k]) for k in range(dim + 1)) + energy(jumps.sum(axis=1))
    whole = weight @ energy(strain)
    return float(max(0.0, 1 - weight @ error/((dim + 1)*(dim + 2))/whole)) if whole > 0 else 1.0


def recovered_cell_tensor(mesh, result, *, thermal_conductivity=None, youngs_modulus=None, poisson_ratio=None):
    """The effective tensor of a periodic cell with the estimated error of its linear cells taken off; same shape and unit.

    mesh, result: the cell and what ``homogenize_conductivity`` or ``homogenize_elasticity`` gave for it. The material values are those
    of that call, scalars or {region name: value}: thermal_conductivity, or youngs_modulus and poisson_ratio.

    Linear cells make every diagonal entry of the tensor, and of the inverse of its inverse, too large, most where they are few across a
    gap or a wall. The error is the energy of the jumps of the heat flux or stress between neighbouring cells of one material, taken
    for every pair of unit loads as in ``linear_cell_stiffness``, across the sides of the cell too. No constant is fitted. The faces of a mesh that cut off a part
    of a round inclusion are not seen.
    """
    solid = hasattr(mesh, "tets")
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=np.int64)
    x, count = np.asarray(mesh.nodes, dtype=float), len(cells)
    for name, value in (("thermal_conductivity", thermal_conductivity), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio)):
        refuse_text(name, value)
    heat = hasattr(result, "heat_flux")
    if heat != (thermal_conductivity is not None) or heat != (youngs_modulus is None) or heat != (poisson_ratio is None):
        raise ValueError("give thermal_conductivity for a conductivity, youngs_modulus and poisson_ratio for a stiffness")
    tensor = np.asarray(result.thermal_conductivity if heat else result.elasticity_tensor, dtype=float)
    field = np.asarray(result.heat_flux if heat else result.stress, dtype=float)
    dim, corners = x.shape[1], cells.shape[1]
    if field.shape != (len(tensor), count, len(tensor)):
        raise ValueError("result must be the solution on this mesh: one value per cell and unit load")
    if heat:
        first = 1/_per_cell(mesh, thermal_conductivity, "thermal_conductivity", count)      # energy = first s.s - second tr(s)^2
        second, metric = np.zeros(count), np.ones(dim)
    else:
        young = _per_cell(mesh, youngs_modulus, "youngs_modulus", count)
        poisson = _per_cell(mesh, poisson_ratio, "poisson_ratio", count)
        if getattr(result, "plane", None) == "strain":
            young, poisson = young/(1 - poisson**2), poisson/(1 - poisson)
        first, second = (1 + poisson)/young, poisson/young
        metric = np.where(np.arange(len(tensor)) < dim, 1.0, 2.0)
    kind = first + 1j*second
    _, material = np.unique(kind, return_inverse=True) if np.any(kind != kind[:1]) else (None, np.zeros(count, dtype=np.int64))
    return tensor - _pair_energies(mesh, cells, field, material, first, second, metric)


def recovered_cell_expansion(mesh, result, *, youngs_modulus, poisson_ratio, linear_expansion_coefficient):
    """The effective linear expansion coefficient (6,) of a periodic 3D cell with the estimated error of its linear cells taken off, 1/K.

    mesh, result: the cell and the pair that ``homogenize_elasticity_and_expansion`` gave for it, or the results of ``homogenize_elasticity``
    and ``homogenize_thermal_expansion``; the material values are those of that call. The error is C^-1 times the energies of the stress jumps,
    each unit load paired with the free heated cell, with averages and limits as in ``recovered_cell_tensor``.
    """
    given = {"youngs_modulus": youngs_modulus, "poisson_ratio": poisson_ratio, "linear_expansion_coefficient": linear_expansion_coefficient}
    for name, value in given.items():
        refuse_text(name, value)
    result, free = result
    cells = np.asarray(mesh.tets, dtype=np.int64)
    young, poisson, alpha = (_per_cell(mesh, value, name, len(cells)) for name, value in given.items())
    field = np.concatenate([np.asarray(result.stress, dtype=float), np.asarray(free.stress, dtype=float)[None]])
    if field.shape != (7, len(cells), 6):
        raise ValueError("result must be the two solutions on this mesh: one stress per cell, for six loads and for the free cell")
    _, material = np.unique(np.column_stack([young, poisson, alpha]), axis=0, return_inverse=True)        # the free stress jumps where alpha does
    error = _pair_energies(mesh, cells, field, material.reshape(-1), (1 + poisson)/young, poisson/young, np.array([1.0]*3 + [2.0]*3))
    tensor = np.asarray(result.elasticity_tensor, dtype=float)
    return np.asarray(free.linear_expansion_coefficient, dtype=float) + np.linalg.solve(tensor - error[:6, :6], error[:6, 6])


def _pair_energies(mesh, cells, field, material, first, second, metric):
    """Per volume of the cell, the energy of the jumps of every pair of the fields (loads, cells, components): the difference of each from its
    averages at the nodes, taken within a material and across the sides of the cell. Energy density: first s.s - second tr(s)^2."""
    solid, x, count = hasattr(mesh, "tets"), np.asarray(mesh.nodes, dtype=float), len(cells)
    corners, dim, (loads, _, components) = cells.shape[1], x.shape[1], field.shape
    corner = x[cells]
    a, b = corner[:, 1] - corner[:, 0], corner[:, 2] - corner[:, 0]
    size = np.abs(np.einsum("ti,ti->t", np.cross(a, b), corner[:, 3] - corner[:, 0]) if solid else a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0])
    size = size/size.sum()
    from .homogenization import periodic_node_map
    node = np.asarray(periodic_node_map(mesh))[cells] + material[:, None]*len(x)
    rows = (int(material.max(initial=0)) + 1)*len(x)
    gather = csr_array((np.repeat(size, corners), (node.ravel(), np.repeat(np.arange(count), corners))), shape=(rows, count))
    weight = np.maximum(gather.sum(axis=1), np.finfo(float).tiny)[:, None]
    averaged = (gather @ field.transpose(1, 0, 2).reshape(count, -1)/weight).reshape(rows, loads, components).swapaxes(0, 1)
    error, step = np.zeros((loads, loads)), BLOCK//16                       # small enough for the cache
    jumps = np.empty((loads, min(step, count), corners + 1, components))                          # (load, cell, corner and their sum, component)
    for start in range(0, count, step):
        block = slice(start, min(start + step, count))
        here = jumps[:, :block.stop - start]
        np.subtract(averaged[:, node[block]], field[:, block, None], out=here[:, :, :corners])
        np.sum(here[:, :, :corners], axis=2, out=here[:, :, corners])
        share = size[block]/(corners*(corners + 1))
        if np.any(second[block]):
            trace = here[..., :dim].sum(axis=3)
            error -= (trace*(share*second[block])[:, None]).reshape(loads, -1) @ trace.reshape(loads, -1).T
        here *= np.sqrt(share*first[block])[:, None, None]*np.sqrt(metric)
        whole = here.reshape(loads, -1)
        error += whole @ whole.T
    return error
