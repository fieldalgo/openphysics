# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How much too stiff linear tetrahedra were along a plastic load path, from the path's own displacements.

Plastic flow keeps the volume, and linear tetrahedra cannot: they answer with a false pressure, the force is too large, and the
plastic strain stays small, so that nothing in the result looks wrong. ``estimate_plastic_locking`` repeats each load step once
as a linear problem in which the volumetric strain is averaged over the cells around every node (Bonet and Burton, 1998),
which removes that pressure, and adds the jumps of the stress increment that galerkin.stress_recovery looks at, which show cells
too stiff in bending. See docs/packages/galerkin/plastic_locking.md.
"""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_array, dia_array
from scipy.sparse.linalg import splu

from ._public import refuse_text

__all__ = ["PlasticLocking", "estimate_plastic_locking"]

#: about this many groups of load factors with plastic flow, each with one linear solve; the elastic ones need none
GROUPS = 3
#: with more displacement unknowns than this no solve is made
UNKNOWNS = 100_000
_EYE = np.eye(3)


@dataclass(frozen=True)
class PlasticLocking:
    """``ratio``: the true over the computed force under prescribed displacements, the computed over the true deflection under
    loads, estimated over the path; 1 without locking. ``mildest``: the smaller of the two effects alone, a milder estimate.
    Both are None when the mesh has more than 100,000 displacement unknowns. ``bound_volume``: the part of the volume in
    tetrahedra that flow plastically though all four nodes are prescribed, as with one cell between two rough platens; no
    estimate on the same mesh sees how much too stiff those are."""

    ratio: float | None
    mildest: float | None
    bound_volume: float = 0.0


def _cells(value, mesh, name):
    if value is None:
        return np.zeros(len(mesh.tets))
    refuse_text(name, value)
    if not isinstance(value, dict):
        return np.full(len(mesh.tets), float(value))
    names, regions = list(mesh.region_names), np.asarray(mesh.regions)
    missing = sorted(set(np.unique(regions)) - {k for k, region in enumerate(names) if region in value})
    if missing:
        raise ValueError(f"{name}: no value for the region {names[missing[0]]!r}")
    return np.array([float(value.get(region, np.nan)) for region in names])[regions]


def _geometry(x, tets):
    edges = x[tets[:, 1:]] - x[tets[:, :1]]
    inner = np.linalg.inv(edges).swapaxes(1, 2)
    return np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1), np.abs(np.linalg.det(edges))/6


def _deviator(a):
    return a - np.trace(a, axis1=1, axis2=2)[:, None, None]/3*_EYE


def _dot(a, b):
    return np.einsum("tij,tij->t", a, b)


def _strain(slope, finite):
    """Of d u_j / d x_i: the small strain, or 1/2 log(F^T F)."""
    if not finite:
        return (slope + slope.swapaxes(1, 2))/2
    f = slope.swapaxes(1, 2) + _EYE
    values, vectors = np.linalg.eigh(np.einsum("tki,tkj->tij", f, f))
    return np.einsum("tik,tk,tjk->tij", vectors, np.log(values)/2, vectors)


def _ends(factors, flows):
    """The indices of the load factors that end a group: the last elastic one, the turns of the path, and an even split of the
    rest. ``flows``: whether plastic flow takes place in each step."""
    if not np.any(flows):
        return np.array([len(factors) - 1])
    first = int(np.argmax(flows))
    steps = np.diff(np.r_[0.0, factors])
    turns = np.flatnonzero(steps[1:]*steps[:-1] < 0)
    if len(turns) > 2*GROUPS:
        turns = turns[np.unique(np.linspace(0, len(turns) - 1, 2*GROUPS).round().astype(int))]
    even = first + np.linspace(0, len(factors) - first, min(GROUPS, len(factors) - first) + 1).round().astype(int)[1:] - 1
    ends = np.r_[turns, even] if len(turns) < GROUPS else np.r_[turns, len(factors) - 1]
    return np.unique(np.r_[ends, first - 1] if first else ends)


def _jumps(ds, de, volume, tets, material, count):
    """int (jump of ds):(jump of de), the jumps of both to their averages at the nodes, within each material."""
    node = tets + material[:, None]*count
    gather = csr_array((np.repeat(volume, 4), (node.ravel(), np.repeat(np.arange(len(tets)), 4))), shape=(int(node.max()) + 1, len(tets)))
    weight = np.maximum(gather.sum(axis=1), np.finfo(float).tiny)[:, None]
    a, b = ((gather @ f.reshape(-1, 9)/weight)[node] - f.reshape(-1, 1, 9) for f in (ds, de))
    return float(np.sum(volume/20*(np.einsum("tki,tki->t", a, b) + np.einsum("ti,ti->t", a.sum(axis=1), b.sum(axis=1)))))


def _averaged_step(gradients, volume, tets, count, shear, bulk, material, held, value, load):
    """The displacement of one linear step with the volumetric strain averaged over the cells around each node, and twice its
    energy."""
    dofs = (3*tets[:, :, None] + np.arange(3)).reshape(-1, 12)
    flat = gradients.reshape(-1, 12)
    outer = np.einsum("tak,tbk->tab", gradients, gradients)
    element = (np.einsum("tab,ij->taibj", outer, _EYE) + np.einsum("taj,tbi->taibj", gradients, gradients)).reshape(-1, 12, 12)
    element -= 2/3*flat[:, :, None]*flat[:, None, :]
    element *= (shear*volume)[:, None, None]
    size = 3*count
    matrix = csr_array((element.ravel(), (np.repeat(dofs, 12, axis=1).ravel(), np.tile(dofs, 12).ravel())), shape=(size, size))
    node = (tets + material[:, None]*count).ravel()
    around = np.bincount(node, np.repeat(volume/4, 4))
    stiff = np.bincount(node, np.repeat(volume*bulk/4, 4))/np.maximum(around, 1e-9*volume.min())**2
    spread = csr_array((np.repeat((volume/4)[:, None]*flat, 4, axis=0).ravel(), (np.repeat(node, 12), np.repeat(dofs, 4, axis=0).ravel())),
                       shape=(len(around), size))
    matrix = (matrix + spread.T @ (dia_array((stiff[None], [0]), shape=(len(stiff),)*2) @ spread)).tocsr()
    motion = np.zeros(size)
    motion[held] = value
    loose = np.zeros(size, dtype=bool)
    loose[dofs.ravel()] = True
    loose[held] = False
    free = np.flatnonzero(loose)
    if len(free):
        rows = matrix[free]
        motion[free] = splu(rows[:, free].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                            options={"SymmetricMode": True}).solve(load[free] - rows[:, held] @ value)
    return motion, float(motion @ (matrix @ motion))


def estimate_plastic_locking(mesh, *, displacement, load_factors, youngs_modulus, poisson_ratio, yield_stress,
                             isotropic_hardening_modulus=None, kinematic_hardening_modulus=None, prescribed_displacement,
                             applied_force, finite_strain=False):
    """The ``PlasticLocking`` of a von Mises (J2) solution on a ``Mesh3D`` of linear tetrahedra.

    displacement (K, N, 3) m, the displacement_history, load_factors (K,), its load_factor, and applied_force (N, 3) N at factor 1 are
    those of the result of
    ``solve_j2_plasticity_3d`` or, with finite_strain, of ``solve_finite_strain_j2_plasticity_3d``; the materials and the
    prescribed_displacement {(node, component): m} those given to it. Up to 3 linear solves, more on a path that turns often.
    """
    for name, value in (("displacement", displacement), ("prescribed_displacement", prescribed_displacement), ("applied_force", applied_force)):
        refuse_text(name, value)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    nodes = np.asarray(mesh.nodes, dtype=float)
    history, factors = np.asarray(displacement, dtype=float), np.asarray(load_factors, dtype=float)
    if history.shape != (len(factors), *nodes.shape) or not len(factors):
        raise ValueError("displacement must hold one (N, 3) displacement per load factor")
    if nodes.size > UNKNOWNS:
        return PlasticLocking(None, None)
    young, poisson = _cells(youngs_modulus, mesh, "youngs_modulus"), _cells(poisson_ratio, mesh, "poisson_ratio")
    limit = _cells(yield_stress, mesh, "yield_stress")
    isotropic = _cells(isotropic_hardening_modulus, mesh, "isotropic_hardening_modulus")
    kinematic = _cells(kinematic_hardening_modulus, mesh, "kinematic_hardening_modulus")
    shear, bulk = young/(2*(1 + poisson)), young/(3*(1 - 2*poisson))
    _, material = np.unique(np.column_stack([young, poisson, limit]), axis=0, return_inverse=True)
    material = material.ravel()
    held = np.array([3*int(n) + int(c) for n, c in prescribed_displacement], dtype=np.int64)
    given = np.array([float(v) for v in prescribed_displacement.values()])
    force = np.asarray(applied_force, dtype=float).ravel()
    moved, loaded = bool(np.any(given)), bool(np.any(force))

    gradients, volume = _geometry(nodes, tets)
    def path():
        """The strain, the plastic strain and whether plastic flow takes place, at every load factor (radial return)."""
        plastic, back = np.zeros((2, len(tets), 3, 3))
        hardened = np.zeros(len(tets))
        for u in history:
            strain = _strain(np.einsum("tai,taj->tij", gradients, u[tets]), finite_strain)
            trial = 2*shear[:, None, None]*(_deviator(strain) - plastic) - back
            size = np.sqrt(_dot(trial, trial))
            flow = np.maximum(size - np.sqrt(2/3)*(limit + isotropic*hardened), 0.0)/(2*shear + 2/3*(isotropic + kinematic))
            normal = trial/np.maximum(size, np.finfo(float).tiny)[:, None, None]
            plastic = plastic + flow[:, None, None]*normal
            back = back + (2/3*kinematic*flow)[:, None, None]*normal
            hardened = hardened + np.sqrt(2/3)*flow
            yield strain, plastic, bool(np.any(flow > 1e-9*limit/young))

    flows = np.array([flowed for _, _, flowed in path()])
    ends = _ends(factors, flows)
    strain0 = stress0 = np.zeros((len(tets), 3, 3))
    start, last, after = np.zeros_like(nodes), 0.0, 0
    weights, jumping, locking = [], [], []
    for k, (strain, plastic, _) in enumerate(path()):
        if k not in ends:
            continue
        stress = 2*shear[:, None, None]*(_deviator(strain) - plastic) + (bulk*np.trace(strain, axis1=1, axis2=2))[:, None, None]*_EYE
        ds, de = stress - stress0, strain - strain0
        step, motion = factors[k] - last, history[k] - start
        work = float(volume @ _dot(ds, de))
        if work > 0 and step:
            ratio = 1.0
            if np.any(flows[after:k + 1]):
                soft, bent = _dot(_deviator(ds), _deviator(de)), _dot(_deviator(de), _deviator(de))
                secant = np.clip(np.divide(soft, 2*bent, out=shear.copy(), where=bent > 0), 1e-6*shear, shear)
                b, v = _geometry(nodes + (start + history[k])/2, tets) if finite_strain else (gradients, volume)
                slope = np.einsum("tai,taj->tij", b, motion[tets])
                rate = (slope + slope.swapaxes(1, 2))/2
                own = float(np.sum(v*(2*secant*_dot(_deviator(rate), _deviator(rate)) + bulk*np.trace(rate, axis1=1, axis2=2)**2)))
                free, energy = _averaged_step(b, v, tets, len(nodes), secant, bulk, material, held, given*step, force*step)
                ratio = energy/own
                if loaded:
                    ratio = min(ratio, 1/ratio) if moved else own/float(force @ free*step)
            weights.append(work/abs(step))
            jumping.append(min(max(1 - _jumps(ds, de, volume, tets, material, len(nodes))/work, 1e-3), 1.0))
            locking.append(min(max(ratio, 1e-3), 1.0))
        strain0, stress0, start, last, after = strain, stress, history[k], factors[k], k + 1
    if not weights:
        return PlasticLocking(1.0, 1.0)
    fast = np.zeros(nodes.size, dtype=bool)
    fast[held] = True
    bound = fast.reshape(-1, 3).all(axis=1)[tets].all(axis=1) & (_dot(plastic, plastic) > 0)

    def whole(ratios):
        ratios = np.asarray(ratios)
        return float(np.average(ratios, weights=weights) if moved else 1/np.average(1/ratios, weights=weights))

    both = whole(np.multiply(jumping, locking))
    return PlasticLocking(both, min(whole(jumping), whole(locking)), float(volume[bound].sum()/volume.sum()))
