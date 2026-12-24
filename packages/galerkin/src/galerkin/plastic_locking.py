# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How much too stiff linear tetrahedra were along a plastic load path, from the path's own displacements.

Plastic flow keeps the volume or changes it in a fixed ratio to the shear, and linear tetrahedra cannot: they answer with a false pressure, the force is too large, and the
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
#: with load cases, a path turns where the cosine between two steps of the factors falls below this
TURN = 0.9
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
    rest. ``factors`` (K,), or (K, C) with one column per load case; ``flows``: whether plastic flow takes place in each step."""
    if not np.any(flows):
        return np.array([len(factors) - 1])
    first = int(np.argmax(flows))
    if factors.ndim == 1:
        steps = np.diff(np.r_[0.0, factors])
        turns = np.flatnonzero(steps[1:]*steps[:-1] < 0)
    else:
        steps = np.diff(np.vstack([np.zeros(factors.shape[1]), factors]), axis=0)
        steps = steps/np.maximum(np.linalg.norm(steps, axis=1), np.finfo(float).tiny)[:, None]
        turns = np.flatnonzero(np.sum(steps[1:]*steps[:-1], axis=1) < TURN)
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


def _averaged_step(gradients, volume, tets, count, shear, bulk, material, held, value, load, swelling=None):
    """The displacement of one linear step with the volumetric strain averaged over the cells around each node, and twice its
    energy. With ``swelling`` (T,), the plastic volume change of the step, the work of the held displacements instead."""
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
    if swelling is not None:                         # it takes no pressure: an initial strain of the averaged volume
        swell = spread.T @ (stiff*np.bincount(node, np.repeat(volume*swelling/4, 4), len(around)))
        load = load + swell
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
    if swelling is not None:
        return motion, float(value @ (matrix[held] @ motion - swell[held]))
    return motion, float(motion @ (matrix @ motion))


def _or_zero(value):
    return 0.0 if value is None else value


def _model_body(mesh, young, poisson, limit, chaboche, drucker_prager):
    """The point update of the Chaboche or the Drucker-Prager solver; None for von Mises plasticity with linear hardening."""
    if any(value is not None for value in drucker_prager.values()):
        from .drucker_prager3d import DruckerPragerBody
        missing = [name for name in ("friction_angle", "dilation_angle", "cohesion") if drucker_prager[name] is None]
        if missing or limit is not None or any(value is not None for value in chaboche.values()):
            raise ValueError("Drucker-Prager plasticity needs friction_angle, dilation_angle and cohesion, and takes no yield_stress "
                             "or Chaboche property")
        return DruckerPragerBody(mesh, young, poisson, drucker_prager["friction_angle"], drucker_prager["dilation_angle"],
                                  drucker_prager["cohesion"], _or_zero(drucker_prager["cohesion_hardening_modulus"]),
                                  drucker_prager["cone"] or "compression", None, None, None)
    if limit is None:
        raise ValueError("give yield_stress, or the friction_angle, dilation_angle and cohesion of Drucker-Prager plasticity")
    if all(value is None for value in chaboche.values()):
        return None
    from .chaboche_plasticity3d import ChabocheBody
    if chaboche["back_stress_modulus"] is None or chaboche["back_stress_recovery"] is None:
        raise ValueError("Chaboche plasticity needs back_stress_modulus and back_stress_recovery")
    return ChabocheBody(mesh, young, poisson, limit, chaboche["back_stress_modulus"], chaboche["back_stress_recovery"],
                         _or_zero(chaboche["isotropic_saturation_stress"]), _or_zero(chaboche["isotropic_saturation_rate"]),
                         None, None, None)


def estimate_plastic_locking(mesh, *, displacement, load_factors, youngs_modulus, poisson_ratio, yield_stress=None,
                             isotropic_hardening_modulus=None, kinematic_hardening_modulus=None, back_stress_modulus=None,
                             back_stress_recovery=None, isotropic_saturation_stress=None, isotropic_saturation_rate=None,
                             friction_angle=None, dilation_angle=None, cohesion=None, cohesion_hardening_modulus=None, cone=None,
                             prescribed_displacement, applied_force, load_cases=None, finite_strain=False):
    """The ``PlasticLocking`` of a plastic solution on a ``Mesh3D`` of linear tetrahedra.

    displacement (K, N, 3) m, the displacement_history, load_factors (K,), its load_factor, and applied_force (N, 3) N at factor 1 are
    those of the result of ``solve_j2_plasticity_3d``, ``solve_chaboche_plasticity_3d`` or ``solve_drucker_prager_3d`` or, with
    finite_strain, of ``solve_finite_strain_j2_plasticity_3d``; the materials, the prescribed_displacement {(node, component): m}
    and the load_cases those given to it. With load_cases, load_factors is (K, C) and applied_force (C, N, 3), as in the result.
    Up to 3 linear solves, more on a path that turns often.
    """
    for name, value in (("displacement", displacement), ("prescribed_displacement", prescribed_displacement), ("applied_force", applied_force)):
        refuse_text(name, value)
    tets = np.asarray(mesh.tets, dtype=np.int64)
    nodes = np.asarray(mesh.nodes, dtype=float)
    history, factors = np.asarray(displacement, dtype=float), np.asarray(load_factors, dtype=float)
    if history.shape != (len(factors), *nodes.shape) or not len(factors):
        raise ValueError("displacement must hold one (N, 3) displacement per load factor")
    if factors.shape != ((len(factors),) if load_cases is None else (len(factors), len(load_cases))):
        raise ValueError("load_factors must be (K,), or (K, C) with one column for each of the load_cases")
    chaboche = dict(back_stress_modulus=back_stress_modulus, back_stress_recovery=back_stress_recovery,
                    isotropic_saturation_stress=isotropic_saturation_stress, isotropic_saturation_rate=isotropic_saturation_rate)
    drucker_prager = dict(friction_angle=friction_angle, dilation_angle=dilation_angle, cohesion=cohesion,
                          cohesion_hardening_modulus=cohesion_hardening_modulus, cone=cone)
    given_model = [name for name, value in {**chaboche, **drucker_prager}.items() if value is not None]
    if given_model and (finite_strain or isotropic_hardening_modulus is not None or kinematic_hardening_modulus is not None):
        raise ValueError(f"{given_model[0]} cannot be combined with finite_strain, isotropic_hardening_modulus or kinematic_hardening_modulus")
    if nodes.size > UNKNOWNS:
        return PlasticLocking(None, None)
    body = _model_body(mesh, youngs_modulus, poisson_ratio, yield_stress, chaboche, drucker_prager)
    young, poisson = _cells(youngs_modulus, mesh, "youngs_modulus"), _cells(poisson_ratio, mesh, "poisson_ratio")
    limit = _cells(cohesion if yield_stress is None else yield_stress, mesh, "yield_stress")
    isotropic = _cells(isotropic_hardening_modulus, mesh, "isotropic_hardening_modulus")
    kinematic = _cells(kinematic_hardening_modulus, mesh, "kinematic_hardening_modulus")
    shear, bulk = young/(2*(1 + poisson)), young/(3*(1 - 2*poisson))
    if body is None:
        _, material = np.unique(np.column_stack([young, poisson, limit]), axis=0, return_inverse=True)
    else:
        _, material = np.unique(np.asarray(mesh.regions), return_inverse=True)
    material = material.ravel()
    if load_cases is None:
        held = np.array([3*int(n) + int(c) for n, c in prescribed_displacement], dtype=np.int64)
        given = np.array([float(v) for v in prescribed_displacement.values()])
        force = np.asarray(applied_force, dtype=float).ravel()
    else:
        cases = [case.get("prescribed_displacement") or {} for case in load_cases.values()]
        pairs = sorted({(int(n), int(c)) for case in (prescribed_displacement or {}, *cases) for n, c in case})
        held = np.array([3*n + c for n, c in pairs], dtype=np.int64)
        given = np.array([[float(case.get(pair, 0.0)) for pair in pairs] for case in cases])
        force = np.asarray(applied_force, dtype=float).reshape(len(cases), -1)
    moved, loaded = bool(np.any(given)), bool(np.any(force))

    gradients, volume = _geometry(nodes, tets)

    def strains():
        for u in history:
            yield _strain(np.einsum("tai,taj->tij", gradients, u[tets]), finite_strain)

    def path():
        """The strain, the plastic strain and whether plastic flow takes place, at every load factor (radial return)."""
        plastic, back = np.zeros((2, len(tets), 3, 3))
        hardened = np.zeros(len(tets))
        for strain in strains():
            trial = 2*shear[:, None, None]*(_deviator(strain) - plastic) - back
            size = np.sqrt(_dot(trial, trial))
            flow = np.maximum(size - np.sqrt(2/3)*(limit + isotropic*hardened), 0.0)/(2*shear + 2/3*(isotropic + kinematic))
            normal = trial/np.maximum(size, np.finfo(float).tiny)[:, None, None]
            plastic = plastic + flow[:, None, None]*normal
            back = back + (2/3*kinematic*flow)[:, None, None]*normal
            hardened = hardened + np.sqrt(2/3)*flow
            yield strain, plastic, bool(np.any(flow > 1e-9*limit/young))

    def model_path():
        """The same with the point update of the Chaboche or the Drucker-Prager solver, whose first state is the plastic strain."""
        state = body.initial_state()
        for strain in strains():
            _, new, _ = body.update(strain[:, None], state, slice(None), tangent=False)
            flow = new[0][:, 0] - state[0][:, 0]
            state = new
            yield strain, state[0][:, 0], bool(np.any(np.sqrt(_dot(flow, flow)) > 1e-9*limit/young))

    walk = path if body is None else model_path
    flows = np.array([flowed for _, _, flowed in walk()])
    ends = _ends(factors, flows)
    strain0 = stress0 = plastic0 = np.zeros((len(tets), 3, 3))
    start, last, after = np.zeros_like(nodes), np.zeros(factors.shape[1:]), 0
    weights, jumping, locking = [], [], []
    for k, (strain, plastic, _) in enumerate(walk()):
        if k not in ends:
            continue
        if body is None:
            stress = 2*shear[:, None, None]*(_deviator(strain) - plastic) + (bulk*np.trace(strain, axis1=1, axis2=2))[:, None, None]*_EYE
        else:
            elastic = strain - plastic
            stress = 2*shear[:, None, None]*_deviator(elastic) + (bulk*np.trace(elastic, axis1=1, axis2=2))[:, None, None]*_EYE
        ds, de = stress - stress0, strain - strain0
        step, motion = factors[k] - last, history[k] - start
        work = float(volume @ _dot(ds, de))
        size = abs(step) if load_cases is None else float(np.linalg.norm(step))
        if work > 0 and size:
            ratio = 1.0
            if np.any(flows[after:k + 1]):
                soft, bent = _dot(_deviator(ds), _deviator(de)), _dot(_deviator(de), _deviator(de))
                secant = np.clip(np.divide(soft, 2*bent, out=shear.copy(), where=bent > 0), 1e-6*shear, shear)
                b, v = _geometry(nodes + (start + history[k])/2, tets) if finite_strain else (gradients, volume)
                slope = np.einsum("tai,taj->tij", b, motion[tets])
                rate = (slope + slope.swapaxes(1, 2))/2
                own = float(np.sum(v*(2*secant*_dot(_deviator(rate), _deviator(rate)) + bulk*np.trace(rate, axis1=1, axis2=2)**2)))
                value, push = (given*step, force*step) if load_cases is None else (step @ given, step @ force)
                swelling = None if yield_stress is not None else np.trace(plastic - plastic0, axis1=1, axis2=2)
                if swelling is not None:
                    own -= float(np.sum(v*bulk*swelling*np.trace(rate, axis1=1, axis2=2)))
                free, energy = _averaged_step(b, v, tets, len(nodes), secant, bulk, material, held, value, push, swelling)
                ratio = energy/own
                if load_cases is None and loaded:
                    ratio = min(ratio, 1/ratio) if moved else own/float(force @ free*step)
                elif load_cases is not None and np.any(push):
                    ratio = min(ratio, 1/ratio) if np.any(value) else own/float(push @ free)
            weights.append(work/size)
            jumping.append(min(max(1 - _jumps(ds, de, volume, tets, material, len(nodes))/work, 1e-3), 1.0))
            locking.append(min(max(ratio, 1e-3), 1.0))
        strain0, stress0, plastic0, start, last, after = strain, stress, plastic, history[k], factors[k], k + 1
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
