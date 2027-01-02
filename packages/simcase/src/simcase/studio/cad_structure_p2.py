# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Second-order (ten-node) structural solves of a CAD study (cad_document_v16.md section 15).

A study with ``element_order`` 2 lifts its kept mesh once to straight-sided ten-node tetrahedra
(``simcase.quadratic_mesh3d``: the vertices, then the midpoint of each edge) and solves on it with
``simcase.solve_linear_elastic3d_p2``. Every vertex and edge node of a support's
exposed faces is held (section 15.4); the rigid-motion check is that of order 1, on the vertices of the same
faces. The values of section 15.5 integrate with the five-point degree-3 rule of galerkin's ten-node fields,
so that the stress work is the work of the internal forces. Order 1 never enters this module.

With ``element_shape`` "curved" (section 17) the edges follow the CAD's round faces: ``cad_curved`` places the nodes of the
kept mesh, before contacts split them, and the integrals here run over the curved elements and faces.
"""
import math

import numpy as np

#: section 15.6 and mechanics.thermoelastic3d (Limitations): the engine's displacement unknowns at order 2
MAXIMUM_UNKNOWNS = 820_000
#: cad_document_v11.md section 10, unchanged at order 2 (section 15.5)
BALANCE_BOUND = 1e-9

# the five-point degree-3 rule on the reference tetrahedron (barycentric points, weights summing to 1): exact
# for the cubic σ : ε of a quadratic temperature and for σ ∇N_a, as galerkin's ten-node fields integrate
_POINTS = np.vstack((np.full(4, 1 / 4), (1 + 2 * np.eye(4)) / 6))
_WEIGHTS = np.array([-4 / 5, 9 / 20, 9 / 20, 9 / 20, 9 / 20])
_EDGES = np.array([(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)])
_CHUNK = 4096
# the eight-point degree-3 rule of galerkin's curved ten-node elements (two orbits of (a, a, a, 1 - 3 a)): in a curved
# element det J times the gradient of a shape function is a cubic
_ORBITS = ((0.3280546967114266, 0.1385279665118621), (0.1069522739329308, 0.1114720334881379))
_CURVED_POINTS = np.vstack([np.full((4, 4), a) + (1 - 4 * a) * np.eye(4) for a, _ in _ORBITS])
_CURVED_WEIGHTS = np.repeat([w for _, w in _ORBITS], 4)


def element_order(study):
    """A study's ``element_order`` (section 15.1): 1 when absent."""
    return int(study.get("element_order", 1))


def curved(study):
    """Whether the study's second-order edges follow the CAD's round faces (section 17.1)."""
    return study.get("element_shape") == "curved" and element_order(study) == 2


def _basis(bary):
    """Ten-node shape values (Q, 10) and their derivatives along the four barycentric coordinates (Q, 10, 4)."""
    start, end = _EDGES.T
    values = np.column_stack((bary * (2 * bary - 1), 4 * bary[:, start] * bary[:, end]))
    deriv = np.zeros((len(bary), 10, 4))
    deriv[:, np.arange(4), np.arange(4)] = 4 * bary - 1
    deriv[:, np.arange(4, 10), start] = 4 * bary[:, end]
    deriv[:, np.arange(4, 10), end] = 4 * bary[:, start]
    return values, deriv


_N, _D = _basis(_POINTS)
_CURVED_N, _CURVED_D = _basis(_CURVED_POINTS)


def conical_rule(n):
    """Barycentric points (n^3, 4) and weights summing to 1 of the conical product rule on the tetrahedron, exact to
    degree 2 n - 1: galerkin's rule of a contact solve's curved elements (cad_document_v17.md section 11.5)."""
    from scipy.special import roots_jacobi

    def line(alpha):
        x, w = roots_jacobi(n, alpha, 0)
        return (x + 1) / 2, w / 2 ** (alpha + 1)
    (u, wu), (v, wv), (t, wt) = line(2), line(1), line(0)
    U, V, T = np.meshgrid(u, v, t, indexing="ij")
    first, second, third = U.ravel(), (V * (1 - U)).ravel(), (T * (1 - U) * (1 - V)).ravel()
    weights = np.einsum("i,j,k->ijk", wu, wv, wt).ravel()
    return np.column_stack([1 - first - second - third, first, second, third]), weights / weights.sum()


#: the contact solve's rule on curved elements (27 points, degree 5), the engine's, so that the record's stresses and
#: works are those of the solve
CONTACT_CURVED_RULE = conical_rule(3)


def _geometry(nodes, tets):
    """Barycentric gradients (T, 4, 3) and volumes (T,) of the straight tetrahedra ``tets[:, :4]``."""
    p = nodes[tets[:, :4]]
    edges = p[:, 1:] - p[:, :1]
    inverse = np.linalg.inv(edges)                     # columns: gradients of barycentric coordinates 1..3
    grads = np.concatenate([-inverse.sum(axis=2, keepdims=True), inverse], axis=2).transpose(0, 2, 1)
    return grads, np.abs(np.linalg.det(edges)) / 6.0


class Lifted:
    """The ten-node mesh of a study's kept mesh (``cad_study.Mesh``) and what the record reads of it. ``placed``
    (``cad_curved.Placed``) gives the edge nodes of a curved study, whose ``mesh`` holds the moved vertices."""

    def __init__(self, mesh, placed=None, rule=None):
        from simcase import curved_mesh3d, quadratic_mesh3d
        self.mesh, self.placed = mesh, placed
        self.q = quadratic_mesh3d(mesh.galerkin)
        if placed is not None:
            self.q = curved_mesh3d(self.q, placed.middles(mesh.source[np.asarray(self.q.edges)]))
        if not np.array_equal(self.q.tets[:, :4], mesh.cells):
            raise RuntimeError("the ten-node mesh's corners differ from the kept mesh's tetrahedra")
        self.nodes, self.tets = np.asarray(self.q.nodes), np.asarray(self.q.tets)
        self.edges = np.asarray(self.q.edges)
        self.curved = placed is not None
        # the curved elements' rule: their own (degree 3), or ``rule`` (points, weights), a contact solve's
        points, weights = (_CURVED_POINTS, _CURVED_WEIGHTS) if rule is None else rule
        self._rule = (*_basis(points), np.asarray(weights))
        if self.curved:
            self.basis, self.vol = self._rule[0], np.asarray(self.q.volumes())
            self.body_vol = self.vol
        else:
            self.basis = _N
            self.grads, self.vol = _geometry(self.nodes, self.tets)
            self.body_vol = mesh.vol

    @property
    def quadratic_nodes(self):
        return len(self.edges)

    @property
    def unknowns(self):
        return 3 * len(self.nodes)

    def points(self, s):
        """Gradients (t, Q, 10, 3) of the shape functions and volumes (t, Q) of the points of the curved
        tetrahedra ``s``."""
        _, deriv, weights = self._rule
        local = deriv[:, :, 1:] - deriv[:, :, :1]
        jacobian = np.einsum("tni,qnk->tqik", self.nodes[self.tets[s]], local)
        return local @ np.linalg.inv(jacobian), np.linalg.det(jacobian) * weights / 6

    def area_vectors(self, triangles):
        """``(vectors (F, 3), areas (F,))``: the integrals of the outward normal and of 1 over the faces of the
        outward-wound ``triangles``, for the loads of a curved study."""
        faces = self.lift(triangles)
        return self.q.face_area_vectors(faces), self.q.face_shape_areas(faces).sum(axis=1)

    def face_nodes(self, triangles):
        """Every vertex and edge node of the outward-wound ``triangles`` (F, 3), ascending."""
        return np.unique(self.q.lift_faces(np.asarray(triangles, dtype=np.intp)))

    def lift(self, triangles):
        return self.q.lift_faces(np.asarray(triangles, dtype=np.intp))


def supports(lifted, s):
    """``(prescribed, owner)`` over every node of the ten-node mesh: each support's components at every vertex
    and edge node of its exposed faces, each (node, component) for the first support in document order that
    holds it, as at order 1."""
    mesh = lifted.mesh
    prescribed, owner = {}, {}
    for sup in s["supports"]:
        for face, components in sup["faces"].items():
            if face not in mesh.exposed:
                continue
            for node in lifted.face_nodes(mesh.exposed[face]):
                for comp, value in components.items():
                    key = (int(node), int(comp))
                    if key not in prescribed:
                        prescribed[key], owner[key] = float(value), sup["id"]
    return prescribed, owner


def thermal_strain(lifted, temperature, tref, alpha):
    """The isotropic thermal strain at the ten nodes of each tetrahedron (T, 10): ``alpha_e (T_i - T_ref)``,
    the temperature of every node (section 15.4)."""
    return np.asarray(alpha, dtype=float)[:, None] * (np.asarray(temperature, dtype=float)[lifted.tets] - tref)


def integrals(lifted, u, shear, lame, theta=None):
    """Per tetrahedron, with the degree-3 rule: ``∫ σ : ε dV`` (T,) and, with ``theta`` (the thermal strain at
    the ten nodes), ``Σ_a |∫ 3K θ ∇N_a dV|`` and ``|∫ 3K θ tr ε dV|`` (T,) each, 3K = 3 lame + 2 shear."""
    T = len(lifted.tets)
    work = np.empty(T)
    force = np.zeros(T) if theta is not None else None
    twork = np.zeros(T) if theta is not None else None
    eye = np.eye(3)
    for first in range(0, T, _CHUNK):
        s = slice(first, first + _CHUNK)
        tets = lifted.tets[s]
        if lifted.curved:
            grad, volume = lifted.points(s)
        else:
            vol = lifted.vol[s]
            grad = _D @ lifted.grads[s, None]                          # (t, q, 10, 3)
        ue = u[tets]
        grad_u = np.einsum("tai,tqaj->tqij", ue - ue[:, :1], grad)
        strain = (grad_u + grad_u.swapaxes(-1, -2)) / 2
        elastic = strain
        if theta is not None:
            th = theta[s]
            point = th[:, :1] + (th - th[:, :1]) @ lifted.basis.T      # (t, q)
            elastic = strain - point[:, :, None, None] * eye
        trace = np.trace(elastic, axis1=-2, axis2=-1)
        stress = 2 * shear[s, None, None, None] * elastic + lame[s, None, None, None] * trace[:, :, None, None] * eye
        work[s] = np.einsum("tq,tqij,tqij->t", volume, stress, strain) if lifted.curved else \
            vol * np.einsum("q,tqij,tqij->t", _WEIGHTS, stress, strain)
        if theta is not None:
            bulk3 = 3 * lame[s] + 2 * shear[s]
            sigma = bulk3[:, None] * point                             # (t, q): the thermal stress σ_th = 3K θ I
            if lifted.curved:
                per_node = np.einsum("tq,tq,tqaj->taj", volume, sigma, grad)
                twork[s] = np.abs(np.einsum("tq,tq,tq->t", volume, sigma, np.trace(strain, axis1=-2, axis2=-1)))
            else:
                per_node = np.einsum("q,tq,tqaj->taj", _WEIGHTS, sigma, grad) * vol[:, None, None]
                twork[s] = np.abs(vol * np.einsum("q,tq,tq->t", _WEIGHTS, sigma, np.trace(strain, axis1=-2, axis2=-1)))
            force[s] = np.linalg.norm(per_node, axis=2).sum(axis=1)
    return work, force, twork


def moduli(mesh, s):
    """(E, nu, alpha, shear, lame) per tetrahedron from the bodies' numbers (order 2 takes no table)."""
    bodies = mesh.bodies
    pick = lambda key: np.array([float(s["bodies"][bodies[r]][key]) for r in mesh.regions])
    E, nu, alpha = pick("E"), pick("nu"), pick("alpha")
    shear = E / (2 * (1 + nu))
    lame = E * nu / ((1 + nu) * (1 - 2 * nu))
    return E, nu, alpha, shear, lame


def check(solution, work, thermal_force, thermal_work):
    """Section 10's force balance and work at order 2 (section 15.5): ``ValueError`` with ``balance_error`` when
    either is off by more than ``BALANCE_BOUND`` of its scale; returns the two ratios."""
    u = np.asarray(solution.displacement, dtype=float)
    applied = np.asarray(solution.applied_force, dtype=float)
    reaction = np.asarray(solution.reaction_force, dtype=float)
    load_work = math.fsum(((applied + reaction) * u).ravel())
    stress_work = math.fsum(work)
    force_sum = (applied + reaction).sum(axis=0)
    force_scale = float(np.abs(applied).sum() + np.abs(reaction).sum()) + thermal_force
    work_scale = max(abs(load_work), abs(stress_work), thermal_work)
    force_error = float(np.abs(force_sum).max()) / force_scale if force_scale > 0 else 0.0
    work_error = abs(load_work - stress_work) / work_scale if work_scale > 0 else 0.0
    worst = max(force_error, work_error)
    if not math.isfinite(worst) or worst > BALANCE_BOUND:
        which = "force balance" if force_error >= work_error else "work"
        exc = ValueError(f"the {which} of the elastic solution is off by {worst:.3g} of its scale, "
                         f"over {BALANCE_BOUND:g}")
        exc.balance_error = worst if math.isfinite(worst) else None
        raise exc
    return force_error, work_error


def solve(lifted, el, temperature=None):
    """``(solution, version, prescribed, owner, work, thermal_force, thermal_work)`` of the elastic problem
    ``el`` (cad_structure._Elastic: its moduli, its vertex supports for the rigid-motion check and its
    tractions) on the ten-node mesh, at the temperature of every node or without one."""
    from simcase import amg_available, solve_linear_elastic3d_p2
    mesh, s = lifted.mesh, el.s
    prescribed, owner = supports(lifted, s)
    E = {b: float(s["bodies"][b]["E"]) for b in mesh.bodies}
    _, _, alpha, shear, lame = moduli(mesh, s)
    thermal, theta = {}, None
    if temperature is not None:
        temperature = np.asarray(temperature, dtype=float)
        thermal = dict(temperature=temperature, stress_free_temperature=float(el.tref),
                       linear_expansion_coefficient={b: float(s["bodies"][b]["alpha"]) for b in mesh.bodies})
        theta = thermal_strain(lifted, temperature, float(el.tref), alpha)
    # the rigid-motion check is order 1's, on the vertices. Section 15.4: as at order 1, an iteration that is not
    # accepted falls back to a factorization, but only where the factorization's memory fits the run's limit
    # (cad_fill.check: the compact bound, else the referee; asked again before it begins, section 32); otherwise the
    # iteration alone solves
    from . import cad_fill, cad_limits
    if getattr(lifted, "factorization_forbidden", False):
        # the run's first solve was stopped at the memory limit (retry_after_memory_stop): the iteration alone
        lifted.factor_check = dict(fits=False, factor_mb=cad_limits.factor_mb_p2(lifted.unknowns), method="memory_stop")
    else:
        lifted.factor_check = cad_fill.check(lifted, prescribed)
    solution, version = solve_linear_elastic3d_p2(
        lifted.q, mesh.galerkin, el.prescribed, prescribed, youngs_modulus=E, poisson_ratio=dict(el.nu),
        traction=el.traction, direct_fallback=lifted.factor_check["fits"], preconditioner=preconditioner(),
        time_limit_s=_time_limit_s(), before_factorization=cad_fill.before_factorization(lifted), **thermal, **el.body)
    u = np.asarray(solution.displacement, dtype=float)
    work, force, twork = integrals(lifted, u, shear, lame, theta)
    thermal_force = math.fsum(force) if force is not None else 0.0
    thermal_work = math.fsum(twork) if twork is not None else 0.0
    check(solution, work, thermal_force, thermal_work)
    lifted.nodal = nodal_stress(lifted, u, shear, lame, theta)
    return solution, version, prescribed, owner, work, thermal_force, thermal_work


def overlaps(lifted, u, contacts, skip=()):
    """Section 10's largest overlap of each separated pair after the solve, in mm, over every node of its two
    sides, vertex and edge (section 15.3: each side's nodes are its own). ``skip``: the tags of the pairs in contact,
    which are meshed apart too but are not separated (cad_document_v17.md section 11.8). A pair with a body the solve
    leaves out (a study's ``bodies``, cad_document_v16.md section 18) is not measured and not named."""
    mesh, nodes = lifted.mesh, lifted.nodes
    out = {}
    for c in contacts:
        if c["state"] != "separated" or c["tag"] in skip or not all(b in mesh.bodies for b in c["bodies"]):
            continue
        tag, (a, b) = c["tag"], c["bodies"]
        ta, tb = mesh.sides.get(a, {}).get(tag), mesh.sides.get(b, {}).get(tag)
        if ta is None or tb is None or not len(ta) or not len(tb):
            out[tag] = dict(max_overlap_mm=0.0)
            continue
        la, lb = lifted.lift(ta), lifted.lift(tb)
        p = nodes[la[:, :3]]
        area_normal = lifted.q.face_area_vectors(la) if lifted.curved else \
            0.5 * np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
        normal = np.zeros((len(nodes), 3))
        np.add.at(normal, la, np.repeat(area_normal[:, None], 6, axis=1))
        position = {tuple(np.round(nodes[n] * 1e12).astype(np.int64)): n for n in np.unique(lb)}
        worst = 0.0
        for n in np.unique(la):
            m = position.get(tuple(np.round(nodes[n] * 1e12).astype(np.int64)))
            if m is None:
                continue
            unit = normal[n] / np.linalg.norm(normal[n])
            worst = max(worst, float(-(u[m] - u[n]) @ unit))
        out[tag] = dict(max_overlap_mm=max(0.0, worst) * 1e3)
    return out


def nodal_stress(lifted, u, shear, lame, theta=None):
    """The stress read at the nodes, per body: ``[(nodes, von Mises, principal stresses largest first), ...]`` in the order of
    ``mesh.bodies``, a body's nodes ascending, vertices and edge nodes. Each element's stress is taken at its own ten nodes,
    the tensors of the elements of one body that meet at a node are averaged, and the values are of the average; bodies are
    never mixed, since the stress jumps where two materials are bonded. ``theta`` is the thermal strain at the ten nodes
    (``thermal_strain``)."""
    from .cad_structure import _von_mises
    corners = np.vstack((np.eye(4), (np.eye(4)[_EDGES[:, 0]] + np.eye(4)[_EDGES[:, 1]]) / 2))
    along = _basis(corners)[1]
    along = along[:, :, 1:] - along[:, :, :1]
    mesh, eye, out = lifted.mesh, np.eye(3), []
    for i in range(len(mesh.bodies)):
        mine = np.flatnonzero(mesh.regions == i)
        nodes, local = np.unique(lifted.tets[mine], return_inverse=True)
        local = local.reshape(-1, 10)
        total, count = np.zeros((len(nodes), 3, 3)), np.bincount(local.ravel(), minlength=len(nodes))
        for first in range(0, len(mine), _CHUNK):
            part = mine[first:first + _CHUNK]
            tets = lifted.tets[part]
            jacobian = np.einsum("tni,qnk->tqik", lifted.nodes[tets], along)
            grad = along @ np.linalg.inv(jacobian)
            ue = u[tets]
            grad_u = np.einsum("tai,tqaj->tqij", ue - ue[:, :1], grad)
            strain = (grad_u + grad_u.swapaxes(-1, -2)) / 2
            if theta is not None:
                strain = strain - theta[part][:, :, None, None] * eye           # the ten nodes are the ten points
            stress = (2 * shear[part, None, None, None] * strain + lame[part, None, None, None]
                      * np.trace(strain, axis1=-2, axis2=-1)[:, :, None, None] * eye)
            np.add.at(total, local[first:first + _CHUNK], stress)
        mean = total / count[:, None, None]
        out.append((nodes, _von_mises(mean), np.linalg.eigvalsh(mean)[:, ::-1]))
    return out


def nodal_maps(lifted, inputs, out):
    """Section 15.5: the stress at the nodes (``nodal_stress``) as the record's maps. ``field.nodal_stress`` has a row for each
    vertex of each body, by body and then by vertex, inner ones too; the surface's stresses and their ranges are those rows,
    and ``surface.stress_reading`` says so."""
    from . import cad_replay, cad_study
    mesh, pack = lifted.mesh, cad_replay._packed
    corner = [n < len(mesh.nodes) for n, _, _ in lifted.nodal]
    nodes = [n[c] for (n, _, _), c in zip(lifted.nodal, corner)]
    vm = np.concatenate([v[c] for (_, v, _), c in zip(lifted.nodal, corner)])
    principal = np.concatenate([p[c] for (_, _, p), c in zip(lifted.nodal, corner)])
    out["field"]["nodal_stress"] = dict(
        nodes=pack(np.concatenate(nodes), "<u4"), bodies=pack(np.repeat(np.arange(len(nodes)), [len(n) for n in nodes]), "<u4"),
        von_mises_pa=pack(vm, "<f8"), principal_pa=pack(principal, "<f8"))
    used, bodies, _ = cad_study.surface_vertices(mesh, True)
    first = np.cumsum([0] + [len(n) for n in nodes])
    rows = np.empty(len(used), dtype=np.int64)
    for i, n in enumerate(nodes):
        here = bodies == i
        rows[here] = first[i] + np.searchsorted(n, used[here])
    vm, principal, surface = vm[rows], principal[rows], out["surface"]
    del surface["von_mises"], surface["principal_max"], surface["principal_min"], surface["stress_ranges"]
    surface.update(stress_reading="nodal_average", von_mises=pack(vm, "<f4"), principal_max=pack(principal[:, 0], "<f4"),
                   principal_min=pack(principal[:, 2], "<f4"),
                   stress_ranges=dict(von_mises_min=float(vm.min()), von_mises_max=float(vm.max()),
                                      principal_min_min=float(principal[:, 2].min()),
                                      principal_max_max=float(principal[:, 0].max())))


def structure_values(lifted, inputs, el, solved, load_time):
    """Section 15.5's structure values of an order 2 solution (``solve``'s answer), and its displacement at
    every node, von Mises stress and principal stresses of the volume-mean stress per tetrahedron."""
    from .cad_structure import _von_mises
    solution, _, _, owner, work, thermal_force, thermal_work = solved
    mesh, s = lifted.mesh, inputs["structure"]
    u = np.asarray(solution.displacement, dtype=float)
    stress = np.asarray(solution.stress, dtype=float)
    reaction = np.asarray(solution.reaction_force, dtype=float)
    applied = np.asarray(solution.applied_force, dtype=float)
    reactions = {sup["id"]: np.zeros(3) for sup in s["supports"]}
    for (node, comp), sid in owner.items():
        reactions[sid][comp] += reaction[node, comp]
    vm = _von_mises(stress)
    principal = np.linalg.eigvalsh(stress)[:, ::-1]
    per_body = {}
    for i, b in enumerate(mesh.bodies):
        mine = mesh.regions == i
        nodes = np.unique(lifted.tets[mine])
        entry = dict(volume_mm3=float(lifted.body_vol[mine].sum()) * 1e9,
                     max_displacement_mm=float(np.linalg.norm(u[nodes], axis=1).max()) * 1e3,
                     max_von_mises_pa=float(vm[mine].max()), min_principal_pa=float(principal[mine, 2].min()),
                     max_principal_pa=float(principal[mine, 0].max()))
        # beside the elements' means, the stress at the nodes, vertices and edge nodes alike
        at, mises, stresses = lifted.nodal[i]
        top = int(mises.argmax())
        entry = dict(list(entry.items())[:3], max_von_mises_nodal_pa=float(mises[top]),
                     max_von_mises_nodal_at_mm=[float(x) * 1e3 for x in lifted.nodes[at[top]]],
                     **dict(list(entry.items())[3:]), min_principal_nodal_pa=float(stresses[:, 2].min()),
                     max_principal_nodal_pa=float(stresses[:, 0].max()))
        if inputs["kind"] == "structural":
            entry["strain_energy_j"] = math.fsum(0.5 * work[mine])
        per_body[b] = entry
    weights, weight = el.weigh(np.abs(lifted.body_vol))
    if weights is not None:
        # cad_document_v16.md section 19.5: each body's weight right after its volume, the total after the loads,
        # and the balance with the weight in it
        per_body = {b: dict(volume_mm3=e["volume_mm3"], weight_n=weights[b],
                            **{k: v for k, v in e.items() if k != "volume_mm3"}) for b, e in per_body.items()}
    structure = dict(reactions_n={k: [float(x) for x in v] for k, v in reactions.items()}, loads_n=el.loads_n,
                     **(dict(weight_n=weight) if weight is not None else {}),
                     force_balance_n=[math.fsum([*(r[i] for r in reactions.values()),
                                                 *(l[i] for l in el.loads_n.values()),
                                                 *([weight[i]] if weight is not None else [])]) for i in range(3)])
    if inputs["kind"] == "thermo_structural":
        structure.update(load_time_s=load_time, thermal_force_n=thermal_force, thermal_work_j=thermal_work)
    in_contact = {c["tag"] for c in s.get("contacts") or ()}
    structure.update(overlaps=overlaps(lifted, u, inputs["heat"]["contacts"], in_contact), bodies=per_body,
                     load_work_j=math.fsum(((applied + reaction) * u).ravel()), stress_work_j=math.fsum(work))
    return structure, u, vm, principal


def place(volume_mesh, inputs):
    """``(volume_mesh, placed)`` of a curved study: the kept mesh with its inner vertices where ``cad_curved.place``
    moved them, and the placed nodes; or a refusal when a face that carries a condition of the study cannot
    follow its geometry (section 17.3)."""
    from . import cad_curved, cad_mesh, cad_replay
    built = cad_mesh.unpack_mesh(volume_mesh)
    points = built["edge_points"]
    placed = cad_curved.place(built["nodes_m"], built["tetrahedra"], built["faces"],
                              (points["edges"], points["points_m"]), points["round_faces"])
    heat, s = inputs.get("heat") or {}, inputs["structure"]
    loaded = {f for sup in s["supports"] for f in sup["faces"]} | {f for load in s["loads"] for f in load["faces"]}
    if inputs["kind"] == "thermo_structural":
        loaded |= {*heat["fixed"], *heat["flux"], *heat["convection"]}
    stay = [f for f in placed.straight_faces if f["face"] in loaded]
    if stay:
        # twice the pieces in a circle bring its chords four times as close; none where the CAD gives no point
        gap = np.linalg.norm(points["points_m"] - built["nodes_m"][points["edges"]].mean(axis=1), axis=1)
        mine = np.isin(points["edges"], np.unique(np.concatenate([built["faces"][f["face"]] for f in stay]))).all(axis=1)
        finer = {} if any(f["reason"] == "no_point" for f in stay) else \
            dict(curve_tolerance_mm=float(f"{gap[mine].max() * 1e3 / 4:.3g}"))
        advice = f"a curve tolerance of {finer['curve_tolerance_mm']:g} mm" if finer else "straight edges"
        return dict(ok=False, code="CAD_ELEMENT_SHAPE", params=dict(faces=stay, **finer),
                    refused=f"{len(stay)} of the faces with a condition cannot follow the CAD's round faces at this mesh: "
                    "an element would fold, or the CAD gives no exact point there. Try " + advice + "."), None
    return dict(volume_mesh, nodes_m=cad_replay._packed(placed.nodes, "<f8")), placed


def run(mesh, inputs, el, report, kept, lifted, whole=None):
    """``cad_structure.solve`` at order 2: ``{solver_version, values, field, surface, mesh}`` or a refusal. A
    thermo_structural study solves its own steady heat on the same ten-node mesh first (section 15.1). ``whole``
    (the ten-node mesh of every body) when the study lists its bodies (cad_document_v16.md section 18.3): the heat is
    solved on it and read at the listed bodies' nodes and edge nodes."""
    from . import cad_replay
    from . import cad_study as study_runs
    from .cad_structure import _elastic_refusal, _maps
    lifted.factorization_forbidden = bool(inputs.get(RETRY_KEY))
    values, temperature = {}, None
    if inputs["kind"] == "thermo_structural":
        report("heat")
        heat_inputs = dict(inputs, study=inputs["heat_study"], kind=inputs["heat_study"]["kind"])
        try:
            temperature, values["heat"] = _kept_heat(lifted if whole is None else whole, heat_inputs, kept)
        except HeatUnsolved as exc:            # section 28.3: ends the run before the structure
            return exc.refusal
        except ValueError as exc:
            return study_runs.heat_refusal(exc)
        if whole is not None:
            temperature = temperature[listed_nodes(lifted, whole)]
    report("structure")
    try:
        solved = solve(lifted, el, temperature)
    except ValueError as exc:
        return unsolved_refusal(exc, lifted.unknowns, getattr(lifted, "factor_check", None)) or _elastic_refusal(exc)
    structure, u, vm, principal = structure_values(lifted, inputs, el, solved, None)
    # what a buckling study reads of its prestress (cad_document_v17.md section 17.3): the displacement at every node
    # and the held components
    lifted.solved_displacement, lifted.solved_prescribed = u, solved[2]
    values = structure if inputs["kind"] == "structural" else dict(**values, structure=structure)
    out = study_runs._field_and_surface(mesh, inputs, None, None if temperature is None else [temperature], None,
                                        by_body=True)
    _maps(mesh, inputs, out, [(u, vm, principal)])
    nodal_maps(lifted, inputs, out)
    out["field"]["quadratic_edges"] = cad_replay._packed(lifted.edges, "<u4")
    shape = {}
    if lifted.curved:                                    # section 17.4
        out["field"]["edge_nodes_m"] = cad_replay._packed(lifted.nodes[len(mesh.nodes):], "<f8")
        shape = dict(moved=lifted.placed.moved, straight_faces=lifted.placed.straight_faces)
    # section 15.5: what the elastic solve did (the record of order 2 only)
    path = solved[0].solver_path
    if path is not None and solved[0].refinement == "skipped":
        path = dict(path, refinement="skipped")
    from .cad_structure import _with_flat_maxima, listed_record, with_held_edge_maxima
    result = dict(solver_version=solved[1], values=values, field=out["field"], surface=out["surface"],
                  mesh=dict(element_order=2, quadratic_nodes=lifted.quadratic_nodes, **shape),
                  solver=None if path is None else dict(path))
    _with_flat_maxima(result, mesh, vm)
    # section 26: the largest is a node's here, and stands where the body's elements that meet at it do
    places = {}
    for i, (at, mises, _) in enumerate(lifted.nodal):
        top = int(mises.argmax())
        if mises[top] > 0:
            places[mesh.bodies[i]] = mesh.cells[(mesh.regions == i) & (lifted.tets == at[top]).any(axis=1)]
    with_held_edge_maxima(result, mesh, inputs["structure"]["supports"], places)
    return listed_record(result, mesh, inputs)


def preconditioner():
    """The order 2 iteration's preconditioner (section 15.4): AMG where PyAMG is installed, else the diagonal."""
    from simcase import amg_available
    return "amg" if amg_available() else "diagonal"


#: the solve child's inputs key with the run's time left in s when the child starts (cad_study, cad_runs)
TIME_LEFT_KEY = "time_left_s"
#: s of the run's time kept for the answer after the elastic solve: measured at most 0.7 s (stress recovery, record
#: and its JSON, 16.9 MB) for 514,227 unknowns, so about 1.1 s at the 820,000 limit
DEADLINE_RESERVE_S = 5
_solve_deadline = None


def take_time_left(inputs):
    """In a solve child, at its start: the deadline (``time.monotonic()``) of its order 2 elastic iteration from the
    run's time left that ``inputs`` carry (removed from them), ``DEADLINE_RESERVE_S`` kept for the answer."""
    import time
    global _solve_deadline
    left = inputs.pop(TIME_LEFT_KEY, None)
    _solve_deadline = None if left is None else time.monotonic() + float(left) - DEADLINE_RESERVE_S


def _time_limit_s():
    """The s left before the deadline of ``take_time_left`` (none: None), at least 0."""
    import time
    return None if _solve_deadline is None else max(0.0, _solve_deadline - time.monotonic())


#: the solve child's inputs key that forbids the factorization: the run's second solve after a memory stop
RETRY_KEY = "factorization_forbidden"
#: s of the run's time that must remain for that second solve; with less, the first refusal stands and says why
RETRY_MIN_S = 120


def retry_after_memory_stop(answer, inputs):
    """Whether ``answer`` (a solve child's answer) is a memory stop (CAD_RESULT_LIMIT ``memory``) of an order 2
    structural run whose factorization was not already forbidden: such a run is solved once more with the
    iteration alone (section 15.4). A factorization the guard (cad_fill) let start can still outgrow the limit on
    a shape that was never measured. A study that solves a pair in contact is solved once more without a factor too
    (cad_document_v17.md section 11.10: the iteration with PyAMG's two-level cycle, counted first), never factored
    again, and only where PyAMG loads; at order 1, or without PyAMG, the contact solve has no route without a factor,
    so its stop stands."""
    if not (isinstance(answer, dict) and answer.get("code") == "CAD_RESULT_LIMIT"
            and (answer.get("params") or {}).get("reason") == "memory" and not inputs.get(RETRY_KEY)
            and inputs.get("kind") in ("structural", "thermo_structural") and element_order(inputs["study"]) == 2):
        return False
    if (inputs.get("structure") or {}).get("contacts"):
        from simcase import amg_available
        return bool(amg_available())
    return True


def memory_stop(refusal):
    """The record's ``solver.memory_stop`` (section 15.5) from the first solve's memory refusal:
    ``{limit_mb, peak_mb, mechanism}``."""
    params = refusal.get("params") or {}
    return dict(limit_mb=params.get("limit"), peak_mb=params.get("peak_mb"), mechanism=params.get("mechanism"))


def with_memory_stop(answer, refusal):
    """``answer`` (the second solve's) with ``solver.memory_stop`` added when it is a result that reports its solve
    path (a path of null, nothing iterated, has nothing to add it to)."""
    if "refused" not in answer and isinstance(answer.get("solver"), dict):
        answer["solver"] = dict(answer["solver"], memory_stop=memory_stop(refusal))
    return answer


def without_retry(refusal, remaining_s):
    """The first solve's memory refusal, saying why it was not solved again: too little of the run's time left."""
    out = dict(refusal)
    out["refused"] = (refusal.get("refused", "") + f" It was not solved again with the iteration alone: only "
                      f"{max(0, int(remaining_s))} s of the run's time remained.")
    return out


def factor_fits(unknowns):
    """Whether the compact bound of factoring ``unknowns`` (``cad_limits.factor_mb_p2``) is within the run's memory
    limit (section 15.4). ``cad_fill.check`` asks this first and runs its referee only where it is not."""
    from . import cad_limits
    return cad_limits.factor_mb_p2(unknowns) <= cad_limits.limit_mb()


def unsolved_refusal(exc, unknowns, factor_check=None):
    """CAD_STRUCTURE ``unsolved``: where factoring would not fit the memory limit (``cad_fill.check``) the order 2
    solve iterates alone (section 15.4), and an iteration galerkin does not accept leaves the system unsolved;
    ``params`` ``{reason, unknowns, factor_mb, limit_mb, preconditioner, element_order}``, ``factor_mb`` the bound
    of the memory of the factorization that was not started, ``preconditioner`` the iteration's ("amg" or
    "diagonal"). With ``factor_check`` (``cad_fill.check``), ``factor_mb`` is its bound and ``params`` add
    ``factor_check``, how the bound was found (``"referee"``, ``"referee_capped"`` or ``"referee_failed"``), and
    for a referee that failed ``factor_check_reason``. ``"memory_stop"``: the run's first solve began the
    factorization and the memory limit stopped it (retry_after_memory_stop), so this, the second solve, iterated
    alone; the words say so, and ``factor_mb`` is the limit it was stopped at (it needed more), never a compact
    bound that may lie under the limit. None for another failure, and for a ``factor_check`` that fits (``"n2"``,
    or a referee under the limit): its solve had the factorization to fall back on, so galerkin cannot have refused
    it for want of one."""
    from . import cad_limits
    if "direct_fallback is off" not in str(exc) or (factor_check is not None and factor_check.get("fits")):
        return None
    bound = cad_limits.factor_mb_p2(unknowns) if factor_check is None else factor_check["factor_mb"]
    need, limit, used = math.ceil(bound), cad_limits.limit_mb(), preconditioner()
    # what the user can do: fewer unknowns (a larger mesh size, small features removed, order 1); a model whose
    # factorization fits the limit is factored instead of refused (section 15.4)
    advice = ("Use a larger mesh size or element order 1, or remove small features that keep the mesh fine; a model "
              f"whose factorization fits the {limit:,} MB limit is factored instead.")
    if used != "amg":
        from simcase import amg_status
        status = amg_status()
        advice = advice[:-1] + ("; installing PyAMG (galerkin[amg]) on the server may also solve it."
                                if status["reason"] is None else f"; PyAMG is installed on the server but could not "
                                f"be loaded ({status['reason']}), and repairing it may also solve it.")
    method = None if factor_check is None else factor_check["method"]
    if method == "memory_stop":
        need = limit                     # the factorization was begun and stopped there: it needed more than this
    stopped = getattr(exc, "iteration_stopped", None)
    if stopped is not None:
        # the run's time: the iteration would not have finished before the deadline (galerkin.elasticity3d.iteration_time_limit)
        slow = (f"its iteration ({used} preconditioner) would not finish within the run's time: after "
                f"{stopped['iterations']:,} iterations in {stopped['elapsed_s']:.0f} s it needed at least "
                f"{stopped['at_least_s']:.0f} s")
        if method == "memory_stop":
            slow = f"its factorization was stopped at the {limit:,} MB memory limit, and " + slow
        # the memory limit that would let it factor: only where the bound is a number (not after a memory stop or a
        # failed check) and the machine has that memory, so that raising the limit can help
        from . import cad_worker_memory
        machine = cad_worker_memory.memory_mb()
        more = (f" With a memory limit of at least {need:,} MB (the server's {cad_limits.LIMIT_VARIABLE}) it would be "
                "factored instead."
                if method in (None, "referee") and machine is not None and need <= machine else "")
        return dict(ok=False, code="CAD_STRUCTURE", refused=f"The elastic system of {unknowns:,} second-order "
                    f"unknowns was not solved: {slow}. {advice}{more}",
                    params=dict(reason="unsolved", unknowns=int(unknowns), factor_mb=need, limit_mb=limit,
                                preconditioner=used, element_order=2, stopped="time",
                                elapsed_s=round(float(stopped["elapsed_s"]), 1),
                                at_least_s=round(float(stopped["at_least_s"]), 1),
                                iterations=int(stopped["iterations"]),
                                **({} if factor_check is None else dict(factor_check=method)),
                                **({"factor_check_reason": factor_check["reason"]} if factor_check
                                   and "reason" in factor_check else {})))
    if method == "memory_stop":           # the first solve's factorization was stopped at the limit
        return dict(ok=False, code="CAD_STRUCTURE", refused=f"The elastic system of {unknowns:,} second-order "
                    f"unknowns was not solved: its factorization was stopped at the {limit:,} MB memory limit, and "
                    f"its iteration ({used} preconditioner) alone was not accepted. {advice}",
                    params=dict(reason="unsolved", unknowns=int(unknowns), factor_mb=need, limit_mb=limit,
                                preconditioner=used, element_order=2, factor_check=method))
    if method == "referee_capped":        # its own check stopped at its limit: over the run's limit, no number
        why = f"factoring it would need more than the {limit:,} MB limit"
    elif method == "referee_failed":
        why = (f"the check of its factorization's memory failed ({factor_check.get('reason', 'unknown')}), so it was "
               "not factored")
    else:
        why = f"factoring it would need about {need:,} MB, over the {limit:,} MB limit"
    return dict(ok=False, code="CAD_STRUCTURE", refused=f"The elastic system of {unknowns:,} second-order unknowns "
                f"was not solved: its iteration ({used} preconditioner) was not accepted, and {why}. {advice}",
                params=dict(reason="unsolved", unknowns=int(unknowns), factor_mb=need, limit_mb=limit,
                            preconditioner=used, element_order=2,
                            **({} if factor_check is None else dict(factor_check=factor_check["method"])),
                            **({"factor_check_reason": factor_check["reason"]} if factor_check
                               and "reason" in factor_check else {})))


def listed_nodes(lifted, whole):
    """Each node of a listed bodies' ten-node mesh (``lifted``, on ``cad_study.Mesh.listed``) as a node of the whole
    model's (``whole``): its vertices through the listed mesh's ``whole`` numbers, its edge nodes through the edge
    of the whole mesh with the same two vertices."""
    vertices = lifted.mesh.whole
    ends = np.sort(vertices[lifted.edges], axis=1)
    known = np.sort(whole.edges, axis=1)
    scale = int(len(whole.mesh.nodes))
    order = np.argsort(known[:, 0] * scale + known[:, 1])
    keys = (known[:, 0] * scale + known[:, 1])[order]
    at = np.searchsorted(keys, ends[:, 0] * scale + ends[:, 1])
    if not (np.all(at < len(keys)) and np.array_equal(keys[np.minimum(at, len(keys) - 1)], ends[:, 0] * scale + ends[:, 1])):
        raise RuntimeError("an edge of the listed bodies is not an edge of the whole mesh")
    return np.concatenate([vertices, len(whole.mesh.nodes) + order[at]])


def _kept_heat(lifted, heat_inputs, kept):
    """The steady heat unit at order 2, kept as at order 1 (its key holds the element order, cad_reuse):
    ``(temperature at every node, heat values)``."""
    from . import cad_reuse
    got = kept.take("heat", lambda a, d: len(a["temperature"]) == len(lifted.nodes)
                    and isinstance(d.get("values"), dict))
    if got is not None:
        return np.asarray(got["arrays"]["temperature"], dtype=float), got["data"]["values"]
    timer = cad_reuse.Timer()
    temperature, values = steady_heat(lifted, heat_inputs)
    kept.keep("heat", dict(temperature=temperature), dict(values=values), timer.seconds())
    return temperature, values


# ---- the study's own steady heat at order 2 (section 15.1) --------------------------------------------------

def _areas(nodes, faces):
    p = nodes[faces[:, :3]]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def _natural(lifted, sides, b, heat, T, residual):
    """Subtract the flux and convection loads of body b's six-node faces at temperature T from ``residual``."""
    from simcase import FACE_LOAD_P2, FACE_MASS_P2
    for tag, faces in sides.get(b, {}).items():
        if lifted.curved and tag in heat["flux"]:
            np.add.at(residual, faces, -heat["flux"][tag] * lifted.q.face_shape_areas(faces))
        elif lifted.curved and tag in heat["convection"]:
            h, ambient = heat["convection"][tag]
            load = h * (ambient * lifted.q.face_shape_areas(faces)
                        - np.einsum("fij,fj->fi", lifted.q.face_shape_products(faces), T[faces]))
            np.add.at(residual, faces, -load)
        elif tag in heat["flux"]:
            area = _areas(lifted.nodes, faces)
            np.add.at(residual, faces, -heat["flux"][tag] * area[:, None] * FACE_LOAD_P2)
        elif tag in heat["convection"]:
            h, ambient = heat["convection"][tag]
            area = _areas(lifted.nodes, faces)
            load = h * area[:, None] * (ambient * FACE_LOAD_P2 - T[faces] @ FACE_MASS_P2.T)
            np.add.at(residual, faces, -load)


def held_rates(nodes, sides, bodies, residuals, held, bonded, curved=None):
    """``cad_heat.held_rates`` on six-node faces (``sides``: each body's (F, 6) faces by tag) over every node,
    with ``heat_rates_by_name_p2``: the rate into the solid through each held face and out of body a through
    each bonded contact, by the same shares; ``curved`` is the ten-node mesh when its faces are curved."""
    from simcase import FACE_LOAD_P2, FACE_MASS_P2, heat_rates_by_name_p2
    from . import cad_heat, cad_mesh
    R = np.zeros(len(nodes))
    for b in bodies:
        if b in residuals:
            R = R + residuals[b]
    reach = {b: np.zeros(len(nodes), dtype=bool) for b in bodies}
    for b in bodies:
        for t, faces in sides.get(b, {}).items():
            if t in held:
                reach[b][np.unique(faces)] = True
    count = sum(m.astype(int) for m in reach.values()) if reach else np.zeros(len(nodes), dtype=int)
    faces_of = cad_heat.bonded_faces(sides, bodies, residuals, bonded)
    meeting, parts = cad_heat.meeting_contacts(faces_of, len(nodes)), {}
    for t in meeting:
        f = np.asarray(faces_of[t])
        if curved is None:
            area = _areas(nodes, f)[:, None]
            parts[t] = f, area * FACE_LOAD_P2, area * np.diag(FACE_MASS_P2)
        else:
            parts[t] = f, curved.face_shape_areas(f), np.einsum("fii->fi", curved.face_shape_products(f))
    shares = cad_heat.held_shares(residuals, R, reach, parts)
    into, contacts = {}, {}
    for b, share in shares.items():
        faces = {t: f for t, f in sides.get(b, {}).items() if t in held}
        if faces:
            into.update(heat_rates_by_name_p2(nodes, faces, share, curved))
        keys = {t: f for t, f in faces_of.items() if cad_mesh.tag_bodies(t)[0] == b and t not in meeting}
        if keys:
            rates = heat_rates_by_name_p2(nodes, keys, residuals[b] - share, curved)
            contacts.update((t, -float(x)) for t, x in rates.items())
    contacts.update(cad_heat.meeting_rates(parts, {b: share - residuals[b] for b, share in shares.items()}, count > 0))
    return into, contacts


def steady_heat(lifted, inputs, path=None, version=None):
    """The steady heat at order 2 on the ten-node mesh: ``(temperature at every node, values)``, the values
    those of an order 1 steady heat record (``cad_study._steady_values``) from each body's ten-node residual,
    six-node face loads and the consistent rates of held faces. ``ValueError`` as the order 1 solve raises.
    ``path``, a dict, takes galerkin's ``solver_path`` of the solve (cad_document_v16.md section 28.4); ``version``, a
    dict, takes the solver's version under ``"solver_version"``, as ``solve_steady_heat3d_p2`` gives it. The iteration's
    preconditioner is the order 2 structure's (``preconditioner``): AMG where PyAMG is installed, else the diagonal."""
    from simcase import solve_steady_heat3d_p2
    from . import cad_study as study_runs
    mesh, heat = lifted.mesh, inputs["heat"]
    k = {b: heat["bodies"][b]["k"] for b in mesh.bodies}
    q = study_runs._sources(mesh, inputs, None)
    prescribed = {}
    for tag, kelvin in heat["fixed"].items():
        for node in lifted.face_nodes(mesh.exposed[tag]):
            prescribed[int(node)] = kelvin
    used = preconditioner()
    solution, solver_version = solve_steady_heat3d_p2(lifted.q if lifted.curved else mesh.galerkin, dict(sorted(prescribed.items())), k,
                                         heat_source_density=q if q.any() else None,
                                         inward_heat_flux=dict(heat["flux"]) or None,
                                         convection={t: tuple(v) for t, v in heat["convection"].items()} or None,
                                         preconditioner=used,
                                         before_factorization=heat_guard(lifted.nodes, lifted.tets, prescribed, used))
    if not np.array_equal(np.asarray(solution.quadratic_mesh.nodes), lifted.nodes):
        raise RuntimeError("the heat solve's ten-node mesh differs from the structure's")
    if path is not None:
        path.update(solution.solver_path)
    if version is not None:
        version["solver_version"] = solver_version
    T = np.asarray(solution.full_temperature, dtype=float)
    return T, steady_values(lifted, inputs, T, q)


class HeatUnsolved(Exception):
    """An order 2 steady heat system whose iteration was not accepted and whose factorization does not fit the
    memory limit (cad_document_v16.md section 28.3): ``refusal``, its CAD_HEAT ``unsolved`` answer. Not a
    ValueError, so that galerkin's own refusals of the solve do not take it."""

    def __init__(self, refusal):
        super().__init__(refusal["refused"])
        self.refusal = refusal


def heat_guard(nodes, tets, fixed, preconditioner="diagonal"):
    """galerkin's ``before_factorization`` for an order 2 steady heat on the ten-node mesh (``nodes``, ``tets``
    (T, 10), ``fixed`` {node: K}): before the factorization that follows an iteration that was not accepted, the
    check of section 15.4 for one unknown per node (``cad_fill.heat_check_p2``); a factorization that does not fit
    raises ``HeatUnsolved``, and nothing is factored. One that fits goes on as before, to the same bits.
    ``preconditioner`` is the iteration's, which the refusal names."""
    def before_factorization(free):
        from . import cad_fill
        check = cad_fill.heat_check_p2(len(nodes), tets, list(fixed))
        if not check["fits"]:
            raise HeatUnsolved(heat_unsolved_refusal(free, check, preconditioner))
    return before_factorization


def heat_unsolved_refusal(unknowns, check, preconditioner):
    """CAD_HEAT ``unsolved`` (cad_document_v16.md section 28.3): ``params`` ``{reason, unknowns, factor_mb,
    limit_mb, preconditioner, element_order, factor_check[, factor_check_reason]}``, in the order of CAD_STRUCTURE
    ``unsolved``; ``factor_mb`` the bound of ``check`` (``cad_fill.heat_check_p2``) rounded up."""
    from . import cad_limits
    need, limit, method = math.ceil(check["factor_mb"]), cad_limits.limit_mb(), check["method"]
    if method == "referee_capped":
        why = f"factoring it would need more than {need:,} MB, over the {limit:,} MB memory limit"
    elif method == "referee_failed":
        why = f"its factorization's size could not be counted within the {limit:,} MB memory limit"
    else:
        why = f"factoring it would need about {need:,} MB, over the {limit:,} MB memory limit"
    return dict(ok=False, code="CAD_HEAT", refused=f"The heat system of {unknowns:,} second-order unknowns was not "
                f"solved: its iteration ({preconditioner} preconditioner) was not accepted, and {why}. Use a larger "
                "mesh size or element order 1.",
                params=dict(reason="unsolved", unknowns=int(unknowns), factor_mb=need, limit_mb=limit,
                            preconditioner=preconditioner, element_order=2, factor_check=method,
                            **({"factor_check_reason": check["reason"]} if "reason" in check else {})))


def steady_values(lifted, inputs, T, q):
    """``cad_study._steady_values`` at order 2."""
    mesh, heat, nodes = lifted.mesh, inputs["heat"], lifted.nodes
    sides = {b: {t: lifted.lift(tri) for t, tri in mesh.sides.get(b, {}).items()} for b in mesh.bodies}
    outward, interfaces, per_body, generated, residuals = {}, {}, {}, {}, {}
    weights = np.repeat([-1 / 20, 1 / 5], [4, 6])          # ∫ N_a dV / V of the ten shape functions
    shapes = np.asarray(lifted.q.shape_volumes()) if lifted.curved else None
    for i, b in enumerate(mesh.bodies):
        mine = np.flatnonzero(mesh.regions == i)
        residual = np.zeros(len(nodes))
        conductivity = float(heat["bodies"][b]["k"])
        for first in range(0, len(mine), _CHUNK):
            s = mine[first:first + _CHUNK]
            tets, vol = lifted.tets[s], lifted.vol[s]
            if lifted.curved:
                grad, volume = lifted.points(s)
                gradient = np.einsum("ta,tqaj->tqj", T[tets], grad)
                np.add.at(residual, tets, conductivity * np.einsum("tq,tqaj,tqj->ta", volume, grad, gradient)
                          - q[s][:, None] * shapes[s])
                continue
            grad = _D @ lifted.grads[s, None]                                   # (t, q, 10, 3)
            gradient = np.einsum("ta,tqaj->tqj", T[tets], grad)
            local = conductivity * vol[:, None] * np.einsum("q,tqaj,tqj->ta", _WEIGHTS, grad, gradient)
            np.add.at(residual, tets, local - (q[s] * vol)[:, None] * weights)
        _natural(lifted, sides, b, heat, T, residual)
        residuals[b] = residual
        generated[b] = float((q[mine] * lifted.body_vol[mine]).sum())
        body_nodes = np.unique(lifted.tets[mine])
        per_body[b] = dict(generated_w=generated[b], volume_mm3=float(lifted.body_vol[mine].sum()) * 1e9,
                           minimum_k=float(T[body_nodes].min()), maximum_k=float(T[body_nodes].max()))
    into, contact_out = held_rates(nodes, sides, mesh.bodies, residuals, set(heat["fixed"]), set(heat["bonded"]),
                                   lifted.q if lifted.curved else None)
    for b in mesh.bodies:
        for tag, faces in sides[b].items():
            if tag in mesh.contact_tags:
                if tag.startswith(f"~{b}|"):
                    interfaces[tag] = float(contact_out[tag]) if tag in contact_out else 0.0
                continue
            if tag in into:
                rate = -float(into[tag])
            elif lifted.curved and tag in heat["flux"]:
                rate = -heat["flux"][tag] * float(lifted.q.face_shape_areas(faces).sum())
            elif lifted.curved and tag in heat["convection"]:
                h, ambient = heat["convection"][tag]
                rate = h * float((lifted.q.face_shape_areas(faces) * (T[faces] - ambient)).sum())
            elif tag in heat["flux"]:
                rate = -heat["flux"][tag] * float(_areas(nodes, faces).sum())
            elif tag in heat["convection"]:
                h, ambient = heat["convection"][tag]
                # ∫ T dA / A of a six-node face: the mean of its edge nodes (the corner functions integrate to 0)
                rate = h * float((_areas(nodes, faces) * (T[faces[:, 3:]].mean(axis=1) - ambient)).sum())
            else:
                rate = 0.0
            outward[tag] = outward.get(tag, 0.0) + rate
    return dict(outward_w={r: outward.get(r, 0.0) for r in heat["references"]},
                conditions_w={c: math.fsum(outward.get(f, 0.0) for f in faces) for c, faces in heat["conditions"].items()},
                interfaces={c["tag"]: dict(w=interfaces.get(c["tag"], 0.0) if c["state"] == "bonded" else 0.0,
                                           area_mm2=c["area_mm2"], state=c["state"]) for c in heat["contacts"]},
                bodies=per_body, balance_w=math.fsum(outward.values()) - math.fsum(generated.values()))
