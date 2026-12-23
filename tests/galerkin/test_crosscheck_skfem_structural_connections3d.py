# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Connections of 3D solids against scikit-fem matrices with every constraint as a Lagrange multiplier.

Registered before the engine was written: same mesh, 1e-9 of the largest value of each kind (K1); force and moment balance
about two origins, link by link (B1); energy (B2); units of length and force (U1); over-tied models (S4).
"""
import numpy as np
import pytest

pytest.importorskip("skfem")

from connections3d_reference import Reference, boxes, held, scaled
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_connections3d import (DistributingLink, PointSpring, PretensionSection, RigidLink,
                                               solve_connected_elasticity_3d)

LIMIT = 1e-9
POISSON = 0.3
AXES = np.array([[2., 1., 2.], [-2., 2., 1.], [-1., -2., 2.]]) / 3
CASES = ("rigid", "distributing", "both", "spring", "section_force", "section_gap", "bonded", "overtied", "supported_faces",
         "one_way_spring")


def _model(case, order, unit=1., stress=1.):
    """The engine's arguments and the reference's description of one case. ``unit``: length, ``stress``: pressure."""
    young = {"a": 3. * stress, "b": 2. * stress}
    parts = [("a", (0, 0, 0), (1., .4, .5), (3, 2, 2))]
    if case in ("both", "spring"):
        parts.append(("b", (1.6, .1, -.1), (.8, .4, .3), (2, 2, 1)))
    if case.startswith("section") or case == "bonded":
        parts.append(("b", (1., 0, 0), (.8, .4, .5), (2, 2, 2)))
    if case == "overtied":
        parts = [("a", (0, 0, 0), (1., .4, .5), (1, 1, 1))]
    mesh = scaled(boxes(*parts), unit)
    if order == 2:
        mesh = QuadraticMesh3D.from_mesh(mesh)
    f, m = stress * unit ** 2 * 1e-3, stress * unit ** 3 * 1e-3
    spec = dict(prescribed_displacement=held(mesh, "a_x0"), links={}, prescribed_points={}, force={}, moment={},
                springs={}, pretension_sections={}, bonded_interfaces=[])
    place = lambda *x: unit * np.array(x)
    if case == "rigid":
        spec["links"] = {"p": RigidLink("a_x1", position=place(1.7, .5, -.2))}
        spec["force"], spec["moment"] = {"p": f * np.array([1., .3, -.5])}, {"p": m * np.array([.2, .4, -.3])}
    elif case == "distributing":
        # two faces that meet in an edge: the averaged surface is not planar
        spec["links"] = {"p": DistributingLink(("a_x1", "a_y1"), position=place(1.7, .5, -.2))}
        spec["force"], spec["moment"] = {"p": f * np.array([1., .3, -.5])}, {"p": m * np.array([.2, .4, -.3])}
    elif case == "supported_faces":
        # some nodes of the averaged faces are supports: part of the load goes straight into them
        spec["prescribed_displacement"].update({key: .001 * unit * (key[1] - 1) for key in held(mesh, "a_z0")})
        spec["links"] = {"p": DistributingLink(("a_x1", "a_y1"), position=place(1.7, .5, -.2))}
        spec["force"], spec["moment"] = {"p": f * np.array([1., .3, -.5])}, {"p": m * np.array([.2, .4, -.3])}
    elif case == "one_way_spring":
        # zero stiffness in two directions: allowed, because the block itself is held
        spec["links"] = {"p": RigidLink("a_x1", position=place(1.7, .5, -.2))}
        spec["springs"] = {"s": PointSpring("p", translational_spring_stiffness=stress * unit * np.array([0., .7, 0.]),
                                            axes=AXES)}
        spec["force"] = {"p": f * np.array([1., .3, -.5])}
    elif case in ("both", "spring"):
        # body b hangs on body a: its points are held by springs only
        spec["links"] = {"p": DistributingLink("a_x1", position=place(1.2, .3, .1)),
                         "q": RigidLink("b_x0", position=place(1.5, .1, .2)),
                         "r": DistributingLink("b_x1", position=place(2.6, .2, .1))}
        stiff = stress * unit * np.array([.3, .2, .5])
        turn = stress * unit ** 3 * np.array([.04, .02, .03])
        spec["springs"] = {"s": PointSpring("p", "q", translational_spring_stiffness=stiff,
                                            rotational_spring_stiffness=turn, position=place(1.4, .4, -.1), axes=AXES)}
        if case == "spring":
            spec["springs"]["ground"] = PointSpring("r", translational_spring_stiffness=stiff[::-1])
            spec["springs"]["far"] = PointSpring("p", "r", translational_spring_stiffness=.1 * stiff)
        spec["force"], spec["moment"] = {"r": f * np.array([.2, 1., -.6])}, {"q": m * np.array([.3, -.4, .2])}
        spec["body_force_density"] = stress / unit * 1e-3 * np.array([.1, -.2, .4])
    elif case.startswith("section"):
        spec["links"] = {"p": RigidLink("b_x1", position=place(1.9, .1, .3))}
        given = dict(axial_force=2 * f) if case == "section_force" else dict(adjustment=.01 * unit)
        spec["pretension_sections"] = {"bolt": PretensionSection(("a_x1", "b_x0"), **given)}
        spec["prescribed_points"] = {("p", c): 0. for c in ("ux", "uy", "uz", "rx", "ry", "rz")}
        spec["traction"] = {"b_z1": stress * 1e-3 * np.array([.4, .2, -1.])}
        if case == "section_gap":
            spec["prescribed_points"] = {("p", "ux"): .002 * unit, ("p", "ry"): -.003, ("p", "rz"): 0.}
            spec["force"] = {"p": f * np.array([0., .7, .1])}
    elif case == "bonded":
        spec["bonded_interfaces"] = [("a_x1", "b_x0")]
        spec["links"] = {"p": RigidLink("b_x1", position=place(2., .1, .3))}
        spec["prescribed_points"] = {("p", "uy"): .01 * unit, ("p", "rx"): .02}
        spec["force"] = {"p": f * np.array([1., 0., .4])}
    else:                       # overtied: together the two links hold every node of every element
        spec["links"] = {"p": RigidLink("a_x0", position=place(0., .1, 0.)),
                         "q": RigidLink("a_x1", position=place(1.2, 0., 0.))}
        spec["prescribed_displacement"] = {}
        spec["prescribed_points"] = {("p", c): 0. for c in ("ux", "uy", "uz", "rx", "ry", "rz")}
        spec["force"], spec["moment"] = {"q": f * np.array([1., .3, -.5])}, {"q": m * np.array([.2, .4, -.3])}
    return mesh, dict(youngs_modulus={r: young[r] for r in [p[0] for p in parts]}, poisson_ratio=POISSON, **spec)


def _reference(mesh, spec, order):
    kind = {RigidLink: "rigid", DistributingLink: "distributing"}
    ref = Reference(mesh, order=order, young=spec["youngs_modulus"], poisson=POISSON,
                    points={n: (kind[type(l)], l.faces, l.position) for n, l in spec["links"].items()})
    ref.support(spec["prescribed_displacement"])
    names = ("ux", "uy", "uz", "rx", "ry", "rz")
    for (name, component), value in spec["prescribed_points"].items():
        ref.hold(name, names.index(component), value)
    for pair in spec["bonded_interfaces"]:
        ref.bond(*pair)
    load = {}
    for name, section in spec["pretension_sections"].items():
        ref.section(*section.faces, (1., 0., 0.), section.adjustment)
        if section.axial_force is not None:
            load[ref.sections[-1]] = section.axial_force
    for name, spring in spec["springs"].items():
        first = spec["links"][spring.first].position
        middle = first if spring.second is None else (first + spec["links"][spring.second].position) / 2
        ref.spring(name, spring.first, spring.second, middle if spring.position is None else spring.position,
                   np.concatenate((spring.translational_spring_stiffness, spring.rotational_spring_stiffness)),
                   spring.axes)
    for key, shift in (("force", 0), ("moment", 3)):
        for name, vector in spec[key].items():
            for axis in range(3):
                load[int(ref.point(name)[shift + axis])] = vector[axis]
    return ref, load


def _close(a, b, scale=None):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    size = np.max(np.abs(b)) if scale is None else scale
    return np.max(np.abs(a - b)) <= LIMIT * size


def _check_balance(mesh, spec, result, length):
    """B1: the whole model and every link, about two origins."""
    points = result.points
    forces = [(mesh.nodes, result.applied_force), (mesh.nodes, result.reaction_force)]
    couples = []
    for name, link in spec["links"].items():
        p = points[name]
        forces += [(link.position[None], p.applied_force[None]), (link.position[None], p.reaction_force[None])]
        couples += [p.applied_moment, p.reaction_moment]
        # what the link passes on is what its point receives
        got_force, got_moment = p.applied_force + p.reaction_force, p.applied_moment + p.reaction_moment
        for spring_name, spring in spec["springs"].items():
            for end, sign in ((spring.first, 1.), (spring.second, -1.)):
                if end == name:
                    s = result.springs[spring_name]
                    at = spring.position
                    if at is None:
                        at = link.position if spring.second is None else (
                            spec["links"][spring.first].position + spec["links"][spring.second].position) / 2
                    got_force = got_force + sign * s.force
                    got_moment = got_moment + sign * (s.moment + np.cross(at - link.position, s.force))
        scale = max(np.max(np.abs(f)) for _, f in forces)
        scale = max(scale, np.max(np.abs(p.force)))
        assert np.max(np.abs(got_force - p.force)) <= LIMIT * scale
        assert np.max(np.abs(got_moment - p.moment)) <= LIMIT * scale * length
    for name, spring in spec["springs"].items():
        if spring.second is None:
            forces.append((spec["links"][spring.first].position[None], result.springs[name].force[None]))
            couples.append(result.springs[name].moment)
    scale = max(np.max(np.abs(f)) for _, f in forces)
    for origin in (np.zeros(3), length * np.array([3., -2., 1.])):
        total = sum(f.sum(axis=0) for _, f in forces)
        moment = sum(np.cross(x - origin, f).sum(axis=0) for x, f in forces) + sum(couples, np.zeros(3))
        assert np.max(np.abs(total)) <= LIMIT * scale
        assert np.max(np.abs(moment)) <= LIMIT * scale * length


@pytest.mark.parametrize("order", (1, 2))
@pytest.mark.parametrize("case", CASES)
def test_same_answer_as_multipliers_and_balance(case, order):
    mesh, spec = _model(case, order)
    result = solve_connected_elasticity_3d(mesh, **spec)
    ref, load = _reference(mesh, spec, order)
    nodal = np.zeros(ref.total)
    np.add.at(nodal, ref.dofs, result.applied_force)          # body and surface loads are the elasticity engine's
    for unknown, value in enumerate(nodal):
        if value:
            load[unknown] = load.get(unknown, 0.) + value
    x = ref.solve(load)
    assert _close(result.displacement, ref.nodal(x))
    motion = np.array([x[ref.point(name)] for name in ref.names])
    for i, name in enumerate(ref.names):
        assert _close(result.points[name].displacement, motion[i, :3], np.max(np.abs(motion[:, :3])))
        assert _close(result.points[name].rotation, motion[i, 3:], np.max(np.abs(motion[:, 3:])))
    internal = (ref.K @ x[:ref.count] - nodal[:ref.count])
    residual = internal[ref.dofs]
    assert _close(result.residual_force, residual)
    assert _close(result.reaction_force + result.bond_force, residual)
    for gap, (name, state) in zip(ref.sections, result.pretension_sections.items()):
        assert _close(state.adjustment, x[gap], abs(x[gap]))
        cut = np.unique(mesh.tagged_faces[spec["pretension_sections"][name].faces[0]])
        assert abs(state.axial_force - residual[cut, 0].sum()) <= LIMIT * np.max(np.abs(residual))
    for name, (row, stiffness, axes) in ref.spring_rows.items():
        given = -np.kron(np.eye(2), axes).T @ (stiffness * (row @ x[:ref.total]))
        assert _close(np.concatenate((result.springs[name].force, result.springs[name].moment)), given)
    _check_balance(mesh, spec, result, 3.)
    # B2: work of the loads and supports against strain and spring energy
    energy = x[:ref.count] @ (ref.K @ x[:ref.count]) + x[:ref.total] @ (ref.spring_matrix @ x[:ref.total])
    work = np.sum((result.applied_force + result.reaction_force) * result.displacement)
    for p in result.points.values():
        work += (p.applied_force + p.reaction_force) @ p.displacement + (p.applied_moment + p.reaction_moment) @ p.rotation
    work += sum(s.axial_force * s.adjustment for s in result.pretension_sections.values())
    assert abs(work - energy) <= LIMIT * abs(energy)


@pytest.mark.parametrize("order", (1, 2))
def test_preload_then_locked_service_load_is_the_same_as_multipliers(order):
    """X2 with Poisson's ratio and a three-dimensional load: tighten, lock, then load (added after an outside review)."""
    mesh, spec = _model("section_force", order)
    traction = spec.pop("traction")
    ref, load = _reference(mesh, spec, order)
    gap = ref.solve(load)[ref.sections[0]]
    first = solve_connected_elasticity_3d(mesh, **spec).pretension_sections["bolt"]
    assert abs(first.adjustment - gap) <= LIMIT * abs(gap)
    faces = spec["pretension_sections"]["bolt"].faces
    spec["pretension_sections"] = {"bolt": PretensionSection(faces, adjustment=first.adjustment)}
    second = solve_connected_elasticity_3d(mesh, traction=traction, **spec)
    locked, load = _reference(mesh, {**spec, "pretension_sections": {"bolt": PretensionSection(faces, adjustment=gap)}},
                              order)
    nodal = np.zeros(locked.total)
    np.add.at(nodal, locked.dofs, second.applied_force)
    load.update({int(i): nodal[i] for i in np.flatnonzero(nodal)})
    x = locked.solve(load)
    assert _close(second.displacement, locked.nodal(x))
    residual = (locked.K @ x[:locked.count] - nodal[:locked.count])[locked.dofs]
    force = residual[np.unique(mesh.tagged_faces[faces[0]]), 0].sum()
    assert abs(second.pretension_sections["bolt"].axial_force - force) <= LIMIT * np.max(np.abs(residual))
    assert abs(force - first.axial_force) > 1e-3 * first.axial_force          # the service load changes the bolt force


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("unit, stress", ((1e-9, 1.), (1e-6, 1e11), (1e-3, 1e11), (1e3, 1e11), (1., 1e-9), (1., 1e3)))
def test_units_do_not_change_the_answer(case, unit, stress):
    plain = solve_connected_elasticity_3d(_model(case, 1)[0], **_model(case, 1)[1])
    mesh, spec = _model(case, 1, unit, stress)
    result = solve_connected_elasticity_3d(mesh, **spec)
    force = stress * unit ** 2
    assert _close(result.displacement / unit, plain.displacement)
    assert _close(result.reaction_force / force, plain.reaction_force, np.max(np.abs(plain.residual_force)))
    for name, p in plain.points.items():
        q = result.points[name]
        assert _close(q.displacement / unit, p.displacement, np.max(np.abs(plain.displacement)))
        assert _close(q.rotation, p.rotation, np.max(np.abs(plain.displacement)))
        scale = np.max(np.abs(plain.residual_force))
        assert _close(q.force / force, p.force, scale)
        assert _close(q.moment / force / unit, p.moment, 3 * scale)
    for name, state in plain.pretension_sections.items():
        other = result.pretension_sections[name]
        assert _close(other.adjustment / unit, state.adjustment)
        assert _close(other.axial_force / force, state.axial_force)


@pytest.mark.parametrize("nu", (.3, .45))
@pytest.mark.parametrize("kind", ("rigid", "distributing"))
def test_sphere_of_the_convergence_study_is_the_same_without_the_engine(nu, kind):
    """The coarsest mesh of H1, also where its order criterion is registered, not met: the discrete answers agree."""
    from test_structural_connections3d import _shell_mesh
    plain = _shell_mesh(4)
    mesh = type(plain)(plain.nodes, plain.tets, regions=np.zeros(len(plain.tets), dtype=int), region_names=["shell"],
                       tagged_faces=plain.tagged_faces)
    link = {"rigid": RigidLink, "distributing": DistributingLink}[kind]("inner", position=(0., 0., 0.))
    point = solve_connected_elasticity_3d(
        mesh, youngs_modulus=2 * (1 + nu), poisson_ratio=nu, prescribed_displacement=held(mesh, "outer"),
        links={"p": link}, force={"p": (0., 0., 1.)}, moment={"p": (1., 0., 0.)}).points["p"]
    ref = Reference(mesh, order=1, young={"shell": 2 * (1 + nu)}, poisson=nu,
                    points={"p": (kind, ("inner",), (0., 0., 0.))})
    ref.support(held(mesh, "outer"))
    x = ref.solve({int(ref.point("p")[2]): 1., int(ref.point("p")[3]): 1.})[ref.point("p")]
    assert _close(point.displacement, x[:3])
    assert _close(point.rotation, x[3:])
