# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Links, springs and pretension sections against closed forms, mesh convergence and refusals.

Criteria and thresholds were registered before the engine was written; docs/packages/galerkin/structural_connections3d.md
lists them with the measured values.
"""
import numpy as np
import pytest

from connections3d_reference import boxes, face_nodes, held, scaled
from galerkin import _connections3d, _spd_solve
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.quadratic_mesh3d import QuadraticMesh3D
from galerkin.structural_connections3d import (DistributingLink, PointSpring, PretensionSection, RigidLink,
                                               solve_connected_elasticity_3d)

LIMIT = 1e-9


# ------------------------------------------------------------------------------------------------ exact solutions

@pytest.mark.parametrize("kind", (RigidLink, DistributingLink))
@pytest.mark.parametrize("unit", (1e-9, 1., 1e3))
def test_beam_with_an_eccentric_force_and_a_moment_is_exact(kind, unit):
    # nu = 0: the clamped bar's solution is quadratic in x, so ten-node tetrahedra give it exactly
    length, width, young = 1., .2, 2e11
    mesh = QuadraticMesh3D.from_mesh(box_mesh(length * unit, width * unit, width * unit, 4, 2, 2))
    centre, position = np.array([length, width / 2, width / 2]), np.array([1.4, .15, .02])
    force, moment = np.array([1e5, 0., 0.]), np.array([0., 300., 200.])
    result = solve_connected_elasticity_3d(
        mesh, youngs_modulus=young, poisson_ratio=0., prescribed_displacement=held(mesh, "x0"),
        links={"end": kind("x1", position=position * unit)}, force={"end": force * unit ** 2},
        moment={"end": moment * unit ** 3})
    _, my, mz = moment + np.cross(position - centre, force)
    inertia = width ** 4 / 12
    turn = np.array([0., my, mz]) * length / (young * inertia)
    middle = np.array([force[0] * length / (young * width ** 2), mz * length ** 2 / (2 * young * inertia),
                       -my * length ** 2 / (2 * young * inertia)])
    expected = middle + np.cross(turn, position - centre)
    point = result.points["end"]
    assert np.max(np.abs(point.rotation - turn)) <= LIMIT * np.max(np.abs(turn))
    assert np.max(np.abs(point.displacement / unit - expected)) <= LIMIT * np.max(np.abs(expected))


def _joint(unit=1.):
    """A bolt (two halves) and a member side by side between two rigid plates."""
    return scaled(boxes(("lower", (0, 0, 0), (.1, .1, .3), (1, 1, 2)), ("upper", (0, 0, .3), (.1, .1, .2), (1, 1, 1)),
                        ("member", (.2, 0, 0), (.3, .1, .5), (2, 1, 3))), unit)


def _joint_options(unit=1.):
    lock = {}
    for end, z in (("bottom", 0.), ("top", .5)):
        lock[end] = RigidLink(("lower_z0", "member_z0") if end == "bottom" else ("upper_z1", "member_z1"),
                              position=np.array([.25, .05, z]) * unit)
    fixed = {("bottom", c): 0. for c in ("ux", "uy", "uz", "rx", "ry", "rz")}
    fixed.update({("top", c): 0. for c in ("ux", "uy", "rx", "ry", "rz")})
    return dict(youngs_modulus={"lower": 2e11, "upper": 2e11, "member": 7e10}, poisson_ratio=0., links=lock,
                prescribed_points=fixed)


@pytest.mark.parametrize("unit", (1e-9, 1., 1e3))
def test_preload_then_service_load_is_the_parallel_spring_joint(unit):
    mesh, options = _joint(unit), _joint_options(unit)
    bolt, member = 2e11 * .01 / .5 * unit, 7e10 * .03 / .5 * unit       # E A / L
    preload, service = 1e4 * unit ** 2, 6e3 * unit ** 2
    cut = ("lower_z1", "upper_z0")
    first = solve_connected_elasticity_3d(
        mesh, pretension_sections={"bolt": PretensionSection(cut, axial_force=preload)}, **options)
    state = first.pretension_sections["bolt"]
    assert state.axial_force == pytest.approx(preload, rel=LIMIT, abs=0)
    assert state.adjustment == pytest.approx(preload * (1 / bolt + 1 / member), rel=LIMIT, abs=0)
    second = solve_connected_elasticity_3d(
        mesh, pretension_sections={"bolt": PretensionSection(cut, adjustment=state.adjustment)},
        force={"top": (0., 0., service)}, **options)
    share = bolt / (bolt + member)
    assert second.pretension_sections["bolt"].axial_force == pytest.approx(preload + share * service, rel=LIMIT, abs=0)
    clamp = second.section_resultant(position=np.array([.3, .05, .25]) * unit, outward_normal=(0, 0, 1),
                                     regions="member").normal_force
    assert clamp == pytest.approx(-preload + (1 - share) * service, rel=LIMIT, abs=0)
    # a load that would lift the member off is still solved as joined, and shows as tension in it
    opened = solve_connected_elasticity_3d(
        mesh, pretension_sections={"bolt": PretensionSection(cut, adjustment=state.adjustment)},
        force={"top": (0., 0., 10 * service)}, **options)
    assert opened.section_resultant(position=np.array([.3, .05, .25]) * unit, outward_normal=(0, 0, 1),
                                    regions="member").normal_force > 0


def _curved(n, order):
    """A quarter ring; the loaded face ``y1`` is cylindrical."""
    box = box_mesh(1., 1., 1., n, n, n)
    radius, angle = 1 + box.nodes[:, 1], np.pi / 2 * box.nodes[:, 0]
    nodes = np.column_stack((radius * np.sin(angle), radius * np.cos(angle), box.nodes[:, 2]))
    tets, faces = box.tets, box.tagged_faces
    volume = np.linalg.det(nodes[tets[:, 1:]] - nodes[tets[:, :1]])
    if volume[0] < 0:
        nodes = nodes * [1., 1., -1.]
    mesh = Mesh3D(nodes, tets, tagged_faces=faces)
    return QuadraticMesh3D.from_mesh(mesh) if order == 2 else mesh


@pytest.mark.parametrize("order", (1, 2))
def test_distributing_link_is_a_linear_traction(order):
    mesh = _curved(3, order)
    options = dict(youngs_modulus=1., poisson_ratio=.3, prescribed_displacement=held(mesh, "x0"))
    position, force, moment = np.array([2., 3., -.4]), np.array([1., -.5, .3]), np.array([.2, .7, -.4])
    linked = solve_connected_elasticity_3d(mesh, links={"p": DistributingLink("y1", position=position)},
                                           force={"p": force}, moment={"p": moment}, **options)
    # the traction a + b x (x - c) with the same resultants, from its own quadrature of the faces
    corners = mesh.nodes[mesh.tagged_faces["y1"][:, :3]]
    area = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1) / 2
    centre = area @ corners.mean(axis=1) / area.sum()
    middles = (corners + np.roll(corners, 1, axis=1)) / 2 - centre          # exact for quadratics
    second = np.einsum("f,fai,faj->ij", area / 3, middles, middles)
    turn = np.linalg.solve(np.trace(second) * np.eye(3) - second, moment + np.cross(position - centre, force))
    loaded = solve_elasticity_3d(mesh, traction={
        "y1": lambda x, n: force / area.sum() + np.cross(turn, x - centre)}, **options)
    size = np.max(np.abs(loaded.displacement))
    assert np.max(np.abs(linked.displacement - loaded.displacement)) <= LIMIT * size


# ---------------------------------------------------------------------------------------------- mesh convergence

def _order(divisions, errors):
    return -np.polyfit(np.log(divisions), np.log(np.abs(errors)), 1)[0]


def _shell_mesh(n, inner=1., outer=2.):
    """Cube shell of n divisions a side around a cube of n / 2, mapped to concentric spheres."""
    box = box_mesh(4., 4., 4., 2 * n, 2 * n, 2 * n)
    x = box.nodes - 2.
    tets = box.tets[np.max(np.abs(x[box.tets].mean(axis=1)), axis=1) > 1]
    used, tets = np.unique(tets, return_inverse=True)
    x, tets = x[used], tets.reshape(-1, 4)
    level = np.max(np.abs(x), axis=1)
    nodes = x / np.linalg.norm(x, axis=1)[:, None] * (inner * (outer / inner) ** (level - 1))[:, None]
    faces = Mesh3D(nodes, tets).outward_boundary_faces()
    near = np.max(level[faces], axis=1) < 1.5
    return Mesh3D(nodes, tets, tagged_faces={"inner": faces[near], "outer": faces[~near]})


def _navier_l1(r, nu):
    """l = 1 solutions u = P(r) e_z + Q(r) z x and their tractions on a sphere, G = 1 (uniform, Kelvin, dipole, z^2)."""
    a, lam = -(3 - 2 * nu) / (4 - 6 * nu), 2 * nu / (1 - 2 * nu)
    p, q = np.array([1, (3 - 4 * nu) / r, r ** -3, a * r * r]), np.array([0, r ** -3, -3 * r ** -5, 1.])
    dp = np.array([0, -(3 - 4 * nu) / r ** 2, -3 * r ** -4, 2 * a * r])
    dq = np.array([0, -3 * r ** -4, 15 * r ** -6, 0.])
    divergence = dp / r + dq * r + 4 * q
    return p, q, dp + q * r, 2 * dq + 3 * q / r + dp / r ** 2 + lam * divergence / r


def _sphere_stiffness(kind, nu, inner=1., outer=2.):
    p, q, tz, tx = _navier_l1(inner, nu)
    far_p, far_q, *_ = _navier_l1(outer, nu)
    rows = [far_p, far_q * outer ** 2]
    if kind == "rotation":
        return 8 * np.pi * inner ** 3 * outer ** 3 / (outer ** 3 - inner ** 3)
    if kind == "rigid":
        c = np.linalg.solve(np.array([p, q * inner ** 2, *rows]), [1., 0, 0, 0])
        return 16 * np.pi * (1 - nu) * c[1]
    c = np.linalg.solve(np.array([tz, tx * inner ** 2, *rows]), [-1 / (4 * np.pi * inner ** 2), 0, 0, 0])
    return 1 / (p @ c + q @ c * inner ** 2 / 3)


def _sphere_errors(nu, divisions):
    """Relative stiffness errors of the rigid (force, moment) and the distributing (force) point."""
    errors = {"rigid": [], "rotation": [], "distributing": []}
    for n in divisions:
        mesh = _shell_mesh(n)
        fixed = held(mesh, "outer")
        for kind, link in (("rigid", RigidLink), ("distributing", DistributingLink)):
            point = solve_connected_elasticity_3d(
                mesh, youngs_modulus=2 * (1 + nu), poisson_ratio=nu, prescribed_displacement=fixed,
                links={"p": link("inner", position=(0., 0., 0.))}, force={"p": (0., 0., 1.)},
                moment={"p": (1., 0., 0.)}).points["p"]
            errors[kind].append(1 / point.displacement[2] / _sphere_stiffness(kind, nu) - 1)
            if kind == "rigid":
                errors["rotation"].append(1 / point.rotation[0] / _sphere_stiffness("rotation", nu) - 1)
    print("sphere", nu, errors, {k: _order(divisions, e) for k, e in errors.items()})
    return errors


def test_sphere_in_a_fixed_shell_converges():
    """H1 at nu = 0.3; the last mesh has 42,882 displacement components and is solved by the iteration."""
    divisions = (4, 8, 12)
    errors = _sphere_errors(.3, divisions)
    assert all(_order(divisions, e) >= 1.7 for e in errors.values())
    assert abs(errors["rigid"][-1]) <= 1e-2
    assert abs(errors["rotation"][-1]) <= 2.5e-2
    assert abs(errors["distributing"][-1]) <= 1.2e-2


def test_nearly_incompressible_sphere_order_is_registered_not_met():
    """H1 at nu = 0.45: registered, not met. The registered least order is 1.7 over 4, 8 and 12 divisions; measured 1.679
    for the rigid point and 1.627 for the distributing one (the rotation meets it, 1.809).

    This test holds the measured orders, not the criterion. The independent scikit-fem solution has the same errors on the
    same meshes (test_crosscheck_skfem_structural_connections3d.py on the coarsest): linear tetrahedra are not yet in
    their asymptotic range this close to incompressibility.
    """
    divisions = (4, 8, 12)
    errors = _sphere_errors(.45, divisions)
    assert _order(divisions, errors["rotation"]) >= 1.7
    assert _order(divisions, errors["rigid"]) == pytest.approx(1.679, abs=2e-3)
    assert _order(divisions, errors["distributing"]) == pytest.approx(1.627, abs=2e-3)


def _ring(n, order, inner=1., outer=2., thickness=.3):
    """A full ring cut at angle 0: the faces ``first`` (angle 2 pi) and ``second`` (angle 0) coincide."""
    around = 12 * n
    box = box_mesh(1., 1., thickness, n, around, 1)
    radius, turn = inner * (outer / inner) ** box.nodes[:, 0], 2 * np.pi * box.nodes[:, 1]
    turn[face_nodes(box, "y1")] = 0.
    nodes = np.column_stack((radius * np.cos(turn), radius * np.sin(turn), box.nodes[:, 2]))
    tags = {{"y1": "first", "y0": "second"}.get(tag, tag): faces for tag, faces in box.tagged_faces.items()}
    mesh = Mesh3D(nodes, box.tets, tagged_faces=tags)
    return QuadraticMesh3D.from_mesh(mesh) if order == 2 else mesh


@pytest.mark.parametrize("order, divisions, least, last", ((1, (2, 4, 8), 1.7, 7e-2), (2, (1, 2, 4), 3., 1e-3)))
def test_closing_the_gap_of_a_cut_ring_converges(order, divisions, least, last):
    """H2: Volterra's dislocation in plane strain (Timoshenko and Goodier), force per closed gap."""
    nu, errors = .3, []
    exact = .3 / (2 * np.pi * (1 - nu)) * (np.log(2.) - 3 / 5)              # G = 1
    for n in divisions:
        mesh = _ring(n, order)
        cut = set(face_nodes(mesh, "first").tolist())
        fixed = {key: 0. for tag in ("z0", "z1") for key in held(mesh, tag, (2,)) if key[0] not in cut}
        far = [int(np.argmin(np.linalg.norm(mesh.nodes - p, axis=1))) for p in ((-2., 0, 0), (-1., 0, 0))]
        fixed.update({(far[0], 0): 0., (far[0], 1): 0., (far[1], 1): 0.})
        state = solve_connected_elasticity_3d(
            mesh, youngs_modulus=2 * (1 + nu), poisson_ratio=nu, prescribed_displacement=fixed,
            pretension_sections={"cut": PretensionSection(("first", "second"), adjustment=1e-3)}
        ).pretension_sections["cut"]
        errors.append(state.axial_force / 1e-3 / exact - 1)
    print("ring", order, errors, _order(divisions, errors))
    assert _order(divisions, errors) >= least and abs(errors[-1]) <= last


# ------------------------------------------------------------------------------------------- rigid motion, iteration

def test_rigid_motion_of_an_assembly_makes_no_force():
    """Z1: two bodies, both links, a spring with offset ends, a locked section; moved by its rigid points alone."""
    mesh = boxes(("a", (0, 0, 0), (1., .4, .5), (3, 2, 2)), ("b", (1., 0, 0), (.8, .4, .5), (2, 2, 2)),
                 ("c", (2.5, .3, .1), (.6, .4, .3), (2, 1, 1)))
    shift, turn = np.array([.3, -.2, .5]), np.array([.02, -.01, .03])
    centre = np.array([-.3, .2, .1])
    values = np.concatenate((shift, turn))
    result = solve_connected_elasticity_3d(
        mesh, youngs_modulus=1., poisson_ratio=.3,
        links={"p": RigidLink("a_x0", position=centre), "q": DistributingLink("b_x1", position=(1.9, .5, 0.)),
               "r": DistributingLink("c_x0", position=(2.4, 0., .3))},
        prescribed_points={("p", c): v for c, v in zip(("ux", "uy", "uz", "rx", "ry", "rz"), values)},
        springs={"s": PointSpring("q", "r", translational_spring_stiffness=(1., 2., 3.),
                                  rotational_spring_stiffness=(.1, .2, .3), position=(2.2, 1., -.4))},
        pretension_sections={"cut": PretensionSection(("a_x1", "b_x0"), adjustment=0.)})
    expected = shift + np.cross(turn, mesh.nodes - centre)
    assert np.max(np.abs(result.displacement - expected)) <= LIMIT * np.max(np.abs(expected))
    size = np.max(np.abs(expected))                        # stiffness of order one
    for values in (result.residual_force, result.springs["s"].force, result.springs["s"].moment,
                   result.points["p"].reaction_force, result.points["p"].reaction_moment, result.stress):
        assert np.max(np.abs(values)) <= LIMIT * size


def _block(n, ratio=1., far=.5):
    """A clamped steel block with an eccentric point on springs whose stiffness is ``ratio`` of the block's."""
    mesh = box_mesh(.04, .02, .02, 2 * n, n, n)
    stiffness = ratio * 2e11 * .02
    return mesh, dict(
        youngs_modulus=2e11, poisson_ratio=.3, prescribed_displacement=held(mesh, "x0"),
        links={"p": RigidLink("x1", position=(.04 + far * .02, .016, .006))}, force={"p": (1e4, 3e3, -2e3)},
        moment={"p": (4., 8., -4.)},
        springs={"s": PointSpring("p", translational_spring_stiffness=stiffness * np.ones(3),
                                  rotational_spring_stiffness=stiffness * 4e-4 * np.ones(3))})


@pytest.mark.parametrize("far", (.5, 20.))
def test_iteration_and_factorization_agree(monkeypatch, far):
    """I1: 12,000 unknowns, the point half a face and twenty faces away."""
    mesh, options = _block(12, far=far)
    made = []
    factor = _connections3d._elasticity3d.factor_operator
    monkeypatch.setattr(_connections3d._elasticity3d, "factor_operator", lambda *a, **k: made.append(1) or factor(*a, **k))
    iterated = solve_connected_elasticity_3d(mesh, **options)
    assert not made
    monkeypatch.setattr(_spd_solve, "ITERATIVE_ABOVE", 10 ** 9)
    factored = solve_connected_elasticity_3d(mesh, **options)
    assert made
    for name in ("displacement", "rotation", "force", "moment"):
        a, b = getattr(iterated.points["p"], name), getattr(factored.points["p"], name)
        assert np.max(np.abs(a - b)) <= 1e-8 * np.max(np.abs(b))
    assert np.max(np.abs(iterated.displacement - factored.displacement)) <= 1e-8 * np.max(np.abs(factored.displacement))


def _extended_solution(system, load):
    """The solver's ``e`` and that of the same discrete problem in extended precision, with both stresses.

    The reference starts from the node coordinates: gradients, stresses and element forces are formed in extended
    precision, not from the assembled matrix, whose rounding alone spoils a body that moves much more than it deforms.
    """
    from scipy import sparse
    from scipy.sparse.linalg import splu
    long = np.longdouble
    raw = system.solve(load)
    t = system.transform
    matrix = (t.T @ system.operator @ t).tocsc()
    scale = 1 / np.sqrt(matrix.diagonal())
    factor = splu((sparse.diags(scale) @ matrix @ sparse.diags(scale)).tocsc())
    tets = system.mesh.tets
    x = system.mesh.nodes.astype(long)[tets]
    edges = x[:, 1:] - x[:, :1]
    normals = np.stack([np.cross(edges[:, 1], edges[:, 2]), np.cross(edges[:, 2], edges[:, 0]),
                        np.cross(edges[:, 0], edges[:, 1])], axis=1)
    six = np.einsum("ti,ti->t", edges[:, 0], normals[:, 0])
    gradients = normals / six[:, None, None]
    shear, lame = system.shear.astype(long)[:, None, None], system.lame.astype(long)[:, None, None]

    def state(e):
        u = e[:system.nodal].reshape(-1, 3)[tets]
        slope = np.einsum("tai,taj->tij", u[:, 1:] - u[:, :1], gradients)
        strain = (slope + slope.transpose(0, 2, 1)) / 2
        stress = 2 * shear * strain + lame * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        pull = np.einsum("tij,taj,t->tai", stress, gradients, six / 6)
        internal = np.zeros((len(system.mesh.nodes), 3), dtype=long)
        np.add.at(internal, tets[:, 1:], pull)
        np.add.at(internal, tets[:, 0], -pull.sum(axis=1))
        total = np.zeros(system.size, dtype=long)
        total[:system.nodal] = internal.ravel()
        for motion, stiffness, _ in system.springs:
            rows = motion.toarray().astype(long)
            total += rows.T @ (stiffness * (rows @ e))
        return stress, total
    # unknowns, not e, are refined, so that the ties hold to extended precision too
    dense = t.tocoo()

    def spread(y):
        e = (system.tie @ system.known).astype(long)
        np.add.at(e, dense.row, dense.data.astype(long) * y[dense.col])
        return e
    y = np.zeros(t.shape[1], dtype=long)
    for _ in range(12):
        balance = load.astype(long) - state(spread(y))[1]
        gathered = np.zeros(t.shape[1], dtype=long)
        np.add.at(gathered, dense.col, dense.data.astype(long) * balance[dense.row])
        y = y + scale * factor.solve((scale * gathered).astype(float))
    exact = spread(y)
    got = system.tie @ raw
    return got, exact, system.elastic(got)[1], state(exact)[0]


def _check_extreme_springs(n, powers, cases):
    from galerkin.structural_connections3d import connected_system
    refused = []
    for kind, clamped in cases:
        for power in powers:
            mesh, options = _block(n, ratio=10. ** power)
            options["links"] = {"p": kind("x1", position=options["links"]["p"].position)}
            if not clamped:
                options.update(prescribed_displacement={}, body_force_density=(1e7, 0., 1e7))
            system, loads = connected_system(mesh, prescribed_points=None, pretension_sections=None, bonded_interfaces=None,
                                    **options)
            try:
                got, exact, *stress = _extended_solution(system, system.load(*loads))
            except ValueError as refusal:
                assert "ill-conditioned" in str(refusal)
                refused.append((kind.__name__, clamped, power))
                continue
            motion, stiffness, _ = system.springs[0]
            for a, b in ((got[:system.nodal], exact[:system.nodal]), stress,
                         (stiffness * (motion @ got), stiffness * (motion @ exact))):
                error = np.max(np.abs(a - b)) / np.max(np.abs(b))
                assert error <= 1e-8, (kind.__name__, clamped, power, float(error))
    print("refused springs", n, refused)
    return refused


EVERY = [(kind, clamped) for kind in (RigidLink, DistributingLink) for clamped in (True, False)]


def test_extreme_springs_are_solved_or_refused():
    """S2, factored: springs 1e-8 to 1e8 times the block's stiffness; displacement, stress and spring force."""
    refused = _check_extreme_springs(4, range(-8, 9), EVERY)
    # a clamped body with a rigid point is solved at every ratio
    assert not any(name == "RigidLink" and clamped for name, clamped, _ in refused)
    # what is refused: a body hung on very soft springs, and very stiff springs on an averaged face
    assert all(power <= -5 and not clamped or power >= 7 and name == "DistributingLink"
               for name, clamped, power in refused)


def test_extreme_springs_with_the_iteration():
    assert not _check_extreme_springs(12, (-8, 8), [(RigidLink, True)])


@pytest.mark.slow
@pytest.mark.parametrize("kind, clamped", EVERY)
@pytest.mark.parametrize("powers", (range(-8, -3), range(-3, 3), range(3, 9)))
def test_extreme_springs_with_the_iteration_every_decade(kind, clamped, powers):
    _check_extreme_springs(12, powers, [(kind, clamped)])


# ---------------------------------------------------------------------------------------------------------- refusals

def _pair():
    return boxes(("a", (0, 0, 0), (1, 1, 1), (2, 2, 2)), ("b", (1, 0, 0), (1, 1, 1), (2, 2, 2)))


P = (2., .5, .5)
BOTH = PretensionSection(("a_x1", "b_x0"), adjustment=0.)


@pytest.mark.parametrize("options, message", (
    (dict(), "unconstrained rigid-body modes: 12 free"),
    (dict(fixed="a_x0"), "6 free"),
    (dict(fixed="a_x0", pretension_sections={"s": PretensionSection(("a_x1", "b_x0"), axial_force=1.)}), "1 free"),
    (dict(fixed="a_x0", links={"p": RigidLink("b_x1", position=P)}, prescribed_points={("p", "ux"): 0.}), "5 free"),
    (dict(fixed="a_x0", links={"p": RigidLink("b_x1", position=P)},
          springs={"g": PointSpring("p", translational_spring_stiffness=(1., 1., 1.))}), "3 free"),
    (dict(fixed="a_x0", links={"p": RigidLink("a_x1", position=P), "q": RigidLink("b_x1", position=P)},
          springs={"g": PointSpring("p", "q", translational_spring_stiffness=(1., 1., 0.),
                                    rotational_spring_stiffness=(1., 1., 1.))}), "1 free"),
))
def test_free_motions_are_counted_and_refused(options, message):
    mesh = _pair()
    fixed = options.pop("fixed", None)
    try:
        with pytest.raises(ValueError, match=message):
            solve_connected_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=.3,
                                          prescribed_displacement=held(mesh, fixed) if fixed else None, **options)
    finally:
        if fixed:
            options["fixed"] = fixed


@pytest.mark.parametrize("options, error, message", (
    (dict(links={"p": RigidLink("a_x1", position=P), "q": RigidLink("a_y1", position=P)}), ValueError, "tied once"),
    (dict(links={"p": RigidLink("a_x1", position=P)}, pretension_sections={"s": BOTH}), ValueError, "tied once"),
    (dict(pretension_sections={"s": BOTH}, bonded_interfaces=[("a_x1", "b_x0")]), ValueError, "overlaps"),
    (dict(links={"p": RigidLink("a_x0", position=P)}), ValueError, "rigid link moves"),
    (dict(links={"p": RigidLink("nothing", position=P)}), ValueError, "face tag"),
    (dict(links={"p": "a_x1"}), TypeError, "RigidLink or DistributingLink"),
    (dict(force={"p": (1., 0., 0.)}), ValueError, "not a link"),
    (dict(springs={"s": PointSpring("p", translational_spring_stiffness=(1., 1., 1.))}), ValueError, "not a link"),
    (dict(links={"p": DistributingLink("a_x1", position=P)}, prescribed_points={("p", "ux"): 0.}), ValueError,
     "cannot be prescribed"),
    (dict(links={"p": RigidLink("a_x1", position=P)}, prescribed_points={("p", "x"): 0.}), ValueError, "component"),
    (dict(pretension_sections={"s": PretensionSection(("a_x1", "b_x1"), adjustment=0.)}), ValueError, "matching"),
    (dict(bonded_interfaces="a_x1"), ValueError, "sequence of pairs"),
    (dict(links={"p": RigidLink("a_x1", position=P)}, force={"p": ("1 N", 0., 0.)}), TypeError, "SI numbers only"),
))
def test_refused_models(options, error, message):
    mesh = _pair()
    with pytest.raises(error, match=message):
        solve_connected_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=.3,
                                      prescribed_displacement=held(mesh, "a_x0"), **options)


def test_support_on_a_section_normal_or_on_both_sides_is_refused():
    mesh = _pair()
    fixed = held(mesh, "a_x0")
    first = int(face_nodes(mesh, "a_x1")[0])
    second = int(face_nodes(mesh, "b_x0")[0])
    for extra, message in (({(first, 0): 0.}, "along the normal"), ({(first, 1): 0., (second, 1): 0.}, "only one")):
        with pytest.raises(ValueError, match=message):
            solve_connected_elasticity_3d(mesh, youngs_modulus=1., poisson_ratio=.3, pretension_sections={"s": BOTH},
                                          prescribed_displacement={**fixed, **extra})


def test_a_curved_section_is_refused():
    mesh = boxes(("a", (0, 0, 0), (1, 1, 1), (2, 2, 2)), ("b", (1, 0, 0), (1, 1, 1), (2, 2, 2)))
    nodes = mesh.nodes.copy()
    nodes[:, 0] += .1 * nodes[:, 1] ** 2
    bent = Mesh3D(nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=mesh.tagged_faces)
    with pytest.raises(ValueError, match="planar"):
        solve_connected_elasticity_3d(bent, youngs_modulus=1., poisson_ratio=.3, pretension_sections={"s": BOTH},
                                      prescribed_displacement=held(bent, "a_x0"))


@pytest.mark.parametrize("make, message", (
    (lambda: PretensionSection(("a", "b")), "either"),
    (lambda: PretensionSection(("a", "b"), axial_force=1., adjustment=0.), "either"),
    (lambda: PretensionSection(("a", "b"), axial_force=-1.), "negative"),
    (lambda: PretensionSection("a", axial_force=1.), "two sides"),
    (lambda: PointSpring("p", translational_spring_stiffness=(-1., 0., 0.)), "negative"),
    (lambda: PointSpring("p", translational_spring_stiffness=(0., 0., 0.)), "positive stiffness"),
    (lambda: PointSpring("p", "p", translational_spring_stiffness=(1., 0., 0.)), "two different"),
    (lambda: PointSpring("p", translational_spring_stiffness=(1., 0., 0.), axes=2 * np.eye(3)), "rotation matrix"),
    (lambda: RigidLink((), position=P), "face tag"),
    (lambda: RigidLink("a", position=(0., 1.)), "three Cartesian"),
))
def test_refused_objects(make, message):
    with pytest.raises(ValueError, match=message):
        make()


def test_zero_preload_is_an_untightened_bolt():
    result = solve_connected_elasticity_3d(
        _joint(), pretension_sections={"bolt": PretensionSection(("lower_z1", "upper_z0"), axial_force=0.)},
        force={"top": (0., 0., 1e3)}, **_joint_options())
    assert abs(result.pretension_sections["bolt"].axial_force) <= LIMIT * 1e3
    assert np.max(np.abs(result.stress[_joint().regions == 0])) <= LIMIT * 1e3 / .01


def test_live_values_are_refused():
    jax = pytest.importorskip("jax")
    mesh = _pair()
    with jax.enable_x64(True), pytest.raises(TypeError):
        solve_connected_elasticity_3d(mesh, youngs_modulus=jax.numpy.asarray(1.), poisson_ratio=.3,
                                      prescribed_displacement=held(mesh, "a_x0"))


def test_the_bolted_joint_example_flags_the_load_that_opens_it():
    """S1: the solve is the same; reading the joint face tells the two loads apart, and the resultant alone does not."""
    import runpy
    from pathlib import Path
    example = Path(__file__).resolve().parents[2] / "examples" / "galerkin" / "bolted_joint_3d.py"
    adjustment, states = runpy.run_path(str(example))["main"]()
    assert adjustment > 0
    assert [opens for *_, opens in states] == [False, False, True]
    assert all(force < 0 for _, _, force, _, _ in states)
    for load, bolt, force, _, _ in states:                     # the bolt and the joint together carry the load
        assert abs(bolt + force - load) <= 1e-9 * bolt
