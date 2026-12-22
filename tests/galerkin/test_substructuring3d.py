# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Craig-Bampton parts and their assembly against the closed-form rod, geometry and refusals."""
import numpy as np
import pytest
from scipy.linalg import eigh

from galerkin.mesh3d import Mesh3D, box_mesh
from galerkin.structural_modes3d import solve_structural_modes_3d
from galerkin.substructuring3d import reduce_substructure_3d, solve_assembled_modes_3d

ALUMINIUM = dict(youngs_modulus=70e9, poisson_ratio=.33, mass_density=2700.)
STEEL = dict(youngs_modulus=200e9, poisson_ratio=.29, mass_density=7850.)
JOINT = [((0, "joint"), (1, "joint"))]


def clamp(nodes, axes=range(3)):
    return {(int(node), axis): 0. for node in nodes for axis in axes}


def moved(mesh, offset):
    return Mesh3D(mesh.nodes + np.asarray(offset), mesh.tets, tagged_faces=mesh.tagged_faces)


def blocks(n=1):
    return box_mesh(.10, .04, .02, 5*n, 2*n, n), moved(box_mesh(.06, .04, .02, 3*n, 2*n, n), [.10, 0, 0])


def rod_pencil(lengths, young, density, count, clamped):
    """Exact Craig-Bampton frequencies (Hz) of a uniform 1D rod in two parts, unit section.

    Static shapes 1 - x/l and x/l, modes sqrt(2/(rho l)) sin(n pi x/l) at n c/(2 l), all inner
    products in closed form, so the truncation error is part of the reference.
    """
    size = 3 + 2*count
    k, m = np.zeros((size, size)), np.eye(size)
    m[:3, :3] = 0
    n = np.arange(1, count + 1)
    for part, l in enumerate(lengths):
        b, q = np.arange(part, part + 2), np.arange(3 + part*count, 3 + (part + 1)*count)
        k[np.ix_(b, b)] += young/l * np.array([[1, -1], [-1, 1]])
        m[np.ix_(b, b)] += density*l/6 * np.array([[2, 1], [1, 2]])
        coupling = np.sqrt(2*density*l)/(n*np.pi) * np.array([np.ones(count), (-1.)**(n + 1)])
        m[np.ix_(b, q)], m[np.ix_(q, b)] = coupling, coupling.T
        k[q, q] = (n*np.pi/l)**2 * young/density
    s = slice(int(clamped), None)
    return np.sqrt(np.abs(eigh(k[s, s], m[s, s], eigvals_only=True)))/(2*np.pi)


@pytest.mark.parametrize("clamped", [False, True])
def test_rod_converges_to_the_truncated_closed_form(clamped):
    young, density = 70e9, 2700.
    exact = rod_pencil((.06, .04), young, density, 4, clamped)[0 if clamped else 1:][:3]
    errors = []
    for n in (10, 20, 40):
        parts = []
        for length, start, divisions in ((.06, 0., 6*n//10), (.04, .06, 4*n//10)):
            mesh = moved(box_mesh(length, .005, .005, divisions, 2, 2), [start, 0, 0])
            held = clamp(range(mesh.num_nodes), (1, 2))
            if clamped and not start:
                held |= clamp(mesh.boundary["x0"])
            ends = {"joint": mesh.boundary["x0" if start else "x1"], "end": mesh.boundary["x1" if start else "x0"]}
            parts.append(reduce_substructure_3d(mesh, youngs_modulus=young, poisson_ratio=0., mass_density=density,
                                                interface_nodes=ends, prescribed_displacement=held, mode_count=4))
        modes = solve_assembled_modes_3d(parts, connections=JOINT, mode_count=3)
        assert modes.rigid_mode_count == (0 if clamped else 1)
        errors.append(np.abs(modes.frequency[modes.rigid_mode_count:]/exact - 1))
    order = -np.polyfit(np.log([10, 20, 40]), np.log(errors), 1)[0]
    assert np.all((order > 1.8) & (order < 2.2)), (order, errors)
    assert np.all(errors[-1] <= 1e-2), errors


def two_parts(first, second, count=3, **supports):
    a, b = blocks()
    return [reduce_substructure_3d(a, **ALUMINIUM, interface_nodes=first, mode_count=count, **supports),
            reduce_substructure_3d(b, **STEEL, interface_nodes=second, mode_count=count)]


def test_zero_energy_modes_are_counted_from_the_geometry():
    a, b = blocks()
    faces = {"joint": a.boundary["x1"]}, {"joint": b.boundary["x0"]}
    free = solve_assembled_modes_3d(two_parts(*faces), connections=JOINT, mode_count=2)
    held = solve_assembled_modes_3d(two_parts(*faces, prescribed_displacement=clamp(a.boundary["x0"])),
                                    connections=JOINT, mode_count=2)
    # A face held along its normal leaves two translations and one rotation.
    roller = solve_assembled_modes_3d(two_parts(*faces, prescribed_displacement=clamp(a.boundary["x0"], (0,))),
                                      connections=JOINT, mode_count=2)
    apart = solve_assembled_modes_3d(two_parts(*faces), connections=[], mode_count=2)
    # Blocks that touch along one edge turn about it. The unconnected end faces make each part reducible.
    lifted = moved(b, [0, 0, .02])
    top = a.boundary["x1"][a.nodes[a.boundary["x1"], 2] > .019]
    low = lifted.boundary["x0"][lifted.nodes[lifted.boundary["x0"], 2] < .021]
    edge = [reduce_substructure_3d(a, **ALUMINIUM, mode_count=3,
                                   interface_nodes={"joint": top, "end": a.boundary["x0"]}),
            reduce_substructure_3d(lifted, **STEEL, mode_count=3,
                                   interface_nodes={"joint": low, "end": lifted.boundary["x1"]})]
    hinge = solve_assembled_modes_3d(edge, connections=JOINT, mode_count=2)
    for modes, count in ((free, 6), (held, 0), (roller, 3), (hinge, 7), (apart, 12)):
        assert modes.rigid_mode_count == count
        assert np.all(modes.frequency[:count] == 0) and np.all(modes.frequency[count:] > 100.)
        assert modes.frequency.shape == (count + 2,)
        assert np.max(modes.relative_residual) < 1e-9
    # Along the hinge both sides move together, also in the turning mode.
    a_side, b_side = (field[:, part.interface_nodes["joint"]] for field, part in
                      zip(hinge.mass_normalized_displacement, edge))
    np.testing.assert_allclose(a_side, b_side, atol=1e-12*np.abs(a_side).max())


def test_every_mode_kept_equals_the_full_solid():
    block = box_mesh(.16, .04, .02, 8, 2, 1)
    region = (block.nodes[block.tets, 0].mean(axis=1) > .10).astype(int)
    whole = Mesh3D(block.nodes, block.tets, regions=region, region_names=["a", "b"], tagged_faces=block.tagged_faces)
    a, b = blocks()
    parts = [reduce_substructure_3d(mesh, **material, interface_nodes={"joint": mesh.boundary[face]},
                                    prescribed_displacement=held, mode_count=count)
             for mesh, material, face, held, count in (
                 (a, ALUMINIUM, "x1", clamp(a.boundary["x0"]), 3*a.num_nodes - 36),
                 (b, STEEL, "x0", None, 3*b.num_nodes - 18))]
    ours = solve_assembled_modes_3d(parts, connections=JOINT, mode_count=12)
    full = solve_structural_modes_3d(whole, **{name: {"a": ALUMINIUM[name], "b": STEEL[name]} for name in STEEL},
                                     mode_count=12, prescribed_displacement=clamp(whole.boundary["x0"]))
    assert ours.retained_frequency_limit == np.inf
    np.testing.assert_allclose(ours.frequency, full.frequency, rtol=1e-9)


QUARTER = np.array([[0., -1, 0], [1, 0, 0], [0, 0, 1]])


def frame_parts(count):
    base, arm = box_mesh(.06, .06, .02, 6, 6, 2), box_mesh(.09, .02, .02, 9, 2, 2)

    def under(points):
        return np.array([np.argmin(np.linalg.norm(base.nodes - p, axis=1)) for p in points])
    root = arm.nodes[arm.boundary["x0"]]
    sides = {"east": under(root + [.06, .02, 0]), "north": under(root @ QUARTER.T + [.04, .06, 0])}
    return (arm, reduce_substructure_3d(base, **STEEL, interface_nodes=sides, mode_count=count),
            reduce_substructure_3d(arm, **ALUMINIUM, interface_nodes={"root": arm.boundary["x0"]}, mode_count=count))


FRAME = [((0, "east"), (1, "root")), ((0, "north"), (2, "root"))]


def test_one_reduced_part_placed_twice_and_a_general_rotation():
    arm, base, reduced = frame_parts(10)
    places = [None, (np.eye(3), [.06, .02, 0]), (QUARTER, [.04, .06, 0])]
    ours = solve_assembled_modes_3d([base, reduced, reduced], connections=FRAME, placements=places, mode_count=12)
    in_place = [reduce_substructure_3d(Mesh3D(arm.nodes @ r.T + t, arm.tets), **ALUMINIUM, mode_count=10,
                                       interface_nodes=reduced.interface_nodes) for r, t in places[1:]]
    reference = solve_assembled_modes_3d([base, *in_place], connections=FRAME, mode_count=12)
    assert ours.rigid_mode_count == 6
    np.testing.assert_allclose(ours.frequency[6:], reference.frequency[6:], rtol=1e-9)
    # Turn everything by 37 degrees about (1, 2, 3) and move it.
    x, y, z = np.array([1., 2., 3.])/np.sqrt(14)
    skew = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    angle = np.deg2rad(37)
    turn = np.eye(3) + np.sin(angle)*skew + (1 - np.cos(angle))*skew @ skew
    shift = np.array([.3, -.2, .5])
    turned = solve_assembled_modes_3d(
        [base, reduced, reduced], connections=FRAME, mode_count=12,
        placements=[(turn, shift)] + [(turn @ r, turn @ np.asarray(t) + shift) for r, t in places[1:]])
    np.testing.assert_allclose(turned.frequency[6:], ours.frequency[6:], rtol=1e-9)
    for before, after in zip(ours.mass_normalized_displacement, turned.mass_normalized_displacement):
        first, second = before[6] @ turn.T, after[6]
        np.testing.assert_allclose(second*np.sign(np.sum(first*second)), first, atol=1e-6*np.abs(first).max())


def test_supports_turn_with_a_rotated_part():
    a, _ = blocks()
    part = reduce_substructure_3d(a, **ALUMINIUM, interface_nodes={"tip": a.boundary["x1"]}, mode_count=5,
                                  prescribed_displacement=clamp(a.boundary["x0"], (0,)))
    straight = solve_assembled_modes_3d([part], connections=[], mode_count=4)
    c, s = np.cos(.6), np.sin(.6)
    turned = solve_assembled_modes_3d([part], connections=[], mode_count=4,
                                      placements=[([[c, -s, 0], [s, c, 0], [0, 0, 1]], [1., 2., 3.])])
    assert straight.rigid_mode_count == turned.rigid_mode_count == 3
    np.testing.assert_allclose(turned.frequency, straight.frequency, rtol=1e-9)


def test_an_interface_through_the_middle_keeps_repeated_modes():
    mesh = box_mesh(.12, .02, .01, 12, 2, 1)
    middle = np.flatnonzero(np.abs(mesh.nodes[:, 0] - .06) < 1e-9)
    both = reduce_substructure_3d(mesh, **ALUMINIUM, interface_nodes={"middle": middle}, mode_count=6)
    half = box_mesh(.06, .02, .01, 6, 2, 1)
    one = reduce_substructure_3d(half, **ALUMINIUM, interface_nodes={"end": half.boundary["x0"]}, mode_count=3)
    np.testing.assert_allclose(both.fixed_interface_frequency, np.repeat(one.fixed_interface_frequency, 2), rtol=1e-9)


def test_repeatable_signs_units_and_limits():
    a, _ = blocks()
    kw = dict(**ALUMINIUM, interface_nodes={"joint": a.boundary["x1"]}, mode_count=4)
    one, two = reduce_substructure_3d(a, **kw), reduce_substructure_3d(a, **kw)
    assert np.array_equal(one.fixed_interface_modes, two.fixed_interface_modes)
    peak = one.fixed_interface_modes.reshape(-1, 4)
    assert np.all(peak.max(axis=0) >= (1 - 1e-6)*np.abs(peak).max(axis=0))
    assert one.retained_frequency_limit == one.fixed_interface_frequency[-1]
    assert reduce_substructure_3d(a, **(kw | dict(mode_count=0))).retained_frequency_limit == 0
    assert one.units["interface_stiffness"] == "N/m" and one.units["modal_coupling"] == "kg^(1/2)"
    modes = solve_assembled_modes_3d([one], connections=[], mode_count=2)
    assert modes.units["frequency"] == "Hz" and len(modes.mass_normalized_displacement) == 1


@pytest.mark.parametrize("override, error, message", [
    ({"interface_nodes": {}}, ValueError, "interface names"),
    ({"interface_nodes": {"joint": [0, 0, 1]}}, ValueError, "repeats"),
    ({"interface_nodes": {"joint": [0, 1, 999]}}, ValueError, "out of range"),
    ({"interface_nodes": {"joint": [0]}}, ValueError, "rigid-body motion"),
    ({"interface_nodes": {"joint": "line"}}, ValueError, "rigid-body motion"),
    ({"mode_count": -1}, ValueError, "nonnegative integer"),
    ({"mode_count": True}, ValueError, "nonnegative integer"),
    ({"mode_count": 10**6}, ValueError, "free interior components"),
    ({"prescribed_displacement": {(0, 0): 1e-3}}, ValueError, "zero prescribed displacement"),
    ({"youngs_modulus": "70 GPa"}, TypeError, "SI numbers only"),
])
def test_reduction_refusals(override, error, message):
    a, _ = blocks()
    if override.get("interface_nodes") == {"joint": "line"}:
        # All nodes of one edge of the end face, on one straight line.
        end = a.boundary["x1"]
        override = {"interface_nodes": {"joint": end[a.nodes[end, 2] < 1e-9]}}
        assert len(override["interface_nodes"]["joint"]) == 3
    kw = dict(**ALUMINIUM, interface_nodes={"joint": a.boundary["x1"]}, mode_count=2)
    with pytest.raises(error, match=message):
        reduce_substructure_3d(a, **(kw | override))


def test_assembly_refusals():
    a, b = blocks()
    parts = two_parts({"joint": a.boundary["x1"], "part": a.boundary["x1"][:-1]}, {"joint": b.boundary["x0"]})
    kw = dict(connections=JOINT, mode_count=1)
    mirror = np.diag([1., 1., -1.])
    for change, message in (
            ({"connections": [((0, "part"), (1, "joint"))]}, "do not match"),
            ({"placements": [None, (np.eye(3), [1e-6, 0, 0])]}, "do not match"),
            ({"connections": [((0, "none"), (1, "joint"))]}, "no interface 'none'"),
            ({"connections": [((0, "joint"), (2, "joint"))]}, "parts 0 to 1"),
            ({"connections": [((0, "joint"), (0, "joint"))]}, "two different parts"),
            ({"connections": [(0, "joint")]}, "connections must list"),
            ({"placements": [None]}, "one entry per part"),
            ({"placements": [None, (mirror, [0, 0, 0])]}, "determinant"),
            ({"placements": [None, (2*np.eye(3), [0, 0, 0])]}, "orthonormal"),
            ({"mode_count": 0}, "positive integer"),
            ({"mode_count": 10**6}, "elastic size")):
        with pytest.raises(ValueError, match=message):
            solve_assembled_modes_3d(parts, **(kw | change))
    with pytest.raises(TypeError, match="reduce_substructure_3d results"):
        solve_assembled_modes_3d([a, b], **kw)
    partly = reduce_substructure_3d(a, **ALUMINIUM, interface_nodes={"joint": a.boundary["x1"]}, mode_count=1,
                                    prescribed_displacement=clamp(a.boundary["x1"], (2,)))
    with pytest.raises(ValueError, match="supported in only some directions"):
        solve_assembled_modes_3d([partly], connections=[], mode_count=1, placements=[(QUARTER, [0, 0, 0])])


def glued(offset, cells=1):
    """Two equal blocks in one mesh, the second moved by offset, coincident nodes merged."""
    one = box_mesh(.04, .02, .02, 2*cells, cells, cells)
    points = np.vstack([one.nodes, one.nodes + np.asarray(offset)])
    _, first, index = np.unique(np.round(points*1e9).astype(int), axis=0, return_index=True, return_inverse=True)
    mesh = Mesh3D(points[first], index.ravel()[np.vstack([one.tets, one.tets + one.num_nodes])])
    ends = {name: np.flatnonzero(np.abs(mesh.nodes[:, 0] - x) < 1e-9) for name, x in (("left", 0.), ("right", .08))}
    return mesh, ends


HINGES = {"edge": ((.04, 0, .02), 7), "corner": ((.04, .02, .02), 9)}


@pytest.mark.parametrize("cells", [1, 2])
@pytest.mark.parametrize("count", [0, 3])
@pytest.mark.parametrize("hinge", HINGES)
def test_a_hinge_inside_a_mesh_is_refused_or_counted(hinge, count, cells):
    offset, zero_energy = HINGES[hinge]
    mesh, ends = glued(offset, cells)
    kw = dict(**ALUMINIUM, mode_count=count)
    with pytest.raises(ValueError, match="hinge between solids that share only a node or an edge"):
        reduce_substructure_3d(mesh, interface_nodes={"left": ends["left"]}, **kw)
    # Held at both ends nothing moves inside: the reduction is sound and the assembly has the hinge.
    part = reduce_substructure_3d(mesh, interface_nodes=ends, **kw)
    modes = solve_assembled_modes_3d([part], connections=[], mode_count=2)
    assert modes.rigid_mode_count == zero_energy
    assert np.all(modes.frequency[zero_energy:] > 100.) and np.max(modes.relative_residual) < 1e-9
    # A support that stops the second block makes the one-sided interface enough.
    held = clamp(ends["right"])
    reduce_substructure_3d(mesh, interface_nodes={"left": ends["left"]}, prescribed_displacement=held, **kw)


def rigid_mass_ratios(part, mesh):
    volume = np.sum(np.abs(np.linalg.det(mesh.nodes[mesh.tets[:, 1:]] - mesh.nodes[mesh.tets[:, :1]])))/6
    ratios = []
    for axis in range(3):
        motion = (part.interface_component[:, 1] == axis).astype(float)
        ratios.append(motion @ part.interface_mass @ motion/(ALUMINIUM["mass_density"]*volume))
    return ratios


@pytest.mark.parametrize("hinge", ["edge", "corner", "line"])
def test_the_solve_itself_refuses_a_singular_stiffness(monkeypatch, hinge):
    """With the geometric check switched off, the check of the factorization still stops the reduction."""
    monkeypatch.setattr("galerkin.substructuring3d._check_held", lambda mesh, held: None)
    if hinge == "line":
        mesh = blocks()[0]
        end = mesh.boundary["x1"]
        nodes = end[mesh.nodes[end, 2] < 1e-9]
    else:
        mesh, ends = glued(HINGES[hinge][0])
        nodes = ends["left"]
    with pytest.raises(ValueError, match="numerically singular"):
        reduce_substructure_3d(mesh, **ALUMINIUM, interface_nodes={"joint": nodes}, mode_count=0)


def test_sound_parts_are_not_refused():
    """A face joint in one mesh, separate solids each with an interface, and a bar 500 times as long as thick."""
    joined, ends = glued((.04, 0, 0))
    slender = box_mesh(1., .002, .002, 100, 1, 1)
    one = box_mesh(.04, .02, .02, 2, 1, 1)
    apart = Mesh3D(np.vstack([one.nodes, one.nodes + [0, 1e3, 0]]), np.vstack([one.tets, one.tets + one.num_nodes]))
    both = np.concatenate([one.boundary["x0"], one.boundary["x0"] + one.num_nodes])
    for mesh, nodes, zero_energy in ((joined, ends["left"], 6), (slender, slender.boundary["x0"], 6), (apart, both, 12)):
        part = reduce_substructure_3d(mesh, **ALUMINIUM, interface_nodes={"joint": nodes}, mode_count=0)
        np.testing.assert_allclose(rigid_mass_ratios(part, mesh), 1., rtol=1e-6)
        assert solve_assembled_modes_3d([part], connections=[], mode_count=1).rigid_mode_count == zero_energy


def scaled_assembly(length, count, clamped, joined):
    """Free or clamped bar of the given length, alone or with a turned second one: its dimensionless
    elastic eigenvalues f L / sqrt(E/rho) and the mass-normalized shapes times the root of the total mass."""
    bar = box_mesh(length, .3*length, .2*length, 5, 2, 2)
    ends = {"joint": bar.boundary["x0"], "end": bar.boundary["x1"]}
    kept = 3*(bar.num_nodes - 18) if count is None else count
    held = clamp(bar.boundary["x1"]) if clamped else None
    first = reduce_substructure_3d(bar, **ALUMINIUM, interface_nodes=ends, prescribed_displacement=held,
                                   mode_count=kept)
    parts, places, joints = [first], [None], []
    if joined:
        # The second bar continues the first one backwards: turned by half a turn about z.
        parts.append(reduce_substructure_3d(bar, **STEEL, interface_nodes=ends, mode_count=kept))
        places.append((np.diag([-1., -1., 1.]), [0., .3*length, 0.]))
        joints = [((0, "joint"), (1, "joint"))]
    modes = solve_assembled_modes_3d(parts, connections=joints, placements=places, mode_count=12)
    speed = np.sqrt(ALUMINIUM["youngs_modulus"]/ALUMINIUM["mass_density"])
    shapes = np.concatenate([field.reshape(len(modes.frequency), -1)
                             for field in modes.mass_normalized_displacement], axis=1)
    rigid = modes.rigid_mode_count
    return rigid, modes.frequency[rigid:]*length/speed, shapes[rigid:]*np.sqrt(ALUMINIUM["mass_density"]*length**3)


@pytest.mark.parametrize("joined", [False, True])
@pytest.mark.parametrize("clamped", [False, True])
@pytest.mark.parametrize("count", [20, None])
def test_the_size_of_the_parts_does_not_matter(count, clamped, joined):
    """Micrometres to a kilometre: the same dimensionless frequencies and shapes, all modes kept or 20."""
    rigid, reference, shapes = scaled_assembly(1., count, clamped, joined)
    assert rigid == (0 if clamped else 6)
    for length in (1e-6, 1e-4, 1e-3, 1e3):
        found, frequency, moved = scaled_assembly(length, count, clamped, joined)
        assert found == rigid
        np.testing.assert_allclose(frequency, reference, rtol=1e-9)
        np.testing.assert_allclose(np.abs(moved), np.abs(shapes), atol=1e-6*np.abs(shapes).max())


def test_fixed_interface_modes_are_as_accurate_in_a_small_part():
    """The static shapes, frequencies and kept modes of a 1 um part are those of a 1 m part, scaled."""
    def reduced(length):
        bar = box_mesh(length, .3*length, .2*length, 5, 2, 2)
        return reduce_substructure_3d(bar, **ALUMINIUM, interface_nodes={"joint": bar.boundary["x0"]}, mode_count=20)
    large, small = reduced(1.), reduced(1e-6)
    np.testing.assert_allclose(small.constraint_modes, large.constraint_modes, atol=1e-9)
    np.testing.assert_allclose(small.fixed_interface_frequency*1e-6, large.fixed_interface_frequency, rtol=1e-9)
    # Vectors show an early stop of the eigensolver to first order, frequencies only to second.
    np.testing.assert_allclose(small.modal_coupling*1e9, large.modal_coupling,
                               atol=1e-9*np.abs(large.modal_coupling).max())
