# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Orthotropic and fully anisotropic 3D elasticity and thermoelasticity: exact fields and refusals.

The criteria (A1-A7, A13-A15) were registered before the implementation; the references are
refsol.anisotropic_elasticity's. Convergence is in test_anisotropic_elasticity3d_convergence.py."""
import numpy as np
import pytest

from anisotropic_elasticity3d_cases import (ALPHA, CARBON, ORTHOTROPIC, ROTATION, TRICLINIC, assert_balanced, halves,
                                            jittered, on_faces, ordered, prescribe, six, three_point_supports, turn)
from galerkin import _anisotropic3d, _elasticity3d, anisotropic_material, box_mesh
from galerkin.anisotropic_material import (isotropic_elasticity_tensor, orthotropic_elasticity_tensor,
                                           rotate_elasticity_tensor, rotate_expansion_tensor)
from galerkin.elasticity3d import solve_elasticity_3d
from galerkin.mesh3d import Mesh3D
from galerkin.thermoelasticity3d import ThermoelasticOperator3D, solve_thermoelasticity_3d
from galerkin.transient_thermoelasticity3d import solve_thermoelasticity_history_3d
from refsol import anisotropic_elasticity as ref

BOUNDARY = ("x0", "x1", "y0", "y1", "z0", "z1")


def close(value, exact, limit, scale=None):
    scale = np.abs(exact).max() if scale is None else scale
    assert np.abs(np.asarray(value) - exact).max() <= limit * scale


def test_tensors_agree_with_the_fourth_order_reference():
    close(orthotropic_elasticity_tensor(**ORTHOTROPIC), ref.elasticity_tensor(**ORTHOTROPIC), 1e-14)
    close(rotate_elasticity_tensor(elasticity_tensor=orthotropic_elasticity_tensor(**ORTHOTROPIC), orientation=ROTATION), TRICLINIC, 1e-14)
    close(rotate_expansion_tensor(linear_expansion_coefficient=[1e-6, 20e-6, 30e-6, 0, 0, 0], orientation=ROTATION), six(ALPHA), 1e-14)
    e, nu = 70e9, .33
    g = e / (2 * (1 + nu))
    iso = isotropic_elasticity_tensor(youngs_modulus=e, poisson_ratio=nu)
    close(iso, orthotropic_elasticity_tensor(youngs_modulus=(e,) * 3, poisson_ratio=(nu,) * 3,
                                             shear_modulus=(g,) * 3), 1e-14)
    close(rotate_elasticity_tensor(elasticity_tensor=iso, orientation=ROTATION), iso, 1e-14)


@pytest.mark.parametrize("order", [1, 2])
def test_a1_an_isotropic_tensor_gives_the_isotropic_solve(order):
    mesh = ordered(halves(jittered(3)), order)
    moduli = {"a": (70e9, .33), "b": (130e9, .28)}
    x = mesh.nodes
    common = dict(prescribed_displacement=prescribe(on_faces(mesh, "z0"), 1e-5 * x[:, [1, 2, 0]]),
                  body_force_density=(1e4, -2e4, 3e4), traction={"z1": (1e6, 2e6, -3e6)},
                  temperature=300 + 40 * x[:, 0] + 25 * x[:, 1] * x[:, 2], stress_free_temperature=293.,
                  linear_expansion_coefficient={"a": 23e-6, "b": 3e-6})
    old = solve_thermoelasticity_3d(mesh, youngs_modulus={k: v[0] for k, v in moduli.items()},
                                    poisson_ratio={k: v[1] for k, v in moduli.items()}, **common)
    tensors = {k: isotropic_elasticity_tensor(youngs_modulus=e, poisson_ratio=nu) for k, (e, nu) in moduli.items()}
    new = solve_thermoelasticity_3d(mesh, elasticity_tensor=tensors, **common)
    for name in ("displacement", "strain", "stress", "reaction_force"):
        close(getattr(new, name), getattr(old, name), 1e-11)
    cut = dict(position=(.5, .5, .4), outward_normal=(0, .6, .8))
    close(new.section_resultant(**cut).force, old.section_resultant(**cut).force, 1e-9)
    assert_balanced(mesh, new, common["prescribed_displacement"])


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("component", range(6))
def test_a2_uniform_strain(order, component):
    mesh = ordered(jittered(3), order)
    strain = np.zeros((3, 3))
    i, j = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))[component]
    strain[i, j] = strain[j, i] = 1e-3 if i == j else .5e-3
    exact = mesh.nodes @ strain
    held = prescribe(on_faces(mesh, *BOUNDARY), exact)
    result = solve_elasticity_3d(mesh, elasticity_tensor=TRICLINIC, prescribed_displacement=held)
    close(result.displacement, exact, 1e-11)
    column = 1e-3 * TRICLINIC[:, component]
    expected = column[[[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
    close(result.stress, np.broadcast_to(expected, result.stress.shape), 1e-10)
    assert_balanced(mesh, result, held)
    if component == 3:                       # one inclined cut carries the uniform stress
        cut = result.section_resultant(position=(.4, .5, .55), outward_normal=(0, 0, 1.))
        close(cut.force, expected[2] * cut.area, 1e-9)


@pytest.mark.parametrize("order", [1, 2])
def test_a2_element_tensors_follow_the_element_numbers(order):
    mesh = jittered(3)
    count, rng = mesh.num_tets, np.random.default_rng(5)
    tensors = np.array([rotate_elasticity_tensor(elasticity_tensor=orthotropic_elasticity_tensor(**ORTHOTROPIC),
                                                 orientation=turn(rng.normal(size=3), a)) for a in rng.uniform(0, 3, count)])
    alphas = rng.uniform(-2e-5, 2e-5, (count, 6))

    def solve(tets, table, alpha):
        case = ordered(Mesh3D(mesh.nodes, tets, tagged_faces=mesh.tagged_faces), order)
        support = prescribe(on_faces(case, "z0"), 0 * case.nodes)
        return solve_thermoelasticity_3d(case, elasticity_tensor=table, linear_expansion_coefficient=alpha,
                                         temperature=300 + 50 * mesh.nodes[:, 0], stress_free_temperature=290.,
                                         prescribed_displacement=support, traction={"z1": (1e6, -2e6, 3e6)})
    base = solve(mesh.tets, tensors, alphas)
    shuffle = rng.permutation(count)
    even = np.array([[0, 1, 2, 3], [1, 2, 0, 3], [1, 0, 3, 2], [3, 1, 0, 2]])[rng.integers(0, 4, count)]
    inverted = np.array(mesh.tets)
    inverted[::3] = inverted[::3][:, [1, 0, 2, 3]]
    corners = slice(0, mesh.num_nodes)
    for tets, row in ((mesh.tets[shuffle], shuffle),
                      (np.take_along_axis(np.asarray(mesh.tets), even, axis=1), np.arange(count)),
                      (inverted, np.arange(count))):          # Mesh3D takes either orientation
        other = solve(tets, tensors[row], alphas[row])
        close(other.displacement[corners], base.displacement[corners], 1e-11)
        close(other.stress, base.stress[row], 1e-10)
    wrong = solve(mesh.tets[shuffle], tensors, alphas)
    assert np.abs(wrong.displacement[corners] - base.displacement[corners]).max() > .01 * np.abs(base.displacement).max()


@pytest.mark.parametrize("order", [1, 2])
def test_a3_free_and_clamped_expansion(order):
    mesh = ordered(jittered(3), order)
    rise = 80.
    common = dict(temperature=np.full(mesh.num_nodes, 293. + rise), stress_free_temperature=293.,
                  linear_expansion_coefficient=six(ALPHA), elasticity_tensor=TRICLINIC)
    blocked = (TRICLINIC @ six(ALPHA) * rise)[[[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
    free = solve_thermoelasticity_3d(mesh, prescribed_displacement=three_point_supports(mesh), **common)
    close(free.stress, 0 * free.stress, 1e-10, np.abs(blocked).max())
    close(free.strain, np.broadcast_to(ALPHA * rise, free.strain.shape), 1e-10)
    everywhere = prescribe(range(mesh.num_nodes), 0 * mesh.nodes)
    held = solve_thermoelasticity_3d(mesh, prescribed_displacement=everywhere, **common)
    close(held.stress, np.broadcast_to(-blocked, held.stress.shape), 1e-11)
    cut = held.section_resultant(position=(.5, .5, .5), outward_normal=(1., 0, 0))
    close(cut.force, -blocked[0] * cut.area, 1e-9)
    history = solve_thermoelasticity_history_3d(
        mesh, time=[0., 1.], temperature=np.stack([common["temperature"]] * 2), prescribed_displacement=everywhere,
        **{k: v for k, v in common.items() if k != "temperature"})
    np.testing.assert_array_equal(history.steps[1].stress, held.stress)
    operator = ThermoelasticOperator3D(mesh, elasticity_tensor=TRICLINIC, prescribed_displacement=everywhere)
    again = operator.solve(**{k: v for k, v in common.items() if k != "elasticity_tensor"})
    np.testing.assert_array_equal(again.stress, held.stress)


def test_a3_given_thermal_strain_replaces_the_expansion():
    mesh = jittered(2)
    everywhere = prescribe(range(mesh.num_nodes), 0 * mesh.nodes)
    given = np.tile(six(ALPHA) * 50, (mesh.num_tets, 1))
    common = dict(temperature=np.full(mesh.num_nodes, 300.), stress_free_temperature=300.,
                  linear_expansion_coefficient=1., elasticity_tensor=TRICLINIC, prescribed_displacement=everywhere)
    result = solve_thermoelasticity_3d(mesh, thermal_strain=given, **common)
    blocked = (TRICLINIC @ given[0])[[[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
    close(result.stress, np.broadcast_to(-blocked, result.stress.shape), 1e-11)
    cut = result.section_resultant(position=(.5, .5, .5), outward_normal=(0, 1., 0))
    close(cut.force, -blocked[1] * cut.area, 1e-9)
    scalar = solve_thermoelasticity_3d(mesh, thermal_strain=np.full(mesh.num_tets, 1e-3), **common)
    close(scalar.stress[0], -(TRICLINIC[:, :3].sum(axis=1) * 1e-3)[[[0, 5, 4], [5, 1, 3], [4, 3, 2]]], 1e-11)


@pytest.mark.parametrize("order", [1, 2])
def test_a4_turning_the_whole_problem_turns_the_solution(order):
    mesh, r = jittered(3), turn([-2, 1, .5], 1.1)
    turned = Mesh3D(mesh.nodes @ r.T, mesh.tets, tagged_faces=mesh.tagged_faces)
    alpha = six(ALPHA)
    results = []
    for m, q, tensor, a in ((mesh, np.eye(3), TRICLINIC, alpha),
                            (turned, r, rotate_elasticity_tensor(elasticity_tensor=TRICLINIC, orientation=r),
                             rotate_expansion_tensor(linear_expansion_coefficient=alpha, orientation=r))):
        case = ordered(m, order)
        x = case.nodes @ q
        held = prescribe(on_faces(case, "z0"), 1e-4 * x[:, [1, 0, 1]] @ q.T)
        results.append(solve_thermoelasticity_3d(
            case, elasticity_tensor=tensor, linear_expansion_coefficient=a, temperature=300 + 30 * x[:, 0],
            stress_free_temperature=293., prescribed_displacement=held, body_force_density=q @ [1e5, 2e5, -3e5],
            traction={"z1": q @ [1e6, -2e6, 3e6]}))
    first, second = results
    close(second.displacement, first.displacement @ r.T, 1e-10)
    close(second.stress, r @ first.stress @ r.T, 1e-10)


def pull(tensor, order=1):
    """Apparent modulus and the six strain components over the axial one, in tension along x."""
    mesh = ordered(jittered(2), order)
    supports = three_point_supports(mesh)
    result = solve_elasticity_3d(mesh, elasticity_tensor=tensor, prescribed_displacement=supports,
                                 traction={"x1": (1e6, 0, 0), "x0": (-1e6, 0, 0)})
    assert_balanced(mesh, result, supports)
    axial = result.strain[:, 0, 0]
    ratio = np.array([[six(e) / e[0, 0]] for e in result.strain])[:, 0]
    return 1e6 / axial, ratio


def check_off_axis(degrees, order=1):
    closed = {15: 52.913354987e9, 30: 21.292775665e9, 45: 13.207547170e9, 60: 10.707456979e9}[degrees]
    r = turn([0, 0, 1], np.radians(degrees))
    modulus, ratio = pull(rotate_elasticity_tensor(elasticity_tensor=orthotropic_elasticity_tensor(**CARBON), orientation=r), order)
    close(modulus, np.full_like(modulus, closed), 1e-10)
    compliance = np.linalg.inv(ref.elasticity_tensor(**CARBON, orientation=r))[:, 0]
    close(ratio, np.broadcast_to(compliance / compliance[0], ratio.shape), 1e-10)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("degrees", [15, 30, 45, 60])
def test_a5_off_axis_tension(degrees, order):
    check_off_axis(degrees, order)


@pytest.mark.parametrize("axis, closed", [((1, 0, 0), 130.131968641e9), ((1, 1, 0), 169.101188921e9),
                                          ((1, 1, 1), 187.852586438e9)])
def test_a6_silicon(axis, closed):
    silicon = np.zeros((6, 6))
    silicon[:3, :3] = 63.9e9
    silicon[np.arange(6), np.arange(6)] = [165.7e9] * 3 + [79.6e9] * 3
    first = np.array(axis) / np.linalg.norm(axis)
    second = np.cross(first, [.3, -.5, .8])
    second /= np.linalg.norm(second)
    r = np.array([first, second, np.cross(first, second)])         # turns the crystal axis onto x
    modulus, _ = pull(rotate_elasticity_tensor(elasticity_tensor=silicon, orientation=r))
    close(modulus, np.full_like(modulus, closed), 1e-10)


def bending(mesh):
    field = lambda x: ref.pure_bending(x - .5, elasticity_tensor=TRICLINIC, stress=(4e6, -3e6), length=1.)
    exact = field(mesh.nodes)
    held = prescribe(on_faces(mesh, "z0"), exact.displacement)
    result = solve_elasticity_3d(mesh, elasticity_tensor=TRICLINIC, prescribed_displacement=held, traction={
        "z1": lambda x, n: np.einsum("nij,nj->ni", field(x).stress, n)})
    return field, exact, held, result


def test_a7_pure_bending_is_exact_on_quadratic_tetrahedra():
    mesh = ordered(jittered(3), 2)
    field, exact, held, result = bending(mesh)
    close(result.displacement, exact.displacement, 1e-9)
    centres = mesh.linear_mesh.nodes[mesh.linear_mesh.tets].mean(axis=1)
    close(result.stress, field(centres).stress, 1e-8)
    assert_balanced(mesh, result, held)
    cut = result.section_resultant(position=(.5, .5, .5), outward_normal=(0, 0, 1.))
    assert np.abs(cut.force).max() <= 1e-9 * 4e6
    close(cut.moment, np.array([-3e6 / 12, -4e6 / 12, 0]), 1e-9)


def _swapped(tensor, elastic):
    order = [0, 1, 2, 5, 4, 3]
    return _REAL_STRESS(tensor[..., order, :][..., order], elastic)


_REAL_STRESS = _anisotropic3d.stress_tensor


def _uniform_shear_check():
    test_a2_uniform_strain(1, 3)


@pytest.mark.parametrize("fault", ["component order", "tensor shear", "transposed rotation", "shear moduli order",
                                   "thermal load"])
def test_a14_swapped_conventions_are_caught(fault, monkeypatch):
    if fault == "component order":
        monkeypatch.setattr(_anisotropic3d, "stress_tensor", _swapped)
        check = _uniform_shear_check
    elif fault == "tensor shear":
        monkeypatch.setattr(_anisotropic3d, "components", lambda e: e[..., [0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]])
        check = _uniform_shear_check
    elif fault == "transposed rotation":
        real = anisotropic_material._stress_rotation
        monkeypatch.setattr(anisotropic_material, "_stress_rotation", lambda r: real(r.T))
        check = lambda: check_off_axis(30)
    elif fault == "shear moduli order":
        real_tensor = orthotropic_elasticity_tensor

        def reversed_order(*, shear_modulus, **rest):
            return real_tensor(shear_modulus=shear_modulus[::-1], **rest)
        monkeypatch.setitem(globals(), "orthotropic_elasticity_tensor", reversed_order)
        check = lambda: check_off_axis(30)
    else:
        real_load = _elasticity3d.ElasticEquilibrium._load

        def diagonal_only(self, thermal_strain):
            full = self.tensor
            self.tensor = full * np.eye(6)
            try:
                return real_load(self, thermal_strain)
            finally:
                self.tensor = full
        monkeypatch.setattr(_elasticity3d.ElasticEquilibrium, "_load", diagonal_only)
        check = lambda: test_a3_free_and_clamped_expansion(1)
    with pytest.raises(AssertionError):
        check()


def _asymmetric():
    tensor = TRICLINIC.copy()
    tensor[0, 4] *= 1.01
    return tensor


def _indefinite():
    tensor = np.array(isotropic_elasticity_tensor(youngs_modulus=1e9, poisson_ratio=.3))
    tensor[3, 3] = -2e8
    return tensor


CUBE = box_mesh(1., 1., 1., 1, 1, 1)
HELD = three_point_supports(CUBE)
NAN = np.where(np.eye(6) > 0, np.nan, 0)


@pytest.mark.parametrize("material, message", [
    (dict(elasticity_tensor=_asymmetric()), r"must be symmetric: entry \(xx, xz\) is .* and \(xz, xx\) is"),
    (dict(elasticity_tensor=_indefinite()), r"elasticity_tensor must be positive definite: .* -2e\+08 Pa"),
    (dict(elasticity_tensor=NAN), "elasticity_tensor must contain finite"),
    (dict(elasticity_tensor=np.eye(3)), r"must have shape \(6, 6\) .*got \(3, 3\)"),
    (dict(elasticity_tensor=np.array([TRICLINIC] * 5 + [_indefinite()])), "of tetrahedron 5 must be positive definite"),
    (dict(elasticity_tensor={"a": TRICLINIC, "b": _asymmetric()}), r"elasticity_tensor\['b'\] must be symmetric"),
    (dict(elasticity_tensor={"a": TRICLINIC}), r"missing \['b'\], unknown \[\]"),
    (dict(elasticity_tensor=TRICLINIC, youngs_modulus=1e9), "not both: elasticity_tensor came with youngs_modulus"),
    (dict(elasticity_tensor=TRICLINIC, poisson_ratio=.3), "not both: elasticity_tensor came with poisson_ratio"),
    (dict(youngs_modulus=1e9), "poisson_ratio missing, and no elasticity_tensor"),
    (dict(), "youngs_modulus and poisson_ratio missing"),
])
@pytest.mark.parametrize("order", [1, 2])
def test_a15_materials_refused(material, message, order):
    mesh = Mesh3D(CUBE.nodes, CUBE.tets, tagged_faces=CUBE.tagged_faces, regions=np.arange(6) % 2,
                  region_names=["a", "b"])
    with pytest.raises(ValueError, match=message):
        solve_elasticity_3d(ordered(mesh, order), prescribed_displacement=HELD, **material)


@pytest.mark.parametrize("change, message", [
    (dict(poisson_ratio=(2.7, 0, 0)), r"nu12 = 2.7 is not possible: .* sqrt\(E1/E2\) = 2.64575"),
    (dict(youngs_modulus=(1e9,) * 3, poisson_ratio=(.6, .6, .6)), "nu23 nu32 .*= -0.512 must be > 0"),
    (dict(youngs_modulus=(1e9, -1e9, 1e9)), r"youngs_modulus must be > 0, got \(1000000000.0, -1000000000.0"),
    (dict(shear_modulus=(1e9, 0, 1e9)), "shear_modulus must be > 0"),
    (dict(shear_modulus=(1e9, 1e9)), "shear_modulus must hold three values"),
])
def test_a15_orthotropic_constants_refused(change, message):
    with pytest.raises(ValueError, match=message):
        orthotropic_elasticity_tensor(**{**ORTHOTROPIC, **change})


def test_a15_the_poisson_limit_is_exact():
    allowed = orthotropic_elasticity_tensor(**{**ORTHOTROPIC, "poisson_ratio": (2.5, 0, 0)})
    assert np.linalg.eigvalsh(allowed)[0] > 0


@pytest.mark.parametrize("orientation, message", [
    (np.eye(3) * 1.001, "must be orthogonal"), (np.diag([1., 1, -1]), "must be proper"),
    (np.eye(2), r"\(3, 3\) matrix")])
def test_a15_rotations_refused(orientation, message):
    for call in (lambda: rotate_elasticity_tensor(elasticity_tensor=TRICLINIC, orientation=orientation),
                 lambda: rotate_expansion_tensor(linear_expansion_coefficient=np.ones(6), orientation=orientation)):
        with pytest.raises(ValueError, match=message):
            call()


@pytest.mark.parametrize("material, alpha, given, message", [
    (dict(youngs_modulus=1e9, poisson_ratio=.3), six(ALPHA), None, "by component needs elasticity_tensor"),
    (dict(elasticity_tensor=TRICLINIC), {"a": 1e-5, "b": six(ALPHA)}, None, "mixes scalars and six components"),
    (dict(elasticity_tensor=TRICLINIC), np.eye(3), None, r"got \(3, 3\)"),
    (dict(elasticity_tensor=TRICLINIC), 1e-5, np.zeros((6, 3)), r"thermal_strain must be finite with shape \(6,\) or"),
])
def test_a15_expansions_refused(material, alpha, given, message):
    mesh = Mesh3D(CUBE.nodes, CUBE.tets, regions=np.arange(6) % 2, region_names=["a", "b"])
    with pytest.raises(ValueError, match=message):
        solve_thermoelasticity_3d(mesh, temperature=np.full(8, 300.), stress_free_temperature=293.,
                                  linear_expansion_coefficient=alpha, thermal_strain=given,
                                  prescribed_displacement=HELD, **material)


def test_a15_text_is_refused():
    with pytest.raises(TypeError, match="elasticity_tensor: SI numbers only"):
        solve_elasticity_3d(CUBE, elasticity_tensor=[["1 GPa"] * 6] * 6, prescribed_displacement=HELD)


def test_a15_derivatives_are_refused():
    jax = pytest.importorskip("jax")
    with pytest.raises(TypeError, match="elasticity_tensor"):
        solve_elasticity_3d(CUBE, elasticity_tensor=jax.numpy.asarray(TRICLINIC), prescribed_displacement=HELD)
    with pytest.raises(TypeError, match="body_force_density"):
        solve_elasticity_3d(CUBE, elasticity_tensor=TRICLINIC, prescribed_displacement=HELD,
                            body_force_density=jax.numpy.ones(3))
