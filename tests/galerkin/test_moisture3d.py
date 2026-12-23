# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Moisture diffusion in 3D and hygroscopic swelling. Criteria M1-M8 and M10-M11, registered before the
implementation, against refsol.moisture and refsol.laminated_plate."""
import numpy as np
import pytest

from anisotropic_elasticity3d_cases import ALPHA, TRICLINIC, jittered, on_faces, ordered, prescribe, six, three_point_supports
from galerkin import QuadraticMesh3D, _solid_elasticity3d, box_mesh, moisture3d
from galerkin.anisotropic_material import isotropic_elasticity_tensor
from galerkin.mesh3d import Mesh3D
from galerkin.moisture3d import (solve_hygrothermal_elasticity_3d, solve_steady_moisture_3d,
                                 solve_transient_moisture_3d)
from refsol import moisture as ref

D, SATURATED, THICKNESS = (1e-12, 3e-12), (4., 10.), (1e-3, .5e-3)
LAYERS = dict(diffusion_coefficient=dict(zip("ab", D)), saturated_moisture_concentration=dict(zip("ab", SATURATED)))
VOIGT = np.array([[0, 5, 4], [5, 1, 3], [4, 3, 2]])


def column(cells, thickness=THICKNESS, side=.1e-3):
    """A column along z of layers named a, b, ...: ``cells`` elements through each."""
    planes = np.concatenate([[0.]] + [sum(thickness[:i]) + np.linspace(0, t, n + 1)[1:]
                                      for i, (t, n) in enumerate(zip(thickness, cells))])
    box = box_mesh(side, side, 1., 1, 1, sum(cells))
    nodes = np.array(box.nodes)
    nodes[:, 2] = planes[np.rint(nodes[:, 2] * sum(cells)).astype(int)]
    layer = np.searchsorted(np.cumsum(thickness), nodes[box.tets].mean(axis=1)[:, 2])
    return Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces, regions=layer,
                  region_names=[chr(97 + i) for i in range(len(cells))])


def faces_at(mesh, value, *tags):
    return {int(i): value for i in on_faces(mesh, *tags)}


def l2_error(mesh, humidity, exact):
    """Relative L2 error of a field of z alone, four Gauss points each way in every tetrahedron."""
    g, weights = np.polynomial.legendre.leggauss(4)
    g, weights = (g + 1) / 2, weights / 2
    a, b, c = (v.ravel() for v in np.meshgrid(g, g, g, indexing="ij"))
    wa, wb, wc = (v.ravel() for v in np.meshgrid(weights, weights, weights, indexing="ij"))
    x = np.column_stack([a, (1 - a) * b, (1 - a) * (1 - b) * c])
    bary = np.column_stack([1 - x.sum(axis=1), x])
    share = 6 * wa * wb * wc * (1 - a)**2 * (1 - b)
    z = mesh.nodes[mesh.tets][:, :, 2] @ bary.T
    values, inverse = np.unique(z, return_inverse=True)
    want = exact(values)[inverse].reshape(z.shape)
    got = humidity[mesh.tets] @ bary.T
    integral = lambda f: np.sum(mesh.volumes() @ (f**2 * share))
    return np.sqrt(integral(got - want) / integral(want))


def uptake(mesh, time, steps, **material):
    held = faces_at(mesh, 1., "z0", "z1")
    return solve_transient_moisture_3d(mesh, time=np.linspace(0, time, steps + 1), initial_relative_humidity=0.,
                                       prescribed_relative_humidity=held, **material)


def test_m1_one_layer_converges_in_space_and_time():
    # one layer is the two-layer series with equal materials, split off the commensurate ratios
    split = (.6180339887e-3, .3819660113e-3)
    exact = lambda z: ref.two_layer_uptake(z, thickness=split, diffusion_coefficient=(1e-12,) * 2,
                                           saturated_moisture_concentration=(4.,) * 2, time=1e5)
    material = dict(diffusion_coefficient=1e-12, saturated_moisture_concentration=4.)
    errors, excursion = [], 0.
    for n in (8, 16, 32):
        mesh = column((n,), (1e-3,))
        result = uptake(mesh, 1e5, 25 * (n // 8)**2, **material)
        errors.append(l2_error(mesh, result.relative_humidity[-1], exact))
        excursion = max(excursion, -result.relative_humidity.min(), result.relative_humidity.max() - 1)
    space = np.log2(errors[-2] / errors[-1])
    fine = column((128,), (1e-3,))
    in_time = [l2_error(fine, uptake(fine, 1e5, steps, **material).relative_humidity[-1], exact) for steps in (10, 20, 40)]
    print("M1", errors, space, in_time, np.log2(in_time[-2] / in_time[-1]), "excursion", excursion)
    assert space >= 1.8 and np.log2(in_time[-2] / in_time[-1]) >= .9
    assert errors[-1] <= .005


@pytest.mark.parametrize("time, interface", [(2e4, .241937839), (5e4, .581374954), (2e5, .928295987)])
def test_m2_two_layers(time, interface):
    exact = lambda z: ref.two_layer_uptake(z, thickness=THICKNESS, diffusion_coefficient=D,
                                           saturated_moisture_concentration=SATURATED, time=time)
    assert exact(np.array([1e-3]))[0] == pytest.approx(interface, abs=1e-9)
    errors, excursion = [], 0.
    for n in (16, 32, 64):
        mesh = column((n, n // 2))
        result = uptake(mesh, time, 100 * (n // 16)**2, **LAYERS)
        errors.append(l2_error(mesh, result.relative_humidity[-1], exact))
        excursion = max(excursion, -result.relative_humidity.min(), result.relative_humidity.max() - 1)
    rate = np.log2(errors[-2] / errors[-1])
    print("M2", time, errors, rate, "excursion", excursion)
    assert rate >= 1.8 and errors[-1] <= .005


def steady_check():
    mesh = column((3, 2))
    held = faces_at(mesh, 1., "z0") | faces_at(mesh, .2, "z1")
    result = solve_steady_moisture_3d(mesh, prescribed_relative_humidity=held, **LAYERS)
    w, flux = ref.two_layer_steady(mesh.nodes[:, 2], thickness=THICKNESS, diffusion_coefficient=D,
                                   saturated_moisture_concentration=SATURATED, relative_humidity=(1., .2))
    np.testing.assert_allclose(result.relative_humidity, w, atol=1e-11)
    inflow = result.inward_moisture_mass_rate[on_faces(mesh, "z0")].sum()
    assert inflow == pytest.approx(flux * 1e-8, rel=1e-11, abs=0)
    concentration, at = result.moisture_concentration(), np.isclose(mesh.nodes[mesh.tets][:, :, 2], 1e-3, atol=1e-12)
    below, above = (np.unique(concentration[(mesh.regions == r)[:, None] & at]) for r in (0, 1))
    np.testing.assert_allclose(above.mean() / below.mean(), 2.5, rtol=1e-12)
    return result


def test_m3_steady_two_layers():
    result = steady_check()
    interface = 1 - (.8 / (1e-3 / 4e-12 + .5e-3 / 30e-12)) * 1e-3 / 4e-12
    assert result.moisture_mass == pytest.approx(1e-8 * (4e-3 * (1 + interface) / 2 + 5e-3 * (interface + .2) / 2),
                                                   rel=1e-11, abs=0)


def cube_with_die(n=3):
    """The jittered unit cube, scaled to 1 mm, with an impermeable corner block that reaches the surface."""
    cube = jittered(n)
    centres = cube.nodes[cube.tets].mean(axis=1)
    die = np.all(centres < 2 / 3 - 1e-9, axis=1) & (centres[:, 2] > 1 / 3)
    regions = np.where(die, 2, (centres[:, 0] > .5).astype(int))
    return Mesh3D(cube.nodes * 1e-3, cube.tets, tagged_faces=cube.tagged_faces, regions=regions,
                  region_names=["a", "b", "die"])


def test_m4_mass_balance():
    mesh = cube_with_die()
    start = .3 + .4 * mesh.nodes[:, 0] / 1e-3
    held = faces_at(mesh, .9, "x1")
    common = dict(time=np.array([0., 1e3, 5e3, 3e4, 2e5]), initial_relative_humidity=start,
                  impermeable_regions=("die",), **LAYERS)
    result = solve_transient_moisture_3d(mesh, prescribed_relative_humidity=held, **common)
    saturated = np.array([4., 10., 0.])[mesh.regions]
    mass = (saturated * mesh.volumes()) @ result.relative_humidity[:, mesh.tets].mean(axis=2).T
    np.testing.assert_allclose(result.moisture_mass, mass, rtol=1e-10)
    keep = np.unique(mesh.tets[mesh.regions < 2])
    np.testing.assert_array_equal(result.relative_humidity[0, keep], start[keep])
    inflow = np.r_[0, np.cumsum(np.diff(result.time) * result.inward_moisture_mass_rate.sum(axis=1))]
    np.testing.assert_allclose(result.moisture_mass, result.moisture_mass[0] + result.exposure_mass * (np.arange(5) > 0)
                               + inflow, rtol=1e-10)
    assert result.exposure_mass > 0
    sealed = solve_transient_moisture_3d(mesh, **common)
    np.testing.assert_allclose(sealed.moisture_mass, sealed.moisture_mass[0], rtol=1e-10)
    assert sealed.exposure_mass == 0


def test_m5_impermeable_regions():
    mesh = cube_with_die()
    keep = mesh.regions < 2
    nodes, tets = np.unique(mesh.tets[keep], return_inverse=True)
    alone = Mesh3D(mesh.nodes[nodes], tets.reshape(-1, 4), regions=mesh.regions[keep], region_names=["a", "b"])
    held = {i: v for i, v in faces_at(mesh, 1., "x1").items() if i in set(nodes.tolist())}
    common = dict(time=np.array([0., 1e4, 1e5]), initial_relative_humidity=.1, **LAYERS)
    whole = solve_transient_moisture_3d(mesh, prescribed_relative_humidity=held, impermeable_regions=("die",), **common)
    part = solve_transient_moisture_3d(alone, prescribed_relative_humidity={
        int(np.searchsorted(nodes, i)): v for i, v in held.items()}, **common)
    np.testing.assert_allclose(whole.relative_humidity[:, nodes], part.relative_humidity, atol=1e-12)
    assert np.all(whole.moisture_concentration(-1)[~keep] == 0)
    shared = np.intersect1d(nodes, mesh.tets[~keep])
    assert whole.relative_humidity[-1, shared].min() > .1
    impermeable_check(mesh, whole.relative_humidity[-1], ~keep)


def impermeable_check(mesh, humidity, die):
    for order in (1, 2):
        case = ordered(mesh, order)
        everywhere = prescribe(range(case.num_nodes), 0 * case.nodes)
        result = solve_hygrothermal_elasticity_3d(
            case, relative_humidity=humidity, impermeable_regions=("die",), prescribed_displacement=everywhere,
            saturated_moisture_concentration=LAYERS["saturated_moisture_concentration"],
            hygroscopic_expansion_coefficient={"a": 2e-4, "b": 1e-4}, youngs_modulus=20e9, poisson_ratio=.3)
        assert np.all(result.stress[die] == 0)
        assert np.abs(result.stress[~die][:, 0, 0]).min() > 0


def swelling_check(order, anisotropic):
    mesh = ordered(jittered(3), order)
    beta = ALPHA * 10 if anisotropic else 2e-4 * np.eye(3)
    stiffness = TRICLINIC if anisotropic else isotropic_elasticity_tensor(youngs_modulus=24e9, poisson_ratio=.3)
    material = (dict(elasticity_tensor=TRICLINIC) if anisotropic else dict(youngs_modulus=24e9, poisson_ratio=.3))
    common = dict(relative_humidity=np.full(mesh.num_nodes, .85), stress_free_relative_humidity=.25,
                  saturated_moisture_concentration=4., temperature=np.full(mesh.num_nodes, 333.),
                  hygroscopic_expansion_coefficient=six(beta) if anisotropic else 2e-4,
                  linear_expansion_coefficient=six(ALPHA) if anisotropic else 15e-6, stress_free_temperature=293., **material)
    strain = beta * 4 * .6 + (ALPHA if anisotropic else 15e-6 * np.eye(3)) * 40
    blocked = (stiffness @ six(strain))[VOIGT]
    free = solve_hygrothermal_elasticity_3d(mesh, prescribed_displacement=three_point_supports(mesh), **common)
    assert np.abs(free.stress).max() <= 1e-10 * np.abs(blocked).max()
    np.testing.assert_allclose(free.strain, np.broadcast_to(strain, free.strain.shape), atol=1e-10 * np.abs(strain).max())
    held = solve_hygrothermal_elasticity_3d(
        mesh, prescribed_displacement=prescribe(range(mesh.num_nodes), 0 * mesh.nodes), **common)
    np.testing.assert_allclose(held.stress, np.broadcast_to(-blocked, held.stress.shape), atol=1e-11 * np.abs(blocked).max())
    cut = held.section_resultant(position=(.5, .5, .5), outward_normal=(0, 0, 1.))
    np.testing.assert_allclose(cut.force, -blocked[2] * cut.area, atol=1e-9 * np.abs(blocked).max())


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("anisotropic", [False, True])
def test_m6_uniform_swelling_and_heating(order, anisotropic):
    swelling_check(order, anisotropic)


@pytest.mark.parametrize("order", [1, 2])
def test_section_of_uneven_humidity_and_temperature(order):
    """Clamped: the stress on a cut follows the interpolated fields, whichever nodes carry each of them."""
    mesh = ordered(jittered(3), order)
    linear = mesh if order == 1 else mesh.linear_mesh
    x = mesh.nodes
    result = solve_hygrothermal_elasticity_3d(
        mesh, relative_humidity=.2 + .5 * linear.nodes[:, 0], saturated_moisture_concentration=4.,
        hygroscopic_expansion_coefficient=2e-4, temperature=300 + 30 * x[:, 1], stress_free_temperature=300.,
        linear_expansion_coefficient=1e-5, youngs_modulus=1e9, poisson_ratio=.25,
        prescribed_displacement=prescribe(range(mesh.num_nodes), 0 * x))
    cut = result.section_resultant(position=(.5, .5, .4), outward_normal=(0, 0, 1.))
    # -E/(1 - 2 nu) times the strain at the centre of the unit cut; moments from its slopes
    np.testing.assert_allclose(cut.force, [0, 0, -2e9 * (8e-4 * .45 + 1e-5 * 15)], atol=1e-3)
    np.testing.assert_allclose(cut.moment, [-2e9 * 3e-4 / 12, 2e9 * 4e-4 / 12, 0], atol=1e-3)


def test_a_humidity_outside_the_unit_range_passes_from_diffusion_to_mechanics():
    mesh = column((6,), (1e-3,))
    result = solve_transient_moisture_3d(
        mesh, diffusion_coefficient=1e-12, saturated_moisture_concentration=4., time=[0., 1e3],
        initial_relative_humidity=0., prescribed_relative_humidity=faces_at(mesh, 1., "z0"))
    w = result.relative_humidity[-1]
    assert w.min() < -.01
    held = solve_hygrothermal_elasticity_3d(
        mesh, relative_humidity=w, saturated_moisture_concentration=4., hygroscopic_expansion_coefficient=2e-4,
        youngs_modulus=1e9, poisson_ratio=.25, prescribed_displacement=prescribe(range(mesh.num_nodes), 0 * mesh.nodes))
    expected = -2e9 * 8e-4 * w[mesh.tets].mean(axis=1)
    np.testing.assert_allclose(held.stress[:, 0, 0], expected, atol=1e-11 * np.abs(expected).max())


def curvature(mesh, humidity, side, **material):
    """Mean of the two curvatures over the central half of a free square plate (its quarter is meshed)."""
    held = {(int(i), 0): 0. for i in on_faces(mesh, "x0")} | {(int(i), 1): 0. for i in on_faces(mesh, "y0")}
    held[(int(np.argmin(np.linalg.norm(mesh.nodes, axis=1))), 2)] = 0.
    result = solve_hygrothermal_elasticity_3d(mesh, relative_humidity=humidity, prescribed_displacement=held, **material)
    x, y, z = mesh.nodes.T
    centre = (np.abs(z) < 1e-9) & (x <= side / 4 + 1e-9) & (y <= side / 4 + 1e-9)
    basis = np.column_stack([np.ones(centre.sum()), x[centre]**2 / 2, y[centre]**2 / 2])
    scale = np.abs(basis).max(axis=0)
    bend = -(np.linalg.lstsq(basis / scale, result.displacement[centre, 2], rcond=None)[0] / scale)[1:]
    return bend


def plate(side, cells, thickness, layers):
    grid = column(layers, thickness, side / 2)
    box = box_mesh(side / 2, side / 2, 1., cells, cells, sum(layers))
    levels = np.unique(np.round(grid.nodes[:, 2], 15))
    nodes = np.array(box.nodes)
    nodes[:, 2] = levels[np.rint(nodes[:, 2] * sum(layers)).astype(int)]
    layer = np.searchsorted(np.cumsum(thickness), nodes[box.tets].mean(axis=1)[:, 2])
    return Mesh3D(nodes, box.tets, tagged_faces=box.tagged_faces, regions=layer, region_names=list("ab")[:len(layers)])


def test_m7_a_swollen_layer_on_an_impermeable_one_bends():
    mesh = QuadraticMesh3D.from_mesh(plate(30e-3, 6, (1e-3, .5e-3), (2, 1)))
    material = dict(saturated_moisture_concentration=4., hygroscopic_expansion_coefficient=2e-4,
                    impermeable_regions=("b",), youngs_modulus={"a": 24e9, "b": 120e9}, poisson_ratio={"a": .3, "b": .34})
    humidity = np.where(mesh.linear_mesh.nodes[:, 2] <= 1e-3 + 1e-9, 1., 0.)     # shared nodes are at 1
    bend = curvature(mesh, humidity, 30e-3, **material)
    print("M7", bend, bend / -.796458270 - 1)
    np.testing.assert_allclose(bend, -.796458270, rtol=.01)
    clamped = solve_hygrothermal_elasticity_3d(
        mesh, relative_humidity=humidity, prescribed_displacement=prescribe(range(mesh.num_nodes), 0 * mesh.nodes),
        **material)
    assert np.all(clamped.stress[mesh.linear_mesh.regions == 1] == 0)


def test_m8_a_plate_exposed_on_one_face_bends_and_recovers():
    """Three meshes, and intervals short enough that no error in time hides the one in space: 8 layers of these
    flat tetrahedra (2.5 mm wide) are 2.8 % off, 16 are 1.2 %."""
    worst = []
    for layers in (8, 16, 32):
        mesh = plate(20e-3, 4, (1e-3,), (layers,))
        times = np.linspace(0, 4e5, 641)
        result = solve_transient_moisture_3d(
            mesh, diffusion_coefficient=1e-12, saturated_moisture_concentration=4., time=times,
            initial_relative_humidity=0., prescribed_relative_humidity=faces_at(mesh, 1., "z0"))
        quadratic, errors = QuadraticMesh3D.from_mesh(mesh), []
        for sample, time in ((160, 1e5), (320, 2e5), (640, 4e5)):
            _, exact = ref.one_sided_uptake(np.zeros(1), thickness=1e-3, diffusion_coefficient=1e-12, time=time,
                                            strain=8e-4)
            bend = curvature(quadratic, result.relative_humidity[sample], 20e-3, saturated_moisture_concentration=4.,
                             hygroscopic_expansion_coefficient=2e-4, youngs_modulus=24e9, poisson_ratio=.3)
            errors.append(bend / exact - 1)
        print("M8", layers, np.array(errors).tolist())
        worst.append(np.abs(errors).max())
    assert worst[0] > worst[1] > worst[2] and worst[2] <= .01


@pytest.mark.parametrize("fault", ["continuous concentration", "beta times humidity", "reference humidity",
                                   "tensor shear", "impermeable elements swell"])
def test_m10_faults_are_caught(fault, monkeypatch):
    if fault == "continuous concentration":
        real = moisture3d._Permeable.__init__

        def without_saturation(self, *arguments):
            real(self, *arguments)
            self.conductivity = {k: v / self.saturated[k] for k, v in self.conductivity.items()}
        monkeypatch.setattr(moisture3d._Permeable, "__init__", without_saturation)
        check = steady_check
    elif fault == "impermeable elements swell":
        real_table = moisture3d._swelling_table

        def everywhere(linear, coefficient, saturated, impermeable_regions, anisotropic):
            table = np.array(real_table(linear, coefficient, saturated, impermeable_regions, anisotropic))
            table[table == 0] = 8e-4
            return table
        monkeypatch.setattr(moisture3d, "_swelling_table", everywhere)
        check = lambda: impermeable_check(cube_with_die(), np.ones(64), cube_with_die().regions == 2)
    else:
        real_strain = _solid_elasticity3d.free_strain
        state = {"calls": 0}

        def wrong(system, mesh, delta, coefficient):
            state["calls"] += 1
            if state["calls"] % 2:                                       # the swelling term is formed first
                if fault == "beta times humidity":
                    coefficient = coefficient / 4.
                elif fault == "reference humidity":
                    delta = delta + .25
                else:
                    coefficient = coefficient / np.array([1, 1, 1, 2, 2, 2])
            return real_strain(system, mesh, delta, coefficient)
        monkeypatch.setattr(_solid_elasticity3d, "free_strain", wrong)
        check = lambda: swelling_check(1, True)
    with pytest.raises(AssertionError):
        check()


def island():
    """Two permeable layers separated by an impermeable one."""
    return column((1, 1, 1), (1e-3, 1e-3, 1e-3))


OUTSIDE = r"must lie in \[0, 1\], got"


@pytest.mark.parametrize("change, error, message", [
    (dict(initial_relative_humidity=1.2), ValueError, "initial_relative_humidity " + OUTSIDE + " 1.2 at node 0"),
    (dict(prescribed_relative_humidity={0: -.1}), ValueError, r"prescribed_relative_humidity\[0\] " + OUTSIDE + " -0.1"),
    (dict(diffusion_coefficient={"a": 1e-12, "c": 0.}), ValueError,
     r"diffusion_coefficient\['c'\] must be > 0, got 0; .*impermeable_regions"),
    (dict(saturated_moisture_concentration=-1.), ValueError, "saturated_moisture_concentration must be > 0, got -1"),
    (dict(diffusion_coefficient={"a": 1e-12}), ValueError, r"missing \['c'\]"),
    (dict(impermeable_regions=("a", "b", "c")), ValueError, "leaves no permeable tetrahedron"),
    (dict(impermeable_regions=("copper",)), ValueError, r"unknown \['copper'\]"),
    (dict(prescribed_relative_humidity={999: 1.}), ValueError, "node 999 must lie on the exterior"),
    (dict(diffusion_coefficient="1e-12 m^2/s"), TypeError, "diffusion_coefficient: SI numbers only"),
])
def test_m11_diffusion_inputs_refused(change, error, message):
    call = dict(diffusion_coefficient=1e-12, saturated_moisture_concentration=4., time=[0., 1e3],
                initial_relative_humidity=.5, prescribed_relative_humidity={0: 1.}, impermeable_regions=("b",))
    with pytest.raises(error, match=message):
        solve_transient_moisture_3d(island(), **{**call, **change})


def test_a_region_without_tetrahedra_needs_a_coefficient_only_if_permeable():
    layers = column((2, 1))
    mesh = Mesh3D(layers.nodes, layers.tets, tagged_faces=layers.tagged_faces, regions=layers.regions,
                  region_names=["a", "b", "empty"])
    held = faces_at(mesh, 1., "z0") | faces_at(mesh, .2, "z1")
    result = solve_steady_moisture_3d(mesh, prescribed_relative_humidity=held, impermeable_regions=("empty",), **LAYERS)
    same = solve_steady_moisture_3d(layers, prescribed_relative_humidity=held, **LAYERS)
    np.testing.assert_array_equal(result.relative_humidity, same.relative_humidity)
    clamped = solve_hygrothermal_elasticity_3d(
        mesh, relative_humidity=result.relative_humidity, impermeable_regions=("empty",), youngs_modulus=1e9,
        poisson_ratio=.3, saturated_moisture_concentration=LAYERS["saturated_moisture_concentration"],
        hygroscopic_expansion_coefficient={"a": 2e-4, "b": 1e-4},
        prescribed_displacement=prescribe(range(mesh.num_nodes), 0 * mesh.nodes))
    assert np.abs(clamped.stress).max() > 0
    with pytest.raises(ValueError, match=r"missing \['empty'\]"):
        solve_steady_moisture_3d(mesh, prescribed_relative_humidity=held, **LAYERS)


def test_m11_humidity_on_an_impermeable_surface_is_refused():
    mesh = column((1, 1), (1e-3, 1e-3))
    with pytest.raises(ValueError, match="belongs to impermeable regions only"):
        solve_steady_moisture_3d(mesh, diffusion_coefficient=1e-12, saturated_moisture_concentration=4.,
                                 impermeable_regions=("b",), prescribed_relative_humidity=faces_at(mesh, 1., "z1"))


def test_m11_a_steady_body_without_a_prescribed_humidity_is_named():
    mesh = island()
    call = dict(diffusion_coefficient=1e-12, saturated_moisture_concentration=4., impermeable_regions=("b",))
    with pytest.raises(ValueError, match=r"in regions \['c'\] \(6 tetrahedra\) has no prescribed relative humidity"):
        solve_steady_moisture_3d(mesh, prescribed_relative_humidity=faces_at(mesh, 1., "z0"), **call)
    both = solve_steady_moisture_3d(mesh, prescribed_relative_humidity=faces_at(mesh, 1., "z0") | faces_at(mesh, .5, "z1"),
                                    **call)
    top = np.unique(mesh.tets[mesh.regions == 2])
    np.testing.assert_allclose(both.relative_humidity[top], .5, atol=1e-12)


@pytest.mark.parametrize("change, error, message", [
    (dict(temperature=np.full(8, 300.)), ValueError, "stress_free_temperature and linear_expansion_coefficient missing"),
    (dict(relative_humidity=np.full(8, np.nan)), ValueError, "relative_humidity"),
    (dict(relative_humidity=np.ones(7)), ValueError, r"must have shape \(8,\).*got \(7,\)"),
    (dict(hygroscopic_expansion_coefficient=np.ones(6)), ValueError, "by component needs elasticity_tensor"),
    (dict(hygroscopic_expansion_coefficient={"a": 1e-4, "b": 1e-4}), ValueError, r"unknown \['b'\]"),
    (dict(saturated_moisture_concentration=0.), ValueError, "saturated_moisture_concentration must be > 0"),
    (dict(relative_humidity="50 %"), TypeError, "relative_humidity: SI numbers only"),
])
def test_m11_mechanical_inputs_refused(change, error, message):
    box = box_mesh(1., 1., 1., 1, 1, 1)
    mesh = Mesh3D(box.nodes, box.tets, regions=np.arange(6) % 2, region_names=["a", "b"])
    call = dict(relative_humidity=np.ones(8), saturated_moisture_concentration=4., hygroscopic_expansion_coefficient=1e-4,
                impermeable_regions=("b",), youngs_modulus=1e9, poisson_ratio=.3,
                prescribed_displacement=three_point_supports(mesh))
    with pytest.raises(error, match=message):
        solve_hygrothermal_elasticity_3d(mesh, **{**call, **change})


def test_m11_derivatives_are_refused():
    jax = pytest.importorskip("jax")
    with pytest.raises(TypeError, match="diffusion_coefficient"):
        solve_transient_moisture_3d(island(), diffusion_coefficient=jax.numpy.asarray(1e-12), time=[0., 1.],
                                    saturated_moisture_concentration=4., initial_relative_humidity=0.)
