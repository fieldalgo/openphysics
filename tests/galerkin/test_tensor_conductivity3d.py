# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A (3, 3) thermal conductivity in the 3D heat solves, against closed forms and the scalar solve.

Registered before the implementation (2026-12-23): F1 k I is k (1e-12); F2 a linear field and its flux -K g; F3 a
closed form on rotated material axes, L2 at 16 cells <= 1 % and order >= 1.9 from 16 to 32; F8 the refusals. The
independent assembly (F6) is in ``test_crosscheck_skfem_tensor_conductivity3d.py``. That a scalar conductivity gives
the arrays of before bit for bit (F0) was measured across the change."""
import numpy as np
import pytest

from galerkin import QuadraticMesh3D
from galerkin.anisotropic_material import principal_tensor
from galerkin.mesh3d import box_mesh
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermal3d import solve_steady_heat_3d
from galerkin.transient_heat3d import solve_transient_heat_3d
from tensor_conductivity3d_cases import AXES, PRINCIPAL, TENSOR, face, harmonic, l2_error, outer, two_regions


def close(got, want, tolerance):
    assert np.max(np.abs(got - want)) <= tolerance * np.max(np.abs(want))


def test_f1_a_scalar_times_the_identity_is_the_scalar():
    mesh = two_regions(6)
    k = {"a": 400.0, "b": 0.4}
    data = dict(prescribed_temperature=face(mesh, 2, 0.0, 300.0), heat_source_density={"a": 1e4, "b": 0.0},
                convection={"z1": (20.0, 350.0)}, inward_heat_flux={"x0": 100.0})
    plain = solve_steady_heat_3d(mesh, thermal_conductivity=k, **data)
    for tensor in ({n: v * np.eye(3) for n, v in k.items()}, {"a": 400.0, "b": (0.4 * np.eye(3)).tolist()}):
        got = solve_steady_heat_3d(mesh, thermal_conductivity=tensor, **data)
        close(got.temperature, plain.temperature, 1e-12)
        close(got.heat_flux, plain.heat_flux, 1e-12)
        close(got.reaction_heat_rate, plain.reaction_heat_rate, 1e-12)
        assert got.thermal_conductivity.shape == (mesh.num_tets, 3, 3)
    data = {**data, "time": [0.0, 1.0, 5.0], "initial_temperature": np.full(mesh.num_nodes, 300.0),
            "volumetric_heat_capacity": {"a": 3e4, "b": 2e4}}
    plain = solve_transient_heat_3d(mesh, thermal_conductivity=k, **data)
    got = solve_transient_heat_3d(mesh, thermal_conductivity={n: v * np.eye(3) for n, v in k.items()}, **data)
    close(got.temperature, plain.temperature, 1e-12)


def test_f2_a_linear_field_has_the_flux_of_the_rotated_tensor():
    mesh, gradient = box_mesh(1.0, 1.0, 1.0, 5, 4, 3), np.array([3.0, -2.0, 5.0])
    result = solve_steady_heat_3d(mesh, thermal_conductivity=TENSOR, prescribed_temperature=outer(mesh, lambda x: 300 + x @ gradient))
    close(result.temperature, 300 + mesh.nodes @ gradient, 1e-12)
    close(result.heat_flux, np.broadcast_to(-TENSOR @ gradient, (mesh.num_tets, 3)), 1e-11)
    assert np.linalg.norm(np.cross(TENSOR @ gradient, gradient)) > 1      # the flux is not along the gradient


@pytest.mark.parametrize("preconditioner", ["diagonal", "amg"])
def test_f3_the_closed_form_on_rotated_axes(preconditioner):
    if preconditioner == "amg":
        pytest.importorskip("pyamg")
    errors = {}
    for n in (8, 16, 32):
        mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
        result = solve_steady_heat_3d(mesh, thermal_conductivity=TENSOR, prescribed_temperature=outer(mesh, harmonic),
                                      preconditioner=preconditioner)
        errors[n] = l2_error(mesh, result.temperature, harmonic)
    assert errors[16] <= 0.01, errors
    assert np.log2(errors[16] / errors[32]) >= 1.9, errors


def flux(points):
    """-TENSOR grad harmonic."""
    x1, x2, x3 = (points @ AXES).T
    a, b, c = np.cos(x1 / 2), np.cosh(np.sqrt(2) * x2), np.cos(2 * x3)
    along = np.stack([-np.sin(x1 / 2) / 2 * b * c, a * np.sqrt(2) * np.sinh(np.sqrt(2) * x2) * c, -2 * a * b * np.sin(2 * x3)])
    return -(along * np.array(PRINCIPAL)[:, None]).T @ AXES.T


def test_g6_ten_node_tetrahedra_on_the_same_closed_form():
    """Registered 2026-12-23: from 8 to 16 cells the temperature gains order >= 2.8 and the flux at the centroids >= 1.8;
    at 16 cells the temperature is within 1e-4."""
    heat, fluxes = {}, {}
    for n in (4, 8, 16):
        mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
        space = QuadraticMesh3D(mesh)
        outside = np.unique(space.lift_faces(mesh.boundary_faces()))
        held = dict(zip(outside.tolist(), harmonic(space.nodes[outside]).tolist()))
        result = solve_steady_heat_3d(mesh, thermal_conductivity=TENSOR, prescribed_temperature=held, element_order=2)
        heat[n] = l2_error_p2(mesh, space, result.full_temperature)
        want, volumes = flux(mesh.nodes[mesh.tets].mean(axis=1)), mesh.volumes()
        fluxes[n] = np.sqrt(volumes @ ((result.heat_flux - want) ** 2).sum(axis=1) / (volumes @ (want ** 2).sum(axis=1)))
    assert heat[16] <= 1e-4, heat
    assert np.log2(heat[8] / heat[16]) >= 2.8, heat
    assert np.log2(fluxes[8] / fluxes[16]) >= 1.8, fluxes


def l2_error_p2(mesh, space, values):
    """``l2_error`` of a ten-node field, over 64 fixed points spread evenly in every tetrahedron."""
    from galerkin._thermal3d_p2 import basis
    total = norm = 0.0
    corners, volumes = mesh.nodes[mesh.tets], mesh.volumes()
    points = np.random.default_rng(1).dirichlet(np.ones(4), size=64)
    shape = basis(points)
    for bary, row in zip(points, shape):
        want = harmonic(np.einsum("n,tnd->td", bary, corners))
        total += volumes @ (values[space.tets] @ row - want) ** 2
        norm += volumes @ want ** 2
    return np.sqrt(total / norm)


def test_g6_ten_nodes_a_scalar_times_the_identity_is_the_scalar():
    mesh = two_regions(4)
    k = {"a": 400.0, "b": 0.4}
    data = dict(prescribed_temperature={"z0": 300.0}, heat_source_density={"a": 1e4, "b": 0.0}, element_order=2,
                convection={"z1": (20.0, 350.0)}, inward_heat_flux={"x0": 100.0})
    plain = solve_steady_heat_3d(mesh, thermal_conductivity=k, **data)
    got = solve_steady_heat_3d(mesh, thermal_conductivity={"a": 400.0 * np.eye(3), "b": 0.4}, **data)
    for key in ("full_temperature", "heat_flux", "full_reaction_heat_rate"):
        close(getattr(got, key), getattr(plain, key), 1e-12)


def test_a_strong_contrast_of_axes_keeps_the_balance():
    mesh = two_regions(8)
    k = {"a": principal_tensor(principal_values=(1e3, 1e3, 1e-1), orientation=AXES), "b": 0.2}
    result = solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=face(mesh, 2, 0.0, 300.0),
                                  heat_source_density=1e3, convection={"z1": (10.0, 290.0)})
    assert result.relative_conservation_residual <= 1e-10
    assert np.isclose(result.generated_heat_rate.sum() + result.reaction_heat_rate.sum(),
                      result.outward_convective_heat_rate.sum(), rtol=1e-9)


def test_principal_tensor():
    np.testing.assert_array_equal(principal_tensor(principal_values=PRINCIPAL), np.diag(PRINCIPAL))
    for value, axis in zip(PRINCIPAL, AXES.T):
        np.testing.assert_allclose(TENSOR @ axis, value * axis, rtol=0, atol=1e-14)
    np.testing.assert_array_equal(TENSOR, TENSOR.T)
    for values, axes, words in (((1, 2), None, "three values"), ((1, 0, 2), None, "> 0"), ((1, -1, 2), None, "> 0"),
                                ((1, 2, 3), np.eye(3)[::-1], "left-handed"), ((1, 2, 3), 2 * np.eye(3), "orthogonal")):
        with pytest.raises(ValueError, match=words):
            principal_tensor(principal_values=values, orientation=axes)
    for value in ("1 W/(m K)", ["1 W/(m K)", "2 W/(m K)", "3 W/(m K)"]):
        with pytest.raises(TypeError, match="principal_values"):
            principal_tensor(principal_values=value)


def test_a_turned_tensor_with_a_zero_direction_is_refused():
    """Rounding leaves its smallest eigenvalue at a few 1e-16 of either sign (found in review, 2026-12-23)."""
    from galerkin._tetra_materials import positive_tensor
    from galerkin.anisotropic_material import checked_tensors
    random = np.random.default_rng(0)
    for _ in range(200):
        turn, _triangle = np.linalg.qr(random.normal(size=(3, 3)))
        for smallest in (0.0, 1e-9):
            tensor = (turn * np.array([1.0, 1.0, smallest])) @ turn.T
            tensor = 7.0 * (tensor + tensor.T)
            if smallest:
                positive_tensor(tensor, "k", "W/(m K)")
            else:
                with pytest.raises(ValueError, match="positive definite"):
                    positive_tensor(tensor, "k", "W/(m K)")
        half = random.normal(size=(6, 5))
        with pytest.raises(ValueError, match="positive definite"):
            checked_tensors((half @ half.T)[None], lambda i: "C")


def test_the_uniform_shift_terms_take_a_tensor():
    from galerkin.transient_heat3d import uniform_shift_terms
    mesh = two_regions(4)
    data = dict(volumetric_heat_capacity=2.0, prescribed_temperature=face(mesh, 2, 0.0, 300.0),
                convection={"z1": (3.0, 300.0)})
    # the nodes held on z = 0 couple to the others through the conductivity along z alone
    turned, plain = (uniform_shift_terms(mesh, thermal_conductivity={"a": k, "b": 1.0}, **data)
                     for k in (principal_tensor(principal_values=(5.0, 7.0, 2.0)), 2.0))
    np.testing.assert_allclose(turned, plain, rtol=1e-13)


BAD = {"shape": (np.ones((2, 3)), r"shape \(3, 3\)"), "asymmetric": (np.eye(3) + 1e-9 * np.eye(3, k=1), "symmetric: entry"),
       "indefinite": (np.diag([1.0, 1.0, -1.0]), "positive definite"), "singular": (np.diag([1.0, 1.0, 0.0]), "positive definite"),
       "infinite": (np.diag([1.0, np.inf, 1.0]), "finite|real"), "nan": (np.diag([1.0, np.nan, 1.0]), "finite|real")}


def solves(mesh):
    fixed = face(mesh, 2, 0.0, 300.0)
    return (lambda k, **more: solve_steady_heat_3d(mesh, thermal_conductivity=k, prescribed_temperature=fixed, **more),
            lambda k, **more: solve_transient_heat_3d(
                mesh, thermal_conductivity=k, prescribed_temperature=fixed, volumetric_heat_capacity=1e6, time=[0.0, 1.0],
                initial_temperature=np.full(mesh.num_nodes, 300.0), **more))


@pytest.mark.parametrize("case", BAD)
def test_f8_a_wrong_tensor_is_refused_by_name(case):
    value, words = BAD[case]
    for solve in solves(two_regions(2)):
        with pytest.raises(ValueError, match=words):
            solve(value)
        with pytest.raises(ValueError, match=rf"(?s)thermal_conductivity\['b'\].*({words})"):
            solve({"a": 1.0, "b": value})
        with pytest.raises(ValueError, match="missing"):
            solve({"a": np.eye(3)})
        with pytest.raises(ValueError, match=r"thermal_conductivity\['a'\] must be > 0"):
            solve({"a": 0.0, "b": np.eye(3)})


def test_three_values_are_refused_with_the_function_that_makes_a_tensor_of_them():
    for solve in solves(two_regions(2)):
        for value in ([1.0, 2.0, 3.0], np.array([1.0, 2.0, 3.0])):
            with pytest.raises(ValueError, match="^thermal_conductivity is one number or .* not three values; .*principal_tensor"):
                solve(value)
            with pytest.raises(ValueError, match=r"^thermal_conductivity\['b'\] is one number or .*principal_tensor"):
                solve({"a": 1.0, "b": value})


def test_f8_what_a_tensor_is_not_taken_with():
    mesh = two_regions(2)
    steady, transient = solves(mesh)
    model = ThermalConductivityModel(evaluate=lambda t: 1.0 + 1e-3 * (t - 300.0), temperature_range=(100.0, 1000.0))
    contact = {("x0", "x1"): 1.0}
    for name, more in {"motion": {"motion": object()}, "radiation": {"radiation": {"z1": (0.5, 300.0)}},
                       "thermal_contact_conductance": {"thermal_contact_conductance": contact},
                       "natural_convection": {"natural_convection": {"z1": (1.0, 300.0)}},
                       "enclosure_radiation": {"enclosure_radiation": {"z1": (0.5, 300.0)}}}.items():
        with pytest.raises(ValueError, match=f"tensor thermal_conductivity is not taken with {name}"):
            steady(TENSOR, **more)
    for name, more in {"thermal_contact_conductance": {"thermal_contact_conductance": contact}, "radiation": {"radiation": {"z1": (0.5, 300.0)}},
                       "interval_iteration": {"interval_iteration": lambda *a: None}}.items():
        with pytest.raises(ValueError, match=f"tensor thermal_conductivity is not taken with {name}"):
            transient(TENSOR, **more)
    for solve in (steady, transient):
        with pytest.raises(ValueError, match="ThermalConductivityModel in another region"):
            solve({"a": TENSOR, "b": model})


@pytest.mark.parametrize("library", ["jax", "torch"])
def test_f8_a_tensor_carries_no_derivative(library):
    if library == "jax":
        live = pytest.importorskip("jax.numpy").asarray
    else:
        live = pytest.importorskip("torch").tensor
    mesh = two_regions(2)
    steady, transient = solves(mesh)
    for solve in (steady, transient):
        with pytest.raises(TypeError, match="thermal_conductivity"):
            solve(live(TENSOR.tolist()))
        with pytest.raises(TypeError, match="heat_source_density"):
            solve(TENSOR, heat_source_density=live(1.0))


def test_f8_solves_that_take_scalars_refuse_a_tensor():
    from galerkin.adaptive3d import solve_steady_heat_adaptive_3d
    from galerkin.hexahedra import box_hex_mesh, solve_steady_heat_hex_3d
    from galerkin.induction_heating3d import solve_steady_induction_heat_3d, solve_steady_temperature_induction_heat_3d
    from galerkin.reduced_basis import AffineSteadyHeat
    from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
    from galerkin.transient_joule_heat3d import solve_transient_joule_heat_3d
    mesh = two_regions(2)
    fixed, everywhere = face(mesh, 2, 0.0, 300.0), np.full(mesh.num_nodes, 300.0)
    calls = {
        "adaptive": lambda: solve_steady_heat_adaptive_3d(box_mesh(1.0, 1.0, 1.0, 2, 2, 2), thermal_conductivity=TENSOR, prescribed_temperature={"z0": 300.0}),
        "hexahedra": lambda: solve_steady_heat_hex_3d(box_hex_mesh(*[[0.0, 0.5, 1.0]] * 3), thermal_conductivity=TENSOR,
                                                      prescribed_temperature={"z0": 300.0}),
        "induction": lambda: solve_steady_induction_heat_3d(mesh, eddy_current_result=None, electrical_conductivity=1.0,
                                                            thermal_conductivity=TENSOR, prescribed_temperature=fixed),
        "coupled induction": lambda: solve_steady_temperature_induction_heat_3d(
            mesh, frequency=50.0, electrical_conductivity=1.0, thermal_conductivity=TENSOR, prescribed_temperature=fixed,
            initial_temperature=300.0, temperature_tolerance=1e-6),
        "reduced basis": lambda: AffineSteadyHeat(mesh, thermal_conductivity={"a": TENSOR, "b": (1.0, 2.0)}, prescribed_temperature=fixed),
        "joule": lambda: solve_steady_temperature_joule_heat_3d(
            mesh, electrical_conductivity=1.0, prescribed_electric_potential={**face(mesh, 0, 0.0, 0.0), **face(mesh, 0, 1.0, 1.0)},
            thermal_conductivity=TENSOR, prescribed_temperature=fixed, initial_temperature=300.0, temperature_tolerance=1e-6),
        "transient joule": lambda: solve_transient_joule_heat_3d(
            mesh, electrical_conductivity=1.0, prescribed_electric_potential={**face(mesh, 0, 0.0, 0.0), **face(mesh, 0, 1.0, 1.0)},
            thermal_conductivity=TENSOR, volumetric_heat_capacity=1e6, time=[0.0, 1.0], initial_temperature=everywhere, temperature_tolerance=1e-6,
            prescribed_temperature=fixed)}
    for name, call in calls.items():
        with pytest.raises((ValueError, TypeError), match="thermal_conductivity") as caught:
            call()
        assert "unexpected keyword" not in str(caught.value) and "missing" not in str(caught.value), (name, caught.value)


def test_a_tensor_on_curved_ten_node_tetrahedra_keeps_a_linear_field():
    """The map of a curved element holds every linear field, so its solution and its flux -K g are exact."""
    from galerkin import CurvedMesh3D
    from galerkin._thermal3d_p2 import solve_steady_heat
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    quad = QuadraticMesh3D(mesh)
    middle = quad.nodes[mesh.num_nodes:]
    curved = CurvedMesh3D(quad, middle + np.random.default_rng(3).uniform(-0.02, 0.02, middle.shape))
    slope = np.array([3.0, -2.0, 5.0])
    outside = np.unique(quad.lift_faces(mesh.boundary_faces()))
    held = dict(zip(outside.tolist(), (300.0 + curved.nodes[outside] @ slope).tolist()))
    result = solve_steady_heat(curved, thermal_conductivity=TENSOR, prescribed_temperature=held)
    close(result.full_temperature, 300.0 + curved.nodes @ slope, 1e-11)
    close(result.heat_flux, np.broadcast_to(-TENSOR @ slope, result.heat_flux.shape), 1e-10)
