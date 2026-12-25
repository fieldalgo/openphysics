# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The k-omega SST solver of galerkin.rans_sst: manufactured solutions, a periodic channel against a 1D reference, units, refusals."""
import re
from pathlib import Path

import numpy as np
import pytest

import rans_sst_solver_cases as sc
from galerkin import rans_sst
from galerkin.rans import solve_rans_spalart_allmaras_2d
from galerkin.mesh import rectangle_mesh

pytestmark = pytest.mark.filterwarnings("ignore::galerkin.rans.RansExperimentalWarning")


@pytest.mark.parametrize("case, coarse, fine", [("w", 6, 12), pytest.param("a", 16, 32, marks=pytest.mark.slow),
                                                pytest.param("b", 16, 32, marks=pytest.mark.slow),
                                                pytest.param("w", 16, 32, marks=pytest.mark.slow)])
def test_manufactured_solutions_converge(case, coarse, fine, record_property):
    """V1a, V1b, V1w: third order in u, v, k and g, second in p, with the floor of g inactive."""
    errors = []
    for n in (coarse, fine):
        result, exact, mesh = sc.solve_manufactured(case, n)
        assert result.residual_history[-1] <= 1e-8 and result.floor_active_points == 0
        errors.append(sc.l2_errors(result, exact, mesh))
    order = {k: float(np.log(errors[0][k] / errors[1][k]) / np.log(fine / coarse)) for k in errors[0]}
    record_property("orders", order)
    least = 2.5 if case == "w" else 2.7
    assert all(order[k] >= least for k in ("u", "v", "k", "g"))
    assert order["p"] >= (1.8 if fine == 32 else 1.4)


@pytest.mark.parametrize("re, level", [(1000, 1), pytest.param(1000, 2, marks=pytest.mark.slow),
                                       pytest.param(5200, 2, marks=pytest.mark.slow)])
def test_a_periodic_channel_agrees_with_the_1d_reference(re, level, record_property):
    """C1p: the flow rate and the centre velocity within 0.3 % of 1D finite volumes in ln omega (another discretization)."""
    result = sc.periodic_channel(re, level)
    bulk, centre = sc.bulk_velocity(result), sc.centre_velocity(result)
    record_property("errors", (bulk / sc.CHANNEL[re][0] - 1, centre / sc.CHANNEL[re][1] - 1))
    assert abs(bulk / sc.CHANNEL[re][0] - 1) <= 3e-3
    assert abs(centre / sc.CHANNEL[re][1] - 1) <= 3e-3
    assert abs(result.turbulent_kinetic_energy.max() / sc.CHANNEL[re][2] - 1) <= 3e-3
    assert result.floor_active_points == 0 and result.minimum_k_ratio > -1e-3


def test_the_solution_is_bit_identical_in_units_of_powers_of_two():
    """U1 on a short inflow channel at rho 998: the same steps, and the fields times powers of two in every bit."""
    base = sc.short_channel()
    for length, time, mass in ((2.0**10, 1.0, 1.0), (1.0, 2.0**-10, 1.0), (1.0, 1.0, 2.0**10)):
        other = sc.short_channel(length, time, mass)
        assert other.iteration_count == base.iteration_count
        velocity = length / time
        assert np.array_equal(other.velocity, base.velocity * velocity)
        assert np.array_equal(other.turbulent_kinetic_energy, base.turbulent_kinetic_energy * velocity**2)
        assert np.array_equal(other.pressure, base.pressure * mass / (length * time**2))


def test_the_velocity_does_not_depend_on_the_density_at_the_same_viscosity_nu():
    """U3 on the short channel: rho 1 against 998."""
    heavy, light = sc.short_channel(), sc.short_channel(mass=1.0 / 998.0)
    assert light.iteration_count == heavy.iteration_count
    for name in ("velocity", "turbulent_kinetic_energy", "inverse_root_dissipation_rate"):
        a, b = getattr(heavy, name), getattr(light, name)
        assert np.max(np.abs(a - b)) <= 1e-8 * np.max(np.abs(a)), name


def test_the_documented_start_leads_to_the_same_flow():
    """``start_from`` of docs/packages/galerkin/rans_sst.md, as it stands on the page."""
    page = Path(__file__).resolve().parents[2] / "docs/packages/galerkin/rans_sst.md"
    code = next(block for block in re.findall(r"```python\n(.*?)```", page.read_text(encoding="utf-8"), re.S) if "def start_from" in block)
    names = {}
    exec(compile(code, str(page), "exec"), names)
    base = sc.short_channel()
    nu = 2.0**-10
    turbulent = solve_rans_spalart_allmaras_2d(
        base.mesh, mass_density=998.0, dynamic_viscosity=998.0 * nu, wall_tags="bottom", initial_velocity=(1.0, 0.0),
        prescribed_velocity={"left": sc.short_inflow, "top": (None, 0.0)},
        prescribed_spalart_allmaras_working_variable={"left": lambda x, y: 3 * nu * np.minimum(1.0, 8 * y)})
    again = sc.short_channel(start=names["start_from"](turbulent, nu, "bottom", 2.0**-8, 4.0))
    assert np.max(np.abs(again.velocity - base.velocity)) < 1e-6
    assert np.max(np.abs(again.turbulent_kinetic_energy - base.turbulent_kinetic_energy)) < 1e-6 * base.turbulent_kinetic_energy.max()


def test_an_iteration_that_fails_names_a_start():
    with pytest.raises(rans_sst.RansConvergenceError, match="did not reach 1e-08 in 1 steps.*depends on its start.*rans_sst.md#start"):
        sc.short_channel(max_steps=1)


def test_walls_and_the_result():
    result = sc.short_channel()
    n = len(result.mesh.nodes)
    wall = result.mesh.nodes[:, 1] == 0
    assert np.max(np.abs(result.velocity[:n][wall])) < 1e-12 and np.max(np.abs(result.turbulent_kinetic_energy[:n][wall])) < 1e-12
    assert np.all(np.isinf(result.specific_dissipation_rate[:n][wall]))
    inside = result.inverse_root_dissipation_rate > 0
    assert np.allclose(result.specific_dissipation_rate[inside], result.inverse_root_dissipation_rate[inside]**-2.0)
    at = result.evaluate(result.mesh.nodes[:5])
    assert np.allclose(at["turbulent_kinetic_energy"], result.turbulent_kinetic_energy[:5], atol=1e-14)
    assert np.allclose(at["velocity"], result.velocity[:5], atol=1e-14)
    assert set(result.UNITS) <= set(type(result).__dataclass_fields__)


def test_an_open_boundary_that_the_flow_enters_is_told(monkeypatch):
    """A flow (2, 1) through the unit square: 3 enter on the left and below; k and omega are given on the left alone."""
    mesh = rectangle_mesh(1.0, 1.0, 3, 3)
    problem = rans_sst._SstProblem(mesh, 1.0, 1.0, {}, {"left": 1.0}, {"left": 1.0}, (), lambda x, y: 1.0 + 0 * x, None, None, None)
    x = np.zeros(4 * problem.n2 + problem.n1)
    x[:problem.n2], x[problem.n2:2 * problem.n2] = 2.0, 1.0
    assert problem.open_inflow(x) == pytest.approx((1.0, 6.0), rel=1e-12)
    monkeypatch.setattr(rans_sst, "OPEN_INFLOW_LIMIT", -1.0)
    with pytest.warns(rans_sst.RansInflowWarning, match="enters where k and omega are not given"):
        sc.short_channel()


def test_refusals():
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    good = dict(mass_density=1.0, dynamic_viscosity=1e-2, wall_tags="bottom",
                prescribed_velocity={"left": lambda x, y: np.stack([y, 0 * y], axis=-1)},
                prescribed_turbulent_kinetic_energy={"left": lambda x, y: 1e-3 * y}, prescribed_specific_dissipation_rate={"left": 1.0})
    for change, words in (
            ({"prescribed_turbulent_kinetic_energy": None}, r"enters through \['left'\]"),
            ({"prescribed_specific_dissipation_rate": None}, r"enters through \['left'\]"),
            ({"prescribed_specific_dissipation_rate": {"left": 0.0}}, "must be > 0"),
            ({"prescribed_turbulent_kinetic_energy": {"left": lambda x, y: -y}}, "must be >= 0"),
            ({"prescribed_turbulent_kinetic_energy": {"left": 1.0, "bottom": 1.0}}, "'bottom' is a wall"),
            ({"prescribed_turbulent_kinetic_energy": {"inlet": 1.0}}, "'inlet' is not a tag"),
            ({"wall_tags": ()}, "at least one"), ({"dynamic_viscosity": 0.0}, "dynamic_viscosity")):
        with pytest.raises(ValueError, match=words):
            rans_sst.solve_rans_k_omega_sst_2d(mesh, **{**good, **change})
    with pytest.raises(ValueError, match="initial_turbulent_kinetic_energy"):
        rans_sst.solve_rans_k_omega_sst_2d(mesh, mass_density=1.0, dynamic_viscosity=1.0, wall_tags="bottom",
                                           body_force_density=(1.0, 0.0))
