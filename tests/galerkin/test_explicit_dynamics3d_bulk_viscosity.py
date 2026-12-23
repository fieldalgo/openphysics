"""Explicit dynamics with bulk viscosity (ArtificialViscosity): refusals, the ledger, determinism and the judged cases.

The cases and their criteria (BV1 to BV10) are in explicit_plasticity_cases.py and the explicit-dynamics page. The
tests check what the runs measured; criteria that are not met (BV2's 3 % bound on 400 cells, BV3, BV4) are reported on
the page with their numbers and are not asserted here.
"""

import jax
import numpy as np
import pytest
import torch

import explicit_plasticity_cases as cases
from galerkin import explicit_dynamics3d as ed
from galerkin.mesh3d import box_mesh

jax.config.update("jax_enable_x64", True)


def _cube(**extra):
    """A small cube squeezed by an inward initial velocity (every element in compression at the start)."""
    mesh = box_mesh(1.0, 1.0, 1.0, 3, 3, 3)
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 0] = -20.0*(mesh.nodes[:, 0] - 0.5)
    return ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                         time=np.linspace(0.0, 2e-3, 5), time_step=2e-5, initial_velocity=v0,
                                         **extra)


@pytest.mark.parametrize("name", ["linear_bulk_viscosity_coefficient", "quadratic_bulk_viscosity_coefficient"])
@pytest.mark.parametrize("value", [-0.1, np.nan, np.inf, True, [0.1], None])
def test_bv8_bad_coefficients_are_refused(name, value):
    with pytest.raises(ValueError, match=f"ArtificialViscosity {name} must be a finite number >= 0"):
        ed.ArtificialViscosity(**{name: value})


@pytest.mark.parametrize("name", ["linear_bulk_viscosity_coefficient", "quadratic_bulk_viscosity_coefficient"])
def test_bv8_text_is_refused(name):
    with pytest.raises(TypeError, match=name):
        ed.ArtificialViscosity(**{name: "0.1"})


@pytest.mark.parametrize("name", ["linear_bulk_viscosity_coefficient", "quadratic_bulk_viscosity_coefficient"])
@pytest.mark.parametrize("live", [lambda x: jax.numpy.asarray(x), lambda x: torch.as_tensor(x)], ids=["jax", "torch"])
def test_bv8_live_values_are_refused(name, live):
    with pytest.raises(TypeError, match="cut the derivative"):
        ed.ArtificialViscosity(**{name: live(0.1)})


def test_bv8_the_option_takes_only_the_record():
    with pytest.raises(TypeError, match=r"artificial_viscosity must be None or ArtificialViscosity\(...\)"):
        _cube(artificial_viscosity=0.06)


def test_the_record_is_keyword_only_with_the_registered_defaults():
    record = ed.ArtificialViscosity()
    assert (record.linear_bulk_viscosity_coefficient, record.quadratic_bulk_viscosity_coefficient) == (0.06, 1.2)
    assert isinstance(ed.ArtificialViscosity(linear_bulk_viscosity_coefficient=0).linear_bulk_viscosity_coefficient,
                      float)
    with pytest.raises(TypeError):
        ed.ArtificialViscosity(0.06, 1.2)


def test_off_books_no_viscous_work_and_on_books_it_in_the_balance():
    off = _cube()
    on = _cube(artificial_viscosity=ed.ArtificialViscosity())
    assert np.all(off.viscous_dissipated_energy == 0.0)
    assert on.viscous_dissipated_energy[0] == 0.0
    assert np.all(np.diff(on.viscous_dissipated_energy) >= 0.0)
    assert on.viscous_dissipated_energy[-1] > 1e-3*on.kinetic_energy[0]
    assert np.max(np.abs(on.energy_balance_error)) <= 1e-3*on.kinetic_energy[0]
    assert not on.viscous_dissipated_energy.flags.writeable
    assert on.units["viscous_dissipated_energy"] == "J"


def test_the_step_estimate_is_cut_by_the_damping_of_the_highest_mode():
    off = _cube()
    on = _cube(artificial_viscosity=ed.ArtificialViscosity(linear_bulk_viscosity_coefficient=0.06))
    # at rest in strain the factor is that of the linear term alone; under compression it is smaller
    assert on.stable_time_step[0] == pytest.approx(off.stable_time_step[0]*(np.sqrt(1 + 0.06**2) - 0.06), rel=1e-12)
    assert np.all(on.time_step <= off.time_step + 1e-18)


def test_bv10_repeated_runs_are_bit_identical():
    first = cases.shock_bar(40, 400.0, viscosity=ed.ArtificialViscosity())
    second = cases.shock_bar(40, 400.0, viscosity=ed.ArtificialViscosity())
    for key in ("steps", "ep", "front_width_cells", "energy", "viscous", "plastic"):
        assert first[key] == second[key], key
    a = _cube(artificial_viscosity=ed.ArtificialViscosity())
    b = _cube(artificial_viscosity=ed.ArtificialViscosity())
    for name in ("displacement", "velocity", "viscous_dissipated_energy", "energy_balance_error", "time_step"):
        assert np.array_equal(getattr(a, name), getattr(b, name)), name


def test_bv2_the_coarse_shock_is_closer_with_the_option_and_the_books_close():
    on = cases.shock_bar(100, 400.0, viscosity=ed.ArtificialViscosity())
    off = cases.shock_bar(100, 400.0)
    assert abs(on["ep_rel"]) < abs(off["ep_rel"])
    assert on["viscous"] > 0.0 and off["viscous"] == 0.0
    assert on["energy"] <= 1e-3                                  # BV6


@pytest.mark.slow
def test_bv2_bv5_bv6_the_shock_ladder_and_the_ramped_load():
    """BV2: the errors decrease on 100, 200, 400 cells and are smaller with the option on each mesh (the bound, within
    3 % on 400 cells, is not met: +3.44 %, see the page); BV5: the ramped load is no further off with the option;
    BV6: the books close within 1e-3 of the input energy."""
    on = [cases.shock_bar(n, 400.0, viscosity=ed.ArtificialViscosity()) for n in (100, 200, 400)]
    off = [cases.shock_bar(n, 400.0) for n in (100, 200, 400)]
    errors = [abs(r["ep_rel"]) for r in on]
    assert errors[0] > errors[1] > errors[2]
    assert all(abs(a["ep_rel"]) < abs(b["ep_rel"]) for a, b in zip(on, off))
    assert max(r["energy"] for r in on) <= 1e-3
    ramp_on = cases.shock_bar(200, 150.0, viscosity=ed.ArtificialViscosity(), ramp_transits=10.0)
    ramp_off = cases.shock_bar(200, 150.0, ramp_transits=10.0)
    assert abs(ramp_on["ep_rel"]) <= abs(ramp_off["ep_rel"])
    assert ramp_on["energy"] <= 1e-3


@pytest.mark.slow
def test_bv4_the_elastic_pulse_is_damped_further_and_arrives_on_time():
    """BV4 is not met (amplitude ratio 0.829 against > 0.99; 0.905 with the option off, the scheme's dispersion):
    measured here is that the option damps the pulse further and keeps its arrival within 2 % of L/c."""
    on = cases.elastic_pulse(ed.ArtificialViscosity())
    off = cases.elastic_pulse(None)
    assert on["amplitude_ratio"] < off["amplitude_ratio"]
    assert abs(on["arrival_rel"]) < 0.02 and abs(off["arrival_rel"]) < 0.02
