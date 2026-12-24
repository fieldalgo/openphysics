# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D thermoelectric conduction: contract, refusals, global balance and the discrete equations.

Accuracy against independent solutions is in test_thermoelectric3d_references.py.
"""
import numpy as np
import pytest

from thermoelectric3d_cases import CONSTANT, bar, layered_bar, on_faces
from galerkin import Mesh3D, box_mesh
from galerkin import thermoelectric3d as module
from galerkin.steady_joule_heat3d import solve_steady_temperature_joule_heat_3d
from galerkin.temperature_joule_heating import ConductivityModel
from galerkin.thermal import ThermalConductivityModel
from galerkin.thermoelectric3d import (SeebeckModel, ThermoelectricConvergenceError, solve_steady_thermoelectric_3d
                                       as solve)

RANGE = (100., 900.)
MODELS = dict(
    electrical_conductivity=ConductivityModel(lambda t: 1e5*(300/t)**1.7, RANGE),
    thermal_conductivity=ThermalConductivityModel(lambda t: 1.5 - 2e-3*(t-300) + 2e-5*(t-300)**2, RANGE),
    seebeck_coefficient=SeebeckModel(lambda t: 2e-4 + 4e-7*(t-300) - 1e-9*(t-300)**2, RANGE,
                                     lambda t: 4e-7 - 2e-9*(t-300)))


def balance(result):
    """Recomputed from the public fields: net heat in + electric power, over the absolute rates."""
    parts = np.concatenate([result.reaction_heat_rate, -result.outward_convective_heat_rate,
                            -result.outward_prescribed_heat_rate])
    volts = result.terminal_electric_potential
    power = [volts[t]*i for t, i in result.inward_current.items()]
    return abs(parts.sum() + sum(power))/(np.abs(parts).sum() + np.abs(power).sum())


def mixed_problem():
    """Two materials with different laws, a held face, convection and a flux: three natural and two terminals."""
    mesh = layered_bar([6e-4, 1.6e-3], [4, 6], ["p", "n"])
    laws = {name: {"p": law, "n": constant} for (name, law), constant in zip(MODELS.items(), (6e4, 2.5, -1.4e-4))}
    return dict(mesh=mesh, **laws, prescribed_temperature=on_faces(mesh, x0=310.), initial_temperature=310.,
                prescribed_electric_potential={"x0": 0.}, inward_current={"x1": -.3},
                convection={"x1": (4000., 290.), "y0": (50., 295.)}, inward_heat_flux={"z1": 2000.})


def test_global_energy_balance():
    problems = [mixed_problem()]
    mesh = bar(8)
    for current in (0., .5, -1.):
        problems.append(dict(mesh=mesh, **MODELS, prescribed_temperature=on_faces(mesh, x0=280., x1=320.),
                             initial_temperature=300., prescribed_electric_potential={"x1": 0.},
                             inward_current={"x0": current}))
    for problem in problems:
        result = solve(**problem)
        assert balance(result) <= 1e-10
        assert result.relative_conservation_residual <= 1e-10
        assert abs(sum(result.inward_current.values())) <= 1e-10*max(map(abs, result.inward_current.values()), default=0) + 1e-15


def test_jacobian_matches_central_differences(monkeypatch):
    kept = []
    monkeypatch.setattr(module, "_System", _keeping(module._System, kept))
    result = solve(**mixed_problem())
    system, n = kept[0], result.temperature.size
    rng = np.random.default_rng(3)
    state = np.concatenate([result.electric_potential + 1e-3*rng.standard_normal(n),
                            result.temperature + 5*rng.standard_normal(n)])

    def rates(x):
        return np.concatenate(system.residual(system.fields(x[:n], x[n:]), x[:n], x[n:])[:2])

    jacobian = system.jacobian(system.fields(state[:n], state[n:]), state[:n]).tocsr()
    for block, size in ((slice(0, n), 1e-6), (slice(n, 2*n), 1e-2)):
        direction = np.zeros(2*n)
        direction[block] = size*rng.standard_normal(n)
        exact = jacobian@direction
        difference = (rates(state + direction) - rates(state - direction))/2
        for rows in (slice(0, n), slice(n, 2*n)):
            assert np.linalg.norm(exact[rows] - difference[rows]) <= 1e-7*np.linalg.norm(exact[rows])


def _keeping(cls, kept):
    class Kept(cls):
        def __init__(self, *args):
            super().__init__(*args)
            kept.append(self)
    return Kept


def test_newton_converges_quadratically():
    problem = mixed_problem()
    changes = [r.temperature_change for r in solve(**problem).history]
    falling = [c for c in changes if c > 1e-9]
    assert len(falling) >= 3
    assert np.log(falling[-1]/falling[-2])/np.log(falling[-2]/falling[-3]) >= 1.8, changes


def test_zero_seebeck_is_the_joule_heating_solve():
    mesh = bar(8)
    held = on_faces(mesh, x0=300., x1=320.)
    volts = {"x0": .1, "x1": 0.}
    common = dict(electrical_conductivity=MODELS["electrical_conductivity"], thermal_conductivity=1.5,
                  prescribed_temperature=held, initial_temperature=300., prescribed_electric_potential=volts)
    ours = solve(mesh, seebeck_coefficient=0., **common)
    joule = solve_steady_temperature_joule_heat_3d(mesh, temperature_tolerance=1e-10, relative_tolerance=1e-12,
                                                   method="newton", **common)
    assert np.max(np.abs(ours.temperature - joule.heat.temperature)) <= 1e-7
    for tag in volts:
        assert ours.inward_current[tag] == pytest.approx(joule.electric.inward_current[tag], rel=1e-9)


@pytest.mark.parametrize("axis, split", [(0, 1e-3), (1, 5e-4)])
def test_onsager_reciprocity(axis, split):
    """T dI_a/dT_b = dQ_b/dV_a at a uniform temperature, for two contacts of an unsymmetric block of two materials
    one after the other (axis 0) or side by side (axis 1), where S differs between parallel current paths."""
    grid = box_mesh(2e-3, 1e-3, 1e-3, 6, 4, 4)
    tags = dict(grid.tagged_faces)
    top = tags.pop("z1")
    near = grid.nodes[top].mean(axis=1)[:, 0] < 6e-4
    tags.update(patch=top[near], rest=top[~near])
    regions = (grid.nodes[grid.tets].mean(axis=1)[:, axis] > split).astype(int)
    mesh = Mesh3D(grid.nodes, grid.tets, regions=regions, region_names=["p", "n"], tagged_faces=tags)
    laws = dict(electrical_conductivity={"p": 1e5, "n": 4e4}, thermal_conductivity={"p": 1.5, "n": 3.},
                seebeck_coefficient={"p": 2e-4, "n": -1e-4})

    def at(volt, kelvin):
        return solve(mesh, **laws, prescribed_temperature=on_faces(mesh, patch=300., x1=300. + kelvin),
                     initial_temperature=300., prescribed_electric_potential={"patch": volt, "x1": 0.})

    dv, dt = 1e-6, 1e-2
    seebeck = 300.*(at(0., dt).inward_current["patch"] - at(0., -dt).inward_current["patch"])/(2*dt)
    peltier = (at(dv, 0.).reaction_heat_rate_on("x1") - at(-dv, 0.).reaction_heat_rate_on("x1"))/(2*dv)
    assert abs(peltier) > 0
    assert seebeck == pytest.approx(peltier, rel=1e-6)


@pytest.mark.parametrize("length", [1e-9, 1e-6, 1e-3, 1e3])
def test_the_unit_of_length_does_not_change_the_answer(length):
    def run(size):
        mesh = bar(6, length=size)
        return solve(mesh, **MODELS, prescribed_temperature=on_faces(mesh, x0=300., x1=350.), initial_temperature=320.,
                     prescribed_electric_potential={"x0": .05, "x1": 0.})

    unit, scaled = run(1.), run(length)
    assert np.max(np.abs(scaled.temperature/unit.temperature - 1)) <= 1e-9
    assert scaled.inward_current["x0"]/length == pytest.approx(unit.inward_current["x0"], rel=1e-9)
    for tag in ("x0", "x1"):
        assert scaled.reaction_heat_rate_on(tag)/length == pytest.approx(unit.reaction_heat_rate_on(tag), rel=1e-9)
    assert len(scaled.history) == len(unit.history)


@pytest.mark.parametrize("factor", [1e-6, 1e6])
def test_scaling_both_conductivities_keeps_the_fields(factor):
    mesh = bar(6)

    def run(c):
        return solve(mesh, electrical_conductivity=1e5*c, thermal_conductivity=1.5*c, seebeck_coefficient=2e-4,
                     prescribed_temperature=on_faces(mesh, x0=300., x1=350.), initial_temperature=320.,
                     prescribed_electric_potential={"x0": .05, "x1": 0.})

    one, other = run(1.), run(factor)
    assert np.max(np.abs(other.temperature/one.temperature - 1)) <= 1e-9
    assert np.max(np.abs(other.electric_potential - one.electric_potential)) <= 1e-9*.05


@pytest.mark.parametrize("a", [1e-6, 1e6])
def test_the_unit_of_voltage_does_not_change_the_temperature(a):
    mesh = bar(6)

    def run(c):
        return solve(mesh, electrical_conductivity=ConductivityModel(lambda t: 1e5*(300/t)**1.7/c**2, RANGE),
                     thermal_conductivity=1.5, seebeck_coefficient=2e-4*c,
                     prescribed_temperature=on_faces(mesh, x0=300., x1=350.), initial_temperature=320.,
                     prescribed_electric_potential={"x0": .05*c, "x1": 0.})

    one, other = run(1.), run(a)
    assert np.max(np.abs(other.temperature/one.temperature - 1)) <= 1e-9
    assert other.inward_current["x0"]*a == pytest.approx(one.inward_current["x0"], rel=1e-9)


def test_a_common_potential_offset_changes_no_rate():
    mesh = bar(6)

    def run(offset):
        return solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x0=300., x1=350.), initial_temperature=300.,
                     prescribed_electric_potential={"x0": .05 + offset, "x1": offset})

    low, high = run(0.), run(1024.)
    assert high.inward_electric_power == pytest.approx(low.inward_electric_power, rel=1e-10)
    assert np.allclose(high.temperature, low.temperature, rtol=1e-12, atol=0)


# --- no steady state: an error, never a result -------------------------------------------------------

def test_a_current_without_a_positive_temperature_is_an_error():
    """Beyond 2.571 A the closed form of this two-material bar has no positive temperature (3 A: -6300 K)."""
    mesh = layered_bar([8e-4, 1.6e-3], [8, 8], ["a", "b"])
    with pytest.raises(ThermoelectricConvergenceError, match="no steady state") as caught:
        solve(mesh, electrical_conductivity={"a": 1e5, "b": 5e4}, thermal_conductivity={"a": 1.5, "b": 3.},
              seebeck_coefficient={"a": 2e-4, "b": -1.5e-4}, prescribed_temperature=on_faces(mesh, x0=300., x1=300.),
              initial_temperature=300., prescribed_electric_potential={"x1": 0.}, inward_current={"x0": 3.})
    assert caught.value.last_temperature.min() > 0


def test_a_reversed_current_past_the_conductance_is_an_error():
    """An insulated cold end at I < -K/S = -0.75 A: the closed form at -0.8 A is about -7700 K."""
    mesh = bar(16)
    with pytest.raises(ThermoelectricConvergenceError, match="no steady state"):
        solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x1=300.), initial_temperature=300.,
              prescribed_electric_potential={"x1": 0.}, inward_current={"x0": -.8})


@pytest.mark.parametrize("electric, thermal", [(600., 250.), (1e5, 1e4)])
def test_an_insulated_metal_plate_does_not_shorten_the_newton_steps(electric, thermal):
    """The current leaves through a plate that conducts far better than the leg. Its temperature follows from K, S, R
    and I alone: (K + S I) T = K Th + I^2 R/2 with I positive out of the cold plate."""
    side, length, current = 4e-4, 1.6e-3, .2
    mesh = layered_bar([4e-4, 4e-4 + length], [2, 8], ["plate", "leg"], side=side)
    result = solve(mesh, electrical_conductivity={"plate": 1e5*electric, "leg": 1e5},
                   thermal_conductivity={"plate": 1.5*thermal, "leg": 1.5}, seebeck_coefficient={"plate": 0., "leg": 2e-4},
                   prescribed_temperature=on_faces(mesh, x1=300.), initial_temperature=300.,
                   prescribed_electric_potential={"x1": 0.}, inward_current={"x0": current})
    conductance, resistance = 1.5*side**2/length, length/(1e5*side**2)
    cold = (conductance*300. + .5*current**2*resistance)/(conductance + 2e-4*current)
    assert cold < 260.
    assert abs(result.temperature.min() - cold) <= .01*(300. - cold)
    assert len(result.history) <= 6


def test_thermal_runaway_is_an_error():
    """delta = 1 is past the critical 0.878458 of k T'' + j^2/sigma0 exp((T - 300)/50) = 0."""
    mesh = bar(16)
    law = ConductivityModel(lambda t: 1e5*np.exp(-(t-300)/50), (1., 5000.), lambda t: -2e3*np.exp(-(t-300)/50))
    with pytest.raises(ThermoelectricConvergenceError, match="no steady state") as caught:
        solve(mesh, electrical_conductivity=law, thermal_conductivity=1.5, seebeck_coefficient=0.,
              prescribed_temperature=on_faces(mesh, x0=300., x1=300.), initial_temperature=300.,
              prescribed_electric_potential={"x1": 0.}, inward_current={"x0": .5477225575051661})
    assert len(caught.value.history) >= 1


# --- floating parts and other refusals ---------------------------------------------------------------

def two_bars(names=("left", "right")):
    one = bar(3)
    nodes = np.vstack([one.nodes, one.nodes + [0., 1e-3, 0.]])
    shift = one.num_nodes
    tags = {f"{t}_{side}": f + s for side, s in (("a", 0), ("b", shift)) for t, f in one.tagged_faces.items()}
    regions = dict(regions=np.repeat([0, 1], one.num_tets), region_names=list(names)) if names else {}
    return Mesh3D(nodes, np.vstack([one.tets, one.tets + shift]), tagged_faces=tags, **regions)


@pytest.mark.parametrize("electric", [
    dict(inward_current={"x0": 1., "x1": -1.}), dict(external_resistor={("x0", "x1"): .1}), dict()])
def test_a_body_without_a_potential_reference_is_refused(electric):
    mesh = bar(3)
    named = "region 'domain' with terminals 'x0', 'x1'" if electric else "region 'domain'"
    with pytest.raises(ValueError, match=f"{named}.*floats.*electric potential"):
        solve(mesh, **CONSTANT, prescribed_temperature=on_faces(mesh, x0=300.), initial_temperature=300., **electric)


def test_a_floating_part_is_named_by_its_region():
    mesh = two_bars()
    base = dict(mesh=mesh, **CONSTANT, initial_temperature=300.)
    warm = on_faces(mesh, x0_a=300., x0_b=300.)
    with pytest.raises(ValueError, match="region 'right'.*floats.*electric potential"):
        solve(**base, prescribed_temperature=warm, prescribed_electric_potential={"x0_a": 0.},
              inward_current={"x0_b": 1., "x1_b": -1.})
    with pytest.raises(ValueError, match="region 'right'.*floats.*reference for its temperature"):
        solve(**base, prescribed_temperature=on_faces(mesh, x0_a=300.), convection={"x1_b": (0., 300.)},
              prescribed_electric_potential={"x0_a": 0., "x0_b": 0.})
    # the resistor carries the potential reference to the other part
    joined = solve(**base, prescribed_temperature={**warm, **on_faces(mesh, x1_a=350., x1_b=350.)},
                   prescribed_electric_potential={"x0_a": 0., "x0_b": 0.}, external_resistor={("x1_a", "x1_b"): .1})
    assert abs(joined.resistor_power) <= 1e-20


def test_absolute_temperatures_only():
    mesh = bar(3)
    good = dict(prescribed_temperature=on_faces(mesh, x0=300.), initial_temperature=300.,
                prescribed_electric_potential={"x0": 0.})
    for bad in (dict(prescribed_temperature=on_faces(mesh, x0=-20.)), dict(prescribed_temperature=on_faces(mesh, x0=0.)),
                dict(initial_temperature=0.), dict(convection={"x1": (10., -5.)})):
        with pytest.raises(ValueError, match="absolute temperature in K"):
            solve(mesh, **CONSTANT, **{**good, **bad})
    with pytest.raises(TypeError, match="SI numbers only"):
        solve(mesh, **CONSTANT, **{**good, "initial_temperature": "25 degC"})


@pytest.mark.parametrize("change, words", [
    (dict(electrical_conductivity=0.), "must be a finite scalar > 0"),
    (dict(seebeck_coefficient={"a": 1e-4}), "must match mesh.region_names"),
    (dict(inward_current={"x0": 1.}), "both a prescribed potential and a prescribed current"),
    (dict(inward_current={"y0": 1.}), "shares nodes"),
    (dict(inward_current={"nowhere": 1.}), "nonempty exterior face tag"),
    (dict(external_resistor={("x0", "x1"): 0.}), "external_resistor"),
    (dict(external_resistor={("x0", "x0"): 1.}), "two different"),
    (dict(external_resistor={("x0", "x1"): 1.}, inward_current={"x1": 1.}), "current and the external resistor"),
])
def test_refusals(change, words):
    mesh = bar(3)
    problem = dict(CONSTANT, prescribed_temperature=on_faces(mesh, x0=300.), initial_temperature=300.,
                   prescribed_electric_potential={"x0": 0.})
    with pytest.raises(ValueError, match=words):
        solve(mesh, **{**problem, **change})


def test_a_state_outside_a_material_range_is_an_error():
    mesh = bar(3)
    narrow = SeebeckModel(lambda t: 2e-4 + 0*t, (290., 310.))
    with pytest.raises(ThermoelectricConvergenceError, match="outside"):
        solve(mesh, electrical_conductivity=1e5, thermal_conductivity=1.5, seebeck_coefficient=narrow,
              prescribed_temperature=on_faces(mesh, x0=300., x1=350.), initial_temperature=300.,
              prescribed_electric_potential={"x0": 0.})


def test_inputs_stay_unchanged_and_results_are_read_only():
    problem = mixed_problem()
    nodes = problem["mesh"].nodes.copy()
    result = solve(**problem)
    assert np.array_equal(problem["mesh"].nodes, nodes)
    for name in ("temperature", "electric_potential", "heat_flux", "reaction_heat_rate"):
        assert not getattr(result, name).flags.writeable
    assert result.units["seebeck_coefficient"] == "V/K"


def test_a_face_tag_as_a_temperature_key_says_what_to_write():
    mesh = box_mesh(1e-3, 1e-3, 1e-3, 1, 1, 1)
    inputs = dict(electrical_conductivity=1e5, thermal_conductivity=1.5, seebeck_coefficient=2e-4,
                  initial_temperature=300.0, prescribed_electric_potential={"x1": 0.0}, inward_current={"x0": 0.5})
    with pytest.raises(ValueError, match="maps node numbers to K, not the face tag 'x0'"):
        module.solve_steady_thermoelectric_3d(mesh, prescribed_temperature={"x0": 280.0, "x1": 300.0}, **inputs)
