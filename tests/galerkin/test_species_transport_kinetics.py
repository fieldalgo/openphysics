# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V5 (Robertson, well-mixed), V11 (Jacobian) and V12 (refusals) of the 2D reacting-species verification.

The Robertson reference values are SciPy's Radau at rtol 1e-12 with the analytic Jacobian, as registered
(Radau at rtol 1e-10 and 1e-12 agree to <= 1.2e-11 relative).
"""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin.mesh import rectangle_mesh

TIMES = [0.4, 4.0, 40.0, 400.0, 4e3, 4e4, 4e5]
RADAU = np.array([
    [0.9851721138609878, 3.38639537897485e-05, 0.01479402218522236],
    [0.9055186785842552, 2.2404756875601057e-05, 0.09445891665886953],
    [0.715827068719388, 9.18553476455684e-06, 0.28416374574584746],
    [0.4505186684710805, 3.2229014416744433e-06, 0.5494781086274767],
    [0.1832022577766991, 8.942371252775269e-07, 0.8167968479861731],
    [0.038983377085480844, 1.6217683159096012e-07, 0.9610164607376843],
    [0.0049382745209801526, 1.9849940879545225e-08, 0.9950617056290739]])


def robertson(orders=True):
    o = (lambda d: d) if orders else (lambda d: None)
    return [st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.04, forward_orders=o({"A": 1})),
            st.MassActionReaction(stoichiometry={"B": -1, "C": 1}, forward_rate_constant=3e7, forward_orders=o({"B": 2})),
            st.MassActionReaction(stoichiometry={"B": -1, "A": 1}, forward_rate_constant=1e4,
                                  forward_orders=o({"B": 1, "C": 1}))]


def _run(reactions):
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    species = [st.DilutedSpecies(name=n, diffusion_coefficient=1e-9, elements={"X": 1}) for n in "ABC"]
    return st.solve_species_transport(mesh, species=species, reactions=reactions,
                                      initial_concentration={"A": 1.0, "B": 0.0, "C": 0.0}, time=[0.0] + TIMES,
                                      relative_tolerance=1e-6, concentration_tolerance=1e-12)


def _errors(result):
    got = np.array([[s.concentration[n].mean() for n in "ABC"] for s in result.states[1:]])
    return np.abs(got - RADAU) / np.abs(RADAU)


def test_v5_robertson_against_radau_with_explicit_orders():
    result = _run(robertson())
    rel = _errors(result)
    spread = max(float(np.ptp(s.concentration[n]) / abs(s.concentration[n].mean()))
                 for s in result.states[1:] for n in "ABC")
    element = result.balance["element X"]
    total = 1.0                                                           # mol of X per metre of depth
    print(f"\nV5: max rel A, B, C {rel.max(axis=0)}; steps {result.accepted_steps} accepted, "
          f"{result.rejected_steps} rejected; spread {spread:.2e}; element X drift {element['accumulation']:.2e}")
    assert rel[:, 0].max() <= 1e-4 and rel[:, 2].max() <= 1e-4 and rel[:, 1].max() <= 1e-3
    assert spread <= 1e-12
    assert result.accepted_steps <= 2000
    assert abs(element["accumulation"]) <= 1e-12 * total and abs(element["production"]) <= 1e-12 * total


def test_v5_injection_i9_default_orders_miss_the_bound():
    """I9 (amendment 1): with the default orders (|nu| of the net reactants) the system is another one."""
    rel = _errors(_run(robertson(orders=False)))
    assert rel[:, 0].max() > 1e-4 or rel[:, 1].max() > 1e-3 or rel[:, 2].max() > 1e-4


# ---- V11: the analytic Jacobian against central differences, SUPG's tau frozen ------------------------

def _v11_problem():
    mesh = rectangle_mesh(1.0, 1.0, 6, 5)
    species = [st.DilutedSpecies(name="A", diffusion_coefficient=0.1),
               st.DilutedSpecies(name="B", diffusion_coefficient=[[0.2, 0.05], [0.05, 0.1]]),
               st.DilutedSpecies(name="C", diffusion_coefficient=0.05)]
    reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": -1, "C": 1},
                                       forward_rate_constant=st.ArrheniusRateConstant(pre_exponential_factor=50.0,
                                                                                      activation_energy=8000.0),
                                       reverse_rate_constant=0.5),
                 st.MassActionReaction(stoichiometry={"B": -1, "A": 1}, forward_rate_constant=0.7,
                                       forward_orders={"B": 1, "C": 1})]
    surface = st.MassActionReaction(stoichiometry={"C": -1, "A": 1}, forward_rate_constant=0.3, forward_orders={"C": 1.5})
    kwargs = dict(species=species, reactions=reactions, temperature=300 + 50 * mesh.nodes[:, 0],
                  advection_velocity=lambda x, y: np.stack([1 + 0 * x, 0.5 * y], -1),
                  mass_transfer={"left": {"A": st.MassTransfer(mass_transfer_coefficient=0.7, bulk_concentration=1.0)}},
                  inward_species_flux={"bottom": {"B": 0.2}}, surface_reactions={"top": [surface]})
    return mesh, kwargs


@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v11_jacobian_matches_central_differences(stabilization, monkeypatch):
    mesh, kwargs = _v11_problem()
    kwargs["stabilization"] = stabilization
    N = mesh.nodes.shape[0]
    held = {}
    original = st._Problem.supg_tau

    def frozen(self, c, time):                                            # the registered frozen tau
        held.setdefault("tau", original(self, c, time))
        return held["tau"]
    monkeypatch.setattr(st._Problem, "supg_tau", frozen)
    worst = 0.0
    for seed in range(20 if stabilization == "none" else 5):
        held.clear()
        rng = np.random.default_rng(seed)
        state = {n: 0.2 + rng.random(N) for n in "ABC"}
        _, J, _ = st.species_transport_residual(mesh, concentration=state, **kwargs)
        c = np.concatenate([state[n] for n in "ABC"])
        h = 1e-6
        fd = np.zeros(J.shape)
        for j in range(c.size):
            plus, minus = c.copy(), c.copy()
            plus[j] += h
            minus[j] -= h
            split = lambda v: {n: v[i * N:(i + 1) * N] for i, n in enumerate("ABC")}  # noqa: E731
            fd[:, j] = (st.species_transport_residual(mesh, concentration=split(plus), **kwargs)[0]
                        - st.species_transport_residual(mesh, concentration=split(minus), **kwargs)[0]) / (2 * h)
        dense = J.toarray()
        for i in range(3):
            for k in range(3):
                block = fd[i * N:(i + 1) * N, k * N:(k + 1) * N]
                if np.linalg.norm(block) > 0:
                    worst = max(worst, np.linalg.norm(dense[i * N:(i + 1) * N, k * N:(k + 1) * N] - block)
                                / np.linalg.norm(block))
    print(f"\nV11 {stabilization}: worst per-block relative Frobenius difference {worst:.2e}")
    assert worst <= 1e-6


# ---- V12: refusals ---------------------------------------------------------------------------------------

def _base(**changes):
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0, elements={"X": 1}),
                           st.DilutedSpecies(name="B", diffusion_coefficient=1.0, elements={"X": 1})],
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1.0)],
                  prescribed_concentration={"left": {"A": 1.0}})
    kwargs.update(changes)
    return mesh, kwargs


@pytest.mark.parametrize("change, message", [
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 2}, forward_rate_constant=1.0)]),
     "does not conserve the elements"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=-1.0)]), "positive"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.0)]), "positive"),
    (dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=0.0),
                   st.DilutedSpecies(name="B", diffusion_coefficient=1.0)]), "positive"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1.0,
                                           forward_orders={"A": 0.5})]), "at least 1"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1.0,
                                           forward_orders={"Z": 1})]), "not a species of the system"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "Z": 1}, forward_rate_constant=1.0)]),
     "not a species of the system"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=st.ArrheniusRateConstant(
        pre_exponential_factor=1.0, activation_energy=1e4))]), "needs a temperature"),
    (dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=[[1.0, 2.0], [2.0, 1.0]]),
                   st.DilutedSpecies(name="B", diffusion_coefficient=1.0)]), "positive definite"),
    (dict(advection_velocity=np.zeros((3, 2))), "advection_velocity"),
])
def test_v12_refusals_by_name(change, message):
    mesh, kwargs = _base(**change)
    with pytest.raises((ValueError, TypeError), match=message):
        st.solve_species_transport(mesh, **kwargs)


def test_v12_a_flow_result_on_another_mesh_is_refused():
    from galerkin.stokes import solve_stokes
    other = rectangle_mesh(1.0, 1.0, 3, 3)
    flow = solve_stokes(other, dynamic_viscosity=1.0,
                        prescribed_velocity={"top": (0.0, 0.0), "bottom": (0.0, 0.0)})
    mesh, kwargs = _base(advection_velocity=flow)
    with pytest.raises(ValueError, match="another mesh"):
        st.solve_species_transport(mesh, **kwargs)


@pytest.mark.parametrize("name, value", [("forward_rate_constant", "1 1/s"), ("diffusion_coefficient", "1e-9 m^2/s")])
def test_v12_text_quantities_raise_type_error(name, value):
    """Text is refused when the record is made, before any solve."""
    with pytest.raises(TypeError, match=name):
        if name == "diffusion_coefficient":
            st.DilutedSpecies(name="A", diffusion_coefficient=value)
        else:
            st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=value)


# ---- the stopping test does not depend on the concentration unit --------------------------------------

def _scaled_solve(factor, stabilization):
    """Steady A + B <=> C with every concentration multiplied by ``factor`` (a change of unit, such as
    mol/m^3 to umol/m^3 for 1e6): the second-order constant divides by it, fluxes and bulk values multiply."""
    mesh = rectangle_mesh(1.0, 1.0, 10, 8)
    species = [st.DilutedSpecies(name=n, diffusion_coefficient=d) for n, d in (("A", 0.02), ("B", 0.03), ("C", 0.015))]
    reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": -1, "C": 1}, forward_rate_constant=2.0 / factor,
                                       reverse_rate_constant=0.5, forward_orders={"A": 1, "B": 1},
                                       reverse_orders={"C": 1})]
    # inlet values on the left, natural outflow on the right, mass transfer and a flux on the walls
    result = st.solve_species_transport(
        mesh, species=species, reactions=reactions, advection_velocity=(0.3, 0.0),
        prescribed_concentration={"left": {"A": 1.0 * factor, "B": 0.8 * factor, "C": 0.1 * factor}},
        mass_transfer={"top": {"A": st.MassTransfer(mass_transfer_coefficient=0.4, bulk_concentration=1.2 * factor)}},
        inward_species_flux={"bottom": {"B": 0.05 * factor}}, stabilization=stabilization)
    return result


@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_the_solution_does_not_depend_on_the_concentration_unit(stabilization):
    base, scaled = _scaled_solve(1.0, stabilization), _scaled_solve(1e6, stabilization)
    worst = max(float(np.abs(scaled.concentration[n] / 1e6 - base.concentration[n]).max()
                      / np.abs(base.concentration[n]).max()) for n in "ABC")
    print(f"\nunit change x1e6 ({stabilization}): worst relative difference {worst:.2e}; "
          f"Newton iterations {base.iteration_count} and {scaled.iteration_count}")
    assert worst <= 1e-9
    assert base.iteration_count == scaled.iteration_count


# ---- V10 balances with mass transfer, a surface reaction and the heat of reaction; V11 Newton count ------

def _v9_case(stabilization):
    """The V9 problem (scikit-fem cross-check) on an unperturbed mesh, with a reaction enthalpy."""
    mesh = rectangle_mesh(1.0, 1.0, 12, 10)
    D = {"A": 0.02, "B": 0.03, "C": 0.015}
    return mesh, dict(
        species=[st.DilutedSpecies(name=n, diffusion_coefficient=d) for n, d in D.items()],
        reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": -1, "C": 1}, forward_rate_constant=2.0,
                                         reverse_rate_constant=0.5, forward_orders={"A": 1, "B": 1},
                                         reverse_orders={"C": 1}, reaction_enthalpy=-5e4)],
        advection_velocity=lambda x, y: np.stack([0.4 + 0.2 * y, 0.1 * np.sin(np.pi * x)], -1),
        prescribed_concentration={"right": {"A": 1.0, "B": 0.8, "C": 0.1}},
        mass_transfer={"left": {"A": st.MassTransfer(mass_transfer_coefficient=0.4, bulk_concentration=1.2)}},
        surface_reactions={"top": [st.MassActionReaction(stoichiometry={"C": -1, "A": 1}, forward_rate_constant=0.3,
                                                         forward_orders={"C": 1})]},
        stabilization=stabilization)


def _midpoint_integral(mesh, nodal):
    """Integral of a P1 field by the edge-midpoint rule (exact for P1)."""
    p = mesh.nodes[mesh.triangles]
    d1, d2 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]
    area = 0.5 * np.abs(d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0])
    return float(np.sum(area * nodal[mesh.triangles].mean(axis=1)))


# The velocity enters through a side with a given flux (no inlet value): the warning is expected, and this case
# converges (test_natural_inflow_is_named checks the warning itself).
@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v10_balances_and_reaction_heat_v11_newton_count(stabilization):
    mesh, kwargs = _v9_case(stabilization)
    result = st.solve_species_transport(mesh, **kwargs)
    closures = {}
    for n in "ABC":
        b = result.balance[n]
        scale = max(abs(v) for v in (*b["diffusive_inflow"].values(), *b["advective_inflow"].values(),
                                     b["production"], b["assembled_advection"]))
        closures[n] = abs(b["closure"]) / scale
    heat = _midpoint_integral(mesh, result.reaction_heat_source_density)
    expected = 5e4 * _midpoint_integral(mesh, result.reaction_rate[0])
    print(f"\nV10/V11 {stabilization}: relative closures {closures}; heat {heat:.6e} against {expected:.6e}; "
          f"{result.iteration_count} Newton iterations")
    assert max(closures.values()) <= 1e-10
    assert abs(heat - expected) <= 1e-12 * abs(expected)
    assert result.iteration_count <= 8


# ---- a velocity entering where a species has no inlet value is named ------------------------------------

def _inflow_case(prescribed=None, **boundary):
    mesh = rectangle_mesh(1.0, 1.0, 6, 6)
    return st.solve_species_transport(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=0.1),
                       st.DilutedSpecies(name="B", diffusion_coefficient=0.1)],
        advection_velocity=(0.5, 0.0), prescribed_concentration=prescribed or {"right": {"A": 0.0, "B": 0.0}},
        **boundary)


def test_natural_inflow_is_named():
    with pytest.warns(st.InflowWithoutInletValueWarning, match=r"'left' \(no prescribed concentration or mass "
                                                                r"transfer for A, B\)"):
        _inflow_case()
    with pytest.warns(st.InflowWithoutInletValueWarning, match=r"'left' \(no prescribed concentration or mass "
                                                                r"transfer for B\)"):
        _inflow_case(mass_transfer={"left": {"A": st.MassTransfer(mass_transfer_coefficient=0.5,
                                                                  bulk_concentration=1.0)}})


def test_an_inlet_value_on_every_species_gives_no_warning():
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error", st.InflowWithoutInletValueWarning)
        _inflow_case(mass_transfer={"left": {n: st.MassTransfer(mass_transfer_coefficient=0.5, bulk_concentration=1.0)
                                             for n in "AB"}})
        _inflow_case(prescribed={"left": {"A": 1.0, "B": 1.0}, "right": {"A": 0.0, "B": 0.0}})
