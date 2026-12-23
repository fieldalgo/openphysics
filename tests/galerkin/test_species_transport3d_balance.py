# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S4, S4c and S5 of the 3D reacting-species verification: balances (registration, amendment 1 items 5-7).

S4: the per-species closure of every S1-S3 run and of a surface-reaction case, with the 3D module's Newton tolerance
set to 1e-12 by the test (amendment 1 item 6): steady <= 1e-10 of the largest balance term, a transient run's total
<= 1e-9. S4c: integration by parts with a solenoidal, exactly quadratic P2 velocity, u = (1 + y^2, z^2, x^2), from
galerkin.stokes3d on the unit cube n = 4 and 8; |integration_by_parts_defect| and the divergence term <= 1e-12 of the
largest balance term. S5: atoms in a closed box (all faces natural), A + B -> C with element compositions, from
uneven initial fields over 10 time constants: each element's total changes by <= 1e-10 of it, and the element
balance table closes to 1e-10 (of the element's total: in a closed box every term of the table is about 0, as in
S3d, whose element closure is judged against the 1 mol total).

S4c's flow was changed before the run, because solve_stokes_3d refuses u prescribed on all six faces of box_mesh
n = 4, 8 (tetrahedra with all four vertices on the fully prescribed boundary, a local loss of inf-sup stability). The
mixed Dirichlet/traction split was fixed before the run: u on the inflow faces x0, y0 and z0, the exact traction
mu (grad u + grad u^T) n (p = 0) on x1, y1 and z1, the registered body force -mu (2, 2, 2); the P2 values equal u to
1e-12 (checked first), as the registered flow's would. The gate is unchanged; the change was approved as an amendment.

Marked slow to keep the default run within its budget, the gates unchanged: S4 on the S3a runs (about 12 s), on the
S3b and S3c runs (minutes) and on the surface-reaction case (about 20 s), and S4c at n = 8 (about 4 s).
"""
import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh3d import box_mesh
from species_transport3d_cases import (S1_LEVELS, S3B_REFERENCE, S3B_STEPS, S3C_LEVELS, S3_LEVELS, closure_share,
                                       s1_run, s3a_run, s3b_run, s3c_run)


@pytest.fixture
def tight(monkeypatch):
    """The Newton tolerance of the closure gates (amendment 1 item 6); the shipped one stays 1e-10."""
    monkeypatch.setattr(st3, "NEWTON_TOLERANCE", 1e-12)


def _steady_share(result):
    return max(closure_share(result.balance[n]) for n in result.species)


@pytest.mark.parametrize("peclet", [1.0, 10.0])
def test_s4_closure_of_the_s1_runs(peclet, tight, record_property):
    shares = [_steady_share(s1_run(peclet, level)[1]) for level in S1_LEVELS]
    record_property("closures", shares)
    assert max(shares) <= 1e-10, shares


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_s4_closure_of_the_s3a_runs(stabilization, tight, record_property):
    shares = [_steady_share(s3a_run(n, stabilization)[1]) for n in S3_LEVELS]
    record_property("closures", shares)
    assert max(shares) <= 1e-10, shares


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.parametrize("half", ["i", "ii"])
def test_s4_closure_of_the_s3b_runs(half, tight, record_property):
    shares, man = [], None
    for steps in (*S3B_STEPS, S3B_REFERENCE):
        _, result, man = s3b_run(half, steps, man)
        shares.append(max(closure_share(result.balance[n]) for n in "ABC"))
    record_property("closures", shares)
    assert max(shares) <= 1e-9, shares


@pytest.mark.slow
@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
def test_s4_closure_of_the_s3c_runs(tight, record_property):
    shares = [closure_share(s3c_run(n)[1].balance["A"]) for n in S3C_LEVELS]
    record_property("closures", shares)
    assert max(shares) <= 1e-9, shares


def _surface_case(time=None):
    """A + surface reaction: A enters at x0 (c = 1), flows along x, reacts to B on the wall z0 (A -> B, 0.2 m/s) and
    B decays in the volume (0.5 1/s)."""
    mesh = box_mesh(1.0, 0.5, 0.5, 8, 4, 4)
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=0.05),
                           st.DilutedSpecies(name="B", diffusion_coefficient=0.03)],
                  reactions=[st.MassActionReaction(stoichiometry={"B": -1}, forward_rate_constant=0.5)],
                  surface_reactions={"z0": [st.MassActionReaction(stoichiometry={"A": -1, "B": 1},
                                                                  forward_rate_constant=0.2)]},
                  advection_velocity=(0.3, 0.0, 0.0), prescribed_concentration={"x0": {"A": 1.0, "B": 0.0}})
    if time is not None:
        kwargs.update(time=time, initial_concentration={"A": 0.0, "B": 0.0})
    return st3.solve_species_transport_3d(mesh, **kwargs)


@pytest.mark.slow
def test_s4_closure_of_a_surface_reaction_case(tight, record_property):
    steady = _surface_case()
    transient = _surface_case(time=np.linspace(0.0, 2.0, 5))
    shares = {"steady": _steady_share(steady), "transient": max(closure_share(transient.balance[n]) for n in "AB")}
    surface = steady.balance["B"]["diffusive_inflow"]["z0"]
    record_property("closures", shares)
    record_property("surface_production_of_B", surface)
    assert surface > 0                                                     # the surface reaction feeds B
    assert shares["steady"] <= 1e-10 and shares["transient"] <= 1e-9, shares


# ---- S4c ------------------------------------------------------------------------------------------------------

def _quadratic(p):
    return np.stack([1 + p[:, 1] ** 2, p[:, 2] ** 2, p[:, 0] ** 2], axis=-1)


def _traction(normal):
    n = np.asarray(normal, dtype=float)

    def traction(p):
        grad = np.zeros((len(p), 3, 3))                                  # grad[:, i, j] = d u_i / d x_j
        grad[:, 0, 1], grad[:, 1, 2], grad[:, 2, 0] = 2 * p[:, 1], 2 * p[:, 2], 2 * p[:, 0]
        return (grad + np.transpose(grad, (0, 2, 1))) @ n                 # mu = 1, p = 0
    return traction


def s4c_flow(n):
    from galerkin.stokes3d import solve_stokes_3d
    mesh = box_mesh(1.0, 1.0, 1.0, n, n, n)
    flow = solve_stokes_3d(mesh, dynamic_viscosity=1.0, prescribed_velocity={t: _quadratic for t in ("x0", "y0", "z0")},
                           traction={"x1": _traction((1, 0, 0)), "y1": _traction((0, 1, 0)),
                                     "z1": _traction((0, 0, 1))},
                           body_force_density=(-2.0, -2.0, -2.0))
    return mesh, flow


@pytest.mark.parametrize("n", [4, pytest.param(8, marks=pytest.mark.slow)])
def test_s4c_integration_by_parts_with_a_solenoidal_p2_velocity(n, record_property):
    mesh, flow = s4c_flow(n)
    p2_error = float(np.abs(flow.velocity - _quadratic(flow.mesh.nodes)).max())
    assert p2_error <= 1e-12, p2_error                                     # the P2 field is u
    result = st3.solve_species_transport_3d(
        mesh, species=[st.DilutedSpecies(name="A", diffusion_coefficient=1.0)],
        reactions=[st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0)],
        advection_velocity=flow, prescribed_concentration={tag: {"A": 1.0} for tag in ("x0", "y0", "z0")})
    b = result.balance["A"]
    terms = [abs(v) for v in (*b["diffusive_inflow"].values(), *b["advective_inflow"].values(), b["production"],
                              b["assembled_advection"])]
    defect = abs(b["integration_by_parts_defect"]) / max(terms)
    divergence = abs(b["divergence_term"]) / max(terms)
    record_property("p2_error", p2_error)
    record_property("defect", defect)
    record_property("divergence", divergence)
    print(f"\nS4c n={n}: P2 {p2_error:.2e}, defect {defect:.2e}, divergence term {divergence:.2e}")
    assert defect <= 1e-12 and divergence <= 1e-12, (defect, divergence)


# ---- S5 -------------------------------------------------------------------------------------------------------

S5_RATE = 1.0                                                            # 1/s per mol/m^3: time constant about 1 s


def s5_run():
    mesh = box_mesh(1.0, 1.0, 1.0, 4, 4, 4)
    species = [st.DilutedSpecies(name="A", diffusion_coefficient=0.01, elements={"X": 1}),
               st.DilutedSpecies(name="B", diffusion_coefficient=0.02, elements={"Y": 1}),
               st.DilutedSpecies(name="C", diffusion_coefficient=0.005, elements={"X": 1, "Y": 1})]
    reaction = st.MassActionReaction(stoichiometry={"A": -1, "B": -1, "C": 1}, forward_rate_constant=S5_RATE)
    initial = {"A": lambda p: 1.0 + 0.5 * np.cos(np.pi * p[:, 0]),
               "B": lambda p: 0.8 + 0.4 * np.cos(np.pi * p[:, 1]) * np.cos(np.pi * p[:, 2]),
               "C": lambda p: 0.1 + 0.05 * p[:, 0] * p[:, 2]}
    result = st3.solve_species_transport_3d(mesh, species=species, reactions=[reaction], initial_concentration=initial,
                                            time=np.linspace(0.0, 10.0 / S5_RATE, 11))
    return mesh, result


def element_totals(mesh, state):
    p = mesh.nodes[mesh.tets]
    volume = np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6.0
    total = {n: float(np.sum(volume / 4.0 * state.concentration[n][mesh.tets].sum(axis=1))) for n in "ABC"}
    return {"X": total["A"] + total["C"], "Y": total["B"] + total["C"]}


def test_s5_atoms_are_conserved_in_a_closed_box(tight, record_property):
    mesh, result = s5_run()
    first = element_totals(mesh, result.states[0])
    change = max(abs(element_totals(mesh, s)[e] - first[e]) / first[e] for s in result.states for e in "XY")
    tables = {e: result.balance[f"element {e}"] for e in "XY"}
    closures = {e: abs(t["closure"]) / first[e] for e, t in tables.items()}
    species_closures = {n: abs(result.balance[n]["closure"]) / first["X" if n == "A" else "Y"] for n in "ABC"}
    converted = 1.0 - result.states[-1].concentration["A"].mean() / result.states[0].concentration["A"].mean()
    record_property("total_change", change)
    record_property("element_closures", closures)
    record_property("species_closures", species_closures)
    record_property("steps", [result.accepted_steps, result.rejected_steps])
    print(f"\nS5: element totals change {change:.2e}, element closures {closures}, A converted {converted:.3f}, "
          f"steps {result.accepted_steps} accepted, {result.rejected_steps} rejected")
    assert converted > 0.5                                                 # the reaction ran
    assert change <= 1e-10, change
    assert max(closures.values()) <= 1e-10, closures
