# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S3d (adaptive stepping, Robertson's kinetics) and S9 (refusals and warnings) of the 3D reacting-species
verification.

S3d (amendment 1 item 9): V5 of the 2D page on box_mesh(1, 1, 1, 2, 2, 2): V5's reactions with explicit orders,
D = 1e-9 m^2/s, all faces natural, A = 1 and B = C = 0 at first, the output times 0.4 to 4e5 s, relative_tolerance
1e-6, concentration_tolerance 1e-12, adaptive steps. Against V5's Radau table: A, C <= 1e-4 and B <= 1e-3 relative;
the spread across nodes <= 1e-12; <= 2000 accepted steps; the element X closure <= 1e-12 of the 1 mol total.
Against the 2D V5 run (the same settings on a 2 x 2 square): each output within the same bounds. Both runs' step
counts are reported.

S9: each refusal and warning of the 2D engine, by name, on a tetrahedral mesh; and the 3D-only refusals.
"""
import warnings

import numpy as np
import pytest

from galerkin import species_transport as st
from galerkin import species_transport3d as st3
from galerkin.mesh import rectangle_mesh
from galerkin.mesh3d import Mesh3D, box_mesh

TIMES = [0.4, 4.0, 40.0, 400.0, 4e3, 4e4, 4e5]
# V5's table: SciPy's Radau at rtol 1e-12 with the analytic Jacobian (tests/galerkin/test_species_transport_kinetics.py)
RADAU = np.array([
    [0.9851721138609878, 3.38639537897485e-05, 0.01479402218522236],
    [0.9055186785842552, 2.2404756875601057e-05, 0.09445891665886953],
    [0.715827068719388, 9.18553476455684e-06, 0.28416374574584746],
    [0.4505186684710805, 3.2229014416744433e-06, 0.5494781086274767],
    [0.1832022577766991, 8.942371252775269e-07, 0.8167968479861731],
    [0.038983377085480844, 1.6217683159096012e-07, 0.9610164607376843],
    [0.0049382745209801526, 1.9849940879545225e-08, 0.9950617056290739]])
BOUNDS = np.array([1e-4, 1e-3, 1e-4])


def robertson():
    return [st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.04, forward_orders={"A": 1}),
            st.MassActionReaction(stoichiometry={"B": -1, "C": 1}, forward_rate_constant=3e7, forward_orders={"B": 2}),
            st.MassActionReaction(stoichiometry={"B": -1, "A": 1}, forward_rate_constant=1e4,
                                  forward_orders={"B": 1, "C": 1})]


def _robertson_run(solve, mesh):
    species = [st.DilutedSpecies(name=n, diffusion_coefficient=1e-9, elements={"X": 1}) for n in "ABC"]
    return solve(mesh, species=species, reactions=robertson(), initial_concentration={"A": 1.0, "B": 0.0, "C": 0.0},
                 time=[0.0] + TIMES, relative_tolerance=1e-6, concentration_tolerance=1e-12)


def _means(result):
    return np.array([[s.concentration[n].mean() for n in "ABC"] for s in result.states[1:]])


@pytest.mark.slow
def test_s3d_robertson_with_adaptive_steps(record_property):
    """Marked slow (about 8 s) to keep the default run within its budget; the gate is unchanged."""
    three = _robertson_run(st3.solve_species_transport_3d, box_mesh(1.0, 1.0, 1.0, 2, 2, 2))
    two = _robertson_run(st.solve_species_transport, rectangle_mesh(1.0, 1.0, 2, 2))
    got, planar = _means(three), _means(two)
    against_radau = (np.abs(got - RADAU) / np.abs(RADAU)).max(axis=0)
    against_2d = (np.abs(got - planar) / np.abs(planar)).max(axis=0)
    spread = max(float(np.ptp(s.concentration[n]) / abs(s.concentration[n].mean()))
                 for s in three.states[1:] for n in "ABC")
    element = three.balance["element X"]
    record_property("against_radau", against_radau.tolist())
    record_property("against_2d", against_2d.tolist())
    record_property("spread", spread)
    record_property("steps_3d", [three.accepted_steps, three.rejected_steps])
    record_property("steps_2d", [two.accepted_steps, two.rejected_steps])
    record_property("element_x", {k: element[k] for k in ("closure", "accumulation", "production")})
    print(f"\nS3d: against Radau {against_radau}, against 2D {against_2d}, spread {spread:.2e}; steps 3D "
          f"{three.accepted_steps}/{three.rejected_steps}, 2D {two.accepted_steps}/{two.rejected_steps}; element X "
          f"closure {element['closure']:.2e}")
    assert np.all(against_radau <= BOUNDS), against_radau
    assert np.all(against_2d <= BOUNDS), against_2d
    assert spread <= 1e-12
    assert three.accepted_steps <= 2000
    assert abs(element["closure"]) <= 1e-12 * 1.0                        # mol of X in the 1 m^3 box


# ---- S9: refusals and warnings ----------------------------------------------------------------------------------

def species(*names, elements=None):
    return [st.DilutedSpecies(name=n, diffusion_coefficient=1e-9, elements=None if elements is None else elements[n])
            for n in names]


def small():
    return box_mesh(0.01, 0.002, 0.002, 6, 1, 1)


def a_to_b(reverse=None):
    return st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1e-4,
                                 reverse_rate_constant=reverse)


def test_s9_an_undetermined_steady_level_is_refused():
    with pytest.raises(ValueError, match="species 'B' has no sink"):
        st3.solve_species_transport_3d(small(), species=species("A", "B"), reactions=[a_to_b()],
                                       prescribed_concentration={"x0": {"A": 1.0}})
    with pytest.raises(ValueError, match="the combination A \\+ B is conserved"):
        st3.solve_species_transport_3d(small(), species=species("A", "B"), reactions=[a_to_b(2e-4)])


def test_s9_a_drifted_level_is_not_reported_as_converged(monkeypatch):
    """With the level rule switched off, A -> B with only A held is still refused: by the steady closure check, or,
    when the round-off of the singular solve sends Newton elsewhere (it depends on the BLAS kernel: Haswell gives
    the closure check here, SkylakeX the line search), by Newton's line search, as the 2D page records for SUPG."""
    monkeypatch.setattr(st3.core, "undetermined_levels", lambda *args: [])
    with pytest.raises(st.SpeciesTransportConvergenceError,
                       match="the balance of 'B' does not close|the line search found no decrease"):
        st3.solve_species_transport_3d(small(), species=species("A", "B"), reactions=[a_to_b()],
                                       prescribed_concentration={"x0": {"A": 1.0}})


@pytest.mark.parametrize("transient", [False, True])
def test_s9_a_nan_source_is_refused(transient):
    """As in 2D: steady, the stopping measure refuses it; in a transient run the time-data probe (the 2D engine's
    refinements, since 2026-12-25) reads the source first and refuses it by name and time."""
    nan_source = {"B": lambda points, time: np.full(points.shape[:-1], np.nan)}
    extra = dict(time=[0.0, 1.0], initial_concentration={"A": 0.0, "B": 0.0}) if transient else {}
    refusal = (ValueError, r"species_source_density\['B'\] is not finite at t = ") if transient else \
        (st.SpeciesTransportConvergenceError, "not finite")
    with pytest.raises(refusal[0], match=refusal[1]):
        st3.solve_species_transport_3d(small(), species=species("A", "B"),
                                       prescribed_concentration={"x0": {"A": 1.0, "B": 0.0}},
                                       species_source_density=nan_source, **extra)


def test_s9_a_default_non_integer_order_below_one_is_refused():
    names = ("H2", "O2", "H2O")
    rx = st.MassActionReaction(stoichiometry={"H2": -1, "O2": -0.5, "H2O": 1}, forward_rate_constant=1.0)
    with pytest.raises(ValueError, match="default order of 'O2' is \\|nu\\| = 0.5"):
        st3.solve_species_transport_3d(small(), species=species(*names), reactions=[rx],
                                       prescribed_concentration={"x0": {n: 1.0 for n in names}})


@pytest.mark.parametrize("stepping", ["fixed", "adaptive"])
def test_s9_negative_output_times_end_and_match_the_shifted_run(stepping):
    kwargs = dict(species=species("A"), reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                         forward_rate_constant=1.0)],
                  prescribed_concentration={"x0": {"A": 1.0}}, initial_concentration={"A": 0.0},
                  time_stepping=stepping)
    negative = st3.solve_species_transport_3d(small(), time=[-1.0, -0.5, 0.0, 0.5], **kwargs)
    shifted = st3.solve_species_transport_3d(small(), time=[0.0, 0.5, 1.0, 1.5], **kwargs)
    assert negative.accepted_steps == shifted.accepted_steps
    for a, b in zip(negative.states, shifted.states):
        assert np.allclose(a.concentration["A"], b.concentration["A"], rtol=1e-12, atol=1e-14)


def test_s9_a_surface_reaction_enthalpy_is_refused():
    rx = st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1e-6, reaction_enthalpy=-5e4)
    with pytest.raises(ValueError, match="reaction_enthalpy is taken on volume reactions only"):
        st3.solve_species_transport_3d(small(), species=species("A"), surface_reactions={"z1": [rx]},
                                       prescribed_concentration={"x0": {"A": 1.0}})


def test_s9_a_surface_reaction_that_does_not_conserve_elements_is_refused():
    rx = st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1e-6)
    with pytest.raises(ValueError, match="surface_reactions\\['z1'\\]\\[0\\] does not conserve the elements"):
        st3.solve_species_transport_3d(small(), species=species("A", "B", elements={"A": {"X": 1}, "B": {"X": 2}}),
                                       surface_reactions={"z1": [rx]},
                                       prescribed_concentration={"x0": {"A": 1.0, "B": 0.0}})


def with_rim(mesh):
    """The box with an extra tag 'rim' on every exterior face (a tag table that overlaps; Mesh3D.check refuses it)."""
    faces = {k: np.array(v, copy=True) for k, v in mesh.tagged_faces.items()}
    faces["rim"] = np.concatenate(list(mesh.tagged_faces.values()))
    return Mesh3D(mesh.nodes, mesh.tets, regions=mesh.regions, region_names=mesh.region_names, tagged_faces=faces)


def test_s9_two_tags_on_the_same_faces_may_not_both_give_a_condition():
    sink = st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1e-3)
    with pytest.raises(ValueError, match="same mesh faces"):
        st3.solve_species_transport_3d(with_rim(small()), species=species("A"), reactions=[sink],
                                       inward_species_flux={"x0": {"A": 1e-7}, "rim": {"A": 1e-7}})
    with pytest.raises(ValueError, match="share mesh faces"):
        st3.solve_species_transport_3d(with_rim(small()), species=species("A"), reactions=[sink],
                                       prescribed_concentration={"x1": {"A": 1.0}},
                                       surface_reactions={"z0": [sink], "rim": [sink]})


def test_s9_an_unused_overlapping_tag_counts_no_face_twice():
    kwargs = dict(species=species("A"), reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                          forward_rate_constant=1e-3)],
                  advection_velocity=(1e-6, 0.0, 0.0), prescribed_concentration={"x0": {"A": 1.0}})
    a = st3.solve_species_transport_3d(with_rim(small()), **kwargs).balance["A"]
    b = st3.solve_species_transport_3d(small(), **kwargs).balance["A"]
    assert "rim" not in a["advective_inflow"]
    assert sum(a["advective_inflow"].values()) == pytest.approx(sum(b["advective_inflow"].values()), rel=1e-14)


def test_s9_warnings_by_name():
    kwargs = dict(species=species("A"), reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                          forward_rate_constant=1e-3)],
                  advection_velocity=(1e-3, 0.0, 0.0), prescribed_concentration={"x0": {"A": 1.0}})
    with pytest.warns(st.CellPecletWarning, match="cell Peclet number is .* > 1 without stabilization"):
        st3.solve_species_transport_3d(small(), **kwargs)
    with warnings.catch_warnings():
        warnings.simplefilter("error", st.CellPecletWarning)
        st3.solve_species_transport_3d(small(), stabilization="supg", **kwargs)
    with pytest.warns(st.InflowWithoutInletValueWarning, match="enters through 'x0'"):
        st3.solve_species_transport_3d(small(), species=species("A"), reactions=kwargs["reactions"],
                                       advection_velocity=(1e-12, 0.0, 0.0), inward_species_flux={"x0": {"A": 1e-9}},
                                       prescribed_concentration={"x1": {"A": 0.0}})
    with pytest.warns(st.MissingInitialConcentrationWarning, match="does not give B: it starts at 0"):
        st3.solve_species_transport_3d(small(), species=species("A", "B"), time=[0.0, 1.0],
                                       initial_concentration={"A": 1.0}, prescribed_concentration={"x0": {"A": 1.0}})


@pytest.mark.parametrize("change, message", [
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 2}, forward_rate_constant=1.0)]),
     "does not conserve the elements"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=0.0)]), "positive"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1.0,
                                           forward_orders={"A": 0.5})]), "at least 1"),
    (dict(reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=st.ArrheniusRateConstant(
        pre_exponential_factor=1.0, activation_energy=1e4))]), "needs a temperature"),
    (dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=[[1.0, 0.0], [0.0, 1.0]], elements={"X": 1}),
                   st.DilutedSpecies(name="B", diffusion_coefficient=1.0, elements={"X": 1})]), "symmetric 3x3 tensor"),
    (dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=[[1, 2, 0], [2, 1, 0], [0, 0, 1]],
                                     elements={"X": 1}),
                   st.DilutedSpecies(name="B", diffusion_coefficient=1.0, elements={"X": 1})]), "positive definite"),
    (dict(advection_velocity=(1.0, 0.0)), "advection_velocity"),
    (dict(advection_velocity=lambda x, y: np.stack([x, y], -1)), "a callback takes \\(x, y, z\\)"),
    (dict(prescribed_concentration={"left": {"A": 1.0}}), "no boundary faces tagged 'left'"),
    (dict(linear_solver="cg"), "linear_solver"),
])
def test_s9_refusals_by_name(change, message):
    kwargs = dict(species=species("A", "B", elements={"A": {"X": 1}, "B": {"X": 1}}),
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1, "B": 1}, forward_rate_constant=1.0)],
                  prescribed_concentration={"x0": {"A": 1.0}})
    kwargs.update(change)
    with pytest.raises((ValueError, TypeError), match=message):
        st3.solve_species_transport_3d(box_mesh(1.0, 1.0, 1.0, 2, 1, 1), **kwargs)


def test_s9_a_2d_mesh_and_a_2d_flow_are_refused_by_name():
    from galerkin.stokes import solve_stokes
    with pytest.raises(TypeError, match="Mesh3D"):
        st3.solve_species_transport_3d(rectangle_mesh(1.0, 1.0, 2, 2), species=species("A"),
                                       prescribed_concentration={"left": {"A": 1.0}})
    flow = solve_stokes(rectangle_mesh(1.0, 1.0, 3, 3), dynamic_viscosity=1.0,
                        prescribed_velocity={"top": (0.0, 0.0), "bottom": (0.0, 0.0)})
    with pytest.raises(ValueError, match="stokes3d or galerkin.navier_stokes3d result"):
        st3.solve_species_transport_3d(small(), species=species("A"), advection_velocity=flow,
                                       prescribed_concentration={"x0": {"A": 1.0}})


def test_s9_a_mesh_with_untagged_exterior_faces_is_refused():
    """Review, 2026-12-23: with only x1 tagged and u = (0.2, 0, 0) entering through the untagged x0, the solve gave no
    InflowWithoutInletValueWarning and an integration-by-parts defect of -7.8e-5 against an advection of 0.050."""
    box = box_mesh(1.0, 0.5, 0.5, 6, 3, 3)
    mesh = Mesh3D(box.nodes, box.tets, tagged_faces={"x1": box.tagged_faces["x1"]})
    with pytest.raises(ValueError, match="exterior faces carry no tag"):
        st3.solve_species_transport_3d(mesh, species=species("A"), advection_velocity=(0.2, 0.0, 0.0),
                                       reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                        forward_rate_constant=1.0)],
                                       prescribed_concentration={"x1": {"A": 1.0}})
    all_faces = np.sort(box.tets[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]].reshape(-1, 3), axis=1)
    unique, counts = np.unique(all_faces, axis=0, return_counts=True)
    interior = unique[counts == 2][:1]                                    # a face two tetrahedra share
    faces = dict(box.tagged_faces, inner=interior)
    with pytest.raises(ValueError, match="tagged faces are not exterior"):
        st3.solve_species_transport_3d(Mesh3D(box.nodes, box.tets, tagged_faces=faces), species=species("A"),
                                       prescribed_concentration={"x1": {"A": 1.0}})


@pytest.mark.parametrize("stepping", ["fixed", "adaptive"])
def test_a_short_first_output_interval_is_not_skipped(stepping):
    """time = [0, 1e-3, 1, 1e12], as for the 2D engine (review, 2026-12-23): the first interval is stepped."""
    result = st3.solve_species_transport_3d(small(), species=species("A"),
                                            reactions=[st.MassActionReaction(stoichiometry={"A": -1},
                                                                             forward_rate_constant=1.0)],
                                            initial_concentration={"A": 1.0}, time=[0.0, 1e-3, 1.0, 1e12],
                                            time_stepping=stepping)
    c = [s.concentration["A"].mean() for s in result.states]
    assert c[1] == pytest.approx(np.exp(-1e-3), rel=1e-6) and c[1] != c[0]
    assert c[2] == pytest.approx(np.exp(-1.0), rel=0.1 if stepping == "fixed" else 1e-4)    # one step, or adaptive


# ---- review, 2026-12-23: a diffusive-flux-only inflow face at a high cell Peclet number ----------------------------

@pytest.mark.parametrize("diffusivity, warns", [(0.25, False), (1.0 / 16.0, True)])
def test_a_flux_only_inflow_face_warns_above_the_cell_peclet_limit(diffusivity, warns):
    """u = (1, 0, 0) enters through x0, which has only a diffusive flux; cubes of side 0.25, so the cell Peclet
    number of its tetrahedra is 0.25 / (2 D): 0.5 below the limit of 1, 2 above it (S3c measured order 1.98 at 0.5
    and 0.25, 1.14 at 4 and 2). A prescribed inlet gives no warning at either."""
    kwargs = dict(species=[st.DilutedSpecies(name="A", diffusion_coefficient=diffusivity)],
                  reactions=[st.MassActionReaction(stoichiometry={"A": -1}, forward_rate_constant=1.0)],
                  advection_velocity=(1.0, 0.0, 0.0), stabilization="supg")
    mesh = box_mesh(1.0, 0.25, 0.25, 4, 1, 1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        st3.solve_species_transport_3d(mesh, inward_species_flux={"x0": {"A": 0.5}},
                                       prescribed_concentration={"x1": {"A": 0.0}}, **kwargs)
    flagged = [w for w in caught if issubclass(w.category, st3.InflowFluxPecletWarning)]
    assert bool(flagged) == warns, [str(w.message) for w in caught]
    if warns:
        assert "'x0' (A 2)" in str(flagged[0].message)
    with warnings.catch_warnings():
        warnings.simplefilter("error", st3.InflowFluxPecletWarning)
        st3.solve_species_transport_3d(mesh, prescribed_concentration={"x0": {"A": 1.0}}, **kwargs)
