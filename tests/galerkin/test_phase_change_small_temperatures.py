# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Phase change at small temperatures and with small sources: the checks do not refuse them, nor lose their meaning.

The first prescribed temperature must equal the initial one, also for temperatures below 1 K.

Both are compared with a tolerance of 32 eps. Before the fix it was 32 eps of at least 1 K, so with
temperatures of about 1e-12 K (a rise measured from a reference, for example) a mismatch of 1e-3 of the rise
passed. It is now 32 eps of the largest temperature of the problem where that is below 1 K; above, it is unchanged.
"""
import numpy as np
import pytest

from galerkin.mesh import rectangle_mesh
from galerkin.phase_change import solve_phase_change_heat


@pytest.mark.parametrize("rise", [1.0, 1e-6, 1e-12])
def test_the_initial_temperature_agrees_with_the_prescribed_one(rise):
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    left = [int(i) for i in np.unique(mesh.boundary_edges["left"])]
    initial = np.where(mesh.nodes[:, 0] > 0, rise, 0.0)

    def solve(offset):
        return solve_phase_change_heat(
            mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=0.0,
            solidus_temperature=2*rise, liquidus_temperature=3*rise, time=[0.0, 0.1, 0.2],
            initial_temperature=initial, prescribed_temperature={i: offset for i in left})

    with pytest.raises(ValueError, match="initial_temperature"):
        solve(1e-3*rise)
    solve(1e-16*rise)


@pytest.mark.parametrize("melting", [5.0, 1e-3])
def test_a_prescribed_oscillation_that_starts_at_rounding_noise_is_accepted(melting):
    """10 cos(2 t + pi/2) is 6e-16 at t = 0, beside an initial temperature of 0 (independent review, UN-1)."""
    mesh = rectangle_mesh(1.0, 1.0, 2, 2)
    result = solve_phase_change_heat(
        mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=0.0,
        solidus_temperature=melting, liquidus_temperature=2*melting, time=[0.0, 0.1, 0.2],
        initial_temperature=np.zeros(mesh.num_nodes),
        prescribed_temperature={int(i): lambda t: 10*np.cos(2*t + np.pi/2)
                                for i in np.unique(mesh.boundary_edges["left"])})
    assert np.min(result.temperature[-1]) < -1.0


@pytest.mark.parametrize("step, sources", [(1.0, (1e-4, 1e-5, 1e-6, 1e-7)), (1e-4, (1e-2, 1e-3, 1e-4))])
def test_a_small_source_heats_in_proportion(step, sources):
    """At 300 K, below melting: the temperature rise per source is that of 1 W/m^3 (registered R7: within 1e-5).

    The heat balance left out the rounding of its sum, and all these sources were refused."""
    mesh = rectangle_mesh(1.0, 1.0, 8, 8)

    def rise(source):
        result = solve_phase_change_heat(
            mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=100.0,
            solidus_temperature=400.0, liquidus_temperature=410.0, time=step*np.arange(4),
            initial_temperature=np.full(mesh.num_nodes, 300.0), heat_source_density=source,
            prescribed_temperature={int(i): 300.0 for i in np.unique(mesh.boundary_edges["left"])})
        return (result.temperature[-1] - 300.0)/source

    reference = rise(1.0)
    for source in sources:
        assert np.max(np.abs(rise(source) - reference)) <= 1e-5*np.max(np.abs(reference)), source


def test_a_source_lost_in_rounding_is_refused():
    """1e-9 W/m^3 for 1e-4 s: the rounding of 300 K is more than 1e-6 of the heat rates."""
    mesh = rectangle_mesh(1.0, 1.0, 8, 8)
    with pytest.raises(ValueError, match="heat balance"):
        solve_phase_change_heat(mesh, thermal_conductivity=1.0, volumetric_heat_capacity=1.0, volumetric_latent_heat=100.0,
                                solidus_temperature=400.0, liquidus_temperature=410.0, time=[0.0, 1e-4],
                                initial_temperature=np.full(mesh.num_nodes, 300.0), heat_source_density=1e-9,
                                prescribed_temperature={int(i): 300.0 for i in np.unique(mesh.boundary_edges["left"])})


@pytest.mark.parametrize("temperature", [0.1, 293.15, 300.0, 500.0])
@pytest.mark.parametrize("held", [True, False])
def test_a_body_at_one_temperature_stays_there(temperature, held):
    """Nothing is applied, solid or liquid (registered R8; its bound of
    1e-15 relative is not met at 0.1 K: 2.8e-14 K, the conversion to enthalpy and back). The rounding of the conduction terms was refused before."""
    for n in (2, 5, 8):
        mesh = rectangle_mesh(1.0, 0.7, n, n)
        left = np.unique(mesh.boundary_edges["left"]) if held else []
        result = solve_phase_change_heat(
            mesh, thermal_conductivity=1.3, volumetric_heat_capacity=1.7e6, volumetric_latent_heat=1e8,
            solidus_temperature=400.0, liquidus_temperature=410.0, time=[0.0, 0.1, 0.2],
            initial_temperature=np.full(mesh.num_nodes, temperature),
            prescribed_temperature={int(i): temperature for i in left})
        assert np.all(result.temperature == result.temperature[0])
        # the stored enthalpy counts from the solidus, so a temperature is kept to the rounding of 400 K
        assert np.max(np.abs(result.temperature - temperature)) <= 4*np.finfo(float).eps*400.0


# ---- the same rules in the region solve ------------------------------------------------------------------------------

def _two_regions(mesh):
    """The 8 x 8 square split at x = 1/2 into two regions of the same melting material."""
    from galerkin.mesh import Mesh
    centroid = mesh.nodes[mesh.triangles].mean(axis=1)[:, 0]
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges,
                regions=(centroid > 0.5).astype(int), region_names=["a", "b"])


_MELT = {"thermal_conductivity": 1.0, "volumetric_heat_capacity": 1.0, "volumetric_latent_heat": 100.0,
         "solidus_temperature": 400.0, "liquidus_temperature": 410.0}


@pytest.mark.parametrize("step, sources", [(1.0, (1e-4, 1e-5, 1e-6, 1e-7)), (1e-4, (1e-2, 1e-3, 1e-4))])
def test_regions_a_small_source_heats_in_proportion(step, sources):
    """solve_phase_change_heat_regions had the same defect: the same cases, the same bound."""
    from galerkin.phase_change import solve_phase_change_heat_regions
    mesh = _two_regions(rectangle_mesh(1.0, 1.0, 8, 8))

    def rise(source):
        result = solve_phase_change_heat_regions(
            mesh, regions={"a": _MELT, "b": _MELT}, time=step*np.arange(4),
            initial_temperature=np.full(mesh.num_nodes, 300.0), heat_source_density=source,
            prescribed_temperature={int(i): 300.0 for i in np.unique(mesh.boundary_edges["left"])})
        return (result.temperature[-1] - 300.0)/source

    reference = rise(1.0)
    for source in sources:
        assert np.max(np.abs(rise(source) - reference)) <= 1e-5*np.max(np.abs(reference)), source


def test_regions_a_source_lost_in_rounding_is_refused():
    from galerkin.phase_change import solve_phase_change_heat_regions
    mesh = _two_regions(rectangle_mesh(1.0, 1.0, 8, 8))
    with pytest.raises(ValueError, match="heat balance"):
        solve_phase_change_heat_regions(
            mesh, regions={"a": _MELT, "b": _MELT}, time=[0.0, 1e-4],
            initial_temperature=np.full(mesh.num_nodes, 300.0), heat_source_density=1e-9,
            prescribed_temperature={int(i): 300.0 for i in np.unique(mesh.boundary_edges["left"])})


@pytest.mark.parametrize("temperature", [0.1, 293.15, 300.0, 500.0])
@pytest.mark.parametrize("held", [True, False])
def test_regions_a_body_at_one_temperature_stays_there(temperature, held):
    """The region solve on the same bodies (two regions of one material): nothing applied, nothing moves."""
    from galerkin.phase_change import solve_phase_change_heat_regions
    melt = {"thermal_conductivity": 1.3, "volumetric_heat_capacity": 1.7e6, "volumetric_latent_heat": 1e8,
            "solidus_temperature": 400.0, "liquidus_temperature": 410.0}
    for n in (2, 5, 8):
        mesh = _two_regions(rectangle_mesh(1.0, 0.7, n, n))
        left = np.unique(mesh.boundary_edges["left"]) if held else []
        result = solve_phase_change_heat_regions(
            mesh, regions={"a": melt, "b": melt}, time=[0.0, 0.1, 0.2],
            initial_temperature=np.full(mesh.num_nodes, temperature),
            prescribed_temperature={int(i): temperature for i in left})
        assert np.all(result.temperature == result.temperature[0])
        assert np.max(np.abs(result.temperature - temperature)) <= 4*np.finfo(float).eps*400.0


@pytest.mark.parametrize("rise", [1.0, 1e-6, 1e-12])
@pytest.mark.parametrize("by_region", [False, True])
def test_regions_the_initial_temperature_agrees_with_the_prescribed_one(rise, by_region):
    """The region solve compared with 32 eps of at least 1 K too: the same cases, nodal and by region."""
    from galerkin.phase_change import solve_phase_change_heat_regions
    mesh = _two_regions(rectangle_mesh(1.0, 1.0, 2, 2))
    left = [int(i) for i in np.unique(mesh.boundary_edges["left"])]
    melt = {"thermal_conductivity": 1.0, "volumetric_heat_capacity": 1.0, "volumetric_latent_heat": 0.0,
            "solidus_temperature": 2*rise, "liquidus_temperature": 3*rise}
    initial = {"a": 0.0, "b": rise} if by_region else np.where(mesh.nodes[:, 0] > 0, rise, 0.0)

    def solve(offset):
        return solve_phase_change_heat_regions(
            mesh, regions={"a": melt, "b": melt}, time=[0.0, 0.1, 0.2], initial_temperature=initial,
            prescribed_temperature={i: offset for i in left})

    with pytest.raises(ValueError, match="initial_temperature"):
        solve(1e-3*rise)
    solve(1e-16*rise)


# ---- a body at its ambient temperature (the room at 20 degC before the heater) ---------------------------------------

_BODY = {"thermal_conductivity": 1.3, "volumetric_heat_capacity": 1.7e6, "volumetric_latent_heat": 1e8,
         "solidus_temperature": 400.0, "liquidus_temperature": 410.0}


def _at_ambient(n, temperature, h, regions):
    from galerkin.phase_change import solve_phase_change_heat_regions
    mesh = rectangle_mesh(1.0, 0.7, n, n)
    common = dict(time=[0.0, 0.1, 0.2], initial_temperature=np.full(mesh.num_nodes, temperature),
                  prescribed_temperature={}, convection={"right": (h, temperature)})
    if regions:
        return solve_phase_change_heat_regions(_two_regions(mesh), regions={"a": _BODY, "b": _BODY}, **common)
    return solve_phase_change_heat(mesh, **_BODY, **common)


@pytest.mark.parametrize("regions", [False, True])
@pytest.mark.parametrize("h", [1.0, 1e3])
@pytest.mark.parametrize("temperature", [0.1, 293.15, 300.0, 500.0])
def test_a_body_at_its_convection_ambient_stays_there(temperature, h, regions):
    """Its convection rate h (T - T_amb) is rounding only; the balance's rounding term is capped at 1e-6 of rates that
    are themselves rounding, and 42 of these 48 runs were refused. The convection term's own summands now bound it."""
    for n in (2, 5, 8):
        result = _at_ambient(n, temperature, h, regions)
        assert np.all(result.temperature == result.temperature[0])
        assert np.max(np.abs(result.temperature - temperature)) <= 1e-12 * max(temperature, 400.0)


def _heated(regions):
    """A real load: the body at 300 K, its right side in air at 310 K with h = 10 W/(m^2 K)."""
    from galerkin.phase_change import solve_phase_change_heat_regions
    mesh = rectangle_mesh(1.0, 0.7, 5, 5)
    common = dict(time=[0.0, 100.0, 200.0], initial_temperature=np.full(mesh.num_nodes, 300.0),
                  prescribed_temperature={}, convection={"right": (10.0, 310.0)})
    if regions:
        return solve_phase_change_heat_regions(_two_regions(mesh), regions={"a": _BODY, "b": _BODY}, **common)
    return solve_phase_change_heat(mesh, **_BODY, **common)


@pytest.mark.parametrize("regions", [False, True])
def test_a_wrong_heat_of_1e_9_of_a_real_load_is_still_refused(monkeypatch, regions):
    import galerkin.phase_change as phase_change
    result = _heated(regions)
    assert float(result.temperature[-1].max()) > 300.0 + 1e-6
    kept = phase_change._balance_kept

    def off_by_1e_9(imbalance, throughput, *rest):
        return kept(imbalance + 1e-9 * throughput, throughput, *rest)
    monkeypatch.setattr(phase_change, "_balance_kept", off_by_1e_9)
    with pytest.raises(ValueError, match="heat balance"):
        _heated(regions)
