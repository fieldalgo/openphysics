# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Analytical and coupling acceptance for steady 3D DC conduction."""

import numpy as np
import pytest

from galerkin import Mesh3D, box_mesh
from galerkin import electric3d
from galerkin.electric3d import solve_steady_electric_3d
from galerkin.thermal3d import solve_steady_heat_3d
from test_electric_floating_conductors3d import loose_conductor


def _solve(mesh, conductivity):
    return solve_steady_electric_3d(
        mesh, electrical_conductivity=conductivity,
        prescribed_electric_potential={"x0": 6., "x1": 1.},
    )


@pytest.mark.parametrize("n", [1, 2, 4])
def test_uniform_box(n):
    mesh = box_mesh(.4, .2, .3, n, n, n)
    result = _solve(mesh, 8.)
    resistance = .4 / (8. * .2 * .3)
    current = 5. / resistance
    expected_field = np.tile([5. / .4, 0., 0.], (mesh.num_tets, 1))
    np.testing.assert_allclose(result.electric_potential, 6. - 5. * mesh.nodes[:, 0] / .4,
                               atol=1e-11, rtol=0)
    np.testing.assert_allclose(result.electric_field, expected_field, atol=1e-10, rtol=0)
    np.testing.assert_allclose(result.current_density, 8. * expected_field, atol=1e-9, rtol=0)
    np.testing.assert_allclose(result.joule_power_density, 8. * (5. / .4)**2, rtol=1e-10)
    assert result.inward_current == pytest.approx({"x0": current, "x1": -current}, rel=1e-10)
    assert result.inward_electric_power == pytest.approx(5. * current, rel=1e-10)
    assert result.joule_power == pytest.approx(5. * current, rel=1e-10)


def test_series_materials_and_thermal_handoff():
    box = box_mesh(.4, .2, .3, 4, 2, 2)
    # Reverse the elements and use the reordered values throughout the handoff.
    cells = box.tets[::-1].copy()
    right = box.nodes[cells, 0].mean(axis=1) > .1
    mesh = Mesh3D(box.nodes, cells, regions=right.astype(int),
                  region_names=["a", "b"], tagged_faces=box.tagged_faces)
    result = _solve(mesh, {"a": 2., "b": 8.})
    area = .2 * .3
    flux = 5. / (.1 / 2. + .3 / 8.)
    x = mesh.nodes[:, 0]
    expected_potential = 6. - flux * (np.minimum(x, .1) / 2. + np.maximum(x - .1, 0.) / 8.)
    expected_sigma = np.where(right, 8., 2.)
    np.testing.assert_allclose(result.electric_potential, expected_potential, atol=1e-11, rtol=0)
    np.testing.assert_array_equal(result.electrical_conductivity, expected_sigma)
    np.testing.assert_allclose(result.electric_field[:, 0], flux / expected_sigma, rtol=1e-10)
    np.testing.assert_allclose(result.current_density[:, 0], flux, rtol=1e-10)
    np.testing.assert_allclose(result.current_density[:, 1:], 0., atol=1e-9, rtol=0)
    np.testing.assert_allclose(result.joule_power_density, flux**2 / expected_sigma, rtol=1e-10)
    assert result.inward_current == pytest.approx({"x0": flux * area, "x1": -flux * area}, rel=1e-10)
    assert result.inward_electric_power == pytest.approx(5. * flux * area, rel=1e-10)
    assert result.joule_power == pytest.approx(result.joule_power_density @ mesh.volumes(), rel=1e-10)
    thermal = solve_steady_heat_3d(
        mesh, thermal_conductivity=4.,
        prescribed_temperature={int(i): 300. for i in mesh.boundary["x0"]},
        heat_source_density=lambda centroids: result.joule_power_density,
    )
    np.testing.assert_array_equal(thermal.heat_source_density, result.joule_power_density)
    assert thermal.generated_heat_rate.sum() == pytest.approx(result.inward_electric_power, rel=1e-10)


def test_layered_approximation_converges_to_graded_bar():
    # Piecewise constant midpoint samples of sigma(x)=2+x on slabs.
    exact_current = 5. * .2 * .3 / np.log(3. / 2.)
    errors = []
    for n in (2, 4, 8, 16):
        box = box_mesh(1., .2, .3, n, 2, 2)
        slabs = (n * box.nodes[box.tets, 0].mean(axis=1)).astype(int)
        names = [str(i) for i in range(n)]
        mesh = Mesh3D(box.nodes, box.tets.copy(), regions=slabs, region_names=names,
                      tagged_faces=box.tagged_faces)
        result = _solve(mesh, {name: 2. + (i + .5) / n for i, name in enumerate(names)})
        errors.append(abs(result.inward_current["x0"] - exact_current) / exact_current)
    assert errors[-1] < 6e-5
    assert np.all(np.asarray(errors[:-1]) / errors[1:] > 3.9)


def test_single_terminal_constant_and_large_voltage_offset():
    mesh = box_mesh(1., 1., 1., 3, 2, 2)
    solve = solve_steady_electric_3d
    constant = solve(mesh, electrical_conductivity=1., prescribed_electric_potential={"x0": 3.})
    np.testing.assert_array_equal(constant.electric_potential, 3.)
    np.testing.assert_array_equal(constant.joule_power_density, 0.)
    shift = 2.**40
    shifted = solve(mesh, electrical_conductivity=8.,
                    prescribed_electric_potential={"x0": shift + 6., "x1": shift + 1.})
    base = _solve(mesh, 8.)
    np.testing.assert_array_equal(shifted.electric_potential, base.electric_potential + shift)
    np.testing.assert_array_equal(shifted.electric_field, base.electric_field)
    assert shifted.inward_current == base.inward_current
    assert shifted.inward_electric_power == base.inward_electric_power


@pytest.mark.parametrize("sigma", [0., -1., np.inf, np.nan, True, 1.j, {"bad": 1.}])
def test_invalid_conductivity(sigma):
    with pytest.raises(ValueError, match="electrical_conductivity"):
        _solve(box_mesh(1., 1., 1., 1, 1, 1), sigma)


@pytest.mark.parametrize("volts, message", [
    ({}, "at least one"), ({"missing": 1.}, "face tag"),
    ({"x0": 0., "y0": 0.}, "shares nodes"), ({"x0": np.nan}, "finite"),
])
def test_invalid_terminals(volts, message):
    with pytest.raises(ValueError, match=message):
        solve_steady_electric_3d(box_mesh(1., 1., 1., 1, 1, 1),
                                electrical_conductivity=1., prescribed_electric_potential=volts)


def test_unanchored_component():
    box = box_mesh(1., 1., 1., 1, 1, 1)
    count = box.num_nodes
    mesh = Mesh3D(np.vstack([box.nodes, box.nodes + [2., 0., 0.]]),
                  np.vstack([box.tets, box.tets + count]),
                  tagged_faces={**box.tagged_faces,
                                **{tag + "b": faces + count for tag, faces in box.tagged_faces.items()}})
    with pytest.raises(ValueError, match="each connected mesh component"):
        _solve(mesh, 1.)
    result = solve_steady_electric_3d(
        mesh, electrical_conductivity=1.,
        prescribed_electric_potential={"x0": 2., "x1": 0., "x0b": 1e10 + 1., "x1b": 1e10},
    )
    assert result.inward_current == pytest.approx({"x0": 2., "x1": -2., "x0b": 1., "x1b": -1.})
    assert result.inward_electric_power == pytest.approx(5.)


def test_the_system_is_factored_as_symmetric(monkeypatch):
    """One factor, with the symmetric ordering, for the two solves of a terminal away from the datum."""
    from galerkin.core import solve
    calls = []
    monkeypatch.setattr(solve, "spd_splu", lambda A, f=solve.spd_splu: calls.append(abs(A - A.T).max()) or f(A))
    result = _solve(box_mesh(1., 1., 1., 3, 3, 3), 2.)
    assert len(calls) == 1 and calls[0] <= 1e-15
    assert abs(sum(result.inward_current.values())) <= 1e-13 * max(result.inward_current.values())


@pytest.mark.parametrize("ratio", [1e6, 1e12])
def test_a_conductor_that_no_terminal_touches(ratio, monkeypatch):
    """A plate across the bar has the closed form of three resistances in series; a cube inside, symmetry and its field."""
    calls, corrected = [], electric3d._corrected
    monkeypatch.setattr(electric3d, "_corrected", lambda *a: calls.append(1) or corrected(*a))
    mesh = box_mesh(1., 1., 1., 6, 6, 6)
    centre = mesh.nodes[mesh.tets].mean(axis=1)
    plate = (centre[:, 0] > 1/3) & (centre[:, 0] < 1/2)
    result = _solve(mesh, np.where(plate, ratio, 1.))
    exact = 5/(5/6 + 1/(6*ratio))
    assert result.inward_current["x0"] == pytest.approx(exact, rel=1e-10, abs=0)
    assert np.max(np.abs(result.current_density - [exact, 0., 0.])) <= 1e-9*exact
    inside = np.all(abs(centre - .5) < 1/6 + 1e-9, axis=1)
    result = _solve(mesh, np.where(inside, ratio, 1.))
    potential = result.electric_potential[np.unique(mesh.tets[inside])]
    assert np.max(np.abs(potential - 3.5)) <= 5*10/ratio + 1e-9
    assert result.inward_electric_power == pytest.approx(result.joule_power, rel=1e-10, abs=0)
    assert calls                                                # these are refused without the correction
    count = len(calls)
    _solve(mesh, np.where(inside, 1e3, 1.))
    assert len(calls) == count                                  # and an accepted solution is not touched


def _three_layers(ratio, ends):
    """A bar of three equal layers in series, 1 S/m the poorest: (mesh, conductivity, exact current density)."""
    mesh = box_mesh(1., 1., 1., 6, 6, 6)
    layer = np.minimum((3*mesh.nodes[mesh.tets].mean(axis=1)[:, 0]).astype(int), 2)
    sigma = np.array([ratio, 1., ratio] if ends == "good" else [1., ratio, ratio])
    return mesh, sigma[layer], 5/np.sum(1/(3*sigma))


@pytest.mark.parametrize("ends", ["good", "one poor"])
@pytest.mark.parametrize("ratio", [1e10, 1e14, 1e18, 1e26])
def test_the_current_density_inside_a_good_conductor(ratio, ends, monkeypatch):
    """In layers in series it is the same everywhere. The rounding of the potential made it in the good ones, up to 1e4 times
    too large, while the terminal currents and the power were right."""
    mesh, sigma, exact = _three_layers(ratio, ends)
    result = _solve(mesh, sigma)
    assert np.max(np.abs(result.current_density - [exact, 0., 0.])) <= 1e-12*exact
    assert result.inward_current["x0"] == pytest.approx(exact, rel=1e-12, abs=0)
    if ratio > 1e20:
        return                                                                              # refused without the correction
    monkeypatch.setattr(electric3d, "_node_currents", lambda *a: 0.)                        # what the check is for
    assert np.max(np.abs(_solve(mesh, sigma).current_density - [exact, 0., 0.])) <= 1e-12*exact     # the next sees it too
    monkeypatch.setattr(electric3d, "_CONTRAST", np.inf)
    unchecked = _solve(mesh, sigma)
    assert unchecked.inward_current["x0"] == pytest.approx(exact, rel=1e-9, abs=0)
    assert np.max(np.abs(unchecked.current_density - [exact, 0., 0.])) > 1e-9*exact


def test_a_thin_good_layer_is_not_refused():
    """Large gradients that cancel in thin elements round the element vectors, not the currents along the edges."""
    mesh = box_mesh(1., 1., 1., 6, 4, 3)
    x = mesh.nodes[:, 0]
    layer = (np.minimum(x[mesh.tets].min(axis=1), 1) > 0.49) & (x[mesh.tets].max(axis=1) < 0.68)
    x[x > 0.51] -= 1/6*(1 - 1e-6)
    sigma = np.where(layer, 1e7, 1.)
    length = np.ptp(x)
    exact = 5/(length - 1/6*1e-6*(1 - 1e-7))
    result = _solve(mesh, sigma)
    assert np.max(np.abs(result.current_density - [exact, 0., 0.])) <= 1e-7*exact
    assert result.inward_current["x0"] == pytest.approx(exact, rel=1e-9, abs=0)


def test_the_current_density_is_refused_when_it_cannot_be_corrected(monkeypatch):
    mesh, sigma, _ = _three_layers(1e14, "good")
    monkeypatch.setattr(electric3d, "_corrected", lambda *a: None)
    _solve(mesh, sigma)                                                     # the correction for weak fields does it instead
    monkeypatch.setattr(electric3d, "_CONTRAST", np.inf)
    with pytest.raises(ValueError, match="net current at the nodes"):
        _solve(mesh, sigma)


@pytest.mark.parametrize("ratio", [1e16, 1e300])
def test_a_nearly_loose_conductor(ratio):
    """A conductor without a terminal in a medium that is far poorer: no factor resolves its potential, and it was refused
    until 2026-12-25. Its net current does."""
    mesh = box_mesh(1., 1., 1., 6, 6, 6)
    inside = np.all(abs(mesh.nodes[mesh.tets].mean(axis=1) - .5) < 1/6 + 1e-9, axis=1)
    potential, current = loose_conductor(mesh, inside)
    result = _solve(mesh, np.where(inside, ratio, 1.))
    assert np.max(np.abs(result.electric_potential - potential)) <= 1e-10
    assert result.inward_current["x0"] == pytest.approx(current, rel=1e-10, abs=0)


@pytest.mark.parametrize("volts", [{"x0": 1e300, "x1": 0.}, {"x0": 0., "x1": 1e300}, {"x0": 1e300, "x1": -1e300}])
def test_an_overflowing_solution_is_refused_without_a_numpy_warning(volts):
    """The finite check names the overflow; nothing reaches the caller as a RuntimeWarning first."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(ValueError, match="^electric solution or Joule power exceeds floating-point range$"):
            solve_steady_electric_3d(box_mesh(1., 1., 1., 2, 2, 2), electrical_conductivity=1.,
                                     prescribed_electric_potential=volts)


def _renumbered(mesh, order):
    """The same mesh with node i renamed to order[i]."""
    nodes = np.empty_like(mesh.nodes)
    nodes[order] = mesh.nodes
    return Mesh3D(nodes, order[mesh.tets], tagged_faces={k: order[v] for k, v in mesh.tagged_faces.items()})


def test_the_datum_is_the_terminal_holding_the_lowest_numbered_fixed_node(monkeypatch):
    """The first set handed to the factorization holds the datum terminal at 0 V of increment. Renumbering the
    nodes so that the other terminal holds node 0 moves the datum there; the currents do not depend on it."""
    import galerkin.electric3d as electric3d
    seen = []
    real = electric3d.scipy_solve_dirichlet

    def recording(stiffness, load, dirichlet, **kwargs):
        if not seen:                                    # the first set of each solve
            seen.append(dirichlet)
        return real(stiffness, load, dirichlet, **kwargs)

    monkeypatch.setattr(electric3d, "scipy_solve_dirichlet", recording)
    volts = {"x0": 3., "x1": 1.}
    base = box_mesh(1., 1., 1., 2, 2, 2)
    order = np.arange(base.num_nodes)
    low_x1 = int(np.unique(base.tagged_faces["x1"]).min())
    order[[0, low_x1]] = order[[low_x1, 0]]                         # an x1 node becomes node 0
    currents = []
    for mesh, datum in ((base, "x0"), (_renumbered(base, order), "x1")):
        assert int(np.unique(mesh.tagged_faces[datum]).min()) == 0
        seen.clear()
        result = solve_steady_electric_3d(mesh, electrical_conductivity=1., prescribed_electric_potential=volts)
        first = seen[0]
        zero = [tag for tag in volts if all(np.all(np.asarray(first[key]) == 0.)
                                            for key in first if set(key) <= set(np.unique(mesh.tagged_faces[tag])))]
        assert zero == [datum]
        currents.append(result.inward_current["x0"])
    assert currents[0] == pytest.approx(currents[1], rel=1e-12)
