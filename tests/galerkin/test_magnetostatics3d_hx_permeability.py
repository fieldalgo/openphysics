# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""3D magnetostatics beside iron of a large permeability: ``solver="hx-pcg"`` is accepted and right, and the direct
solve is corrected.

The reference is this file's own: the direct answer refined in long double, with the residual summed from the flux
density of each tetrahedron.
"""
import functools

import numpy as np
import pytest
import scipy.sparse.linalg as spla
from scipy.constants import mu_0

from galerkin import Mesh3D, _curl_iterate, box_mesh, magnetostatics3d as ms
from galerkin.core.tets import tet_gradients
from galerkin.magnetostatics3d import curl_current_density, solve_magnetostatics_3d
from magnetostatics3d_cases import solenoid_winding_field

pytest.importorskip("pyamg")
SIDE, WALLS = 10e-3, ("x0", "x1", "y0", "y1", "z0", "z1")
WIDE = np.longdouble


@functools.lru_cache(maxsize=None)
def problem(permeability, cells=8):
    """A solenoid around an iron core, off its axis, in a box of flux walls."""
    mesh = box_mesh(SIDE, SIDE, SIDE, cells, cells, cells)
    centre = mesh.nodes[mesh.tets].mean(axis=1)/SIDE - 0.5
    core = (np.abs(centre) < [0.13, 0.13, 0.3]).all(axis=1)
    axis = np.array([0.53*SIDE, 0.5*SIDE, 0.0])
    return {"mesh": mesh, "relative_permeability": np.where(core, permeability, 1.0), "flux_walls": WALLS,
            "current_density": curl_current_density(mesh, lambda x: solenoid_winding_field(
                x - axis, n=1000.0, a_c=2.4e-3, b_c=3.4e-3))}


@functools.lru_cache(maxsize=None)
def reference(permeability):
    data = problem(permeability)
    direct = solve_magnetostatics_3d(**data)
    space, edges = direct.space, direct.gauge.cotree_edges
    gradients, volumes = tet_gradients(data["mesh"])
    curls = ms._curls(gradients, space.signs).astype(WIDE)
    weight = (volumes/(mu_0*data["relative_permeability"])).astype(WIDE)[:, None]
    lu = spla.splu(direct.stiffness[edges][:, edges].tocsc())
    a = direct.vector_potential.astype(WIDE)
    for _ in range(8):
        flux = np.einsum("te,ted->td", a[space.tet_edges], curls)
        residual = direct.load.astype(WIDE)
        np.subtract.at(residual, space.tet_edges, np.einsum("ted,td->te", curls, weight*flux))
        a[edges] += lu.solve(residual[edges].astype(float))
    return np.einsum("te,ted->td", a[space.tet_edges], curls)


def error(result, permeability):
    B = reference(permeability)
    return float(np.max(np.abs(np.asarray(result.magnetic_flux_density) - B))/np.max(np.abs(B)))


@pytest.mark.parametrize("permeability", [1e3, 1e4, 1e5, 1e6])
def test_iron_is_accepted_and_right(permeability):
    result = solve_magnetostatics_3d(**problem(permeability), solver="hx-pcg", direct_fallback=False)
    info = result.solver_info
    assert info["path"] == "hx-pcg" and info["last_correction"] <= info["acceptance"] <= 1e-10
    assert error(result, permeability) <= min(1e-16*permeability + 1e-13, info["estimated_error"])


@pytest.mark.parametrize("library", ["numpy", "jax", "torch"])
@pytest.mark.parametrize("permeability", [1e4, 1e5, 1e6])
def test_the_direct_solve_is_right(library, permeability):
    data = problem(permeability)
    if library != "numpy":
        module = pytest.importorskip(library)
        if library == "jax":
            module.config.update("jax_enable_x64", True)
        lift = module.numpy.asarray if library == "jax" else module.as_tensor
        data = {**data, "relative_permeability": lift(data["relative_permeability"])}
    assert error(solve_magnetostatics_3d(**data), permeability) <= 1e-16*permeability


@pytest.mark.parametrize("tree", ["bfs", "dfs"])
def test_a_direct_solve_lost_to_rounding_is_refused(tree):
    """At 1e12 the "dfs" tree gave a wrong field without a notice; up to 1e6 neither tree is refused."""
    solve_magnetostatics_3d(**problem(1e6), tree=tree)
    advice = 'relative_permeability or take tree="bfs"$' if tree == "dfs" else "relative_permeability$"
    with pytest.raises(ValueError, match=r"span a factor of 1e\+1[24], and its correction was .*" + advice):
        solve_magnetostatics_3d(**problem(1e12 if tree == "dfs" else 1e14), tree=tree)
    if tree == "dfs":                       # a tiny permeability, as of a superconductor, beside 1: the largest is not at fault
        with pytest.raises(ValueError, match="bring closer together the values of relative_permeability"):
            solve_magnetostatics_3d(**problem(1e-12), tree=tree)


def thin_gap():
    """An iron core with a gap of 0.2 mm in thin layers, where the energies of the two trees were 3e-10 apart."""
    mesh = box_mesh(SIDE, SIDE, SIDE, 8, 8, 8)
    height = np.array([0, 1.63, 3.27, 4.9, 5, 5.1, 6.73, 8.37, 10])*1e-3
    nodes = mesh.nodes.copy()
    nodes[:, 2] = height[np.rint(nodes[:, 2]/SIDE*8).astype(int)]
    mesh = Mesh3D(nodes, mesh.tets, tagged_faces=mesh.tagged_faces)
    centre = mesh.nodes[mesh.tets].mean(axis=1)/SIDE - 0.5
    core = (np.abs(centre[:, :2]) < 0.2).all(axis=1) & (np.abs(centre[:, 2]) > 0.01) & (np.abs(centre[:, 2]) < 0.4)
    axis = np.array([0.5*SIDE, 0.5*SIDE, 0.0])
    return {"mesh": mesh, "relative_permeability": np.where(core, 1e5, 1.0), "flux_walls": WALLS,
            "current_density": curl_current_density(mesh, lambda x: solenoid_winding_field(
                x - axis, n=1000.0, a_c=2.4e-3, b_c=3.4e-3))}


@pytest.mark.parametrize("library", ["numpy", "jax", "torch"])
def test_the_energy_is_that_of_the_flux_density(library):
    """The energies of the two trees agree as the exact ones do; from the assembled matrix they were 3e-10 apart."""
    data, lift = thin_gap(), np.asarray
    if library != "numpy":
        module = pytest.importorskip(library)
        if library == "jax":
            module.config.update("jax_enable_x64", True)
        lift = module.numpy.asarray if library == "jax" else module.as_tensor
    permeability = data.pop("relative_permeability")
    data["relative_permeability"] = lift(permeability)
    one, other = (float(solve_magnetostatics_3d(**data, tree=tree).magnetic_energy) for tree in ("bfs", "dfs"))
    assert one == pytest.approx(other, rel=1e-13, abs=0)
    if library == "numpy":
        L = ms.inductance_matrix_3d(data["mesh"], current_densities=[data["current_density"]], currents=[2.0],
                                    relative_permeability=permeability, flux_walls=WALLS, tree="dfs")[1]
        assert L[0, 0] == pytest.approx(2*one/4, rel=1e-13, abs=0)


def test_usual_permeabilities_are_not_corrected(monkeypatch):
    """Their answers stay as they were, bit for bit: the correction is not reached."""
    from galerkin import _magnetostatics3d_common as common
    monkeypatch.setattr(common, "curlcurl_product", lambda *args: pytest.fail("a correction"))
    solve_magnetostatics_3d(**problem(4e3))
    with pytest.raises(pytest.fail.Exception, match="a correction"):
        solve_magnetostatics_3d(**problem(5e3))


def test_a_load_of_zero_has_no_estimate():
    data = {**problem(1e4), "current_density": np.zeros((len(problem(1e4)["mesh"].tets), 3))}
    result = solve_magnetostatics_3d(**data, solver="hx-pcg", direct_fallback=False)
    assert not result.magnetic_flux_density.any() and "estimated_error" not in result.solver_info


def test_the_acceptance_follows_the_permeabilities_and_stops():
    for ratio, expected in ((1.0, 1e-12), (1e3, 1e-12), (1e4, 1e4*2.0**-52), (1e6, 1e-10), (1e12, 1e-10)):
        assert _curl_iterate.acceptance(np.array([1.0, ratio])) == pytest.approx(expected, rel=1e-12, abs=0)


def _matrix(monkeypatch):
    """The corrections solve a block 1% off."""
    solve, calls = _curl_iterate.projected_pcg, []

    def wrong(A, b, *args):
        calls.append(None)
        return solve(A if len(calls) == 1 else 1.01*A, b, *args)
    monkeypatch.setattr(_curl_iterate, "projected_pcg", wrong)


def _early(monkeypatch):
    """Every iteration stops at a relative residual of 1e-6."""
    monkeypatch.setattr(_curl_iterate, "CG_RTOL", 1e-6)


def _noise(monkeypatch):
    """The preconditioned residual of every solve carries 1% noise."""
    solve, random = _curl_iterate.projected_pcg, np.random.default_rng(3)

    def wrong(A, b, *args):
        x, converged, used = solve(A, b, *args)
        return x*(1 + 1e-2*random.standard_normal(len(x))), converged, used
    monkeypatch.setattr(_curl_iterate, "projected_pcg", wrong)


def _projection(monkeypatch):
    """No projection of the residual."""
    monkeypatch.setattr(_curl_iterate.KernelProjection, "__call__", lambda self, r, counts: r)


@pytest.mark.parametrize("permeability", [1e4, 1e6])
@pytest.mark.parametrize("fault", [_matrix, _early, _noise, _projection])
def test_no_wrong_answer_is_accepted(fault, permeability, monkeypatch):
    reference(permeability)
    fault(monkeypatch)
    try:
        result = solve_magnetostatics_3d(**problem(permeability), solver="hx-pcg", direct_fallback=False)
    except ValueError as refused:
        assert "did not reach its accuracy" in str(refused)
    else:
        assert error(result, permeability) <= 1e-10


def test_a_refusal_names_the_permeabilities(monkeypatch):
    monkeypatch.setattr(_curl_iterate, "ACCEPT_B_LARGEST", 1e-15)
    with pytest.raises(ValueError, match=r"its last correction was .* above 1e-15; the permeabilities span a factor of "
                                         r"1e\+04"):
        solve_magnetostatics_3d(**problem(1e4), solver="hx-pcg", direct_fallback=False)
