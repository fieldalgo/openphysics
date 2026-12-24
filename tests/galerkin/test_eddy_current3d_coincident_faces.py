"""Boundary faces that lie on other boundary faces without sharing their nodes: the 3D eddy-current solves warn.

Two bars touching at a joint, meshed with shared nodes, with their own nodes on the joint, or 1 um apart
(coincident_faces_cases). The split mesh is a gap with n x H = 0 on both sides; the check finds it, names the
regions and leaves every result unchanged.
"""
import warnings

import coincident_faces_cases as c
import numpy as np
import pytest
from galerkin import _coincident_faces3d
from galerkin.circuit_eddy_current import Circuit, CurrentSource, FieldBranch
from galerkin.circuit_eddy_current3d import solve_circuit_eddy_current_3d
from galerkin.eddy_current3d import (
    CoincidentBoundaryFacesWarning,
    StrandedCoil,
    Translation,
    solve_eddy_current_3d,
)
from galerkin.transient_eddy_current3d import solve_transient_eddy_current_3d

W = 2 * np.pi * 50.0
DIAGONAL = float(np.linalg.norm([c.LX, c.LY, c.LZ]))


def _steady(mesh, **more):
    return solve_eddy_current_3d(mesh, angular_frequency=W, electrical_conductivity=c.conductivity(mesh),
                                 flux_walls=c.WALLS, wall_vector_potential=c.applied(), **more)


def _transient(mesh):
    a = c.applied()
    return solve_transient_eddy_current_3d(mesh, time=np.linspace(0.0, 0.004, 5),
                                           electrical_conductivity=c.conductivity(mesh), flux_walls=c.WALLS,
                                           wall_vector_potential=lambda p, t: a(p) * min(t / 0.002, 1.0))


def _circuit(mesh):
    return solve_circuit_eddy_current_3d(
        mesh, time=np.linspace(0.0, 0.004, 5), coils={"c": StrandedCoil(c.sheet_coil(mesh))},
        circuit=Circuit([CurrentSource("s", "0", "x", current=lambda t: 100.0 * min(t / 0.002, 1.0)),
                         FieldBranch("c", "x", "0")]),
        electrical_conductivity=c.conductivity(mesh), flux_walls=c.WALLS)


def _warnings(run):
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        result = run()
    return result, [w for w in seen if issubclass(w.category, CoincidentBoundaryFacesWarning)]


def test_split_bars_warn_once_with_the_count_and_the_regions():
    mesh = c.bars("split")
    info = _coincident_faces3d.coincident_boundary_faces(mesh)
    assert info["count"] == 128 and info["region_pairs"] == c.split_count()
    lo, hi = info["box"]
    np.testing.assert_allclose(lo, [0.15, 0.03, 0.03], atol=1e-12)
    np.testing.assert_allclose(hi, [0.16, 0.07, 0.07], atol=1e-12)
    _, seen = _warnings(lambda: _steady(mesh))
    assert len(seen) == 1
    text = str(seen[0].message)
    assert text.startswith("128 boundary faces") and "bar1 | bar2: 64" in text and "air | bar2: 64" in text
    assert "n x H = 0" in text and "Merge the nodes" in text


@pytest.mark.parametrize("kind", ["merged", "gap"])
def test_shared_nodes_and_a_real_gap_do_not_warn(kind):
    mesh = c.bars(kind)
    assert _coincident_faces3d.coincident_boundary_faces(mesh) is None
    with warnings.catch_warnings():
        warnings.simplefilter("error", CoincidentBoundaryFacesWarning)
        _steady(mesh)


@pytest.mark.parametrize("solve", [_transient, _circuit], ids=["transient", "circuit"])
def test_the_transient_and_circuit_solves_warn_too(solve):
    _, seen = _warnings(lambda: solve(c.bars("split")))
    assert len(seen) == 1 and str(seen[0].message).startswith("128 boundary faces")
    _, seen = _warnings(lambda: solve(c.bars("merged")))
    assert seen == []


def test_a_moving_bar_with_its_own_nodes_on_a_conductor_at_rest_warns():
    # Shared nodes are refused by the contact rule; own nodes get past it, and the warning says what that means.
    motion = [Translation(["bar2"], (1.0, 0.0, 0.0))]
    result, seen = _warnings(lambda: _steady(c.stacked(split=True), motion=motion))
    assert len(seen) == 1 and "bar1 | bar2" in str(seen[0].message)
    assert result.motion_info is not None
    with warnings.catch_warnings():
        warnings.simplefilter("error", CoincidentBoundaryFacesWarning)
        with pytest.raises(ValueError, match="touches conducting tetrahedra outside it"):
            _steady(c.stacked(split=False), motion=motion)


def test_the_tolerance_and_faces_that_share_some_nodes():
    near = _coincident_faces3d.coincident_boundary_faces(c.bars("split", offset=1e-12 * DIAGONAL))
    assert near["count"] == 128
    assert _coincident_faces3d.coincident_boundary_faces(c.bars("split", offset=1e-6 * DIAGONAL)) is None
    mesh = c.bars("split", keep="perimeter")
    info = _coincident_faces3d.coincident_boundary_faces(mesh)
    assert set(info["region_pairs"]) == {("bar1", "bar2")}
    faces = info["faces"]
    corners = [np.sort(mesh.nodes[f], axis=0) for f in faces]
    shared = [np.intersect1d(faces[i], faces[j]).size for i in range(len(faces)) for j in range(len(faces))
              if i != j and np.allclose(corners[i], corners[j], rtol=0, atol=1e-12)]
    assert len(shared) == len(faces) and 2 in shared and max(shared) < 3   # two of three nodes shared: counted


def test_the_check_changes_no_result(monkeypatch):
    mesh = c.bars("split")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", CoincidentBoundaryFacesWarning)
        ignored = _steady(mesh)
    recorded, seen = _warnings(lambda: _steady(mesh))
    from galerkin import eddy_current3d
    monkeypatch.setattr(eddy_current3d, "warn_coincident_boundary_faces", lambda mesh: None)
    unchecked, none = _warnings(lambda: _steady(mesh))
    assert len(seen) == 1 and none == []
    for name in ("vector_potential", "electric_field", "magnetic_flux_density", "dissipated_power", "current"):
        for other in (recorded, unchecked):
            assert np.array_equal(getattr(ignored, name), getattr(other, name)), name
