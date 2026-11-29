# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Per-edge current Grams of the panel solvers against an independent quadratic volume solution.

A small version of ``benchmarks/benchmark_panel_edge_currents.py`` (the full study, its plan and its
table are in ``benchmarks/panel_edge_currents_volume.md``): scikit-fem quadratic triangles on a
tensor grid graded geometrically toward the conductor corners, the surface charge density taken
from the solution's normal derivative, and each face's integral of its square completed over the
corner pieces by the corner series, F(rho) = F0 - a rho^(1/3) - b rho - c rho^(5/3).

Both sides converge slowly at the corners, so two things are compared: the values at the test's
resolutions (128 panels per edge; 2 grid lines per octave), and the limits both sequences point
to, with the orders the full study measured (panels: first order from 64 to 128 to 256; volume
levels: second order from 1 to 2 to 4 lines per octave). Tolerances are followed by the values
measured on 2026-11-29 (Linux, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1, scikit-fem 12.0.2).
"""
import numpy as np
import pytest
from crosscheck import Stopwatch, emit, make_record, observable, require_tool
from galerkin import panel_electrostatics as pe

THICKNESS = 35e-6
R0 = 1e-6 * THICKNESS                       # smallest grid cell
WINDOW = (1e-4, 1e-1)                       # fitted cuts rho, relative to the face length
EXPONENTS = (1 / 3, 1.0, 5 / 3, 7 / 3)


def _rect(x0, y0, width):
    return np.array([[x0, y0], [x0 + width, y0], [x0 + width, y0 + THICKNESS], [x0, y0 + THICKNESS]])


def _interval(a, b, singular_a, singular_b, per_octave, cap):
    """Points of [a, b] at offsets R0 2^(k/per_octave) from each singular end, steps at most cap."""
    length, q = b - a, 2.0 ** (1.0 / per_octave)

    def offsets(limit):
        d, out = R0, [0.0]
        while d < limit:
            out.append(d)
            d = min(d * q, d + cap)
        if limit - out[-1] < 0.3 * (out[-1] - out[-2]):
            out.pop()
        return np.asarray(out)

    if singular_a and singular_b:
        half = offsets(length / 2)
        return np.concatenate((a + half, [a + length / 2], (b - half)[::-1]))
    if singular_a:
        return np.concatenate((a + offsets(length), [b]))
    if singular_b:
        return np.concatenate(([a], (b - offsets(length))[::-1]))
    return np.linspace(a, b, max(2, int(np.ceil(length / cap)) + 1))


def _axis(breaks, extent, per_octave, cap):
    points = sorted({0.0, extent, *breaks})
    parts = [_interval(a, b, a in breaks, b in breaks, per_octave, cap)[:-1] for a, b in zip(points, points[1:])]
    return np.concatenate((*parts, [extent]))


def _volume_faces(sk, polygons, box, per_octave, *, grounded_bottom, grounds=()):
    """F0 of every face of conductor 0, in polygon edge order, for unit charge on conductor 0."""
    from scipy.sparse.linalg import splu
    from skfem.helpers import dot, grad

    width, height = box
    cap = min(box) / (8 * per_octave)
    x = _axis({float(v) for p in polygons for v in (p[0, 0], p[1, 0])}, width, per_octave, cap)
    y = _axis({float(v) for p in polygons for v in (p[0, 1], p[2, 1])}, height, per_octave, cap)
    mesh = sk.MeshTri.init_tensor(x, y)
    cx, cy = mesh.p[:, mesh.t].mean(axis=1)
    inside = np.zeros(len(cx), dtype=bool)
    for p in polygons:
        inside |= (cx > p[0, 0]) & (cx < p[1, 0]) & (cy > p[0, 1]) & (cy < p[2, 1])
    mesh = mesh.remove_elements(np.flatnonzero(inside))
    element = sk.ElementTriP2()
    basis = sk.Basis(mesh, element)
    facets = mesh.boundary_facets()
    mid = mesh.p[:, mesh.facets[:, facets]].mean(axis=1).T
    tol = 1e-9 * max(box)

    def on_edge(p, e):
        a, b = p[e], p[(e + 1) % 4]
        t = (b - a) / np.linalg.norm(b - a)
        rel = mid - a
        return facets[(np.abs(rel[:, 0] * t[1] - rel[:, 1] * t[0]) < tol) & (rel @ t > -tol)
                      & (rel @ t < np.linalg.norm(b - a) + tol)]

    surface = [np.concatenate([on_edge(p, e) for e in range(4)]) for p in polygons]
    signal = basis.get_dofs(facets=surface[0]).all()
    held = [basis.get_dofs(facets=surface[k]).all() for k in grounds]
    if grounded_bottom:
        held.append(basis.get_dofs(facets=facets[mid[:, 1] < tol]).all())
    fixed = np.unique(np.concatenate([signal, *held]))
    free = np.setdiff1d(np.arange(basis.N), fixed)

    @sk.BilinearForm
    def laplace(u, v, w):
        return dot(grad(u), grad(v))

    stiffness = laplace.assemble(basis).tocsr()
    potential = np.zeros(basis.N)
    potential[signal] = 1.0
    potential[free] = splu(stiffness[free][:, free].tocsc()).solve(-(stiffness[free] @ potential))
    capacitance = float(potential @ (stiffness @ potential))
    out, total = [], 0.0
    for e in range(4):
        a, b = polygons[0][e], polygons[0][(e + 1) % 4]
        length = float(np.linalg.norm(b - a))
        t = (b - a) / length
        fb = sk.FacetBasis(mesh, element, facets=on_edge(polygons[0], e), intorder=6)
        point = fb.global_coordinates().value
        along = ((point[0] - a[0]) * t[0] + (point[1] - a[1]) * t[1]).ravel()
        g = fb.interpolate(potential).grad
        density = (g[0] * fb.normals[0] + g[1] * fb.normals[1]).ravel() / capacitance
        weights = fb.dx.ravel()
        total += float(weights @ density)
        nodes = (mesh.p[:, np.unique(mesh.facets[:, fb.find])].T - a) @ t
        cuts = np.unique(np.minimum(nodes, length - nodes))
        cuts = cuts[(cuts >= WINDOW[0] * length) & (cuts <= WINDOW[1] * length)]   # cuts on grid lines
        distance = np.minimum(along, length - along)
        partial = np.asarray([np.sum((weights * density * density)[distance > c]) for c in cuts])
        design = np.column_stack([np.ones(len(cuts))] + [-(cuts / length) ** m for m in EXPONENTS])
        out.append(float(np.linalg.lstsq(design, partial, rcond=None)[0][0]))
    return np.asarray(out), capacitance, abs(total)


CASES = {
    "microstrip": dict(
        box=(6e-3, 3e-3), polygons=lambda: [_rect(2.85e-3, 0.2e-3, 0.3e-3)], grounded_bottom=True, grounds=(),
        api="galerkin.panel_electrostatics.solve_grounded_rectangle_edges",
        solve=lambda p, box, n: pe.solve_grounded_rectangle_edges(p, box_size=box, panels_per_edge=n)),
    "coplanar-open-box": dict(
        box=(4e-3, 2e-3), grounded_bottom=False, grounds=(1, 2),
        polygons=lambda: [_rect(1.9e-3, 1e-3 - THICKNESS / 2, 0.2e-3), _rect(1.4e-3, 1e-3 - THICKNESS / 2, 0.3e-3),
                          _rect(2.3e-3, 1e-3 - THICKNESS / 2, 0.3e-3)],
        api="galerkin.panel_electrostatics.solve_open_rectangle_edges",
        solve=lambda p, box, n: pe.solve_open_rectangle_edges(p, box_size=box, ground_indices=(1, 2),
                                                              panels_per_edge=n)),
}


@pytest.mark.parametrize("name", list(CASES))
def test_signal_faces_against_independent_quadratic_volume(name):
    sk = require_tool("scikit-fem")
    case = CASES[name]
    polygons, box = case["polygons"](), case["box"]
    clock = Stopwatch()
    with clock("openphysics"):
        coarse, fine = (case["solve"](polygons, box, n) for n in (64, 128))
    with clock("reference"):
        levels = [_volume_faces(sk, polygons, box, n, grounded_bottom=case["grounded_bottom"], grounds=case["grounds"])
                  for n in (1, 2)]
    g64, g128 = coarse.edge_current_gram[:4, 0, 0], fine.edge_current_gram[:4, 0, 0]
    (v1, _, _), (v2, capacitance, charge) = levels
    panel_limit = 2 * g128 - g64                           # first order in the panel count
    volume_limit = v2 + (v2 - v1) / 3                      # second order in the lines per octave
    at_resolution = np.abs(g128 - v2) / v2
    limits = np.abs(panel_limit - volume_limit) / volume_limit
    capacitance_difference = abs(fine.whole.capacitance_per_permittivity[0, 0] - capacitance) / capacitance
    # the reference's own checks: unit charge from the boundary sum, and the energy capacitance
    assert abs(charge - 1) <= 1e-2                         # direct sum: measured 2.4e-3 (microstrip), 2.6e-3 (open box)
    assert capacitance_difference <= 1e-4                  # measured 2.5e-5, 2.9e-5
    # at the test's resolutions the two differ by their own corner errors, the side faces most
    assert np.max(at_resolution) <= 2e-2                   # measured 1.1e-2, 8.3e-3
    # the limits of the two sequences agree an order of magnitude closer
    assert np.max(limits) <= 2e-3                          # measured 4.6e-4, 7.8e-4
    assert np.max(limits) < np.max(np.abs(g128 - g64) / g128)   # panels' own last change: 6.9e-3, 4.5e-3
    names = ("bottom", "right", "top", "left")
    emit(make_record(
        case=f"panel-edge-currents-{name}", physics="2D homogeneous Laplace boundary",
        api=case["api"], discretization="constant Galerkin boundary panels, 64 and 128 per edge",
        tool="scikit-fem", tool_discretization="ElementTriP2 on a tensor grid graded to the corners, 1 and 2 lines "
                                               "per octave, corner-series tail fit of the squared normal derivative",
        matched=["same rectangles, box and wall conditions; homogeneous permittivity divided out",
                 "unit integrated current on the signal conductor"],
        not_matched=["boundary panels vs quadratic volume elements",
                     "limits assume first order (panels) and second order (volume levels), as measured in the benchmark"],
        observables=[observable("capacitance / permittivity", "1", "relative difference", capacitance_difference, 1e-4)]
        + [observable(f"{face} face Gram at 128 panels and 2 lines per octave", "1/m", "relative difference", value, 2e-2)
           for face, value in zip(names, at_resolution)]
        + [observable(f"{face} face Gram, extrapolated limits", "1/m", "relative difference", value, 2e-3)
           for face, value in zip(names, limits)],
        stopwatch=clock, analytical_acceptance="tests/galerkin/test_panel_edge_currents.py"))
