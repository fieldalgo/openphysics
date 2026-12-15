# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""S6: ``thermal.transient3d`` with ``radiation`` against scikit-fem on the simcase-built mesh.

Pre-registered before measuring (docs/packages/simcase/thermal_transient3d.md#radiation). A two-box
document on the meshloom route (boxes a: x in [0, 6] mm, k 2 W/(m K), rho c 2e6 J/(m^3 K); b: x in
[6, 10] mm, k 20 W/(m K), rho c 3e6 J/(m^3 K); 2 mm square section), 700 K initially and on x0,
radiation on x1 (emissivity 0.8, ambient 290 K) and y1 (0.4, 320 K), convection on x1 (h 20 W/(m^2 K),
300 K), an inward flux of 2e4 W/m^2 on z0 and 1e7 W/m^3 in box a, five backward-Euler steps over 5 s.

scikit-fem assembles its own P1 consistent capacity, conduction, convection, flux and radiation forms
on the same nodes and tetrahedra and solves each step by its own Newton loop. The coefficients are
taken from each tetrahedron's centroid x, the faces from the node coordinates (both independent of
simcase's tags and regions). Facet quadrature of order 6: every face integrand has degree <= 5, exact
in both tools. Gate 1e-9 relative on the temperature and the outward radiative rate histories.
"""
import copy

import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool

meshloom = pytest.importorskip("meshloom")
if not meshloom.kernel_available():
    pytest.skip("meshloom's compiled kernel is not built in this environment", allow_module_level=True)

from simcase import Document, run  # noqa: E402

SAME = 1e-9
FACET_ORDER = 6
SPLIT = 6e-3
K = {"a": 2.0, "b": 20.0}
RC = {"a": 2e6, "b": 3e6}
T0, Q, Q_IN = 700.0, 1e7, 2e4
RAD = {"x1": (0.8, 290.0), "y1": (0.4, 320.0)}
H, T_CONV = 20.0, 300.0
TIMES = np.linspace(0.0, 5.0, 6)


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _document():
    keys = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
    boxes = {"a": (0, 6, 0, 2, 0, 2), "b": (6, 10, 0, 2, 0, 2)}
    comp = {"dimension": "3d", "length_unit": "mm", "domain": dict(zip(keys, (0, 10, 0, 2, 0, 2))),
            "background": {"material": None},
            "features": [{"name": n, "type": "box", **dict(zip(keys, map(float, b))), "material": n}
                         for n, b in boxes.items()]}
    return {"openphysics": "0.3", "name": "radiating two boxes", "geometry": {"version": 1, "components": {"c": comp}},
            "materials": {m: {"thermal_conductivity": f"{K[m]} W/(m K)",
                              "volumetric_heat_capacity": f"{RC[m]} J/(m^3 K)"} for m in K},
            "physics": {"h": {"type": "thermal.transient3d", "initial_temperature": f"{T0} K",
                              "prescribed_temperature": {"x0": f"{T0} K"},
                              "heat_source_density": {"a": f"{Q} W/m^3"},
                              "inward_heat_flux": {"z0": f"{Q_IN} W/m^2"},
                              "convection": {"x1": {"heat_transfer_coefficient": f"{H} W/(m^2 K)",
                                                    "ambient_temperature": f"{T_CONV} K"}},
                              "radiation": {t: {"emissivity": e, "ambient_temperature": f"{a} K"}
                                            for t, (e, a) in RAD.items()}}},
            "study": {"type": "transient", "time": {"unit": "s", "values": TIMES.tolist()}},
            "mesh": {"element_size": "1 mm"}}


def _reference(skfem, nodes, tets):
    from skfem.helpers import dot, grad
    m = skfem.MeshTet(nodes.T.copy(), tets.T.copy())
    element = skfem.ElementTetP1()
    basis = skfem.Basis(m, element)
    centroid_x = m.p[0, m.t].mean(axis=0)
    in_a = centroid_x < SPLIT
    k_elem = np.where(in_a, K["a"], K["b"])
    rc_elem = np.where(in_a, RC["a"], RC["b"])
    q_elem = np.where(in_a, Q, 0.0)
    facets = m.boundary_facets()
    mid = m.p[:, m.facets[:, facets]].mean(axis=1)
    tol = 1e-9

    def on(axis, value):
        return skfem.FacetBasis(m, element, facets=facets[np.abs(mid[axis] - value) < tol], intorder=FACET_ORDER)

    x1, y1, z0 = on(0, 10e-3), on(1, 2e-3), on(2, 0.0)

    @skfem.BilinearForm
    def capacity(u, v, w):
        return w["rc"] * u * v

    @skfem.BilinearForm
    def conduction(u, v, w):
        return w["k"] * dot(grad(u), grad(v))

    @skfem.LinearForm
    def volume(v, w):
        return w["q"] * v

    @skfem.BilinearForm
    def robin(u, v, w):
        return H * u * v

    @skfem.LinearForm
    def ambient(v, w):
        return H * T_CONV * v

    @skfem.LinearForm
    def flux(v, w):
        return Q_IN * v

    def radiated(eps, t_rad):
        @skfem.LinearForm
        def form(v, w):
            return eps * SIGMA * (w["T"] ** 4 - t_rad ** 4) * v
        return form

    def tangent(eps):
        @skfem.BilinearForm
        def form(u, v, w):
            return 4 * eps * SIGMA * w["T"] ** 3 * u * v
        return form

    def per_element(values):
        """An elementwise constant at every quadrature point of the basis (elements x points)."""
        return np.repeat(values[:, None], basis.X.shape[1], axis=1)

    M = capacity.assemble(basis, rc=per_element(rc_elem)).tocsr()
    A = (conduction.assemble(basis, k=per_element(k_elem)) + robin.assemble(x1)).tocsr()
    b = volume.assemble(basis, q=per_element(q_elem)) + ambient.assemble(x1) + flux.assemble(z0)
    fixed = np.flatnonzero(np.abs(m.p[0]) < tol)
    radiating = [(x1, *RAD["x1"]), (y1, *RAD["y1"])]
    T = np.full(basis.N, T0)
    temperatures, rates = [T.copy()], []
    for dt in np.diff(TIMES):
        previous = T.copy()
        for _ in range(50):
            R = M @ (T - previous) / dt + A @ T - b
            J = M / dt + A
            for fb, eps, t_rad in radiating:
                R = R + radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T))
                J = J + tangent(eps).assemble(fb, T=fb.interpolate(T))
            d = skfem.solve(*skfem.condense(J.tocsr(), -R, D=fixed))
            T = T + d
            if np.max(abs(d)) <= 1e-13 * np.max(abs(T)):
                break
        temperatures.append(T.copy())
        rates.append(sum(radiated(eps, t_rad).assemble(fb, T=fb.interpolate(T)) for fb, eps, t_rad in radiating))
    return np.array(temperatures), np.array(rates)


def test_s6_radiating_two_boxes_same_mesh(skfem):
    clock = Stopwatch()
    with clock("openphysics"):
        result = run(Document.from_dict(copy.deepcopy(_document())), verbose=False)
    assert result.route == "meshloom" and result.result_format == "thermal.transient3d-result-v3"
    nodes, tets = np.asarray(result.mesh.nodes, dtype=float), np.asarray(result.mesh.tets, dtype=np.int64)
    with clock("reference"):
        temperature, radiative = _reference(skfem, nodes, tets)
    observables = [
        observable("nodal temperature at every stored time", "K", "max relative difference",
                   relative_difference(result.temperature, temperature), SAME),
        observable("outward radiative heat rate at every interval", "W", "max relative difference",
                   relative_difference(result.solution.outward_radiative_heat_rate, radiative), SAME)]
    for o in observables:
        print(f"S6 {o['name']}: {o['value']:.3e}")
    emit(make_record(
        case="simcase-thermal-transient3d-radiation-two-boxes",
        analytical_acceptance="tests/simcase/test_thermal_transient3d_radiation.py "
                              "(docs/packages/simcase/thermal_transient3d.md)",
        stopwatch=clock,
        physics="3D transient heat conduction in two materials with surface radiation, convection and a flux face",
        api="simcase.run (thermal.transient3d with radiation)",
        discretization="P1 tetrahedra, consistent mass, backward Euler, seven-point degree-5 triangle rule, "
                       "Newton on the exact tangent at every step",
        tool="scikit-fem", tool_discretization=f"ElementTetP1 mass and stiffness, FacetBasis intorder {FACET_ORDER}, "
                                               "backward Euler with its own Newton loop",
        matched=["same nodes and tetrahedra (the simcase meshloom mesh at 1 mm)",
                 "coefficients by tetrahedron centroid x (< 6 mm: box a), faces by node coordinates",
                 "700 K initially and on x0; x1: radiation 0.8 to 290 K and convection 20 W/(m^2 K) to 300 K; "
                 "y1: radiation 0.4 to 320 K; z0: inward flux 2e4 W/m^2; 1e7 W/m^3 in box a",
                 "five backward-Euler steps over 5 s; face integrands of degree <= 5: both rules exact"],
        not_matched=["unknowns: galerkin solves for the increment from the component's reference temperature, "
                     "the reference for the absolute temperature"],
        observables=observables))
    for o in observables:
        assert o["passed"], o
