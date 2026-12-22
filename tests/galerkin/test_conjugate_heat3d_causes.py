# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.conjugate_heat3d: experiments on the causes of the criteria not met (registered 2026-12-22 before the
judged runs; docs/packages/galerkin/conjugate_heat3d.md, "Causes of the criteria not met").

E1 (cause of the slab orders, V2a/V2b; V2a re-registered with the post hoc result known, V2b measured for the
first time): the slabs on box cells (4n, n, n), n = 4, 8, 16, the depth refined with y. Asserted: the P1 orders
(none), met. The P2 solves at n = 16 (140,481 and 208,593 unknowns, 5.8 and 11.8 GiB) are measured outside the
suite; their numbers and the Nusselt numbers not met are in the docs.

F1 (re-registered with the post hoc result known; slow): V2e with an 8 mm duct, P2 on cells (32, 8). The original
criterion's two clauses are judged separately: (ii) Nu at 7 mm within 3% of 3.608 is met and asserted; (i)
3.091 <= Nu <= 3.608 is registered, not met (3.6096, as expected before the run) and not asserted. Cause rule
(the 4 mm duct is not thermally developed): clause (ii) holds and the bulk gradient over the last millimetre
before 7 mm is within 1% of the developed 10,000 K/m.
"""
import numpy as np
import pytest

import conjugate_heat3d_cases as cases
from galerkin.conjugate_heat3d import solve_conjugate_heat_3d
from galerkin.mesh3d import box_mesh

P = cases.PLATES
GRADIENT = P["q"] / (P["rho_c"] * P["U_m"] * P["b"])


# -- E1 -------------------------------------------------------------------------------------------

def plate_mesh(n, conjugate=False):
    """cases.plate_mesh with n cells over the depth w instead of one (the only change)."""
    b, s, L, w = P["b"], P["s"], P["L"], P["w"]
    if not conjugate:
        ys = np.linspace(-b, b, n + 1)
    else:
        ns = max(n // 4, 1)
        ys = np.concatenate([np.linspace(-b - s, -b, ns + 1), np.linspace(-b, b, n + 1)[1:],
                             np.linspace(b, b + s, ns + 1)[1:]])
    mesh = cases.mapped(box_mesh(1.0, 1.0, 1.0, 4 * n, len(ys) - 1, n), np.linspace(0, L, 4 * n + 1), ys,
                        np.linspace(0, w, n + 1))
    if conjugate:
        mesh = cases.with_regions(mesh, lambda c: np.abs(c[:, 1]) > b)
    top, bottom = ys[-1], ys[0]
    tol = 1e-9 * L
    return cases.retag(mesh, {
        "inlet": lambda c: np.abs(c[:, 0]) < tol,
        "outlet_solid": lambda c: (np.abs(c[:, 0] - L) < tol) & (np.abs(c[:, 1]) > b),
        "outlet": lambda c: np.abs(c[:, 0] - L) < tol,
        "bottom": lambda c: np.abs(c[:, 1] - bottom) < tol, "top": lambda c: np.abs(c[:, 1] - top) < tol})


def slab_errors(n, conjugate):
    """(largest nodal error, largest interface error) of P1 without stabilization on plate_mesh(n)."""
    mesh = plate_mesh(n, conjugate)
    points = cases.dof_coordinates(mesh, 1)
    inlet = np.flatnonzero(np.abs(points[:, 0]) < 1e-15)
    prescribed = {int(d): float(cases.plate_temperature(points[d:d + 1], conjugate)[0]) for d in inlet}
    flux = {"bottom": P["q"], "top": P["q"], "outlet": P["k"] * GRADIENT}
    if conjugate:
        flux["outlet_solid"] = P["k_s"] * GRADIENT
        materials = dict(thermal_conductivity={"solid": P["k_s"], "fluid": P["k"]},
                         volumetric_heat_capacity={"solid": 0.0, "fluid": P["rho_c"]})
    else:
        materials = dict(thermal_conductivity=P["k"], volumetric_heat_capacity=P["rho_c"])
    result = solve_conjugate_heat_3d(mesh, prescribed_velocity=cases.plate_velocity, prescribed_temperature=prescribed,
                                     inward_heat_flux=flux, element_order=1, stabilization="none", **materials)
    assert cases.balance_ok(result)                                                         # V3a
    error = np.abs(result.temperature - cases.plate_temperature(points, conjugate))
    return error.max(), error[np.abs(np.abs(points[:, 1]) - P["b"]) < 1e-15].max()


@pytest.mark.parametrize("conjugate", [False, True])
def test_e1_mesh_refines_the_depth_with_y(conjugate):
    mesh = plate_mesh(8, conjugate)
    depth = np.unique(np.round(mesh.nodes[:, 2], 15))
    assert len(depth) == 9 and np.allclose(np.diff(depth), P["w"] / 8)
    assert np.allclose(np.diff(np.unique(np.round(mesh.nodes[:, 0], 15))), P["L"] / 32)


@pytest.mark.slow
@pytest.mark.parametrize("conjugate", [False, True])
def test_e1_slab_p1_orders_with_the_depth_refined(conjugate):
    errors = np.array([slab_errors(n, conjugate) for n in (4, 8, 16)])
    rates = np.log2(errors[-2] / errors[-1])
    assert rates[0] >= 1.85, (rates, errors)                                               # nodal
    if conjugate:
        assert rates[1] >= 1.85, (rates, errors)                                           # interface


# -- F1 -------------------------------------------------------------------------------------------

D = cases.DUCT


@pytest.mark.slow
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_f1_conjugate_duct_of_8_mm(monkeypatch, stabilization):
    monkeypatch.setitem(D, "L", 8e-3)
    mesh = cases.duct_mesh(32, 8, conjugate=True)
    C = cases.duct_gradient(conjugate=True)
    result = solve_conjugate_heat_3d(
        mesh, thermal_conductivity={"solid": D["k_s"], "fluid": D["k"]},
        volumetric_heat_capacity={"solid": 0.0, "fluid": D["rho_c"]}, prescribed_velocity=cases.duct_velocity,
        prescribed_temperature={"inlet": D["T0"]},
        inward_heat_flux={"walls": D["q"], "inlet_solid": -D["k_s"] * C, "outlet": D["k"] * C,
                          "outlet_solid": D["k_s"] * C},
        element_order=2, stabilization=stabilization)
    assert cases.balance_ok(result)                                                        # V3a
    nusselt = cases.duct_nusselt(mesh, result, 7e-3, conjugate=True)
    assert abs(nusselt / cases.NUSSELT_H1 - 1) <= 3e-2, nusselt                            # clause (ii)
    # Clause (i), nusselt <= 3.608, is not met (3.6096) and is not asserted.

    def bulk(x):
        return cases.plane_average(mesh, result, x, weight=lambda p: cases.duct_velocity(p)[:, 0])

    gradient = (bulk(7e-3) - bulk(6e-3)) / 1e-3
    assert abs(gradient / C - 1) <= 1e-2, gradient                                         # cause rule
