# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P2 steady heat: linear patch fields, curved-triangle Jacobians, P1 unchanged and the refusals.

Gates registered before the results (docs/packages/galerkin/thermal_p2.md, "Validation"):
- G-4: on the curved annulus A(1, 3, n) and spherical shell S(1, 3, n), n = 2, 4, 8, the linear field
  T = 0.3 + 1.7x - 0.9y (S: 0.4 + 1.3z + 0.2r) from (a) tag temperatures on every boundary tag, (b) tag
  temperature inside and convection h = 7 outside with the ambient T + k G.n / h, (c) as (b) with the inward
  heat flux k G.n: every unknown within 1e-11 max|T|, the centroid flux within 1e-10 k|G|;
- G-6: every curved triangle of A, S and the two-layer annulus T at n = 2, 4, 8, 16 has det J > 0 on the
  231-point barycentric lattice; a folded mesh (annulus 1..1.05, one radial and 3 angular divisions) is refused;
- G-7: element_order=1 equals the call without it, every result array bit for bit;
- G-10: the refused combinations raise.

Measured (first run): the annulus patches within 1.4e-14 (unknowns) and 3.7e-14 (flux); curved-triangle
lattice minima of det J / (2 straight area) A 0.506, 0.804, 0.913, 0.959; S 0.882, 0.952, 0.978, 0.990;
T -0.483 (n = 2), 0.334, 0.681, 0.843.

Registered, not met (first run; recorded with their numbers, not asserted; the gates are unchanged):
- G-4 on S as registered: T = 0.4 + 1.3z + 0.2r solves the axisymmetric equation only with the source
  Q = -0.2 k / r, which the registration did not list; without it the field is not a solution, and the
  largest unknown error is 2.2e-2 to 2.1e-1 of max|T| (flux 0.14 to 1.2 of k|G|), n = 2 to 8. With that
  source (an interpretation, labelled; asserted at the registered thresholds) every unknown is within
  1.8e-14 and the flux within 8.3e-14.
- G-6 on the two-layer annulus T at n = 2: the curved interface folds (smallest ratio -0.483); the solve
  refuses it (tests/galerkin/test_heat_p2_curved.py). n = 4, 8, 16 are met.
"""
import numpy as np
import pytest

from galerkin.thermal import ThermalConductivityModel
from galerkin import _heat_p2
from galerkin.thermal import solve_steady_heat
from curved_p2_cases import Captured, annulus, circles, dof_points, lattice_min_det, layered, shell

K = 2.0
G_A = np.array([1.7, -0.9])                   # grad T on the annulus, in (x, y)
G_S = np.array([0.2, 1.3])                    # grad T on the shell, in (r, z)


def _linear(G, c):
    return lambda p: c + p[..., 0]*G[0] + p[..., 1]*G[1]


def _patch(geometry, variant, n, with_source=False):
    """(largest unknown error / max|T|, largest flux error / (k |G|)) of one registered patch solve."""
    if geometry == "A":
        mesh, G, c, axi, natural = annulus(1, 3, n), G_A, 0.3, False, ()
    else:
        mesh, G, c, axi, natural = shell(1, 3, n), G_S, 0.4, True, ("axis_top", "axis_bottom")
    edges = circles(inner=1, outer=3)
    T = _linear(G, c)
    kw = dict(coordinate_system="axisymmetric" if axi else "cartesian")
    if with_source:
        kw["heat_source_density"] = lambda p: -G[0]*K/p[:, 0]
    if variant == "a":
        kw["prescribed_temperature"] = {tag: T for tag in ("inner", "outer", *natural)}
    elif variant == "b":
        kw["prescribed_temperature"] = {"inner": T}
        kw["convection"] = {"outer": (7.0, lambda p, nrm: T(p) + K*(nrm @ G)/7.0)}
    else:
        kw["prescribed_temperature"] = {"inner": T}
        kw["inward_heat_flux"] = {"outer": lambda p, nrm: K*(nrm @ G)}
    with Captured(_heat_p2) as seen:
        result = solve_steady_heat(mesh, thermal_conductivity=K, element_order=2, curved_edges=edges, **kw)
    exact = T(dof_points(mesh, edges))
    unknowns = np.abs(seen.last["full_temperature"] - exact).max()/np.abs(exact).max()
    flux = np.abs(result.heat_flux + K*G).max()/(K*np.linalg.norm(G))
    return unknowns, flux


@pytest.mark.parametrize("variant", ("a", "b", "c"))
@pytest.mark.parametrize("n", (2, 4, 8))
def test_annulus_patch(variant, n):
    unknowns, flux = _patch("A", variant, n)                                    # G-4
    assert unknowns <= 1e-11 and flux <= 1e-10, (variant, n, unknowns, flux)


@pytest.mark.parametrize("variant", ("a", "b", "c"))
@pytest.mark.parametrize("n", (2, 4, 8))
def test_shell_patch_as_registered_and_with_its_source(variant, n):
    """Registered, not met as written (no source): measured, not asserted. With the source the field needs
    (interpretation, labelled): asserted at the registered thresholds."""
    _patch("S", variant, n)                                                     # runs; the miss is recorded
    unknowns, flux = _patch("S", variant, n, with_source=True)
    assert unknowns <= 1e-11 and flux <= 1e-10, (variant, n, unknowns, flux)


@pytest.mark.parametrize("name,build,edges,levels", [
    ("A", lambda n: annulus(1, 3, n), circles(inner=1, outer=3), (2, 4, 8, 16)),
    ("S", lambda n: shell(1, 3, n), circles(inner=1, outer=3), (2, 4, 8, 16)),
    ("T", lambda n: layered(1, 2, 3, n), circles(inner=1, interface=2, outer=3), (4, 8, 16)),
])
def test_curved_jacobians_are_positive(name, build, edges, levels):
    for n in levels:                                                            # G-6 (T n = 2: not met, above)
        smallest, count = lattice_min_det(build(n), edges)
        assert count > 0 and smallest > 0, (name, n, smallest)


def test_a_folded_triangle_is_refused():
    mesh = annulus(1, 1.05, 1, angular=3)                                       # G-6: 120 degree edges
    with pytest.raises(ValueError, match="folds its triangle"):
        solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature={"inner": 1.0, "outer": 2.0},
                          element_order=2, curved_edges=circles(inner=1, outer=1.05))


def _fields(result):
    return {k: v for k, v in vars(result).items() if isinstance(v, np.ndarray)}


def test_element_order_1_is_the_p1_solve_bit_for_bit():
    """G-7: the P1 solve with element_order=1 is the call without it."""
    mesh = annulus(1, 3, 4)
    inner = [int(i) for i in np.unique(mesh.boundary_edges["inner"])]
    cases = [
        (mesh, dict(prescribed_temperature={i: 350.0 for i in inner}, heat_source_density=40.0,
                    convection={"outer": (50.0, 300.0)})),
        (mesh, dict(prescribed_temperature={}, inward_heat_flux={"inner": 1000.0},
                    convection={"outer": (50.0, lambda p, nrm: 300.0 + p[:, 0])})),
        (shell(1, 3, 4), dict(prescribed_temperature={i: 400.0 for i in range(9)},
                              convection={"outer": (20.0, 300.0)}, coordinate_system="axisymmetric")),
    ]
    for m, kw in cases:
        plain = _fields(solve_steady_heat(m, thermal_conductivity=K, **kw))
        ordered = _fields(solve_steady_heat(m, thermal_conductivity=K, element_order=1, **kw))
        assert plain.keys() == ordered.keys()
        for name in plain:
            assert np.array_equal(plain[name], ordered[name]), name


def test_p1_tag_keys_are_their_node_keys():
    """Tag keys with element_order=1 expand to node keys (nodes in increasing order), bit for bit."""
    mesh = annulus(1, 3, 4)
    f = lambda p: 300.0 + p[:, 0]                                               # noqa: E731
    inner = np.unique(mesh.boundary_edges["inner"])
    by_tag = _fields(solve_steady_heat(mesh, thermal_conductivity=K, prescribed_temperature={"inner": f},
                                       convection={"outer": (50.0, 300.0)}))
    by_node = _fields(solve_steady_heat(
        mesh, thermal_conductivity=K, prescribed_temperature={int(i): float(v) for i, v in zip(inner, f(mesh.nodes[inner]))},
        convection={"outer": (50.0, 300.0)}))
    for name in by_tag:
        assert np.array_equal(by_tag[name], by_node[name]), name


def test_refusals():
    """G-10."""
    mesh = annulus(1, 3, 2)
    edges = circles(inner=1, outer=3)
    base = dict(thermal_conductivity=K, prescribed_temperature={"inner": 300.0, "outer": 400.0})
    for value in (0, 3, True, 2.0, "2"):
        with pytest.raises(ValueError, match="element_order"):
            solve_steady_heat(mesh, element_order=value, **base)
    with pytest.raises(ValueError, match="curved_edges needs element_order=2"):
        solve_steady_heat(mesh, curved_edges=edges, **base)
    for name, value in (("radiation", {"outer": (0.5, 300.0)}), ("natural_convection", {"outer": (1.0, 300.0)}),
                        ("enclosure_radiation", {"outer": (0.5, 300.0)}), ("motion", object())):
        with pytest.raises(ValueError, match=name):
            solve_steady_heat(mesh, element_order=2, **{name: value}, **base)
    model = ThermalConductivityModel(evaluate=lambda t: 1.0 + 0*t, temperature_range=(1.0, 1000.0))
    with pytest.raises(ValueError, match="conductivity model"):
        solve_steady_heat(mesh, element_order=2, **{**base, "thermal_conductivity": model})
    with pytest.raises(ValueError, match="motion"):
        solve_steady_heat(mesh, motion=object(), **{**base, "prescribed_temperature": {"inner": 300.0}})
    for bad in ({"nowhere": ((0, 0), 1.0)}, {"inner": ((0, 0), 1.1)}, {"inner": (0, 0)}, {}):
        with pytest.raises(ValueError):
            solve_steady_heat(mesh, element_order=2, curved_edges=bad, **base)
    with pytest.raises(ValueError, match="two different values"):
        solve_steady_heat(mesh, thermal_conductivity=K, element_order=2,
                          prescribed_temperature={"inner": 300.0, int(mesh.boundary_edges["inner"][0, 0]): 310.0})
    with pytest.raises(ValueError, match="each connected component"):
        solve_steady_heat(mesh, thermal_conductivity=K, element_order=2, prescribed_temperature={},
                          inward_heat_flux={"inner": 1.0})


def test_jax_values_are_refused():
    """G-10: element_order=2 is NumPy only."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)         # float64 values, so the refusal is the P2 one
    jnp = jax.numpy
    mesh = annulus(1, 3, 2)
    with pytest.raises(TypeError, match="NumPy values only"):
        solve_steady_heat(mesh, thermal_conductivity=jnp.asarray(2.0), element_order=2,
                          prescribed_temperature={"inner": 300.0, "outer": 400.0})


def test_from_mesh_circles_are_the_given_circles():
    """Not registered: curved_edges="from-mesh" reads mesh.boundary_curves, bit for bit the circles by hand."""
    mesh = annulus(1, 3, 4)
    kw = dict(thermal_conductivity=K, prescribed_temperature={"inner": 300.0}, convection={"outer": (50.0, 300.0)},
              element_order=2)
    by_hand = _fields(solve_steady_heat(mesh, curved_edges=circles(inner=1, outer=3), **kw))
    mesh.boundary_curves = circles(inner=1, outer=3)
    from_mesh = _fields(solve_steady_heat(mesh, curved_edges="from-mesh", **kw))
    for name in by_hand:
        assert np.array_equal(by_hand[name], from_mesh[name]), name
