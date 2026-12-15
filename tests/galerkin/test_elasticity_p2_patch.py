# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""P2 plane elasticity: linear patch fields, curved-triangle Jacobians, P1 unchanged and the refusals.

Gates registered before the results (docs/packages/galerkin/elasticity_p2.md, "Validation"):
- G-5: on the curved quarter annulus Q(1, 2, n) and Kirsch plate K(1, 4, n), n = 2, 4, 8, both planes, the
  linear field u = (1e-3 + 2e-3x - 1e-3y, -5e-4 + 1e-3x + 3e-3y) from (a) tag displacements on every boundary
  tag, (b) tag displacements on the straight tags and the traction sigma.n (given normals) on the arcs: every
  unknown within 1e-11 max|u|, the centroid stress within 1e-10 max|sigma|;
- G-6: every curved triangle of Q and K at n = 2, 4, 8, 16 (K also 32) has det J > 0 on the 231-point
  barycentric lattice; a folded mesh (annulus 1..1.05, one radial and 3 angular divisions) is refused;
- G-7: element_order=1 equals the call without it, every result array bit for bit;
- G-10: the refused combinations raise.

Measured (first run): every patch within 1.3e-14 (unknowns) and 3.9e-14 (stress); curved-triangle lattice
minima of det J / (2 straight area) Q 0.804, 0.913, 0.959, 0.980; K 0.909, 0.965, 0.985, 0.993, 0.997.
All met. Post hoc: the JAX refusal test first ran with JAX in float32, where an earlier check refuses
float32; it now enables float64 so that the P2 refusal is the one tested (the same change in
test_heat_p2_patch.py, where the first run already reached the P2 refusal).
"""
import numpy as np
import pytest

from galerkin import _elasticity_p2
from galerkin.elasticity import solve_elasticity
from curved_p2_cases import Captured, annulus, circles, dof_points, kirsch, lattice_min_det, quarter

E, NU = 200e9, 0.3
GRAD = np.array([[2e-3, -1e-3], [1e-3, 3e-3]])
OFFSET = np.array([1e-3, -5e-4])


def linear(p):
    return OFFSET + p @ GRAD.T


def _stress(plane):
    mu = E/(2*(1 + NU))
    lam = E*NU/((1 + NU)*(1 - 2*NU)) if plane == "strain" else E*NU/(1 - NU**2)
    exx, eyy, gxy = GRAD[0, 0], GRAD[1, 1], GRAD[0, 1] + GRAD[1, 0]
    return np.array([(lam + 2*mu)*exx + lam*eyy, lam*exx + (lam + 2*mu)*eyy, mu*gxy])


def _patch(geometry, variant, plane, n):
    """(largest unknown error / max|u|, largest centroid stress error / max|sigma|)."""
    if geometry == "Q":
        mesh, edges, arcs, straight = quarter(1, 2, n), circles(inner=1, outer=2), ("inner", "outer"), ("bottom", "left")
    else:
        mesh, edges, arcs, straight = kirsch(1, 4, n), circles(hole=1), ("hole",), ("right", "top", "bottom", "left")
    held = straight + (arcs if variant == "a" else ())
    prescribed = {(tag, k): (lambda p, k=k: linear(p)[:, k]) for tag in held for k in (0, 1)}
    s = _stress(plane)
    sigma = np.array([[s[0], s[2]], [s[2], s[1]]])
    traction = None if variant == "a" else {tag: (lambda pts, nrm: nrm @ sigma.T) for tag in arcs}
    with Captured(_elasticity_p2) as seen:
        result = solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane=plane, element_order=2,
                                  curved_edges=edges, prescribed_displacement=prescribed, traction=traction)
    exact = linear(dof_points(mesh, edges))
    unknowns = np.abs(seen.last["full_displacement"] - exact).max()/np.abs(exact).max()
    stress = np.abs(result.stress - s).max()/np.abs(s).max()
    return unknowns, stress


@pytest.mark.parametrize("plane", ("strain", "stress"))
@pytest.mark.parametrize("variant", ("a", "b"))
@pytest.mark.parametrize("geometry", ("Q", "K"))
def test_linear_patch(geometry, variant, plane):
    for n in (2, 4, 8):
        unknowns, stress = _patch(geometry, variant, plane, n)                    # G-5
        assert unknowns <= 1e-11 and stress <= 1e-10, (geometry, variant, plane, n, unknowns, stress)


@pytest.mark.parametrize("name,build,edges,levels", [
    ("Q", lambda n: quarter(1, 2, n), circles(inner=1, outer=2), (2, 4, 8, 16)),
    ("K", lambda n: kirsch(1, 4, n), circles(hole=1), (2, 4, 8, 16, 32)),
])
def test_curved_jacobians_are_positive(name, build, edges, levels):
    for n in levels:                                                            # G-6
        smallest, count = lattice_min_det(build(n), edges)
        assert count > 0 and smallest > 0, (name, n, smallest)


def test_a_folded_triangle_is_refused():
    mesh = annulus(1, 1.05, 1, angular=3)                                       # G-6: 120 degree edges
    with pytest.raises(ValueError, match="folds its triangle"):
        solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", element_order=2,
                         curved_edges=circles(inner=1, outer=1.05),
                         prescribed_displacement={("inner", 0): 0.0, ("inner", 1): 0.0})


def _fields(result):
    return {k: v for k, v in vars(result).items() if isinstance(v, np.ndarray)}


def test_element_order_1_is_the_p1_solve_bit_for_bit():
    """G-7."""
    mesh = quarter(1, 2, 4)
    bottom = np.unique(mesh.boundary_edges["bottom"])
    left = np.unique(mesh.boundary_edges["left"])
    held = {**{(int(i), 1): 0.0 for i in bottom}, **{(int(i), 0): 0.0 for i in left}}
    cases = [
        dict(plane="strain", prescribed_displacement=held, traction={"inner": (1e8, 0.0)}),
        dict(plane="stress", prescribed_displacement=held, traction={"inner": lambda p, nrm: -1e8*nrm},
             body_force_density=lambda p: np.column_stack([1e6 + 0*p[:, 0], p[:, 1]*1e5])),
    ]
    for kw in cases:
        plain = _fields(solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, **kw))
        ordered = _fields(solve_elasticity(mesh, youngs_modulus=E, poisson_ratio=NU, element_order=1, **kw))
        assert plain.keys() == ordered.keys()
        for name in plain:
            assert np.array_equal(plain[name], ordered[name]), name


def test_p1_tag_keys_are_their_node_keys():
    """Tag keys with element_order=1 expand to (node, component) keys, nodes in increasing order."""
    mesh = quarter(1, 2, 4)
    kw = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain", traction={"inner": lambda p, nrm: -1e8*nrm})
    by_tag = _fields(solve_elasticity(mesh, prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0}, **kw))
    by_node = _fields(solve_elasticity(mesh, prescribed_displacement={
        **{(int(i), 1): 0.0 for i in np.unique(mesh.boundary_edges["bottom"])},
        **{(int(i), 0): 0.0 for i in np.unique(mesh.boundary_edges["left"])}}, **kw))
    for name in by_tag:
        assert np.array_equal(by_tag[name], by_node[name]), name


def test_refusals():
    """G-10."""
    mesh = quarter(1, 2, 2)
    edges = circles(inner=1, outer=2)
    base = dict(youngs_modulus=E, poisson_ratio=NU, plane="strain",
                prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0}, traction={"inner": (1e6, 0.0)})
    for value in (0, 3, True, 2.0, "2"):
        with pytest.raises(ValueError, match="element_order"):
            solve_elasticity(mesh, element_order=value, **base)
    with pytest.raises(ValueError, match="curved_edges needs element_order=2"):
        solve_elasticity(mesh, curved_edges=edges, **base)
    with pytest.raises(ValueError, match="motion"):
        solve_elasticity(mesh, element_order=2, motion=object(), **base)
    with pytest.raises(ValueError, match="motion"):
        solve_elasticity(mesh, motion=object(), **base)                          # tag keys with motion (P1)
    for bad in ({"nowhere": ((0, 0), 1.0)}, {"inner": ((0, 0), 1.1)}, {"inner": (0, 0)}, {}):
        with pytest.raises(ValueError):
            solve_elasticity(mesh, element_order=2, curved_edges=bad, **base)
    with pytest.raises(ValueError, match="component must be 0 or 1"):
        solve_elasticity(mesh, element_order=2, **{**base, "prescribed_displacement": {("bottom", 2): 0.0}})
    with pytest.raises(ValueError, match="rigid modes"):
        solve_elasticity(mesh, element_order=2, **{**base, "prescribed_displacement": {("bottom", 1): 0.0}})
    with pytest.raises(ValueError, match="two different values"):
        node = int(mesh.boundary_edges["bottom"][0, 0])
        solve_elasticity(mesh, element_order=2, **{**base, "prescribed_displacement": {
            ("bottom", 1): 0.0, ("left", 0): 0.0, (node, 1): 1e-3}})


def test_jax_values_are_refused():
    """G-10: element_order=2 is NumPy only."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)         # float64 values, so the refusal is the P2 one
    jnp = jax.numpy
    mesh = quarter(1, 2, 2)
    with pytest.raises(TypeError, match="NumPy values only"):
        solve_elasticity(mesh, youngs_modulus=jnp.asarray(E), poisson_ratio=NU, plane="strain", element_order=2,
                         prescribed_displacement={("bottom", 1): 0.0, ("left", 0): 0.0}, traction={"inner": (1e6, 0.0)})
