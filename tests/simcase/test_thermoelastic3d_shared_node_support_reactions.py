# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.thermoelastic3d: ``reaction_force_by_support`` when two supports hold the same (node, component).

A pair that two supports hold counts under the first of them in document order
(``simcase.mechanics3d.support_inputs``). These tests hold that rule and what it implies, measured in
``studies/thermoelastic3d_shared_node_support_reactions.py`` and documented in
docs/packages/simcase/mechanics_thermoelastic3d.md ("Reaction force per support"). Every case: a unit
cube of one material (E = 100 GPa, nu = 0.3, alpha = 10 ppm/K), a uniform 100 K rise and no other load,
so the supports sum to zero; F0 = E alpha dT x 1 m^2 = 1e8 N, meshloom route, h = 0.25 m.

- the sum over the supports is the total reaction (0) within 1e-12 F0, in either key order;
- P (two coplanar rollers ``pad.z0`` and ``rest.z0``, each half of z0, with rollers on z1, x0, y0;
  sigma_zz = -E alpha dT exactly): the two halves sum to F0 within 1e-12 F0, z1, x0 and y0 are exact
  within 1e-12 F0, and swapping the two halves' keys moves exactly the reaction of their shared line
  (within 1e-12 F0) from one to the other;
- D (``z0`` fixed with ``x0`` and ``y0`` rollers, the documentation's pattern): swapping ``z0`` behind the
  rollers moves exactly the shared edges' reaction;
- C1 (rollers x0, x1, y0, z0: no shared pair): +-F0 within 1e-12 F0 in either order; C2 (no rise): 0;
  C3 (P with z0 as one roller): F0 within 1e-12 F0.
"""
import json

import numpy as np
import pytest

E, NU, ALPHA, DT = 100e9, 0.3, 10e-6, 100.0
F0 = E * ALPHA * DT
TOL = 1e-12
HALVES = [{"name": "pad", "type": "box", "xmin": 0, "xmax": 0.5, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5,
           "material": "solid"},
          {"name": "rest", "type": "box", "xmin": 0.5, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 0.5,
           "material": "solid"}]
P = [("pad.z0", "roller"), ("rest.z0", "roller"), ("z1", "roller"), ("x0", "roller"), ("y0", "roller")]
D = [("z0", "fixed"), ("x0", "roller"), ("y0", "roller")]


@pytest.fixture(autouse=True)
def _meshloom():
    meshloom = pytest.importorskip("meshloom")
    if not meshloom.kernel_available():
        pytest.skip("meshloom's compiled kernel is not built in this environment")


def solve(supports, *, features=(), rise=DT, h=0.25):
    from simcase import Document, run
    data = {"openphysics": "0.3", "name": "shared support nodes",
            "geometry": {"version": 1, "components": {"c": {
                "dimension": "3d", "length_unit": "m",
                "domain": {"xmin": 0, "xmax": 1, "ymin": 0, "ymax": 1, "zmin": 0, "zmax": 1},
                "background": {"material": "solid"}, "features": list(features)}}},
            "materials": {"solid": {"thermal_conductivity": "1 W/(m K)", "youngs_modulus": f"{E!r} Pa",
                                    "poisson_ratio": NU, "linear_expansion_coefficient": f"{ALPHA!r} 1/K"}},
            "physics": {"stress": {"type": "mechanics.thermoelastic3d",
                                   "stress_free_temperature": f"{400.0 - rise!r} K",
                                   "prescribed_temperature": {"z1": "400 K"}, "supports": dict(supports)}},
            "mesh": {"element_size": f"{h!r} m"}}
    return run(Document.from_dict(json.loads(json.dumps(data))), verbose=False)


def shared_reaction(result, a, b):
    """N per component: the reaction over the (node, component) pairs both supports hold."""
    from simcase.mechanics3d import support_inputs
    from simcase.thermal3d_natural import selection_faces
    _fixed, _owned, axes = support_inputs(result.doc, result.mesh, result.built)

    def held(key):
        nodes = np.unique(selection_faces(result.doc, result.built.mesh, result.built, key)).tolist()
        return {(n, c) for n in nodes for c in axes[key]}
    reaction = np.asarray(result.solid.reaction_force)
    out = np.zeros(3)
    for n, c in held(a) & held(b):
        out[c] += reaction[n, c]
    return out


def test_p_two_coplanar_halves_sum_exactly_and_the_order_moves_their_shared_line():
    written, swapped = solve(P, features=HALVES), solve(P[1:2] + P[:1] + P[2:], features=HALVES)
    assert np.array_equal(written.mesh.nodes, swapped.mesh.nodes)
    a, b = written.reaction_force_by_support(), swapped.reaction_force_by_support()
    assert list(a) == [k for k, _ in P] and list(b)[:2] == ["rest.z0", "pad.z0"]
    for forces in (a, b):
        assert np.max(np.abs(sum(forces.values()))) <= TOL * F0
        np.testing.assert_allclose(forces["pad.z0"] + forces["rest.z0"], [0, 0, F0], rtol=0, atol=TOL * F0)
        np.testing.assert_allclose(forces["z1"], [0, 0, -F0], rtol=0, atol=TOL * F0)
        for key in ("x0", "y0"):
            np.testing.assert_allclose(forces[key], 0, rtol=0, atol=TOL * F0)
    line = shared_reaction(written, "pad.z0", "rest.z0")
    assert line[2] > 0.1 * F0                                # 0.214 F0 at h = 0.25 m (the study)
    np.testing.assert_allclose(a["pad.z0"] - b["pad.z0"], line, rtol=0, atol=TOL * F0)
    np.testing.assert_allclose(b["rest.z0"] - a["rest.z0"], line, rtol=0, atol=TOL * F0)


def test_d_the_documented_support_pattern_depends_on_the_key_order():
    written, swapped = solve(D), solve(D[1:] + D[:1])
    a, b = written.reaction_force_by_support(), swapped.reaction_force_by_support()
    for forces in (a, b):
        assert np.max(np.abs(sum(forces.values()))) <= TOL * F0
    x_edge, y_edge = shared_reaction(written, "z0", "x0"), shared_reaction(written, "z0", "y0")
    np.testing.assert_allclose(b["x0"] - a["x0"], [x_edge[0], 0, 0], rtol=0, atol=TOL * F0)
    np.testing.assert_allclose(b["y0"] - a["y0"], [0, y_edge[1], 0], rtol=0, atol=TOL * F0)
    np.testing.assert_allclose(a["z0"] - b["z0"], [x_edge[0], y_edge[1], 0], rtol=0, atol=TOL * F0)
    assert abs(x_edge[0]) > 0.05 * F0                       # 0.126 F0 at h = 0.25 m (the study)


@pytest.mark.parametrize("reverse", [False, True])
def test_c1_supports_that_share_no_held_pair_are_exact_in_either_order(reverse):
    supports = [("x0", "roller"), ("x1", "roller"), ("y0", "roller"), ("z0", "roller")]
    forces = solve(supports[::-1] if reverse else supports).reaction_force_by_support()
    np.testing.assert_allclose(forces["x0"], [F0, 0, 0], rtol=0, atol=TOL * F0)
    np.testing.assert_allclose(forces["x1"], [-F0, 0, 0], rtol=0, atol=TOL * F0)
    for key in ("y0", "z0"):
        np.testing.assert_allclose(forces[key], 0, rtol=0, atol=TOL * F0)


def test_c2_no_temperature_rise_gives_no_reaction():
    for force in solve(P, features=HALVES, rise=0.0).reaction_force_by_support().values():
        np.testing.assert_allclose(force, 0, rtol=0, atol=TOL * F0)


def test_c3_one_roller_on_the_whole_face_is_exact():
    supports = [("z0", "roller"), ("z1", "roller"), ("x0", "roller"), ("y0", "roller")]
    forces = solve(supports, features=HALVES).reaction_force_by_support()
    np.testing.assert_allclose(forces["z0"], [0, 0, F0], rtol=0, atol=TOL * F0)
