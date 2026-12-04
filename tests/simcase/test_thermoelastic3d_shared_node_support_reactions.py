# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""mechanics.thermoelastic3d: ``reaction_force_by_support`` when two supports hold the same (node, component).

Since result format v3 each component is split between the supports that hold it by the consistent
boundary traction (``simcase.mechanics3d.support_forces``); before, a shared pair counted under the first
support in document order. Measured in ``studies/thermoelastic3d_shared_node_support_reactions.py`` and
documented in docs/packages/simcase/mechanics_thermoelastic3d.md ("Reaction force per support"). Every
case: a unit cube of one material (E = 100 GPa, nu = 0.3, alpha = 10 ppm/K), a uniform 100 K rise and no
other load, so the supports sum to zero; F0 = E alpha dT x 1 m^2 = 1e8 N, meshloom route.

Criteria (set from the measurement of the rule before v3, before this rule was implemented; the study
records both):
- (a) the sum over the supports is 0 within 1e-12 F0 in either key order;
- (b) the two key orders give equal values, to the last bit;
- (c) a support that shares no held pair equals the reaction summed over its nodes within 1e-12 F0;
- (d) P (``z0`` split into rollers ``pad.z0`` and ``rest.z0``, rollers on z1, x0, y0; sigma_zz = -E alpha dT
  exactly): each half F0 / 2 within 1e-12 F0, z1 -F0, x0 and y0 0, at h = 0.25 and 0.125 m;
- (e) S (``x0`` and ``z0`` fixed) and D (``z0`` fixed, ``x0`` and ``y0`` rollers), no closed form: at
  h = 0.25 and 0.125 m each shared component lies between the two values of the rule before v3, and from
  h = 0.25 to 0.0625 m the change between sizes shrinks;
- (f) C1 (rollers x0, x1, y0, z0: no shared pair): +-F0 within 1e-12 F0 in either order; C2 (no rise): 0;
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


def node_sets(result):
    from simcase.thermal3d_natural import selection_faces
    return {key: set(np.unique(selection_faces(result.doc, result.mesh, result.built, key)).tolist())
            for key in result.doc.si["physics"]["stress"]["supports"]}


def before_v3(result, key, other, c):
    """The rule before v3, component ``c`` of ``key`` against ``other``: (key first, key second)."""
    reaction = np.asarray(result.solid.reaction_force)[:, c]
    nodes = node_sets(result)
    return float(reaction[sorted(nodes[key])].sum()), float(reaction[sorted(nodes[key] - nodes[other])].sum())


@pytest.mark.parametrize("h", [0.25, 0.125])
def test_abd_p_two_coplanar_halves_are_exact_in_either_order(h):
    written, swapped = solve(P, features=HALVES, h=h), solve(P[1:2] + P[:1] + P[2:], features=HALVES, h=h)
    assert np.array_equal(written.mesh.nodes, swapped.mesh.nodes)
    a, b = written.reaction_force_by_support(), swapped.reaction_force_by_support()
    assert list(a) == [k for k, _ in P] and list(b)[:2] == ["rest.z0", "pad.z0"]
    assert set(a) == set(b) and all(np.array_equal(a[k], b[k]) for k in a)
    first, second = before_v3(written, "pad.z0", "rest.z0", 2)
    assert first - second > 0.05 * F0                       # the shared line: 0.214 / 0.0968 F0 (the study)
    for key, want in {"pad.z0": [0, 0, F0 / 2], "rest.z0": [0, 0, F0 / 2], "z1": [0, 0, -F0],
                      "x0": [0, 0, 0], "y0": [0, 0, 0]}.items():
        np.testing.assert_allclose(a[key], want, rtol=0, atol=TOL * F0, err_msg=key)
    assert np.max(np.abs(sum(a.values()))) <= TOL * F0
    reaction = np.asarray(written.solid.reaction_force)
    x0 = sorted(node_sets(written)["x0"])                   # x0 holds x alone: its nodal sum, unchanged
    assert abs(a["x0"][0] - reaction[x0, 0].sum()) <= TOL * F0


@pytest.mark.parametrize("case", ["S", "D"])
def test_e_shared_edges_without_a_closed_form_lie_between_the_two_earlier_values(case):
    supports = [("x0", "fixed"), ("z0", "fixed")] if case == "S" else D
    pairs = [("x0", "z0", 0), ("z0", "x0", 0), ("z0", "x0", 2), ("x0", "z0", 2)] if case == "S" else \
        [("x0", "z0", 0), ("z0", "x0", 0), ("y0", "z0", 1), ("z0", "y0", 1)]
    values = []
    for h in (0.25, 0.125, 0.0625):
        written = solve(supports, h=h)
        forces = written.reaction_force_by_support()
        assert np.max(np.abs(sum(forces.values()))) <= TOL * F0
        if h > 0.1:
            swapped = solve(supports[::-1], h=h).reaction_force_by_support()
            assert all(np.array_equal(forces[k], swapped[k]) for k in forces)
            for key, other, c in pairs:
                first, second = before_v3(written, key, other, c)
                assert min(first, second) < forces[key][c] < max(first, second), (h, key, c, first, second)
        values.append(forces["x0"][0])
    print(case, [v / F0 for v in values])
    assert abs(values[2] - values[1]) < abs(values[1] - values[0]), values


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
