# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Crack-tip J-integral and stress intensity factors of 2D P1 elasticity (``galerkin.fracture``).

The preregistered gates (fixed before any result) run in every full run (marked slow) on the
modified boundary layer at h = R/128: a disc of radius R = 1 m with a crack along theta = pi given as a
notch (the lower face 1e-9 R below the upper; galerkin's 2D mesh check refuses coincident nodes), the
Williams displacement of K_I, K_II prescribed on its outer nodes, E = 200 GPa, nu = 0.3, plane strain
and plane stress:

- (a1) on the annulus (0.2 R, 0.6 R): J, K_I (mode I), K_II (mode II) within 1 % of exact; the mixed
  case's phase angle within 0.5 degrees of 45;
- (a2) the spurious mode within 1 % of the other;
- (a4) J on (0.1 R, 0.3 R), (0.2 R, 0.6 R), (0.3 R, 0.8 R) within 1 % of each other;
- (a5) |J - (K_I^2 + K_II^2) / E'| / J <= 1e-2.

(a3), the observed order between R/64 and R/128, is measured with the ladder, not here.

Every run checks:
- the auxiliary Williams fields against their own constitutive law (finite differences);
- the quadrature;
- determinism across two fresh processes;
- the refusals, including the two injected ones:
  - one region's E changed by 1e-6 relative;
  - a thermoelastic result.
"""
import json
import os
import subprocess
import sys
import textwrap
from functools import lru_cache

import numpy as np
import pytest

from galerkin import Mesh
from galerkin.elasticity import solve_elasticity
from galerkin.fracture import CrackTipResult, crack_tip_integrals
from galerkin.fracture import _williams_displacement as williams_displacement, _williams_stress as williams_stress
from galerkin.fracture import _BARY, _WEIGHTS, _compliance_strain, _kappa, _williams_gradient_x1

E, NU = 200e9, 0.3
K = 1e6                       # Pa m^0.5
NOTCH = 1e-9
ANNULI = [(0.1, 0.3), (0.2, 0.6), (0.3, 0.8)]


def notch_disc(h, R=1.0, split=True):
    return _notch_disc(h, R, split, NOTCH)       # the thermal retry moves NOTCH: part of the key


@lru_cache(maxsize=None)
def _notch_disc(h, R, split, notch):
    """The registered F1 mesh (make_meshes.py of the preregistration): two half-discs sharing y = 0, the
    crack-face nodes behind the tip duplicated for the lower region and moved to y = -1e-9 R."""
    from meshine import Domain, generate
    m = int(np.ceil(np.pi * R / h))
    th = np.linspace(0.0, np.pi, m + 1)
    upper = [(R * np.cos(t), R * np.sin(t)) for t in th] + [(0.0, 0.0)]
    lower = [(R * np.cos(t), -R * np.sin(t)) for t in th[::-1]] + [(0.0, 0.0)]
    d = Domain(size=h)
    d.add_region("upper", upper)
    d.add_region("lower", lower)
    mesh = generate(d)
    nodes, tris = np.asarray(mesh.nodes, float), np.asarray(mesh.triangles, int).copy()
    regions = np.asarray(mesh.regions, int)
    if split:
        slit = np.flatnonzero((np.abs(nodes[:, 1]) < 1e-12) & (nodes[:, 0] < -1e-12))
        lower_tris = regions == list(mesh.region_names).index("lower")
        copies = nodes[slit].copy()
        copies[:, 1] -= notch * R
        mapping = {int(n): len(nodes) + i for i, n in enumerate(slit)}
        nodes = np.vstack([nodes, copies])
        sub = tris[lower_tris]
        for a, b in mapping.items():
            sub[sub == a] = b
        tris[lower_tris] = sub
    edges = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    exterior = unique[counts == 1]
    mid = nodes[exterior].mean(axis=1)
    crack = (np.abs(mid[:, 1]) <= 2 * NOTCH * R) & (mid[:, 0] < 0)
    groups = {"outer": exterior[~crack], "crack": exterior[crack]}
    return Mesh(nodes, tris, boundary={k: np.unique(v) for k, v in groups.items()}, boundary_edges=groups,
                regions=regions, region_names=list(mesh.region_names))


def boundary_layer(mesh, k1, k2, plane, youngs_modulus=E):
    outer = mesh.boundary["outer"]
    mu, kappa = E / (2 * (1 + NU)), _kappa(NU, plane)
    u = sum(williams_displacement(mesh.nodes[outer], mode=m, stress_intensity=k, shear_modulus=mu, kappa=kappa)
            for m, k in ((1, k1), (2, k2)) if k)
    prescribed = {(int(n), c): float(u[i, c]) for i, n in enumerate(outer) for c in (0, 1)}
    return solve_elasticity(mesh, youngs_modulus=youngs_modulus, poisson_ratio=NU, plane=plane,
                            prescribed_displacement=prescribed)


def integrals(mesh, result, plane, annuli=ANNULI, **extra):
    return crack_tip_integrals(result, mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0), youngs_modulus=E,
                               poisson_ratio=NU, plane=plane, integration_annulus_radii=annuli, **extra)


@pytest.fixture(scope="module")
def coarse():
    return notch_disc(1 / 16)


# ---------------------------------------------------------------- the auxiliary fields and the rule
@pytest.mark.parametrize("plane", ["strain", "stress"])
@pytest.mark.parametrize("mode", [1, 2])
def test_the_williams_fields_satisfy_their_constitutive_law(mode, plane):
    rng = np.random.default_rng(3)
    r, theta = rng.uniform(0.05, 1.0, 50), rng.uniform(-3.0, 3.0, 50)
    points = np.column_stack([r * np.cos(theta), r * np.sin(theta)])
    mu, kappa = E / (2 * (1 + NU)), _kappa(NU, plane)
    step = 1e-7

    def u(p):
        return williams_displacement(p, mode=mode, stress_intensity=1.0, shear_modulus=mu, kappa=kappa)
    dx = (u(points + [step, 0]) - u(points - [step, 0])) / (2 * step)
    dy = (u(points + [0, step]) - u(points - [0, step])) / (2 * step)
    strain = np.column_stack([dx[:, 0], dy[:, 1], dx[:, 1] + dy[:, 0]])
    stress = williams_stress(points, mode=mode, stress_intensity=1.0)
    scale = np.abs(strain).max()
    assert np.max(np.abs(_compliance_strain(stress, E, NU, plane) - strain)) <= 1e-6 * scale
    assert np.max(np.abs(_williams_gradient_x1(points, mode, mu, kappa) - dx)) <= 1e-6 * np.abs(dx).max()


def test_the_quadrature_is_dunavants_degree_five_rule():
    assert abs(_WEIGHTS.sum() - 1) <= 1e-14 and np.allclose(_BARY.sum(axis=1), 1, rtol=0, atol=1e-15)
    from math import factorial
    for a, b in ((5, 0), (3, 2), (2, 2), (1, 4)):
        want = 2 * factorial(a) * factorial(b) / factorial(a + b + 2)            # over area 1
        assert abs((_WEIGHTS * _BARY[:, 1] ** a * _BARY[:, 2] ** b).sum() - want) <= 1e-12 * want


# ---------------------------------------------------------------- the registered gates (main tier)
@pytest.mark.slow
@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_gates_a1_a2_a4_a5_at_r_over_128(plane):
    mesh = notch_disc(1 / 128)
    for k1, k2 in ((K, 0.0), (0.0, K), (K, K)):
        r = integrals(mesh, boundary_layer(mesh, k1, k2, plane), plane)
        exact_j = (k1 * k1 + k2 * k2) / (E if plane == "stress" else E / (1 - NU * NU))
        print("FRACTURE-GATES", plane, k1, k2, json.dumps({"J": r.j_integral.tolist(), "KI": r.opening_stress_intensity_factor.tolist(),
                                                           "KII": r.sliding_stress_intensity_factor.tolist()}))
        j, k_one, k_two = r.j_integral[1], r.opening_stress_intensity_factor[1], r.sliding_stress_intensity_factor[1]
        assert abs(j - exact_j) <= 0.01 * exact_j                                                    # (a1)
        if k2 == 0:
            assert abs(k_one - K) <= 0.01 * K and abs(k_two) <= 0.01 * abs(k_one)                    # (a1) (a2)
        elif k1 == 0:
            assert abs(k_two - K) <= 0.01 * K and abs(k_one) <= 0.01 * abs(k_two)
        else:
            assert abs(np.degrees(np.arctan2(k_two, k_one)) - 45.0) <= 0.5
        assert np.ptp(r.j_integral) <= 0.01 * np.max(r.j_integral)                                  # (a4)
        assert np.all(np.abs(r.j_integral - r.energy_release_rate) <= 1e-2 * r.j_integral)    # (a5)


# ---------------------------------------------------------------- determinism and the result
def test_two_fresh_processes_give_the_same_bytes():
    code = textwrap.dedent("""
        import sys, json
        sys.path[:0] = sys.argv[1:]
        from test_fracture2d import notch_disc, boundary_layer, integrals, K
        mesh = notch_disc(1 / 16)
        r = integrals(mesh, boundary_layer(mesh, K, K, "strain"), "strain")
        print(json.dumps([r.j_integral.tobytes().hex(), r.opening_stress_intensity_factor.tobytes().hex(),
                          r.sliding_stress_intensity_factor.tobytes().hex()]))
    """)
    here = os.path.dirname(__file__)
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(p for p in sys.path if p), OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    runs = []
    for _ in range(2):
        out = subprocess.run([sys.executable, "-c", code, here], capture_output=True, text=True, env=env, timeout=600)
        assert out.returncode == 0, out.stderr[-2000:]
        runs.append(out.stdout.strip().splitlines()[-1])
    assert runs[0] == runs[1]


def test_the_result_carries_units_and_one_value_per_annulus(coarse):
    r = integrals(coarse, boundary_layer(coarse, K, 0.0, "strain"), "strain")
    assert isinstance(r, CrackTipResult) and r.j_integral.shape == (3,) and r.integration_annulus_radii.shape == (3, 2)
    assert r.units["j_integral"] == "N/m" and r.units["opening_stress_intensity_factor"] == "N/m^(3/2)"
    assert r.plane == "strain" and r.loads_checked is False


# ---------------------------------------------------------------- refusals
def test_refusals_of_the_tip_the_direction_and_the_annulus(coarse):
    result = boundary_layer(coarse, K, 0.0, "strain")
    base = dict(position=(0.0, 0.0), crack_direction=(1.0, 0.0), youngs_modulus=E, poisson_ratio=NU, plane="strain")
    with pytest.raises(ValueError, match="not a mesh node"):
        crack_tip_integrals(result, coarse, **{**base, "position": (0.001, 0.0)}, integration_annulus_radii=[(0.2, 0.6)])
    with pytest.raises(ValueError, match="unit vector"):
        crack_tip_integrals(result, coarse, **{**base, "crack_direction": (1.0, 1e-3)}, integration_annulus_radii=[(0.2, 0.6)])
    with pytest.raises(ValueError, match="largest edge of the triangles at the tip"):
        crack_tip_integrals(result, coarse, **base, integration_annulus_radii=[(0.01, 0.6)])
    with pytest.raises(ValueError, match="r_out must exceed r_in"):
        crack_tip_integrals(result, coarse, **base, integration_annulus_radii=[(0.5, 0.4)])
    with pytest.raises(ValueError, match="reaches a boundary that is not a crack face"):
        crack_tip_integrals(result, coarse, **base, integration_annulus_radii=[(0.2, 1.2)])
    with pytest.raises(ValueError, match="plane"):
        crack_tip_integrals(result, coarse, **{**base, "plane": "axisymmetric"}, integration_annulus_radii=[(0.2, 0.6)])


def test_no_slit_is_refused():
    whole = notch_disc(1 / 16, split=False)
    result = solve_elasticity(whole, youngs_modulus=E, poisson_ratio=NU, plane="strain",
                              prescribed_displacement={(int(n), c): 0.0 for n in whole.boundary["outer"] for c in (0, 1)})
    with pytest.raises(ValueError, match="no slit behind the tip"):
        integrals(whole, result, "strain", annuli=[(0.2, 0.6)])


def test_a_region_whose_modulus_differs_by_1e_6_is_refused(coarse):
    result = boundary_layer(coarse, K, 0.0, "strain", youngs_modulus={"upper": E, "lower": E * (1 + 1e-6)})
    with pytest.raises(ValueError, match="not the given youngs_modulus"):
        integrals(coarse, result, "strain", annuli=[(0.2, 0.6)])


def test_plane_stress_data_judged_as_plane_strain_is_refused(coarse):
    result = boundary_layer(coarse, K, 0.0, "stress")
    with pytest.raises(ValueError, match="not the given youngs_modulus"):
        integrals(coarse, result, "strain", annuli=[(0.2, 0.6)])


def test_a_thermoelastic_result_with_another_material_is_refused(coarse):
    """A thermoelastic result is accepted with its own material (test_fracture2d_thermal.py); the material check
    still refuses one whose stress is not the given material times its mechanical strain."""
    from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity
    outer = coarse.boundary["outer"]
    result = solve_thermoelasticity(coarse, freeze_temperature(coarse, temperature=np.full(len(coarse.nodes), 350.0)),
                                    stress_free_temperature=300.0, linear_expansion_coefficient=1e-5,
                                    youngs_modulus=E, poisson_ratio=NU, plane="strain",
                                    prescribed_displacement={(int(n), c): 0.0 for n in outer for c in (0, 1)})
    object.__setattr__(result, "linear_expansion_coefficient", 2e-5)     # the result now disagrees with its stress
    with pytest.raises(ValueError, match="not the given youngs_modulus"):
        integrals(coarse, result, "strain", annuli=[(0.2, 0.6)])

def test_a_body_force_or_a_crack_face_traction_inside_r_out_is_refused(coarse):
    result = boundary_layer(coarse, K, 0.0, "strain")
    with pytest.raises(ValueError, match="body force"):
        integrals(coarse, result, "strain", annuli=[(0.2, 0.6)], body_force_density=(0.0, -9.81 * 7800))
    with pytest.raises(ValueError, match="traction 'crack'"):
        integrals(coarse, result, "strain", annuli=[(0.2, 0.6)], traction={"crack": (0.0, 1e6)})
    checked = integrals(coarse, result, "strain", annuli=[(0.2, 0.6)], body_force_density=(0.0, 0.0),
                        traction={"crack": (0.0, 0.0)})
    assert checked.loads_checked is True


def test_text_live_values_and_3d_meshes_are_refused(coarse):
    result = boundary_layer(coarse, K, 0.0, "strain")
    with pytest.raises(TypeError, match="SI numbers only"):
        crack_tip_integrals(result, coarse, position=(0.0, 0.0), crack_direction=(1.0, 0.0), youngs_modulus="200 GPa",
                            poisson_ratio=NU, plane="strain", integration_annulus_radii=[(0.2, 0.6)])
    from galerkin import box_mesh
    with pytest.raises(TypeError, match="2D galerkin.Mesh"):
        crack_tip_integrals(result, box_mesh(1, 1, 1, 1, 1, 1), position=(0.0, 0.0), crack_direction=(1.0, 0.0),
                            youngs_modulus=E, poisson_ratio=NU, plane="strain", integration_annulus_radii=[(0.2, 0.6)])

    class Live:
        displacement = [[0.0, 0.0]]
        stress = [[0.0, 0.0, 0.0]]
    with pytest.raises(TypeError, match="NumPy arrays"):
        crack_tip_integrals(Live(), coarse, position=(0.0, 0.0), crack_direction=(1.0, 0.0), youngs_modulus=E,
                            poisson_ratio=NU, plane="strain", integration_annulus_radii=[(0.2, 0.6)])
