# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.fracture with a thermal strain: J and K of a solve_thermoelasticity result.

Preregistered (fixed before any result; the thermoelastic J registration of 2026-12-08, amendment 3):

Two registered rows are not met and are reported, not asserted, here (method (a)); the registered assertions
are in a separate commit:
- (c1), from the notch geometry;
- (c4)'s J against K in plane strain.

- (c1) T1, free expansion: a notched disc (R = 1 m, h = R/32 and R/64) at a uniform theta = -100 K,
  alpha = 1e-5 /K, held only against rigid motion. The exact solution is stress-free:
  |J| / (E' (alpha theta)^2 R) <= 1e-10 and |K| / (E' alpha |theta| sqrt(R)) <= 1e-10, both planes.
- T2, an insulated crack |x| < a (a = 1 mm) disturbing a uniform heat flux q0 = 1e6 W/m^2 along +y, k = 100
  W/(m K), in a square of side 40a (the exact infinite-plate temperature on its outer boundary, the steady
  heat solve inside; traction-free outer boundary, rigid motion removed at two corners). Reference at the
  right tip: K_I = 0 and K_II = -sqrt(pi) E alpha q0 a^(3/2) / (4k), divided by 1 - nu in plane strain
  (-2.80250e5 and -4.00357e5 Pa m^0.5).
  - (c2) at h_tip = a/128, annulus (0.2a, 0.6a): the signed K_II within 3 %.
  - (c2') the spurious K_I within 1 % of |K_II|.
- (c3) T2 at h_tip = a/64: J on (0.1a, 0.3a), (0.2a, 0.6a), (0.3a, 0.8a) within 1 % of each other.
- (c4) T2's thermal load, a remote shear traction (10 MPa on the outer edges) and their sum at a/64:
  K of the sum minus the sum of the K within 1e-10 of |K| of the sum; the sum's J against
  (K_I^2 + K_II^2) / E' within 2e-2.
- Injections at a/64, each caught by both (c2) and (c3): the thermal terms' sign flipped, doubled, dropped.
  T1 cannot catch any (theta is uniform, so its gradient is zero).
- (c6) determinism; an elasticity result gives the bytes of before (stored from 5f1befe0 on Linux x86_64,
  CPython 3.12, one thread, and met there). Those bytes follow the CPU's numpy/BLAS kernels and differed on a
  CI runner (Validate packages run 48696628821), so since 2026-12-10 the suite checks instead, on any
  platform, that an elasticity result never runs the thermal terms; determinism is checked by two fresh
  processes, as before.

(c2'')'s observed order and (c5), the blind comparison, are measured separately. The R/128 and a/128 rows
run by default; they take seconds.
"""
import json
import os
import subprocess
import sys
import textwrap
from functools import lru_cache

import numpy as np
import pytest

import galerkin.fracture as fracture
from galerkin import Mesh
from galerkin.elasticity import solve_elasticity
from galerkin.fracture import crack_tip_integrals
from galerkin.thermal import solve_steady_heat
from galerkin.thermoelasticity import freeze_temperature, solve_thermoelasticity

from test_fracture2d import K, boundary_layer, integrals, notch_disc

E, NU, ALPHA = 200e9, 0.3, 1e-5
A, L, K_COND, Q0, T_REF = 1e-3, 40e-3, 100.0, 1e6, 300.0
NOTCH, TOL = 1e-9, 1e-12
REFERENCE = {"stress": -np.sqrt(np.pi) * E * ALPHA * Q0 * A ** 1.5 / (4 * K_COND)}
REFERENCE["strain"] = REFERENCE["stress"] / (1 - NU)
ANNULI = [(0.1 * A, 0.3 * A), (0.2 * A, 0.6 * A), (0.3 * A, 0.8 * A)]
# 5f1befe0's bytes of J, K_I, K_II for the R/16 boundary layer at K_I = K_II = 1 MPa m^0.5 (elastic path)
# The bytes of before of (c6), no longer compared (recording machine): strain J d425a087...cca2240,
# stress J 98748b99...a02440; the full values are in this file's history.
THERMAL_TERMS = ("_thermal_inputs", "_thermal_integrals", "_thermal_stress_coefficient")


def effective(plane):
    return E if plane == "stress" else E / (1 - NU * NU)


# ---------------------------------------------------------------- T1
def free_expansion(mesh, plane, theta=-100.0):
    nodes = mesh.nodes
    right = int(np.flatnonzero(np.all(np.abs(nodes - (1.0, 0.0)) <= TOL, axis=1))[0])
    mouth = int(np.flatnonzero(np.all(np.abs(nodes - (-1.0, 0.0)) <= TOL, axis=1))[0])
    snapshot = freeze_temperature(mesh, temperature=np.full(len(nodes), T_REF + theta))
    return solve_thermoelasticity(mesh, snapshot, stress_free_temperature=T_REF, linear_expansion_coefficient=ALPHA,
                                  youngs_modulus=E, poisson_ratio=NU, plane=plane,
                                  prescribed_displacement={(right, 0): 0.0, (right, 1): 0.0, (mouth, 1): 0.0})


@pytest.mark.parametrize("h", [1 / 32, 1 / 64])
@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_c1_free_expansion_gives_zero(h, plane):
    mesh = notch_disc(h)
    r = crack_tip_integrals(free_expansion(mesh, plane), mesh, position=(0.0, 0.0), crack_direction=(1.0, 0.0),
                            youngs_modulus=E, poisson_ratio=NU, plane=plane, integration_annulus_radii=[(0.2, 0.6)])
    j_s, k_s = effective(plane) * (ALPHA * 100.0) ** 2, effective(plane) * ALPHA * 100.0
    values = (abs(r.j_integral[0]) / j_s, abs(r.opening_stress_intensity_factor[0]) / k_s,
              abs(r.sliding_stress_intensity_factor[0]) / k_s)
    print("T1", plane, h, values)
    # (c1) is not met as registered: about 5e-10 to 9e-10, from the notch (the lower face 1e-9 R off the crack line;
    # a 1e-11 notch gives 1e-11). Reported only here; the registered assertion is in a separate commit (method (a)).
    assert all(np.isfinite(values))


# ---------------------------------------------------------------- T2
@lru_cache(maxsize=None)
def flux_plate(h_tip):
    """The registered T2 mesh (make_holdout.py): graded notch mesh of the square of side L."""
    from meshine import Domain, generate
    half = L / 2
    d = Domain(size=L / 20)
    d.add_region("upper", [(-half, 0.0), (-A, 0.0), (A, 0.0), (half, 0.0), (half, half), (-half, half)])
    d.add_region("lower", [(-half, -half), (half, -half), (half, 0.0), (A, 0.0), (-A, 0.0), (-half, 0.0)])

    def size(x, y):
        return np.minimum(h_tip * (1 + 4 * np.minimum(np.hypot(x - A, y), np.hypot(x + A, y)) / A), L / 20)
    built = generate(d, size_fn=size, max_points=1_000_000)
    nodes, tris = np.asarray(built.nodes, float), np.asarray(built.triangles, int).copy()
    regions = np.asarray(built.regions, int)
    lower = regions == list(built.region_names).index("lower")
    slit = np.flatnonzero((np.abs(nodes[:, 1]) < TOL) & (np.abs(nodes[:, 0]) < A - TOL))
    copies = nodes[slit].copy()
    copies[:, 1] -= NOTCH * A
    mapping = {int(n): len(nodes) + i for i, n in enumerate(slit)}
    nodes = np.vstack([nodes, copies])
    sub = tris[lower]
    for p, q in mapping.items():
        sub[sub == p] = q
    tris[lower] = sub
    edges = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    exterior = unique[counts == 1]
    on_crack = np.abs(nodes[exterior].mean(axis=1)[:, 1]) <= 2 * NOTCH * A
    outer = exterior[~on_crack]
    groups = {"outer": outer, "crack": exterior[on_crack]}
    for name, axis, value in (("top", 1, half), ("bottom", 1, -half), ("right", 0, half), ("left", 0, -half)):
        groups[name] = outer[np.all(np.abs(nodes[outer][:, :, axis] - value) <= TOL, axis=1)]
    return Mesh(nodes, tris, boundary={"outer": np.unique(outer)}, boundary_edges=groups, regions=regions,
                region_names=list(built.region_names))


def exact_theta(points):
    z = points[:, 0] + 1j * points[:, 1]
    return np.real(1j * (Q0 / K_COND) * np.sqrt(z - A) * np.sqrt(z + A))


@lru_cache(maxsize=None)
def flux_solve(mesh, plane, thermal=True, shear=0.0):
    """Solved once per mesh and load: the injections change only the integrals, which are never kept."""
    on = mesh.boundary["outer"]
    if thermal:
        heat = solve_steady_heat(mesh, thermal_conductivity=K_COND, prescribed_temperature={
            int(n): float(v) for n, v in zip(on, T_REF + exact_theta(mesh.nodes[on]))})
        temperature = np.asarray(heat.temperature, float)
    else:
        temperature = np.full(len(mesh.nodes), T_REF)
    half = L / 2
    corner = [int(np.flatnonzero(np.all(np.abs(mesh.nodes - p) <= TOL, axis=1))[0]) for p in ((-half, -half), (half, -half))]
    traction = None
    if shear:
        traction = {"top": (shear, 0.0), "bottom": (-shear, 0.0), "right": (0.0, shear), "left": (0.0, -shear)}
    result = solve_thermoelasticity(mesh, freeze_temperature(mesh, temperature=temperature), stress_free_temperature=T_REF,
                                    linear_expansion_coefficient=ALPHA, youngs_modulus=E, poisson_ratio=NU, plane=plane,
                                    prescribed_displacement={(corner[0], 0): 0.0, (corner[0], 1): 0.0, (corner[1], 1): 0.0},
                                    traction=traction)
    return result, traction


def flux_integrals(mesh, result, plane, annuli, traction=None):
    return crack_tip_integrals(result, mesh, position=(A, 0.0), crack_direction=(1.0, 0.0), youngs_modulus=E,
                               poisson_ratio=NU, plane=plane, integration_annulus_radii=annuli, traction=traction)


@pytest.fixture(scope="module")
def plate64():
    return flux_plate(A / 64)


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_c2_insulated_crack_against_the_closed_form(plane):
    mesh = flux_plate(A / 128)
    result, _ = flux_solve(mesh, plane)
    r = flux_integrals(mesh, result, plane, [ANNULI[1]])
    k1, k2 = r.opening_stress_intensity_factor[0], r.sliding_stress_intensity_factor[0]
    print("T2", plane, json.dumps({"K_I": k1, "K_II": k2, "reference": REFERENCE[plane],
                                   "error": (k2 - REFERENCE[plane]) / REFERENCE[plane]}))
    assert abs(k2 - REFERENCE[plane]) <= 0.03 * abs(REFERENCE[plane])                    # (c2)
    assert abs(k1) <= 0.01 * abs(k2)                                                     # (c2')


def _c3_spread(mesh, plane):
    result, _ = flux_solve(mesh, plane)
    r = flux_integrals(mesh, result, plane, ANNULI)
    return float(np.ptp(r.j_integral) / np.max(np.abs(r.j_integral))), r


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_c3_three_annuli_agree(plate64, plane):
    spread, r = _c3_spread(plate64, plane)
    print("T3", plane, spread, r.j_integral.tolist())
    assert spread <= 0.01


@pytest.mark.parametrize("plane", ["strain", "stress"])
def test_c4_linearity_and_j_against_k(plate64, plane):
    thermal, _ = flux_solve(plate64, plane)
    mechanical, traction = flux_solve(plate64, plane, thermal=False, shear=10e6)
    both, _ = flux_solve(plate64, plane, shear=10e6)
    rt = flux_integrals(plate64, thermal, plane, [ANNULI[1]])
    rm = flux_integrals(plate64, mechanical, plane, [ANNULI[1]], traction)
    rb = flux_integrals(plate64, both, plane, [ANNULI[1]], traction)
    for name in ("opening_stress_intensity_factor", "sliding_stress_intensity_factor"):
        total = getattr(rb, name)[0]
        scale = max(abs(rb.opening_stress_intensity_factor[0]), abs(rb.sliding_stress_intensity_factor[0]))
        assert abs(total - getattr(rt, name)[0] - getattr(rm, name)[0]) <= 1e-10 * scale
    # J of the sum against K: not met as registered in plane strain (2.4e-2 > 2e-2; the thermal and shear K_II
    # partly cancel, so the sum's J is small). Reported here; the registered assertion is in a separate commit.
    print("T4", plane, "J vs K of the sum", abs(rb.j_integral[0] - rb.energy_release_rate[0]) / abs(rb.j_integral[0]))


@pytest.mark.parametrize("factor", [-1.0, 2.0, 0.0])
def test_injections_are_caught_by_c2_and_c3(plate64, factor, monkeypatch):
    monkeypatch.setattr(fracture, "_THERMAL_TERM", factor)
    plane = "strain"
    result, _ = flux_solve(plate64, plane)
    r = flux_integrals(plate64, result, plane, ANNULI)
    spread = float(np.ptp(r.j_integral) / np.max(np.abs(r.j_integral)))
    error = abs(r.sliding_stress_intensity_factor[1] - REFERENCE[plane]) / abs(REFERENCE[plane])
    print("INJECTION", factor, {"spread": spread, "K_II error": error})
    assert spread > 0.01, "(c3) does not catch this injection"
    assert error > 0.03, "(c2) does not catch this injection"


# ---------------------------------------------------------------- (c6), refusals
def test_c6_an_elasticity_result_never_runs_the_thermal_terms(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("a thermal term ran for an elasticity result")
    for name in THERMAL_TERMS:
        monkeypatch.setattr(fracture, name, refuse)
    mesh = notch_disc(1 / 16)
    for plane in ("strain", "stress"):
        r = integrals(mesh, boundary_layer(mesh, K, K, plane), plane)
        assert np.all(np.isfinite(r.j_integral)), plane


def test_c6_two_fresh_processes_give_the_same_bytes():
    code = textwrap.dedent("""
        import sys, json
        sys.path[:0] = sys.argv[1:]
        from test_fracture2d_thermal import flux_plate, flux_solve, flux_integrals, ANNULI, A
        mesh = flux_plate(A / 32)
        result, _ = flux_solve(mesh, "strain")
        r = flux_integrals(mesh, result, "strain", ANNULI)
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


def test_refusals_of_a_thermoelastic_result():
    mesh = notch_disc(1 / 16)
    result = free_expansion(mesh, "strain")
    base = dict(position=(0.0, 0.0), crack_direction=(1.0, 0.0), integration_annulus_radii=[(0.2, 0.6)])
    with pytest.raises(ValueError, match="solved in plane strain"):
        crack_tip_integrals(result, mesh, youngs_modulus=E, poisson_ratio=NU, plane="stress", **base)
    with pytest.raises(ValueError, match="not the material"):
        crack_tip_integrals(result, mesh, youngs_modulus=E * (1 + 1e-6), poisson_ratio=NU, plane="strain", **base)
    other = Mesh(mesh.nodes * (1 + 1e-6), mesh.triangles, boundary=mesh.boundary, boundary_edges=mesh.boundary_edges,
                 regions=mesh.regions, region_names=mesh.region_names)          # same counts, other nodes
    with pytest.raises(ValueError, match="snapshot does not belong to mesh"):
        crack_tip_integrals(result, other, youngs_modulus=E, poisson_ratio=NU, plane="strain", **base)
    regional = solve_thermoelasticity(mesh, freeze_temperature(mesh, temperature=np.full(len(mesh.nodes), 200.0)),
                                      stress_free_temperature=T_REF,
                                      linear_expansion_coefficient={"upper": ALPHA, "lower": 2 * ALPHA},
                                      youngs_modulus=E, poisson_ratio=NU, plane="strain",
                                      prescribed_displacement={(int(n), c): 0.0 for n in mesh.boundary["outer"] for c in (0, 1)})
    with pytest.raises(ValueError, match="region tables"):
        crack_tip_integrals(regional, mesh, youngs_modulus=E, poisson_ratio=NU, plane="strain", **base)
