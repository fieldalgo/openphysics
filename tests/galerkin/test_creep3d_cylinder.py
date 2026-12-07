# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Criterion B2 of 3D creep: a thermally cycled solid cylinder in generalized plane strain.

The 3D model is a quarter of a cylinder of radius b, one element layer high, with two symmetry planes,
the bottom face held axially and the top face kept plane by one shared axial unknown (its equation is
the zero axial resultant). The temperature T(r, t) = T_REF + dT(t) (1 - r^2/b^2) cycles twice.

The reference is a separate 1D axisymmetric generalized-plane-strain code: P2 radial elements, the same
backward Euler time grid (so the comparison holds the spatial error only), Newton on (u_r, eps_zz).
Its independence is limited: it calls the same material-point update (``_update_many`` of _creep and
_anand), whose constitutive integration is checked independently by test_creep.py and
test_creep_anand.py. Reference values at each 3D element come from material points at the element's
centroid radius driven by the 1D strain there.

Registered before the code: meshes nr = 8, 16, 32 (384, 1536, 6144 tetrahedra), 40 steps per cycle,
observed order >= 0.9 and relative L2 error <= 2e-2 at nr = 32; the elastic 1D solve against
Timoshenko's closed form <= 1e-8; the 1D solution with 200 and 400 elements within 1e-6.
"""
import functools

import numpy as np
import pytest

from galerkin import _anand as an
from galerkin import _creep as cr
from galerkin import _creep3d as c3
from galerkin.mesh3d import Mesh3D

E, NU, CTE, T_REF = 50e9, 0.35, 22e-6, 298.15
GAROFALO = cr.GarofaloCreep(7.925e5, 0.0356e-6, 6.0, 67.9e3)
ANAND = an.AnandLaw(4e6, 74.8e3, 4.0, 0.25, 5e9, 1.4, 40e6, 0.02)
S0 = 20e6
B = 1e-3
PERIOD, STEPS_PER_CYCLE, CYCLES, SWING = 3600.0, 40, 2, 100.0
TIME = np.linspace(0.0, CYCLES * PERIOD, CYCLES * STEPS_PER_CYCLE + 1)
SAMPLES = np.arange(STEPS_PER_CYCLE // 4, len(TIME), STEPS_PER_CYCLE // 4)     # every quarter period


def swing(t):
    phase = (np.asarray(t) / PERIOD) % 1.0
    return SWING * np.where(phase < 0.5, 2 * phase, 2 - 2 * phase)


def temperature_at(r, t):
    return T_REF + swing(t) * (1.0 - (np.asarray(r) / B) ** 2)


# the quarter-cylinder mesh -------------------------------------------------------------------------

def quarter_cylinder(nr):
    """Rings k = 1..nr of 2k + 1 nodes over 0..90 degrees, one layer of height b / nr, prisms in 3 tets."""
    points, rings = [(0.0, 0.0)], [[0]]
    for k in range(1, nr + 1):
        ring = []
        for j in range(2 * k + 1):
            angle = 0.5 * np.pi * j / (2 * k)
            r = B * k / nr
            x = 0.0 if j == 2 * k else r * np.cos(angle)
            y = 0.0 if j == 0 else r * np.sin(angle)
            ring.append(len(points))
            points.append((x, y))
        rings.append(ring)
    triangles = []
    for k in range(1, nr + 1):
        inner, outer = rings[k - 1], rings[k]
        if len(inner) == 1:
            triangles += [(inner[0], outer[j], outer[j + 1]) for j in range(len(outer) - 1)]
            continue
        i = j = 0
        ai = np.linspace(0, 1, len(inner))
        ao = np.linspace(0, 1, len(outer))
        while i < len(inner) - 1 or j < len(outer) - 1:
            if j < len(outer) - 1 and (i == len(inner) - 1 or ao[j + 1] <= ai[i + 1]):
                triangles.append((inner[i], outer[j], outer[j + 1]))
                j += 1
            else:
                triangles.append((inner[i], outer[j], inner[i + 1]))
                i += 1
    xy = np.array(points)
    n = len(xy)
    height = B / nr
    nodes = np.vstack([np.column_stack([xy, np.zeros(n)]), np.column_stack([xy, np.full(n, height)])])
    tets = []
    for tri in triangles:
        a, b, c = sorted(tri)
        A, Bt, C = a + n, b + n, c + n
        tets += [(a, b, c, C), (a, b, Bt, C), (a, A, Bt, C)]
    tets = np.array(tets)
    p = nodes[tets]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
    flip = vol < 0
    tets[flip, 0], tets[flip, 1] = tets[flip, 1].copy(), tets[flip, 0].copy()
    return Mesh3D(nodes, tets), height


def run_3d(nr, law, s0):
    mesh, height = quarter_cylinder(nr)
    x, y, z = mesh.nodes.T
    fixed = {}
    for i in range(mesh.num_nodes):
        if x[i] == 0.0:
            fixed[(i, 0)] = 0.0
        if y[i] == 0.0:
            fixed[(i, 1)] = 0.0
        if z[i] == 0.0:
            fixed[(i, 2)] = 0.0
    top = np.flatnonzero(z == height)
    r = np.hypot(x, y)
    temperature = np.array([temperature_at(r, tk) for tk in TIME])
    h = c3.solve_creep_history_3d(mesh, time=TIME, temperature=temperature, youngs_modulus=E, poisson_ratio=NU,
                                  linear_expansion_coefficient=CTE, stress_free_temperature=T_REF, law=law,
                                  initial_resistance=s0, prescribed_displacement=fixed, tied=[(top, 2)])
    return mesh, h


# the 1D axisymmetric reference ----------------------------------------------------------------------

GAUSS_X, GAUSS_W = np.polynomial.legendre.leggauss(3)


def _p2(xi):
    """Shape functions and d/dxi of the 3-node element on xi in [-1, 1] (nodes -1, 0, 1)."""
    n = np.stack([xi * (xi - 1) / 2, 1 - xi ** 2, xi * (xi + 1) / 2], axis=-1)
    dn = np.stack([xi - 0.5, -2 * xi, xi + 0.5], axis=-1)
    return n, dn


class Radial:
    """Generalized plane strain on [0, b]: unknowns u_r at 2 ne + 1 nodes (u_r(0) = 0) and eps_zz."""

    def __init__(self, ne, law, s0, probe_radii=()):
        self.ne, self.law, self.s0 = ne, law, s0
        self.nodes = np.linspace(0.0, B, 2 * ne + 1)
        self.conn = np.array([[2 * e, 2 * e + 1, 2 * e + 2] for e in range(ne)])
        left, right = self.nodes[self.conn[:, 0]], self.nodes[self.conn[:, 2]]
        self.jac = (right - left) / 2
        self.r = (left + right)[:, None] / 2 + self.jac[:, None] * GAUSS_X           # (ne, 3)
        n, dn = _p2(GAUSS_X)
        self.n, self.dn = n, dn
        self.weight = GAUSS_W * self.jac[:, None] * self.r                         # r dr
        self.probe = np.asarray(probe_radii, dtype=float)
        e = np.minimum((self.probe / (B / ne)).astype(int), ne - 1)
        xi = (self.probe - (self.nodes[self.conn[e, 0]] + self.nodes[self.conn[e, 2]]) / 2) / self.jac[e]
        self.probe_elem, (self.probe_n, self.probe_dn) = e, _p2(xi)
        self.solid = cr.CreepSolid(E, NU, CTE, T_REF, law if isinstance(law, cr.GarofaloCreep) else None)
        self.elastic = cr.CreepSolid(E, NU, CTE, T_REF)

    def strains(self, u, ez, conn_rows, n, dn, jac, r):
        ue = u[conn_rows]
        err = np.einsum("...a,...a->...", dn, ue) / jac
        ett = np.einsum("...a,...a->...", n, ue) / r
        out = np.zeros(err.shape + (6,))
        out[..., 0], out[..., 1], out[..., 2] = err, ett, ez
        return out

    def update(self, strain, old, s_old, temperature, dt):
        flat = strain.reshape(-1, 6)
        if isinstance(self.law, an.AnandLaw):
            b = an._update_many(self.elastic, self.law, flat, old.reshape(-1, 6), s_old.ravel(), temperature.ravel(),
                                dt)
            return b.stress, b.tangent, b.plastic_strain, b.resistance, b.plastic_increment
        b = cr._update_many(self.solid, flat, old.reshape(-1, 6), temperature.ravel(), dt)
        return b.stress, b.tangent, b.creep_strain, None, b.creep_increment

    def run(self, temperature_fn=temperature_at, times=TIME):
        ne, n_u = self.ne, 2 * self.ne + 1
        shape = (ne, 3)
        old = np.zeros(shape + (6,))
        s_old = np.full(shape, self.s0 if self.s0 else 1.0)
        probe_old = np.zeros((len(self.probe), 6))
        probe_s = np.full(len(self.probe), self.s0 if self.s0 else 1.0)
        probe_p = np.zeros(len(self.probe))
        u, ez = np.zeros(n_u), 0.0
        out = {"stress": [], "p": []}
        jac_b = np.broadcast_to(self.jac[:, None], shape)
        for k, tk in enumerate(times):
            dt = times[k] - times[k - 1] if k else times[1] - times[0]
            temp = temperature_fn(self.r, tk)
            converged = False
            for _ in range(40):
                strain = self.strains(u, ez, self.conn[:, None, :], self.n, self.dn, jac_b, self.r)
                if k == 0:
                    th = CTE * (temp - T_REF)[..., None] * np.array([1.0, 1, 1, 0, 0, 0])
                    stress = (strain - th).reshape(-1, 6) @ self.elastic.elastic_tangent()
                    tangent = np.broadcast_to(self.elastic.elastic_tangent(), (stress.shape[0], 6, 6))
                    new, new_s, dp = old.reshape(-1, 6), s_old.ravel(), np.zeros(stress.shape[0])
                else:
                    stress, tangent, new, new_s, dp = self.update(strain, old, s_old, temp, dt)
                stress = stress.reshape(shape + (6,))
                tangent = tangent.reshape(shape + (6, 6))
                # residual: u-equations (nodes 1..), eps_zz equation
                bu = self.dn / self.jac[:, None, None]                         # (ne, 3, 3) d/dr
                nu_r = self.n[None] / self.r[..., None]                         # (ne, 3, 3) N/r
                res_u = np.zeros(n_u)
                local = (bu * stress[..., 0:1] + nu_r * stress[..., 1:2]) * self.weight[..., None]
                np.add.at(res_u, self.conn, local.sum(axis=1))
                res_z = float(np.sum(stress[..., 2] * self.weight))
                res = np.append(res_u[1:], res_z)
                scale = float(np.sum(np.abs(stress[..., :3]) * self.weight[..., None])) + 1e-300
                # tangent
                g = np.zeros((n_u + 1, n_u + 1))
                rows = [bu, nu_r]
                for i in range(2):
                    for j in range(2):
                        blk = np.einsum("eqa,eqb,eq->eab", rows[i], rows[j], tangent[..., i, j] * self.weight)
                        for a in range(3):
                            for c in range(3):
                                np.add.at(g, (self.conn[:, a], self.conn[:, c]), blk[:, a, c])
                    col = np.einsum("eqa,eq->ea", rows[i], tangent[..., i, 2] * self.weight)
                    row = np.einsum("eqa,eq->ea", rows[i], tangent[..., 2, i] * self.weight)
                    for a in range(3):
                        np.add.at(g[:, n_u], self.conn[:, a], col[:, a])
                        np.add.at(g[n_u], self.conn[:, a], row[:, a])
                g[n_u, n_u] = float(np.sum(tangent[..., 2, 2] * self.weight))
                if np.max(np.abs(res)) <= 1e-12 * scale / B or converged:
                    break
                step = np.linalg.solve(g[1:, 1:], -res)
                u[1:] += step[:-1]
                ez += step[-1]
                # a Newton correction at rounding level of the unknowns ends the step too
                converged = np.max(np.abs(step[:-1])) <= 1e-14 * max(np.max(np.abs(u)), 1e-300) \
                    and abs(step[-1]) <= 1e-14 * max(abs(ez), 1e-300)
            else:
                raise RuntimeError("1D reference did not converge")
            old = new.reshape(shape + (6,))
            if new_s is not None:
                s_old = np.asarray(new_s).reshape(shape)
            # probes
            pe = self.probe_elem
            pstrain = self.strains(u, ez, self.conn[pe], self.probe_n, self.probe_dn, self.jac[pe], self.probe)
            ptemp = temperature_fn(self.probe, tk)
            if k == 0:
                th = CTE * (ptemp - T_REF)[:, None] * np.array([1.0, 1, 1, 0, 0, 0])
                pstress = (pstrain - th) @ self.elastic.elastic_tangent()
                pdp = np.zeros(len(self.probe))
            else:
                pstress, _, probe_old, ps, pdp = self.update(pstrain, probe_old, probe_s, ptemp, dt)
                if ps is not None:
                    probe_s = ps
            probe_p = probe_p + pdp
            out["stress"].append(np.array(pstress))
            out["p"].append(probe_p.copy())
            self.last = (u.copy(), ez, stress.copy())
        return np.array(out["stress"]), np.array(out["p"])


def timoshenko(r, d_t):
    """Generalized plane strain, T = T_REF + dT (1 - r^2/b^2), zero axial force: (sigma_r, sigma_t, sigma_z)."""
    c = CTE * E * d_t / (1 - NU)
    rho = (r / B) ** 2
    return c * (rho - 1) / 4, c * (3 * rho - 1) / 4, c * (rho - 0.5)


@pytest.mark.slow
def test_b2a_elastic_reference_matches_timoshenko():
    ref = Radial(400, None, None)
    ref.run(lambda r, t: T_REF + SWING * (1.0 - (np.asarray(r) / B) ** 2), times=np.array([0.0, 1.0]))
    _, _, stress = ref.last
    sr, st, sz = timoshenko(ref.r, SWING)
    scale = np.max(np.abs(sz))
    for got, want in ((stress[..., 0], sr), (stress[..., 1], st), (stress[..., 2], sz)):
        assert np.max(np.abs(got - want)) <= 1e-8 * scale, np.max(np.abs(got - want)) / scale


def _errors(mesh, h, ref_stress, ref_p):
    centroid = mesh.nodes[mesh.tets].mean(axis=1)
    phi = np.arctan2(centroid[:, 1], centroid[:, 0])
    vol = np.abs(np.linalg.det(mesh.nodes[mesh.tets[:, 1:]] - mesh.nodes[mesh.tets[:, :1]])) / 6.0
    sin, cos = np.sin(phi), np.cos(phi)

    def hoop(m):
        return m[..., 0] * sin ** 2 + m[..., 1] * cos ** 2 - 2 * (m[..., 5] / np.sqrt(2)) * sin * cos

    errors = []
    for got, want in ((h.stress[SAMPLES][..., 2], ref_stress[SAMPLES][..., 2]),
                      (hoop(h.stress[SAMPLES]), ref_stress[SAMPLES][..., 1]),
                      (h.equivalent_inelastic_strain[SAMPLES], ref_p[SAMPLES])):
        diff = np.sqrt(np.sum(vol * (got - want) ** 2, axis=1))
        norm = np.sqrt(np.sum(vol * want ** 2, axis=1))
        errors.append(np.max(diff) / np.max(norm))
    return max(errors)


@functools.lru_cache(maxsize=None)
def _study(name):
    """The three 3D runs, the 400- and 200-element references at their element centroids (one per law)."""
    law, s0 = (GAROFALO, None) if name == "garofalo" else (ANAND, S0)
    runs = [run_3d(nr, law, s0) for nr in (8, 16, 32)]
    probes = np.concatenate([np.hypot(*m.nodes[m.tets].mean(axis=1)[:, :2].T) for m, _ in runs])
    fine = Radial(400, law, s0, probes).run()
    coarse = Radial(200, law, s0, probes).run()
    return runs, fine, coarse


@pytest.mark.slow
@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b2_radial_reference_is_converged(name):
    _, (stress, _), (stress_c, _) = _study(name)
    print(f"B2 {name}: 200 vs 400 elements {np.max(np.abs(stress_c - stress)) / np.max(np.abs(stress)):.3g}")
    assert np.max(np.abs(stress_c - stress)) <= 1e-6 * np.max(np.abs(stress))


@pytest.mark.slow
@pytest.mark.parametrize("name", ["garofalo", "anand"])
def test_b2_cylinder_converges_to_the_radial_reference(name):
    runs, (stress, p), _ = _study(name)
    errors, start = [], 0
    for mesh, h in runs:
        sl = slice(start, start + mesh.num_tets)
        start += mesh.num_tets
        errors.append(_errors(mesh, h, stress[:, sl], p[:, sl]))
    rates = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    print(f"B2 {name}: errors {errors}, orders {rates}")
    assert np.all(rates >= 0.9), (errors, rates)
    assert errors[-1] <= 2e-2, errors
