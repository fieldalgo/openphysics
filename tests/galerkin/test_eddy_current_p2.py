# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Quadratic (P2) planar eddy currents, as registered before the code.

E1: a round wire in a perfectly conducting coaxial wall (isoparametric P2 edges), against
Z' = (kappa' / (2 pi a sigma)) J0(kappa' a) / J1(kappa' a) - i omega (mu0 / 2 pi) ln(b / a),
kappa' = (1 + i) / delta (exp(-i omega t)), the Bessel ratio from mpmath at 30 digits.
E2: plane-wave decay in a slab with a wall at x = 0, against Z' = (kappa / (sigma w)) coth(kappa d) and
J(x) = (I / w) kappa cosh(kappa (d - x)) / sinh(kappa d), kappa = (1 - i) / delta.
Every ladder spans delta/h = 1, 2, 4, 8; each of the last two orders is gated. An order whose finest error is
below 100 times the algebraic floor (1 ulp right-hand-side perturbation, a second solver) is not judgeable.
S0/S1: the f = 0 limit against P2 magnetostatics, and f -> 0. C1/C2: the conductor current and area. J1-J3:
injected defects the gates must catch.
Holdout (the judging set, registered mesh hashes asserted): H1, a coax with b = 2.5 mm at a/delta = 3, and H2,
the slab at d/delta = 6.

The P2 assembly integrates with the 6x6 Gauss-Duffy product rule; C1 and C2 recompute the current and the
area after the solve with that rule through their own code path (the registered "independent rule" is the same
rule, so C1/C2 check the constraint algebra and the curved measure, not a second quadrature).
"""
import json
from pathlib import Path

import mpmath
import numpy as np
import pytest
from scipy.constants import mu_0
from scipy.special import jv

from galerkin import eddy_current as ec
from galerkin import _electrostatics_p2 as p2
from galerkin.core.quadrature import triangle_product_rule
from galerkin.eddy_current import impedance_matrix, solve_eddy_current
from galerkin.magnetostatics import solve_magnetostatics
from galerkin.mesh import Mesh, disk_mesh
from test_magnetostatics_solver import grid
from platform_values import ON_LINUX, fingerprint, fingerprint_mismatches, read_fingerprints

MM = 1e-3
SIGMA = 5.8e7
A_WIRE, B_WALL = 1*MM, 3*MM
D_SLAB, W_SLAB = 1*MM, 0.25*MM


def dumps(value):
    """JSON with numpy scalars converted."""
    return json.dumps(value, default=lambda o: o.item() if hasattr(o, "item") else str(o))


def orders(errors, sizes):
    e, h = np.asarray(errors, dtype=float), np.asarray(sizes, dtype=float)
    return np.log(e[:-1]/e[1:])/np.log(h[:-1]/h[1:])


def frequency_for(delta):
    return 2/(2*np.pi*mu_0*SIGMA*delta*delta)


# -- meshes ----------------------------------------------------------------------------------------

def coax(a, b, radial, sectors):
    mesh = disk_mesh([a, b], radial, sectors, ["core", "air"])
    tri = np.asarray(mesh.triangles)
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    on = np.abs(np.hypot(*np.asarray(mesh.nodes).T) - a) <= 1e-12*a
    interface = edges[on[edges[:, 0]] & on[edges[:, 1]]]
    return Mesh(mesh.nodes, mesh.triangles, mesh.boundary, {**mesh.boundary_edges, "interface": interface},
                mesh.regions, mesh.region_names)


def e1_mesh(k, a=A_WIRE, b=B_WALL):
    return coax(a, b, [2*k, 4*k], 32*k)


def slab(nx, d=D_SLAB):
    return grid(np.linspace(0, d, nx + 1), np.linspace(0, W_SLAB, 3), lambda x, y: np.zeros_like(x, dtype=int),
                ["metal"])


def curved(a=A_WIRE, b=B_WALL):
    return {"outer": ((0.0, 0.0), b), "interface": ((0.0, 0.0), a)}


# -- references ------------------------------------------------------------------------------------

def internal_ratio(kappa_a, digits=30):
    """J0(z)/J1(z) at complex z with mpmath."""
    with mpmath.workdps(digits):
        z = mpmath.mpc(kappa_a.real, kappa_a.imag)
        return complex(mpmath.besselj(0, z)/mpmath.besselj(1, z))


def e1_reference(f, a=A_WIRE, b=B_WALL):
    omega = 2*np.pi*f
    delta = np.sqrt(2/(omega*mu_0*SIGMA))
    kappa = (1 + 1j)/delta
    internal = kappa/(2*np.pi*a*SIGMA)*internal_ratio(kappa*a)
    return internal - 1j*omega*mu_0/(2*np.pi)*np.log(b/a)


def e2_reference(f, d=D_SLAB):
    delta = np.sqrt(2/(2*np.pi*f*mu_0*SIGMA))
    kappa = (1 - 1j)/delta
    return kappa/(SIGMA*W_SLAB)/np.tanh(kappa*d)


def e2_current_density(x, f, d=D_SLAB, current=1.0):
    """J(x) in exp(+i omega t) (the kernel convention): the conjugate of the public profile."""
    delta = np.sqrt(2/(2*np.pi*f*mu_0*SIGMA))
    kappa = np.conj((1 - 1j)/delta)
    return current/W_SLAB*kappa*np.cosh(kappa*(d - x))/np.sinh(kappa*d)


def test_reference_bessel_ratio_against_scipy(record_property):
    rows = []
    for ratio in (2, 3, 4, 8):
        z = (1 + 1j)*ratio
        exact = internal_ratio(z)
        rows.append(abs(jv(0, z)/jv(1, z) - exact)/abs(exact))
    record_property("scipy_vs_mpmath", dumps(rows))
    assert max(rows) <= 1e-13
    # sanity: the large-argument asymptote (1 - i) and the small-argument series R_dc
    delta = A_WIRE/8
    z = e1_reference(frequency_for(delta)) + 1j*2*np.pi*frequency_for(delta)*mu_0/(2*np.pi)*np.log(B_WALL/A_WIRE)
    assert abs(z*2*np.pi*A_WIRE*SIGMA*delta - (1 - 1j)) < 0.1
    small = e1_reference(1e-6*frequency_for(A_WIRE))
    assert small.real == pytest.approx(1/(SIGMA*np.pi*A_WIRE**2), rel=1e-6)


# -- the solves ------------------------------------------------------------------------------------

def problem(mesh, order, curved_edges, conductor="core", wall="outer"):
    return ec.Problem(mesh, SIGMA, 1.0, {conductor: conductor}, {wall: 0.0}, None, order, curved_edges)


def impedance(pr, f):
    return complex(np.conj(pr.impedance(2*np.pi*f)[0][0, 0]))        # to exp(-i omega t)


def floor(pr, f):
    """Algebraic floor of Z': a 1-ulp perturbation of the right-hand side and a second sparse factorization
    (SuperLU with another column ordering)."""
    omega = 2*np.pi*f
    free, q = pr.free, pr.load[pr.free]
    operator = (pr.stiffness + 1j*omega*pr.mass)[free][:, free].tocsc()

    def z_of(x, rhs):
        admittance = pr.conductance[0] - 1j*omega*(rhs[:, 0] @ x)
        return 1/admittance

    from scipy.sparse.linalg import splu
    factors = splu(operator)
    base = z_of(factors.solve(q.astype(complex))[:, 0], q)
    rng = np.random.default_rng(0)
    bumped = q*(1 + np.finfo(float).eps*rng.choice([-1.0, 1.0], size=q.shape))
    one = z_of(factors.solve(bumped.astype(complex))[:, 0], q)
    two = z_of(splu(operator, permc_spec="MMD_AT_PLUS_A").solve(q[:, :1].astype(complex))[:, 0], q)
    return max(abs(one - base), abs(two - base))/abs(base)


def gate_orders(errors, sizes, floors, threshold, last=2):
    """(passes, orders, judgeable): each of the last `last` orders >= threshold; an order whose finer error is
    below 100 x the floor at the finest level is not judgeable."""
    o = orders(errors, sizes)
    judge = [errors[i + 1] >= 100*floors for i in range(len(o))]
    gated = list(range(len(o) - last, len(o)))
    ok = all(o[i] >= threshold for i in gated if judge[i])
    return ok, o.tolist(), [judge[i] for i in gated]


E1_LADDERS = {2: (1, 2, 4, 8), 4: (2, 4, 8, 16)}


def e1_ladder(ratio, order=2, tamper=None):
    delta = A_WIRE/ratio
    f = frequency_for(delta)
    ref = e1_reference(f)
    errs_r, errs_x, sizes = [], [], []
    pr = None
    for k in E1_LADDERS[ratio]:
        pr = problem(e1_mesh(k), order, curved() if order == 2 else None)
        if tamper:
            tamper(pr)
        z = impedance(pr, f)
        errs_r.append(abs(z.real - ref.real)/abs(ref.real))
        errs_x.append(abs(z.imag - ref.imag)/abs(ref.imag))
        sizes.append(A_WIRE/(2*k))
    return dict(f=f, ref=ref, r=errs_r, x=errs_x, h=sizes, floor=floor(pr, f), finest=pr)


@pytest.mark.slow
@pytest.mark.parametrize("ratio", [2, 4])
def test_e1_coax_orders_and_p1_ratio(ratio, record_property):
    out = e1_ladder(ratio)
    ok_r, o_r, j_r = gate_orders(out["r"], out["h"], out["floor"], 3.5)
    ok_x, o_x, j_x = gate_orders(out["x"], out["h"], out["floor"], 3.5)
    k = E1_LADDERS[ratio][-1]
    p1 = impedance(problem(e1_mesh(k), 1, None), out["f"])
    p1_r = abs(p1.real - out["ref"].real)/abs(out["ref"].real)
    p1_x = abs(p1.imag - out["ref"].imag)/abs(out["ref"].imag)
    delta = A_WIRE/ratio
    kappa = (1 + 1j)/delta
    internal = kappa/(2*np.pi*A_WIRE*SIGMA)
    ref_error = abs(internal*(internal_ratio(kappa*A_WIRE, 50) - internal_ratio(kappa*A_WIRE, 30)))/abs(out["ref"])
    record_property(f"e1_{ratio}", dumps(dict(r=out["r"], x=out["x"], orders_r=o_r, orders_x=o_x,
                                                   judgeable=[j_r, j_x], floor=out["floor"], p1=[p1_r, p1_x],
                                                   reference_error=ref_error,
                                                   reference_below_finest_over_100=bool(
                                                       ref_error <= min(out["r"][-1], out["x"][-1])/100))))
    assert ok_r and ok_x, (o_r, o_x)                                                # E1-a
    assert out["r"][-1] <= p1_r/20 and out["x"][-1] <= p1_x/20, (out["r"][-1], p1_r, out["x"][-1], p1_x)  # E1-b


E2_LADDERS = {4: (4, 8, 16, 32), 8: (8, 16, 32, 64)}


def e2_ladder(ratio, tamper=None):
    delta = D_SLAB/ratio
    f = frequency_for(delta)
    ref = e2_reference(f)
    errs_r, errs_x, errs_j, sizes = [], [], [], []
    pr = None
    bary, weights = triangle_product_rule()
    for nx in E2_LADDERS[ratio]:
        pr = problem(slab(nx), 2, None, conductor="metal", wall="left")
        if tamper:
            tamper(pr)
        z = impedance(pr, f)
        errs_r.append(abs(z.real - ref.real)/abs(ref.real))
        errs_x.append(abs(z.imag - ref.imag)/abs(ref.imag))
        omega = 2*np.pi*f
        a, e, _ = pr.fields(omega, np.array([1.0 + 0j]))
        points, _, det = p2.iso_geometry(p2.element_nodes(pr.mesh, pr.space, {}), bary)
        w = weights[None, :]*det/2
        jh = SIGMA*(e[0] - 1j*omega*(a[pr.space.cells] @ p2.basis(bary).T))
        je = e2_current_density(points[..., 0], f)
        errs_j.append(float(np.sqrt(np.sum(w*np.abs(jh - je)**2)/np.sum(w*np.abs(je)**2))))
        sizes.append(D_SLAB/nx)
    return dict(f=f, r=errs_r, x=errs_x, j=errs_j, h=sizes, floor=floor(pr, f))


@pytest.mark.parametrize("ratio", [4, 8])
def test_e2_slab_orders(ratio, record_property):
    out = e2_ladder(ratio)
    ok_r, o_r, j_r = gate_orders(out["r"], out["h"], out["floor"], 3.5)
    ok_x, o_x, j_x = gate_orders(out["x"], out["h"], out["floor"], 3.5)
    ok_j, o_j, j_j = gate_orders(out["j"], out["h"], out["floor"], 2.8)
    record_property(f"e2_{ratio}", dumps(dict(r=out["r"], x=out["x"], j=out["j"], orders=[o_r, o_x, o_j],
                                                   judgeable=[j_r, j_x, j_j], floor=out["floor"])))
    assert ok_r and ok_x, (o_r, o_x)                                                # E2-a
    assert ok_j, o_j                                                                # E2-b


# -- S0, S1: the sigma -> 0 limit ------------------------------------------------------------------

def test_s0_direct_current_against_p2_magnetostatics(record_property):
    mesh = e1_mesh(4)
    wall = {"outer": ((0.0, 0.0), B_WALL)}
    eddy = solve_eddy_current(mesh, frequency=0.0, electrical_conductivity=SIGMA, conductors={"core": "core"},
                              current={"core": 1.0}, prescribed_magnetic_vector_potential={"outer": 0.0},
                              element_order=2, curved_edges=wall)
    ms = solve_magnetostatics(mesh, relative_permeability=1.0, conductors={"core": ("core", 1.0)},
                              prescribed_magnetic_vector_potential={"outer": 0.0}, element_order=2,
                              curved_edges=wall)
    A_ms = np.asarray(ms.magnetic_vector_potential)
    dA = float(np.max(np.abs(np.asarray(eddy.magnetic_vector_potential) - A_ms))/np.max(np.abs(A_ms)))
    L = impedance_matrix(mesh, frequency=0.0, electrical_conductivity=SIGMA, conductors={"core": "core"},
                         prescribed_magnetic_vector_potential={"outer": 0.0}, element_order=2,
                         curved_edges=wall).inductance_per_length[0, 0, 0]
    L_ms = 2*ms.magnetic_energy_per_depth
    record_property("s0", dumps(dict(dA=dA, dL=abs(L - L_ms)/L_ms)))
    assert dA <= 1e-12
    assert L == pytest.approx(L_ms, rel=1e-12, abs=0)


def test_s1_low_frequency_limit(record_property):
    mesh = e1_mesh(2)
    common = dict(electrical_conductivity=SIGMA, conductors={"core": "core"},
                  prescribed_magnetic_vector_potential={"outer": 0.0}, element_order=2, curved_edges=curved())
    dc = impedance_matrix(mesh, frequency=0.0, **common)
    low = impedance_matrix(mesh, frequency=frequency_for(A_WIRE/0.01), **common)
    dr = abs(low.resistance_per_length[0, 0, 0] - dc.resistance_per_length[0, 0, 0])/dc.resistance_per_length[0, 0, 0]
    dl = abs(low.inductance_per_length[0, 0, 0] - dc.inductance_per_length[0, 0, 0])/dc.inductance_per_length[0, 0, 0]
    record_property("s1", dumps(dict(dr=dr, dl=dl)))
    assert dr <= 1e-8 and dl <= 1e-8


# -- C1, C2: the conductor current and its curved area ---------------------------------------------

def recovered_current(pr, omega, a, e):
    """The conductor current recomputed with the product rule through the element map (own code path)."""
    bary, weights = triangle_product_rule()
    X = pr.space.geometry if pr.space.geometry is not None else p2.element_nodes(pr.mesh, pr.space, {})
    _, _, det = p2.iso_geometry(X, bary)
    w = weights[None, :]*det/2
    metal = pr.labels == 0
    values = e[0] - 1j*omega*(a[pr.space.cells[metal]] @ p2.basis(bary).T)
    return complex(np.sum(pr.sigma[metal, None]*w[metal]*values)), float(np.sum(w[metal]))


def c_checks(tamper=None, ks=(1, 2, 4, 8)):
    rows = []
    for k in ks:
        pr = problem(e1_mesh(k), 2, curved())
        if tamper:
            tamper(pr)
        for f in (0.0, frequency_for(A_WIRE/2), frequency_for(A_WIRE/4)):
            omega = 2*np.pi*f
            a, e, _ = pr.fields(omega, np.array([1.0 + 0j]))
            current, area = recovered_current(pr, omega, a, e)
            rows.append(dict(k=k, f=f, c1=abs(current - 1.0), area=area))
        r_dc = pr.impedance(0.0)[1][0, 0]
        rows[-1]["c2_rdc"] = abs(r_dc*SIGMA*rows[-1]["area"] - 1.0)
    return rows


def test_c1_c2_current_and_curved_area(record_property):
    rows = c_checks()
    areas = [r["area"] for r in rows if r["f"] == 0.0]
    area_errors = [abs(s - np.pi*A_WIRE**2)/(np.pi*A_WIRE**2) for s in areas]
    o = orders(area_errors, [A_WIRE/(2*k) for k in (1, 2, 4, 8)])
    record_property("c", dumps(dict(rows=rows, area_errors=area_errors, area_orders=o.tolist())))
    assert max(r["c1"] for r in rows) <= 1e-12                                       # C1
    assert max(r["c2_rdc"] for r in rows if "c2_rdc" in r) <= 1e-12                 # C2 (R_dc)
    assert np.all(o[-2:] >= 3.5), o                                                  # C2 (area order)


# -- J1-J3: injected defects -----------------------------------------------------------------------

def polygon_constraint(pr):
    """J1: the conductor column and conductance from the straight (polygon) area on curved triangles."""
    bary, weights = triangle_product_rule()
    _, area, _, _, _ = p2.affine_geometry(pr.mesh)
    unit = area[:, None]*np.einsum("q,qi->i", weights, p2.basis(bary))[None, :]
    local = np.where(pr.labels == 0, pr.sigma, 0.0)[:, None]*unit
    pr.load = np.bincount(pr.space.cells.ravel(), weights=local.ravel(), minlength=pr.space.size)[:, None]
    pr.conductance = np.array([np.sum(pr.sigma[pr.labels == 0]*area[pr.labels == 0])])


def flipped_mass(pr):
    """J2: the sign of the i omega sigma conductor mass flipped."""
    pr.mass = -pr.mass


def one_point_column(pr):
    """J3: the conductor column sigma E_k integrated with the centroid rule."""
    centroid = p2.basis(np.full((1, 3), 1/3))[0]
    measure = pr.weights.sum(axis=1)
    local = np.where(pr.labels == 0, pr.sigma, 0.0)[:, None]*measure[:, None]*centroid[None, :]
    pr.load = np.bincount(pr.space.cells.ravel(), weights=local.ravel(), minlength=pr.space.size)[:, None]


def test_j1_polygon_area_is_caught(record_property):
    rows = c_checks(polygon_constraint, ks=(1,))
    record_property("j1", dumps(rows))
    assert max(r["c1"] for r in rows) > 1e-12 or rows[-1]["c2_rdc"] > 1e-12


@pytest.mark.slow
def test_j2_flipped_mass_is_caught(record_property):
    e1 = e1_ladder(2, tamper=flipped_mass)
    e2 = e2_ladder(4, tamper=flipped_mass)
    caught_e1 = not (gate_orders(e1["r"], e1["h"], e1["floor"], 3.5)[0] and gate_orders(e1["x"], e1["h"], e1["floor"], 3.5)[0])
    caught_e2 = not (gate_orders(e2["r"], e2["h"], e2["floor"], 3.5)[0] and gate_orders(e2["x"], e2["h"], e2["floor"], 3.5)[0])
    record_property("j2", dumps(dict(e1=[e1["r"], e1["x"]], e2=[e2["r"], e2["x"]])))
    assert caught_e1 or caught_e2


def test_j3_one_point_column_is_caught(record_property):
    e2 = e2_ladder(4, tamper=one_point_column)
    ok = gate_orders(e2["r"], e2["h"], e2["floor"], 3.5)[0] and gate_orders(e2["x"], e2["h"], e2["floor"], 3.5)[0]
    record_property("j3", dumps(dict(r=e2["r"], x=e2["x"])))
    assert not ok


# -- the public surface ----------------------------------------------------------------------------

def test_curved_edges_needs_element_order_2():
    with pytest.raises(ValueError, match="curved_edges needs element_order=2"):
        impedance_matrix(e1_mesh(1), frequency=50.0, electrical_conductivity=SIGMA, conductors={"core": "core"},
                         prescribed_magnetic_vector_potential={"outer": 0.0}, curved_edges=curved())
    with pytest.raises(ValueError, match="element_order"):
        impedance_matrix(e1_mesh(1), frequency=50.0, electrical_conductivity=SIGMA, conductors={"core": "core"},
                         prescribed_magnetic_vector_potential={"outer": 0.0}, element_order=3)


def test_solve_returns_node_values_and_its_current():
    mesh = e1_mesh(2)
    result = solve_eddy_current(mesh, frequency=frequency_for(A_WIRE/2), electrical_conductivity=SIGMA,
                                conductors={"core": "core"}, current={"core": 2.0},
                                prescribed_magnetic_vector_potential={"outer": 0.0}, element_order=2,
                                curved_edges=curved())
    assert result.magnetic_vector_potential.shape == (len(mesh.nodes),)
    assert result.current["core"] == pytest.approx(2.0, rel=1e-12)
    assert result.current_density.shape == (len(mesh.triangles),)


# -- the holdout (judging set; registered mesh hashes) ---------------------------------------------

def digest(mesh):
    import hashlib
    h = hashlib.sha256()
    for a, t in ((mesh.nodes, np.float64), (mesh.triangles, np.int64), (mesh.regions, np.int64)):
        h.update(np.ascontiguousarray(np.asarray(a, dtype=t)).tobytes())
    return h.hexdigest()


HOLDOUT_SHA = {
    "H1-2": "3439bdee28d49d35960752400e3892d6f3592e76e3593d49cc12c9fe171f9494",
    "H1-4": "e2e801423090d60687e4b7579c9b9ce76e73f8c64db1ef3330b4b39331f88fca",
    "H1-8": "4dad003ee63802b7f21b329a293bb60b1eacc6a5c0d2d8637d43b9e5c08007d9",
    "H2-6": "ba96e4a7d600015ccbf39982e895094fefacf5dbf77e0b13f8523ba5e86c6e2b",
    "H2-12": "13c42add054409f79dc66a19bdac7a0eedf17cd770f039c217f6df55333d81bd",
    "H2-24": "b556796633e389c894ecb55f0dc34c1bd34742d3bd1ae6e8b2682d5d9a86c5be",
    "H2-48": "ed9c56ec3174ee030773ee2555550d3b0e4dab1d57d469c55431a075d7d0d5f4",
}
B_H1 = 2.5*MM
#: macOS and Windows: the H1 meshes' fingerprints (libm can change the last bits of the disk nodes there, and so
#: the digest); triangles and regions exactly, nodes to rounding (tests/_support/platform_values.py). Linux keeps
#: the digests; the gates are unchanged.
HOLDOUT_FINGERPRINTS = Path(__file__).parent / "platform_values" / "eddy_current_p2_holdout_meshes.json"


def holdout_fingerprint(mesh):
    nodes = np.asarray(mesh.nodes, dtype=float)
    return fingerprint({"triangles": np.asarray(mesh.triangles), "regions": np.asarray(mesh.regions)},
                       {"nodes": nodes}, float(np.linalg.norm(nodes.max(axis=0) - nodes.min(axis=0))))


def test_holdout_h1(record_property):
    """H1: coax b = 2.5 mm, a/delta = 3, cores a/4, a/8, a/16 (delta/h 1.33, 2.67, 5.33): the last order of R'
    and omega L' >= 3.5 (the first reported), P2 <= P1 / 20 at the finest level, C1 at every level."""
    f = frequency_for(A_WIRE/3)
    omega = 2*np.pi*f
    ref = e1_reference(f, b=B_H1)
    errs_r, errs_x, sizes, c1 = [], [], [], []
    pr = mesh = None
    stored = read_fingerprints(HOLDOUT_FINGERPRINTS)
    for k in (2, 4, 8):
        raw = disk_mesh([A_WIRE, B_H1], [2*k, 3*k], 32*k, ["core", "air"])
        if ON_LINUX:
            assert digest(raw) == HOLDOUT_SHA[f"H1-{k}"]
        assert fingerprint_mismatches(holdout_fingerprint(raw), stored[f"H1-{k}"]) == [], k
        mesh = coax(A_WIRE, B_H1, [2*k, 3*k], 32*k)
        pr = problem(mesh, 2, curved(b=B_H1))
        z = impedance(pr, f)
        errs_r.append(abs(z.real - ref.real)/abs(ref.real))
        errs_x.append(abs(z.imag - ref.imag)/abs(ref.imag))
        sizes.append(A_WIRE/(2*k))
        a, e, _ = pr.fields(omega, np.array([1.0 + 0j]))
        c1.append(abs(recovered_current(pr, omega, a, e)[0] - 1.0))
    fl = floor(pr, f)
    ok_r, o_r, j_r = gate_orders(errs_r, sizes, fl, 3.5, last=1)
    ok_x, o_x, j_x = gate_orders(errs_x, sizes, fl, 3.5, last=1)
    p1 = impedance(problem(mesh, 1, None), f)
    p1_r, p1_x = abs(p1.real - ref.real)/abs(ref.real), abs(p1.imag - ref.imag)/abs(ref.imag)
    items = dict(e1_a=bool(ok_r and ok_x), e1_b=bool(errs_r[-1] <= p1_r/20 and errs_x[-1] <= p1_x/20),
                 c1=bool(max(c1) <= 1e-12))
    record_property("holdout_h1", dumps(dict(items=items, r=errs_r, x=errs_x, orders=[o_r, o_x],
                                             judgeable=[j_r, j_x], floor=fl, p1=[p1_r, p1_x], c1=c1)))
    assert all(items.values()), items


def test_holdout_h2(record_property):
    """H2: slab d/delta = 6, nx = 6, 12, 24, 48 (delta/h 1, 2, 4, 8): E2-a and E2-b."""
    for nx in (6, 12, 24, 48):
        assert digest(slab(nx)) == HOLDOUT_SHA[f"H2-{nx}"]
    E2_LADDERS[6] = (6, 12, 24, 48)
    try:
        out = e2_ladder(6)
    finally:
        del E2_LADDERS[6]
    ok_r, o_r, j_r = gate_orders(out["r"], out["h"], out["floor"], 3.5)
    ok_x, o_x, j_x = gate_orders(out["x"], out["h"], out["floor"], 3.5)
    ok_j, o_j, j_j = gate_orders(out["j"], out["h"], out["floor"], 2.8)
    items = dict(e2_a=bool(ok_r and ok_x), e2_b=bool(ok_j))
    record_property("holdout_h2", dumps(dict(items=items, r=out["r"], x=out["x"], j=out["j"],
                                             orders=[o_r, o_x, o_j], judgeable=[j_r, j_x, j_j],
                                             floor=out["floor"])))
    assert all(items.values()), items
