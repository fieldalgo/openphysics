# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""galerkin.piezoelectric against the criteria fixed before results.

(i) uniform-field patch tests <= 1e-12; (ii) thickness modes T1-T4 in closed form <= 1e-12;
(iii) manufactured-solution convergence (orders; finest errors <= C x interpolation error with
C = max(3, 1/(1 - k^2_max)) = 39.61, an upper-bound estimate, not a prediction); (iv) the
Clapeyron and reciprocity identities <= 1e-10; (v) the uncoupled limit (e = 0) against
galerkin.elasticity and galerkin.electrostatics <= 1e-12; (vi) refusals. Relative comparisons
are direct (no pytest.approx).

Changes after results (the criteria and their thresholds unchanged): (1) a quantity whose exact
value is zero (the field in short circuit, sigma_xx and sigma_yy in the transverse mode, sigma_xy)
is compared against a stated natural scale instead of itself: c33 |S3| for stress, e33 |S3| / eps33
for the field, still to 1e-12. (2) In (v) the P2 potential is compared at the mesh nodes only:
galerkin.electrostatics does not report its P2 midpoint values.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

import piezoelectric_cases as cases
from galerkin.piezoelectric import _solve, solve_piezoelectric

L, H, V, P = 0.02, 0.002, 100.0, 1e6
SIDES = ("left", "right", "bottom", "top")
NORMALS = {"left": (-1.0, 0.0), "right": (1.0, 0.0), "bottom": (0.0, -1.0), "top": (0.0, 1.0)}


def _relative(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))


def _points(result):
    return cases.dof_points(result.mesh, result.edges)


# -- (i) uniform-field patch tests ----------------------------------------------------------

GRAD_U = np.array([[1.2e-4, -0.7e-4], [0.4e-4, -0.9e-4]])        # [component, derivative]
U_ORIGIN = np.array([2e-5, -1e-5])
GRAD_PHI = np.array([3.0e5, -2.0e5])                              # V/m
PHI_ORIGIN = 50.0


def _affine():
    u = lambda x, y: U_ORIGIN + np.stack([x, y], axis=-1) @ GRAD_U.T                # noqa: E731
    phi = lambda x, y: PHI_ORIGIN + GRAD_PHI[0] * x + GRAD_PHI[1] * y               # noqa: E731
    c2, e2, eps2 = cases.reduced()
    strain = np.array([GRAD_U[0, 0], GRAD_U[1, 1], GRAD_U[0, 1] + GRAD_U[1, 0]])
    field = -GRAD_PHI
    stress = c2 @ strain - e2.T @ field
    flux = e2 @ strain + eps2 @ field
    c, e = cases.stiffness(), cases.piezo()
    stress_zz = c[1, [0, 2, 4]] @ strain - e[[0, 2], 1] @ field
    return u, phi, strain, field, stress, flux, stress_zz


def _check_patch(result, u, phi, strain, field, stress, flux, stress_zz):
    pts = _points(result)
    assert _relative(result.displacement, u(pts[:, 0], pts[:, 1])) <= 1e-12
    assert _relative(result.electric_potential, phi(pts[:, 0], pts[:, 1])) <= 1e-12
    for got, want in ((result.strain, strain), (result.stress, stress), (result.electric_field, field),
                      (result.electric_flux_density, flux)):
        assert _relative(got, np.broadcast_to(want, got.shape)) <= 1e-12
    assert _relative(result.stress_zz, np.full(result.stress_zz.shape, stress_zz)) <= 1e-12


@pytest.mark.parametrize("order", [1, 2])
def test_patch_dirichlet(order):
    u, phi, *fields = _affine()
    mesh = cases.perturbed_mesh(6, seed=order)
    result = solve_piezoelectric(mesh, **cases.material(), prescribed_displacement={t: u for t in SIDES},
                                 prescribed_electric_potential={t: phi for t in SIDES}, element_order=order)
    _check_patch(result, u, phi, *fields)
    every = {"c11", "c13", "c33", "c55", "e31", "e33", "e15", "eps11", "eps33"}
    strain, field = fields[0], fields[1]
    used = {"c11": strain[0], "c13": strain[0] * strain[1], "c33": strain[1], "c55": strain[2], "e31": field[1],
            "e33": field[1], "e15": field[0], "eps11": field[0], "eps33": field[1]}
    assert {k for k, v in used.items() if v != 0} == every


@pytest.mark.parametrize("order", [1, 2])
def test_patch_neumann(order):
    """The same uniform state through tractions sigma n and surface charge -D.n, with three displacement
    components and one potential node held at their exact values."""
    u, phi, strain, field, stress, flux, stress_zz = _affine()
    mesh = cases.perturbed_mesh(6, seed=10 + order)
    sigma = np.array([[stress[0], stress[2]], [stress[2], stress[1]]])
    corner = int(np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 1] == 0))[0])
    right = int(np.flatnonzero((mesh.nodes[:, 0] == 1) & (mesh.nodes[:, 1] == 0))[0])
    mesh.boundary["corner"] = np.array([corner])
    mesh.boundary["right_corner"] = np.array([right])
    result = solve_piezoelectric(
        mesh, **cases.material(), element_order=order,
        prescribed_displacement={"corner": u, "right_corner": (None, float(u(1.0, 0.0)[1]))},
        traction={t: sigma @ np.array(NORMALS[t]) for t in SIDES},
        surface_charge_density={t: -float(flux @ np.array(NORMALS[t])) for t in SIDES},
        electrodes={"gauge": (np.array([corner]), float(phi(0.0, 0.0)))})
    _check_patch(result, u, phi, strain, field, stress, flux, stress_zz)
    assert abs(result.charge_per_depth["gauge"]) <= 1e-12 * np.max(np.abs(flux))


# -- (ii) thickness modes ------------------------------------------------------------------

def _plate(order, top=None, traction=None, rollers=True, nx=10, ny=4):
    mesh = cases.box_mesh(L, H, nx, ny)
    if rollers:
        support = {"bottom": (None, 0.0), "left": (0.0, None), "right": (0.0, None)}
    else:
        corner = int(np.flatnonzero((mesh.nodes[:, 0] == 0) & (mesh.nodes[:, 1] == 0))[0])
        mesh.boundary["corner"] = np.array([corner])
        support = {"bottom": (None, 0.0), "corner": (0.0, None)}
    return solve_piezoelectric(mesh, **cases.material(), element_order=order, prescribed_displacement=support,
                               electrodes={"ground": ("bottom", 0.0), "top": ("top", top)}, traction=traction)


def _check_uniform(result, s1, s3, e3, stress_zz, q_top):
    pts = _points(result)
    want_u = np.stack([s1 * pts[:, 0], s3 * pts[:, 1]], axis=1)
    assert _relative(result.displacement, want_u) <= 1e-12
    c2, e2, eps2 = cases.reduced()
    strain, field = np.array([s1, s3, 0.0]), np.array([0.0, e3])
    # stresses that vanish exactly (sigma_xx, sigma_yy in T4, sigma_xy everywhere) are measured against c33 |S3|
    want = c2 @ strain - e2.T @ field
    assert np.max(np.abs(result.stress - want)) <= 1e-12 * max(np.max(np.abs(want)), cases.C33 * abs(s3))
    # an exactly zero field (short circuit) is measured against e33 |S3| / eps33, the field of the same strain
    # on open circuit
    scale = max(abs(e3), cases.E33 * abs(s3) / cases.EPS33)
    assert np.max(np.abs(result.electric_field - field)) <= 1e-12 * scale
    assert _relative(result.stress_zz, np.full(result.stress_zz.shape, stress_zz)) <= 1e-12
    assert abs(result.charge_per_depth["top"] - q_top) <= 1e-12 * abs(q_top)
    assert abs(result.charge_per_depth["ground"] + q_top) <= 1e-12 * abs(q_top)


@pytest.mark.parametrize("order", [1, 2])
def test_t1_voltage_driven(order):
    result = _plate(order, top=V)
    e3 = -V / H
    s3 = cases.E33 * e3 / cases.C33
    q = L * (cases.EPS33 + cases.E33 ** 2 / cases.C33) * V / H
    _check_uniform(result, 0.0, s3, e3, cases.C13 * s3 - cases.E31 * e3, q)
    assert _relative(result.stress[:, 0], np.full(len(result.stress), cases.C13 * s3 - cases.E31 * e3)) <= 1e-12
    top = np.flatnonzero(np.isclose(_points(result)[:, 1], H, rtol=0, atol=1e-15))
    assert _relative(result.displacement[top, 1], np.full(len(top), -cases.E33 * V / cases.C33)) <= 1e-12


@pytest.mark.parametrize("order", [1, 2])
def test_t2_short_circuit(order):
    result = _plate(order, top=0.0, traction={"top": (0.0, -P)})
    s3 = -P / cases.C33
    q_top = L * cases.E33 * P / cases.C33                  # registered sign: +L e33 P / c33 on the top electrode
    _check_uniform(result, 0.0, s3, 0.0, cases.C13 * s3, q_top)


@pytest.mark.parametrize("order", [1, 2])
def test_t3_open_circuit(order):
    result = _plate(order, top=None, traction={"top": (0.0, -P)})
    s3 = -P / (cases.C33 + cases.E33 ** 2 / cases.EPS33)
    e3 = -cases.E33 * s3 / cases.EPS33
    volts = cases.E33 / cases.EPS33 * s3 * H
    pts = _points(result)
    assert _relative(result.displacement, np.stack([0 * pts[:, 0], s3 * pts[:, 1]], axis=1)) <= 1e-12
    assert abs(result.electrode_potential["top"] - volts) <= 1e-12 * abs(volts)
    assert _relative(result.electric_field, np.broadcast_to([0.0, e3], result.electric_field.shape)) <= 1e-12
    assert np.max(np.abs(result.electric_flux_density)) <= 1e-12 * abs(cases.E33 * s3)
    assert abs(result.charge_per_depth["top"]) <= 1e-12 * L * abs(cases.E33 * s3)
    assert _relative(result.stress_zz, np.full(len(result.stress_zz), cases.C13 * s3 - cases.E31 * e3)) <= 1e-12


@pytest.mark.parametrize("order", [1, 2])
def test_t4_transverse_mode(order):
    result = _plate(order, top=V, rollers=False)
    e3 = -V / H
    s1, s3 = np.linalg.solve([[cases.C11, cases.C13], [cases.C13, cases.C33]], [cases.E31 * e3, cases.E33 * e3])
    d3 = cases.E31 * s1 + cases.E33 * s3 + cases.EPS33 * e3
    _check_uniform(result, s1, s3, e3, cases.C12 * s1 + cases.C13 * s3 - cases.E31 * e3, -d3 * L)
    assert np.max(np.abs(result.stress)) <= 1e-12 * abs(cases.C33 * s3)


# -- (iii) manufactured solution ------------------------------------------------------------

THRESHOLD_C = max(3.0, 1.0 / (1.0 - 0.97475593082808))
ORDERS = {1: (1.8, 0.9), 2: (2.8, 1.8)}


def _mms_errors(n, order):
    exact = cases.mms()
    mesh = cases.box_mesh(1.0, 1.0, n, n)
    result = solve_piezoelectric(mesh, **cases.material(), element_order=order,
                                 prescribed_displacement={t: exact["u"] for t in SIDES},
                                 prescribed_electric_potential={t: exact["phi"] for t in SIDES},
                                 body_force_density=exact["f"], free_charge_density=exact["rho"])
    return cases.fe_errors(mesh, order, result.edges, result.displacement, result.electric_potential, exact)


@pytest.mark.slow
@pytest.mark.parametrize("order", [1, 2])
def test_mms_convergence(order, record_property):
    assert abs(cases.coupling_squared_max() - 0.97475593082808) <= 1e-12
    errors = np.array([_mms_errors(n, order) for n in (8, 16, 32, 64)])
    rates = np.log2(errors[:-1] / errors[1:])
    record_property(f"piezo_mms_p{order}", {"errors": errors.tolist(), "rates": rates.tolist()})
    l2, h1 = ORDERS[order]
    assert np.all(rates[-1, [0, 2]] >= l2), rates
    assert np.all(rates[-1, [1, 3]] >= h1), rates
    interpolation = np.array(cases.interpolation_errors(64, order))
    assert np.all(errors[-1] <= THRESHOLD_C * interpolation), (errors[-1], THRESHOLD_C * interpolation)


# -- (iv) identities ------------------------------------------------------------------------

def _setups():
    exact = cases.mms()
    u, phi, *_fields = _affine()
    plate = cases.box_mesh(L, H, 10, 4)
    patch = cases.perturbed_mesh(6, seed=11)
    _ignored, _phi, _s, _f, stress, flux, _z = _affine()
    sigma = np.array([[stress[0], stress[2]], [stress[2], stress[1]]])
    corner = int(np.flatnonzero((patch.nodes[:, 0] == 0) & (patch.nodes[:, 1] == 0))[0])
    right = int(np.flatnonzero((patch.nodes[:, 0] == 1) & (patch.nodes[:, 1] == 0))[0])
    patch.boundary["corner"], patch.boundary["right_corner"] = np.array([corner]), np.array([right])
    rollers = {"bottom": (None, 0.0), "left": (0.0, None), "right": (0.0, None)}
    return [
        ("t1", plate, dict(prescribed_displacement=rollers, electrodes={"ground": ("bottom", 0.0), "top": ("top", V)})),
        ("t3", plate, dict(prescribed_displacement=rollers, traction={"top": (0.0, -P)},
                           electrodes={"ground": ("bottom", 0.0), "top": ("top", None)})),
        ("mms", cases.box_mesh(1.0, 1.0, 8, 8),
         dict(prescribed_displacement={t: exact["u"] for t in SIDES},
              prescribed_electric_potential={t: exact["phi"] for t in SIDES},
              body_force_density=exact["f"], free_charge_density=exact["rho"])),
        ("patch", patch, dict(prescribed_displacement={"corner": u, "right_corner": (None, float(u(1.0, 0.0)[1]))},
                              traction={t: sigma @ np.array(NORMALS[t]) for t in SIDES},
                              surface_charge_density={t: -float(flux @ np.array(NORMALS[t])) for t in SIDES},
                              electrodes={"gauge": (np.array([corner]), float(phi(0.0, 0.0)))}))]


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("name, mesh, arguments", _setups(), ids=[s[0] for s in _setups()])
def test_clapeyron(name, mesh, arguments, order):
    """int (sigma:S + D.E) = F.u + Q.phi + sum_k V_k Q_k + reactions . prescribed displacements
    + prescribed-potential charges . potentials, with every term from its own place."""
    problem, u, phi, reaction, charges, potentials = _solve(mesh, **cases.material(), element_order=order,
                                                            **arguments)
    stored = 2 * problem.energy(u, phi)
    held_phi = np.array(sorted(problem.potential), dtype=int)
    charge_at = problem.M @ phi - problem.G.T @ u - problem.load_q          # nodal charge balance (C/m)
    work = (problem.load_u @ u + problem.load_q @ phi + sum(potentials[k] * charges[k] for k in charges)
            + reaction @ u + (charge_at[held_phi] @ phi[held_phi] if len(held_phi) else 0.0))
    scale = abs(problem.load_u) @ abs(u) + abs(problem.load_q) @ abs(phi) + abs(reaction) @ abs(u) \
        + abs(charge_at) @ abs(phi)
    assert abs(stored - work) <= 1e-10 * scale, (stored, work)
    assert stored > 0


@pytest.mark.parametrize("order", [1, 2])
def test_reciprocity(order):
    """State A: top_drive at V, no load; state B: traction t on the right end, top_drive shorted.
    Registered sign: (load of B) . u_A = V Q_B(top_drive)."""
    mesh = cases.box_mesh(L, H, 20, 4, top_split={"top_drive": range(0, 9), "top_rest": range(9, 20)})
    common = dict(prescribed_displacement={"left": (0.0, 0.0)}, element_order=order, **cases.material())
    problem_a, u_a, *_rest = _solve(mesh, electrodes={"ground": ("bottom", 0.0), "top_drive": ("top_drive", V)},
                                    **common)
    problem_b, u_b, phi_b, reaction_b, charges_b, _pot = _solve(
        mesh, electrodes={"ground": ("bottom", 0.0), "top_drive": ("top_drive", 0.0)},
        traction={"right": (0.0, -1e5)}, **common)
    left, right = problem_b.load_u @ u_a, V * charges_b["top_drive"]
    assert abs(left - right) <= 1e-10 * abs(left), (left, right)
    assert left != 0


# -- (v) the uncoupled limit -----------------------------------------------------------------

def _isotropic(young=70e9, nu=0.3):
    lam, mu = young * nu / ((1 + nu) * (1 - 2 * nu)), young / (2 * (1 + nu))
    return cases.stiffness(c11=lam + 2 * mu, c12=lam, c13=lam, c33=lam + 2 * mu, c44=mu, c66=mu), young, nu


def test_uncoupled_elasticity_p1():
    from galerkin.elasticity import solve_elasticity
    c, young, nu = _isotropic()
    mesh = cases.perturbed_mesh(8, seed=3)
    left = np.flatnonzero(mesh.nodes[:, 0] == 0)
    prescribed = {(int(i), d): 0.0 for i in left for d in (0, 1)}
    reference = solve_elasticity(mesh, youngs_modulus=young, poisson_ratio=nu, plane="strain",
                                 prescribed_displacement=prescribed, traction={"right": np.array([2e6, -1e6])},
                                 body_force_density=(1e5, -3e5))
    result = solve_piezoelectric(mesh, elasticity_tensor=c, piezoelectric_stress_coefficient=np.zeros((3, 6)),
                                 relative_permittivity=5.0, prescribed_displacement={"left": (0.0, 0.0)},
                                 traction={"right": (2e6, -1e6)}, body_force_density=(1e5, -3e5),
                                 electrodes={"ground": ("left", 0.0)})
    assert _relative(result.displacement, reference.displacement) <= 1e-12
    assert _relative(result.stress, reference.stress) <= 1e-12
    assert _relative(result.reaction_force_per_depth, reference.reaction_force_per_depth) <= 1e-12


@pytest.mark.parametrize("order", [1, 2])
def test_uncoupled_electrostatics(order):
    from galerkin.electrostatics import solve_electrostatics
    mesh = cases.perturbed_mesh(8, seed=4)
    left, right = np.flatnonzero(mesh.nodes[:, 0] == 0), np.flatnonzero(mesh.nodes[:, 0] == 1)
    reference = solve_electrostatics(mesh, relative_permittivity=7.5, conductors={"a": (left, 0.0), "b": (right, 12.0)},
                                     free_charge_density=3e-6, element_order=order)
    result = solve_piezoelectric(mesh, elasticity_tensor=cases.stiffness(),
                                 piezoelectric_stress_coefficient=np.zeros((3, 6)),
                                 relative_permittivity=7.5, prescribed_displacement={"left": (0.0, 0.0)},
                                 electrodes={"a": (left, 0.0), "b": (right, 12.0)}, free_charge_density=3e-6,
                                 element_order=order)
    # galerkin.electrostatics reports the potential at the mesh nodes (the P2 midpoint values are internal)
    nodes = len(mesh.nodes)
    assert _relative(result.electric_potential[:nodes], reference.electric_potential) <= 1e-12
    for name in ("a", "b"):
        assert abs(result.charge_per_depth[name] - reference.charge_per_depth[name]) <= \
            1e-12 * max(abs(q) for q in reference.charge_per_depth.values())


# -- (vi) refusals --------------------------------------------------------------------------

def _arguments(**change):
    mesh = cases.box_mesh(L, H, 4, 2)
    base = dict(**cases.material(), prescribed_displacement={"bottom": (0.0, 0.0)},
                electrodes={"ground": ("bottom", 0.0), "top": ("top", V)})
    base.update(change)
    return mesh, base


def test_refusals():
    def refused(error, match, **change):
        mesh, arguments = _arguments(**change)
        with pytest.raises(error, match=match):
            solve_piezoelectric(mesh, **arguments)
    for order in (0, 3, True, "2"):
        refused(ValueError, "element_order", element_order=order)
    c = cases.stiffness()
    asym = c.copy()
    asym[0, 2] *= 1.01
    refused(ValueError, "symmetric", elasticity_tensor=asym)
    coupled = c.copy()
    coupled[0, 3] = coupled[3, 0] = 1e9
    refused(ValueError, "antiplane", elasticity_tensor=coupled)
    indefinite = c.copy()
    indefinite[2, 2] = -1e9
    refused(ValueError, "positive definite", elasticity_tensor=indefinite)
    e = cases.piezo()
    e[2, 3] = 1.0
    refused(ValueError, "antiplane", piezoelectric_stress_coefficient=e)
    refused(ValueError, "positive definite", relative_permittivity=np.diag([5.0, 5.0, -1.0]))
    refused(ValueError, "symmetric", relative_permittivity=np.array([[5, 1, 0], [0, 5, 0], [0, 0, 5.0]]))
    refused(ValueError, "share", electrodes={"a": ("bottom", 0.0), "b": ("left", 1.0)})
    refused(ValueError, "lies on electrode", surface_charge_density={"top": 1e-3})
    refused(ValueError, "rigid-body", prescribed_displacement={"left": (0.0, None)})
    refused(ValueError, "rigid-body", prescribed_displacement=None)
    refused(ValueError, "fixes the potential", electrodes={"ground": ("bottom", None)})
    refused(ValueError, "fixes the potential", electrodes=None)
    refused(ValueError, "finite", traction={"top": (np.nan, 0.0)})
    refused(ValueError, "real", elasticity_tensor=c.astype(complex))
    refused(ValueError, "two different values", prescribed_displacement={"bottom": (0.0, 0.0), "left": (1e-6, 0.0)})
    refused(ValueError, "shape", piezoelectric_stress_coefficient=np.zeros((2, 6)))
    for name in ("elasticity_tensor", "relative_permittivity", "body_force_density"):
        refused(TypeError, "SI numbers only", **{name: "1 GPa"})
    refused(TypeError, "SI numbers only", electrodes={"ground": ("bottom", "0 V")})
    for volts in (np.array([0.0, 1.0]), [0.0], np.zeros((1, 1)), np.float64(1.0)[None]):
        refused(ValueError, "volts must be a real number or None",
                electrodes={"ground": ("bottom", 0.0), "top": ("top", volts)})
    refused(ValueError, "real", electrodes={"ground": ("bottom", 0.0), "top": ("top", 1 + 2j)})


def test_epsilon_0_is_the_value_fixed_for_the_comparison():
    assert epsilon_0 == 8.8541878188e-12
