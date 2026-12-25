"""Cases of the stress output of explicit dynamics (registration ST, 2026-12-25, version 2 and its review), with their
closed forms written here apart from the engine."""

from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import brentq
from scipy.spatial.transform import Rotation

from galerkin import _explicit_plasticity as xp
from galerkin import explicit_dynamics3d as ed
from galerkin.hyperelasticity3d import MooneyRivlin, Ogden
from galerkin.mesh3d import Mesh3D, box_mesh

E, NU, RHO = 1e6, 0.3, 1000.0
MU, LAM = E/(2*(1 + NU)), E*NU/((1 + NU)*(1 - 2*NU))
ORDER = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def voigt(s):
    return np.array([s[i, j] for i, j in ORDER])


def tensor(v):
    s = np.zeros((3, 3))
    for (i, j), x in zip(ORDER, v):
        s[i, j] = s[j, i] = x
    return s


def von_mises(s):
    d = s - np.trace(s)/3*np.eye(3)
    return float(np.sqrt(1.5*np.sum(d*d)))


def rotation(degrees, axis):
    axis = np.asarray(axis, dtype=float)
    return Rotation.from_rotvec(np.radians(degrees)*axis/np.linalg.norm(axis)).as_matrix()


# -- ST1: homogeneous states -----------------------------------------------------------------------------------------

SHEAR = np.array([[1.0, 0.5, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
STATES = {
    "uniaxial": np.diag([1.2, 1.0, 1.0]),
    "shear": SHEAR,
    "shear rotated": rotation(40, [1, 2, 3]) @ SHEAR,
    "hydrostatic": np.eye(3)*0.8**(1/3),
    "three stretches rotated": rotation(25, [2, -1, 3]) @ np.diag([1.3, 0.9, 1.1])
    @ np.array([[1.0, 0.2, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
}


def neo_hookean(F, mu=MU, lam=LAM):
    J = np.linalg.det(F)
    return (mu*(F @ F.T - np.eye(3)) + lam*np.log(J)*np.eye(3))/J


def mooney_rivlin(F, r, mu=MU, lam=LAM):
    """sigma = 2/J [(W1 + I1 W2) B - W2 B^2] + dW/dJ I for W = C10 (I1 - 3) + C01 (I2 - 3) - 2 (C10 + 2 C01) ln J
    + lambda'/2 ln^2 J, C10 = (1 - r) mu/2, C01 = r mu/2, lambda' = lambda - 4 C01."""
    c10, c01 = (1 - r)*mu/2, r*mu/2
    lp = lam - 4*c01
    J = np.linalg.det(F)
    B = F @ F.T
    i1 = np.trace(B)
    return (2/J)*((c10 + i1*c01)*B - c01*B @ B) + ((-2*(c10 + 2*c01) + lp*np.log(J))/J)*np.eye(3)


def ogden(F, terms, mu=MU, lam=LAM):
    """sigma = sum_i (1/J)(sum_p mu_p l_i^a_p - M + lambda ln J) n_i n_i^T, mu_p = s m_p mu, s = 2/sum(m_p a_p)."""
    s = 2.0/sum(m*a for m, a in terms)
    mus = [s*m*mu for m, _ in terms]
    J = np.linalg.det(F)
    w, n = np.linalg.eigh(F @ F.T)
    stretch = np.sqrt(w)
    principal = (sum(mp*stretch**a for mp, (_, a) in zip(mus, terms)) - sum(mus) + lam*np.log(J))/J
    return (n*principal) @ n.T


def homogeneous(F, model=None):
    """A cube of 2^3 cells given the homogeneous deformation F at rest, read at t0."""
    mesh = box_mesh(1.0, 1.0, 1.0, 2, 2, 2)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                             time=np.array([0.0, 1e-6]), model=model,
                                             initial_displacement=mesh.nodes @ F.T - mesh.nodes, stress_output=True)


# -- ST2 and ST5(a): a bar stretched slowly and held ------------------------------------------------------------------

BAR = dict(L=0.1, w=0.01, cells=(20, 2, 2), stretch=1.1, ramp=40, hold=20)


def wave_speed(e=E, nu=NU, rho=RHO):
    return float(np.sqrt(e*(1 - nu)/((1 + nu)*(1 - 2*nu))/rho))


def stretched_bar(model=None, e=E):
    """A bar 0.1 x 0.01 x 0.01 m in 20 x 2 x 2 cells, x = 0 held axially only (one node also laterally, against
    rigid motion), x = L driven to a stretch of 1.1 by a smooth ramp over 40 axial transits, then held for 20, with
    mass-proportional damping a = 0.5 pi c/L. Returns the result and the mesh."""
    q = BAR
    L = q["L"]
    mesh = box_mesh(L, q["w"], q["w"], *q["cells"])
    x = mesh.nodes
    c = wave_speed(e)
    transit = L/c
    ramp, end = q["ramp"]*transit, (q["ramp"] + q["hold"])*transit
    total = (q["stretch"] - 1.0)*L

    def drive(t):
        s = min(t/ramp, 1.0)
        return total*np.sin(0.5*np.pi*s)**2
    left = np.flatnonzero(np.isclose(x[:, 0], 0.0))
    right = np.flatnonzero(np.isclose(x[:, 0], L))
    pd = {(int(k), 0): 0.0 for k in left}
    corner = int(left[np.argmin(np.linalg.norm(x[left, 1:], axis=1))])
    pd.update({(corner, 1): 0.0, (corner, 2): 0.0})
    pd.update({(int(k), 0): drive for k in right})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=e, poisson_ratio=NU, mass_density=RHO,
                                          time=np.linspace(0.0, end, 61), model=model, prescribed_displacement=pd,
                                          mass_proportional_damping_coefficient=0.5*np.pi*c/L, stress_output=True)
    return r, mesh


def uniaxial_neo_hookean(stretch, mu=MU, lam=LAM):
    """The axial Cauchy stress of a free-sided Neo-Hookean bar at an axial stretch: the lateral stretch from
    sigma_yy = 0, one scalar root."""
    def lateral(t):
        J = stretch*t*t
        return mu*(t*t - 1) + lam*np.log(J)
    t = brentq(lateral, 0.5, 1.5)
    J = stretch*t*t
    return (mu*(stretch**2 - 1) + lam*np.log(J))/J


PLASTIC = dict(yield_stress=0.01*E, hardening=0.1*E)


def plastic_law():
    return ed.J2Plasticity(yield_stress=PLASTIC["yield_stress"],
                           hardening=xp.LinearHardening(isotropic_hardening_modulus=PLASTIC["hardening"]))


def felt_ratio(mesh, u):
    """The volume ratio a J2 body with nodal volumes feels in each element (one region): the mean over its corners of
    the nodal ratios sum(V0 J)/sum(V0) of the elements around each node."""
    from galerkin import _elasticity3d
    _, volumes = _elasticity3d.element_geometry(mesh)
    j = volume_ratio(mesh, u)
    num, den = np.zeros(mesh.num_nodes), np.zeros(mesh.num_nodes)
    for a in range(4):
        np.add.at(num, mesh.tets[:, a], volumes*j/4)
        np.add.at(den, mesh.tets[:, a], volumes/4)
    return (num/den)[mesh.tets].mean(axis=1)


def volume_ratio(mesh, u):
    from galerkin import _elasticity3d
    g, _ = _elasticity3d.element_geometry(mesh)
    return np.linalg.det(np.eye(3) + np.einsum("tai,taj->tij", u[mesh.tets], g))


# -- ST3: a thick cylinder under inner pressure, plane strain ---------------------------------------------------------

CYLINDER = dict(a=0.01, b=0.02, p=1e3, ramp=30, hold=30)


def thick_cylinder(nr, nt):
    """A tube a = 10 mm, b = 20 mm in nr x nt x 1 cells (length one radial cell), u_z = 0 at every node (plane
    strain), an inner pressure p ramped smoothly over 30 transits of b and held for 30, damped at a = 0.5 pi c/b.
    Returns the result, the mesh and the elements' centroid radii and angles."""
    from explicit_self_contact_cases import tube_mesh
    q = CYLINDER
    a, b = q["a"], q["b"]
    mesh = tube_mesh(ro=b, wall=b - a, length=(b - a)/nr, nr=nr, nt=nt, nz=1)
    x = mesh.nodes
    c = wave_speed()
    transit = b/c
    ramp, end = q["ramp"]*transit, (q["ramp"] + q["hold"])*transit

    def traction(points, t):
        s = min(t/ramp, 1.0)
        radial = points.copy()
        radial[:, 2] = 0.0
        radial /= np.linalg.norm(radial, axis=1)[:, None]
        return q["p"]*np.sin(0.5*np.pi*s)**2*radial
    pd = {(int(k), 2): 0.0 for k in range(mesh.num_nodes)}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                          time=np.linspace(0.0, end, 31), prescribed_displacement=pd,
                                          traction={"inner": traction}, stress_output=True,
                                          mass_proportional_damping_coefficient=0.5*np.pi*c/b)
    centre = x[mesh.tets].mean(axis=1)
    return r, mesh, np.hypot(centre[:, 0], centre[:, 1]), np.arctan2(centre[:, 1], centre[:, 0])


def lame(r):
    """sigma_rr and sigma_tt of the thick cylinder under inner pressure p: A -+ B/r^2."""
    q = CYLINDER
    a, b, p = q["a"], q["b"], q["p"]
    A = p*a*a/(b*b - a*a)
    B = p*a*a*b*b/(b*b - a*a)
    return A - B/r**2, A + B/r**2


def polar(voigt_rows, theta):
    """sigma_rr and sigma_tt of stresses (T, 6) at angles theta."""
    c, s = np.cos(theta), np.sin(theta)
    xx, yy, xy = voigt_rows[:, 0], voigt_rows[:, 1], voigt_rows[:, 5]
    return c*c*xx + s*s*yy + 2*s*c*xy, s*s*xx + c*c*yy - 2*s*c*xy


def cylinder_errors(nr, nt):
    """rms over the elements of (sigma - Lame at the centroid radius)/p for rr and tt, element and nodal-average
    values, and the kinetic over strain energy at the end."""
    r, mesh, radius, theta = thick_cylinder(nr, nt)
    srr, stt = polar(r.cauchy_stress[-1], theta)
    err, ett = lame(radius)
    p = CYLINDER["p"]
    nodal = ed.nodal_average(mesh, r.cauchy_stress[-1])
    xn = mesh.nodes
    rn, tn = np.hypot(xn[:, 0], xn[:, 1]), np.arctan2(xn[:, 1], xn[:, 0])
    nrr, ntt = polar(nodal, tn)
    lrr, ltt = lame(rn)
    rms = lambda d: float(np.sqrt(np.mean(d*d)))/p
    # the review's band: centroids within 1.5 a +- 0.25 a (the registered 0.1 a is empty on the coarsest mesh)
    band = np.abs(radius - 1.5*CYLINDER["a"]) <= 0.25*CYLINDER["a"]
    return dict(rr=rms(srr - err), tt=rms(stt - ett), nodal_rr=rms(nrr - lrr), nodal_tt=rms(ntt - ltt),
                band=int(band.sum()), band_rr=rms((srr - err)[band]), band_tt=rms((stt - ett)[band]),
                rest=float(r.kinetic_energy[-1]/r.strain_energy[-1]), steps=r.step_count)


# -- ST4: objectivity -------------------------------------------------------------------------------------------------

Q = rotation(40, [1, 2, 3])


def cubes(rotated, end=3e-3):
    """D3's two cubes meeting off-centre with a spin (pair contact, frictionless), as given or rotated by Q."""
    from explicit_pair_contact_cases import join
    a, b = box_mesh(0.1, 0.1, 0.1, 3, 3, 3), box_mesh(0.1, 0.1, 0.1, 4, 4, 4)
    mesh, (_, ob) = join((a, (0, 0, 0), "a"), (b, (0.1 + 1e-4, 0.03, 0.02), "b"))
    x = mesh.nodes
    v0 = np.zeros_like(x)
    v0[:ob, 0], v0[ob:, 0] = 1.0, -1.0
    centre = x[ob:].mean(axis=0)
    v0[ob:, 0] += -20.0*(x[ob:, 1] - centre[1])
    v0[ob:, 1] += 20.0*(x[ob:, 0] - centre[0])
    if rotated:
        mesh = Mesh3D(x @ Q.T, mesh.tets, tagged_faces=mesh.tagged_faces)
        v0 = v0 @ Q.T
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=1e7, poisson_ratio=0.3, mass_density=1000.0,
                                             time=np.linspace(0.0, end, 31), initial_velocity=v0,
                                             contact={("a_x1", "b_x0"): ed.SurfacePair3D()}, stress_output=True)


def taylor(rotated, end=2e-5):
    """P5's copper bar at R0/h = 4 against a rigid wall, plastic, the first 20 us, as given or rotated by Q."""
    mesh = box_mesh(3.2e-3, 3.2e-3, 32.4e-3, 2, 2, 10)
    x = mesh.nodes + [0.0, 0.0, 1e-9]
    v0 = np.zeros_like(x)
    v0[:, 2] = -227.0
    normal = np.array([0.0, 0.0, 1.0])
    if rotated:
        x, v0, normal = x @ Q.T, v0 @ Q.T, Q @ normal
    mesh = Mesh3D(x, mesh.tets, tagged_faces=mesh.tagged_faces)
    law = ed.J2Plasticity(yield_stress=400e6, hardening=xp.LinearHardening(isotropic_hardening_modulus=100e6))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=117e9, poisson_ratio=0.35, mass_density=8930.0,
                                             time=np.linspace(0.0, end, 21), model=law, initial_velocity=v0,
                                             contact={"z0": ed.RigidPlane3D([0.0, 0.0, 0.0], normal)},
                                             stress_output=True)


def objectivity(given, rotated):
    """Per output: the largest |sigma' - Q sigma Q^T| and |vm' - vm| over the run's largest stress."""
    scale = float(np.max(np.abs(given.cauchy_stress)))
    out = []
    for s in range(len(given.time)):
        a = np.array([tensor(v) for v in given.cauchy_stress[s]])
        b = np.array([tensor(v) for v in rotated.cauchy_stress[s]])
        turned = np.einsum("ij,tjk,lk->til", Q, a, Q)
        out.append((float(np.max(np.abs(b - turned)))/scale,
                    float(np.max(np.abs(rotated.von_mises_stress[s] - given.von_mises_stress[s])))/scale))
    return np.array(out)


# -- ST6: the history beside the snapshots ----------------------------------------------------------------------------

def c1_history(n=160, outputs=10):
    """The C1 bar (steel, nu = 0, the pulse V0 sin^4 on x = 0) with a stress point at mid-bar and only 10 outputs
    over 1.8 L/c. Returns the result and the d'Alembert peak rho c V0."""
    import explicit_dynamics_cases as dc
    mesh = dc.bar_mesh(n)
    tau = 0.5*dc.L_BAR/dc.C_BAR
    f = dc.pulse(tau)
    x = mesh.nodes[:, 0]
    x0 = np.flatnonzero(np.isclose(x, 0.0))
    pv = {(int(k), 0): f for k in x0}
    pv.update({(int(k), c): 0.0 for k in x0 for c in (1, 2)})
    point = [[0.5*dc.L_BAR + 0.3*dc.L_BAR/n, 0.3*dc.W_BAR, 0.4*dc.W_BAR]]
    r = ed.solve_explicit_dynamics_3d(mesh, youngs_modulus=dc.E_STEEL, poisson_ratio=0.0, mass_density=dc.RHO_STEEL,
                                      time=np.linspace(0.0, 1.8*dc.L_BAR/dc.C_BAR, outputs), prescribed_velocity=pv,
                                      stress_output=True, stress_points=point)
    return r, dc.RHO_STEEL*dc.C_BAR*dc.V0


def plastic_bar(**extra):
    """The resume test's copper bar against a rigid wall (plastic flow and contact), with stress output and two
    stress points; output intervals of unlike lengths, so that some outputs fall between steps."""
    mesh = box_mesh(3.2e-3, 3.2e-3, 32.4e-3, 2, 2, 10)
    mesh.nodes[:, 2] += 1e-9
    v0 = np.zeros((mesh.num_nodes, 3))
    v0[:, 2] = -227.0
    law = ed.J2Plasticity(yield_stress=400e6, hardening=xp.LinearHardening(isotropic_hardening_modulus=100e6))
    return ed._solve(mesh, youngs_modulus=117e9, poisson_ratio=0.35, mass_density=8930.0,
                     time=np.array([0.0, 1.0, 2.3, 3.1, 4.75, 6.2, 8.0])*1e-6, model=law, initial_velocity=v0,
                     contact={"z0": ed.RigidPlane3D([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])}, stress_output=True,
                     stress_points=[[1e-3, 1e-3, 1e-3], [2e-3, 1e-3, 20e-3]], **extra)


def crushed(**extra):
    """A cube of 2^3 cells held on x = 0 and thrown at it at 30 m/s (soft): rollbacks, then an inverted element ends
    the run. With stress output and a stress point; the step times the integrator tried are collected."""
    mesh = box_mesh(0.005, 0.005, 0.005, 2, 2, 2)
    held = np.flatnonzero(np.isclose(mesh.nodes[:, 0], 0.0))
    v = np.zeros((mesh.num_nodes, 3))
    v[:, 0] = -30.0
    v[held] = 0.0
    tried = []
    try:
        ed._solve(mesh, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO, time=np.linspace(0.0, 2e-3, 11),
                  initial_velocity=v, prescribed_displacement={(int(k), j): 0.0 for k in held for j in range(3)},
                  stress_output=True, stress_points=[[0.004, 0.002, 0.003]],
                  _hook=lambda t, u, w: tried.append(float(t)), **extra)
    except ed.ExplicitDynamicsError as exc:
        return exc, tried
    return None, tried
