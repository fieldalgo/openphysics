# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Natural frequencies about an electrostatically loaded state: the registered gates F1 to F13.

References: the closed equation of a column with spread mass, the Euler-Bernoulli beam with stretching linearized about its
static state (Chebyshev collocation; its ratios are stored below), scikit-fem on the same mesh, and the 3D solver.
"""
import numpy as np
import pytest
from scipy.optimize import brentq, minimize_scalar

import galerkin.electrostatic_actuation as actuation
from electrostatic_actuation_cases import beside, cantilever, clamped_beam, column, graded_beam, tensor
from galerkin._actuation_vibration import RefinedSolve, Vibration
from galerkin.electrostatic_actuation import PullInError, electrostatic_actuation_path_2d
from galerkin.electrostatic_actuation import solve_electrostatic_actuation_modes_2d as solve
from galerkin.mesh import Mesh

E, NU, RHO = 169e9, 0.3, 2330.0
SLOW = pytest.mark.slow
LEVELS = (0.25, 0.5, 0.75, 0.9, 0.99, 0.999)                       # voltage over pull-in
#: (f/f0)^2 of the clamped beam equation at LEVELS, by gap over thickness
BEAM = {1/3: (0.981766, 0.919848, 0.778061, 0.583778, 0.232238, 0.079704),
        2.0: (0.972957, 0.917239, 0.921789, 0.929883, 0.527760, 0.200472)}


def model_of(case, **options):
    m, conditions = case
    return m, dict(youngs_modulus=E, poisson_ratio=NU, **{**conditions, **options})


def beam_volts(beta, h, g, scale=1.0, modulus=E):
    """The voltage of a beam equation's load beta = eps0 V^2 L^4 / (2 E' I g^3), all lengths over L."""
    return scale*np.sqrt(beta*2*modulus/(1 - NU**2)*h**3/12*g**3/actuation.epsilon_0)


def pull_in(m, kw, travel):
    return electrostatic_actuation_path_2d(m, maximum_travel=travel, **kw).pull_in_electric_potential


def column_equation(r, v):
    """omega^2 rho H^2/E of the column's first mode at v = V over the maximum, r = g/H: A k cot(k H) = 2 p/d."""
    M = (1 - NU)/((1 + NU)*(1 - 2*NU))
    pressure = lambda x: (1 + r*x)*M*((1 + r*x)**2 - 1)/2                       # noqa: E731
    squared = lambda x: (1 - x)**2*pressure(x)                                 # noqa: E731
    top = minimize_scalar(lambda x: -squared(x), bounds=(0.05, 0.9), method="bounded", options={"xatol": 1e-13}).x
    x = brentq(lambda x: squared(x) - v*v*squared(top), 0, top, xtol=1e-16)
    A = M*(3*(1 + r*x)**2 - 1)/2
    q = brentq(lambda q: q*np.cos(q) - 2*pressure(x)/(r*(1 - x))/A*np.sin(q), 1e-9, np.pi/2 + 1e-9, xtol=1e-15)
    return A*q*q


@pytest.mark.parametrize("r, cells", [(0.1, (2, 4)), pytest.param(0.01, (2, 4, 8), marks=SLOW),
                                      pytest.param(0.1, (2, 4, 8), marks=SLOW)])
def test_f1_column_against_its_equation(r, cells):
    levels = LEVELS if cells[-1] == 8 else (0.5, 0.9, 0.999)
    exact = np.array([column_equation(r, v) for v in (0.0, *levels)])
    errors = []
    for n in cells:
        m, kw = model_of(column(1e-6/r, 1e-6, width=2e-6, n=n))
        top = pull_in(m, kw, 0.5)
        s = solve(m, mass_density=RHO, electric_potential=[v*top for v in levels], **kw)
        f = np.append(s.unbiased_frequency, s.frequency[:, 0])
        errors.append(np.abs((2*np.pi*f)**2*RHO*(1e-6/r)**2/E/exact - 1))
    print("F1", r, [np.round(np.log10(e), 1).tolist() for e in errors])
    assert np.max(errors[-1]) <= (5e-6 if cells[-1] == 8 else 5e-5)
    for coarse, fine in zip(errors, errors[1:]):
        assert np.all((np.log2(coarse/fine) >= 3.5) | (fine < 1e-6))


def test_f2_static_stiffness_of_the_face_is_that_of_a_plate_on_a_spring():
    m, kw = model_of(column(1e-2, 1e-6, width=1e-6, n=2))
    top = pull_in(m, kw, 0.5)
    model = actuation._Model(m, relative_permittivity=1.0, solid_region="solid", gap_region="gap", mesh_stiffness="area", **kw)
    states, _ = actuation._stable_states(model, np.array([1e-3, 0.5, 0.9, 0.99])*top, 0.05)
    stiffness = []
    for s in states:
        interior, S = model.condensed(model.tangent(s.z, s.beta)[0])
        up = (model.free[model.surface_free] >= model.n).astype(float)
        stiffness.append(up @ S @ up)                              # the face moves as one, whatever lies above follows
    for s, k in zip(states, stiffness):
        x = np.max(model.travel_of(s.z))
        print("F2", x, k/stiffness[0], 1 - 2*x/(1 - x))
        assert k/stiffness[0] == pytest.approx(1 - 2*x/(1 - x), abs=1e-3)


def check_beam(ratio, slenderness, tolerance, levels=6, level=1, travel=0.48):
    m, kw = model_of(graded_beam(slenderness, slenderness*ratio, level, scale=1e-4))
    top = pull_in(m, kw, travel)
    s = solve(m, mass_density=RHO, electric_potential=[v*top for v in LEVELS[:levels]], mode_count=3, **kw)
    found = (s.frequency[:, 0]/s.unbiased_frequency[0])**2
    print("F3", ratio, slenderness, (found/np.array(BEAM[ratio][:levels]) - 1).round(6), s.unresolved_fraction.max())
    assert np.max(np.abs(found/np.array(BEAM[ratio][:levels]) - 1)) <= tolerance
    assert np.max(s.unresolved_fraction) < 0.1
    return found


@SLOW
@pytest.mark.parametrize("slenderness", [1/20, 1/40, 1/80])
def test_f3_clamped_beam_shifts_as_the_beam_equation(slenderness):
    check_beam(1/3, slenderness, 1e-3)


@SLOW
def test_f3b_stretching_raises_the_frequency_again():
    found = check_beam(2.0, 1/80, 1e-2, levels=4, travel=0.7)
    assert found[3] > found[2] > found[1]


@pytest.mark.parametrize("case", [graded_beam, cantilever])
def test_f4a_without_voltage_against_scikit_fem_on_the_same_mesh(case):
    fem = pytest.importorskip("skfem")
    from skfem.models.elasticity import lame_parameters, linear_elasticity
    from scipy.sparse.linalg import eigsh
    m, kw = model_of(case(0.05, 0.05/3, 1))
    s = solve(m, mass_density=RHO, electric_potential=0.0, mode_count=3, **kw)
    solid = np.asarray(m.triangles)[np.asarray(m.regions) == 0]
    used, t = np.unique(solid, return_inverse=True)
    # the same doubles as in the solve: from the corner, over the mesh's size (its rounding alone moves a cantilever by 1e-9)
    nodes = np.asarray(m.nodes)
    size = np.max(np.ptp(nodes, axis=0))
    mesh = fem.MeshTri(((nodes - nodes.min(axis=0))/size)[used].T, t.reshape(-1, 3).T)
    basis = fem.Basis(mesh, fem.ElementVector(fem.ElementTriP2()), intorder=4)
    K = linear_elasticity(*lame_parameters(E, NU)).assemble(basis)
    M = fem.BilinearForm(lambda u, v, w: RHO*size**2*(u[0]*v[0] + u[1]*v[1])).assemble(basis)
    x = basis.doflocs[0]
    held = np.flatnonzero((x < 1e-9) | ((x > 1 - 1e-9) & (case is graded_beam)))
    free = np.setdiff1d(np.arange(basis.N), held)
    values = np.sort(eigsh(K[free][:, free].tocsc(), k=3, M=M[free][:, free].tocsc(), sigma=0.0, tol=0)[0])
    print("F4a", s.unbiased_frequency/(np.sqrt(values)/(2*np.pi)) - 1)
    assert s.unbiased_frequency == pytest.approx(np.sqrt(values)/(2*np.pi), rel=1e-9)
    assert s.frequency[0] == pytest.approx(s.unbiased_frequency, rel=1e-9)


@SLOW
@pytest.mark.parametrize("case, travel", [(graded_beam, 0.48), (cantilever, 0.6)])
def test_f5_f6_the_frequency_vanishes_at_pull_in(case, travel):
    m, kw = model_of(case(0.05, 0.05/3, 1))
    model = actuation._Model(m, relative_permittivity=1.0, solid_region="solid", gap_region="gap", mesh_stiffness="area",
                             **{"sliding_boundary": (), **kw})
    states, k, _, _ = actuation._trace(model, stop_beta=None, stop_travel=travel, targets=[], step=0.05)
    top = np.sqrt(states[k].beta*E/actuation.epsilon_0)*model.L
    K = model.tangent(states[k].z, states[k].beta)[0]
    problem = Vibration(model)
    # one step of inverse iteration at the singular state: the Rayleigh quotient of the critical mode
    start = problem.modes(states[k - 1].z, states[k - 1].beta, 1)[1][:, 0]
    f = np.zeros(len(model.free))
    f[problem.solid] = problem.mass @ start
    x = model.factor(K).solve(f)
    at_top = (x @ (K @ x))/(x @ (problem.on_free @ x))
    first = problem.modes(model.start, 0.0, 1)[0][0]
    s = solve(m, mass_density=RHO, electric_potential=[0.999*top, 0.9999*top], **kw)
    a, b = s.frequency[:, 0]**4
    zero = 0.9999*top + b*0.0009*top/(a - b)
    print("F5", at_top/first, "F6", zero/top - 1)
    assert abs(at_top/first) <= 1e-5 and zero == pytest.approx(top, rel=1e-5)


def test_f10_the_tangent_holds_the_derivative_of_the_electric_force():
    m, kw = model_of(cantilever(0.05, 0.05/3, 1))
    model = actuation._Model(m, relative_permittivity=1.0, solid_region="solid", gap_region="gap", mesh_stiffness="area",
                             **{"sliding_boundary": (), **kw})
    (state,), _ = actuation._stable_states(model, np.array([0.9*beam_volts(1.6808, 0.05, 0.05/3)]), 0.05)
    solid = model.solid_free
    rest = np.setdiff1d(np.arange(len(model.free)), solid)

    def force(shift):
        """The force on the solid's free unknowns with the field solved and the gap extended again."""
        z = state.z.copy()
        z[model.free[solid]] += shift
        for _ in range(4):                                         # with the factor of the undisplaced state
            z[model.free[rest]] -= inner.solve(model.residual(z, state.beta)[model.free][rest])
        return model.residual(z, state.beta)[model.free][solid]
    K = model.tangent(state.z, state.beta)[0].tocsc()
    inner = model.factor(K[rest][:, rest])
    Kc = K[solid][:, solid].toarray() - K[solid][:, rest] @ inner.solve(K[rest][:, solid].toarray())
    v = np.random.default_rng(5).standard_normal(len(solid))
    h = 1e-7*model.gap
    difference = (force(h*v) - force(-h*v))/(2*h)
    error = np.linalg.norm(Kc @ v - difference)/np.linalg.norm(difference)
    electric = model.solid.matrix(actuation._derivative(model.stress, model._kinematics(state.z)[0]), model.size).tocsr()
    electric = Kc - electric[model.free[solid]][:, model.free[solid]].toarray()
    problem = Vibration(model)
    values, vectors, _ = problem.modes(state.z, state.beta, 1)
    smooth = vectors[:, 0]
    small = 1e-4*model.gap/np.max(np.abs(smooth))
    lifted = (force(small*smooth) - force(-small*smooth))/(2*small)
    share = np.linalg.norm(electric @ smooth)/np.linalg.norm(Kc @ smooth)
    print("F10", error, np.linalg.norm(problem.mass @ smooth*values[0] - lifted)/np.linalg.norm(electric @ smooth), share)
    assert error <= 1e-6 and np.max(np.abs(Kc - Kc.T)) <= 1e-10*np.max(np.abs(Kc))
    # the restoring force of the returned mode, its electric part included, is its inertia
    assert np.linalg.norm(problem.mass @ smooth*values[0] - lifted) <= 1e-3*np.linalg.norm(electric @ smooth)


def test_f7_f8_eigenpairs_and_units():
    seen = []
    for scale, modulus, density in ((1.0, E, RHO), (1e-9, 1.0, 1e3), (1e3, 1e12, 1.0)):
        m, conditions = graded_beam(0.05, 0.05/3, 1, scale=scale)
        kw = dict(youngs_modulus=modulus, poisson_ratio=NU, **conditions)
        volts = 0.8*beam_volts(70.99, 0.05, 0.05/3, scale, modulus)
        s = solve(m, mass_density=density, electric_potential=volts, mode_count=3, **kw)
        seen.append(np.append(s.frequency, s.unbiased_frequency)*scale*np.sqrt(density/modulus))
        model = actuation._Model(m, relative_permittivity=1.0, solid_region="solid", gap_region="gap", mesh_stiffness="area",
                                 **{"sliding_boundary": (), **kw})
        mass = Vibration(model).mass*density*model.L**2
        flat = np.moveaxis(s.mode_shapes[0], 2, 1).reshape(3, -1)[:, model.free[model.solid_free]]
        assert flat @ (mass @ flat.T) == pytest.approx(np.eye(3), abs=1e-9)
        assert np.max(s.relative_residual) <= 1e-6
    assert seen[1] == pytest.approx(seen[0], rel=1e-9) and seen[2] == pytest.approx(seen[0], rel=1e-9)


def test_f11_a_fixed_charge_is_refused_by_name_and_a_voltage_above_pull_in_as_before():
    m, kw = model_of(column(1e-2, 1e-6, width=1e-6))
    with pytest.raises(ValueError, match="'fixed_charge' is not computed: at a fixed charge"):
        solve(m, mass_density=RHO, electric_potential=0.0, electrical_condition="fixed_charge", **kw)
    with pytest.raises(PullInError, match="above the pull-in voltage"):
        solve(m, mass_density=RHO, electric_potential=1.001*pull_in(m, kw, 0.5), **kw)


def uneven_layer():
    """A layer as thick as its gap on a mesh with moved nodes: single elements give way at 0.822 of the voltage maximum."""
    m, conditions = column(1e-3, 1e-3, width=2e-3, n=6)
    x = np.asarray(m.nodes)/1e-3
    move = np.random.default_rng(1).uniform(-0.05, 0.05, x.shape)*[2, 1]
    move[(x[:, 0] < 1e-6) | (x[:, 0] > 2 - 1e-6)] = 0.0
    move[(np.abs(x[:, 1]) < 1e-6) | (np.abs(x[:, 1]) > 1 - 1e-6), 1] = 0.0
    return Mesh((x + move)*1e-3, m.triangles, m.boundary, m.boundary_edges, m.regions, m.region_names), conditions


@pytest.mark.filterwarnings("ignore:the solid loses its stability")
def test_f12_motions_of_single_elements_are_reported_and_refused_past_the_limit_of_the_mesh():
    m, kw = model_of(uneven_layer())
    p = electrostatic_actuation_path_2d(m, maximum_travel=0.3, **kw)
    on_mesh, limit = p.mesh_stability_limit_electric_potential, p.stability_limit_electric_potential
    with pytest.warns(RuntimeWarning, match="moves single elements of the surface"):
        s = solve(m, mass_density=RHO, electric_potential=[0.3*on_mesh, 0.999*on_mesh], **kw)
    print("F12", s.unresolved_fraction.ravel())
    assert s.unresolved_fraction[1, 0] > 0.1 > s.unresolved_fraction[0, 0]
    with pytest.raises(ValueError, match="already unstable to motions of single elements"):
        solve(m, mass_density=RHO, electric_potential=0.5*(on_mesh + limit), **kw)


def test_f13_no_copy_of_a_repeated_frequency_is_missed():
    m, kw = model_of(beside(clamped_beam(0.05, 0.05/3, 24), clamped_beam(0.05, 0.05/3, 24)))
    s = solve(m, mass_density=RHO, electric_potential=0.0, mode_count=5, **kw)
    f = s.unbiased_frequency
    assert f[[0, 2]] == pytest.approx(f[[1, 3]], rel=1e-8) and np.all(np.diff(f[[0, 2, 4]]) > 0.1*f[0])


@SLOW
def test_f4b_without_voltage_against_the_3d_solver():
    """A slice of the beam, held along its depth, on ever finer linear tetrahedra."""
    from galerkin.mesh3d import box_mesh
    from galerkin.structural_modes3d import solve_structural_modes_3d
    m, kw = model_of(graded_beam(0.1, 0.05, 2))
    flat = solve(m, mass_density=RHO, electric_potential=0.0, **kw).unbiased_frequency[0]
    errors = []
    for n in (4, 8, 16):
        block = box_mesh(1.0, 0.1, 0.1/n, 10*n, n, 1)
        held = {(int(i), k): 0.0 for face in ("x0", "x1") for i in np.unique(block.boundary[face]) for k in (0, 1)}
        slice_ = {(i, 2): 0.0 for i in range(block.num_nodes)}
        f = solve_structural_modes_3d(block, youngs_modulus=E, poisson_ratio=NU, mass_density=RHO,
                                      prescribed_displacement={**slice_, **held}).frequency[0]
        errors.append(f/flat - 1)
    print("F4b", errors)
    assert errors[0] > errors[1] > errors[2] > 0 and errors[2] <= 0.02


def slender_cantilever(ratio):
    """A cantilever of length 1 and thickness 1/ratio over a gap as wide, two elements through the thickness."""
    h = 1/ratio
    m = tensor(np.linspace(0, 1, 61), np.concatenate([np.linspace(-h, 0, 3), np.linspace(0, h, 3)[1:]]),
               lambda x, y: (y < 0).astype(int), {"clamp": (lambda x, y: x < 1e-9, True),
                                                  "ground": (lambda x, y: y < -h*(1 - 1e-6), False)})
    return m, dict(ground=m.boundary["ground"], prescribed_displacement={"clamp": (0, 0)})


@pytest.mark.parametrize("ratio, fraction", [(400, 0.0), pytest.param(200, 0.5, marks=SLOW), pytest.param(400, 0.5, marks=SLOW)])
def test_slender_cantilevers_are_solved_to_the_residual(ratio, fraction):
    """Independent review: refused at 200 thicknesses under voltage and at 400 without any, by rounding alone."""
    m, kw = model_of(slender_cantilever(ratio))
    s = solve(m, mass_density=RHO, electric_potential=fraction*beam_volts(1.6808, 1/ratio, 1/ratio), mode_count=3, **kw)
    beam = 2*np.pi*s.unbiased_frequency*np.sqrt(12*RHO*(1 - NU**2)/E)*ratio
    print("slender", ratio, fraction, s.relative_residual, beam)
    assert np.max(s.relative_residual) <= 1e-6
    assert beam == pytest.approx([3.51602, 22.0345, 61.6972], rel=3e-3)              # Euler-Bernoulli; the clamp is wider here
    assert (s.frequency[0, 0] < s.unbiased_frequency[0]) == (fraction > 0)


def test_the_residual_of_a_solve_is_computed_in_twice_the_precision():
    from fractions import Fraction
    import scipy.sparse as sp
    rng = np.random.default_rng(2)
    A = rng.standard_normal((6, 6))*10.0**rng.integers(-6, 7, (6, 6))
    A[1, 2] = A[4, 0] = 0.0
    x = rng.standard_normal(6)
    f = A @ x                                                                 # so the residual is nothing but rounding
    exact = np.array([float(Fraction(f[i]) - sum(Fraction(A[i, k])*Fraction(x[k]) for k in range(6))) for i in range(6)])
    assert RefinedSolve(sp.csr_matrix(A), None).residual(f, x) == pytest.approx(exact, rel=1e-9, abs=1e-25)


def test_modes_of_a_small_beam_beside_a_big_one_are_not_called_errors_of_the_mesh(recwarn):
    """Independent review: the big beam's elements called the small beam's first bending unresolved (fraction 1)."""
    m, kw = model_of(beside(clamped_beam(0.3, 0.1, 8), clamped_beam(0.001, 0.001, 24, L=0.1)))
    s = solve(m, mass_density=RHO, electric_potential=0.0, mode_count=3, **kw)
    assert np.max(s.unresolved_fraction) < 1e-3 and not [w for w in recwarn if "single elements" in str(w.message)]
