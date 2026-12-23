# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Charges of 2D electrostatic solves with permittivity ratios up to 1e6: linear, quadratic and axisymmetric.

Registered before the implementation: the layered plate within 1e-10 of its exact capacitance with the large
permittivity on either side; JAX and PyTorch within 1e-10 of NumPy, and the derivative of the capacitance to a
layer's permittivity within 1e-8 of the exact one and in agreement with a finite difference; one factorization of a
forward solve in every library; and the checks refuse a wrong solve (faults put into the linear solve). The reactions
used to come from ``K @ V``: quadratic elements refused a valid plate from a ratio of 1e3.
"""
import numpy as np
import pytest
from scipy.constants import epsilon_0

from galerkin import ElementPermittivity, Mesh, capacitance_matrix, solve_electrostatics
from galerkin.core import solve as core_solve
from galerkin.mesh import rectangle_mesh

HEIGHT = 0.6
KINDS = {"linear": {}, "quadratic": {"element_order": 2}, "axisymmetric": {"coordinate_system": "axisymmetric"},
         "axisymmetric quadratic": {"coordinate_system": "axisymmetric", "element_order": 2}}


def plate(place="layer"):
    """A 1 m wide plate capacitor (a disc of radius 1 m when axisymmetric) with a dense region "b"."""
    mesh = rectangle_mesh(1.0, HEIGHT, 8, 12)
    x, y = mesh.nodes[mesh.triangles].mean(axis=1).T
    dense = {"layer": y > HEIGHT/2, "floating block": (abs(x - 0.5) < 0.25) & (abs(y - 0.3) < 0.1),
             "column": abs(x - 0.5) < 0.25}[place]
    mesh = Mesh(mesh.nodes, mesh.triangles, mesh.boundary, mesh.boundary_edges, regions=dense.astype(int),
                region_names=["a", "b"])
    return mesh, np.unique(mesh.boundary["bottom"]), np.unique(mesh.boundary["top"])


def exact(a, b, kind):
    """Capacitance of the two layers in series: per metre, or of the disc."""
    return epsilon_0*(np.pi if "axisymmetric" in kind else 1.0)/(HEIGHT/2/a + HEIGHT/2/b)


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("ratio", [1.0, 1e3, 1e4, 1e5, 1e6])
def test_the_exact_plate_with_the_large_permittivity_on_either_side(kind, ratio):
    mesh, bottom, top = plate()
    for a, b in ((1.0, ratio), (ratio, 1.0)):
        problem = {"relative_permittivity": {"a": a, "b": b}, "ground": bottom, **KINDS[kind]}
        C = capacitance_matrix(mesh, conductors={"top": top}, **problem)[0, 0]
        solved = solve_electrostatics(mesh, conductors={"top": (top, 1.0)}, **problem)
        charge = solved.charge if "axisymmetric" in kind else solved.charge_per_depth
        assert C == pytest.approx(exact(a, b, kind), rel=1e-10, abs=0)
        assert charge["top"] == pytest.approx(exact(a, b, kind), rel=1e-10, abs=0)
        assert charge["ground"] == pytest.approx(-exact(a, b, kind), rel=1e-10, abs=0)
        # the flux density is one number in both layers, though the dense field is `ratio` times smaller
        D = -exact(a, b, kind)/(np.pi if "axisymmetric" in kind else 1.0)
        assert np.max(np.abs(solved.electric_flux_density - [0.0, D])) <= 1e-10*abs(D)


@pytest.mark.parametrize("library", ["jax", "torch"])
@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("ratio", [1.0, 1e6])
def test_live_values_and_derivatives(library, kind, ratio, monkeypatch):
    module = pytest.importorskip(library)
    mesh, bottom, top = plate()
    problem = {"conductors": {"top": top}, "ground": bottom, **KINDS[kind]}

    def capacitance(a, b):
        return capacitance_matrix(mesh, relative_permittivity={"a": a, "b": b}, **problem)[0, 0]
    made, factor = [], core_solve.splu

    def count(matrix, **options):
        made.append(matrix.shape[0])
        return factor(matrix, **options)
    for a, b in ((1.0, ratio), (ratio, 1.0)):
        plain = capacitance(a, b)
        monkeypatch.setattr(core_solve, "splu", count)
        if library == "jax":
            module.config.update("jax_enable_x64", True)
            made.clear()
            live = capacitance(module.numpy.asarray(a), module.numpy.asarray(b))
            forward = len(made)
            value, slopes = module.value_and_grad(capacitance, argnums=(0, 1))(*map(module.numpy.asarray, (a, b)))
            assert float(live) == pytest.approx(float(value), rel=1e-13, abs=0)
        else:
            inputs = [module.tensor(v, dtype=module.float64, requires_grad=True) for v in (a, b)]
            made.clear()
            value = capacitance(*inputs)
            forward = len(made)
            slopes = module.autograd.grad(value, inputs)
        assert forward == 1                                    # as before the correction, which shares the factor
        assert float(value) == pytest.approx(plain, rel=1e-10, abs=0)
        C = exact(a, b, kind)
        for slope, own, step in zip(map(float, slopes), (a, b), ((1e-4*a, 0.0), (0.0, 1e-4*b))):
            derivative = C*(HEIGHT/2/own**2)/(HEIGHT/2/a + HEIGHT/2/b)
            assert slope == pytest.approx(derivative, rel=1e-8, abs=0)
            up, down = capacitance(a + step[0], b + step[1]), capacitance(a - step[0], b - step[1])
            assert slope == pytest.approx((up - down)/(2*sum(step)), rel=2e-8, abs=1e-11*C/own)
        monkeypatch.undo()


@pytest.mark.parametrize("library", ["jax", "torch"])
def test_the_derivative_to_a_conductor_voltage_and_the_free_charge(library):
    """The energy of a solve with both, against a finite difference, with a dense floating block."""
    module = pytest.importorskip(library)
    mesh, bottom, top = plate("floating block")

    def energy(volts, density):
        solved = solve_electrostatics(mesh, relative_permittivity={"a": 1.0, "b": 1e6}, ground=bottom,
                                      conductors={"top": (top, volts)}, free_charge_density=density)
        return solved.stored_energy_per_depth
    at = (2.0, 3e-11)
    if library == "jax":
        module.config.update("jax_enable_x64", True)
        slopes = module.grad(energy, argnums=(0, 1))(*map(module.numpy.asarray, at))
    else:
        inputs = [module.tensor(v, dtype=module.float64, requires_grad=True) for v in at]
        slopes = module.autograd.grad(energy(*inputs), inputs)
    for slope, h in zip(slopes, ((1e-2, 0.0), (0.0, 1e-13))):          # the energy is quadratic: no step error
        up, down = (energy(*(v + sign*d for v, d in zip(at, h))) for sign in (1, -1))
        assert float(slope) == pytest.approx((up - down)/(2*sum(h)), rel=1e-9, abs=0)


FAULTS = ("one wrong node", "held nodes missing", "load dropped", "factor off", "factor of another permittivity")


@pytest.mark.parametrize("fault", FAULTS)
@pytest.mark.parametrize("ratio", [2.0, 1e6])
@pytest.mark.parametrize("place", ["layer", "floating block", "column"])
@pytest.mark.parametrize("order", [1, 2])
def test_the_checks_refuse_a_wrong_solve(order, place, ratio, fault, monkeypatch):
    mesh, bottom, top = plate(place)
    solve = {"relative_permittivity": {"a": 1.0, "b": ratio}, "ground": bottom, "conductors": {"top": (top, 1.0)},
             "element_order": order, "free_charge_density": 1e-9 if fault == "load dropped" else None}
    plain, matrices = core_solve.scipy_solve_dirichlet, []

    def keep(K, *args, **options):
        matrices.append(K)
        return plain(K, *args, **options)
    monkeypatch.setattr(core_solve, "scipy_solve_dirichlet", keep)
    changed = np.array([1.0, ratio])[mesh.regions]*np.random.default_rng(2).uniform(1.0, 1.02, mesh.num_triangles)
    solve_electrostatics(mesh, **{**solve, "relative_permittivity": ElementPermittivity(mesh, changed)})
    other, kept = matrices[0], {}

    def faulty(K, load, bc, **options):
        """The fault is in the first solve and in its correction alike."""
        free = np.setdiff1d(np.arange(K.shape[0]), np.concatenate([np.asarray(key) for key in bc]))
        if fault == "held nodes missing":
            bc = dict(list(bc.items())[:-3])
        if fault == "load dropped":
            load = 0*load
        if fault == "factor of another permittivity":
            K, options = other, {**options, "cache": kept}
        v = plain(K, load, bc, **options)
        if fault == "one wrong node":
            v[free[len(free)//2]] += 1e-3
        if fault == "factor off":
            v[free] *= 1.001
        return v
    monkeypatch.setattr(core_solve, "scipy_solve_dirichlet", faulty)
    with pytest.raises(ValueError, match="electrostatic solve"):
        solve_electrostatics(mesh, **solve)


@pytest.mark.parametrize("ratio", [1.0, 1e4, 1e6])
@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("dense", ["at the sphere", "floating"])
def test_an_open_boundary_beyond_a_dense_shell(dense, order, ratio):
    """A sphere held at 1 V inside a dielectric shell, open to infinity: the charge that leaves is the sphere's."""
    base = rectangle_mesh(1.0, 1.0, 12, 16)
    rho, theta = 1 + base.nodes[:, 0], np.pi*base.nodes[:, 1]
    nodes = np.column_stack([rho*np.sin(theta), rho*np.cos(theta)])
    nodes[(base.nodes[:, 1] == 0) | (base.nodes[:, 1] == 1), 0] = 0.0
    centre = base.nodes[base.triangles].mean(axis=1)[:, 0]
    shell = centre < 1/3 if dense == "at the sphere" else (centre > 1/3) & (centre < 2/3)
    mesh = Mesh(nodes, base.triangles, base.boundary, base.boundary_edges, regions=shell.astype(int),
                region_names=["a", "b"])
    sphere = np.unique(base.boundary["left"])
    problem = {"relative_permittivity": {"a": 1.0, "b": ratio}, "coordinate_system": "axisymmetric",
               "open_boundary": "right", "element_order": order}
    solved = solve_electrostatics(mesh, conductors={"sphere": (sphere, 1.0)}, **problem)
    C = capacitance_matrix(mesh, conductors={"sphere": sphere}, **problem)[0, 0]
    inner, outer = (1.0, 4/3) if dense == "at the sphere" else (4/3, 5/3)
    exact = 4*np.pi*epsilon_0/(1 - (1 - 1/ratio)*(1/inner - 1/outer))
    assert abs(solved.charge["sphere"] + solved.charge["infinity"]) <= 1e-10*C
    assert solved.charge["sphere"] == pytest.approx(C, rel=1e-10, abs=0)
    assert C == pytest.approx(exact, rel=0.02 if order == 1 else 0.01, abs=0)               # the mesh's own error


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("gap", [1e-8, 1e-9, 1e-10])
def test_a_tilted_thin_gap_is_not_refused(gap, order):
    """The charge check and the matrix's energy route integrate with the stiffness's areas. The reference is exact
    arithmetic on the mesh's own coordinates: one layer of triangles, every node held. The quadratic stiffness rounds
    its own areas, by up to 1.2e-9 here, so its charge is only held to 1e-8."""
    from fractions import Fraction
    flat = rectangle_mesh(1.0, gap, 6, 1)
    turn = np.array([[np.cos(0.3), -np.sin(0.3)], [np.sin(0.3), np.cos(0.3)]])
    mesh = Mesh(flat.nodes @ turn.T, flat.triangles, flat.boundary, flat.boundary_edges)
    top, bottom = (np.unique(mesh.boundary[name]) for name in ("top", "bottom"))
    exact = Fraction(0)
    for cell in mesh.triangles:
        (x0, y0), (x1, y1), (x2, y2) = [[Fraction(float(v)) for v in mesh.nodes[i]] for i in cell]
        b, c = (y1 - y2, y2 - y0, y0 - y1), (x2 - x1, x0 - x2, x1 - x0)
        held = [k for k in range(3) if cell[k] in top]
        exact += (sum(b[k] for k in held)**2 + sum(c[k] for k in held)**2)/(2*abs(b[0]*c[1] - b[1]*c[0]))
    exact = float(exact)*epsilon_0
    solved = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"top": (top, 1.0)}, ground=bottom,
                                  element_order=order)
    C = capacitance_matrix(mesh, relative_permittivity=1.0, conductors={"top": top}, ground=bottom, element_order=order)
    limit = 1e-12 if order == 1 else 1e-8
    assert solved.charge_per_depth["top"] == pytest.approx(exact, rel=limit, abs=0)
    assert C[0, 0] == pytest.approx(exact, rel=limit, abs=0)


@pytest.mark.parametrize("order", [1, 2])
def test_a_free_charge_far_above_the_flux_is_solved(order):
    """1e-9 V across the gap and 1 C/m^3 in it: the reactions keep the rounding of the load."""
    mesh = rectangle_mesh(1.0, 1.0, 5, 1)
    top, bottom = (np.unique(mesh.boundary[name]) for name in ("top", "bottom"))
    result = solve_electrostatics(mesh, relative_permittivity=1.0, conductors={"top": (top, 1e-9)}, ground=bottom,
                                  free_charge_density=1.0, element_order=order)
    assert result.charge_per_depth["top"] == pytest.approx(-0.5, rel=1e-12, abs=0)


@pytest.mark.parametrize("kind", KINDS)
@pytest.mark.parametrize("fault", ["flux of the held nodes", "stiffness"])
def test_the_energy_route_sees_reactions_that_keep_every_balance(kind, fault, monkeypatch):
    """0.1% on the charge of every conductor, or on the whole stiffness, passes the residual and balance checks. The
    energy of the element fields reads neither."""
    from galerkin import electrostatics
    from galerkin._potential_differences import Stiffness
    mesh, bottom, top = plate("floating block")
    problem = {"relative_permittivity": {"a": 1.0, "b": 50.0}, "conductors": {"top": top}, "ground": bottom}
    capacitance_matrix(mesh, **problem, **KINDS[kind])
    if fault == "stiffness":
        assemble = electrostatics._stiffness
        monkeypatch.setattr(electrostatics, "_stiffness",
                            lambda mesh, eps_r, *args: assemble(mesh, 1.001*eps_r, *args))
    else:
        product = Stiffness.product

        def wrong(self, parts):
            """The held rows are the ones of a net flux."""
            out = product(self, parts)
            return np.where(abs(out) > 1e-6*np.max(abs(out)), 1.001*out, out)
        monkeypatch.setattr(Stiffness, "product", wrong)
    with pytest.raises(ValueError, match="electrostatic solve failed the charge check"):
        solve_electrostatics(mesh, **{**problem, "conductors": {"top": (top, 1.0)}}, **KINDS[kind])
    monkeypatch.setattr(electrostatics, "check_charges", lambda *args: None)
    with pytest.raises(ValueError, match="energy and charge routes disagree"):
        capacitance_matrix(mesh, **problem, **KINDS[kind])


@pytest.mark.parametrize("first,second", [("eps", "eps"), ("eps", "volts"), ("volts", "eps"), ("volts", "volts"),
                                          ("density", "eps"), ("eps", "density")])
def test_a_second_derivative_is_refused_by_name_in_jax(first, second):
    """It came out as zero: the adjoint solve reads the stiffness and the solution as numbers."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    mesh, bottom, top = plate("floating block")
    at = {"eps": 3.0, "volts": 2.0, "density": 1e-11}

    def energy(**live):
        values = {**at, **live}
        return solve_electrostatics(mesh, relative_permittivity={"a": 1.0, "b": values["eps"]}, ground=bottom,
                                    conductors={"top": (top, values["volts"])},
                                    free_charge_density=values["density"]).stored_energy_per_depth
    jax.grad(lambda x: energy(**{first: x}))(at[first])
    with pytest.raises(ValueError, match="second derivatives of an electrostatic or conduction solve"):
        jax.grad(lambda y: jax.grad(lambda x: energy(**{second: y, first: x}) if first != second else energy(**{first: x}))(
            y if first == second else at[first]))(at[second])


def test_a_second_derivative_of_a_capacitance_is_refused_in_both_libraries():
    mesh, bottom, top = plate()

    def capacitance(b):
        return capacitance_matrix(mesh, relative_permittivity={"a": 1.0, "b": b}, conductors={"top": top},
                                  ground=bottom)[0, 0]
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    with pytest.raises(ValueError, match="second derivatives of an electrostatic"):
        jax.grad(jax.grad(capacitance))(3.0)
    torch = pytest.importorskip("torch")
    b = torch.tensor(3.0, dtype=torch.float64, requires_grad=True)
    with pytest.raises(RuntimeError, match="second derivatives of an electrostatic"):
        torch.autograd.grad(capacitance(b), b, create_graph=True)
