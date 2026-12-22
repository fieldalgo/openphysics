# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""V7 of the 2D reacting-species verification: manufactured solutions in space and in time.

Three species on the unit square, x-layers at x = 0.5 (region-wise D_B), constant anisotropic D_A, a
non-solenoidal velocity callback, A + B <=> C with an Arrhenius forward rate at a nodal temperature, and each
boundary type on its own side: prescribed (left; the exact flux there in the temporal case, whose fields change
in time), mass transfer plus a flux (right), flux (bottom), surface reaction plus a flux (top). Sources and fluxes come from SymPy's derivatives of the exact fields. c_B's
x-derivatives up to third order vanish at the interface, so its flux and its source are continuous there.
"""
import numpy as np
import pytest
import sympy

from galerkin import species_transport as st
from galerkin.electrochemistry import MOLAR_GAS_CONSTANT
from galerkin.mesh import layered_rectangle_mesh
from species_transport_cases import h1_error, l2_error, orders

x, y, t = sympy.symbols("x y t", real=True)
DA = sympy.Matrix([[0.1, 0.02], [0.02, 0.06]])
DB = {"left": 0.05, "right": 0.08}
DC = 0.07
U = sympy.Matrix([0.3 + 0.2 * y, 0.1 * x + 0.05 * y ** 2])               # div u = 0.1 y
T_EXACT = 300 + 40 * x * y
KF = (4.46, 2000.0)                                                      # pre-exponential, activation energy
KR = 0.5
KM, CB = 0.5, 1.5                                                        # right: mass transfer of A
KS = 0.3                                                                 # top: C -> A on the surface
OMEGA = 2 * np.pi


def _fields(time_factor):
    f = time_factor
    return {"A": (1 + 0.5 * sympy.sin(sympy.pi * x) * sympy.cos(sympy.pi * y / 2) + 0.2 * x) * f,
            "B": (1 + (x - sympy.Rational(1, 2)) ** 4 * (0.3 + 0.2 * sympy.sin(sympy.pi * y))) * f,
            "C": (0.5 + 0.25 * sympy.sin(sympy.pi * x + sympy.pi * y)) * f}


def _setup(transient):
    factor = 1 + sympy.sin(OMEGA * t) / 2 if transient else sympy.Integer(1)
    c = _fields(factor)
    kf = KF[0] * sympy.exp(-KF[1] / (MOLAR_GAS_CONSTANT * T_EXACT))
    rate = kf * c["A"] * c["B"] - KR * c["C"]
    R = {"A": -rate, "B": -rate, "C": rate}
    grad = {n: sympy.Matrix([sympy.diff(v, x), sympy.diff(v, y)]) for n, v in c.items()}
    lam = lambda e: sympy.lambdify((x, y, t), e, "numpy")                # noqa: E731

    def tensor(name, side):
        if name == "A":
            return DA
        if name == "B":
            return sympy.eye(2) * DB[side]
        return sympy.eye(2) * DC
    source = {}
    for n in c:
        pieces = {}
        for side in ("left", "right"):
            D = tensor(n, side)
            flux = D * grad[n]
            div = sympy.diff(flux[0], x) + sympy.diff(flux[1], y)
            pieces[side] = lam(sympy.diff(c[n], t) + (U.T * grad[n])[0] - div - R[n])
        source[n] = pieces
    exact = {n: lam(v) for n, v in c.items()}
    gradients = {n: (lam(g[0]), lam(g[1])) for n, g in grad.items()}
    outward = {"right": (1, 0), "bottom": (0, -1), "top": (0, 1)}

    def diffusive(n, side, region):
        D = tensor(n, region)
        g = D * grad[n]
        nx_, ny_ = outward[side]
        return lam(g[0] * nx_ + g[1] * ny_)                              # inward diffusive flux = D grad c . n_out
    srate = KS * c["C"]
    fluxes = {
        "right": {"A": lam((DA * grad["A"])[0] - KM * (CB - c["A"])), "B": diffusive("B", "right", "right"),
                  "C": diffusive("C", "right", "right")},
        "bottom": {n: None for n in c},
        "top": {"A": lam((DA * grad["A"])[1] - srate), "B": None, "C": lam(DC * grad["C"][1] + srate)},
    }
    return c, exact, gradients, source, fluxes, lam


def _callbacks(exact, gradients, source, fluxes, lam, transient):
    def at(points, time, f):
        return f(points[..., 0], points[..., 1], 0.0 if time is None else time) + 0 * points[..., 0]

    def src(n):
        return lambda points, time: np.where(points[..., 0] < 0.5, at(points, time, source[n]["left"]),
                                             at(points, time, source[n]["right"]))

    def bottom(n):
        D = {"A": np.array([[0.1, 0.02], [0.02, 0.06]]), "C": DC * np.eye(2)}

        def flux(points, time):
            gx, gy = (at(points, time, g) for g in gradients[n])
            if n == "B":
                Dn = np.where(points[..., 0] < 0.5, DB["left"], DB["right"])
                return -(Dn * gy)
            d = D[n]
            return -(d[1, 0] * gx + d[1, 1] * gy)
        return flux

    def top_b(points, time):
        gx, gy = (at(points, time, g) for g in gradients["B"])
        return np.where(points[..., 0] < 0.5, DB["left"], DB["right"]) * gy

    def left(n):
        D = {"A": np.array([[0.1, 0.02], [0.02, 0.06]]), "B": DB["left"] * np.eye(2), "C": DC * np.eye(2)}[n]

        def f(points, time):
            gx, gy = (at(points, time, g) for g in gradients[n])
            return -(D[0, 0] * gx + D[0, 1] * gy)                       # outward normal (-1, 0)
        return f

    flux = {"left": {n: left(n) for n in "ABC"}, "right": {n: (lambda f: lambda p, time: at(p, time, f))(fluxes["right"][n]) for n in "ABC"},
            "bottom": {n: bottom(n) for n in "ABC"},
            "top": {"A": (lambda f: lambda p, time: at(p, time, f))(fluxes["top"]["A"]), "B": top_b,
                    "C": (lambda f: lambda p, time: at(p, time, f))(fluxes["top"]["C"])}}
    return {n: src(n) for n in "ABC"}, flux


def _problem(nx, transient):
    mesh = layered_rectangle_mesh([0.5, 1.0], 1.0, [nx // 2, nx // 2], nx, region_names=["left", "right"])
    c, exact, gradients, source, fluxes, lam = _setup(transient)
    src, flux = _callbacks(exact, gradients, source, fluxes, lam, transient)
    temperature = 300 + 40 * mesh.nodes[:, 0] * mesh.nodes[:, 1]
    species = [st.DilutedSpecies(name="A", diffusion_coefficient=np.array([[0.1, 0.02], [0.02, 0.06]])),
               st.DilutedSpecies(name="B", diffusion_coefficient=dict(DB)),
               st.DilutedSpecies(name="C", diffusion_coefficient=DC)]
    reactions = [st.MassActionReaction(stoichiometry={"A": -1, "B": -1, "C": 1},
                                       forward_rate_constant=st.ArrheniusRateConstant(pre_exponential_factor=KF[0],
                                                                                      activation_energy=KF[1]),
                                       reverse_rate_constant=KR, forward_orders={"A": 1, "B": 1},
                                       reverse_orders={"C": 1})]
    surface = st.MassActionReaction(stoichiometry={"C": -1, "A": 1}, forward_rate_constant=KS, forward_orders={"C": 1})
    velocity = ((lambda X, Y, T: np.stack([0.3 + 0.2 * Y, 0.1 * X + 0.05 * Y ** 2], -1)) if transient
                else (lambda X, Y: np.stack([0.3 + 0.2 * Y, 0.1 * X + 0.05 * Y ** 2], -1)))
    kwargs = dict(species=species, reactions=reactions, temperature=temperature, advection_velocity=velocity,
                  # steady: the exact values on the left; transient: the exact inward flux there instead
                  prescribed_concentration=None if transient else {"left": {
                      n: (lambda f: lambda p: f(p[:, 0], p[:, 1], 0.0) + 0 * p[:, 0])(exact[n]) for n in "ABC"}},
                  inward_species_flux=flux if transient else {k: v for k, v in flux.items() if k != "left"},
                  mass_transfer={"right": {"A": st.MassTransfer(mass_transfer_coefficient=KM, bulk_concentration=CB)}},
                  surface_reactions={"top": [surface]}, species_source_density=src)
    return mesh, kwargs, exact, gradients


# The velocity enters through a side with a given flux (no inlet value): the warning is expected, and this case
# converges (test_natural_inflow_is_named checks the warning itself).
@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.parametrize("stabilization", ["none", "supg"])
def test_v7_manufactured_steady_orders(stabilization):
    l2 = {n: [] for n in "ABC"}
    h1 = {n: [] for n in "ABC"}
    defects = []
    for nx in (16, 32, 64, 128):
        mesh, kwargs, exact, gradients = _problem(nx, transient=False)
        result = st.solve_species_transport(mesh, stabilization=stabilization, **kwargs)
        assert result.maximum_cell_peclet_number <= 1.0
        assert result.iteration_count <= 8                                                  # V11
        for n in "ABC":
            l2[n].append(l2_error(mesh, result.concentration[n], lambda p, f=exact[n]: f(p[..., 0], p[..., 1], 0.0)))
            h1[n].append(h1_error(mesh, result.concentration[n], lambda p, g=gradients[n]: np.stack(
                [g[0](p[..., 0], p[..., 1], 0.0) + 0 * p[..., 0], g[1](p[..., 0], p[..., 1], 0.0) + 0 * p[..., 0]], -1)))
        defects.append({n: result.balance[n]["integration_by_parts_defect"] for n in "ABC"})
        for n in "ABC":
            b = result.balance[n]
            scale = max(abs(v) for v in (*b["diffusive_inflow"].values(), b["production"], b["source"],
                                         b["assembled_advection"]))
            assert abs(b["closure"]) <= 1e-10 * scale, (n, b["closure"], scale)
    print(f"\nV7 steady {stabilization}: " + "; ".join(f"{n} L2 {orders(l2[n])} H1 {orders(h1[n])}" for n in "ABC")
          + f"; defects {defects}")
    for n in "ABC":
        assert np.all((orders(l2[n])[-2:] >= 1.85) & (orders(l2[n])[-2:] <= 2.15)), (n, orders(l2[n]))
        assert np.all((orders(h1[n])[-2:] >= 0.9) & (orders(h1[n])[-2:] <= 1.1)), (n, orders(h1[n]))


# The judged temporal V7 (nx = 128, fixed TR-BDF2 steps T/8 ... T/64 against T/1024) is a study run
# (studies/species_transport_long_cases.py v7-temporal). This short case is a regression check, not the judgment:
# nx = 16 against T/256, with the registered order band (measured 2.03 and 2.08 on 2026-12-22).

@pytest.mark.filterwarnings("ignore::galerkin.species_transport.InflowWithoutInletValueWarning")
@pytest.mark.slow
def test_v7_temporal_order_regression():
    mesh, kwargs, exact, _ = _problem(16, transient=True)
    T = 0.5
    initial = {n: (lambda f: lambda p: f(p[:, 0], p[:, 1], 0.0) + 0 * p[:, 0])(exact[n]) for n in "ABC"}

    def final(steps):
        r = st.solve_species_transport(mesh, time=np.linspace(0.0, T, steps + 1), time_stepping="fixed",
                                       initial_concentration=initial, **kwargs)
        return np.concatenate([r.states[-1].concentration[n] for n in "ABC"])
    reference = final(256)
    errors = [np.linalg.norm(final(steps) - reference) for steps in (8, 16, 32, 64)]
    print(f"\nV7 temporal regression (nx = 16): errors {errors}, orders {orders(errors)}")
    assert np.all((orders(errors)[-2:] >= 1.85) & (orders(errors)[-2:] <= 2.15)), orders(errors)
