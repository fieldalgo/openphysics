# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Conduction and radiation in a grey square, assembled and solved by galerkin and with scikit-fem.

The reference shares nothing with galerkin's radiation code. scikit-fem assembles the P1 forms, and for
discrete ordinates the discontinuous ones (ElementDG of ElementTriP1, traces of both sides on the interior
facets) for every direction, with directions written here. The transfer equation is eliminated by dense
solves, so sigma T^4 -> heat is a matrix, and a dense Newton iteration gives the temperature: no GMRES and no
preconditioner. The discrete problems are the same, so the fields agree to 1e-9 (gate F1, registered).
Code-to-code evidence only: the analytical gates are in test_participating_radiation.py.
"""
import numpy as np
import pytest
from scipy.constants import Stefan_Boltzmann as SIGMA

from crosscheck import Stopwatch, emit, make_record, observable, relative_difference, require_tool
from galerkin.participating_radiation import solve_conduction_radiation
import participating_cases as cases

SAME = 1e-9
K, KAPPA, SCATTER = 4.0, 1.5, 2.5
EPS = {"left": 1.0, "right": 0.4, "bottom": 0.7, "top": 0.2}
HELD = {"left": 1000.0, "right": 400.0}
POLAR, AZIMUTHAL = 4, 8


@pytest.fixture(scope="module")
def skfem():
    return require_tool("scikit-fem")


def _directions():
    z, w = np.polynomial.legendre.leggauss(2*POLAR)
    out = []
    for sz, wz in zip(z, w):
        for k in range(AZIMUTHAL):
            phi = 2*np.pi*(k+0.5)/AZIMUTHAL
            out.append((np.sqrt(1-sz**2)*np.cos(phi), np.sqrt(1-sz**2)*np.sin(phi), wz*2*np.pi/AZIMUTHAL))
    return out


def _heated(skfem, m, basis, heat):
    """The temperature of K u + heat (sigma u^4) = 0 with the held sides, by dense Newton steps."""
    from skfem.helpers import dot, grad
    A = skfem.BilinearForm(lambda u, v, w: K*dot(grad(u), grad(v))).assemble(basis).toarray()
    x = m.p[0]
    fixed = np.flatnonzero((x == 0) | (x == 1))
    free = np.setdiff1d(np.arange(basis.N), fixed)
    T = HELD["left"]+(HELD["right"]-HELD["left"])*x
    for _ in range(40):
        residual = A@T+heat@(SIGMA*T**4)
        step = np.linalg.solve((A+heat*(4*SIGMA*T**3))[np.ix_(free, free)], -residual[free])
        T[free] += step
        if np.max(abs(step)) <= 1e-13*np.max(T):
            return T
    raise AssertionError("the reference iteration did not converge")


def _sides(m):
    x, y = m.p[:, m.facets].mean(axis=1)
    f = m.boundary_facets()
    return {"left": f[x[f] == 0], "right": f[x[f] == 1], "bottom": f[y[f] == 0], "top": f[y[f] == 1]}


def _p1(skfem, m, basis):
    from skfem.helpers import dot, grad
    mass = skfem.BilinearForm(lambda u, v, w: u*v)
    D = skfem.BilinearForm(lambda u, v, w: dot(grad(u), grad(v))/(3*(KAPPA+SCATTER))).assemble(basis).toarray()
    M = KAPPA*mass.assemble(basis).toarray()
    walls = {k: mass.assemble(skfem.FacetBasis(m, skfem.ElementTriP1(), facets=f, intorder=4)).toarray()
             for k, f in _sides(m).items()}
    W = sum(EPS[k]/(2*(2-EPS[k]))*w for k, w in walls.items())
    G_of_E = np.linalg.solve(D+M+W, 4*(M+W))
    T = _heated(skfem, m, basis, 4*(M+W)-(M+W)@G_of_E)
    E = SIGMA*T**4
    return T, G_of_E@E, {k: float(np.sum(EPS[k]/(2*(2-EPS[k]))*w@(G_of_E@E-4*E))) for k, w in walls.items()}


def _ordinates(skfem, m, basis):
    from skfem.helpers import dot, grad
    dg = skfem.ElementDG(skfem.ElementTriP1())
    cells = skfem.Basis(m, dg, intorder=4)
    inner = [skfem.InteriorFacetBasis(m, dg, side=s, intorder=4) for s in (0, 1)]
    sides = {k: skfem.FacetBasis(m, dg, facets=f, intorder=4) for k, f in _sides(m).items()}
    mass = skfem.BilinearForm(lambda u, v, w: u*v)
    M = mass.assemble(cells).toarray()
    edge = {k: mass.assemble(b).toarray() for k, b in sides.items()}
    # corner values of a continuous field, by the nodes' positions
    at = np.array([int(np.argmin(np.hypot(*(m.p.T-x).T))) for x in cells.doflocs.T])
    lift = np.eye(basis.N)[at]
    n = cells.N
    normal = {"left": (-1, 0), "right": (1, 0), "bottom": (0, -1), "top": (0, 1)}
    directions = _directions()
    half = {k: sum(w*max(0.0, sx*a+sy*b) for sx, sy, w in directions) for k, (a, b) in normal.items()}
    # incident radiation and, per wall, the irradiation as linear maps of the source and the walls' intensities
    G_source, G_wall = np.zeros((n, n)), {k: np.zeros((n, n)) for k in normal}
    I_source = {k: np.zeros((n, n)) for k in normal}
    I_wall = {(k, j): np.zeros((n, n)) for k in normal for j in normal}
    for sx, sy, weight in directions:
        A = skfem.BilinearForm(lambda u, v, w: (KAPPA+SCATTER)*u*v
                               - u*(sx*grad(v)[0]+sy*grad(v)[1])).assemble(cells).toarray()
        for i in (0, 1):
            for j in (0, 1):
                sign = 1.0 if i == 0 else -1.0        # w.n points from side 0 to side 1

                def flux(u, v, w, j=j, sign=sign):
                    through = sx*w.n[0]+sy*w.n[1]
                    upwind = (through > 0) if j == 0 else (through < 0)
                    return sign*through*upwind*u*v
                A += skfem.BilinearForm(flux).assemble(inner[j], inner[i]).toarray()
        through = {k: sx*a+sy*b for k, (a, b) in normal.items()}
        for k, c in through.items():
            if c > 0:
                A += c*edge[k]
        inverse = np.linalg.inv(A)
        from_source = inverse@M
        G_source += weight*from_source
        from_wall = {k: inverse@(-c*edge[k]) for k, c in through.items() if c < 0}
        for k, value in from_wall.items():
            G_wall[k] += weight*value
        for k, c in through.items():
            if c > 0:
                I_source[k] += weight*c*from_source
                for j, value in from_wall.items():
                    I_wall[k, j] += weight*c*value
    # unknowns: G and each wall's irradiation (a corner field, used on that wall only)
    names = list(normal)
    size = n*(1+len(names))
    system, right = np.eye(size), np.zeros((size, basis.N))
    rows = {None: (G_source, G_wall), **{k: (I_source[k], {j: I_wall[k, j] for j in names}) for k in names}}
    for r, (source, walls) in enumerate(rows.values()):
        block = slice(r*n, (r+1)*n)
        system[block, :n] -= source*SCATTER/(4*np.pi)
        right[block] += source@lift*KAPPA/np.pi
        for c, k in enumerate(names):
            system[block, (c+1)*n:(c+2)*n] -= walls[k]*(1-EPS[k])/half[k]
            right[block] += walls[k]@lift*EPS[k]/np.pi
    solved = np.linalg.solve(system, right)
    G = solved[:n]
    gain = {k: EPS[k]*(solved[(c+1)*n:(c+2)*n]-half[k]/np.pi*lift) for c, k in enumerate(names)}
    heat = lift.T@(KAPPA*M@(4*lift-G)-sum(edge[k]@gain[k] for k in names))
    T = _heated(skfem, m, basis, heat)
    E = SIGMA*T**4
    return T, (at, cells.doflocs, G@E), {k: float(np.sum(edge[k]@gain[k]@E)) for k in names}


@pytest.mark.parametrize("method", ["p1", "discrete-ordinates"])
def test_grey_square_same_mesh(skfem, method):
    clock = Stopwatch()
    mesh = cases.rectangle(4, 4)
    with clock("openphysics"):
        ours = cases.quiet(
            solve_conduction_radiation, mesh, thermal_conductivity=K, absorption_coefficient=KAPPA,
            scattering_coefficient=SCATTER, prescribed_temperature=HELD, wall_radiation=EPS,
            **cases.options(None if method == "p1" else (POLAR, AZIMUTHAL)))
    with clock("reference"):
        m = skfem.MeshTri(mesh.nodes.T.copy(), mesh.triangles.T.copy())
        basis = skfem.Basis(m, skfem.ElementTriP1(), intorder=4)
        T, G, rates = (_p1 if method == "p1" else _ordinates)(skfem, m, basis)
    if method == "p1":
        incident = relative_difference(ours.incident_radiation, G)
    else:
        # match the corner values cell by cell: scikit-fem may order a cell's corners differently
        node, _, corner = G
        theirs = {(int(c), int(node[d])): corner[d] for c in range(m.nelements)
                  for d in skfem.Basis(m, skfem.ElementDG(skfem.ElementTriP1())).element_dofs[:, c]}
        expected = np.array([[theirs[c, int(v)] for v in cell] for c, cell in enumerate(mesh.triangles)])
        incident = relative_difference(ours.element_incident_radiation, expected)
    names = list(EPS)
    observables = [
        observable("nodal temperature", "K", "max relative difference", relative_difference(ours.temperature, T),
                   SAME),
        observable("incident radiation", "W/m^2", "max relative difference", incident, SAME),
        observable("net radiation into each wall", "W/m", "max relative difference",
                   relative_difference(np.array([ours.wall_rate(k) for k in names]),
                                       np.array([rates[k] for k in names])), SAME)]
    emit(make_record(
        case=f"heat-participating-radiation-{'p1' if method == 'p1' else 'ordinates'}-square",
        analytical_acceptance="tests/galerkin/test_participating_radiation.py "
                              "(docs/packages/galerkin/participating_radiation.md)",
        stopwatch=clock,
        physics="2D steady conduction and grey radiation in an absorbing, emitting and scattering square",
        api=f"galerkin.participating_radiation.solve_conduction_radiation (method={method!r})",
        discretization="P1 Lagrange triangles; " + ("P1 approximation with Marshak walls" if method == "p1" else
                                                    "linear discontinuous upwind elements, 4 x 8 directions"),
        tool="scikit-fem", tool_discretization="ElementTriP1" + ("" if method == "p1" else
                                                                  ", ElementDG(ElementTriP1), interior facet "
                                                                  "traces of both sides"),
        matched=["same nodes and triangles (4 x 4 x 2)", "k = 4 W/(m K), absorption 1.5 1/m, scattering 2.5 1/m",
                 "1000 K on the left, 400 K on the right; emissivities 1, 0.4, 0.7, 0.2"],
        not_matched=["solver: galerkin's Newton with GMRES or a sparse direct solve, the reference's dense "
                     "elimination of the radiation and dense Newton steps"],
        observables=observables))
