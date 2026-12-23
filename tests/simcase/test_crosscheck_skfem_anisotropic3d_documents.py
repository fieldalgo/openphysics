# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""D9: a ``mechanics.thermoelastic3d`` document with a turned orthotropic layer against a scikit-fem weak form.

Registered 2026-12-23. The reference contracts refsol's fourth-order stiffness with scikit-fem's own P1 or P2
elements on the document's mesh, for the temperature the document solved. Gate 1e-9 on u, the mean stress of each
tetrahedron and the nodal reactions. The mesh is shared, so this is no evidence of convergence.

G5, registered the same day: ``thermal_conductivity`` of three values in two turned layers, steady with convection,
transient, and the thermal stress of the temperature scikit-fem finds itself. The same gate."""
import copy

import numpy as np
import pytest
from scipy.sparse.linalg import spsolve

pytest.importorskip("skfem")

from refsol import anisotropic_elasticity as ref  # noqa: E402
from test_anisotropic3d_documents import ALPHA, AXES_30, CARBON, THERMO, solve, two_regions  # noqa: E402

PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def fourth(tensor):
    c = np.empty((3, 3, 3, 3))
    for a, (i, j) in enumerate(PAIRS):
        for b, (k, l) in enumerate(PAIRS):
            c[i, j, k, l] = c[j, i, k, l] = c[i, j, l, k] = c[j, i, l, k] = tensor[a, b]
    return c


def thermal_stress(result, order, temperature):
    """{name: (the document's array, scikit-fem's)} of ``two_regions`` at the nodal ``temperature``."""
    import skfem as sk
    from skfem.helpers import grad
    mesh, x = result.mesh, result.node_coordinates * 1e3                # mm keeps the reference well scaled
    turned = np.column_stack([AXES_30["axis_1"], AXES_30["axis_2"], [0, 0, 1]])
    steel = ref.elasticity_tensor(youngs_modulus=(200e9,) * 3, poisson_ratio=(.3,) * 3, shear_modulus=(200e9 / 2.6,) * 3)
    tensors = {"base": steel, "ply": ref.elasticity_tensor(**CARBON, orientation=turned)}
    alphas = {"base": 12e-6 * np.eye(3), "ply": turned @ np.diag(ALPHA) @ turned.T}
    c = np.array([fourth(tensors[n]) for n in mesh.region_names])[mesh.regions]
    a = np.array([alphas[n] for n in mesh.region_names])[mesh.regions]

    grid = sk.MeshTet(1e3 * mesh.nodes.T, mesh.tets.T.copy(), sort_t=False)
    scalar = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    heat = sk.Basis(grid, scalar, intorder=4)
    basis = sk.Basis(grid, sk.ElementVector(scalar), quadrature=heat.quadrature)

    def key(p):
        return np.lexsort(np.round(p, 7).T)
    ids = np.empty(len(x), int)
    ids[key(x)] = key(heat.doflocs.T)
    np.testing.assert_allclose(heat.doflocs[:, ids].T, x, atol=1e-10)
    dofs = np.asarray(basis.split_indices())[:, ids].T
    nodal = np.empty(len(x))
    nodal[ids] = temperature - 300
    rise = np.asarray(heat.interpolate(nodal))
    if order == 1:                                              # constant strain: the tetrahedron's mean temperature
        rise = np.broadcast_to((temperature[mesh.tets].mean(axis=1) - 300)[:, None], rise.shape)

    @sk.BilinearForm
    def stiffness(u, v, w):
        return np.einsum("eijkl,kleq,ijeq->eq", c, grad(u), grad(v), optimize=True)

    @sk.LinearForm
    def load(v, w):
        return np.einsum("eijkl,ekl,eq,ijeq->eq", c, a, rise, grad(v), optimize=True)
    matrix, force = stiffness.assemble(basis).tocsr(), load.assemble(basis)
    fixed = np.zeros(matrix.shape[0], bool)
    fixed[dofs[x[:, 2] < 1e-9]] = True
    solution = np.zeros(matrix.shape[0])
    solution[~fixed] = spsolve(matrix[~fixed][:, ~fixed].tocsc(), force[~fixed])
    reaction = np.where(fixed, matrix @ solution - force, 0)
    stress = np.einsum("eijkl,kleq->eijq", c, np.asarray(basis.interpolate(solution).grad))
    stress = stress - np.einsum("eijkl,ekl,eq->eijq", c, a, rise)
    stress = np.einsum("eijq,eq->eij", stress, basis.dx) / basis.dx.sum(axis=1)[:, None, None]
    return {"u": (1e3 * result.displacement, solution[dofs]), "stress": (result.stress, stress),
            "reaction": (1e6 * result.reaction_force, reaction[dofs])}


def check(label, pairs):
    for name, (got, want) in pairs.items():
        error = np.abs(got - want).max() / np.abs(want).max()
        print(label, name, error)
        assert error <= 1e-9


@pytest.mark.parametrize("order", [1, 2])
def test_d9_a_heated_document(order):
    result = solve(two_regions(THERMO, element_order=order))
    check(f"D9 P{order}", thermal_stress(result, order, result.temperature))


# ----------------------------------------------------------------------------- G5: conductivities along turned axes

PLY_K, BASE_K = (18.0, 6.0, 0.5), (0.4, 3.0, 9.0)
TILTED = {"axis_1": [0, 0.6, 0.8], "axis_2": [1, 0, 0]}
CONVECTION = {"z1": {"heat_transfer_coefficient": "2000 W/(m^2 K)", "ambient_temperature": "400 K"}}


def conducting(kind, **physics):
    """``two_regions`` with three conductivities in both layers, the lower one tilted out of the plane."""
    data = copy.deepcopy(two_regions(kind, **physics))             # its materials are shared between the tests
    entry = data["physics"]["s"]
    entry.update(prescribed_temperature={"x0": "300 K"}, convection=CONVECTION, heat_source_density={"ply": "3e8 W/m^3"},
                 material_axes={"ply": AXES_30, "base": TILTED})
    for name, k in (("cfrp", PLY_K), ("steel", BASE_K)):
        data["materials"][name]["thermal_conductivity"] = [f"{v} W/(m K)" for v in k]
    if kind != THERMO:
        del entry["supports"], entry["stress_free_temperature"]
        for name in ("cfrp", "steel"):
            data["materials"][name] = {"thermal_conductivity": data["materials"][name]["thermal_conductivity"],
                                       "volumetric_heat_capacity": "2e6 J/(m^3 K)" if name == "cfrp" else "3e6 J/(m^3 K)"}
    return data


def conduction(result, order, times=None):
    """scikit-fem's temperature on the document's nodes, steady or after every backward Euler step; mm, s, W."""
    import skfem as sk
    from skfem.helpers import grad
    mesh, x = result.mesh, 1e3 * (result.node_coordinates if order == 2 else result.mesh.nodes)
    tilt = np.column_stack([TILTED["axis_1"], TILTED["axis_2"], np.cross(TILTED["axis_1"], TILTED["axis_2"])])
    turned = np.column_stack([AXES_30["axis_1"], AXES_30["axis_2"], [0, 0, 1]])
    tensors = {"ply": turned @ np.diag(PLY_K) @ turned.T, "base": tilt @ np.diag(BASE_K) @ tilt.T}
    k = 1e-3 * np.array([tensors[n] for n in mesh.region_names])[mesh.regions]
    q = np.array([{"ply": 0.3, "base": 0.0}[n] for n in mesh.region_names])[mesh.regions]
    c = np.array([{"ply": 2e-3, "base": 3e-3}[n] for n in mesh.region_names])[mesh.regions]
    grid = sk.MeshTet(1e3 * mesh.nodes.T, mesh.tets.T.copy(), sort_t=False)
    element = sk.ElementTetP1() if order == 1 else sk.ElementTetP2()
    basis = sk.Basis(grid, element, intorder=4)
    top = sk.FacetBasis(grid, element, facets=grid.facets_satisfying(lambda p: np.isclose(p[2], 2), boundaries_only=True),
                        intorder=4)
    matrix = sk.BilinearForm(lambda u, v, w: np.einsum("eij,jeq,ieq->eq", k, grad(u), grad(v))).assemble(basis)
    matrix = (matrix + sk.BilinearForm(lambda u, v, w: 2e-3 * u * v).assemble(top)).tocsr()
    load = sk.LinearForm(lambda v, w: q[:, None] * v).assemble(basis)
    load = load + sk.LinearForm(lambda v, w: 2e-3 * 400 * v).assemble(top)
    mass = sk.BilinearForm(lambda u, v, w: c[:, None] * u * v).assemble(basis).tocsr()

    def key(p):
        return np.lexsort(np.round(p, 7).T)
    ids = np.empty(len(x), int)
    ids[key(x)] = key(basis.doflocs.T)
    held = np.isclose(basis.doflocs[0], 0)

    def solved(operator, right):
        t = np.full(len(x), 300.0)
        rows = operator[~held]
        t[~held] = spsolve(rows[:, ~held].tocsc(), right[~held] - rows[:, held] @ t[held])
        return t
    if times is None:
        return solved(matrix, load)[ids]
    t, history = np.full(len(x), 300.0), []
    for dt in np.diff(times):
        t = solved((matrix + mass / dt).tocsr(), load + mass @ t / dt)
        history.append(t[ids])
    return np.array(history)


def test_g5_heat_documents():
    result = solve(conducting("thermal.steady3d"))
    check("G5 steady", {"T": (result.temperature - 300, conduction(result, 1) - 300)})
    times = [0, 0.05, 0.2, 1]
    data = conducting("thermal.transient3d", initial_temperature="300 K")
    data["study"] = {"type": "transient", "time": {"unit": "s", "values": times}}
    result = solve(data)
    check("G5 transient", {"T": (result.temperature[1:] - 300, conduction(result, 1, times) - 300)})


@pytest.mark.parametrize("order", [1, 2])
def test_g5_thermal_stress_of_a_heat_field_of_its_own(order):
    data = conducting(THERMO, element_order=order)
    result = solve(data)
    temperature = conduction(result, order)
    check(f"G5 P{order}", {"T": (result.temperature - 300, temperature - 300)})
    check(f"G5 P{order}", thermal_stress(result, order, temperature))          # the steel is isotropic but for its k
