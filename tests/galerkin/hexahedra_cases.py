# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Exact solutions, warped grids and error norms shared by the hexahedron tests (not a test module)."""
import warnings

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from galerkin import _hex_elements as cells
from galerkin.hexahedra import (HexDistortionWarning, HexMesh3D, QuadraticHexMesh3D, box_hex_mesh,
                                solve_elasticity_hex_3d, solve_steady_heat_hex_3d, solve_structural_modes_hex_3d,
                                solve_thermoelasticity_hex_3d)


def moduli(youngs_modulus, poisson_ratio):
    e, nu = np.asarray(youngs_modulus, float), np.asarray(poisson_ratio, float)
    return e * nu / ((1 + nu) * (1 - 2 * nu)), e / (2 * (1 + nu))


class LayeredPlate:
    """Exact 3D elasticity of a simply supported L x L plate of isotropic layers under a pressure
    sin(pi x/L) sin(pi y/L) on its top face; the bottom is free.

    With k^2 = 2 (pi/L)^2 every field is a product of sines and cosines with (S, W, tau, sigma)(z): the displacement
    along the in-plane gradient, the deflection and the two tractions on a plane z = constant. They satisfy
    s' = M s in each layer and are continuous, so matrix exponentials carry them through the stack."""

    def __init__(self, length, z, youngs_modulus, poisson_ratio):
        self.wave, self.z = np.pi / length, np.asarray(z, float)
        self.lame, self.shear = map(np.atleast_1d, moduli(youngs_modulus, poisson_ratio))
        k = self.k = np.sqrt(2) * self.wave
        self.matrices = []
        for lam, mu in zip(np.atleast_1d(self.lame), np.atleast_1d(self.shear)):
            c = lam + 2 * mu
            deflection = np.array([lam * k / c, 0, 0, 1 / c])
            self.matrices.append(np.array([[0, -k, 1 / mu, 0], deflection,
                                           k * (np.array([c * k, 0, 0, 0]) - lam * deflection), [0, 0, k, 0]]))
        transfer = [np.eye(4)]
        for matrix, h in zip(self.matrices, np.diff(self.z)):
            transfer.append(expm(matrix * h) @ transfer[-1])
        start = np.linalg.solve(transfer[-1][2:, :2], [0.0, -1.0])
        self.states = [t[:, :2] @ start for t in transfer]

    def __call__(self, points, layer):
        """Displacement (P, 3) and its gradient (P, 3, 3), [i, j] = d u_i / d x_j."""
        return self._fields(points, *_profiles(self, points, layer, 4))

    def _fields(self, points, state, slope):
        a, k = self.wave, self.k
        sx, cx, sy, cy = _waves(a, points)
        s, w = state[:, 0] * a / k, state[:, 1]
        ds, dw = slope[:, 0] * a / k, slope[:, 1]
        u = np.stack([s * cx * sy, s * sx * cy, w * sx * sy], axis=1)
        gradient = np.stack([np.stack([-a * s * sx * sy, a * s * cx * cy, ds * cx * sy], axis=1),
                             np.stack([a * s * cx * cy, -a * s * sx * sy, ds * sx * cy], axis=1),
                             np.stack([a * w * cx * sy, a * w * sx * cy, dw * sx * sy], axis=1)], axis=1)
        return u, gradient


class ThermalPlate(LayeredPlate):
    """Exact thermal stress of ``LayeredPlate``'s laminate with free faces: conduction and elasticity in one state.

    The temperature, over the stress-free one, is zero at the bottom and the sides; a flux sin sin enters the top. The
    state gains the temperature amplitude and the conductive flux k dT/dz."""

    def __init__(self, length, z, youngs_modulus, poisson_ratio, expansion, conductivity):
        super().__init__(length, z, youngs_modulus, poisson_ratio)
        k, elastic, self.expansion, self.matrices = self.k, self.matrices, np.asarray(expansion, float), []
        for a, lam, mu, alpha, heat in zip(elastic, self.lame, self.shear, self.expansion, conductivity):
            beta, m = (3 * lam + 2 * mu) * alpha, np.zeros((6, 6))
            m[:4, :4] = a
            m[1, 4] = beta / (lam + 2 * mu)                       # W' = (sigma + lambda k S + beta T) / (lambda + 2 mu)
            m[2, 4] = k * (beta - lam * m[1, 4])
            m[4, 5], m[5, 4] = 1 / heat, heat * k ** 2
            self.matrices.append(m)
        transfer = [np.eye(6)]
        for matrix, h in zip(self.matrices, np.diff(self.z)):
            transfer.append(expm(matrix * h) @ transfer[-1])
        top = transfer[-1]
        start = np.zeros(6)
        start[5] = 1 / top[5, 5]
        start[:2] = np.linalg.solve(top[2:4, :2], -top[2:4, 5] * start[5])
        self.states = [t @ start for t in transfer]

    def temperature(self, points, layer):
        state = _profiles(self, points, layer, 6)[0]
        sx, _, sy, _ = _waves(self.wave, points)
        return state[:, 4] * sx * sy

    def __call__(self, points, layer):
        state, slope = _profiles(self, points, layer, 6)
        return self._fields(points, state, slope)


def plate_frequencies(length, z, youngs_modulus, poisson_ratio, density, m, n, count=1):
    """The lowest exact frequencies (Hz) of the (m, n) family, bending and stretching, of a simply supported laminate
    with free faces: the roots of the traction determinant of ``LayeredPlate``'s state with inertia."""
    exact = LayeredPlate(length, z, youngs_modulus, poisson_ratio)
    k = exact.wave * np.hypot(m, n)
    layers = [(lam, mu, rho, h) for lam, mu, rho, h in zip(exact.lame, exact.shear, density, np.diff(z))]

    def determinant(omega):
        transfer = np.eye(4)
        for lam, mu, rho, h in layers:
            c, inertia = lam + 2 * mu, rho * omega ** 2
            deflection = np.array([lam * k / c, 0, 0, 1 / c])
            transfer = expm(h * np.array([[0, -k, 1 / mu, 0], deflection,
                                          k * (np.array([c * k, 0, 0, 0]) - lam * deflection) - [inertia, 0, 0, 0],
                                          [0, -inertia, k, 0]])) @ transfer
        return np.linalg.det(transfer[2:, :2])
    top = 2 * k * np.sqrt(max((lam + 2 * mu) / rho for lam, mu, rho, _ in layers))
    omega = np.linspace(1e-4 * top, top, 2000)
    values, roots = [determinant(w) for w in omega], []
    for a, b, x, y in zip(omega, omega[1:], values, values[1:]):
        if x * y < 0 and len(roots) < count:
            roots.append(brentq(determinant, a, b, xtol=1e-14 * top, rtol=1e-14) / (2 * np.pi))
    return roots


class LayeredSlab:
    """Exact conduction in an L x L slab of layers: sides and bottom at 0, a flux sin sin into the top."""

    def __init__(self, length, z, conductivity):
        self.wave, self.z = np.pi / length, np.asarray(z, float)
        self.matrices = [np.array([[0, 1 / c], [2 * c * self.wave ** 2, 0]]) for c in conductivity]
        transfer = [np.eye(2)]
        for matrix, h in zip(self.matrices, np.diff(self.z)):
            transfer.append(expm(matrix * h) @ transfer[-1])
        self.states = [t[:, 1] / transfer[-1][1, 1] for t in transfer]

    def __call__(self, points, layer):
        """Temperature (P,) and its gradient (P, 3)."""
        state, slope = _profiles(self, points, layer, 2)
        a = self.wave
        sx, cx, sy, cy = _waves(a, points)
        t = state[:, 0]
        return t * sx * sy, np.stack([a * t * cx * sy, a * t * sx * cy, slope[:, 0] * sx * sy], axis=1)


def _waves(a, points):
    x, y = a * points[:, 0], a * points[:, 1]
    return np.sin(x), np.cos(x), np.sin(y), np.cos(y)


def _profiles(exact, points, layer, size):
    state, slope = np.empty((len(points), size)), np.empty((len(points), size))
    for r in np.unique(layer):
        at = np.flatnonzero(layer == r)
        z, inverse = np.unique(points[at, 2], return_inverse=True)
        values = expm(exact.matrices[r] * (z - exact.z[r])[:, None, None]) @ exact.states[r]
        state[at], slope[at] = values[inverse], (values @ exact.matrices[r].T)[inverse]
    return state, slope


def grid(x, y, z, *, warp=0.0, seed=1, keep=(), regions=None, names=None):
    """Box of cells whose nodes are moved at random by up to ``warp`` times the smaller neighbouring spacing.

    Nodes on a side, or on a plane z in ``keep``, stay on it. ``regions`` gives a region id per layer of cells."""
    x, y, z = (np.asarray(v, float) for v in (x, y, z))
    mesh = box_hex_mesh(x, y, z)
    lattice = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1)
    moved = lattice.copy()
    if warp:
        noise = np.random.default_rng(seed).uniform(-1, 1, lattice.shape)
        for c in range(3):
            step = np.moveaxis(np.diff(lattice[..., c], axis=c), c, 0)
            inner = np.moveaxis(moved[..., c], c, 0)
            inner[1:-1] += warp * np.minimum(step[:-1], step[1:]) * np.moveaxis(noise[..., c], c, 0)[1:-1]
        level = np.isin(z, keep)
        moved[:, :, level, 2] = lattice[:, :, level, 2]
    # box_hex_mesh numbers the plane x-major and stacks the levels
    nodes = np.moveaxis(moved, 2, 0).reshape(-1, 3)
    layer = np.repeat(np.arange(len(z) - 1), (len(x) - 1) * (len(y) - 1))
    if regions is None:
        regions, names = np.zeros(len(z) - 1, int), ["domain"]
    return HexMesh3D(nodes, mesh.hexes, regions=np.asarray(regions)[layer], region_names=names,
                     tagged_faces=mesh.tagged_faces)


def by_order(mesh, order):
    return mesh if order == 1 else QuadraticHexMesh3D.from_mesh(mesh)


def _quarter(length, n, z, per_layer, warp, seed):
    levels = np.concatenate([np.linspace(a, b, per_layer + 1)[:-1] for a, b in zip(z, z[1:])] + [z[-1:]])
    layers = len(z) - 1
    x = np.linspace(0, length / 2, n + 1)
    return grid(x, x, levels, warp=warp, seed=seed, keep=z, regions=np.repeat(np.arange(layers), per_layer),
                names=[f"layer{i}" for i in range(layers)])


def simple_supports(mesh):
    """Hard simple support on x0 and y0, symmetry on x1 and y1."""
    held = {}
    for node in mesh.boundary["x0"]:
        held[int(node), 1] = held[int(node), 2] = 0.0
    for node in mesh.boundary["y0"]:
        held[int(node), 0] = held[int(node), 2] = 0.0
    for side, axis in (("x1", 0), ("y1", 1)):
        held.update({(int(node), axis): 0.0 for node in mesh.boundary[side]})
    return held


def _layers_at(z, heights):
    return np.clip(np.searchsorted(z, heights, side="right") - 1, 0, len(z) - 2)


def thermal_plate_errors(order, length, n, per_layer, *, z, youngs_modulus, poisson_ratio, expansion, conductivity,
                         warp=0.0, seed=1, solved=False):
    """Relative errors (displacement L2, stress in the complementary energy norm) on a quarter of ``ThermalPlate``.

    The nodes take the exact temperature or, with ``solved``, that of the hexahedral heat solve."""
    z, reference = np.asarray(z, float), 300.0
    mesh = by_order(_quarter(length, n, z, per_layer, warp, seed), order)
    exact = ThermalPlate(length, z, youngs_modulus, poisson_ratio, expansion, conductivity)
    names = [f"layer{i}" for i in range(len(z) - 1)]
    table = lambda values: dict(zip(names, values))
    temperature = reference + exact.temperature(mesh.nodes, _layers_at(z, mesh.nodes[:, 2]))
    if solved:
        fixed = np.unique(np.concatenate([mesh.boundary[side] for side in ("x0", "y0", "z0", "z1")]))
        temperature = solve_steady_heat_hex_3d(
            mesh, thermal_conductivity=table(conductivity),
            prescribed_temperature=dict(zip(fixed.tolist(), temperature[fixed].tolist()))).temperature
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", HexDistortionWarning)
        result = solve_thermoelasticity_hex_3d(
            mesh, temperature=temperature, stress_free_temperature=reference,
            linear_expansion_coefficient=table(expansion), youngs_modulus=table(youngs_modulus),
            poisson_ratio=table(poisson_ratio), prescribed_displacement=simple_supports(mesh))
    return elastic_errors(mesh, result.displacement, exact, exact.lame, exact.shear, temperature - reference), result


def plate_frequency_error(order, length, n, per_layer, *, z, youngs_modulus, poisson_ratio, density, warp=0.0, seed=1):
    """Relative error of the first (1, 1) frequency on a quarter of the plate."""
    mesh = by_order(_quarter(length, n, np.asarray(z, float), per_layer, warp, seed), order)
    names = [f"layer{i}" for i in range(len(z) - 1)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", HexDistortionWarning)
        found = solve_structural_modes_hex_3d(mesh, youngs_modulus=dict(zip(names, youngs_modulus)),
                                              poisson_ratio=dict(zip(names, poisson_ratio)),
                                              mass_density=dict(zip(names, density)),
                                              prescribed_displacement=simple_supports(mesh))
    return found.frequency[0] / plate_frequencies(length, z, youngs_modulus, poisson_ratio, density, 1, 1)[0] - 1


def plate_errors(order, length, n, per_layer, *, z, youngs_modulus, poisson_ratio, warp=0.0, seed=1):
    """Relative errors (displacement L2, stress in the complementary energy norm) on a quarter of ``LayeredPlate``."""
    z = np.asarray(z, float)
    mesh = by_order(_quarter(length, n, z, per_layer, warp, seed), order)
    exact = LayeredPlate(length, z, youngs_modulus, poisson_ratio)
    held = simple_supports(mesh)
    a = np.pi / length

    def pressure(points, normals):
        return -(np.sin(a * points[:, 0]) * np.sin(a * points[:, 1]))[:, None] * normals

    names = [f"layer{i}" for i in range(len(z) - 1)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", HexDistortionWarning)
        result = solve_elasticity_hex_3d(mesh, youngs_modulus=dict(zip(names, youngs_modulus)),
                                         poisson_ratio=dict(zip(names, poisson_ratio)),
                                         prescribed_displacement=held, traction={"z1": pressure})
    return elastic_errors(mesh, result.displacement, exact, exact.lame, exact.shear), result, mesh


def elastic_errors(mesh, displacement, exact, lame, shear, rise=None):
    """The two relative errors; stress is the element's own, sampled at its Gauss points. ``rise``: the nodal
    temperature over the stress-free one, for a ``ThermalPlate``."""
    linear = getattr(mesh, "linear_mesh", mesh)
    order = 1 if linear is mesh else 2
    rule, fine = cells.Rule(order), cells.gauss(order + 2, 3)
    value = cells.lagrange(fine[0], cells.CORNERS if order == 1 else cells.LATTICE, order)[0]
    shape = cells.lagrange(fine[0], cells.CORNERS, 1)[0]
    own_shape = cells.lagrange(rule.points, cells.CORNERS, 1)[0]
    total = np.zeros(4)
    for part in cells.chunks(mesh.num_hexes, mesh.hexes.shape[1], 3):
        corners, region, local = linear.nodes[linear.hexes[part]], linear.regions[part], displacement[mesh.hexes[part]]
        weight = np.linalg.det(cells.jacobians(corners, fine[0])) * fine[1]
        points = np.einsum("qa,eac->eqc", shape, corners).reshape(-1, 3)
        u = exact(points, np.repeat(region, len(fine[0])))[0].reshape(*weight.shape, 3)
        total[0] += (weight * ((value @ local - u) ** 2).sum(axis=2)).sum()
        total[1] += (weight * (u ** 2).sum(axis=2)).sum()
        lam, mu = lame[region], shear[region]
        chunk = cells.ElasticCells(rule, corners, mu, lam)
        thermal = None if rise is None else chunk.thermal(exact.expansion[region][:, None] * rise[mesh.hexes[part]])
        stress = chunk.strain_stress(local, thermal)[1]
        points = np.einsum("qa,eac->eqc", own_shape, corners).reshape(-1, 3)
        gradient = exact(points, np.repeat(region, len(rule.points)))[1].reshape(stress.shape)
        true = (mu[:, None, None, None] * (gradient + gradient.transpose(0, 1, 3, 2))
                + (lam[:, None] * np.trace(gradient, axis1=2, axis2=3))[..., None, None] * np.eye(3))
        if rise is not None:
            free = exact.expansion[region][:, None] * exact.temperature(
                points, np.repeat(region, len(rule.points))).reshape(stress.shape[:2])
            true = true - ((3 * lam + 2 * mu)[:, None] * free)[..., None, None] * np.eye(3)
        for k, field in ((2, stress - true), (3, true)):
            energy = ((field ** 2).sum(axis=(2, 3)) - (lam / (3 * lam + 2 * mu))[:, None]
                      * np.trace(field, axis1=2, axis2=3) ** 2) / (2 * mu[:, None])
            total[k] += (chunk.weights * energy).sum()
    return np.sqrt(total[0] / total[1]), np.sqrt(total[2] / total[3])


def slab_errors(order, length, n, per_layer, *, z, conductivity, warp=0.0, seed=1):
    """Relative errors (temperature L2, heat flux in the conduction energy norm) on a quarter of ``LayeredSlab``.

    The solver's flux is constant, so the sinusoidal flux at the top is applied as exact temperatures there."""
    z = np.asarray(z, float)
    mesh = by_order(_quarter(length, n, z, per_layer, warp, seed), order)
    exact = LayeredSlab(length, z, conductivity)
    fixed = {}
    for side in ("x0", "y0", "z0", "z1"):
        nodes = mesh.boundary[side]
        layer = np.full(len(nodes), 0)
        layer = np.clip(np.searchsorted(z, mesh.nodes[nodes, 2], side="right") - 1, 0, len(z) - 2)
        fixed.update(zip(nodes.tolist(), exact(mesh.nodes[nodes], layer)[0].tolist()))
    names = [f"layer{i}" for i in range(len(z) - 1)]
    result = solve_steady_heat_hex_3d(mesh, thermal_conductivity=dict(zip(names, conductivity)),
                                      prescribed_temperature=fixed)
    linear = getattr(mesh, "linear_mesh", mesh)
    k = np.asarray(conductivity, float)[linear.regions]
    fine, weights = cells.gauss(order + 2, 3)
    value, slope = cells.lagrange(fine, cells.CORNERS if order == 1 else cells.LATTICE, order)
    corners, local = linear.nodes[linear.hexes], result.temperature[mesh.hexes]
    jacobian = cells.jacobians(corners, fine)
    weight = np.linalg.det(jacobian) * weights
    points = np.einsum("qa,eac->eqc", cells.lagrange(fine, cells.CORNERS, 1)[0], corners).reshape(-1, 3)
    t, gradient = exact(points, np.repeat(linear.regions, len(fine)))
    t, gradient = t.reshape(weight.shape), gradient.reshape(*weight.shape, 3)
    found = np.einsum("eqck,qak,ea->eqc", np.linalg.inv(jacobian), slope, local, optimize=True)
    norm = lambda field: (weight * k[:, None] * (field ** 2).sum(axis=2)).sum()
    return (np.sqrt((weight * (local @ value.T - t) ** 2).sum() / (weight * t ** 2).sum()),
            np.sqrt(norm(found - gradient) / norm(gradient)))
