# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far the deflection of a linear elastic solution is from that of large-deformation theory, from one more linear solve.

A thin body whose ends cannot move in stretches as it bends, an arch loses its thrust, a pulled bar stiffens: linear theory
leaves all of it out, at rotations far below one. ``estimate_large_deflection`` takes the quadratic part of the strain of the
solution, lets the body relax it, and solves the cubic that is left for the amplitude (the initial post-buckling expansion of
Koiter, 1945, about the unloaded state). See docs/packages/galerkin/large_deflection.md.
"""
import math
import time
from dataclasses import dataclass, field, replace

import numpy as np
from scipy.sparse import coo_array
from scipy.sparse.linalg import splu

from . import _anisotropic3d
from ._elasticity3d import ElasticEquilibrium
from ._mechanics_kernels import PLANES
from ._public import refuse_text
from .core.checks import one_of

__all__ = ["LargeDeflection", "estimate_large_deflection", "estimate_plate_large_deflection"]

#: while linear theory cannot be further off than about this, no second solve is made
NEGLIGIBLE = 0.1
#: below this part of the mean thickness 2 volume/surface only the cubic term counts: a thrust or a pull acts at any deflection
LEAST_DEFLECTION = 1/3
#: with more displacement unknowns than this the second solve is not made
UNKNOWNS = 300_000
#: the relative residual at which the second solve stops inside ``solve_elasticity_3d``, where that solve iterates: the energy it
#: enters by is a minimum, so its error falls with the square of this
SECOND_RTOL = 1e-5


@dataclass(frozen=True)
class LargeDeflection:
    """``ratio``: the deflection of large-deformation theory over the linear one, estimated; inf when no equilibrium is found
    near the solution, None when the second solve was needed and not made (too many unknowns, or it did not converge).
    ``second_solve``: whether it was made. ``wall_time``: the seconds the estimate took inside ``solve_elasticity_3d``, else 0."""

    ratio: float | None
    second_solve: bool
    wall_time: float = field(default=0.0, compare=False)


def amplitude(cubic, quartic, linear=1):
    """The first positive root a of linear a - 1 + 3 cubic a^2 + 2 quartic a^3 = 0, inf without one."""
    roots = np.roots([2*quartic, 3*cubic, linear, -1])
    real = roots[np.abs(roots.imag) < 1e-9*np.abs(roots)].real
    return float(real[real > 0].min()) if np.any(real > 0) else math.inf


def cell_gradients(x, cells):
    """d phi_a / d x_i (T, d + 1, d) of linear cells, and their sizes to a common factor."""
    edges = x[cells[:, 1:]] - x[cells[:, :1]]
    inner = np.linalg.inv(edges).swapaxes(1, 2)
    return np.concatenate([-inner.sum(axis=1, keepdims=True), inner], axis=1), np.abs(np.linalg.det(edges))


def mean_thickness(x, cells):
    """2 volume/surface: the thickness of a plate, half that of a square bar, a third of a cube's edge."""
    d = cells.shape[1] - 1
    faces = np.sort(np.concatenate([np.delete(cells, k, axis=1) for k in range(d + 1)]), axis=1)
    if len(x)**d < 2**63:                                       # one number a face, in the order of its nodes: ten times faster
        order = len(x)**np.arange(d - 1, -1, -1, dtype=np.int64)
        number, times = np.unique(faces @ order, return_counts=True)
        faces = number[times == 1][:, None]//order % len(x)
    else:
        faces, times = np.unique(faces, axis=0, return_counts=True)
        faces = faces[times == 1]
    corner = x[faces]
    side = corner[:, 1:] - corner[:, :1]
    if d == 2:
        surface = np.linalg.norm(side[:, 0], axis=1).sum()
    else:
        surface = np.linalg.norm(np.cross(side[:, 0], side[:, 1]), axis=1).sum()/2
    return 2*np.abs(np.linalg.det(x[cells[:, 1:]] - x[cells[:, :1]])).sum()/math.factorial(d)/surface


def cell_moduli(mesh, youngs_modulus, poisson_ratio, plane, count):
    def table(value, name):
        if not isinstance(value, dict):
            return np.array([float(value)]), np.zeros(count, dtype=np.int64)
        names, regions = list(mesh.region_names), np.asarray(mesh.regions)
        missing = sorted(set(np.unique(regions)) - {k for k, region in enumerate(names) if region in value})
        if missing:
            raise ValueError(f"{name}: no value for the region {names[missing[0]]!r}")
        return np.array([float(value.get(region, np.nan)) for region in names]), regions
    young, at = table(youngs_modulus, "youngs_modulus")
    poisson, there = table(poisson_ratio, "poisson_ratio")
    young, poisson = young[at], poisson[there]
    shear = young/(2*(1 + poisson))
    lame = young*poisson/((1 + poisson)*((1 - poisson) if plane == "stress" else (1 - 2*poisson)))
    return shear, lame


def _stiffness(shear, lame, normal):
    size = 6 if normal == 3 else 3
    out = np.zeros((len(shear), size, size))
    out[:, :normal, :normal] = lame[:, None, None]
    out[:, range(normal), range(normal)] += 2*shear[:, None]
    out[:, range(normal, size), range(normal, size)] = shear[:, None]
    return out


def _components(tensor):
    """Engineering components of symmetric tensors: xx, yy, xy, or xx, yy, zz, yz, xz, xy."""
    if tensor.shape[1] == 3:
        return _anisotropic3d.components(tensor)
    return np.column_stack([tensor[:, 0, 0], tensor[:, 1, 1], 2*tensor[:, 0, 1]])


def _relaxed(mesh, cells, gradients, size, stiffness, extra, held, direct_fallback, system=None):
    """The strain of the displacement that relaxes the strain ``extra`` most, with the ``held`` components at zero. ``system``: the
    ``ElasticEquilibrium`` of the solution, whose factor then serves again, or None."""
    if system is not None:
        return _components(system.relaxed_strain(_anisotropic3d.stress_tensor(stiffness, extra), SECOND_RTOL))
    if cells.shape[1] == 4:
        system = ElasticEquilibrium(mesh, elasticity_tensor=stiffness, prescribed_displacement=dict.fromkeys(held, 0.0),
                                     direct_fallback=direct_fallback)
        return _components(np.asarray(system.fields(-extra)["strain"]))
    b = np.zeros((len(cells), 3, 6))
    b[:, 0, 0::2], b[:, 1, 1::2] = gradients[:, :, 0], gradients[:, :, 1]
    b[:, 2, 0::2], b[:, 2, 1::2] = gradients[:, :, 1], gradients[:, :, 0]
    force = np.einsum("t,tik,tij->tkj", size, b, stiffness)
    dofs = (2*cells[:, :, None] + np.arange(2)).reshape(len(cells), 6)
    count = 2*len(mesh.nodes)
    matrix = coo_array((np.einsum("tki,tij->tkj", force, b).ravel(), (np.repeat(dofs, 6, axis=1).ravel(), np.tile(dofs, 6).ravel())),
                       shape=(count, count)).tocsc()
    load = -np.bincount(dofs.ravel(), np.einsum("tki,ti->tk", force, extra).ravel(), count)
    loose = np.isin(np.arange(count), np.unique(cells)[:, None]*2 + np.arange(2))
    loose[[2*int(node) + int(axis) for node, axis in held]] = False
    free = np.flatnonzero(loose)
    motion = np.zeros(count)
    if len(free):
        motion[free] = splu(matrix[free][:, free], permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                            options={"SymmetricMode": True}).solve(load[free])
    return np.einsum("tik,tk->ti", b, motion[dofs])


def estimate_large_deflection(mesh, *, displacement, youngs_modulus, poisson_ratio, prescribed_displacement, plane=None,
                              direct_fallback=True):
    """The ``LargeDeflection`` of a linear solution. The ratio is 1.0, without a second solve, while the two theories cannot
    differ by more than about 5 %; the stretching counts from a largest deflection of a third of the mean thickness
    2 volume/surface on. It does not detect buckling: a column that hardly deflects gets 1.0 at any load.

    mesh: a ``Mesh`` (triangles; plane 'stress' or 'strain') or ``Mesh3D`` (plane None), linear cells. displacement: the
    solution's, (N, d) m, under loads that keep their directions and supports that do not move. youngs_modulus (Pa) and
    poisson_ratio: scalars or {region name: value}, isotropic. prescribed_displacement: the solver's
    {(node, component): 0.0}. Not for thermal stress: a heated body's expansion hides its bending.
    direct_fallback: as in ``solve_elasticity_3d``, for the second solve on tetrahedra.
    """
    for name, value in (("displacement", displacement), ("youngs_modulus", youngs_modulus), ("poisson_ratio", poisson_ratio),
                        ("prescribed_displacement", prescribed_displacement)):
        refuse_text(name, value)
    solid = hasattr(mesh, "tets")
    cells = np.asarray(mesh.tets if solid else mesh.triangles, dtype=np.int64)
    if solid and plane is not None:
        raise ValueError("plane is for triangles; a Mesh3D takes none")
    if not solid:
        one_of(plane, PLANES, "plane")
    d = cells.shape[1] - 1
    x, u = np.asarray(mesh.nodes, dtype=float)[:, :d], np.asarray(displacement, dtype=float)
    if u.shape != x.shape:
        raise ValueError("displacement must hold one row per node of the mesh")
    if any(float(value) for value in prescribed_displacement.values()):
        raise ValueError("prescribed_displacement must be zero: with a support that moves the deflection is not what changes")
    gradients, size = cell_gradients(x, cells)
    return _estimate(mesh, cells, x, u, gradients, size, youngs_modulus, poisson_ratio, plane, list(prescribed_displacement),
                     direct_fallback)


def _estimate(mesh, cells, x, u, gradients, size, youngs_modulus, poisson_ratio, plane, held, direct_fallback, system=None):
    d = cells.shape[1] - 1
    slope = np.einsum("tai,taj->tij", gradients[:, 1:], u[cells[:, 1:]] - u[cells[:, :1]])         # d u_j / d x_i
    strain = _components((slope + slope.swapaxes(1, 2))/2)
    extra = _components(np.einsum("tik,tjk->tij", slope, slope)/2)
    shear, lame = cell_moduli(mesh, youngs_modulus, poisson_ratio, plane, len(cells))

    def energy(a, b):
        return float(np.sum(size*(lame*a[:, :d].sum(axis=1)*b[:, :d].sum(axis=1) + 2*shear*np.einsum("ti,ti->t", a[:, :d], b[:, :d])
                                  + shear*np.einsum("ti,ti->t", a[:, d:], b[:, d:]))))

    whole = energy(strain, strain)
    if not whole > 0:
        return LargeDeflection(1.0, False)
    cubic = energy(strain, extra)/whole
    if 3*abs(cubic) < NEGLIGIBLE and (3*abs(cubic) + 2*(energy(extra, extra)/whole + cubic**2) < NEGLIGIBLE
                                      or np.linalg.norm(u, axis=1).max() < LEAST_DEFLECTION*mean_thickness(x, cells)):
        return LargeDeflection(1.0, False)
    if u.size > UNKNOWNS:
        return LargeDeflection(None, False)
    try:
        left = extra + _relaxed(mesh, cells, gradients, size, _stiffness(shear, lame, d), extra,
                                held, direct_fallback, system)
    except ValueError:                                           # the iteration of a large mesh did not converge
        return LargeDeflection(None, True)
    return LargeDeflection(amplitude(cubic, energy(left, left)/whole + cubic**2), True)


def of_solution(system, displacement, youngs_modulus, poisson_ratio):
    """``estimate_large_deflection`` of the ``displacement`` that ``system`` has just given, on tetrahedra, with its factor. For
    ``solve_elasticity_3d``, which has checked the inputs."""
    start = time.perf_counter()
    mesh = system.mesh
    x, cells, u = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.tets, dtype=np.int64), np.asarray(displacement, dtype=float)
    found = _estimate(mesh, cells, x, u, *_gradients(x, cells), youngs_modulus, poisson_ratio, None, None, None, system)
    return replace(found, wall_time=time.perf_counter() - start)


def estimate_plate_large_deflection(mesh, *, deflection, extensional_stiffness, strain_energy, held):
    """The ``LargeDeflection`` of a linear plate solution without in-plane motion: the stretching of its middle surface.

    mesh: the plate's ``Mesh``. deflection (N,) m at its vertices, strain_energy (J) and extensional_stiffness A (3, 3) N/m, in the order
    xx, yy, xy: the solution's and the section's. held: the (node, component) pairs of the vertices whose in-plane displacement
    is zero. Where no edge can move in the ratio is the smallest one; nothing held at all is refused.
    """
    for name, value in (("deflection", deflection), ("extensional_stiffness", extensional_stiffness), ("strain_energy", strain_energy)):
        refuse_text(name, value)
    x, cells = np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.triangles, dtype=np.int64)
    w, held = np.asarray(deflection, dtype=float), list(held)
    if w.shape != (len(x),):
        raise ValueError("deflection must hold one value per vertex of the mesh")
    if not held:
        raise ValueError("held must name the in-plane displacements that are zero")
    gradients, size = cell_gradients(x, cells)
    slope = np.einsum("tai,ta->ti", gradients[:, 1:], w[cells[:, 1:]] - w[cells[:, :1]])
    extra = np.column_stack([slope[:, 0]**2/2, slope[:, 1]**2/2, slope[:, 0]*slope[:, 1]])
    stiffness = np.broadcast_to(np.asarray(extensional_stiffness, dtype=float), (len(cells), 3, 3))
    whole = 2*float(strain_energy)

    def quartic(strain):
        return float(np.einsum("t,ti,tij,tj->", size/2, strain, stiffness, strain))/whole

    if not whole > 0 or 2*quartic(extra) < NEGLIGIBLE:
        return LargeDeflection(1.0, False)
    return LargeDeflection(amplitude(0.0, quartic(extra + _relaxed(mesh, cells, gradients, size, stiffness, extra, held, True))), True)
