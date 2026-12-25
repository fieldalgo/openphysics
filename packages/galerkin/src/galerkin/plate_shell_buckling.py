# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Linear buckling of supported plates, laminated plates and shells under a membrane prestress.

(K + factor K_sigma(N0)) x = 0 with K of galerkin.mindlin_plate, galerkin.laminated_plate and galerkin.shell and
K_sigma from 1/2 int N0 : (grad v (x) grad v) over the displacement components v. N0 is given
(``membrane_force_per_width``) or, on shells, solved from the loads by the static solver. A load factor multiplies
every given load. Every load keeps its direction while the structure buckles, a pressure too: a pressure that
follows the surface is not modelled, and the ``pressure_load`` argument makes the caller say so.

These are the bifurcation loads of the perfect geometry. Imperfections are not modelled: an axially compressed
cylinder can collapse far below its linear buckling load.

SI units, keyword-only registry names. docs/packages/galerkin/plate_shell_buckling.md holds the contract.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _plate_shell_pencil as _p
from . import shell as _sh
from ._plate_common import SEVEN_RULE, strain_forces
from ._public import ResultSurface
from .core.checks import positive_integer

__all__ = ["PlateBucklingResult", "ShellBucklingResult", "solve_plate_buckling", "solve_laminated_plate_buckling",
           "solve_shell_buckling", "solve_laminated_shell_buckling"]

#: a prestress whose largest compression is below this fraction of its largest force compresses nothing
TENSION = 1e-9


@dataclass(frozen=True, eq=False)
class PlateBucklingResult(ResultSurface):
    """Ascending positive load_factor and the modes, scaled so that the largest displacement component is +1.

    buckling_displacement (mode, N + E, 3) [u_x, u_y, w] at the vertices, then the midpoints of ``edges``;
    buckling_rotation (mode, N + E, 2) beta (1/m). reversed_load_factor: the negative factor of smallest magnitude
    when that is no larger than load_factor[0] (the reversed load buckles the plate at least as early), else nan.
    membrane_force_per_width (T, 3) [N_xx, N_yy, N_xy] is the prestress averaged over each triangle (N/m).
    relative_residual: |K x + f K_sigma x| / (|K x| + |f K_sigma x|), f the factor; it can be large for a very thin
    structure, whose forces are small differences, while the factor is right. rounding_error_estimate: what rounding
    leaves in each load factor, relative; it says nothing about the mesh."""
    UNITS = MappingProxyType({"load_factor": "1", "reversed_load_factor": "1", "buckling_displacement": "1",
                              "buckling_rotation": "1/m", "membrane_force_per_width": "N/m",
                              "relative_residual": "1", "rounding_error_estimate": "1"})
    BASIS = "3d"

    load_factor: np.ndarray
    reversed_load_factor: float
    buckling_displacement: np.ndarray
    buckling_rotation: np.ndarray
    membrane_force_per_width: np.ndarray
    edges: np.ndarray
    relative_residual: np.ndarray
    rounding_error_estimate: np.ndarray


@dataclass(frozen=True, eq=False)
class ShellBucklingResult(ResultSurface):
    """As PlateBucklingResult in global axes, the rotation a rotation vector (mode, N + E, 3).

    membrane_force_per_width (T, 3) [N_11, N_22, N_12] is in each facet's ``frame`` (rows e1, e2, n).
    pressure_load is "fixed_direction" when a pressure was among the loads, else None."""
    UNITS = PlateBucklingResult.UNITS
    BASIS = "3d"

    load_factor: np.ndarray
    reversed_load_factor: float
    buckling_displacement: np.ndarray
    buckling_rotation: np.ndarray
    membrane_force_per_width: np.ndarray
    frame: np.ndarray
    edges: np.ndarray
    relative_residual: np.ndarray
    rounding_error_estimate: np.ndarray
    pressure_load: str | None


def _at_points(value, points, shape, name):
    """Values (Q, *shape) of a constant or a callable at the points (Q, d) in m."""
    if callable(value):
        out = np.asarray(value(points), dtype=float)
        if out.shape != (len(points), *shape):
            raise ValueError(f"{name} callable must return shape (Q, {', '.join(map(str, shape))}) for Q points")
    else:
        out = np.asarray(value, dtype=float)
        if out.shape != shape:
            raise ValueError(f"{name} must have shape {shape}, or be a callable of the points")
        out = np.broadcast_to(out, (len(points), *shape))
    if not np.all(np.isfinite(out)):
        raise ValueError(f"{name} must be finite")
    return out


def _plate_force(model, value):
    """(T, 7, 3) scaled membrane force of a plate."""
    points = np.einsum("qa,tac->tqc", SEVEN_RULE[0], model.geo.x) * model.length
    n = _at_points(value, points.reshape(-1, 2), (3,), "membrane_force_per_width")
    return n.reshape(len(points), -1, 3) / (model.modulus * model.length)


def _shell_force(model, value):
    """(T, 7, 3) scaled membrane force in the facet frames of a symmetric tensor field in global axes."""
    geo = model.geo
    points = np.einsum("qa,tac->tqc", SEVEN_RULE[0], geo.nodes3[geo.tri]) * model.length
    n = _at_points(value, points.reshape(-1, 3), (3, 3), "membrane_force_per_width").reshape(len(points), -1, 3, 3)
    if np.max(np.abs(n - np.swapaxes(n, -1, -2))) > 1e-12 * np.max(np.abs(n), initial=0.0):
        raise ValueError("membrane_force_per_width must be symmetric")
    e = geo.frame[:, :2]
    f = np.einsum("tai,tqij,tbj->tqab", e, n, e)
    return np.stack([f[..., 0, 0], f[..., 1, 1], f[..., 0, 1]], axis=-1) / (model.modulus * model.length)


def _solve(model, force, count, **extra):
    size = np.max(np.abs(force), initial=0.0)
    if not np.isfinite(size):
        raise ValueError("the prestress is not finite")
    if size == 0.0:
        raise ValueError("the prestress is zero: there is no buckling load")
    mean, half = 0.5 * (force[..., 0] + force[..., 1]), 0.5 * (force[..., 0] - force[..., 1])
    if np.min(mean - np.hypot(half, force[..., 2])) >= -TENSION * size:
        raise ValueError("no positive load factor: the prestress is nowhere compressive")
    unit = force / size
    factor, x, residual, reverse, estimate = _p.load_factors(model, _p.geometric_matrix(model, unit), count)
    displacement, rotation, _ = model.fields(x)
    average = np.einsum("q,tqa->ta", SEVEN_RULE[1], force) * (model.modulus * model.length)
    kind = ShellBucklingResult if model.kind == "shell" else PlateBucklingResult
    return kind(load_factor=factor / size, reversed_load_factor=reverse / size, buckling_displacement=displacement,
                buckling_rotation=rotation, membrane_force_per_width=average, edges=model.geo.edges.copy(),
                relative_residual=residual, rounding_error_estimate=estimate, **extra)


def solve_plate_buckling(mesh, *, youngs_modulus, poisson_ratio, thickness, membrane_force_per_width,
                         shear_correction_factor=5.0 / 6.0, supports=None, mode_count=1) -> PlateBucklingResult:
    """The lowest positive load factors of an isotropic Reissner-Mindlin plate on a galerkin.Mesh (m).

    ``membrane_force_per_width``: the in-plane force [N_xx, N_yy, N_xy] (N/m, tension positive) that a factor of one
    stands for, (3,) or callable(points (Q, 2)) -> (Q, 3); it is not checked for equilibrium. The other inputs are
    those of galerkin.mindlin_plate.solve_mindlin_plate. Only the deflection enters the prestress term."""
    _p.refuse("solve_plate_buckling", youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
              membrane_force_per_width=membrane_force_per_width, shear_correction_factor=shear_correction_factor,
              mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    model, _ = _p.plate_model(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
                              shear_correction_factor=shear_correction_factor, supports=supports)
    return _solve(model, _plate_force(model, membrane_force_per_width), count)


def solve_laminated_plate_buckling(mesh, *, layers, membrane_force_per_width, shear_correction_factor=5.0 / 6.0,
                                   supports=None, membrane_supports=None, held=None,
                                   mode_count=1) -> PlateBucklingResult:
    """The lowest positive load factors of a laminated plate (plies and supports of galerkin.laminated_plate) under
    ``membrane_force_per_width`` (as in solve_plate_buckling). The in-plane displacement is an unknown, and must
    then be supported, when B couples it to bending or ``membrane_supports`` or ``held`` name it. The plate is taken
    to stay flat until it buckles; an unsymmetric stack bends from the start unless its edges prevent that."""
    _p.refuse("solve_laminated_plate_buckling", membrane_force_per_width=membrane_force_per_width,
              shear_correction_factor=shear_correction_factor, mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    return _solve(*_laminated_plate(mesh, layers=layers, membrane_force_per_width=membrane_force_per_width,
                                    shear_correction_factor=shear_correction_factor, supports=supports,
                                    membrane_supports=membrane_supports, held=held), count)


def _laminated_plate(mesh, *, layers, membrane_force_per_width, shear_correction_factor, supports=None, membrane_supports=None,
                     held=None):
    """The model and its scaled membrane force."""
    model = _p.laminated_plate_model(mesh, layers=layers, shear_correction_factor=shear_correction_factor,
                                     supports=supports, membrane_supports=membrane_supports, held=held)
    return model, _plate_force(model, membrane_force_per_width)


def _line_load(model, line_force_density):
    """Scaled load vector of forces per length on tagged edges: P2-consistent, vertices and midpoints."""
    geo, mesh = model.geo, model.mesh
    nn = len(geo.nodes3)
    index = {(int(a), int(b)): i for i, (a, b) in enumerate(geo.edges)}
    s = 0.5 + np.sqrt(0.15) * np.array([-1.0, 0.0, 1.0])
    w = np.array([5.0, 8.0, 5.0]) / 18.0
    shape = np.stack([(1 - s) * (1 - 2 * s), s * (2 * s - 1), 4 * s * (1 - s)], axis=1)
    load = np.zeros((geo.n_p2, 6))
    for tag, value in line_force_density.items():
        if tag not in mesh.boundary_edges:
            raise ValueError(f"line_force_density: unknown boundary_edges tag {tag!r}")
        e = mesh.boundary_edges[tag]
        try:
            middle = np.array([nn + index[(min(a, b), max(a, b))] for a, b in e.tolist()])
        except KeyError as exc:
            raise ValueError(f"line_force_density: boundary edge {exc.args[0]} is not an edge of the mesh") from None
        a, b = geo.nodes3[e[:, 0]], geo.nodes3[e[:, 1]]
        points = a[:, None] + s[None, :, None] * (b - a)[:, None]
        q = _at_points(value, points.reshape(-1, 3) * model.length, (3,), f"line_force_density[{tag!r}]")
        part = np.einsum("q,qi,eqc,e->eic", w, shape, q.reshape(len(e), 3, 3), np.linalg.norm(b - a, axis=1))
        np.add.at(load[:, :3], np.column_stack([e, middle]), part / (model.modulus * model.length))
    return load.ravel()


def _shell_prestress(model, *, membrane_force_per_width, gauge_pressure, pressure_load, traction, force,
                     line_force_density, held, held_vertices, prestress_held, prestress_held_vertices):
    loads = {"gauge_pressure": gauge_pressure, "traction": traction, "force": force,
             "line_force_density": line_force_density}
    given = [name for name, value in loads.items() if value is not None]
    if membrane_force_per_width is not None:
        if given or prestress_held is not None or prestress_held_vertices is not None:
            raise ValueError("give either membrane_force_per_width or loads (with their prestress supports), not both")
        return _shell_force(model, membrane_force_per_width)
    if not given:
        raise ValueError("the prestress is zero: there is no buckling load (give membrane_force_per_width, a pressure, "
                         "a traction, a force or a line_force_density)")
    for name in ("force", "line_force_density"):
        if loads[name] is not None and not isinstance(loads[name], Mapping):
            raise ValueError(f"{name} must be a mapping")
    length, modulus = model.length, model.modulus

    def scaled(value, name, shape):
        if value is None:
            return None
        if callable(value):
            return lambda p: _at_points(value, p * length, shape, name) / modulus
        return _at_points(value, np.zeros((1, 3)), shape, name)[0] / modulus

    if prestress_held is None and prestress_held_vertices is None:
        prestress_held, prestress_held_vertices = held, held_vertices
    forces = {v: np.asarray(f, dtype=float) / (modulus * length ** 2) for v, f in (force or {}).items()}
    line = None if line_force_density is None else _line_load(model, line_force_density)
    a_t, b_t, d_t, s_t, ke = model.section
    element = strain_forces(model.geo, d_t, s_t, membrane=a_t, coupling=b_t, drilling=a_t[:, 2, 2])
    x, *_ = _sh.solve_loaded(model.mesh, model.geo, ke, model.local, element, line, scaled(gauge_pressure, "gauge_pressure", ()),
                       scaled(traction, "traction", (3,)), forces, prestress_held, None, prestress_held_vertices)
    return _p.membrane_force(model, x)


def _check_pressure(gauge_pressure, pressure_load):
    if gauge_pressure is None:
        if pressure_load is not None:
            raise ValueError("pressure_load needs a gauge_pressure")
    elif pressure_load != "fixed_direction":
        raise ValueError('a gauge_pressure needs pressure_load="fixed_direction": the pressure keeps its direction as '
                         "the shell buckles. A pressure that follows the surface is not modelled and can buckle the "
                         "shell at a lower load (a long cylinder under external pressure: 3/4 of the factor found here)")


_SHELL_LOADS = """
    The prestress is either ``membrane_force_per_width`` (N/m, tension positive: a symmetric (3, 3) tensor in global
    axes, or callable(points (Q, 3)) -> (Q, 3, 3), projected on each facet and not checked for equilibrium) or the
    static solution of the loads: gauge_pressure, traction and force as in galerkin.shell.solve_shell, and
    ``line_force_density`` {tag: (3,) N/m or callable(points) -> (Q, 3)} on tagged edges. ``held`` and
    ``held_vertices`` are the buckling supports, ``prestress_held`` and ``prestress_held_vertices`` those of the
    static solution (default: the same).

    Loads keep their direction. With a gauge_pressure, ``pressure_load="fixed_direction"`` must say so: a pressure
    that follows the surface can buckle a shell earlier (a long cylinder at 3/4 of the factor found here).
    The factors are those of the perfect shell; imperfections can lower the real load a great deal."""


def solve_shell_buckling(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor=5.0 / 6.0,
                         membrane_force_per_width=None, gauge_pressure=None, pressure_load=None, traction=None,
                         force=None, line_force_density=None, held=None, held_vertices=None, prestress_held=None,
                         prestress_held_vertices=None, mode_count=1) -> ShellBucklingResult:
    """The lowest positive load factors of an isotropic shell on a galerkin.mesh.ShellMesh (m)."""
    _p.refuse("solve_shell_buckling", youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
              shear_correction_factor=shear_correction_factor, membrane_force_per_width=membrane_force_per_width,
              gauge_pressure=gauge_pressure, traction=traction, force=force, line_force_density=line_force_density,
              mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    _check_pressure(gauge_pressure, pressure_load)
    model, n = _isotropic_shell(mesh, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, thickness=thickness,
                                shear_correction_factor=shear_correction_factor, held=held, held_vertices=held_vertices,
                                membrane_force_per_width=membrane_force_per_width, gauge_pressure=gauge_pressure,
                                pressure_load=pressure_load, traction=traction, force=force,
                                line_force_density=line_force_density, prestress_held=prestress_held,
                                prestress_held_vertices=prestress_held_vertices)
    return _solve(model, n, count, frame=model.geo.frame.copy(), pressure_load=pressure_load)


def _isotropic_shell(mesh, *, youngs_modulus, poisson_ratio, thickness, shear_correction_factor, held=None, held_vertices=None,
                     **state):
    """The model and its scaled membrane force."""
    section = (_p.positive(youngs_modulus, "youngs_modulus"), _p.poisson(poisson_ratio),
               _p.positive(thickness, "thickness"), _p.positive(shear_correction_factor, "shear_correction_factor"))
    model = _p.shell_model(mesh, held=held, held_vertices=held_vertices, isotropic=section)
    loads = dict.fromkeys(("membrane_force_per_width", "gauge_pressure", "pressure_load", "traction", "force",
                           "line_force_density", "prestress_held", "prestress_held_vertices"))
    return model, _shell_prestress(model, held=held, held_vertices=held_vertices, **{**loads, **state})


def solve_laminated_shell_buckling(mesh, *, layers, material_axis, shear_correction_factor=5.0 / 6.0,
                                   membrane_force_per_width=None, gauge_pressure=None, pressure_load=None,
                                   traction=None, force=None, line_force_density=None, held=None, held_vertices=None,
                                   prestress_held=None, prestress_held_vertices=None,
                                   mode_count=1) -> ShellBucklingResult:
    """The lowest positive load factors of a laminated shell (``layers`` and ``material_axis`` of
    galerkin.shell.solve_laminated_shell)."""
    _p.refuse("solve_laminated_shell_buckling", material_axis=material_axis,
              shear_correction_factor=shear_correction_factor, membrane_force_per_width=membrane_force_per_width,
              gauge_pressure=gauge_pressure, traction=traction, force=force, line_force_density=line_force_density,
              mode_count=mode_count)
    count = positive_integer(mode_count, "mode_count")
    _check_pressure(gauge_pressure, pressure_load)
    model, n = _laminated_shell(mesh, layers=layers, material_axis=material_axis, shear_correction_factor=shear_correction_factor,
                                membrane_force_per_width=membrane_force_per_width, gauge_pressure=gauge_pressure,
                                pressure_load=pressure_load, traction=traction, force=force,
                                line_force_density=line_force_density, held=held, held_vertices=held_vertices,
                                prestress_held=prestress_held, prestress_held_vertices=prestress_held_vertices)
    return _solve(model, n, count, frame=model.geo.frame.copy(), pressure_load=pressure_load)


def _laminated_shell(mesh, *, layers, material_axis, shear_correction_factor, membrane_force_per_width=None, gauge_pressure=None,
                     pressure_load=None, traction=None, force=None, line_force_density=None, held=None, held_vertices=None,
                     prestress_held=None, prestress_held_vertices=None):
    """The model and its scaled membrane force."""
    model = _p.shell_model(mesh, held=held, held_vertices=held_vertices,
                           laminate=(layers, material_axis, shear_correction_factor))
    return model, _shell_prestress(model, membrane_force_per_width=membrane_force_per_width, gauge_pressure=gauge_pressure,
                                   pressure_load=pressure_load, traction=traction, force=force,
                                   line_force_density=line_force_density, held=held, held_vertices=held_vertices,
                                   prestress_held=prestress_held, prestress_held_vertices=prestress_held_vertices)


def buckles_below(mesh, inputs, load_factor):
    """Whether a laminated plate or shell has a positive load factor below ``load_factor``, or None when rounding hides it: one
    factorization, however many loads crowd above. ``inputs``: those of the solver of a laminate in this module."""
    state = _laminated_shell if "material_axis" in inputs else _laminated_plate
    model, force = state(mesh, **{"shear_correction_factor": 5.0 / 6.0, **{k: v for k, v in inputs.items() if k != "mode_count"}})
    size = np.max(np.abs(force), initial=0.0)
    found = _p.factors_below(model, _p.geometric_matrix(model, force / size), load_factor * size)
    return None if found is None else found > 0


def estimated_load_factor(mesh, inputs):
    """The lowest positive load factor of a shell from a short Lanczos run, or None where that cannot tell: at or above the one
    that is solved, by far less than a percent where the loads crowd together, for a fraction of the time. ``inputs``: those of
    ``solve_shell_buckling`` or ``solve_laminated_shell_buckling``."""
    state = _laminated_shell if "material_axis" in inputs else _isotropic_shell
    model, force = state(mesh, **{"shear_correction_factor": 5.0 / 6.0, **{k: v for k, v in inputs.items() if k != "mode_count"}})
    size = np.max(np.abs(force), initial=0.0)
    found = _p.estimated_lowest_factor(model, _p.geometric_matrix(model, force / size)) if size > 0.0 else None
    return None if found is None else found / size


for _function in (solve_shell_buckling, solve_laminated_shell_buckling):
    _function.__doc__ += "\n" + _SHELL_LOADS
del _function
