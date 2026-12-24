# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The elastic path of a laminated shell with large displacements and rotations, through buckling.

Import this submodule explicitly; docs/packages/galerkin/shell_path.md holds the contract. The facets of galerkin.shell
follow the motion of the shell (corotational; strains stay small). The loads or the prescribed values grow with a load
factor, by arc length through limit points or by given load factors; temperatures are held.

Every state carries the number of negative eigenvalues of its stiffness: 0 means that the state is stable, more that a real
shell has left the path before it. A perfect shell under a perfect load does not leave its symmetric path by itself: give it
an imperfection (``imperfect_mesh``) to follow the buckled shape.

SI units, keyword-only registry names. JAX or PyTorch values raise TypeError.
"""
from __future__ import annotations

import warnings
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

import numpy as np

from . import _laminate_common
from . import _shell_corotational as _co
from . import _shell_path_steps as _steps
from . import shell as _sh
from ._plate_common import bending_operator
from ._public import ResultSurface, refuse_text
from .mesh import ShellMesh

__all__ = ["ShellPath", "ShellCriticalPoint", "ShellPathWarning", "imperfect_mesh", "solve_laminated_shell_path"]

#: the path of the temperatures takes at most this many steps
HEATING_STEPS = 400
#: limits that bring a warning: strain, and rotation of a point against its facet (rad)
STRAIN, RELATIVE = 0.02, 0.1


class ShellPathWarning(UserWarning):
    """The path is unstable, unsure, incomplete or outside the range of the theory."""


@dataclass(frozen=True)
class ShellCriticalPoint(ResultSurface):
    """A point of the path where its number of negative eigenvalues changes, between two states ``step`` and ``step`` + 1.

    ``kind``: "limit" (the load factor turns), "bifurcation" (it does not: another shape branches off), or "both". At given
    ``load_factors`` the load cannot turn, so the two look the same: "limit or bifurcation".
    ``load_factors``: those of the two states; ``negative_eigenvalue_counts`` before and after."""
    UNITS = MappingProxyType({"load_factors": "1"})
    BASIS = "3d"

    kind: str
    step: int
    load_factors: tuple
    negative_eigenvalue_counts: tuple


@dataclass(frozen=True)
class ShellPath(ResultSurface):
    """The states of a path (S, the first at load factor 0), points as in galerkin.shell.ShellResult: vertices, then the
    midpoints of ``edges``.

    ``displacement`` and ``rotation`` (S, N + E, 3) in global axes, the rotation as one rotation vector.
    ``negative_eigenvalue_count`` (S,): 0 where the state is stable, else the path is one that a real shell has left.
    Under ``prescribed`` values stable means: while those values are held.
    ``critical_points``: every change of it. ``temperature_critical_points``: the same on the way to the full temperatures,
    before the loads; there the load factors are fractions of the temperatures. ``unstable_from``: the load factor of the first unstable state, or None.
    ``unsure_steps``: steps (by their end) that kept failing the continuity test, so the path may have changed branch there, or
    whose end has a count that is not certain.
    ``came_back``: (state, earlier state) where the path first returned to a state it had left, or None.
    ``highest_stable_load_factor``: the load factor of largest size, with its sign, before the first unstable state and before
    the first unsure step: behind such a step the shell may be on a branch that it reaches only by a jump.

    ``membrane_force_per_width``, ``moment_per_width`` and ``shear_force_per_width`` (S, T, 3 or 2) are at the centroids in
    each facet's turned frame; ``support_force`` {tag or vertex: (S, 3)} is what a support exerts on the shell and
    ``support_moment`` its moment about the origin, both on the deformed shell. ``strain_energy`` (S,) leaves out the
    constant energy of a fully held shell at its temperatures. ``largest_strain`` and ``largest_facet_rotation`` (S,) tell how
    far the theory is stretched: small strain, and small rotation of a point against its facet.

    ``end``: "stop_load_factor", "stop_displacement", "load_factors" (all solved), "step_limit" or "not_converged";
    ``end_reason`` in words."""
    UNITS = MappingProxyType({"load_factor": "1", "displacement": "m", "rotation": "rad", "membrane_force_per_width": "N/m",
                              "moment_per_width": "N", "shear_force_per_width": "N/m", "support_force": "N",
                              "support_moment": "N m", "strain_energy": "J", "largest_strain": "1",
                              "largest_facet_rotation": "rad", "unstable_from": "1", "highest_stable_load_factor": "1"})
    BASIS = "3d"
    PER_DEPTH_KIND = "forces"

    load_factor: np.ndarray
    displacement: np.ndarray
    rotation: np.ndarray
    edges: np.ndarray
    membrane_force_per_width: np.ndarray
    moment_per_width: np.ndarray
    shear_force_per_width: np.ndarray
    support_force: Mapping
    support_moment: Mapping
    strain_energy: np.ndarray
    negative_eigenvalue_count: np.ndarray
    critical_points: tuple
    temperature_critical_points: tuple
    unstable_from: float | None
    highest_stable_load_factor: float
    unsure_steps: tuple
    came_back: tuple | None
    largest_strain: np.ndarray
    largest_facet_rotation: np.ndarray
    end: str
    end_reason: str


def imperfect_mesh(mesh, *, displacement, imperfection_amplitude) -> ShellMesh:
    """The shell with its vertices moved along ``displacement`` (N or N + E, 3), such as a mode of
    galerkin.plate_shell_buckling, scaled so that the largest move is ``imperfection_amplitude`` (m). The new shape is free of
    stress."""
    refuse_text("displacement", displacement)
    refuse_text("imperfection_amplitude", imperfection_amplitude)
    if not isinstance(mesh, ShellMesh):
        raise ValueError("imperfect_mesh needs a galerkin.mesh.ShellMesh")
    shape, size = np.asarray(displacement, dtype=float), float(imperfection_amplitude)
    if shape.ndim != 2 or shape.shape[1] != 3 or len(shape) < len(mesh.nodes) or not np.all(np.isfinite(shape)):
        raise ValueError(f"displacement must be finite, of shape ({len(mesh.nodes)} vertices or more, 3)")
    shape = shape[:len(mesh.nodes)]
    largest = float(np.linalg.norm(shape, axis=1).max())
    if not np.isfinite(size) or largest == 0.0:
        raise ValueError("imperfection_amplitude must be finite and displacement not zero everywhere")
    return ShellMesh(mesh.nodes + shape * (size / largest), mesh.triangles, mesh.boundary_edges)


def solve_laminated_shell_path(mesh, *, layers, material_axis, shear_correction_factor=5.0 / 6.0, gauge_pressure=None,
                               pressure_load=None, traction=None, force=None, temperature_change=None,
                               temperature_gradient=None, held=None, prescribed=None, held_vertices=None,
                               load_factors=None, first_load_factor_step=None, largest_step=None, stop_load_factor=1.0,
                               stop_displacement=None, step_limit=None) -> ShellPath:
    """Follow a laminated shell through large displacements and rotations, past limit points and buckling.

    ``layers``, ``material_axis``, loads, supports and temperatures as in galerkin.shell.solve_laminated_shell; one
    IsotropicPly is an isotropic shell. A load factor scales the loads or the prescribed values, not both; temperatures act in
    full from the start. All loads keep their direction and act on the undeformed area; a pressure needs
    ``pressure_load="fixed_direction"`` to say so. A held or prescribed rotation component is one of the rotation vector.

    Without ``load_factors`` the path is followed by arc length, first to the load factor ``first_load_factor_step``, then with
    steps up to ``largest_step`` (m; default: the thickness, or 1/200 of the shell's size if that is more), until
    ``stop_load_factor`` (None: no such stop),
    ``stop_displacement`` = (vertex, "ux" | "uy" | "uz", m) or ``step_limit`` steps. With ``load_factors`` it is solved at
    these, in shorter steps where needed; that cannot pass a limit point.

    Warns (``ShellPathWarning``) when the path becomes unstable, when a step may have changed branch, when it ends early and
    when strains or rotations exceed what the facets describe."""
    caller = "solve_laminated_shell_path"
    _sh.check_laminated(mesh, material_axis, (shear_correction_factor, gauge_pressure, traction, force, prescribed,
                                               temperature_change, temperature_gradient), caller)
    if gauge_pressure is not None and pressure_load != "fixed_direction":
        raise ValueError('a pressure keeps its direction here and does not follow the surface: say so with '
                         'pressure_load="fixed_direction"')
    if gauge_pressure is None and pressure_load is not None:
        raise ValueError("pressure_load goes with a gauge_pressure")
    section = _sh.layer_section(layers, shear_correction_factor)
    _laminate_common.require_expansion(layers, temperature_change, temperature_gradient)
    if load_factors is not None:
        for name, value, plain in (("first_load_factor_step", first_load_factor_step, None), ("largest_step", largest_step, None),
                                   ("stop_load_factor", stop_load_factor, 1.0), ("stop_displacement", stop_displacement, None),
                                   ("step_limit", step_limit, None)):
            if value is not None and value is not plain and value != plain:
                raise ValueError(f"{name} belongs to a path by arc length: leave out load_factors, or {name}")
    first = _steps.scalar("first_load_factor_step", 0.05 if first_load_factor_step is None else first_load_factor_step, above=0.0)
    step_limit = 200 if step_limit is None else step_limit
    if isinstance(step_limit, bool) or not isinstance(step_limit, (int, np.integer)) or step_limit < 1:
        raise ValueError("step_limit must be a positive integer")
    geo = _sh.ShellGeometry(mesh)
    if load_factors is not None:
        load_factors = np.atleast_1d(_steps.numbers("load_factors", load_factors))
        if load_factors.ndim != 1 or len(load_factors) == 0 or np.any(np.diff(np.concatenate([[0.0], load_factors])) == 0):
            raise ValueError("load_factors must be a sequence, each different from the one before (the path starts at 0)")
    elif stop_load_factor is not None:
        stop_load_factor = _steps.scalar("stop_load_factor", stop_load_factor)
        if stop_load_factor == 0.0:
            raise ValueError("stop_load_factor must not be zero, where the path starts")
    stop_at = _steps.displacement_stop(stop_displacement, len(geo.nodes3))

    c, s = _sh.material_rotation(geo, material_axis)
    a_t, b_t, d_t, s_t, thermal = _sh.facet_section(c, s, section)
    stiffness, shear = _sh.laminate_local_stiffness(geo, a_t, b_t, d_t, s_t)
    heated = temperature_change is not None or temperature_gradient is not None
    heat = _sh.thermal_load(geo, None, None, 0, thermal, temperature_change, temperature_gradient) if heated \
        else np.zeros((len(geo.tri), 33))
    load, is_held, given, fixed, owner = _steps.loads_and_holds(mesh, geo, gauge_pressure, traction, force, held, prescribed,
                                                                 held_vertices, caller)
    axes, is_held, given, carried = _steps.edge_supports(geo, fixed)
    facets = _co.Facets(geo, stiffness, heat, axes)
    size = float(np.linalg.norm(np.ptp(geo.nodes3, axis=0)))
    largest = (max(section[4], size / 200.0), False) if largest_step is None else \
        (_steps.scalar("largest_step", largest_step, above=0.0), True)
    shell = _steps.Equilibrium(geo, facets, load, given, is_held, size)
    heating = _heated(shell, largest) if heated else None
    zero = np.zeros(shell.n)
    path = _steps.Path(shell, _steps.solve_state(shell, _steps.state_at(heating.states[-1].y if heated else zero, 0.0), zero, 0.0))
    reason = None
    try:
        if load_factors is not None:
            end = path.levels(load_factors)
        else:
            end = path.arc(first, largest, stop_load_factor, stop_at, int(step_limit))
    except _steps.Failed as failed:
        end = "not_converged"
        reason = f"after load factor {path.states[-1].level:.6g}: {failed}"
    reason = reason or {"stop_load_factor": f"load factor {stop_load_factor} was reached",
                        "stop_displacement": "the displacement was reached", "load_factors": "all load factors were solved",
                        "step_limit": f"step_limit = {step_limit} steps were taken; the last load factor is "
                                      f"{path.states[-1].level:.6g}"}[end]
    return _result(path, heating, carried, owner, end, reason, (a_t, b_t, d_t, s_t, thermal, shear), section[4],
                   (temperature_change, temperature_gradient))


def _heated(shell, largest):
    """The path from the free shell to its full temperatures, by the same steps as that of the loads."""
    load, given, heat, zero = shell.load, shell.given, shell.heat, np.zeros(shell.n)
    shell.drive(zero, zero, np.zeros_like(heat), heat)
    path = _steps.Path(shell, _steps.solve_state(shell, _steps.state_at(zero, 0.0), zero, 0.0))
    moves = path.base > _steps.STILL * shell.size
    try:
        if not moves:
            path.levels([1.0])                                            # held everywhere: only the stability changes
        elif path.arc(0.1, largest, 1.0, None, HEATING_STEPS) == "step_limit":
            raise _steps.Failed(f"after {HEATING_STEPS} steps")
    except _steps.Failed as failed:
        raise ValueError(f"the shell could not be brought to its temperatures, before any load: {failed}. It reached "
                         f"{path.states[-1].level:.4g} of them") from None
    shell.drive(load, given, heat, None)
    shell.facets.h = heat
    return path


def _result(path, heating, carried, owner, end, reason, sections, thickness, temperatures):
    shell, states = path.shell, path.states
    geo, facets = shell.geo, shell.facets
    a_t, b_t, d_t, s_t, thermal_t, shear = sections
    count = len(states)
    centroid = np.full((1, 3), 1.0 / 3.0)
    operator, whitney = bending_operator(geo.p2_gradients(centroid))[:, 0], geo.whitney(centroid)[:, 0]
    dt, dg = (_sh.temperature_at(geo, 0.0 if v is None else v, name, centroid) for name, v in
              zip(("temperature_change", "temperature_gradient"), temperatures))
    n0, m0, ng, mg = thermal_t
    nt, mt = dt * n0 + dg * ng, dt * m0 + dg * mg
    half = 0.5 * thickness
    y = np.array([s.y for s in states]).reshape(count, -1, 6)
    moved = np.array([facets.displacement(s.y) for s in states])
    level = np.array([s.level for s in states])
    ntri = len(geo.tri)
    membrane, moment, transverse = np.empty((count, ntri, 3)), np.empty((count, ntri, 3)), np.empty((count, ntri, 2))
    energy, strain, relative = np.empty(count), np.empty(count), np.empty(count)
    for i, state in enumerate(states):
        _, _, d, _, _, relative[i] = facets.local(state.y)
        e = np.einsum("tai,ti->ta", operator, d[:, 15:27])
        k = np.einsum("tai,ti->ta", operator, d[:, 3:15])
        gamma = -np.einsum("ta,tac->tc", np.einsum("tai,ti->ta", shear, d[:, :15]), whitney)
        product = lambda m, v: np.einsum("tab,tb->ta", m, v)               # noqa: E731
        membrane[i] = product(a_t, e) - product(b_t, k) - nt
        moment[i] = product(b_t, e) - product(d_t, k) - mt
        transverse[i] = product(s_t, gamma)
        outer = np.concatenate([e - half * k, e + half * k])
        strain[i] = (np.abs(0.5 * (outer[:, 0] + outer[:, 1])) + 0.5 * np.hypot(outer[:, 0] - outer[:, 1], outer[:, 2])).max()
        energy[i] = float(np.einsum("ti,ti->", d, 0.5 * np.einsum("tij,tj->ti", facets.k, d) - facets.h))
    force, about = _steps.support_totals(shell, states, moved, owner, carried)
    counts = np.array([s.count for s in states])
    critical, warmed = (tuple(ShellCriticalPoint(*p) for p in found) for found in
                        (path.critical(), () if heating is None else heating.critical()))
    unstable = np.flatnonzero(counts > 0)
    first = None if len(unstable) == 0 else int(unstable[0])
    stable = level[:min([count, *([] if first is None else [first]), *path.unsure[:1]])]
    highest = float(stable[np.abs(stable).argmax()]) if len(stable) else float("nan")
    _warn(path, heating, warmed, end, reason, critical, first, level, counts, strain, relative)
    return ShellPath(level, moved, y[:, :, 3:].copy(), geo.edges.copy(), membrane, moment, transverse, force,
                     about, energy, counts, critical, warmed, None if first is None else float(level[first]), highest,
                     tuple(path.unsure), path.came_back, strain, relative, end, reason)


def _warn(path, heating, warmed, end, reason, critical, first, level, counts, strain, relative):
    def say(text):
        warnings.warn(text, ShellPathWarning, stacklevel=4)

    if warmed:
        say("before any load, as the temperatures come up, the shell passes "
            + ", ".join(f"a {p.kind} at {p.load_factors[1]:.4g} of them" for p in warmed[:4])
            + ". A real shell snaps there, so the loads may find it in another state")
    if heating is not None and (heating.unsure or heating.came_back is not None):
        say("as the temperatures come up, the path may have changed branch or turned back onto itself")
    if first is not None:
        near = [p for p in critical if p.step + 1 == first]
        text = (f"the path is unstable from load factor {level[first]:.6g} on ({counts[first]} negative eigenvalues"
                + (f", a {near[0].kind} between {near[0].load_factors[0]:.6g} and {near[0].load_factors[1]:.6g}" if near else "")
                + "): a real shell leaves it there, so a higher load factor on it is not a strength")
        if near and near[0].kind != "limit":
            text += ". To follow the buckled shape, give the shell an imperfection (imperfect_mesh)" if near[0].kind != "limit or bifurcation" \
                else ". Leave out load_factors to pass a limit point; if it is a bifurcation, give the shell an imperfection (imperfect_mesh)"
        say(text)
    if path.unsure:
        say(f"at steps {', '.join(map(str, path.unsure[:5]))} the path may have changed branch: the state halfway did not lie "
            "between the two ends even for the shortest step")
    if path.came_back is not None:
        i, j = path.came_back
        say(f"state {i} came back to state {j} (load factor {level[j]:.6g}) after the path had left it: it may have turned back "
            "onto itself, or the equilibrium path may be a closed loop. Compare with a smaller largest_step")
    if end in ("not_converged", "step_limit"):
        say(f"the path ended early, {reason}")
    if strain.max() > STRAIN:
        say(f"the largest strain is {strain.max():.3g}; the facets assume small strain (up to about {STRAIN:g})")
    if relative.max() > RELATIVE:
        say(f"a point turned by {relative.max():.3g} rad against its facet: refine the mesh there (below {RELATIVE:g})")
