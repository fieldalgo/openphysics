# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Cases and gates of the flow solvers' pressure reference (galerkin._flow_residual): the smallest existing
traction-driven case of each solver's tests, shifted by a constant pressure p0 on every traction tag
(traction - p0 n), and the registered band rules H1, H1', H2 and H3 on a row of the table.

A row holds p0, the outcome (normal, silent, warned, refused or at rest), the rounding level L (from the result,
or read from the refusal's text), the Newton steps (the last step's count for a transient flow), e_u = max|u - u_0|
/ max|u_0| and e_p = max|(p - p0) - p_0| / max|p_0| against the p0 = 0 solution, and the warnings raised.
"""
import re
import sys
import warnings
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from galerkin import _flow_residual  # noqa: E402

LEVELS = (0.0, 1e3, 1e5, 1e7, 1e9, 1e11)
TOLERANCE = _flow_residual.TOLERANCE
WARN, REFUSE = 100.0, 1e4


def shifted(value, normal, p0, transient=False):
    """traction - p0 n for a constant or a callback traction of a 2D (x, y), 3D (points) or transient 3D
    (points, t) form."""
    normal = np.asarray(normal, dtype=float)
    if not callable(value):
        return tuple(np.asarray(value, dtype=float) - p0 * normal)
    if len(normal) == 2:
        return lambda x, y: np.asarray(value(x, y), dtype=float) - p0 * normal
    if transient:
        return lambda x, t: np.asarray(value(x, t), dtype=float) - p0 * normal
    return lambda x: np.asarray(value(x), dtype=float) - p0 * normal


# -- the cases: (mesh, keyword arguments, normals of the traction tags) ------------------------------------------

def channel(p0=0.0, rest=False):
    """The 2D channel of the registration (section 1): 4 x 1 m, 32 x 8 cells, rho 1, mu 0.01, no-slip walls,
    tractions p0 + 0.48 Pa at the inlet and p0 at the outlet (both p0: at rest)."""
    from galerkin.mesh import rectangle_mesh
    zero = (0.0, 0.0)
    inlet = 0.0 if rest else 0.48
    return rectangle_mesh(4.0, 1.0, 32, 8), dict(
        mass_density=1.0, dynamic_viscosity=0.01, prescribed_velocity={"top": zero, "bottom": zero},
        traction={"left": shifted((inlet, 0.0), (-1.0, 0.0), p0), "right": shifted((0.0, 0.0), (1.0, 0.0), p0)})


def axisymmetric(p0=0.0):
    """test_axisymmetric_stokes: the manufactured A3 flow at rho = 1 on the 8 x 8 grid, its exact traction on z = 1."""
    import axisymmetric_stokes_cases as ac
    u, _g, _p, force, traction = ac.manufactured(1.0, 0.05)
    return ac.grid(1.0, 1.0, 8, 8), dict(
        mass_density=1.0, dynamic_viscosity=0.05, prescribed_velocity={t: u for t in ("right", "bottom")},
        traction={"top": shifted(traction, (0.0, 1.0), p0)}, body_force_density=force,
        coordinate_system="axisymmetric")


def bingham_channel(p0=0.0):
    """test_non_newtonian_result_surface: the Bingham channel (8 cells across), creeping, its exact end tractions."""
    import non_newtonian_cases as nc
    from galerkin.non_newtonian import Bingham
    prescribed, traction = nc.channel_conditions()
    return nc.channel_mesh(8), dict(
        viscosity_model=Bingham(plastic_viscosity=1.0, yield_stress=1.0, regularization_time=100.0), mass_density=0.0,
        prescribed_velocity=prescribed, traction={"left": shifted(traction["left"], (-1.0, 0.0), p0),
                                                  "right": shifted(traction["right"], (1.0, 0.0), p0)})


def _plane(x, sign):
    p = 2.0 - x[:, 0]
    return sign * np.column_stack([-p, (1 - 2 * x[:, 1]) / 2, 0 * p])


PLANE_WALLS = {"y0": (0.0, 0.0, 0.0), "y1": (0.0, 0.0, 0.0), "z0": (None, None, 0.0), "z1": (None, None, 0.0)}


def plane3d(p0=0.0, rest=False):
    """test_navier_stokes3d (V2, case P): plane Poiseuille in a 2 x 1 x 0.5 box of 4 x 2 x 1 cells, mu 1, rho 0,
    its tractions on x0 and x1 (both -p0 n only: at rest)."""
    from galerkin.mesh3d import box_mesh
    def end(sign):
        return lambda x: (0 * x if rest else _plane(x, sign)) - p0 * np.array([sign, 0.0, 0.0])
    return box_mesh(2.0, 1.0, 0.5, 4, 2, 1), dict(
        mass_density=0.0, dynamic_viscosity=1.0, prescribed_velocity=PLANE_WALLS,
        traction={"x0": end(-1.0), "x1": end(+1.0)})


def plane3d_gmres(p0=0.0):
    """test_navier_stokes3d_krylov: the extruded plane Poiseuille flow in a 2 x 1 x 1 box of 8 x 8 x 8 cells,
    rho 1, mu 0.05, solver="gmres"."""
    from galerkin.mesh3d import box_mesh
    def end(sign):
        return lambda x: _plane(x, sign) - p0 * np.array([sign, 0.0, 0.0])
    return box_mesh(2.0, 1.0, 1.0, 8, 8, 8), dict(
        mass_density=1.0, dynamic_viscosity=0.05, prescribed_velocity=PLANE_WALLS,
        traction={"x0": end(-1.0), "x1": end(+1.0)}, solver="gmres")


def beltrami3d(p0=0.0):
    """test_transient_navier_stokes3d: the transient Beltrami flow TB on n = 2 (4 steps), its exact traction on z1."""
    import test_transient_navier_stokes3d as tb
    import test_navier_stokes3d as steady
    steps = tb.tb_steps(2)
    return tb.tb_mesh(2), dict(
        mass_density=tb.RHO, dynamic_viscosity=tb.MU, time=np.linspace(0.0, tb.T, steps + 1),
        initial_velocity=steady.beltrami_velocity, prescribed_velocity={"walls": tb.tb_velocity},
        traction={"z1": shifted(tb.tb_traction_z1, (0.0, 0.0, 1.0), p0, transient=True)})


#: solvers of the registration's section 3 whose tests hold no traction case (stated in the table, not invented)
NO_TRACTION = {
    "transient_navier_stokes": "its tests hold no traction case",
    "transient_navier_stokes (moving mesh)": "its tests hold no traction case",
    "level_set": "solve_two_phase_flow takes no traction",
    "fsi (steady and transient)": "the coupled solvers take no traction",
}


# -- one row -------------------------------------------------------------------------------------------------------

@dataclass
class Row:
    p0: float
    outcome: str
    level: float
    steps: int = None
    e_u: float = None
    e_p: float = None
    warnings: list = field(default_factory=list)
    message: str = ""
    at_rest: bool = False


def _steady(solve, case, p0):
    mesh, kwargs = case(p0)
    result = solve(mesh, **kwargs)
    return (np.asarray(result.velocity), np.asarray(result.pressure), result.iteration_count,
            float(result.rounding_level), None)


def ns2d(case, p0):
    from galerkin import navier_stokes as ns
    mesh, kwargs = case(p0)
    problem, u, pressure, _m, _r, history = ns._solve(mesh, **kwargs)
    return u, pressure, len(history), float(problem.rounding_level), problem.rounding.at_rest


def nn2d(case, p0):
    from galerkin import non_newtonian as nn
    mesh, kwargs = case(p0)
    problem, u, pressure, _m, history, _stages, _newtonian = nn._solve(mesh, **kwargs)
    state = getattr(problem, "accepted", None) or problem.rounding
    return u, pressure, len(history), float(problem.rounding_level), state.at_rest


def ns3d(case, p0):
    from galerkin import navier_stokes3d as ns3
    from galerkin.navier_stokes3d import solve_navier_stokes_3d
    captured = {}
    original = ns3._iterate

    def spy(system, *args, **kwargs):
        out = original(system, *args, **kwargs)
        captured["state"] = system.rounding
        return out
    ns3._iterate = spy
    try:
        u, p, steps, level, _ = _steady(solve_navier_stokes_3d, case, p0)
    finally:
        ns3._iterate = original
    return u, p, steps, level, captured["state"].at_rest


def tns3d(case, p0):
    from galerkin import transient_navier_stokes3d as tns3
    mesh, kwargs = case(p0)
    _mesh, problem, _t, velocities, pressures, _f, _finals, counts = tns3._solve(mesh, **kwargs)
    return velocities, pressures, counts[-1], float(problem.rounding_level), problem.system.rounding.at_rest


RUNNERS = {"navier_stokes": (ns2d, channel), "navier_stokes axisymmetric": (ns2d, axisymmetric),
           "non_newtonian": (nn2d, bingham_channel), "navier_stokes3d direct": (ns3d, plane3d),
           "navier_stokes3d gmres": (ns3d, plane3d_gmres), "transient_navier_stokes3d": (tns3d, beltrami3d)}

_LEVEL = re.compile(r"rounding_level ([0-9.e+-]+)")


def row(name, p0, reference=None):
    """The row of solver ``name`` at p0 (reference: the p0 = 0 row's (u, p) arrays, kept in row.reference)."""
    runner, case = RUNNERS[name]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            u, p, steps, level, at_rest = runner(case, p0)
        except ValueError as refusal:
            text = str(refusal)
            found = _LEVEL.search(text)
            out = Row(p0, "refused", float(found.group(1)) if found else float("nan"), message=text)
            out.warnings = [w for w in caught if issubclass(w.category, _flow_residual.FlowRoundingWarning)]
            return out
    flow_warnings = [w for w in caught if issubclass(w.category, _flow_residual.FlowRoundingWarning)]
    out = Row(p0, "", level, steps, warnings=flow_warnings, at_rest=at_rest)
    out.u, out.p = u, p
    if reference is not None:
        u0, p_0 = reference
        out.e_u = float(np.max(np.abs(u - u0)) / np.max(np.abs(u0)))
        out.e_p = float(np.max(np.abs((p - p0) - p_0)) / np.max(np.abs(p_0)))
    else:
        out.e_u = out.e_p = 0.0
    if at_rest:
        out.outcome = "at rest"
    elif flow_warnings:
        out.outcome = "warned"
    else:
        out.outcome = "normal" if level <= 1 else "silent"
    return out


def table(name, levels=LEVELS):
    rows, reference = [], None
    for p0 in levels:
        r = row(name, p0, reference)
        if reference is None:
            reference = (r.u, r.p)
        rows.append(r)
    return rows


def band_problems(r):
    """The registered band rules H1, H1', H2 and H3 that the row breaks (empty: it meets them)."""
    out = []
    bound = max(1e-8, 1e2 * TOLERANCE * r.level)
    if r.outcome == "refused":
        if not r.level > REFUSE:
            out.append(f"H3: refused at L = {r.level:.3g} (not above {REFUSE:g})")
        return out
    if r.at_rest:
        return out
    if r.level > REFUSE:
        out.append(f"H3: L = {r.level:.3g} > {REFUSE:g} returned a result")
    elif r.level > WARN:
        if len(r.warnings) != 1:
            out.append(f"H2: {len(r.warnings)} FlowRoundingWarnings at L = {r.level:.3g} (one registered)")
        elif f"rounding_level {r.level:.3g}" not in str(r.warnings[0].message):
            out.append(f"H2: the warning does not state L = {r.level:.3g}")
        if r.e_u > bound or r.e_p > bound:
            out.append(f"H2: e_u {r.e_u:.2e}, e_p {r.e_p:.2e} above {bound:.1e}")
    elif r.level > 1:
        if r.warnings:
            out.append(f"H1': a warning at L = {r.level:.3g}")
        if r.e_u > bound or r.e_p > bound:
            out.append(f"H1': e_u {r.e_u:.2e}, e_p {r.e_p:.2e} above {bound:.1e}")
    else:
        if r.warnings:
            out.append(f"H1: a warning at L = {r.level:.3g}")
        if r.e_u > 1e-8 or r.e_p > 1e-8:
            out.append(f"H1: e_u {r.e_u:.2e}, e_p {r.e_p:.2e} above 1e-8")
    return out


def markdown(name, rows):
    lines = []
    for r in rows:
        fmt = (lambda v: "-" if v is None else f"{v:.1e}")
        steps = "-" if r.steps is None else str(r.steps)
        lines.append(f"| {name} | {r.p0:.0e} | {r.level:.2g} | {steps} | {fmt(r.e_u)} | {fmt(r.e_p)} | {r.outcome} |")
    return lines


def hydrostatic(gravity=True):
    """H5: the registration's channel with gravity across its 1 m depth, rho = 1e3; mu = 10 and a 480 Pa drop keep
    its Reynolds number and velocity (nu and the drop per density as in section 1). With gravity the tractions
    carry the hydrostatic pressure rho g (1 - y), which the body force balances; without, the same flow."""
    from galerkin.mesh import rectangle_mesh
    rho, g = 1e3, 9.81
    head = (lambda y: rho * g * (1.0 - y)) if gravity else (lambda y: 0.0 * y)
    zero = (0.0, 0.0)
    return rectangle_mesh(4.0, 1.0, 32, 8), dict(
        mass_density=rho, dynamic_viscosity=10.0, prescribed_velocity={"top": zero, "bottom": zero},
        body_force_density=(0.0, -rho * g) if gravity else None,
        traction={"left": lambda x, y: np.stack([480.0 + head(y), 0 * y], -1),
                  "right": lambda x, y: np.stack([-head(y), 0 * y], -1)})
