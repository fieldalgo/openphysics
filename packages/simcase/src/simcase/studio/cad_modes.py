# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""A ``modes`` study (cad_document_v17.md sections 3 to 6): the natural frequencies and mode shapes of the solved bodies.

``solve`` runs in the study child, on the mesh ``cad_study.Mesh`` keeps (the listed bodies' with ``bodies``), at the study's
element order: the supports as a structural study holds them, every held component at zero; the factorization's memory
counted first (``cad_fill.modes_check``) and refused with ``modes_memory`` above the run's limit; then galerkin's solve through
``simcase.solve_structural_modes3d``. The record's values, its checks and its shapes follow section 4.
"""
import math

import numpy as np

from . import cad_replay, cad_structure_p2
from . import cad_study as study_runs

RESULT = "cad-modes-v1"
#: section 2: the most frequencies a study finds
MAX_COUNT = 40
#: section 4: the engine's limit on each pair's residual, checked again before a record is written
RESIDUAL_LIMIT = 1e-6
#: section 4: the effective masses along an axis sum to at most mass_kg within this fraction of it
MASS_TOLERANCE = 1e-9
#: the integral of each shape function over a straight tetrahedron, as a fraction of its volume: four-node, and ten-node
#: (vertices, then the six edge nodes in galerkin's order)
_WEIGHTS = {4: np.full(4, 0.25), 10: np.array([-0.05] * 4 + [0.2] * 6)}


def _refused(code, message, **params):
    return dict(ok=False, code=code, refused=message, **({"params": params} if params else {}))


def structure_refusal(reason, message, **params):
    """CAD_STRUCTURE with ``reason`` (section 5)."""
    return _refused("CAD_STRUCTURE", message, reason=reason, **params)


def _volumes(nodes, tets):
    p = nodes[tets[:, :4]]
    return np.abs(np.linalg.det(p[:, 1:] - p[:, :1])) / 6.0


def effective_masses(nodes, tets, rho, shapes):
    """(count, 3) ``(phi^T M e)^2 / (phi^T M phi)`` for the mass-normalized ``shapes`` (count, N, 3): ``phi^T M e`` is the
    integral of rho phi . e over the elements with e the unit motion of every node along the axis, ``phi^T M phi`` 1."""
    weights = _WEIGHTS[tets.shape[1]]
    dv = (rho * _volumes(nodes, tets))[:, None] * weights[None, :]           # (T, n): rho * integral of each N_a
    load = np.einsum("ta,mtai->mi", dv, shapes[:, tets, :])                   # (count, 3): phi^T M e
    return load ** 2                                                          # phi^T M phi is 1


def signed(shapes):
    """Each mode's sign fixed so that its largest component is positive, the first in node order among equal ones (section
    4), and scaled so that its largest displacement magnitude is 1."""
    out = np.empty_like(shapes)
    for k, phi in enumerate(shapes):
        flat = phi.reshape(-1)
        top = int(np.flatnonzero(np.abs(flat) == np.abs(flat).max())[0])
        sign = 1.0 if flat[top] > 0 else -1.0
        out[k] = sign * phi / np.linalg.norm(phi, axis=1).max()
    return out


def record_refusal(modes, mass):
    """CAD_STRUCTURE ``modes`` (section 4, checks before a record is written), or None."""
    f = np.array([m["frequency_hz"] for m in modes])
    if not all(m["relative_residual"] <= RESIDUAL_LIMIT for m in modes):
        worst = max(m["relative_residual"] for m in modes)
        return structure_refusal("modes", f"A mode's residual, {worst:.1e}, is above {RESIDUAL_LIMIT:g}; check the supports and "
                                 "the mesh.")
    if not (np.all(np.isfinite(f)) and np.all(f > 0) and np.all(np.diff(f) >= 0)):
        return structure_refusal("modes", "The frequencies are not all finite, positive and in rising order.")
    for axis in range(3):
        if math.fsum(m["effective_mass_kg"][axis] for m in modes) > mass * (1.0 + MASS_TOLERANCE):
            return structure_refusal("modes", f"The effective masses along {'xyz'[axis]} sum to more than the bodies' mass.")
    return None


def _materials(mesh, s, key):
    return {b: float(s["bodies"][b][key]) for b in mesh.bodies}


def solve(mesh, inputs, report):
    """``{result, solver_version, values, field, surface[, mesh]}`` of a modes study, or a refusal."""
    from . import cad_fill
    from .cad_structure import _Elastic, _elastic_refusal, listed_record
    s, study = inputs["structure"], inputs["study"]
    count, order = int(study["count"]), cad_structure_p2.element_order(study)
    el = _Elastic(mesh, s)
    lifted = None
    if order == 2:
        lifted = cad_structure_p2.Lifted(mesh)
        prescribed, _ = cad_structure_p2.supports(lifted, s)
        target, nodes, tets = lifted.q, lifted.nodes, lifted.tets
    else:
        prescribed, target = el.prescribed, mesh.galerkin
        nodes, tets = np.asarray(mesh.galerkin.nodes, dtype=float), np.asarray(mesh.galerkin.tets)
    free = 3 * len(nodes) - len(prescribed)
    if count > free:
        return structure_refusal("modes_count", f"{count} modes are asked for, more than the {free:,} free displacement "
                                 "components of the mesh.", count=count, limit=free)
    check = cad_fill.modes_check(nodes, tets, prescribed, order)
    if not check["fits"]:
        return modes_memory_refusal(free, check, order)
    report("structure")
    E, nu, rho = (_materials(mesh, s, k) for k in ("E", "nu", "rho"))
    try:
        solution, version, warnings = _engine(target, list(prescribed), E, nu, rho, count)
    except ValueError as exc:
        if hasattr(exc, "free"):
            return _elastic_refusal(exc)                  # CAD_STRUCTURE_ANCHOR rigid, as a structural study
        return structure_refusal("modes", f"The natural frequencies were not found: {exc}")
    shapes = np.asarray(solution.mass_normalized_displacement, dtype=float)
    regions = np.asarray(mesh.regions)
    rho_t = np.array([rho[mesh.bodies[r]] for r in regions], dtype=float)
    effective = effective_masses(nodes, tets, rho_t, shapes)
    volumes = _volumes(np.asarray(mesh.nodes, dtype=float), np.asarray(mesh.cells))
    per_body = {b: dict(volume_mm3=float(math.fsum(volumes[regions == i]) * 1e9),
                        mass_kg=float(math.fsum(volumes[regions == i]) * rho[b])) for i, b in enumerate(mesh.bodies)}
    mass = math.fsum(v["mass_kg"] for v in per_body.values())
    modes = [dict(frequency_hz=float(f), relative_residual=float(r), relative_rounding=float(e),
                  effective_mass_kg=[float(x) for x in m])
             for f, r, e, m in zip(solution.frequency, solution.relative_residual, solution.relative_rounding_estimate,
                                   effective)]
    refusal = record_refusal(modes, mass)
    if refusal:
        return refusal
    values = dict(modes=modes, mass_kg=mass, bodies=per_body)
    unused = [load["id"] for load in s["loads"] if any(f in mesh.exposed for f in load["faces"])]
    if unused:
        values["unused_loads"] = unused
    if warnings:
        values["warnings"] = warnings
    out = study_runs._field_and_surface(mesh, inputs, None, None, None)     # section 4: a bonded rim node is one vertex
    shown = signed(shapes)
    pack = cad_replay._packed
    used, _, _ = study_runs.surface_vertices(mesh, False)
    out["field"]["mode_shapes"] = [pack(phi, "<f8") for phi in shown]
    out["surface"]["mode_shapes"] = [pack(phi[used], "<f4") for phi in shown]
    result = dict(result=RESULT, solver_version=version, values=values, field=out["field"], surface=out["surface"])
    if lifted is not None:
        out["field"]["quadratic_edges"] = pack(lifted.edges, "<u4")
        result["mesh"] = dict(element_order=2, quadratic_nodes=lifted.quadratic_nodes)
    return listed_record(result, mesh, inputs)


def _engine(mesh, prescribed, youngs_modulus, poisson_ratio, density, count):
    """``simcase.solve_structural_modes3d``, with SuperLU's failure for memory as MemoryError: under the address-space
    backstop its factorization fails as SystemError ("gstrf was called with invalid arguments"; galerkin's
    ``out_of_memory`` tells it), which the caller then refuses with CAD_RESULT_LIMIT ``memory`` as it does a
    MemoryError. Any other SystemError stays an error."""
    from galerkin.kernels import out_of_memory
    from simcase import solve_structural_modes3d
    try:
        return solve_structural_modes3d(mesh, prescribed, youngs_modulus, poisson_ratio, density, count)
    except SystemError as exc:
        if not out_of_memory(exc):
            raise
        raise MemoryError(f"the factorization ran out of memory: {exc}") from exc


def modes_memory_refusal(unknowns, check, order):
    """CAD_STRUCTURE ``modes_memory`` (sections 5 and 6): ``params`` ``{reason, unknowns, factor_mb, limit_mb,
    element_order}``, ``factor_mb`` the counted memory rounded up."""
    from . import cad_limits
    need, limit = math.ceil(check["factor_mb"]), cad_limits.limit_mb()
    if check["method"] == "count":
        why = f"would need about {need:,} MB, over the {limit:,} MB memory limit"
    elif check["method"] == "count_capped":
        why = f"would need more memory than the {limit:,} MB limit allows: counting it alone passed its share of the limit"
    else:
        why = f"could not be counted within the {limit:,} MB memory limit ({check.get('reason', 'unknown')})"
    return structure_refusal("modes_memory", f"Finding the frequencies of {unknowns:,} unknowns {why}; nothing was "
                             f"factored. Use a larger mesh size{' or element order 1' if order == 2 else ''}.",
                             unknowns=int(unknowns), factor_mb=need, limit_mb=limit, element_order=int(order))
