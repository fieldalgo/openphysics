# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``physics.<name>.preconditioner`` of the 3D documents whose large linear solves iterate: steady heat, steady Joule heat and
static elasticity."""
from .diagnostics import DocumentError

#: what preconditions the iterations, "diagonal" when absent; "amg" is galerkin's smoothed-aggregation V-cycle (the optional PyAMG)
PRECONDITIONERS = ("diagonal", "amg")


def preconditioned(doc) -> dict:
    """The solvers' keyword argument of ``physics.<name>.preconditioner``: empty for "diagonal" and when absent. Refuses
    "amg" without PyAMG; called before any mesh is made."""
    from importlib.util import find_spec
    name, p = doc.sole_physics()
    if p.get("preconditioner", "diagonal") == "diagonal":
        return {}
    if find_spec("pyamg") is None:
        where = f"physics.{name}.preconditioner"
        raise DocumentError(f'{where}: "amg" needs PyAMG, an optional dependency: pip install "galerkin[amg]"', path=where,
                            code="E-CONTRACT")
    return {"preconditioner": p["preconditioner"]}


def solver_report(doc, solution):
    """What the linear solve of a document that gives ``preconditioner`` did: ``requested``, the ``preconditioner`` its iteration
    used (None without one), its ``iterations``, and whether anything was ``factorized``. None for a document without the key."""
    requested = doc.sole_physics()[1].get("preconditioner")
    return None if requested is None else {"requested": requested, **solution.solver_path}


def solver_lines(report, what="elastic") -> list:
    """The printed line of ``solver_report`` for the ``what`` solve, as a list."""
    if report is None:
        return []
    if report["preconditioner"] is None:
        return [f"{what} solve: {'factorized' if report['factorized'] else 'nothing to solve'}; preconditioner {report['requested']} was not used"]
    return [f"{what} solve: {report['iterations']} iteration(s), preconditioner {report['preconditioner']}"
            + ("; not accepted, and factorized instead" if report["factorized"] else "")]


def default_lines(path, what) -> list:
    """The printed line of a solve without ``preconditioner`` in its document that iterated all the same (the default of a
    large electric system), from its ``solver_path``; none for one that was factorized at once."""
    return solver_lines(path, what) if path["iterations"] else []
