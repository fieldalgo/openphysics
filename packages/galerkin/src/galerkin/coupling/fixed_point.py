# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The under-relaxed fixed point of fields carried round a cycle of solves: the sweeps alone.

Internal module, consistent units: not part of galerkin's public API (the ``__all__``
of its public modules).

``relaxed_sweeps`` is the loop of the multiphysics document's runner
(``simcase.multiphysics``), moved here unchanged. The caller hands in each member's solve and
each carried field's transfer; the loop decides the order of the calls, the residual, the
relaxation and the stopping test. It keeps no state between calls, and it returns "not
converged" as a value: the caller words its own failure. A relaxed field is built with this
layer's ``Field`` as bound when the module is imported, where the runner looked the name up
on ``galerkin.coupling`` at every call.

This is one of several loops, not the one algorithm of every coupled solve: it measures each
carried field against the relaxed value it replaces and relaxes with ``(1 - w) x + w G(x)``,
where the Joule loops of ``picard`` test a temperature update before they relax it and its
thermo-elastic loop relaxes first and then tests.
"""
import numpy as np

from .field import Field


def relaxed_sweeps(members, solve, links, relaxed, *, relaxation, tolerance, iterations, report):
    """The fixed point ``x <- (1 - w) x + w G(x)`` on the fields carried inside a cycle, ``w = relaxation``.

    Each sweep calls ``solve(name)`` for every name of ``members``, in their order, and after each solve takes
    the links that leave it, in the order of ``links``. A link is ``(name, source, measured, carry, mesh)``:
    ``carry()`` gives the field as its receiver takes it, ``mesh()`` the receiver's mesh, ``measured`` says
    whether this field's change is the residual. ``relaxed`` ({link name: ``Field`` or None}) is written in
    place: a link that holds None takes its field as it is, and a link that holds a field takes the new one
    relaxed against it, bound to the receiver's mesh.

    The residual of a sweep is the largest absolute change of the measured fields against the values
    ``relaxed`` holds for them, whatever ``w`` is. A link that holds None is not measured, so when every link
    starts at None the first sweep has no residual. After each sweep that has one, ``report(iteration,
    residual)`` is called and then the residual is tested against ``tolerance``. Returns ``(converged,
    iteration, history)``: True with the sweep that met the tolerance, or False and None after ``iterations``
    sweeps, each time with the residuals so far."""
    w = relaxation
    history = []
    for iteration in range(1, int(iterations) + 1):
        residual = None
        for n in members:
            solve(n)
            for name, source, measured, carry, mesh in links:
                if source == n:
                    received = carry()
                    old = relaxed[name]
                    if old is not None and measured:
                        # the fixed-point residual |G(x) - x| of this link's field, whatever w is
                        change = np.abs(np.asarray(received.values) - np.asarray(old.values))
                        residual = max(residual or 0.0, float(np.max(change)) if change.size else 0.0)
                    relaxed[name] = received if old is None else Field(
                        mesh(), (1 - w) * np.asarray(old.values) + w * np.asarray(received.values),
                        location=received.location, unit=received.unit, name=name)
        if residual is not None:
            history.append(residual)
            report(iteration, residual)
            if residual <= tolerance:
                return True, iteration, history
    return False, None, history
