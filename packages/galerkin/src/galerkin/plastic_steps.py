# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""How far a small-strain plastic solution is off because its load factors are few, from the solution itself.

The backward Euler update of plastic flow has a first-order error in the step where the direction of flow turns or the hardening
is not linear. ``estimate_load_step_error`` follows the displacement history once more with every step in two halves; the stress
that this changes at the end, balanced by one linear solve with the last tangent, is half the error. See
docs/packages/galerkin/plastic_steps.md.
"""
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import splu

from ._plastic_body import plastic_body
from ._public import refuse_text

__all__ = ["LoadStepError", "estimate_load_step_error"]


@dataclass(frozen=True)
class LoadStepError:
    """``displacement``: the largest change of the displacements at the last load factor that finer steps would bring, over the
    largest displacement of the path. ``reaction``: the norm of the change of the reactions, over their largest norm on the path. Both
    are None when the last tangent is singular, as at a limit load."""

    displacement: float | None
    reaction: float | None

    @property
    def largest(self):
        return None if self.displacement is None else max(self.displacement, self.reaction)


def estimate_load_step_error(mesh, *, displacement, youngs_modulus, poisson_ratio, yield_stress=None, isotropic_hardening_modulus=None,
                             kinematic_hardening_modulus=None, back_stress_modulus=None, back_stress_recovery=None,
                             isotropic_saturation_stress=None, isotropic_saturation_rate=None, friction_angle=None,
                             dilation_angle=None, cohesion=None, cohesion_hardening_modulus=None, cone=None,
                             prescribed_displacement, load_cases=None, curved_faces=None):
    """The ``LoadStepError`` of a result of ``solve_j2_plasticity_3d``, ``solve_chaboche_plasticity_3d`` or
    ``solve_drucker_prager_3d`` on the ``Mesh3D`` or ``QuadraticMesh3D`` it was solved on.

    displacement (K, N, 3) m is its displacement_history; the materials, the prescribed_displacement {(node, component): m}, the
    load_cases and the curved_faces are those given to the solver. One factorization, and three updates of the material per load factor.
    """
    for name, value in (("displacement", displacement), ("prescribed_displacement", prescribed_displacement)):
        refuse_text(name, value)
    history = np.asarray(displacement, dtype=float)
    if history.ndim != 3 or not len(history) or history.shape[1:] != (len(mesh.nodes), 3):
        raise ValueError("displacement must hold one (N, 3) displacement per load factor")
    if load_cases is not None and not isinstance(load_cases, Mapping):
        raise ValueError("load_cases must map case names to loads")
    body = plastic_body(mesh, curved_faces=curved_faces, youngs_modulus=youngs_modulus, poisson_ratio=poisson_ratio, yield_stress=yield_stress,
                        isotropic_hardening_modulus=isotropic_hardening_modulus, kinematic_hardening_modulus=kinematic_hardening_modulus,
                        back_stress_modulus=back_stress_modulus, back_stress_recovery=back_stress_recovery,
                        isotropic_saturation_stress=isotropic_saturation_stress, isotropic_saturation_rate=isotropic_saturation_rate,
                        friction_angle=friction_angle, dilation_angle=dilation_angle, cohesion=cohesion,
                        cohesion_hardening_modulus=cohesion_hardening_modulus, cone=cone)
    cases = [case.get("prescribed_displacement") or {} for case in (load_cases or {}).values()]
    is_held = np.zeros(body.size, dtype=bool)
    is_held[[3*int(n) + int(c) for case in (prescribed_displacement or {}, *cases) for n, c in case]] = True
    held, free = np.flatnonzero(is_held), np.flatnonzero(~is_held)

    state = finer = body.initial_state()
    last, largest = np.zeros(body.size), 0.0
    for u in history.reshape(len(history), -1):
        before = state
        force, state, _ = body.internal(u, state)
        _, finer, _ = body.internal((last + u)/2, finer)
        fine, finer, _ = body.internal(u, finer)
        last, largest = u, max(largest, float(np.linalg.norm(force[held])))
    # a first-order error: half of it is left with the steps in halves
    change = 2*(fine - force)
    if not np.any(change):
        return LoadStepError(0.0, 0.0)
    move, react = np.zeros(len(free)), change[held]
    if len(free):
        tangent = body.internal(last, before, tangent=True)[3].tocsr()
        rows = tangent[free]
        try:
            move = splu(rows[:, free].tocsc()).solve(-change[free])
        except RuntimeError:
            return LoadStepError(None, None)
        react = react + tangent[held][:, free] @ move
    size = float(np.abs(history).max())
    found = np.abs(move).max(initial=0.0)/size if size else 0.0, np.linalg.norm(react)/largest if largest else 0.0
    return LoadStepError(*map(float, found)) if np.isfinite(found).all() else LoadStepError(None, None)
