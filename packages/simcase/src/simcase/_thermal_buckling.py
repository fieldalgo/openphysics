# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``W-THERMAL-BUCKLING``: a thin part of a ``mechanics.thermoelastic3d`` run buckles before it reaches its temperature, which the
linear solve does not show (internal). See docs/packages/simcase/mechanics_thermoelastic3d.md, Limitations."""
from __future__ import annotations

import numpy as np

from ._small_strain import add
from .diagnostics import SOLVE_FAILED, report_late

CODE = "W-THERMAL-BUCKLING"
#: a check that could not finish is told of where a clamped strip of the part's sizes buckles below this many times the load: an
#: estimate from the thickness, length and compression of the part, without a solve
NEAR = 2.0


def note(doc, mesh, stress, mech_kwargs, temperature) -> None:
    """Append the warning when the solid ``mesh`` (``Mesh3D``) of a run buckles before its ``temperature``. ``stress``: (T, 3, 3) Pa
    of its tetrahedra, as the run found it; ``mech_kwargs``: the run's keyword arguments of galerkin's solve; ``temperature``: K, its
    first values those of the vertices. A solid without a thin part under compression takes no solve, and a solve that fails leaves
    the run as it is."""
    from galerkin.kernels import BucklingTooLarge, thermal_buckling, thin_parts
    entry = f"physics.{next(iter(doc.si['physics']))}"
    vertices = int(mesh.num_nodes)
    temperature = np.asarray(temperature, dtype=float)[:vertices]
    material = {key: mech_kwargs[key] for key in ("youngs_modulus", "elasticity_tensor") if key in mech_kwargs}
    parts = thin_parts(mesh, stress=stress, **material)
    if not parts:
        return
    given = {key: mech_kwargs[key] for key in ("youngs_modulus", "poisson_ratio", "elasticity_tensor", "stress_free_temperature",
                                               "linear_expansion_coefficient") if key in mech_kwargs}
    fixed = {pair: value for pair, value in mech_kwargs["prescribed_displacement"].items() if pair[0] < vertices}
    force = sum((load.force for load in (mech_kwargs.get("traction") or {}).values()), np.zeros(3))
    thin = parts[0]
    try:
        found = thermal_buckling(mesh, parts, temperature=temperature, prescribed_displacement=fixed,
                                 force=np.atleast_2d(force) if np.any(force) else None, **given)
    except SOLVE_FAILED as exc:
        if thin.factor < NEAR:
            _not_checked(doc, entry, thin, exc, isinstance(exc, BucklingTooLarge) and not exc.coarse)
        return
    if not found.factor < 1:
        return
    change = temperature - mech_kwargs["stress_free_temperature"]
    largest = float(change[np.argmax(np.abs(change))])
    place = "({:.4g}, {:.4g}, {:.4g}) mm".format(*(1e3 * found.where))
    side = "above" if largest > 0 else "below"
    forced = bool(np.any(force))
    if found.loads_alone:
        what = f"the force of the fluid alone buckles this body, most near {place}, without any change of temperature"
    else:
        what = (f"this body buckles before it reaches its temperature: it starts to bend out, most near {place}, when its largest "
                f"temperature change is {'at most ' * found.at_most}about {found.factor * abs(largest):.3g} K {side} "
                f"stress_free_temperature, and here it is {abs(largest):.3g} K" + ", with the force of the fluid as it is" * forced
                + " (the mesh is too coarse for a closer number)" * found.at_most)
    add(doc, CODE, entry, f"{what}. The linear solve does not follow that: the real deflection is far larger than the one given, and "
        "the stresses differ. Let an end of the part slide along it (a roller support, a slot or a bend), make the part thicker or "
        "shorter (the limit grows with (thickness / length)^2), or keep " +
        ("the pressure lower" if found.loads_alone else "the temperature change smaller") +
        ". mechanics.buckling3d gives the shape it buckles into, and "
        "mechanics.shell_large_displacement3d follows a thin plate beyond it when it is modelled as a shell")


def _not_checked(doc, entry, thin, exc, large) -> None:
    from physmat.units import Diagnostic
    words = " ".join(str(exc).split())
    report_late(doc, Diagnostic("W-CHECK-FAILED", entry, (
        f"Whether this body buckles from its temperature was not checked ({words or type(exc).__name__}). A part about "
        f"{1e3 * thin.thickness:.3g} mm thick and {1e3 * thin.length:.3g} mm long is under compression, and "
        + (f"by an estimate from its cross section it buckles at about {thin.factor:.2g} times this temperature change with clamped ends"
           if thin.profile else
           f"a flat strip of these sizes with clamped ends buckles at about {thin.factor:.2g} times this temperature change; a frame or "
           "another shape with such a wall can hold far more")
        + ". The result stands, but it does not show "
        f"buckling; run once more with a {'larger' if large else 'smaller'} mesh.element_size: elements of at most a twentieth of the "
        "part's length and 20 times its thickness are enough for this check")))
