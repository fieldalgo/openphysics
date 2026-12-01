# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.steady3d`` above 10,000 free unknowns: the iterative solve against the direct solve, at size.

Registered before the implementation (2026-11-29); the fast checks of the rule are in
``tests/galerkin/test_thermal3d_iterative_solve.py``. Main tier: the cases are defined only with
``OPENPHYSICS_HEAT3D_SOLVER_GATES=1`` (they mesh up to 485,376 tetrahedra and solve each system
twice, once with the direct solve of earlier releases as the reference).

Nine cases, three sizes of each geometry, all above the threshold:

- card 1 ("Via in a layer stack", meshloom route) at 9.7, 7.5 and 6.36 um;
- card 2 ("Copper via through a slab", builder route) at 0.055, 0.045 and 0.035 m;
- the layer stack alone (card 1 without the via, oxide 0.5 um; extrude route) at 12, 9.5 and 7.8 um.

Gates, each against the direct solve of the same assembled system:

- G1 max|T - T_direct| <= 1e-10 (T_max - T_min);
- G2 the solver's normalized free residual <= 1e-12;
- G3 relative_conservation_residual <= 1e-12;
- G4 each heat rate by boundary within 1e-10 of the sum of the absolute nodal rates;
- G5 no fallback to the direct solve.

Hard cases (H1 conductivity contrast 1e5, H2 1e8, H3 a layer one element through at 0.5 and
0.05 um, H4 a model held only by convection on z0 at h = 1e6, 1e4, 10, 1e-3 and 1e-6 W/(m^2 K),
H5 a document the direct solve refuses at the balance gate). One condition is asserted for them:
a document the direct solve accepts is not refused by the iterative path. Their iterations and
gate values are a recorded study (docs/packages/galerkin/thermal3d.md), not assertions. H4's
1e6 and 1e4 were added after the first three were seen (all three are refused by the direct
solve: 4 W through a 200 um square at those coefficients is 1e7 K and more).
"""
import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

import galerkin._spd_solve as spd
import simcase
from galerkin.thermal3d import solve_steady_heat_3d

FULL = os.environ.get("OPENPHYSICS_HEAT3D_SOLVER_GATES") == "1"
STATIC = Path(simcase.__file__).parent / "studio" / "static"
LIMIT = 2_000_000                      # mesh.element_count_limit of these documents (the estimate overcounts)


def card1(size, **conductivity):
    data = json.loads((STATIC / "model3d-layer-stack-3d.json").read_text(encoding="utf-8"))
    data["mesh"] = {"element_size": size, "element_count_limit": LIMIT}
    for material, value in conductivity.items():
        data["materials"][material]["thermal_conductivity"] = value
    return data


def card2(size):
    data = json.loads((STATIC / "model3d-via-slab-3d.json").read_text(encoding="utf-8"))
    data["mesh"] = {"element_size": size, "element_count_limit": LIMIT}
    return data


def stack(size, oxide="0.5 um", **conductivity):
    data = card1(size, **conductivity)
    component = data["geometry"]["components"]["stack3d"]
    component["features"] = component["features"][:1]
    data["geometry"]["parameters"]["t_ox"]["value"] = oxide
    del data["geometry"]["parameters"]["via_w"], data["materials"]["Cu"]
    return data


NINE = {
    "card1-9.7um": lambda: card1("9.7 um"), "card1-7.5um": lambda: card1("7.5 um"), "card1-6.36um": lambda: card1("6.36 um"),
    "card2-0.055m": lambda: card2("0.055 m"), "card2-0.045m": lambda: card2("0.045 m"), "card2-0.035m": lambda: card2("0.035 m"),
    "stack-12um": lambda: stack("12 um"), "stack-9.5um": lambda: stack("9.5 um"), "stack-7.8um": lambda: stack("7.8 um"),
}
HARD = {
    "H1-contrast-1e5": lambda: card1("9.7 um", SiO2="0.004 W/(m K)"),
    "H2-contrast-1e8": lambda: card1("9.7 um", SiO2="4e-6 W/(m K)"),
    "H3-oxide-0.5um": lambda: stack("12 um", "0.5 um"),
    "H3-oxide-0.05um": lambda: stack("12 um", "0.05 um"),
    "H5-refused-by-the-direct-solve": lambda: stack("7.8 um", "0.5 um", SiO2="0.001 W/(m K)"),
}
CONVECTION = (1e6, 1e4, 10.0, 1e-3, 1e-6)          # H4, W/(m^2 K), on z0 to 300 K, no prescribed temperature


def inputs(data):
    """``(galerkin mesh, solve_steady_heat_3d keywords, {boundary: nodes})`` of a document, as the kind builds them."""
    from simcase import thermal3d as kind
    built = simcase.build_thermal3d_mesh(data)
    document = simcase.Document(copy.deepcopy(data))
    document.validate()
    mesh = getattr(built, "mesh", built)
    keywords, by_key = kind.solver_inputs(document, mesh, built if hasattr(built, "mesh") else None)
    return mesh, keywords, by_key


def convection_inputs(h):
    mesh, keywords, by_key = inputs(card1("9.7 um"))
    exterior = mesh.outward_boundary_faces()
    on_z0 = np.isin(exterior, by_key["z0"]).all(axis=1)
    mesh.tagged_faces = {"z0": exterior[on_z0], "rest": exterior[~on_z0]}
    mesh.boundary = {tag: np.unique(faces) for tag, faces in mesh.tagged_faces.items()}
    return mesh, dict(keywords, prescribed_temperature={}, convection={"z0": (h, 300.0)}), {}


def solve_both(mesh, keywords):
    """``(new, direct, record)``: each result or the refusal text, and what the iterative path did."""
    record = {"cg": 0, "fallback": 0, "measure": None}
    patch = pytest.MonkeyPatch()
    iterate, direct, measure = spd._iterate, spd._direct, spd.residual_measure

    def counted(name, function):
        def wrapped(*args):
            record[name] += 1
            return function(*args)
        return wrapped

    def measured(*args):
        record["measure"] = measure(*args)
        return record["measure"]
    patch.setattr(spd, "_iterate", counted("cg", iterate))
    patch.setattr(spd, "_direct", counted("fallback", direct))
    patch.setattr(spd, "residual_measure", measured)
    try:
        new = _solve(mesh, keywords)
        patch.setattr(spd, "ITERATIVE_ABOVE", mesh.num_nodes)          # the direct solve of earlier releases
        reference = _solve(mesh, keywords)
    finally:
        patch.undo()
    return new, reference, record


def _solve(mesh, keywords):
    try:
        return solve_steady_heat_3d(mesh, **keywords)
    except ValueError as exc:
        return str(exc)


if FULL:
    @pytest.mark.parametrize("name", NINE)
    def test_the_nine_cases_meet_g1_to_g5(name):
        mesh, keywords, by_key = inputs(NINE[name]())
        new, reference, record = solve_both(mesh, keywords)
        assert not isinstance(reference, str) and not isinstance(new, str), (new, reference)
        assert mesh.num_nodes - len(keywords["prescribed_temperature"]) > spd.ITERATIVE_ABOVE
        rise = float(reference.temperature.max() - reference.temperature.min())
        difference = float(np.max(np.abs(new.temperature - reference.temperature)))
        throughput = float(np.abs(reference.generated_heat_rate).sum() + np.abs(reference.reaction_heat_rate).sum())
        rates = {key: (float(new.reaction_heat_rate[nodes].sum()), float(reference.reaction_heat_rate[nodes].sum()))
                 for key, nodes in by_key.items()}
        print("SOLVER-GATES", json.dumps({
            "case": name, "tetrahedra": int(mesh.num_tets), "G1_K": difference, "G1_of_rise": difference / rise,
            "G2": record["measure"], "G3": float(new.relative_conservation_residual),
            "G4": max(abs(a - b) for a, b in rates.values()) / throughput, "fallback": record["fallback"]}))
        assert difference <= 1e-10 * rise                                                   # G1
        assert record["measure"] is not None and record["measure"] <= 1e-12                 # G2
        assert new.relative_conservation_residual <= 1e-12                                  # G3
        for new_rate, old_rate in rates.values():                                           # G4
            assert abs(new_rate - old_rate) <= 1e-10 * throughput
        assert (record["cg"], record["fallback"]) == (1, 0)                                 # G5

    CASES = [(name, HARD[name]) for name in HARD] + [(f"H4-convection-{h:g}", h) for h in CONVECTION]

    @pytest.mark.parametrize("name,case", CASES, ids=[name for name, _ in CASES])
    def test_a_document_the_direct_solve_accepts_is_not_refused(name, case):
        mesh, keywords, _ = convection_inputs(case) if isinstance(case, float) else inputs(case())
        new, reference, record = solve_both(mesh, keywords)
        print("SOLVER-GATES-HARD", json.dumps({
            "case": name, "tetrahedra": int(mesh.num_tets), "direct": "refused" if isinstance(reference, str) else "accepted",
            "iterative": "refused" if isinstance(new, str) else "accepted", "fallback": record["fallback"]}))
        if not isinstance(reference, str):
            assert not isinstance(new, str), new


def test_the_registered_cases_are_the_ones_listed():
    """Runs in every tier: the case lists the main-tier job must report."""
    assert list(NINE) == ["card1-9.7um", "card1-7.5um", "card1-6.36um", "card2-0.055m", "card2-0.045m", "card2-0.035m",
                          "stack-12um", "stack-9.5um", "stack-7.8um"]
    assert len(HARD) + len(CONVECTION) == 10
    assert spd.ITERATIVE_ABOVE == 10_000
