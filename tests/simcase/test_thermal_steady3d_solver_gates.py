# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``thermal.steady3d`` above 10,000 free unknowns: the iterative solve against the exact discrete solution, at size.

The fast checks of the rule are in ``tests/galerkin/test_thermal3d_iterative_solve.py``. Main tier: the
cases are defined only with ``OPENPHYSICS_HEAT3D_SOLVER_GATES=1`` (they mesh up to 485,376 tetrahedra
and factor each system once for the reference).

Nine cases, three sizes of each geometry, all above the threshold:

- card 1 ("Via in a layer stack", meshloom route) at 9.7, 7.5 and 6.36 um;
- card 2 ("Copper via through a slab", builder route) at 0.055, 0.045 and 0.035 m;
- the layer stack alone (card 1 without the via, oxide 0.5 um; extrude route) at 12, 9.5 and 7.8 um.

The reference is the exact solution of the assembled system: the direct factorization refined with
the residual accumulated in extended precision. The largest increment is the largest
``|T - T_ref|`` over the nodes, ``T_ref`` the reference temperature of the node's component.
The system is the one the accepted iteration was given, and the iteration's own increment is compared
with its exact solution: a solve repeated with regional references (galerkin's thermal3d, when the
first solve's rounding bound reaches 1e-12 of the heat rates) solves for the rise above a reference
per region, so the temperature minus one offset is not that system's unknown (card 1 read G1 = 0.71
that way while its temperature was within 1.8e-14 of the increment of the single-reference solve).

- G1 max|T - T_exact| <= 1e-10 of the largest increment;
- G2 the max-norm residual of the returned system <= 1e-12;
- G3 relative_conservation_residual <= 1e-11;
- G4 each heat rate by boundary within 1e-10 of the sum of the absolute nodal rates, against the
  reactions of the exact solution;
- G5 the iteration is accepted (no direct call) with at most two corrections.

The last correction is printed, not asserted: it is the error of the first solve, which the
correction removes (docs/packages/galerkin/thermal3d.md has the measured values).

Hard cases (H1 conductivity contrast 1e5, H2 1e8, H3 a layer one element through at 0.5 and
0.05 um, H4 a model held only by convection on z0 at h = 1e6, 1e4, 10, 1e-3 and 1e-6 W/(m^2 K),
H5 a document the direct solve refuses at the balance gate). One condition is asserted for them:
a document the direct solve accepts is accepted, by either path. Their iterations and gate values
are a recorded study (docs/packages/galerkin/thermal3d.md), not assertions. H4's 1e6 and 1e4 were
added after the first three were seen (all three are refused by the direct solve: 4 W through a
200 um square at those coefficients is 1e7 K and more).
"""
import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

import galerkin._spd_solve as spd
import galerkin.thermal3d as thermal3d
import scipy.sparse as sp
import scipy.sparse.linalg as spla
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


def observed(mesh, keywords):
    """``(result or refusal text, record)`` of the solve, the record holding what the iteration did,
    the system it was given and whether the direct call was made."""
    record = {"direct": 0, "iterations_called": 0, "counts": {}}
    patch = pytest.MonkeyPatch()
    iterate, direct = spd.iterate_dirichlet, thermal3d._solve_dirichlet

    def iteration(K, f, dirichlet, *, correction_limit, counts=None):
        record["system"] = (K, f, dict(dirichlet))
        record["iterations_called"] += 1
        record["increment"] = iterate(K, f, dirichlet, correction_limit=correction_limit, counts=record["counts"])
        return record["increment"]

    def direct_call(*args):
        record["direct"] += 1
        return direct(*args)
    patch.setattr(spd, "iterate_dirichlet", iteration)
    patch.setattr(thermal3d, "_solve_dirichlet", direct_call)
    try:
        return _solve(mesh, keywords), record
    finally:
        patch.undo()


def direct_solve(mesh, keywords):
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(spd, "ITERATIVE_ABOVE", mesh.num_nodes)
        return _solve(mesh, keywords)


def _solve(mesh, keywords):
    try:
        return solve_steady_heat_3d(mesh, **keywords)
    except ValueError as exc:
        return str(exc)


def exact_increment(K, f, dirichlet):
    """The exact solution of the system the iteration was given: SuperLU refined with an extended-precision residual."""
    n = K.shape[0]
    V = np.zeros(n)
    fixed = np.array(sorted(dirichlet), dtype=int)
    V[fixed] = [dirichlet[i] for i in fixed]
    free = np.setdiff1d(np.arange(n), fixed)
    rows = K[free]
    A = sp.csr_array(rows[:, free])
    b = f[free] - rows[:, fixed] @ V[fixed]
    factor = spla.splu(A.tocsc())
    x = factor.solve(b)
    data, index = A.data.astype(np.longdouble), np.repeat(np.arange(A.shape[0]), np.diff(A.indptr))
    for _ in range(6):
        product = np.zeros(len(b), dtype=np.longdouble)
        np.add.at(product, index, data * x.astype(np.longdouble)[A.indices])
        x = x + factor.solve((b.astype(np.longdouble) - product).astype(float))
    V[free] = x
    return V, free


if FULL:
    @pytest.mark.parametrize("name", NINE)
    def test_the_nine_cases_meet_g1_to_g5(name):
        mesh, keywords, by_key = inputs(NINE[name]())
        new, record = observed(mesh, keywords)
        assert not isinstance(new, str), new
        counts = record["counts"]
        assert counts["unknowns"] > spd.ITERATIVE_ABOVE
        K, f, dirichlet = record["system"]
        exact, free = exact_increment(K, f, dirichlet)
        solved = record["increment"]                                       # the iteration's increment of that system
        fixed = sorted(dirichlet)
        offsets = new.temperature - solved                                 # each node's reference (one per region)
        increment = float(np.max(np.abs(exact + offsets - offsets[fixed[0]])))   # from the component's reference
        error = float(np.max(np.abs(solved - exact))) / increment
        exact_reaction = K @ exact - f                                     # the reactions of the exact increment
        throughput = float(np.abs(new.generated_heat_rate).sum() + np.abs(exact_reaction[fixed]).sum())
        rates = {key: (float(new.reaction_heat_rate[nodes].sum()), float(exact_reaction[nodes].sum()))
                 for key, nodes in by_key.items()}
        measure = spd.residual_measure(K, solved, f, free)
        print("SOLVER-GATES", json.dumps({
            "case": name, "tetrahedra": int(mesh.num_tets), "unknowns": counts["unknowns"],
            "G1": error, "last_correction": counts["last_correction"], "G2": measure,
            "G3": float(new.relative_conservation_residual),
            "G4": max(abs(a - b) for a, b in rates.values()) / throughput,
            "iterations": counts["iterations"], "cap": counts["cap"], "corrections": counts["corrections"],
            "direct_calls": record["direct"], "increment_K": increment}))
        assert error <= 1e-10                                                               # G1
        assert measure <= 1e-12                                                             # G2
        assert new.relative_conservation_residual <= 1e-11                                  # G3
        for new_rate, old_rate in rates.values():                                           # G4
            assert abs(new_rate - old_rate) <= 1e-10 * throughput
        assert record["direct"] == 0 and 1 <= counts["corrections"] <= 2                    # G5

    CASES = [(name, HARD[name]) for name in HARD] + [(f"H4-convection-{h:g}", h) for h in CONVECTION]

    @pytest.mark.parametrize("name,case", CASES, ids=[name for name, _ in CASES])
    def test_a_document_the_direct_solve_accepts_is_accepted(name, case):
        mesh, keywords, _ = convection_inputs(case) if isinstance(case, float) else inputs(case())
        new, record = observed(mesh, keywords)
        reference = direct_solve(mesh, keywords)
        counts = record["counts"]
        print("SOLVER-GATES-HARD", json.dumps({
            "case": name, "tetrahedra": int(mesh.num_tets), "direct": "refused" if isinstance(reference, str) else "accepted",
            "result": "refused" if isinstance(new, str) else "accepted", "direct_calls": record["direct"],
            "iteration_calls": record["iterations_called"],
            "iterations": counts.get("iterations"), "cap": counts.get("cap"), "corrections": counts.get("corrections"),
            "last_correction": counts.get("last_correction")}))
        if not isinstance(reference, str):
            assert not isinstance(new, str), new
        # A solve repeated with regional references (thermal3d) iterates again: the direct call decided only
        # when it followed every iteration, and only then is its outcome the result, bit for bit.
        if record["direct"] and record["direct"] == record["iterations_called"]:
            assert isinstance(new, str) == isinstance(reference, str)
            if not isinstance(new, str):
                assert new.temperature.tobytes() == reference.temperature.tobytes()


def test_the_registered_cases_are_the_ones_listed():
    """Runs in every tier: the case lists the main-tier job must report."""
    assert list(NINE) == ["card1-9.7um", "card1-7.5um", "card1-6.36um", "card2-0.055m", "card2-0.045m", "card2-0.035m",
                          "stack-12um", "stack-9.5um", "stack-7.8um"]
    assert len(HARD) + len(CONVECTION) == 10
    assert spd.ITERATIVE_ABOVE == 10_000
