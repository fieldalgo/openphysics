# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""cad_document_v17.md sections 3 to 6, the server's parts that need no CAD worker: the record's effective masses and
shapes, its checks, the memory count before the factorization, the solve kinds and limits, the record's size and the summary."""
import math

import numpy as np
import pytest

from simcase.studio import cad_fill, cad_limits, cad_mesh, cad_modes, cad_sweep


def _bar(nx=6, order=1):
    from galerkin.mesh3d import box_mesh
    from simcase import quadratic_mesh3d
    mesh = box_mesh(0.06, 0.01, 0.01, nx, 1, 1)
    held = np.flatnonzero(mesh.nodes[:, 0] <= 1e-12)
    if order == 1:
        return mesh, [(int(n), c) for n in held for c in range(3)]
    q = quadratic_mesh3d(mesh)
    edges, on = np.asarray(q.edges), np.zeros(len(mesh.nodes), bool)
    on[held] = True
    nodes = [*held.tolist(), *(np.flatnonzero(on[edges[:, 0]] & on[edges[:, 1]]) + len(mesh.nodes)).tolist()]
    return q, [(int(n), c) for n in nodes for c in range(3)]


def test_the_effective_mass_is_the_mass_matrix_on_a_unit_motion():
    """Four-node tetrahedra: (phi^T M e)^2 with galerkin's own consistent mass; summed over every mode, each axis gives
    e^T M_fa M_ff^-1 M_af e, at most the mass."""
    from galerkin.assembly3d import assemble_mass_3d
    from simcase import solve_structural_modes3d
    mesh, held = _bar(3)
    rho = 7850.0
    free_count = 3 * len(mesh.nodes) - len(held)
    solution, _, _ = solve_structural_modes3d(mesh, held, 2e11, 0.3, rho, free_count)
    shapes = np.asarray(solution.mass_normalized_displacement)
    rho_t = np.full(len(mesh.tets), rho)
    got = cad_modes.effective_masses(np.asarray(mesh.nodes), np.asarray(mesh.tets), rho_t, shapes)
    scalar = assemble_mass_3d(mesh, rho)
    for axis in range(3):
        expected = (shapes[:, :, axis] @ (scalar @ np.ones(len(mesh.nodes)))) ** 2
        assert np.allclose(got[:, axis], expected, rtol=1e-12, atol=1e-18)
    fixed = np.zeros(len(mesh.nodes), bool)
    fixed[[n for n, _ in held]] = True
    m = scalar.toarray()
    schur = m[~fixed][:, ~fixed]
    coupling = m[~fixed] @ np.ones(len(mesh.nodes))
    total = float(coupling @ np.linalg.solve(schur, coupling))
    mass = rho * 0.06 * 0.01 * 0.01
    for axis in range(3):
        assert math.fsum(got[:, axis]) == pytest.approx(total, rel=1e-9) and total <= mass * (1 + 1e-12)


def test_the_ten_node_weights_are_the_integrals_of_its_shape_functions():
    from galerkin._quadratic_bulk3d import tet10_basis
    rng = np.random.default_rng(1)
    points = rng.dirichlet(np.ones(4), size=400_000)                 # uniform over the tetrahedron
    values, _ = tet10_basis(points)
    assert np.allclose(values.mean(axis=0), cad_modes._WEIGHTS[10], atol=2e-3)
    assert math.fsum(cad_modes._WEIGHTS[10]) == pytest.approx(1.0) and math.fsum(cad_modes._WEIGHTS[4]) == 1.0


def test_a_shape_is_signed_by_its_largest_component_and_scaled_to_one():
    phi = np.array([[[0.0, -2.0, 0.0], [1.0, 0.0, 0.0]], [[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]])
    out = cad_modes.signed(phi)
    assert np.array_equal(out[0], [[0.0, 1.0, 0.0], [-0.5, 0.0, 0.0]])
    assert np.array_equal(out[1], phi[1])                            # equal magnitudes: the first in node order is kept positive
    assert np.array_equal(cad_modes.signed(-phi), out)


def _mode(f, residual=1e-12, masses=(0.0, 0.0, 0.0)):
    return dict(frequency_hz=f, relative_residual=residual, relative_rounding=1e-12, effective_mass_kg=list(masses))


def test_a_record_is_refused_when_a_check_fails():
    assert cad_modes.record_refusal([_mode(1.0), _mode(1.0), _mode(2.0)], 1.0) is None
    for modes, mass in (([_mode(1.0, residual=2e-6)], 1.0), ([_mode(2.0), _mode(1.0)], 1.0), ([_mode(0.0)], 1.0),
                        ([_mode(float("nan"))], 1.0), ([_mode(1.0, masses=(0.6, 0, 0)), _mode(2.0, masses=(0.4 + 2e-9, 0, 0))], 1.0)):
        out = cad_modes.record_refusal(modes, mass)
        assert out["code"] == "CAD_STRUCTURE" and out["params"] == {"reason": "modes"}, out
    assert cad_modes.record_refusal([_mode(1.0, masses=(0.6, 0, 0)), _mode(2.0, masses=(0.4 + 5e-10, 0, 0))], 1.0) is None


def test_the_count_before_the_factorization(monkeypatch):
    from simcase.studio import cad_memory
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 8192)
    monkeypatch.setattr(cad_memory, "resident_mb", lambda: 400.0)
    nodes, tets = np.zeros((10_000, 3)), np.zeros((1, 4), dtype=int)
    small = cad_fill.modes_check(nodes[:3000], tets, [], 1)
    assert small == dict(fits=True, factor_mb=0.0, method="small")
    seen = {}

    def referee(num_nodes, tets_, held, limit_mb, **kw):
        seen.update(num_nodes=num_nodes, limit_mb=limit_mb, nodes=kw.get("nodes") is not None, modes=kw.get("modes"),
                    held=list(held))
        return dict(entries=10 ** 9, path="dissection", blocks=2, unknowns=29_996)
    monkeypatch.setattr(cad_fill, "run_referee", referee)
    prescribed = {(0, 0): 0.0, (0, 1): 0.0, (0, 2): 0.0, (1, 0): 0.0}
    got = cad_fill.modes_check(nodes, tets, prescribed, 2)
    assert seen == dict(num_nodes=10_000, limit_mb=int(cad_fill.REFEREE_SHARE * 8192), nodes=True, modes=True, held=[0])
    need = 400.0 + cad_fill.MODES_LOW_BYTES * 10 ** 9 / 2 ** 20
    assert got == dict(fits=need <= 8192, factor_mb=need, method="count", counts=dict(entries=10 ** 9, path="dissection", blocks=2, unknowns=29_996))
    for answer, method in ((dict(capped="watchdog"), "count_capped"), (dict(error="boom"), "count_failed")):
        monkeypatch.setattr(cad_fill, "run_referee", lambda *a, answer=answer, **k: answer)
        out = cad_fill.modes_check(nodes, tets, prescribed, 2)
        assert out["method"] == method and out["fits"] is False
        assert out["factor_mb"] == cad_limits.factor_mb_p2(3 * 10_000 - 4)


def test_the_child_counts_the_largest_uncoupled_part():
    """Two separate bars, one twice the other: the engine solves them one at a time, so the count is the larger's."""
    from galerkin.mesh3d import box_mesh
    from simcase import modes_factor_counts
    a, b = box_mesh(0.1, 0.01, 0.01, 20, 2, 2), box_mesh(0.2, 0.01, 0.01, 40, 2, 2)
    nodes = np.vstack([a.nodes, b.nodes + [0.0, 0.05, 0.0]])
    tets = np.vstack([a.tets, b.tets + len(a.nodes)])
    held = [*np.flatnonzero(a.nodes[:, 0] <= 1e-12), *(np.flatnonzero(b.nodes[:, 0] <= 1e-12) + len(a.nodes))]
    both = modes_factor_counts(nodes, tets, held)
    alone = modes_factor_counts(b.nodes, b.tets, np.flatnonzero(b.nodes[:, 0] <= 1e-12))
    assert both == dict(alone, blocks=2) and alone["blocks"] == 1
    answer = cad_fill.run_referee(len(nodes), tets, held, 2048, nodes=nodes, modes=True)
    assert answer == both


def test_the_child_counts_the_free_components():
    """A support that holds one component of some nodes: the count's unknowns are the free components, and the path is
    the engine's on them (a box whose node pattern alone would put it on SuperLU's own order)."""
    from galerkin.mesh3d import box_mesh
    from simcase import modes_factor_counts
    mesh = box_mesh(0.08, 0.07, 0.07, 8, 7, 7)
    nodes, tets = np.asarray(mesh.nodes), np.asarray(mesh.tets)
    held = np.flatnonzero(nodes[:, 0] <= 1e-12)
    partly = [3 * int(n) + 2 for n in np.flatnonzero(nodes[:, 2] <= 1e-12) if n not in set(held)]
    count = modes_factor_counts(nodes, tets, held, partly)
    assert count["unknowns"] == 3 * (len(nodes) - len(held)) - len(partly) and count["path"] == "dissection"
    assert cad_fill.run_referee(len(nodes), tets, held, 2048, nodes=nodes, modes=True, components=partly) == count
    prescribed = {(int(n), c): 0.0 for n in held for c in range(3)} | {(n // 3, n % 3): 0.0 for n in partly}
    seen = {}
    real = cad_fill.run_referee

    def watched(*args, **options):
        seen.update(options)
        return real(*args, **options)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(cad_fill, "run_referee", watched)
        patch.setattr(cad_fill, "MODES_UNCOUNTED", 0)
        assert cad_fill.modes_check(nodes, tets, prescribed, 1)["counts"] == count
    assert sorted(seen["components"]) == sorted(partly)


def test_the_memory_refusal_names_what_was_counted(monkeypatch):
    monkeypatch.setattr(cad_limits, "limit_mb", lambda: 8192)
    out = cad_modes.modes_memory_refusal(200_000, dict(fits=False, factor_mb=9000.2, method="count"), 2)
    assert out["code"] == "CAD_STRUCTURE" and out["ok"] is False
    assert out["params"] == {"reason": "modes_memory", "unknowns": 200_000, "factor_mb": 9001, "limit_mb": 8192,
                             "element_order": 2}
    assert list(out["params"]) == ["reason", "unknowns", "factor_mb", "limit_mb", "element_order"]
    assert "about 9,001 MB, over the 8,192 MB memory limit" in out["refused"] and "nothing was factored" in out["refused"]


def test_the_solve_kinds_and_limits_of_a_modes_study():
    assert cad_limits.solve_kinds({"kind": "modes", "count": 6}) == ["modes"]
    assert cad_limits.solve_kinds({"kind": "modes", "count": 6, "element_order": 2}) == ["modes_p2"]
    # section 6: the element and unknowns limits of a structural study
    assert cad_mesh.element_limits(["modes"]) == cad_mesh.element_limits(["structural"])
    assert cad_mesh.element_limits(["modes_p2"]) == cad_mesh.element_limits(["structural_p2"])
    assert cad_limits.second_order(["modes_p2"]) and not cad_limits.second_order(["modes"])
    # no other kind's model has a modes term
    assert "modes" not in cad_limits.SLOPES and "modes_p2" not in cad_limits.SLOPES_P2
    for kind in ("modes", "modes_p2"):
        base, slope = cad_limits.MODES_MEMORY[kind]
        assert cad_limits.memory_mb([kind], 100_000, 20_000) == pytest.approx(base + slope * 100)
        assert cad_limits.time_s([kind], 100_000) == pytest.approx(cad_limits.TIME_BASE_S + cad_limits.MODES_TIME_SLOPES[kind] * 100)


def test_a_record_of_too_many_shape_values_is_refused_after_meshing():
    from simcase.studio import cad_study
    tets = np.array([[0, 1, 2, 3], [1, 2, 3, 4]])
    split = dict(tetrahedra=tets, regions=np.zeros(2, dtype=int), bodies=["body1"])
    checked = dict(study=dict(id="s1", kind="modes", count=40))
    assert cad_study.modes_record_refusal(checked, split) is None
    big = dict(tetrahedra=np.arange(4 * 50_000).reshape(-1, 4), regions=np.zeros(50_000, dtype=int), bodies=["body1"])
    out = cad_study.modes_record_refusal(checked, big)                  # 40 x 3 x 200,000 = 24,000,000
    assert out["code"] == "CAD_RESULT_LIMIT"
    assert out["params"] == {"reason": "record", "values": 24_000_000, "limit": cad_study.RECORD_VALUES}
    assert cad_study.modes_record_refusal(dict(study=dict(id="s1", kind="structural")), big) is None


def test_the_summary_follows_each_frequency_by_its_place():
    record = dict(result="cad-modes-v1", study="s7",
                  document=dict(studies=[dict(id="s7", name="F", kind="modes", count=2, element_order=2)]),
                  values=dict(modes=[_mode(10.5), _mode(31.25)], mass_kg=1.5, bodies={}))
    assert cad_sweep.record_summary(record) == [["element_order", 2], ["mode_1_hz", 10.5], ["mode_2_hz", 31.25],
                                                ["mass_kg", 1.5]]
    assert cad_sweep.summary_unit("mode_1_hz") == "Hz" and cad_sweep.summary_unit("mass_kg") == "kg"


def test_the_warnings_carry_the_codes_simcase_documents():
    """Section 4: a slender cantilever of linear tetrahedra locks, and says so as W-P1-LOCKING."""
    from simcase import solve_structural_modes3d
    mesh, held = _bar(12)
    _, _, said = solve_structural_modes3d(mesh, held, 2e11, 0.3, 7850.0, 2)
    assert said and {w["code"] for w in said} == {"W-P1-LOCKING"} and all(w["message"] for w in said)


def test_superlus_failure_for_memory_is_a_memory_error(monkeypatch):
    """Under the address-space backstop SuperLU's factorization fails as SystemError ("gstrf was called with invalid
    arguments", measured on a part whose fallback factorization outgrew the limit); the solve raises MemoryError for
    the caller's CAD_RESULT_LIMIT memory. Any other SystemError is not taken for one."""
    import galerkin.structural_modes3d
    from simcase import solve_structural_modes3d

    def solve_with(error):
        def fails(*a, **k):
            raise error
        monkeypatch.setattr(galerkin.structural_modes3d, "solve_structural_modes_3d", fails)
        mesh, held = _bar(3)
        return solve_structural_modes3d(mesh, held, 2e11, 0.3, 7850.0, 2)
    with pytest.raises(MemoryError):
        solve_with(SystemError("gstrf was called with invalid arguments"))
    with pytest.raises(SystemError):
        solve_with(SystemError("something else"))
