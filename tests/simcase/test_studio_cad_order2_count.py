# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The memory counted for an order 2 structure's factorization (cad_document_v16.md section 32): the bound against the
factorizations it was fitted to and judged on (data/cad_factor_fronts_p2.json), the question asked again before the
factorization begins, and what follows a Cholesky factor that is refused, whose memory is given back first."""
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from simcase import dense_factor_counts_p2
from simcase.studio import cad_fill, cad_limits, cad_memory, cad_structure_p2, cad_study
from test_studio_cad_fill import voxel_mesh
from test_studio_cad_order2_limits import Jobs, bimetal_cantilever, native  # noqa: F401  (native: a fixture)

FRONTS = json.loads((Path(__file__).parent / "data" / "cad_factor_fronts_p2.json").read_text())["runs"]


class Lifted:
    def __init__(self, q):
        self.nodes, self.tets, self.unknowns = np.asarray(q.nodes), np.asarray(q.tets), 3 * len(q.nodes)


@pytest.mark.parametrize("run", FRONTS, ids=lambda r: r["model"])
def test_every_measured_factorization_is_at_or_below_095_of_its_count(run):
    share = run["peak_mb"] / cad_fill.fronts_mb(run, run["held_mb"])
    assert 0.80 < share <= 0.95, share
    # counted before the matrix is there: what a run holds then is the matrix's entries, unless an iteration failed first
    if not run.get("after_iteration"):
        assert run["peak_mb"] <= 0.95 * cad_fill.fronts_mb(run)


def test_the_check_counts_the_fronts_in_its_child(monkeypatch):
    q, held = voxel_mesh("cubearm", 0.5)
    lifted, prescribed = Lifted(q), {(int(n), c): 0.0 for n in held for c in range(3)}
    counts = dense_factor_counts_p2(q.nodes, q.tets, held)
    need = cad_fill.fronts_mb(counts)
    for limit, fits in ((math.ceil(need), True), (int(need), False)):
        monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, str(limit))
        out = cad_fill.check(lifted, prescribed)
        assert out == dict(fits=fits, factor_mb=need, method="referee", counts=counts)


def test_a_thin_mesh_keeps_the_count_of_the_general_factor(monkeypatch):
    q, held = voxel_mesh("rod45", 2.0)
    assert dense_factor_counts_p2(q.nodes, q.tets, held) is None
    answer = cad_fill.run_referee(len(q.nodes), q.tets, held, 4096, nodes=q.nodes)
    assert answer == cad_fill.run_referee(len(q.nodes), q.tets, held, 4096) and "entries" in answer
    assert dense_factor_counts_p2(q.nodes, q.tets, np.arange(len(q.nodes))) is None               # nothing is free


def test_the_question_before_the_factorization_counts_what_the_run_holds(monkeypatch):
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "8192")

    class Counted:
        factor_check = dict(fits=True, factor_mb=6000.0, method="referee", counts=dict(numbers=400_000_000, matrix_entries=40_000_000))
    ask, base = cad_fill.before_factorization(Counted), cad_fill.fronts_mb(Counted.factor_check["counts"], 0.0)
    for held, may in ((None, True), (8192 - base, True), (8193 - base, False)):
        monkeypatch.setattr(cad_memory, "resident_mb", lambda held=held: held)
        assert ask(400_000) is may, held
    assert Counted.factor_check["fits"] is False and Counted.factor_check["factor_mb"] == pytest.approx(8193.0)
    # the refusal then says what it would have needed beside what the run held
    exc = ValueError("the elastic system of 400,000 unknowns was not solved: the iteration was not accepted (its cap, its "
                     "correction test or a check of the solve), and direct_fallback is off, so nothing was factored")
    refused = cad_structure_p2.unsolved_refusal(exc, 400_000, Counted.factor_check)
    assert "factoring it would need about 8,193 MB, over the 8,192 MB limit" in refused["refused"]
    assert refused["params"]["factor_check"] == "referee" and "counts" not in refused["params"]
    # decided without counts: the first answer stands
    Counted.factor_check = dict(fits=True, factor_mb=100.0, method="n2")
    monkeypatch.setattr(cad_memory, "resident_mb", lambda: 1e6)
    assert ask(400_000) is True


def test_a_structure_whose_cholesky_factor_is_refused_is_iterated(native, monkeypatch):  # noqa: F811
    """The bimetal cantilever reaches far from its support. Its section is small and it is not nearly singular, so dense fronts
    are asked for at any size here, and every Cholesky factor is taken for nearly singular. AMG's iteration is accepted; the
    diagonal one, without PyAMG, is not, and the general factor follows it."""
    import simcase
    from galerkin import _elasticity3d, _elimination
    from simcase.studio import cad_structure
    monkeypatch.setenv(cad_limits.LIMIT_VARIABLE, "8192")
    meshed = cad_study.mesh_run(cad_study.check(bimetal_cantilever(2.0), "study99", 2.0, None), Jobs())
    mesh = cad_study.Mesh(meshed["volume"], meshed["inputs"])
    el = cad_structure._Elastic(mesh, meshed["inputs"]["structure"])
    former = cad_structure_p2.solve(cad_structure_p2.Lifted(mesh), el)[0]
    assert former.solver_path["factorized"]                            # SuperLU's: too few couplings for dense fronts
    released, release = [], _elimination.Elimination.release
    monkeypatch.setattr(_elasticity3d, "DEFINITE_COUPLINGS", 0)
    monkeypatch.setattr(_elimination, "NEAR_SINGULAR", 1.0)
    monkeypatch.setattr(_elimination.Elimination, "release", lambda self: released.append(1) or release(self))
    for amg in sorted({False, simcase.amg_available()}):               # CI's macOS and Windows have no PyAMG
        monkeypatch.setattr(simcase, "amg_available", lambda amg=amg: amg)
        released.clear()
        solution = cad_structure_p2.solve(cad_structure_p2.Lifted(mesh), el)[0]
        assert released == [1] and dict(solution.solver_path, iterations=0) == dict(
            preconditioner="amg" if amg else "diagonal", iterations=0, factorized=not amg)
        assert np.abs(solution.displacement - former.displacement).max() <= 1e-8 * np.abs(former.displacement).max()


#: a cube of 45,000 unknowns whose Cholesky factor is refused; what the process holds, as the watchdog reads it, before the
#: fronts, after the refusal, with the fronts dropped, and after the call that gives freed memory back
RELEASE = """
import gc, json
import numpy as np
from galerkin import QuadraticMesh3D, _elimination as e
from galerkin.core import heap
from galerkin import _elasticity3d, _solid_elasticity3d
from galerkin.mesh3d import box_mesh
from simcase.studio.cad_memory import resident_mb
out, fronts = {}, e.Fronts
def made(*args):
    out["before"] = resident_mb()
    return fronts(*args)
def release(self):
    out["refused"] = resident_mb()
    self.fronts = None
    gc.collect()
    out["dropped"] = resident_mb()
    out["called"] = heap.give_back()
    out["given_back"] = resident_mb()
e.Fronts, e.NEAR_SINGULAR, e.Elimination.release = made, 1.0, release
mesh = QuadraticMesh3D.from_mesh(box_mesh(0.06, 0.06, 0.06, 12, 12, 12))
held = {(int(n), c): 0.0 for n in np.flatnonzero(mesh.nodes[:, 2] == 0.0) for c in range(3)}
system = _solid_elasticity3d.equilibrium(mesh, prescribed_displacement=held, youngs_modulus=2e11, poisson_ratio=0.3,
                                         body_force_density=(0.0, 0.0, -7.8e4))
_elasticity3d.factor_operator = lambda operator: None       # the general factor is not what is measured
system.factor.use_direct()
print(json.dumps(out))
"""


def test_a_refused_cholesky_factor_gives_its_memory_back(capsys):
    """On Linux (glibc) most of what the fronts took; what macOS and Windows give back is printed (CI's CAD run on both).
    Where nothing came back the general factor would reach the limit sooner: the watchdog stops it and the run iterates."""
    proc = subprocess.run([sys.executable, "-c", RELEASE], capture_output=True, text=True, timeout=600,
                          env={**os.environ, "PYTHONPATH": os.pathsep.join(sys.path)})
    assert proc.returncode == 0, proc.stderr
    got = json.loads(proc.stdout.splitlines()[-1])
    with capsys.disabled():
        print(f"\n{sys.platform}: " + ", ".join(f"{k} {v if isinstance(v, bool) else round(v)}" for k, v in got.items()))
    took = got["refused"] - got["before"]
    assert got["given_back"] <= got["refused"] + 1.0
    if sys.platform.startswith("linux") and got["called"]:
        assert took > 100 and got["given_back"] - got["before"] <= 0.25 * took
