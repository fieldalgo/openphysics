# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""The comparison of galerkin's 3D natural-frequency solve before and after it factors by dense fronts (not collected by
pytest: a measurement, run by hand, one solve at a time).

The criteria, fixed before any result:

a) A part below the dissection threshold (``_structural_eigen.DISSECTION_COUPLINGS``): frequencies, residuals, rounding
   estimates and shapes bit for bit as before.
b) Above it, on every part the old path solves within the memory given: each frequency within
   max(1e-9, 10 x its relative_rounding_estimate) relative to the old one; the same number of modes, the same warnings and
   the same refusals. Shapes: for a mode whose frequency is apart from its neighbours by more than 1e-6 relative, the
   M-weighted correlation |phi_new^T M phi_old| >= 1 - 1e-8; for a group of frequencies within 1e-6 of each other, the
   cosines of the principal angles between the two M-orthonormal subspaces >= 1 - 1e-8.
c) Peak resident memory above what the process held just before the solve: new <= 0.6 x old, on each part of 70,000
   unknowns or more that the old path solves within the memory given.
d) Time of the solve: new <= old on those parts.
e) No existing test, stored value or tolerance changes (checked by the test suite, not here).
f) nist_ctc_03 at element order 1 (143,121 unknowns) finishes, and its peak is within the count's range.

A criterion that is not met is reported as it is.

Usage, each run in a fresh process under a resident-memory watchdog (``--limit-mb``, default 12,800) and an
address-space limit of three times that::

    python tests/galerkin/modes_dense_fronts_compare.py run --src OLD_TREE/packages --out old/ PART...
    python tests/galerkin/modes_dense_fronts_compare.py run --src NEW_TREE/packages --out new/ PART...
    python tests/galerkin/modes_dense_fronts_compare.py compare --src OLD_TREE/packages old/ new/

A PART is an ``.npz`` mesh (``nodes`` (N, 3) m, ``tets`` (T, 4), ``prescribed`` (K, 2) node and component; the server's
own meshing of a CAD part, saved) with ``:2`` for element order 2, or ``box:lx,ly,lz,nx,ny,nz[:2]``, a box of steel held
on its x = 0 face. Steel: E 200 GPa, nu 0.3, rho 7850 kg/m^3; six modes.
"""
import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

COUNT = 6
ROUNDING_FACTOR, FLOOR = 10.0, 1e-9          # b) frequencies
APART, CORRELATION = 1e-6, 1 - 1e-8         # b) shapes
MEMORY_SHARE, LARGE = 0.6, 70_000           # c) and d)


def _mesh(part):
    """``(mesh, prescribed {(node, component): 0.0})`` of a PART, as the server gives them to the engine."""
    from galerkin.mesh3d import Mesh3D, box_mesh
    from galerkin.quadratic_mesh3d import QuadraticMesh3D
    name, _, order = part.partition(":") if not part.startswith("box:") else (part, "", "")
    if part.startswith("box:"):
        spec, _, order = part[4:].partition(":")
        lx, ly, lz, nx, ny, nz = (float(v) for v in spec.split(","))
        mesh = box_mesh(lx, ly, lz, int(nx), int(ny), int(nz))
        pairs = [(int(n), c) for n in np.flatnonzero(np.asarray(mesh.nodes)[:, 0] <= 1e-12) for c in range(3)]
    else:
        data = np.load(name)
        mesh = Mesh3D(data["nodes"], data["tets"])
        pairs = [(int(n), int(c)) for n, c in data["prescribed"].tolist()]
    if order == "2":
        quadratic = QuadraticMesh3D.from_mesh(mesh)
        edges, vertices = np.asarray(quadratic.edges), len(mesh.nodes)
        by = {}
        for n, c in pairs:
            by.setdefault(c, set()).add(n)
        for c, nodes in by.items():
            held = np.zeros(vertices, bool)
            held[list(nodes)] = True
            pairs += [(int(e) + vertices, c) for e in np.flatnonzero(held[edges[:, 0]] & held[edges[:, 1]])]
        mesh = quadratic
    return mesh, {pair: 0.0 for pair in pairs}


def _solve(part, out):
    """One solve in this process; writes ``out``.json and ``out``.npz (the shapes)."""
    import gc
    import warnings
    from galerkin.structural_modes3d import solve_structural_modes_3d
    mesh, prescribed = _mesh(part)
    seen = _watch()
    gc.collect()
    held = [int(line.split()[1]) // 1024 for line in open("/proc/self/status") if line.startswith("VmRSS:")][0]
    row = dict(part=part, unknowns=3 * len(mesh.nodes) - len(prescribed), held_mb=held)
    start = time.perf_counter()
    with warnings.catch_warnings(record=True) as said:
        warnings.simplefilter("always")
        try:
            solution = solve_structural_modes_3d(mesh, youngs_modulus=2e11, poisson_ratio=0.3, mass_density=7850.0,
                                                 prescribed_displacement=prescribed, mode_count=COUNT)
        except Exception as exc:                                          # a refusal is compared too
            row.update(refused=f"{type(exc).__name__}: {exc}")
            solution = None
    row.update(solve_s=time.perf_counter() - start,
               peak_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
               warnings=sorted({f"{type(w.message).__name__}: {w.message}" for w in said}), factors=seen)
    if solution is not None:
        row.update(frequency=[float(f) for f in solution.frequency],
                   relative_residual=[float(r) for r in solution.relative_residual],
                   relative_rounding=[float(r) for r in solution.relative_rounding_estimate])
        np.savez(out.with_suffix(".npz"), shapes=np.asarray(solution.mass_normalized_displacement))
    out.with_suffix(".json").write_text(json.dumps(row))


def _watch():
    """What the solve's factors did (diagnostics, not a criterion): each dense-front L D L^T count with its 2 x 2 pivots,
    smallest pivot ratio and check solve's backward error, or its refusal; each count SuperLU made (a fallback where the
    tree has dense-front counts); each Cholesky factor of K by dense fronts, or its refusal. Empty on a tree without them."""
    seen = []
    try:
        from galerkin.core import cholesky
        from galerkin import _structural_eigen
    except ImportError:
        return seen
    if hasattr(cholesky, "IndefiniteFactor"):
        real_init = cholesky.IndefiniteFactor.__init__

        def init(self, matrix, *, fronts):
            try:
                real_init(self, matrix, fronts=fronts)
            except cholesky.NotPositive as exc:
                seen.append(dict(kind="ldlt", refused=str(exc)))
                raise
            seen.append(dict(kind="ldlt", pairs=self.pairs, smallest=self.smallest, backward=self.backward))
        cholesky.IndefiniteFactor.__init__ = init
    real_count = _structural_eigen.negative_eigenvalues

    def count(*args, **options):
        seen.append(dict(kind="superlu_count"))
        return real_count(*args, **options)
    _structural_eigen.negative_eigenvalues = count
    real_factor = cholesky.Fronts.factor

    def factor(self, matrix):
        try:
            out = real_factor(self, matrix)
        except cholesky.NotPositive as exc:
            seen.append(dict(kind="cholesky", refused=str(exc)))
            raise
        seen.append(dict(kind="cholesky"))
        return out
    cholesky.Fronts.factor = factor
    return seen


def _key(part):
    """A file name of its own for each PART: no dot, so that ``with_suffix`` cuts nothing of it."""
    return part.replace("/", "_").replace(":", "_").replace(",", "_").replace(".", "p")


def run(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    src = Path(args.src)
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(str(p) for p in sorted(src.glob("*/src"))),
           "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    limit = int(args.limit_mb)
    for part in args.parts:
        target = out / _key(part)

        def cap():
            resource.setrlimit(resource.RLIMIT_AS, (3 * limit * 2 ** 20, resource.RLIM_INFINITY))
        child = subprocess.Popen([sys.executable, __file__, "one", part, str(target)], env=env, preexec_fn=cap)
        high, stopped = 0, None
        while child.poll() is None:
            try:
                for line in open(f"/proc/{child.pid}/status"):
                    if line.startswith("VmRSS:"):
                        high = max(high, int(line.split()[1]) // 1024)
            except OSError:
                pass
            if high > limit and stopped is None:
                child.kill()
                stopped = f"resident memory over {limit} MB"
            time.sleep(0.1)
        if stopped or child.returncode:
            target.with_suffix(".json").write_text(json.dumps(dict(part=part, stopped=stopped or f"exit {child.returncode}",
                                                                   resident_high_mb=high)))
        print(part, target.with_suffix(".json").read_text()[:200], flush=True)


def _subspace(a, b, mass):
    """Cosines of the principal angles between the M-orthonormal column spaces of ``a`` and ``b``."""
    return np.linalg.svd(a.T @ (mass @ b), compute_uv=False)


def compare(args):
    sys.path[:0] = [str(p) for p in sorted(Path(args.src).glob("*/src"))]
    old_dir, new_dir = Path(args.old), Path(args.new)
    report = []
    for old_file in sorted(old_dir.glob("*.json")):
        old, new_file = json.loads(old_file.read_text()), new_dir / old_file.name
        if not new_file.exists():
            report.append(dict(part=old["part"], missing="no new run"))
            continue
        new = json.loads(new_file.read_text())
        entry = dict(part=old["part"], unknowns=old.get("unknowns"))
        if "stopped" in old or "stopped" in new:
            entry.update(old=old.get("stopped", "ran"), new=new.get("stopped", "ran"),
                         new_peak_above_held_mb=None if "stopped" in new else new["peak_mb"] - new["held_mb"])
            report.append(entry)
            continue
        same = (old.get("refused") == new.get("refused") and old["warnings"] == new["warnings"]
                and len(old.get("frequency", [])) == len(new.get("frequency", [])))
        entry.update(same_refusal_warnings_count=same)
        if "frequency" in old and "frequency" in new:
            fo, fn = np.array(old["frequency"]), np.array(new["frequency"])
            bound = np.maximum(FLOOR, ROUNDING_FACTOR * np.array(old["relative_rounding"]))
            entry.update(bit_for_bit=bool(old["frequency"] == new["frequency"] and old["relative_residual"] ==
                                          new["relative_residual"] and old["relative_rounding"] == new["relative_rounding"]
                                          and np.array_equal(np.load(old_file.with_suffix(".npz"))["shapes"],
                                                             np.load(new_file.with_suffix(".npz"))["shapes"])),
                         frequency_ok=bool(np.all(np.abs(fn - fo) <= bound * np.abs(fo))),
                         worst_frequency_share=float(np.max(np.abs(fn - fo) / (bound * np.abs(fo)))))
            shapes_old = np.load(old_file.with_suffix(".npz"))["shapes"]
            shapes_new = np.load(new_file.with_suffix(".npz"))["shapes"]
            mass = _mass(old["part"])
            a = shapes_old.reshape(len(fo), -1).T
            b = shapes_new.reshape(len(fn), -1).T
            groups, start = [], 0
            for i in range(1, len(fo) + 1):
                if i == len(fo) or abs(fo[i] - fo[i - 1]) > APART * abs(fo[i]):
                    groups.append(list(range(start, i)))
                    start = i
            worst = min(float(_subspace(a[:, g], b[:, g], mass).min()) for g in groups)
            entry.update(shapes_ok=worst >= CORRELATION, worst_correlation=worst)
        if new.get("unknowns", 0) >= LARGE:
            above_old, above_new = old["peak_mb"] - old["held_mb"], new["peak_mb"] - new["held_mb"]
            entry.update(memory_share=above_new / above_old, memory_ok=above_new <= MEMORY_SHARE * above_old,
                         time_share=new["solve_s"] / old["solve_s"], time_ok=new["solve_s"] <= old["solve_s"])
        entry.update(old_s=old["solve_s"], new_s=new["solve_s"], old_above_mb=old["peak_mb"] - old["held_mb"],
                     new_above_mb=new["peak_mb"] - new["held_mb"])
        factors = new.get("factors", [])
        counts = [f for f in factors if f["kind"] == "ldlt" and "refused" not in f]
        entry.update(new_factors=dict(
            cholesky=sum(f["kind"] == "cholesky" and "refused" not in f for f in factors),
            cholesky_refused=sum(f["kind"] == "cholesky" and "refused" in f for f in factors),
            ldlt=len(counts), ldlt_refused=sum(f["kind"] == "ldlt" and "refused" in f for f in factors),
            superlu_counts=sum(f["kind"] == "superlu_count" for f in factors),
            pairs=sum(f["pairs"] for f in counts), smallest=min((f["smallest"] for f in counts), default=None),
            backward=max((f["backward"] for f in counts), default=None)))
        report.append(entry)
    print(json.dumps(report, indent=1))


def _mass(part):
    """The consistent mass of a PART on all 3 N components, node-major, as the engine assembles it."""
    from galerkin._solid_operators3d import SolidOperators
    mesh, _ = _mesh(part)
    return SolidOperators(mesh, 2e11, 0.3, 7850.0).mass


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "one":
        _solve(sys.argv[2], Path(sys.argv[3]))
        return
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run")
    r.add_argument("--src", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--limit-mb", default=12800)
    r.add_argument("parts", nargs="+")
    c = sub.add_parser("compare")
    c.add_argument("--src", required=True, help="the packages whose mass assembly weighs the shapes (the old tree's)")
    c.add_argument("old")
    c.add_argument("new")
    args = parser.parse_args()
    (run if args.command == "run" else compare)(args)


if __name__ == "__main__":
    main()
