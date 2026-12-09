# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Peak memory of em.driven3d's assembly and factorization on toy guides: the measurement behind the kind's
unknown-count limit (not a test; not the registered validation guide).

A toy guide [0, 0.03] x [0, 0.012] x [0, L] m (ports z0 and z1, vacuum, 7 GHz) is meshed through the kind's
route (build_mesh3d of an em.driven3d document); one child process then runs galerkin.maxwell3d's _setup on
it (assembly and factorization of the free block, no right-hand side, no solve, no S) and prints the free
unknown count. The parent process starts that one child and reads its peak resident memory from
resource.getrusage(RUSAGE_CHILDREN).ru_maxrss (KiB on Linux). One thread.

    python tests/simcase/em_driven3d_memory.py measure <element_order> <element_size_m> <length_m>

prints one line: element order, element size, length, tetrahedra, free unknowns, the factor's nonzeros
nnz(L) + nnz(U) (a fill-in diagnostic, reported only), peak GiB, seconds, numpy, scipy and the BLAS
configuration.
"""
import json
import os
import pathlib
import resource
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[2]
SOURCES = [ROOT / "packages" / name / "src" for name in ("galerkin", "simcase", "physmat", "meshloom", "meshine",
                                                         "gmshio")]


def toy(element_order, element_size, length):
    comp = {"dimension": "3d", "length_unit": "m",
            "domain": {"xmin": 0, "xmax": 0.03, "ymin": 0, "ymax": 0.012, "zmin": 0, "zmax": length},
            "background": {"material": "physmat:vacuum"}, "features": []}
    return {"openphysics": "0.3", "name": "toy guide", "geometry": {"version": 1, "components": {"g": comp}},
            "materials": {}, "physics": {"em1": {"type": "em.driven3d", "frequency": "7 GHz", "ports": ["z0", "z1"],
                                                 "element_order": element_order}},
            "mesh": {"element_size": f"{element_size!r} m"}}


def child(element_order, element_size, length):
    from galerkin import maxwell3d
    from simcase import Document, em_driven3d
    from simcase import thermal3d as t3
    doc = Document.from_dict(toy(element_order, element_size, length))
    doc.validate()
    mesh, _route, built = t3.build(doc)
    solve_mesh, kwargs, _tags = em_driven3d.solver_call(doc, mesh, built)
    setup = maxwell3d._setup(solve_mesh, kwargs["frequency"], kwargs["relative_permittivity"], kwargs["port_faces"],
                             kwargs["absorbing_faces"], kwargs["element_order"])
    free, lu = setup[6], setup[7]
    print(json.dumps({"tetrahedra": int(solve_mesh.num_tets), "free_unknowns": int(len(free)),
                      "lu_nonzeros": int(lu.L.nnz + lu.U.nnz)}))


def measure(element_order, element_size, length):
    import numpy
    import scipy
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONPATH=os.pathsep.join(str(p) for p in SOURCES))
    start = time.perf_counter()
    out = subprocess.run([sys.executable, str(pathlib.Path(__file__).resolve()), "child", str(element_order),
                          repr(element_size), repr(length)], env=env, capture_output=True, text=True)
    seconds = time.perf_counter() - start
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024 ** 2          # KiB -> GiB
    if out.returncode != 0:
        print(json.dumps({"element_order": element_order, "element_size": element_size, "length": length,
                          "failed": out.returncode, "peak_gib": peak, "seconds": seconds,
                          "stderr_tail": out.stderr.strip().splitlines()[-3:]}))
        return
    counts = json.loads(out.stdout.strip().splitlines()[-1])
    blas = numpy.show_config(mode="dicts")["Build Dependencies"]["blas"]
    print(json.dumps({"element_order": element_order, "element_size": element_size, "length": length, **counts,
                      "peak_gib": peak, "seconds": round(seconds, 1), "numpy": numpy.__version__,
                      "scipy": scipy.__version__, "blas": f"{blas.get('name')} {blas.get('version')}"}))


if __name__ == "__main__":
    mode, order, size, length = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    if mode == "child":
        sys.path[:0] = [str(p) for p in SOURCES]
        child(order, size, length)
    elif mode == "measure":
        measure(order, size, length)
    else:
        raise SystemExit("usage: em_driven3d_memory.py measure|child <element_order> <element_size_m> <length_m>")
