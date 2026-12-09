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

Measured (Linux x86_64, CPython 3.12, numpy 2.5.4, scipy 1.18.1, scipy-openblas 0.3.34.106.0, one thread,
L = 0.04 m). Runs: the third run with the script as it prints the factor's nonzeros; rows marked * are from the first
two runs with its first version, before the nonzeros were printed. galerkin.maxwell3d was the same in all runs.

    order  size (m)  tetrahedra  free unknowns  nnz(L)+nnz(U)  peak GiB  seconds
    2      0.0025     5,987      34,394          17,061,846     0.795       7.6
    2      0.002     10,926      64,086          49,065,726     2.047      28.8
    2      0.0017    16,986     100,764          93,883,884     3.770      67.9
    2      0.0015    24,449     145,920         177,095,568     7.244     211.4
    1      0.003*     3,503       3,477              -          0.145       2.1
    1      0.0025     5,987       5,931           1,035,854     0.226       5.3
    1      0.002     10,926      11,223           2,900,284     0.518      16.5
    1      0.0017    16,986      17,780           5,922,624     1.027      52.6
    1      0.0015    24,449      25,858          10,338,836     2.183     210.7
    1      0.0014    29,769      31,682          15,552,366     3.714     419.1
    1      0.0013    36,047      38,543          20,140,132     4.622     544.9
    1      0.0012*   45,749      49,083              -          8.571    1281.3

Stopped by hand in the first run, no value: order 2 at 0.0013 and order 1 at 0.001. The first two runs agree
with the third within 0.01 GiB where both measured. At equal free unknowns order 1 fills in far more than
order 2 (order 1 at 31,682 unknowns: 15.6 M nonzeros; order 2 at 34,394: 17.1 M); this is reported, not
explained here, and galerkin.maxwell3d is not changed by this kind.

Exact free unknowns of the registered validation guide (meshing only, checked against the solver's free
count), by mesh level m: order 1: 57, 555, 3,545, 24,772 (m = 1, 2, 4, 8); order 2: 438, 3,404, 20,822,
140,750.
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
