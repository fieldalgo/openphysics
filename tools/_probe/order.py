"""One level of V6 with three elimination orders: times and results."""
import resource
import sys
import time

import numpy as np
import scipy.sparse.linalg as spla

import galerkin._waveguide_kernels as W
from galerkin.core.dissection import OrderedFactor, nested_dissection
from open_boundary_fixtures import build, scaled, solve

real, assembled, free_dofs, seen = spla.splu, W._assembled, W._free_dofs, {}
SYM = {"SymmetricMode": True}


def keep_mesh(mesh, *a, **k):
    out = assembled(mesh, *a, **k)
    points = np.vstack([mesh.nodes[out[2].edges].mean(1), mesh.nodes])
    seen["points"] = np.column_stack([points, np.zeros(len(points))])
    seen["edges"] = out[2].num_edges
    return out


def keep_free(*a, **k):
    seen["free"] = free_dofs(*a, **k)
    return seen["free"]


W._assembled, W._free_dofs = keep_mesh, keep_free


def mmd(a, **_):
    return real(a, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.1, options=SYM)


def dissected(a, **_):
    free = seen["free"]
    points = seen["points"][free if a.shape[0] == len(free) else free[free >= seen["edges"]]]
    t = time.perf_counter()
    order = nested_dissection(a, points)
    print("   order %.1f s" % (time.perf_counter() - t))
    return OrderedFactor(real(a[order][:, order].tocsc(), permc_spec="NATURAL", diag_pivot_thresh=0.1, options=SYM), order)


def timed(factor):
    def call(a, **k):
        t = time.perf_counter()
        lu = factor(a, **k)
        print("   n %d fill %.2e factor %.1f s" % (a.shape[0], lu.nnz, time.perf_counter() - t))
        return lu
    return call


document = scaled(build("strip_substrate", 2, single=True), float(sys.argv[1]))
for name, factor in (("nd", dissected), ("mmd", mmd), ("colamd", real)):
    W.spla.splu = timed(factor)
    start = time.perf_counter()
    n, loss, _, candidates = solve(document)
    print(sys.argv[1], name, "%.1f s" % (time.perf_counter() - start), n, loss, "worst residual %.1e" %
          max(c["relative_residual"] for c in candidates),
          "peak %.1f GB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6), flush=True)
