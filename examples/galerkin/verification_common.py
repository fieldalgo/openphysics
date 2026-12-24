# Copyright 2026 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Command line shared by the verification_*.py examples of this folder.

Each example defines

    TITLE       one line
    REFERENCE   {quantity: (published value, unit)}
    REFERENCE_KIND optional: what to call those values when they are not published
    LADDER      the mesh levels of the documented result, coarse to fine
    CI_LADDER   the shorter ladder of the test suite (--quick)
    SMOKE_LEVEL optional: a level coarser than that, for --smoke
    solve(level) -> {quantity: computed value}

and calls ``run(globals())``. ``--smoke`` solves one coarse level only. Run without a
module this file lists the examples:

    python examples/galerkin/verification_common.py
"""
import argparse
import json
import time
from pathlib import Path


def richardson(coarse, middle, fine, ratio=2.0):
    """(value extrapolated to zero mesh size, observed order) from three levels of one refinement
    ratio; the value is None when the differences do not shrink."""
    import numpy as np
    first, second = middle - coarse, fine - middle
    if second == 0 or first/second <= 1:
        return None, float('nan')
    order = np.log(first/second)/np.log(ratio)
    return fine + second/(ratio**order - 1), order


def carved_box(x, y, z, keep):
    """A Mesh3D of the boxes of the grid x, y, z (increasing coordinates) whose centres satisfy ``keep((M, 3) points)``,
    six tetrahedra to a box, without face tags."""
    import numpy as np
    from itertools import permutations
    from galerkin.mesh3d import Mesh3D
    x, y, z = (np.asarray(v, dtype=float) for v in (x, y, z))
    shape = (len(x) - 1, len(y) - 1, len(z) - 1)
    i, j, k = (v.ravel() for v in np.meshgrid(*(np.arange(n) for n in shape), indexing='ij'))
    centre = np.column_stack([(v[a] + v[a + 1])/2 for v, a in ((x, i), (y, j), (z, k))])
    kept = np.asarray(keep(centre), dtype=bool)
    stride = np.array([len(y)*len(z), len(z), 1])
    first = (np.column_stack([i, j, k])[kept] @ stride)
    tets = np.vstack([np.column_stack([first, *(first + s for s in np.cumsum(stride[list(order)]))])
                      for order in permutations(range(3))])
    nodes = np.stack(np.meshgrid(x, y, z, indexing='ij'), axis=-1).reshape(-1, 3)
    used, tets = np.unique(tets, return_inverse=True)
    return Mesh3D(nodes[used], tets.reshape(-1, 4))


def extruded(nodes, triangles, levels):
    """(nodes, tetrahedra, plane triangle of each tetrahedron) of a plane mesh drawn along z through ``levels``. The diagonals follow the
    order of the plane nodes in y, then x, so that opposite sides of a periodic cell are cut alike."""
    import numpy as np
    rank = np.empty(len(nodes), int)
    rank[np.lexsort(np.round(nodes.T/np.ptp(nodes), 9))] = np.arange(len(nodes))
    a, b, c = np.take_along_axis(triangles, np.argsort(rank[triangles], axis=1), axis=1).T
    n, tets = len(nodes), []
    for k in range(len(levels) - 1):
        low, top = k*n, (k + 1)*n
        tets += [np.column_stack([a + low, b + low, c + low, c + top]), np.column_stack([a + low, b + low, b + top, c + top]),
                 np.column_stack([a + low, a + top, b + top, c + top])]
    tets = np.vstack(tets)
    space = np.column_stack([np.tile(nodes, (len(levels), 1)), np.repeat(levels, n)])
    corner = space[tets]
    turned = np.linalg.det(corner[:, 1:] - corner[:, :1]) < 0
    tets[turned] = tets[turned][:, [0, 1, 3, 2]]
    return space, tets, np.tile(np.arange(len(triangles)), 3*(len(levels) - 1))


def held_on(mesh, conditions):
    """{(node, component): 0.0} for ``conditions``, a list of (axis, coordinate, components): the components are held on
    the nodes of the plane x_axis = coordinate."""
    import numpy as np
    held, slack = {}, 1e-9*np.ptp(mesh.nodes)
    for axis, coordinate, components in conditions:
        for node in np.flatnonzero(np.abs(mesh.nodes[:, axis] - coordinate) < slack):
            held |= {(int(node), component): 0.0 for component in components}
    return held


def table(case, results, seconds=None):
    """The rows of ``results`` ({level: {quantity: value}}) beside the published values."""
    lines = [case['TITLE'], '']
    for name, (reference, unit) in case['REFERENCE'].items():
        lines.append(f"{name}: {case.get('REFERENCE_KIND', 'published')} {reference:g} {unit}")
        for level, values in results.items():
            if name in values:
                off = values[name] - reference
                relative = f" ({100*off/reference:+.3f} %)" if reference else ''
                lines.append(f"    level {level!s:>12}: {values[name]:.6g}  difference {off:+.3g}{relative}")
    if seconds is not None:
        lines.append(f"\n{seconds:.1f} s")
    return '\n'.join(lines)


def run(case, argv=None):
    parser = argparse.ArgumentParser(description=case['__doc__'],
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--quick', action='store_true', help="the short mesh ladder of the test suite")
    group.add_argument('--smoke', action='store_true', help="the coarsest mesh only")
    parser.add_argument('--json', metavar='FILE', help="also write the numbers to FILE")
    args = parser.parse_args(argv)
    ladder = case['CI_LADDER'] if args.quick else case['LADDER']
    if args.smoke:
        ladder = (case.get('SMOKE_LEVEL', case['CI_LADDER'][0]),)
    start, results = time.perf_counter(), {}
    for level in ladder:
        results[level] = case['solve'](level)
    print(table(case, results, time.perf_counter() - start))
    if args.json:
        Path(args.json).write_text(json.dumps({str(k): v for k, v in results.items()}, indent=1, default=float),
                                   encoding='utf-8')
    return results


if __name__ == '__main__':
    for path in sorted(Path(__file__).resolve().parent.glob('verification_*.py')):
        if path.name != Path(__file__).name:
            text = path.read_text(encoding='utf-8')
            print(f"{path.name:42} {text.split('TITLE = ', 1)[1].splitlines()[0].strip(chr(34))}")
