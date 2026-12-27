"""C2: the compiled legalization returns exactly the topology of the rational Python path.

Importing this module (as a pytest plugin with -p c2check, or from c2_fixtures.py) forces
candidate_order='canonical' in meshine.refine.generate and checks every canonical_topology call
both ways. Counts are written to $C2_OUT at exit.
"""
import atexit, json, os
import numpy as np
import meshine, meshine.refine as refine, meshine._canonical_delaunay as cd

assert cd._canonical is not None, 'meshine._exact is not built'
stats = dict(calls=0, mismatches=0, triangles=0, examples=[])
_compiled = cd.canonical_topology


def checked(points, simplices, neighbors=None):
    assert neighbors is not None
    a = _compiled(points, simplices, neighbors)
    cd._PYTHON_ONLY = True
    try:
        b = _compiled(points, simplices, neighbors)
    finally:
        cd._PYTHON_ONLY = False
    stats['calls'] += 1; stats['triangles'] += len(a.simplices)
    same = (np.array_equal(a.simplices, b.simplices) and np.array_equal(a.neighbors, b.neighbors)
            and all(np.array_equal(x, y) for x, y in zip(a.vertex_neighbor_vertices, b.vertex_neighbor_vertices)))
    if not same:
        stats['mismatches'] += 1
        if len(stats['examples']) < 5:
            stats['examples'].append(dict(points=len(points), triangles=len(a.simplices)))
    return a


_generate = refine.generate


def generate(*args, **kwargs):
    kwargs['candidate_order'] = 'canonical'
    return _generate(*args, **kwargs)


refine.canonical_topology = checked
refine.generate = meshine.generate = generate
import sys
for name, mod in list(sys.modules.items()):
    if getattr(mod, 'generate', None) is _generate:
        mod.generate = generate


@atexit.register
def _write():
    out = os.environ.get('C2_OUT')
    if out:
        with open(out, 'w') as f:
            json.dump(stats, f, indent=1)
