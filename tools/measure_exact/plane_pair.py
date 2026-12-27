"""plane_pair.py SIPI OUT_DIR: trace the plane-pair driver's native mesh, per Delaunay call.

Measurement only. For candidate_order 'stable' (SIPI's own choice) and 'canonical' (forced), runs
the plane-pair probe document (workbench/tests/plane_pair_probe.json) through the desktop engine's
pdn-plane-diagnostics action and records, for every Delaunay call of every generate call, SHA-256
of the input points, of the triangle set (rows sorted, order-free) and of the rows as returned, and
of each round's size targets; plus each final mesh."""
import hashlib, json, sys
from pathlib import Path
import numpy as np
sipi, out = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
out.mkdir(parents=True, exist_ok=True)
sys.path[:0] = [str(sipi / 'workbench' / 'desktop'), str(sipi / 'workbench' / 'tests')]
import meshine, meshine.refine as refine
mode = ['stable']
calls = []
_delaunay, _targets, _generate = refine.Delaunay, refine._target_sizes, refine.generate


def h(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()[:16]


class Recorded:
    def __init__(self, points, *a, **k):
        tri = _delaunay(points, *a, **k)
        rows = np.sort(np.asarray(tri.simplices, dtype=np.int64), axis=1)
        calls[-1]['delaunay'].append({'points': h(np.asarray(points, dtype=float)),
                                      'set': h(rows[np.lexsort(rows.T[::-1])]),
                                      'rows': h(np.asarray(tri.simplices, dtype=np.int64)),
                                      'n': int(len(points)), 'triangles': int(len(rows))})
        self._tri = tri

    def __getattr__(self, name):
        return getattr(self._tri, name)


def targets(size_fn, cent):
    value = _targets(size_fn, cent)
    calls[-1]['targets'].append(h(np.asarray(value, dtype=float)))
    return value


def generate(*args, **kwargs):
    calls.append({'delaunay': [], 'targets': []})
    if mode[0] == 'canonical':
        kwargs['candidate_order'] = 'canonical'
    m = _generate(*args, **kwargs)
    calls[-1]['mesh'] = {'nodes': int(len(m.nodes)), 'triangles': int(len(m.triangles)),
                         'sha256': hashlib.sha256(np.ascontiguousarray(m.nodes, dtype=float).tobytes()
                                                  + np.ascontiguousarray(m.triangles, dtype=np.int64).tobytes()).hexdigest()}
    return m


refine.Delaunay, refine._target_sizes = Recorded, targets
refine.generate = meshine.generate = generate
for name, module in list(sys.modules.items()):
    if getattr(module, 'generate', None) is _generate:
        module.generate = generate
from engine import execute  # noqa: E402
document = json.loads((sipi / 'workbench' / 'tests' / 'plane_pair_probe.json').read_text(encoding='utf-8'))
for name in ('stable', 'canonical'):
    mode[0] = name
    del calls[:]
    text = execute(dict(action='pdn-document', document=document))['document_text']
    diagnostics = execute(dict(action='pdn-plane-diagnostics', text=text))
    (out / f'plane-pair-{name}.json').write_text(json.dumps({'calls': calls, 'mesh': diagnostics.get('mesh'),
                                                             'modes': diagnostics.get('modes')}, default=str))
    print(name, [c.get('mesh', {}).get('nodes') for c in calls], flush=True)
