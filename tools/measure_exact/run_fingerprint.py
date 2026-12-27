"""run_fingerprint.py MODE SIPI OUT: SIPI's parity fixture recorder with meshine in MODE.

Also writes OUT with .inputs.json: per generate call (in order), the SHA-256 of the input points
of each Delaunay call and of the size targets, so a mesh that differs between runners can be
traced to its first differing input."""
import atexit, hashlib, json, runpy, sys
from pathlib import Path
import numpy as np
mode, sipi, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
import meshine, meshine.refine as refine
calls = []
_delaunay, _targets = refine.Delaunay, refine._target_sizes


def h(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()[:16]


def delaunay(points, *a, **k):
    if calls:
        calls[-1]['delaunay'].append(h(np.asarray(points, dtype=float)))
    return _delaunay(points, *a, **k)


def targets(size_fn, cent):
    value = _targets(size_fn, cent)
    if calls:
        calls[-1]['targets'].append(h(np.asarray(value, dtype=float)))
    return value


refine.Delaunay, refine._target_sizes = delaunay, targets
_generate = refine.generate


def generate(*args, **kwargs):
    calls.append({'delaunay': [], 'targets': []})
    if mode == 'canonical':
        kwargs['candidate_order'] = 'canonical'
    return _generate(*args, **kwargs)


refine.generate = meshine.generate = generate
if mode == 'canonical':
    import meshine._canonical_delaunay as cd
    assert cd._canonical is not None, 'meshine._exact is not built'


@atexit.register
def _write():
    Path(out + '.inputs.json').write_text(json.dumps(calls))


sys.argv = [str(sipi / 'workbench' / 'tests' / 'parity_fingerprint.py'), out]
runpy.run_path(sys.argv[0], run_name='__main__')
