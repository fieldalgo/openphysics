"""run_fingerprint.py MODE SIPI OUT: SIPI's parity fixture recorder with meshine in MODE."""
import runpy, sys
from pathlib import Path
mode, sipi, out = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
import meshine, meshine.refine as refine
if mode == 'canonical':
    import meshine._canonical_delaunay as cd
    assert cd._canonical is not None, 'meshine._exact is not built'
    _generate = refine.generate

    def generate(*args, **kwargs):
        kwargs['candidate_order'] = 'canonical'
        return _generate(*args, **kwargs)
    refine.generate = meshine.generate = generate
sys.argv = [str(sipi / 'workbench' / 'tests' / 'parity_fingerprint.py'), out]
runpy.run_path(sys.argv[0], run_name='__main__')
