"""c2_fixtures.py SIPI OUT: C2 (compiled == rational path) over three parity fixture scripts."""
import contextlib, io, json, os, runpy, sys, tempfile
from pathlib import Path
sipi = Path(sys.argv[1]).resolve()
os.environ['C2_OUT'] = str(Path(sys.argv[2]).resolve())
here = sipi / 'workbench' / 'tests'
sys.path[:0] = [str(here), str(here.parent / 'desktop')]
import c2check  # noqa: E402  patches meshine before the engine is imported
for script in ('editable_cases.py', 'native_cases.py', 'saved_cases.py'):
    with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()):
        cwd, argv = os.getcwd(), sys.argv
        os.chdir(tmp); sys.argv = [str(here / script), tmp]
        try:
            runpy.run_path(str(here / script), run_name='__main__')
        finally:
            os.chdir(cwd); sys.argv = argv
    print(script, c2check.stats['calls'], c2check.stats['mismatches'], flush=True)
