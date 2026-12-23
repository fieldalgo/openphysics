// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Which simcase a browser check serves. The scripts start Studio with `python -I`, which ignores PYTHONPATH, so the
// interpreter's own site-packages decide the code under test; a venv that points at another checkout serves that one.
// requireOrigin(python, expected) asks the interpreter, in the same isolated mode, where simcase is imported from and the
// git revision of that checkout, prints it first, and stops the check when it is not the simcase that was meant:
//   tree       (the default) the one of the working tree this script is in;
//   installed  one in the interpreter's site-packages, such as an installed wheel (`--simcase installed`).
import {spawnSync} from 'node:child_process';
import {realpathSync} from 'node:fs';
import {dirname, join, sep} from 'node:path';
import {fileURLToPath} from 'node:url';

const TREE = join(dirname(fileURLToPath(import.meta.url)), '..', '..', 'packages', 'simcase', 'src', 'simcase', '__init__.py');
const CODE = 'import sys, simcase\nprint(simcase.__file__)';

/** `isolated: false` for a script that starts its server without `-I`; `cwd` is then that server's folder. */
export function servedOrigin(python, {isolated = true, cwd} = {}) {
  const flags = isolated ? ['-I'] : [];
  const found = spawnSync(python, [...flags, '-c', CODE], {encoding: 'utf8', timeout: 60000, cwd});
  if (found.status !== 0) throw new Error(`${[python, ...flags].join(' ')} cannot import simcase: ${(found.stderr || found.error?.message || '').trim()}`);
  const file = found.stdout.trim(), dir = dirname(file);
  const git = args => spawnSync('git', ['-C', dir, ...args], {encoding: 'utf8'});
  const head = git(['rev-parse', 'HEAD']), status = git(['status', '--porcelain', '--untracked-files=no']);
  const revision = head.status === 0 ? head.stdout.trim() : null;
  return {python, simcase: file, revision, changed: revision !== null && status.stdout.trim() !== ''};
}

const line = o => `[served] ${o.python}: simcase from ${o.simcase} (${o.revision ? `git ${o.revision}${o.changed ? ', with uncommitted changes' : ''}` : 'not in a git checkout'})`;
/** "[served] simcase from <path> (git <revision>, with uncommitted changes)" for the log. */
export const servedOriginLine = (python, options) => line(servedOrigin(python, options));

/** Prints that line and gives the origin; throws when it is not the `expected` simcase. `tree` is for the tests. */
export function requireOrigin(python, expected = 'tree', {tree = TREE, ...options} = {}) {
  if (!['tree', 'installed'].includes(expected)) throw new Error(`--simcase is tree or installed, not ${expected}`);
  const origin = servedOrigin(python, options);
  console.log(line(origin));
  if (expected === 'tree' && realpathSync(origin.simcase) !== realpathSync(tree)) {
    throw new Error(`the server would run ${origin.simcase}, not this working tree's ${tree}. Give --python an environment `
      + 'where this tree\'s packages are installed (pip install -e), or add --simcase installed to check an installed wheel.');
  }
  if (expected === 'installed' && !origin.simcase.split(sep).some(part => ['site-packages', 'dist-packages'].includes(part))) {
    throw new Error(`--simcase installed: the server would run ${origin.simcase}, a source folder and not an installed simcase.`);
  }
  return origin;
}
