// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Which checkout a browser check serves. The scripts start Studio with `python -I`, which ignores PYTHONPATH, so the
// interpreter's own site-packages decide the code under test; a venv that points at another checkout serves it without
// a word. servedOrigin(python) asks that interpreter, in the same isolated mode, where simcase is imported from and
// the git revision of that checkout; each script prints it first, so the log names the code it checked.
import {spawnSync} from 'node:child_process';
import {dirname} from 'node:path';

const CODE = 'import sys, simcase\nassert sys.flags.isolated\nprint(simcase.__file__)';

export function servedOrigin(python) {
  const found = spawnSync(python, ['-I', '-c', CODE], {encoding: 'utf8', timeout: 60000});
  if (found.status !== 0) throw new Error(`${python} -I cannot import simcase: ${(found.stderr || '').trim()}`);
  const file = found.stdout.trim(), dir = dirname(file);
  const git = args => spawnSync('git', ['-C', dir, ...args], {encoding: 'utf8'});
  const head = git(['rev-parse', 'HEAD']), status = git(['status', '--porcelain', '--untracked-files=no']);
  const revision = head.status === 0 ? head.stdout.trim() : null;
  return {python, simcase: file, revision, changed: revision !== null && status.stdout.trim() !== ''};
}

/** "[served] simcase from <path> (git <revision>, with uncommitted changes)" for the log. */
export function servedOriginLine(python) {
  const o = servedOrigin(python);
  const rev = o.revision ? `git ${o.revision}${o.changed ? ', with uncommitted changes' : ''}` : 'not in a git checkout';
  return `[served] ${o.python}: simcase from ${o.simcase} (${rev})`;
}
