// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The page side of test_studio_finite_plasticity3d.py: reads {"calls": [{"module", "fn", "args"}]} as JSON on
// standard input, calls each exported function of the named Studio module with the arguments, and writes the
// results (or {"error": message}) as JSON on standard output. "N" is workspace-model3d-nonlinear.mjs, "M"
// workspace-model3d.mjs, "S" workspace-model3d-session.mjs, "R" workspace-model3d-recovery.mjs. A value
// {"$const": name} reads a module constant instead of calling.
import {readFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
import path from 'node:path';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const STATIC = path.join(HERE, '..', '..', 'packages', 'simcase', 'src', 'simcase', 'studio', 'static');
const MODULES = {N: 'workspace-model3d-nonlinear.mjs', M: 'workspace-model3d.mjs', S: 'workspace-model3d-session.mjs',
                 R: 'workspace-model3d-recovery.mjs'};
const loaded = {};
for (const [key, file] of Object.entries(MODULES)) loaded[key] = await import(path.join(STATIC, file));
const request = JSON.parse(readFileSync(0, 'utf8'));
const out = [];
for (const call of request.calls) {
  const mod = loaded[call.module];
  try {
    if (call.const !== undefined) { out.push({value: mod[call.const]}); continue; }
    const fn = mod[call.fn];
    if (typeof fn !== 'function') throw new Error(`no function ${call.module}.${call.fn}`);
    const value = fn(...(call.args || []));
    out.push({value: value === undefined ? null : value});
  } catch (e) {
    out.push({error: e.message});
  }
}
process.stdout.write(JSON.stringify(out));
