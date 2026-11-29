// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Inserts "__proto__" (and, separately, "constructor") as the first key of every object of a session
// fixture's text, re-digests every run record (and a project's model entries) so the integrity checks pass, and reads the file with
// the Studio reader. Prints, per fixture, the objects tried, the trials the reader accepted, how often
// Object.prototype was reached, and each position whose result holds an object with a prototype
// other than Object.prototype, Array.prototype or null; and the refusals of "__proto__" by path.
// usage: node studio_proto_keys.mjs <static dir> <fixture dir> <fixture> ...
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
const [S, F, ...names] = process.argv.slice(2);
const imp = n => import(pathToFileURL(join(S, n)).href);
const MS = await imp('workspace-multiphysics-session.mjs'), N = await imp('workspace-notebook.mjs');
const M3 = await imp('workspace-model3d-session.mjs'), PF = await imp('workspace-project-file.mjs');
const PAYLOAD = '{"polluted":"yes","prototype":{"polluted":"yes"}}';
const redigest = t => { if (Array.isArray(t)) t.forEach(redigest); else if (t && typeof t === 'object') {
  for (const k of Object.keys(t)) redigest(t[k]);
  if (typeof t.digest === 'string' && t.digest.startsWith('sha256:') && Object.hasOwn(t, 'job')) t.digest = MS.recordDigest(t); } return t; };
const foreign = v => { const out = [], seen = new Set(), todo = [[v, '']];
  while (todo.length) { const [x, at] = todo.pop(); if (!x || typeof x !== 'object' || seen.has(x)) continue; seen.add(x);
    const p = Object.getPrototypeOf(x);
    if (p !== Object.prototype && p !== Array.prototype && p !== null && !(x instanceof Map) && !(x instanceof Set) && !ArrayBuffer.isView(x) && !(x instanceof ArrayBuffer) && !(x instanceof Date)) out.push(at);
    for (const k of Object.keys(x)) todo.push([x[k], at ? `${at}.${k}` : k]); }
  return out; };
const starts = text => { const out = []; let inStr = false, esc = false;
  for (let i = 0; i < text.length; i++) { const c = text[i];
    if (inStr) { if (esc) esc = false; else if (c === '\\') esc = true; else if (c === '"') inStr = false; continue; }
    if (c === '"') inStr = true; else if (c === '{') out.push(i); }
  return out; };
const sessionText = name => name === 'model3d-session' ?
  M3.writeModel3dSession(JSON.parse(readFileSync(join(S, 'model3d-layer-stack-3d.json'), 'utf8')), null,
                         [JSON.parse(readFileSync(join(F, 'model3d-run-record.json'), 'utf8'))]) : readFileSync(join(F, name), 'utf8');
const report = {};
for (const name of names) {
  const text = sessionText(name), project = name.startsWith('project');
  const read = project ? t => PF.readProject(t) : t => N.parseSession(t);
  const r = {objects: 0, accepted: 0, objectPrototype: 0, foreign: [], refusedProto: []};
  for (const i of starts(text)) { r.objects++;
    for (const key of ['__proto__', 'constructor']) {
      let trial = text.slice(0, i + 1) + JSON.stringify(key) + ':' + PAYLOAD + (text[i + 1] === '}' ? '' : ',') + text.slice(i + 1);
      try {
        const t = redigest(JSON.parse(trial));
        if (project) for (const m of t.models ?? []) {   // and each model's size and check value
          if (!m || typeof m !== 'object' || !m.session || typeof m.session !== 'object') continue;
          const entry = PF.sessionWriterText(m.session); m.bytes = MS.byteLength(entry); m.digest = 'sha256:' + MS.sha256Hex(entry); }
        trial = MS.sessionJson(t);
      } catch { continue; }
      let result;
      try { result = read(trial); r.accepted++; }
      catch (e) { if (key === '__proto__' && /"__proto__"/.test(e.message)) r.refusedProto.push(e.message); continue; }
      if (({}).polluted !== undefined || Object.prototype.polluted !== undefined) r.objectPrototype++;
      const f = foreign(result); if (f.length) r.foreign.push({key, at: f[0]});
    } }
  report[name] = r;
}
process.stdout.write(JSON.stringify(report));
