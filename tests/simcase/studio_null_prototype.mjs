// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Inserts "__proto__" (and, separately, "constructor") as the first key of every object of a session or
// project fixture's text, re-digests every run record (and a project's model entries) so the integrity
// checks pass, and reads the file with the Studio reader. Per fixture it reports: the objects tried, the
// trials the reader accepted, how often Object.prototype was reached, each position whose result holds an
// object with a prototype other than Object.prototype, Array.prototype or null, the accepted "__proto__"
// trials whose key was kept as an own key and written back, and whether saving, reopening and saving
// again gives the same text (the fixture itself and every accepted trial), and each position where a
// "__proto__" key and a "constructor" key are not answered alike (one read, the other refused).
// usage: node studio_null_prototype.mjs <static dir> <fixture dir> <fixture | plain:fixture> ...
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
// what Studio writes when it saves an opened file again (the browser's Save of the same tab)
const save = (read, project) => {
  if (project) { const out = PF.writeProject({name: read.name, savedAt: read.savedAt, studio: read.studio, active: read.active, entries: read.models});
    if (!out.ok) throw new Error(out.refusal); return out.text; }
  if (read.application === M3.MODEL3D_APPLICATION) return M3.writeModel3dSession(read.document, read.view, read.runs);
  if (read.application === 'multiphysics') { const out = MS.writeMultiphysicsSession({document: read.document, runs: read.runs,
    baselines: read.baselines, selected: read.selected, view: read.view}); if (!out.ok) throw new Error(out.refusal); return out.text; }
  const out = N.writeOpticalSession(read.input, read.runs, read.selected, read.comparison, read.view);
  if (!out.ok) throw new Error(out.refusal); return out.text; };
const roundTrip = (text, read) => { const once = save(read(text)); const twice = save(read(once)); return {once, same: once === twice}; };
const report = {};
for (const arg of names) {
  // "plain:<fixture>": only the save, reopen and save of the file itself (no insertion trials)
  const plain = arg.startsWith('plain:'), name = plain ? arg.slice(6) : arg;
  const text = sessionText(name), project = name.startsWith('project');
  const read = project ? t => PF.readProject(t) : t => N.parseSession(t);
  const trip = (t) => { const once = save(read(t), project), twice = save(read(once), project); return {once, same: once === twice}; };
  const base = trip(text);
  const r = {objects: 0, accepted: 0, objectPrototype: 0, foreign: [], protoKept: 0, protoAccepted: 0,
             roundTrip: base.same, trialRoundTrips: 0, trialRoundTripFailures: [], errors: [], asymmetric: []};
  for (const i of plain ? [] : starts(text)) { r.objects++;
    const outcome = new Map();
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
      try { result = read(trial); r.accepted++; outcome.set(key, 'read'); } catch { outcome.set(key, 'refused'); continue; }
      if (({}).polluted !== undefined || Object.prototype.polluted !== undefined) r.objectPrototype++;
      const f = foreign(result); if (f.length) r.foreign.push({key, at: f[0]});
      try {
        const t2 = trip(trial); r.trialRoundTrips++;
        if (!t2.same) r.trialRoundTripFailures.push({key, at: i});
        if (key === '__proto__') { r.protoAccepted++; if (t2.once.includes('"__proto__":' + PAYLOAD)) r.protoKept++; }
      } catch (e) { r.errors.push(`${key}@${i}: ${e.message}`.slice(0, 200)); }
    }
    if (outcome.size === 2 && outcome.get('__proto__') !== outcome.get('constructor'))
      r.asymmetric.push({at: i, proto: outcome.get('__proto__'), constructor: outcome.get('constructor')}); }
  report[name] = r;
}
process.stdout.write(JSON.stringify(report));
