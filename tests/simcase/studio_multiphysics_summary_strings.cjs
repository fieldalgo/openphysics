// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Before the multiphysics routes wrote summaries with thermal_api.json_value, an exact decimal of a
// summary (an authored value such as 0.5) reached the page, and so the session file, as the
// string "0.5" (test_studio_multiphysics_summary_numbers.py). A session saved then still opens and
// is read unchanged: its strings stay strings (its digests are of its text), and it writes back
// byte for byte. A new run's summary carries numbers, which the same writer writes as numbers.
const test=require('node:test');const assert=require('node:assert/strict');
const fs=require('node:fs');const path=require('node:path');
const STATIC='../../packages/simcase/src/simcase/studio/static/';
const text=fs.readFileSync(path.join(__dirname,'studio_session_fixtures','multiphysics-v15-thirteen-runs.json'),'utf8');
const decimalStrings=tree=>{const out=[];const walk=(v,p)=>{if(Array.isArray(v))v.forEach((x,i)=>walk(x,p+'['+i+']'));else if(v&&typeof v==='object')for(const k of Object.keys(v))walk(v[k],p+'.'+k);else if(typeof v==='string'&&/^-?\d+(\.\d+)?$/.test(v)&&p.endsWith('.authored'))out.push([p,v]);};walk(tree,'');return out;};

test('a session saved with decimal strings in its summaries opens unchanged',async()=>{
 const N=await import(STATIC+'workspace-notebook.mjs');
 const strings=decimalStrings(JSON.parse(text));
 assert.ok(strings.length>100,'the fixture holds the strings of that time');
 assert.ok(strings.some(([,v])=>v==='0.5'));
 const session=N.parseSession(text);
 assert.equal(session.runs.length,13);
 // the strings are read as they are, not made numbers
 assert.deepEqual(decimalStrings(session.runs).map(([,v])=>v).sort(),strings.filter(([p])=>p.startsWith('.runs')).map(([,v])=>v).sort());
});
