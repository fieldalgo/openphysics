// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// CAD stage 6c comparison of two runs in Studio (cad_document_v12.md section 9), on the server's records
// (tests/simcase/cad_study_records.json, cad_structure_records.json): which runs compare, the summary
// table with units, the CAD_COMPARE refusals worded, and a surface difference map with a range symmetric
// about 0.
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const base='../../packages/simcase/src/simcase/studio/static/';
let X;
test.before(async()=>{X=await import(base+'workspace-cad-compare.mjs');});
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,name),'utf8')).records;
const f32=b=>Array.from(new Float32Array(Uint8Array.from(Buffer.from(b,'base64')).buffer));
const pack=a=>Buffer.from(new Float32Array(a).buffer).toString('base64');

test('which runs compare: the same result type and study kind',()=>{
 const s=load('cad_study_records.json'),t=load('cad_structure_records.json');
 const e2={...s.electric,run:'other'};
 const records=[s.electric,s.joule,e2,t.structural_tension];
 assert.deepEqual(X.comparableRuns(records,s.electric),[e2]);
 assert.deepEqual(X.comparableRuns(records,t.structural_tension),[]);
});

test('the same run compares to itself: every difference 0, field maps allowed',()=>{
 const e=load('cad_study_records.json').electric,c=X.compareRuns(e,{...e,run:'again'});
 assert.equal(c.refusal,null);assert.equal(c.fields,true);
 assert.ok(c.rows.length>0&&c.rows.every(r=>r.difference===0),JSON.stringify(c.rows.slice(0,3)));
 assert.ok(c.rows.some(r=>r.name==='resistance_ohm'&&r.unit==='Ω'));
 assert.deepEqual(X.differenceMaps(e,e).map(m=>m.key),['potential']);
 const d=X.differenceSurface(e,e,'potential');
 assert.ok(f32(d.temperature).every(v=>v===0));
 assert.deepEqual([d.temperature_min.unit,d.temperature_min.value,d.temperature_max.value],['V',-1e-12,1e-12]);
});

test('a changed potential: the difference b − a on the surface, symmetric range',()=>{
 const e=load('cad_study_records.json').electric,v=f32(e.surface.potential);
 const b={...e,run:'b',surface:{...e.surface,potential:pack(v.map(x=>x+0.5))}};
 const d=X.differenceSurface(e,b,'potential'),dv=f32(d.temperature);
 assert.ok(dv.every(x=>Math.abs(x-0.5)<1e-6));
 assert.ok(Math.abs(d.temperature_max.value-0.5)<1e-6&&d.temperature_min.value===-d.temperature_max.value);
 assert.equal(Object.hasOwn(d,'potential'),false);
});

test('runs on other meshes compare by their summaries, and say why',()=>{
 const t=load('cad_structure_records.json'),c=X.compareRuns(t.structural_tension,t.structural_separated_overlap);
 assert.equal(c.fields,false);assert.equal(c.refusal.code,'CAD_COMPARE');
 assert.ok(['mesh','kind'].includes(c.refusal.params.reason),JSON.stringify(c.refusal));
 const s=load('cad_study_records.json'),k=X.compareRuns(s.electric,s.joule);
 assert.deepEqual(k.rows,[]);assert.equal(k.refusal.params.reason,'kind');
 const nomaps=X.compareRuns(s.electric,{...s.electric,run:'x',maps:'not kept'});
 assert.equal(nomaps.refusal.params.reason,'maps');assert.ok(nomaps.rows.length>0,'the summaries still compare');
});
