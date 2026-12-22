// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A steady heat run with conditions on an enclosure's faces (cad_document_v16.md section 6.1): the faces are named
// <body>/<enclosure>/<side>, three parts, which the page's record check must take. The fixture is the server's
// record of a 10 mm cube (1 MW/m³, aluminium) in a box enclosure of air 5 mm around it, its six outer faces at
// 300 K, h 4 mm, with its maps left out (cad_heat_enclosure_record.json).
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const record=JSON.parse(fs.readFileSync(path.join(__dirname,'cad_heat_enclosure_record.json'),'utf8'));

test('a heat record whose conditions are on an enclosure\'s faces is a valid record',async()=>{
 const R=await import(root+'workspace-cad-heat-record.mjs');
 assert.equal(record.result,'cad-steady-heat-v4');
 assert.deepEqual(Object.keys(record.values.outward_w).sort(),['x_high','x_low','y_high','y_low','z_high','z_low'].map(s=>`body5/enclosure4/${s}`));
 // the heat the cube makes leaves through the six faces: 1 MW/m³ × 1 cm³ = 1 W
 const out=Object.values(record.values.outward_w).reduce((a,w)=>a+w,0);
 assert.ok(Math.abs(out-1)<1e-6,`${out}`);
 assert.ok(R.isCadHeatRecord(record));
});

test('a face name still needs its body, its feature and a part of its own',async()=>{
 const R=await import(root+'workspace-cad-heat-record.mjs');
 const renamed=(from,to)=>{const r=structuredClone(record),v=r.values;
  v.outward_w=Object.fromEntries(Object.entries(v.outward_w).map(([k,w])=>[k===from?to:k,w]));
  for(const c of r.document.conditions)c.faces=c.faces.map(f=>f===from?to:f);return r;};
 // two parts only, or a feature the document does not have, is not a face of the run's document
 assert.equal(R.isCadHeatRecord(renamed('body5/enclosure4/x_low','body5/enclosure4')),false);
 assert.equal(R.isCadHeatRecord(renamed('body5/enclosure4/x_low','body5/enclosure9/x_low')),false);
});
