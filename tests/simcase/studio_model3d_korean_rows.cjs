// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D page in Korean (review): the rows of 3D flow and conjugate heat read in English although their modules have a
// Korean table. The language switch now takes the modules' own Korean (workspace-model3d-ko.mjs) after the CAD table.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const path=require('node:path');
const root='../../packages/simcase/src/simcase/studio/static/';
const load=name=>JSON.parse(fs.readFileSync(path.join(__dirname,'../../examples/simcase',name),'utf8'));
let L,M,WAVE;
test.before(async()=>{L=await import(root+'workspace-cad-language.mjs');M=await import(root+'workspace-model3d.mjs');WAVE=await import(root+'workspace-model3d-wave.mjs');});

test('the physics rows of 3D flow and conjugate heat read in Korean', ()=>{
 for(const [name,key] of [['flow_duct_stokes3d.json','stokes3d'],['flow_duct_navier_stokes3d.json','navier_stokes3d'],['conjugate_block_duct3d.json','conjugate']]){
  const row=M.treeRows(load(name)).find(r=>r.label===WAVE.STRINGS.en[key]);
  assert.ok(row,name);
  assert.equal(L.koreanOf(row.label),WAVE.STRINGS.ko[key],name);
 }
});

test('every tree label of the shipped flow and conjugate documents that a module translates is translated', ()=>{
 const english=new Set(Object.values(WAVE.STRINGS.en));
 for(const name of ['flow_duct_stokes3d.json','conjugate_block_duct3d.json'])
  for(const row of M.treeRows(load(name)))
   if(english.has(row.label))assert.notEqual(L.koreanOf(row.label),row.label,`${name}: ${row.label}`);
});

test('the CAD table still comes first, and an unknown text is left as it is', ()=>{
 assert.equal(L.koreanOf('Heat transfer (3D)'),'열전달 (3D)');
 assert.equal(L.koreanOf('no such words here'),'no such words here');
});
