// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// A structural record of a study with a nonzero acceleration (cad_document_v16.md section 19.5): values.weight_n right
// after loads_n and each body's weight_n right after volume_mm3, the body's density times the vector times its volume,
// the total their sum, and the weight in the force balance. Studio's reader takes such a record and refuses one whose
// weight is missing, wrong or present without a vector.
const test=require('node:test'),assert=require('node:assert/strict');
const path=require('node:path'),fs=require('node:fs');
const {pathToFileURL}=require('node:url');
const root=pathToFileURL(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/')).href;
const fixture=JSON.parse(fs.readFileSync(path.join(__dirname,'cad9_study_bodies_record.json'),'utf8')).records.two_blocks;
let H;
test.before(async()=>{H=await import(root+'workspace-cad-heat-record.mjs');});
const G=[0,0,-9.80665];
const put=(o,key,after,value)=>Object.fromEntries(Object.entries(o).flatMap(([k,v])=>k===after?[[k,v],[key,value]]:[[k,v]]));
/** two_blocks weighed by `a`: each body's weight from its material's density, the total, and the first reaction holding it. */
function weighed(a=G){
 const r=structuredClone(fixture),d=r.document,v=r.values;
 d.studies=d.studies.map(s=>s.id===r.study?{...s,acceleration_m_s2:a}:s);
 const density=b=>d.materials.find(m=>m.id===d.bodies.find(x=>x.body===b).material).density;
 const total=[0,0,0];
 for(const b of Object.keys(v.bodies)){
  const w=a.map(x=>density(b)*x*v.bodies[b].volume_mm3*1e-9);w.forEach((x,k)=>total[k]+=x);
  v.bodies[b]=put(v.bodies[b],'weight_n','volume_mm3',w);
 }
 const first=Object.keys(v.reactions_n)[0];v.reactions_n[first]=v.reactions_n[first].map((x,k)=>x-total[k]);
 r.values=put(v,'weight_n','loads_n',total);
 return r;
}

test('the unchanged record is read, and the weighed one too',()=>{
 assert.equal(H.isCadStructuralRecord(structuredClone(fixture)),true);
 assert.equal(H.isCadStructuralRecord(weighed()),true);
 assert.equal(H.isCadStructuralRecord(weighed([0,-19.6133,0])),true,'another direction');
});

test('refused: the weight missing, misplaced or wrong, or present without a vector',()=>{
 const missing=weighed();delete missing.values.weight_n;
 assert.equal(H.isCadStructuralRecord(missing),false,'no total');
 const body=weighed();const b=Object.keys(body.values.bodies)[0];delete body.values.bodies[b].weight_n;
 assert.equal(H.isCadStructuralRecord(body),false,'a body without its weight');
 const wrong=weighed();const c=Object.keys(wrong.values.bodies)[0];wrong.values.bodies[c].weight_n=wrong.values.bodies[c].weight_n.map(x=>x*1.001);
 assert.equal(H.isCadStructuralRecord(wrong),false,'not density times vector times volume');
 const unbalanced=weighed();const first=Object.keys(unbalanced.values.reactions_n)[0];unbalanced.values.reactions_n[first]=fixture.values.reactions_n[first];
 assert.equal(H.isCadStructuralRecord(unbalanced),false,'the reactions do not hold the weight');
 const noVector=weighed();noVector.document.studies=noVector.document.studies.map(s=>{const {acceleration_m_s2,...x}=s;return x;});
 assert.equal(H.isCadStructuralRecord(noVector),false,'a weight without a vector');
});
